//! Taxonomy tree storage and queries.
//!
//! Two layers, both ported from `kraken2/src/taxonomy.{h,cc}`:
//!
//! * [`NCBITaxonomy`] parses NCBI's `nodes.dmp` / `names.dmp` dumps, lets callers mark
//!   the taxids actually referenced by the sequence library, and then converts the
//!   marked subtree to Kraken 2's compact binary format.
//! * [`Taxonomy`] loads that compact format (with optional memory-mapping) and supports
//!   LCA / ancestor queries plus name/rank lookups.
//!
//! ### Key invariant: BFS-numbered nodes
//! When [`NCBITaxonomy::convert_to_kraken_taxonomy`] writes the taxonomy, internal IDs
//! are assigned in BFS order starting from the root, so **every node's `parent_id` is
//! strictly less than its own ID** and a parent's direct children form a contiguous
//! block starting at `first_child`. The LCA and ancestor-test routines exploit this:
//! walking the larger-ID tracker to its parent is monotonically decreasing and converges.
//!
//! ### On-disk format (`taxo.k2d`)
//! `"K2TAXDAT"` (8B, no NUL) · `node_count` (u64 LE) · `name_data_len` (u64 LE) ·
//! `rank_data_len` (u64 LE) · `node_count × 56B` of `TaxonomyNode` · raw name super-string ·
//! raw rank super-string. Name and rank super-strings are NUL-terminated concatenations;
//! each node stores byte offsets into them. Ranks are deduplicated.

use crate::mmap_file::MMapFile;
use crate::types::TaxonomyNode;
use ahash::AHashMap as HashMap;
use std::collections::{btree_map::Entry, BTreeMap, BTreeSet, VecDeque};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};

/// Magic header for the binary taxonomy file format.
/// C++ writes strlen("K2TAXDAT") = 8 bytes (no null terminator on disk).
const FILE_MAGIC: &[u8] = b"K2TAXDAT";

/// Parse NCBI secondary taxon IDs identically for prepared and GTDB builds.
pub(crate) fn ncbi_redirects(path: &std::path::Path) -> io::Result<BTreeMap<u64, u64>> {
    let invalid = |message: String| io::Error::new(io::ErrorKind::InvalidData, message);
    let mut redirects = BTreeMap::new();
    for line in BufReader::new(File::open(path.join("merged.dmp"))?).lines() {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let mut fields = line.split('|');
        let mut next = || {
            fields
                .next()
                .and_then(|s| s.trim().parse::<u64>().ok())
                .filter(|&id| id != 0)
                .ok_or_else(|| invalid("invalid taxid in merged.dmp".into()))
        };
        let (old, new) = (next()?, next()?);
        if redirects.insert(old, new).is_some_and(|prev| prev != new) {
            return Err(invalid(format!("conflicting redirects for {old}")));
        }
    }
    Ok(redirects)
}

/// NCBI taxonomy — parses nodes.dmp and names.dmp, converts to Kraken 2 format.
/// Uses BTreeMap/BTreeSet to match the iteration order of C++ std::map/std::set.
pub struct NCBITaxonomy {
    parent_map: BTreeMap<u64, u64>,
    name_map: BTreeMap<u64, String>,
    rank_map: BTreeMap<u64, String>,
    child_map: BTreeMap<u64, BTreeSet<u64>>,
    marked_nodes: BTreeSet<u64>,
    known_ranks: BTreeSet<String>,
}

impl NCBITaxonomy {
    /// Parse NCBI nodes.dmp and names.dmp files.
    /// Exact port of C++ `NCBITaxonomy::NCBITaxonomy()`.
    pub fn new(nodes_filename: &str, names_filename: &str) -> io::Result<Self> {
        let mut tax = Self::for_merge();
        tax.extend_dump(nodes_filename, names_filename)?;
        Ok(tax)
    }

    pub(crate) fn for_merge() -> Self {
        NCBITaxonomy {
            parent_map: BTreeMap::new(),
            name_map: BTreeMap::new(),
            rank_map: BTreeMap::new(),
            child_map: BTreeMap::new(),
            marked_nodes: BTreeSet::from([1]),
            known_ranks: BTreeSet::new(),
        }
    }

    // Clean removes the source dumps and ID map. The binary taxonomy
    // contains exactly the marked nodes and their ancestors.
    pub(crate) fn extend_index(&mut self, taxonomy: &Taxonomy) -> io::Result<()> {
        for node in taxonomy.nodes().iter().skip(1) {
            let id = node.external_id;
            let parent = if id == 1 {
                0
            } else {
                taxonomy.node(node.parent_id).external_id
            };
            self.marked_nodes.insert(id);
            if let Some(&known) = self.parent_map.get(&id) {
                if known != parent {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("conflicting parent for taxid {id}"),
                    ));
                }
                continue;
            }
            self.parent_map.insert(id, parent);
            self.child_map.entry(parent).or_default().insert(id);
            self.name_map
                .insert(id, taxonomy.name_at_offset(node.name_offset).to_owned());
            let rank = taxonomy.rank_at_offset(node.rank_offset).to_owned();
            self.known_ranks.insert(rank.clone());
            self.rank_map.insert(id, rank);
        }
        Ok(())
    }

    /// Merge compatible partition dumps before marking taxa. Keep the
    /// first name and rank for shared nodes, but require identical parents.
    pub(crate) fn extend_dump(
        &mut self,
        nodes_filename: &str,
        names_filename: &str,
    ) -> io::Result<()> {
        let merging = !self.parent_map.is_empty();
        let delim = "\t|\t";

        let invalid = |file: &str, line: usize| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid taxonomy entry in {file} at line {}", line + 1),
            )
        };
        let parse_id = |token: Option<&str>| token?.parse::<u64>().ok().filter(|&id| id != 0);

        for (i, line) in BufReader::new(File::open(nodes_filename)?)
            .lines()
            .enumerate()
        {
            let line = line?;
            let mut fields = line.strip_suffix("\t|").unwrap_or(&line).split(delim);
            let bad_row = || invalid(nodes_filename, i);
            let node_id = parse_id(fields.next()).ok_or_else(bad_row)?;
            let parent = fields.next().ok_or_else(bad_row)?;
            let parent_id = if node_id == 1 {
                if !matches!(parent.parse::<u64>(), Ok(0 | 1)) {
                    return Err(bad_row());
                }
                0
            } else {
                parse_id(Some(parent)).ok_or_else(bad_row)?
            };
            let rank = fields
                .next()
                .filter(|s| !s.contains('\0'))
                .ok_or_else(bad_row)?;
            if let Some(&known) = self.parent_map.get(&node_id) {
                if known != parent_id {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{nodes_filename} has a conflicting parent for taxid {node_id}"),
                    ));
                }
                if !merging {
                    return Err(bad_row());
                }
                continue;
            }
            self.parent_map.insert(node_id, parent_id);
            let rank = rank.to_owned();
            self.child_map.entry(parent_id).or_default().insert(node_id);
            self.known_ranks.insert(rank.clone());
            self.rank_map.insert(node_id, rank);
        }
        if !self.parent_map.contains_key(&1) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "taxonomy is missing root node 1",
            ));
        }

        // Check duplicate scientific names within this dump independently
        // of partition precedence. Move matching names from the earlier
        // partitions so a shared taxonomy needs only one copy of each label.
        let mut earlier = std::mem::take(&mut self.name_map);
        for (i, line) in BufReader::new(File::open(names_filename)?)
            .lines()
            .enumerate()
        {
            let line = line?;
            let mut fields = line.strip_suffix("\t|").unwrap_or(&line).split(delim);
            let bad_row = || invalid(names_filename, i);
            let node_id = parse_id(fields.next()).ok_or_else(bad_row)?;
            let name = fields
                .next()
                .filter(|s| !s.contains('\0'))
                .ok_or_else(bad_row)?;
            if fields.nth(1).ok_or_else(bad_row)? == "scientific name" {
                // Reports and named classifications use these bytes as
                // field and record separators, with no escaping.
                if name.contains(['\t', '\r', '\n']) {
                    return Err(bad_row());
                }
                match self.name_map.entry(node_id) {
                    Entry::Occupied(entry) => {
                        if entry.get() != name {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!(
                                    "conflicting scientific names for taxid {node_id} in {names_filename} at line {}",
                                    i + 1
                                ),
                            ));
                        }
                    }
                    Entry::Vacant(entry) => {
                        let label = match earlier.entry(node_id) {
                            Entry::Occupied(old) if old.get() == name => old.remove(),
                            _ => name.to_owned(),
                        };
                        entry.insert(label);
                    }
                }
            }
        }

        // Earlier names take precedence where partitions disagree.
        self.name_map.extend(earlier);
        Ok(())
    }

    /// Mark a node and all its unmarked ancestors.
    /// Exact port of C++ `NCBITaxonomy::MarkNode()`.
    pub fn mark_node(&mut self, mut taxid: u64) {
        while !self.marked_nodes.contains(&taxid) {
            self.marked_nodes.insert(taxid);
            taxid = *self.parent_map.get(&taxid).unwrap_or(&0);
        }
    }

    /// Convert the marked NCBI taxonomy to Kraken 2 binary format and write to disk.
    /// Exact port of C++ `NCBITaxonomy::ConvertToKrakenTaxonomy()`.
    pub fn convert_to_kraken_taxonomy(&self, filename: &str) -> io::Result<()> {
        self.to_kraken_taxonomy()?.write_to_disk(filename)
    }

    pub(crate) fn to_kraken_taxonomy(&self) -> io::Result<Taxonomy> {
        let node_count = self.marked_nodes.len() + 1; // +1 because 0 is illegal value
        let mut nodes = vec![TaxonomyNode::default(); node_count];

        let mut name_data = Vec::<u8>::new();
        let mut rank_data = Vec::<u8>::new();

        // Build rank offset map — deduplicated rank strings
        let mut rank_offsets: BTreeMap<String, u64> = BTreeMap::new();
        for rank in &self.known_ranks {
            rank_offsets.insert(rank.clone(), rank_data.len() as u64);
            rank_data.extend_from_slice(rank.as_bytes());
            rank_data.push(0); // null terminator
        }

        let mut internal_node_id: u64 = 0;
        let mut external_id_map: BTreeMap<u64, u64> = BTreeMap::new();
        external_id_map.insert(0, 0);
        external_id_map.insert(1, 1);

        // BFS through NCBI taxonomy
        let mut bfs_queue: VecDeque<u64> = VecDeque::new();
        bfs_queue.push_back(1);

        while let Some(external_node_id) = bfs_queue.pop_front() {
            internal_node_id += 1;
            external_id_map.insert(external_node_id, internal_node_id);

            let parent_ext = self.parent_map.get(&external_node_id).copied().unwrap_or(0);
            let parent_int = external_id_map.get(&parent_ext).copied().unwrap_or(0);

            let rank = self
                .rank_map
                .get(&external_node_id)
                .map(|s| s.as_str())
                .unwrap_or("");
            let rank_offset = rank_offsets.get(rank).copied().unwrap_or(0);

            let name_offset = name_data.len() as u64;

            let first_child = internal_node_id + 1 + bfs_queue.len() as u64;
            let mut child_count: u64 = 0;

            if let Some(children) = self.child_map.get(&external_node_id) {
                for &child_node in children {
                    if self.marked_nodes.contains(&child_node) {
                        bfs_queue.push_back(child_node);
                        child_count += 1;
                    }
                }
            }

            nodes[internal_node_id as usize] = TaxonomyNode {
                parent_id: parent_int,
                first_child,
                child_count,
                name_offset,
                rank_offset,
                external_id: external_node_id,
                godparent_id: 0,
            };

            let name = self
                .name_map
                .get(&external_node_id)
                .filter(|name| !name.trim().is_empty())
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("missing scientific name for taxid {external_node_id}"),
                    )
                })?;
            name_data.extend_from_slice(name.as_bytes());
            name_data.push(0); // null terminator
        }

        if internal_node_id as usize + 1 != node_count {
            let id = self
                .marked_nodes
                .iter()
                .find(|id| !external_id_map.contains_key(*id));
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "taxid {} is missing or disconnected from the taxonomy root",
                    id.copied().unwrap_or(0)
                ),
            ));
        }
        Ok(Taxonomy {
            nodes,
            name_data,
            rank_data,
            external_to_internal_id_map: HashMap::new(),
        })
    }
}

/// Kraken 2 taxonomy — loaded from binary file, supports LCA queries.
pub struct Taxonomy {
    nodes: Vec<TaxonomyNode>,
    name_data: Vec<u8>,
    rank_data: Vec<u8>,
    external_to_internal_id_map: HashMap<u64, u64>,
}

impl Taxonomy {
    /// Load taxonomy from a binary file.
    /// Exact port of C++ `Taxonomy::Init()`.
    pub fn from_file(filename: &str, memory_mapping: bool) -> io::Result<Self> {
        if memory_mapping {
            let map = MMapFile::open_read_only(filename)?;
            Self::read_sections(map.as_slice(), map.filesize() as u64)
        } else {
            let file = crate::mmap_file::open_shared(filename)?;
            let len = file.metadata()?.len();
            Self::read_sections(BufReader::new(file), len)
        }
    }

    /// Convenience constructor matching the C++ `Taxonomy(const char *, bool)` signature;
    /// in Rust both string and char-pointer call sites collapse to `&str`, so this just
    /// forwards to [`from_file`].
    pub fn from_cstr(filename: &str, memory_mapping: bool) -> io::Result<Self> {
        Self::from_file(filename, memory_mapping)
    }

    // Both paths decode the same on-disk fields into owned storage.
    fn read_sections(mut input: impl Read, len: u64) -> io::Result<Self> {
        fn word(input: &mut impl Read) -> io::Result<u64> {
            let mut bytes = [0; 8];
            input.read_exact(&mut bytes)?;
            Ok(u64::from_le_bytes(bytes))
        }
        let mut magic = [0; 8];
        input.read_exact(&mut magic)?;
        if magic != FILE_MAGIC {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid taxonomy signature",
            ));
        }
        let invalid =
            || io::Error::new(io::ErrorKind::InvalidData, "invalid taxonomy section size");
        let mut size = || usize::try_from(word(&mut input)?).map_err(|_| invalid());
        let count = size()?;
        let names = size()?;
        let ranks = size()?;
        let required = count
            .checked_mul(56)
            .and_then(|n| n.checked_add(32))
            .and_then(|n| n.checked_add(names))
            .and_then(|n| n.checked_add(ranks))
            .filter(|&n| n <= isize::MAX as usize)
            .ok_or_else(invalid)?;
        if required as u64 > len {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "incomplete taxonomy file",
            ));
        }
        if count < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "taxonomy lacks root node",
            ));
        }
        let mut nodes = Vec::new();
        nodes
            .try_reserve_exact(count)
            .map_err(|_| io::ErrorKind::OutOfMemory)?;
        for _ in 0..count {
            nodes.push(TaxonomyNode {
                parent_id: word(&mut input)?,
                first_child: word(&mut input)?,
                child_count: word(&mut input)?,
                name_offset: word(&mut input)?,
                rank_offset: word(&mut input)?,
                external_id: word(&mut input)?,
                godparent_id: word(&mut input)?,
            });
        }
        // Reports traverse child ranges and LCA walks parents. Check both
        // directions before exposing the tree to those infallible queries.
        let mut next_child = 2;
        for (id, node) in nodes.iter().enumerate().skip(1) {
            let end = next_child + node.child_count.min(count as u64) as usize;
            if node.parent_id >= id as u64
                || node.child_count > count as u64
                || end > count
                || (node.child_count != 0 && node.first_child != next_child as u64)
                || nodes[next_child..end]
                    .iter()
                    .any(|child| child.parent_id != id as u64)
                || node.name_offset >= names as u64
                || node.rank_offset >= ranks as u64
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid taxonomy node {id}"),
                ));
            }
            next_child = end;
        }
        if next_child != count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "disconnected taxonomy nodes",
            ));
        }
        // Zero is the unclassified sentinel. Duplicate external IDs would
        // silently redirect lookups when the reverse map is generated.
        {
            let mut ids = Vec::new();
            ids.try_reserve_exact(count - 1)
                .map_err(|_| io::ErrorKind::OutOfMemory)?;
            ids.extend(nodes[1..].iter().map(|n| n.external_id));
            ids.sort_unstable();
            if nodes[0].external_id != 0
                || nodes[1].external_id != 1
                || ids[0] == 0
                || ids.windows(2).any(|w| w[0] == w[1])
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid or duplicate external taxonomy ID",
                ));
            }
        }
        let mut name_data = Vec::new();
        let mut rank_data = Vec::new();
        name_data
            .try_reserve_exact(names)
            .map_err(|_| io::ErrorKind::OutOfMemory)?;
        rank_data
            .try_reserve_exact(ranks)
            .map_err(|_| io::ErrorKind::OutOfMemory)?;
        name_data.resize(names, 0);
        rank_data.resize(ranks, 0);
        input.read_exact(&mut name_data)?;
        input.read_exact(&mut rank_data)?;
        // RC2 shares ranks but writes one NUL-terminated name per node
        // in BFS order. Check each start against the preceding terminator
        // so an alias or embedded NUL cannot silently change report labels.
        let mut next_name = 0;
        let mut terminators = memchr::memchr_iter(0, &name_data);
        if std::str::from_utf8(&name_data).is_err()
            || memchr::memchr3(b'\t', b'\r', b'\n', &name_data).is_some()
            || std::str::from_utf8(&rank_data).is_err()
            || rank_data.last() != Some(&0)
            || nodes[1..].iter().any(|node| {
                let Some(end) = terminators.next() else {
                    return true;
                };
                let start = next_name;
                next_name = end + 1;
                node.name_offset != start as u64
                    || start == end
                    || (node.rank_offset != 0 && rank_data[node.rank_offset as usize - 1] != 0)
            })
            || next_name != names
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid taxonomy string table",
            ));
        }
        Ok(Self {
            nodes,
            name_data,
            rank_data,
            external_to_internal_id_map: HashMap::new(),
        })
    }

    /// Create an empty taxonomy.
    pub fn new() -> Self {
        Taxonomy {
            nodes: Vec::new(),
            name_data: Vec::new(),
            rank_data: Vec::new(),
            external_to_internal_id_map: HashMap::new(),
        }
    }

    /// Write taxonomy to binary file.
    /// Exact port of C++ `Taxonomy::WriteToDisk()`.
    pub fn write_to_disk(&self, filename: &str) -> io::Result<()> {
        if self.node_count() < 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "taxonomy lacks root node",
            ));
        }
        let mut file = BufWriter::new(crate::utilities::create_output(filename)?);

        file.write_all(FILE_MAGIC)?;

        let node_count = self.nodes.len() as u64;
        file.write_all(&node_count.to_le_bytes())?;
        let name_data_len = self.name_data.len() as u64;
        file.write_all(&name_data_len.to_le_bytes())?;
        let rank_data_len = self.rank_data.len() as u64;
        file.write_all(&rank_data_len.to_le_bytes())?;

        for node in &self.nodes {
            for field in [
                node.parent_id,
                node.first_child,
                node.child_count,
                node.name_offset,
                node.rank_offset,
                node.external_id,
                node.godparent_id,
            ] {
                file.write_all(&field.to_le_bytes())?;
            }
        }
        file.write_all(&self.name_data)?;
        file.write_all(&self.rank_data)?;
        file.flush()
    }

    /// Build the external-to-internal ID map.
    pub fn generate_external_to_internal_id_map(&mut self) {
        self.external_to_internal_id_map.clear();
        self.external_to_internal_id_map.insert(0, 0);
        for i in 1..self.nodes.len() {
            self.external_to_internal_id_map
                .insert(self.nodes[i].external_id, i as u64);
        }
    }

    /// Look up an internal ID from an external (NCBI) ID.
    pub fn get_internal_id(&self, external_id: u64) -> u64 {
        self.external_to_internal_id_map
            .get(&external_id)
            .copied()
            .unwrap_or(0)
    }

    /// Check if node A is an ancestor of node B (using internal IDs).
    /// Exact port of C++ `Taxonomy::IsAAncestorOfB()`.
    ///
    /// Relies on the BFS-assigned invariant that a parent's internal ID is always
    /// strictly less than its children's; we just walk B upward through `parent_id`
    /// until we either reach A (B was a descendant) or pass it (B was not).
    pub fn is_a_ancestor_of_b(&self, a: u64, b: u64) -> bool {
        if a == 0 || b == 0 {
            return false;
        }
        let mut b = b;
        while b > a {
            b = self.nodes[b as usize].parent_id;
        }
        b == a
    }

    /// Compute the Lowest Common Ancestor of two nodes (using internal IDs).
    /// Exact port of C++ `Taxonomy::LowestCommonAncestor()`.
    ///
    /// Treats `0` as a "missing" sentinel: `LCA(x, 0) = LCA(0, x) = x`. Otherwise
    /// walks the lower-ID tracker up to its parent until both meet; this works
    /// because BFS numbering puts ancestors at smaller internal IDs.
    pub fn lowest_common_ancestor(&self, a: u64, b: u64) -> u64 {
        if a == 0 || b == 0 {
            return if a != 0 { a } else { b };
        }
        let mut a = a;
        let mut b = b;
        while a != b {
            if a > b {
                a = self.nodes[a as usize].parent_id;
            } else {
                b = self.nodes[b as usize].parent_id;
            }
        }
        a
    }

    /// Get the number of nodes (including the reserved node 0).
    pub fn node_count(&self) -> usize {
        self.nodes.len()
    }

    /// Ensure taxonomy data is in heap memory (not mmap-backed).
    /// Port of C++ `Taxonomy::MoveToMemory()`.
    /// No-op if already heap-backed (Rust always copies to Vec on load).
    pub fn move_to_memory(&mut self) {}

    /// Access node by internal ID.
    pub fn node(&self, internal_id: u64) -> &TaxonomyNode {
        &self.nodes[internal_id as usize]
    }

    /// Access the nodes slice.
    pub fn nodes(&self) -> &[TaxonomyNode] {
        &self.nodes
    }

    /// Get a null-terminated name string starting at the given offset.
    pub fn name_at_offset(&self, offset: u64) -> &str {
        let start = offset as usize;
        if start >= self.name_data.len() {
            return "";
        }
        let end = self.name_data[start..]
            .iter()
            .position(|&b| b == 0)
            .map(|p| p + start)
            .unwrap_or(self.name_data.len());
        std::str::from_utf8(&self.name_data[start..end]).unwrap_or("")
    }

    /// Get a null-terminated rank string starting at the given offset.
    pub fn rank_at_offset(&self, offset: u64) -> &str {
        let start = offset as usize;
        if start >= self.rank_data.len() {
            return "";
        }
        let end = self.rank_data[start..]
            .iter()
            .position(|&b| b == 0)
            .map(|p| p + start)
            .unwrap_or(self.rank_data.len());
        std::str::from_utf8(&self.rank_data[start..end]).unwrap_or("")
    }

    /// Get the raw name data bytes.
    pub fn name_data(&self) -> &[u8] {
        &self.name_data
    }

    /// Get the raw rank data bytes.
    pub fn rank_data(&self) -> &[u8] {
        &self.rank_data
    }

    /// Explicitly drop the taxonomy. The C++ destructor freed manually-allocated buffers;
    /// in Rust everything is RAII-owned by `Vec` and `Option<MMapFile>`, so this is just
    /// an explicit "consume self" sink retained for API parity with the C++ destructor.
    pub fn destroy(self) {}
}

impl Default for Taxonomy {
    /// Returns an empty taxonomy. Equivalent to [`Taxonomy::new`].
    fn default() -> Self {
        Self::new()
    }
}

/// Load a taxonomy file from disk and pre-build the external-to-internal lookup table.
/// Convenience wrapper around `Taxonomy::from_file` + `generate_external_to_internal_id_map`
/// matching the `init_taxonomy` entry point exposed by the original libtax C API.
pub fn init_taxonomy(filename: &str) -> io::Result<Taxonomy> {
    let mut taxonomy = Taxonomy::from_file(filename, false)?;
    taxonomy.generate_external_to_internal_id_map();
    Ok(taxonomy)
}

/// LCA in external (NCBI) ID space.
/// Translates both inputs to internal IDs, runs `lowest_common_ancestor`,
/// and translates the result back to its NCBI taxid.
pub fn get_lca(t: &Taxonomy, a: u64, b: u64) -> u64 {
    let internal_a = t.get_internal_id(a);
    let internal_b = t.get_internal_id(b);
    let internal_lca = t.lowest_common_ancestor(internal_a, internal_b);
    t.nodes()
        .get(internal_lca as usize)
        .map_or(0, |node| node.external_id)
}

/// Return the external (NCBI) taxid of the parent of `taxid`. Returns the external
/// id of node 0 (i.e. `0`) for the root, mirroring the C++ libtax helper.
pub fn get_parent_id(t: &Taxonomy, taxid: u64) -> u64 {
    let internal_taxid = t.get_internal_id(taxid);
    if internal_taxid == 0 {
        return 0;
    }
    let internal_parent = t.nodes()[internal_taxid as usize].parent_id;
    t.nodes()[internal_parent as usize].external_id
}

/// True iff `parent` is an ancestor of (or equal to) `child` in external-ID space.
pub fn is_ancestor_of(t: &Taxonomy, parent: u64, child: u64) -> bool {
    let internal_parent = t.get_internal_id(parent);
    let internal_child = t.get_internal_id(child);
    t.is_a_ancestor_of_b(internal_parent, internal_child)
}

/// Map an external NCBI taxid to its internal BFS-assigned ID, or `0` if unknown.
pub fn get_internal_taxid(t: &Taxonomy, external_id: u64) -> u64 {
    t.get_internal_id(external_id)
}

/// Return the rank string (e.g. `"species"`, `"genus"`) for a node by NCBI taxid.
pub fn get_rank(t: &Taxonomy, external_id: u64) -> &str {
    let internal_id = get_internal_taxid(t, external_id);
    if internal_id == 0 {
        return "";
    }
    t.rank_at_offset(t.nodes()[internal_id as usize].rank_offset)
}

/// Return the scientific name string for a node by NCBI taxid.
pub fn taxid_to_name(t: &Taxonomy, external_id: u64) -> &str {
    let internal_id = get_internal_taxid(t, external_id);
    if internal_id == 0 {
        return "";
    }
    t.name_at_offset(t.nodes()[internal_id as usize].name_offset)
}

/// Number of direct children of the given NCBI taxid in the Kraken taxonomy tree.
pub fn get_child_count(t: &Taxonomy, external_id: u64) -> u64 {
    let internal_id = get_internal_taxid(t, external_id);
    if internal_id == 0 {
        return 0;
    }
    t.nodes()[internal_id as usize].child_count
}

/// Fill up to `num_children` available output slots with the external IDs of `parent_taxid`'s
/// direct children. Children are stored in a contiguous block starting at
/// `first_child`, so we just read consecutive nodes and project to `external_id`.
pub fn get_child_taxids(
    t: &Taxonomy,
    parent_taxid: u64,
    child_taxids: &mut [u64],
    num_children: u64,
) {
    let internal_id = get_internal_taxid(t, parent_taxid);
    if internal_id == 0 {
        return;
    }
    let parent = t.node(internal_id);
    let count = parent.child_count.min(num_children) as usize;
    for (i, slot) in child_taxids.iter_mut().take(count).enumerate() {
        *slot = t.node(parent.first_child + i as u64).external_id;
    }
}

/// Free-function wrapper around `Taxonomy::write_to_disk` for the libtax-style API.
pub fn write_to_disk_libtax(t: &Taxonomy, filename: &str) -> io::Result<()> {
    t.write_to_disk(filename)
}

/// Parse a whitespace-separated `seqid<TAB>taxid` map file into `id_map`.
/// Ignore zero IDs. Reject malformed rows before mutating the caller's map.
pub fn read_id_to_taxon_map(id_map: &mut BTreeMap<String, u64>, filename: &str) -> io::Result<()> {
    id_map.extend(crate::build_db::read_id_to_taxon_map(filename)?);
    Ok(())
}

/// End-to-end "build a Kraken taxonomy from NCBI dumps" helper used by the libtax CLI.
/// Parses `names.dmp`/`nodes.dmp`, marks every taxid referenced in `seqid2taxid` (plus
/// its ancestors), then converts to Kraken's BFS-numbered binary format at `taxon_filename`.
pub fn generate_taxonomy_libtax(
    names: &str,
    nodes: &str,
    seqid2taxid: &str,
    taxon_filename: &str,
) -> io::Result<()> {
    crate::utilities::check_output_paths(
        &[nodes.into(), names.into(), seqid2taxid.into()],
        &[taxon_filename],
    )?;
    let mut ncbi_taxonomy = NCBITaxonomy::new(nodes, names)?;
    let mut id_map = BTreeMap::new();
    read_id_to_taxon_map(&mut id_map, seqid2taxid)?;
    for (_, taxid) in id_map {
        if taxid != 0 {
            ncbi_taxonomy.mark_node(taxid);
        }
    }
    ncbi_taxonomy.convert_to_kraken_taxonomy(taxon_filename)
}

/// Explicitly drop a taxonomy. In Rust this is the same as letting it go out of scope;
/// kept as a free function so libtax-style call sites (which mirror the original C API)
/// remain symmetric with `init_taxonomy`.
pub fn destroy_taxonomy(_t: Taxonomy) {}

#[cfg(test)]
mod tests {
    use super::*;

    /// Path to the vendored NCBI dump fixtures used by the taxonomy tests.
    fn test_data_dir() -> String {
        format!("{}/kraken2/data", env!("CARGO_MANIFEST_DIR"))
    }

    /// Build a taxonomy from the test fixtures and verify it is byte-identical to the
    /// C++-generated `taxo.k2d` reference. Guards on-disk compatibility.
    #[test]
    fn incomplete_taxonomy_returns_errors_in_both_modes() {
        let data = include_bytes!("../tests/reference/taxo.k2d");
        let file = tempfile::NamedTempFile::new().unwrap();
        for len in [0, 8, 31, 32, 55, data.len() - 1] {
            std::fs::write(file.path(), &data[..len]).unwrap();
            for mapped in [false, true] {
                assert!(Taxonomy::from_file(file.path().to_str().unwrap(), mapped).is_err());
            }
        }
    }

    #[test]
    fn scientific_names_cannot_split_report_rows() {
        let dir = tempfile::tempdir().unwrap();
        let nodes = dir.path().join("nodes.dmp");
        let names = dir.path().join("names.dmp");
        let binary = dir.path().join("taxo.k2d");
        std::fs::write(&nodes, "1\t|\t1\t|\tno rank\t|\n").unwrap();
        let reference = include_bytes!("../tests/reference/taxo.k2d");
        let root = reference.windows(5).position(|w| w == b"root\0").unwrap();
        for separator in ['\t', '\r', '\n'] {
            std::fs::write(
                &names,
                format!("1\t|\tr{separator}ot\t|\t\t|\tscientific name\t|\n"),
            )
            .unwrap();
            assert!(NCBITaxonomy::new(nodes.to_str().unwrap(), names.to_str().unwrap()).is_err());
            let mut data = *reference;
            data[root + 1] = separator as u8;
            std::fs::write(&binary, data).unwrap();
            for mapped in [false, true] {
                assert!(Taxonomy::from_file(binary.to_str().unwrap(), mapped).is_err());
            }
        }
    }

    #[test]
    fn scientific_names_are_unique_per_dump_and_first_partition_wins() {
        let dir = tempfile::tempdir().unwrap();
        let nodes = dir.path().join("nodes.dmp");
        let names = dir.path().join("names.dmp");
        let nodes = nodes.to_str().unwrap();
        let names = names.to_str().unwrap();
        std::fs::write(nodes, "1\t|\t1\t|\tno rank\t|\n").unwrap();
        let row = |name| format!("1\t|\t{name}\t|\t\t|\tscientific name\t|\n");
        let a = row("first");
        let b = row("other");
        std::fs::write(names, format!("{a}{b}")).unwrap();
        assert!(NCBITaxonomy::new(nodes, names).is_err());
        std::fs::write(names, format!("{a}{a}")).unwrap();
        let mut tax = NCBITaxonomy::new(nodes, names).unwrap();
        std::fs::write(names, format!("{b}{b}")).unwrap();
        tax.extend_dump(nodes, names).unwrap();
        assert_eq!(tax.name_map[&1], "first");
        std::fs::write(names, format!("{b}{a}")).unwrap();
        assert!(tax.extend_dump(nodes, names).is_err());
    }

    #[test]
    fn rejects_invalid_dumps_and_disconnected_taxids() {
        let dir = tempfile::tempdir().unwrap();
        let nodes = dir.path().join("nodes.dmp");
        let names = dir.path().join("names.dmp");
        let load = || NCBITaxonomy::new(nodes.to_str().unwrap(), names.to_str().unwrap());
        std::fs::write(&names, "0\t|\troot\t|\t\t|\tscientific name\t|\n").unwrap();
        std::fs::write(&nodes, "bad\n").unwrap();
        assert!(load().is_err());
        std::fs::write(&nodes, "1\t|\t1\t|\tno rank\t|\n").unwrap();
        assert!(load().is_err());
        std::fs::write(&names, "1\t|\troot\t|\t\t|\tscientific name\t|\n").unwrap();
        let mut tax = load().unwrap();
        tax.mark_node(2);
        assert!(tax.to_kraken_taxonomy().is_err());
        std::fs::write(&nodes, "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n").unwrap();
        let mut tax = load().unwrap();
        tax.mark_node(2);
        let out = dir.path().join("taxo.k2d");
        std::fs::write(&out, b"old").unwrap();
        let error = tax
            .convert_to_kraken_taxonomy(out.to_str().unwrap())
            .unwrap_err();
        assert!(error
            .to_string()
            .contains("missing scientific name for taxid 2"));
        assert_eq!(std::fs::read(out).unwrap(), b"old");
        tax.name_map.insert(2, "   ".to_owned());
        assert!(tax.to_kraken_taxonomy().is_err());
    }

    #[test]
    fn empty_taxonomy_cannot_replace_existing_file() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();
        std::fs::write(path, b"old").unwrap();
        assert_eq!(
            Taxonomy::new().write_to_disk(path).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(std::fs::read(path).unwrap(), b"old");
    }

    #[cfg(unix)]
    #[test]
    fn taxonomy_writer_respects_active_mapping() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let data = include_bytes!("../tests/reference/taxo.k2d");
        std::fs::write(file.path(), data).unwrap();
        let path = file.path().to_str().unwrap();
        let mapping = MMapFile::open_read_only(path).unwrap();
        let tax = Taxonomy::from_file(path, true).unwrap();
        assert!(tax.write_to_disk(path).is_err());
        assert_eq!(std::fs::read(path).unwrap(), data);
        drop(mapping);
        tax.write_to_disk(path).unwrap();
    }

    #[test]
    fn rejects_invalid_taxonomy_labels_and_external_ids() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let reference = include_bytes!("../tests/reference/taxo.k2d");
        for (offset, value) in [
            (32 + 40, 9),
            (32 + 112 + 40, 0),
            (32 + 112 + 40, 1),
            (32 + 56 + 24, 1),
            (32 + 112 + 24, 0), // second node cannot reuse root's name
            (32 + 56 + 32, 1),
            (reference.len() - 1, 1),
        ] {
            let mut data = *reference;
            if offset == reference.len() - 1 {
                data[offset] = value;
            } else {
                data[offset..offset + 8].copy_from_slice(&u64::from(value).to_le_bytes());
            }
            std::fs::write(file.path(), data).unwrap();
            for mapped in [false, true] {
                assert!(Taxonomy::from_file(file.path().to_str().unwrap(), mapped).is_err());
            }
        }
    }

    #[test]
    fn embedded_nul_cannot_shorten_a_binary_name() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let mut data = *include_bytes!("../tests/reference/taxo.k2d");
        let root = data.windows(5).position(|w| w == b"root\0").unwrap();
        data[root + 2] = 0;
        std::fs::write(file.path(), data).unwrap();
        for mapped in [false, true] {
            assert!(Taxonomy::from_file(file.path().to_str().unwrap(), mapped).is_err());
        }
    }

    #[test]
    fn rejects_inconsistent_tree_links() {
        let file = tempfile::NamedTempFile::new().unwrap();
        for offset in [32 + 56 + 8, 32 + 56 + 16, 32 + 112] {
            let mut data = *include_bytes!("../tests/reference/taxo.k2d");
            data[offset..offset + 8].copy_from_slice(&u64::MAX.to_le_bytes());
            std::fs::write(file.path(), data).unwrap();
            for mapped in [false, true] {
                assert!(Taxonomy::from_file(file.path().to_str().unwrap(), mapped).is_err());
            }
        }
    }

    #[test]
    fn test_taxonomy_roundtrip_matches_reference() {
        // Compare against C++-generated reference file
        let ref_path = format!("{}/tests/reference/taxo.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            eprintln!("Skipping: reference data not available");
            return;
        }

        let data_dir = test_data_dir();
        let nodes_file = format!("{}/nodes.dmp", data_dir);
        let names_file = format!("{}/names.dmp", data_dir);

        let tmp_dir = tempfile::tempdir().unwrap();
        let seqid2taxid = tmp_dir.path().join("seqid2taxid.map");
        let rust_taxo_file = tmp_dir.path().join("rust_taxo.k2d");

        // Create same seqid2taxid map used for reference generation
        let ref_map = format!(
            "{}/tests/reference/seqid2taxid.map",
            env!("CARGO_MANIFEST_DIR")
        );
        std::fs::copy(&ref_map, &seqid2taxid).unwrap();

        // Generate via Rust
        let mut ncbi_tax = NCBITaxonomy::new(&nodes_file, &names_file).unwrap();
        let map_file = BufReader::new(File::open(&seqid2taxid).unwrap());
        for line in map_file.lines() {
            let line = line.unwrap();
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() >= 2 {
                if let Ok(taxid) = parts[1].parse::<u64>() {
                    if taxid != 0 {
                        ncbi_tax.mark_node(taxid);
                    }
                }
            }
        }
        ncbi_tax
            .convert_to_kraken_taxonomy(rust_taxo_file.to_str().unwrap())
            .unwrap();

        // Compare against C++ reference
        let ref_bytes = std::fs::read(&ref_path).unwrap();
        let rust_bytes = std::fs::read(&rust_taxo_file).unwrap();
        assert_eq!(
            ref_bytes.len(),
            rust_bytes.len(),
            "Taxonomy size mismatch: ref={}, rust={}",
            ref_bytes.len(),
            rust_bytes.len()
        );
        assert_eq!(
            ref_bytes, rust_bytes,
            "Taxonomy files differ from C++ reference"
        );
    }

    /// Sanity-check the core LCA invariants: identity under the 0 sentinel, reflexivity,
    /// root-dominance, and ancestor-resolution against the reference taxonomy.
    #[test]
    fn test_taxonomy_lca() {
        // Load reference taxonomy and test LCA properties
        let ref_path = format!("{}/tests/reference/taxo.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            eprintln!("Skipping: reference data not available");
            return;
        }

        let mut tax = Taxonomy::from_file(&ref_path, false).unwrap();
        tax.generate_external_to_internal_id_map();

        // LCA(x, 0) = x, LCA(0, x) = x
        assert_eq!(tax.lowest_common_ancestor(1, 0), 1);
        assert_eq!(tax.lowest_common_ancestor(0, 1), 1);
        assert_eq!(tax.lowest_common_ancestor(0, 0), 0);

        // LCA(x, x) = x
        for i in 1..tax.node_count().min(20) as u64 {
            assert_eq!(tax.lowest_common_ancestor(i, i), i);
        }

        // LCA(root, anything) = root
        for i in 1..tax.node_count().min(20) as u64 {
            assert_eq!(tax.lowest_common_ancestor(1, i), 1);
        }

        // LCA(child, parent) = parent
        for i in 2..tax.node_count().min(20) as u64 {
            let parent = tax.node(i).parent_id;
            assert_eq!(tax.lowest_common_ancestor(i, parent), parent);
        }
    }

    /// Exercise the libtax-style free-function helpers (`get_lca`, `get_parent_id`,
    /// `taxid_to_name`, etc.) against the reference taxonomy.
    #[test]
    fn test_libtax_helpers() {
        let ref_path = format!("{}/tests/reference/taxo.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            eprintln!("Skipping: reference data not available");
            return;
        }

        let tax = init_taxonomy(&ref_path).unwrap();
        assert_eq!(get_lca(&tax, 1, 1), 1);
        assert_eq!(get_parent_id(&tax, 1), 0);
        assert!(is_ancestor_of(&tax, 1, 1));
        assert_eq!(get_internal_taxid(&tax, 1), 1);
        assert!(!get_rank(&tax, 1).is_empty());
        assert!(!taxid_to_name(&tax, 1).is_empty());
        let _ = get_child_count(&tax, 1);
    }

    #[test]
    fn libtax_handles_missing_ids_and_partial_child_buffers() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d");
        let tax = init_taxonomy(path).unwrap();
        for tree in [&tax, &Taxonomy::new()] {
            assert_eq!(taxid_to_name(tree, u64::MAX), "");
            assert_eq!(get_rank(tree, u64::MAX), "");
            assert_eq!(get_parent_id(tree, u64::MAX), 0);
            assert_eq!(get_child_count(tree, u64::MAX), 0);
            assert_eq!(get_lca(tree, u64::MAX, u64::MAX), 0);
        }
        let count = get_child_count(&tax, 1);
        assert!(count > 0);
        let mut children = vec![0; count as usize + 1];
        get_child_taxids(&tax, 1, &mut children, count + 1);
        assert_eq!(children[count as usize], 0);
        let mut first = [0];
        get_child_taxids(&tax, 1, &mut first, count + 1);
        assert_eq!(first[0], children[0]);
    }

    /// Verify the seqid-to-taxid map parser (including the zero-taxid skip) and the
    /// `get_child_taxids` walker over a node's contiguous child block.
    #[test]
    fn test_read_id_to_taxon_map_and_get_child_taxids() {
        let tmp_dir = tempfile::tempdir().unwrap();
        let map_path = tmp_dir.path().join("seqid2taxid.map");
        std::fs::write(&map_path, "seq1\t10\nseq2 0\nseq3\t20\n").unwrap();

        let mut id_map = BTreeMap::new();
        read_id_to_taxon_map(&mut id_map, map_path.to_str().unwrap()).unwrap();
        assert_eq!(id_map.get("seq1"), Some(&10));
        assert!(!id_map.contains_key("seq2"));
        assert_eq!(id_map.get("seq3"), Some(&20));
        std::fs::write(&map_path, "seq4\t22\nseq5\tbroken\n").unwrap();
        assert!(read_id_to_taxon_map(&mut id_map, map_path.to_str().unwrap()).is_err());
        assert!(!id_map.contains_key("seq4"));

        let ref_path = format!("{}/tests/reference/taxo.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            eprintln!("Skipping taxonomy child test: reference data not available");
            return;
        }

        let tax = init_taxonomy(&ref_path).unwrap();
        let child_count = get_child_count(&tax, 1);
        let mut child_taxids = vec![0u64; child_count as usize];
        get_child_taxids(&tax, 1, &mut child_taxids, child_count);
        assert_eq!(child_taxids.len(), child_count as usize);
    }
}

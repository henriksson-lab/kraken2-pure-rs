use std::collections::BTreeMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, IsTerminal, Write};

use crate::compact_hash::CompactHashTable;
use crate::hash::murmurhash3;
use crate::minimizer::MinimizerScanner;
use crate::seq::BatchSequenceReader;
use crate::taxonomy::{NCBITaxonomy, Taxonomy};
use crate::types::*;

mod gtdb;
mod partitions;

pub(crate) use gtdb::{build_gtdb, check_mirror_log, GtdbOptions, DEFAULT_SERVER as GTDB_SERVER};
pub(crate) use partitions::{build_prepared, check_build_log, library_files, uncompressed_name};

/// Options for database building.
#[derive(Clone)]
pub struct BuildOptions {
    pub id_to_taxon_map_filename: String,
    pub ncbi_taxonomy_directory: String,
    pub hashtable_filename: String,
    pub options_filename: String,
    pub taxonomy_filename: String,
    pub block_size: usize,
    pub subblock_size: usize,
    pub requested_bits_for_taxid: usize,
    pub cht_cell_size: usize,
    pub num_threads: usize,
    pub input_is_protein: bool,
    pub k: usize,
    pub l: usize,
    pub capacity: usize,
    pub maximum_capacity: usize,
    pub spaced_seed_mask: u64,
    pub toggle_mask: u64,
    /// Calculated from the requested and maximum capacities on each build.
    pub min_clear_hash_value: u64,
    pub deterministic_build: bool,
}

impl Default for BuildOptions {
    fn default() -> Self {
        BuildOptions {
            id_to_taxon_map_filename: String::new(),
            ncbi_taxonomy_directory: String::new(),
            hashtable_filename: String::new(),
            options_filename: String::new(),
            taxonomy_filename: String::new(),
            block_size: 10 * 1024 * 1024,
            subblock_size: 1024,
            requested_bits_for_taxid: 0,
            cht_cell_size: 32,
            num_threads: 1,
            input_is_protein: false,
            k: 0,
            l: 0,
            capacity: 0,
            maximum_capacity: 0,
            spaced_seed_mask: DEFAULT_SPACED_SEED_MASK,
            toggle_mask: DEFAULT_TOGGLE_MASK,
            min_clear_hash_value: 0,
            deterministic_build: true,
        }
    }
}

/// Extract NCBI sequence IDs from a FASTA header. NCBI's non-redundant
/// databases pack multiple accessions onto one header line, separated by
/// 0x01 bytes; this returns every sequence ID found, not just the first.
/// IDs end at the first whitespace character after each delimiter.
pub fn extract_ncbi_sequence_ids(header: &str) -> Vec<String> {
    sequence_ids(header, "").map(str::to_owned).collect()
}

// kseq splits the first description from the header. Further NCBI IDs
// can follow a control-A delimiter anywhere in that description.
pub(crate) fn sequence_ids<'a>(header: &'a str, comment: &'a str) -> impl Iterator<Item = &'a str> {
    header
        .split('\x01')
        .chain(comment.split('\x01').skip(1))
        .filter_map(|field| {
            field
                .split(|c: char| c.is_ascii_whitespace() || c == '\x0b')
                .next()
        })
        .filter(|id| !id.is_empty())
}

/// Read a seqid-to-taxon mapping file.
pub fn read_id_to_taxon_map(filename: &str) -> io::Result<BTreeMap<String, TaxId>> {
    let mut id_map = BTreeMap::new();
    let file = BufReader::new(File::open(filename)?);
    for (i, line) in file.lines().enumerate() {
        let line = line?;
        // Match the ASCII delimiters used for FASTA identifiers. In
        // particular, a nonbreaking space is part of the identifier.
        let mut fields = line
            .split(|c: char| c.is_ascii_whitespace() || c == '\x0b')
            .filter(|field| !field.is_empty());
        let Some(id) = fields.next() else {
            continue;
        };
        let taxid = fields.next().and_then(|s| s.parse::<TaxId>().ok());
        // Lookup emits a literal '#' ID as "#\t<taxid>". Preserve ordinary
        // space-separated comments even when they start with a number.
        if (id == "#" && !line.starts_with("#\t")) || (id.starts_with('#') && taxid.is_none()) {
            continue;
        }
        let taxid = taxid.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid taxid in {filename} at line {}", i + 1),
            )
        })?;
        if taxid != 0
            && id_map
                .insert(id.to_owned(), taxid)
                .is_some_and(|previous| previous != taxid)
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "conflicting taxids for {id:?} in {filename} at line {}",
                    i + 1
                ),
            ));
        }
    }
    Ok(id_map)
}

/// Generate taxonomy from NCBI dumps and a seqid-to-taxon map.
pub fn generate_taxonomy(
    ncbi_dir: &str,
    id_map: &BTreeMap<String, TaxId>,
    output_filename: &str,
) -> io::Result<()> {
    let nodes_file = format!("{}/nodes.dmp", ncbi_dir);
    let names_file = format!("{}/names.dmp", ncbi_dir);

    crate::utilities::check_output_paths(
        &[nodes_file.clone(), names_file.clone()],
        &[output_filename],
    )?;
    let mut ncbi_tax = NCBITaxonomy::new(&nodes_file, &names_file)?;
    for &taxid in id_map.values() {
        if taxid != 0 {
            ncbi_tax.mark_node(taxid);
        }
    }
    ncbi_tax.convert_to_kraken_taxonomy(output_filename)
}

/// Set the value associated with `minimizer` in the hash table to the LCA of the
/// existing value and `taxid`. Retries `compare_and_set` in a loop, folding any
/// concurrent update into the running LCA so the final stored taxon is the LCA
/// of all writers.
pub fn set_minimizer_lca(
    hash: &CompactHashTable,
    minimizer: u64,
    taxid: HValue,
    taxonomy: &Taxonomy,
) -> io::Result<()> {
    if (taxid == 0 || taxid as usize >= taxonomy.node_count()) && !hash.is_read_only() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid internal taxon for minimizer",
        ));
    }
    let mut old_value: HValue = 0;
    let mut new_value = taxid;
    while !hash.try_compare_and_set(minimizer, new_value, &mut old_value)? {
        if old_value as usize >= taxonomy.node_count() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "hash taxon outside taxonomy",
            ));
        }
        new_value = taxonomy.lowest_common_ancestor(new_value as u64, old_value as u64) as HValue;
    }
    Ok(())
}

/// Deterministic per-sequence processing. The sequence is split into overlapping
/// blocks (overlap = k-1) and each block into overlapping subblocks. Subblock
/// minimizers are collected in parallel. Inserting in zone order and
/// then key order makes collision resolution independent of scheduling.
fn process_sequence_deterministic(
    seq: &str,
    taxid: HValue,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    opts: &BuildOptions,
    pool: Option<&rayon::ThreadPool>,
) -> io::Result<()> {
    use rayon::prelude::*;
    use std::collections::BTreeSet;

    const SET_CT: usize = 256;
    let scanner = || {
        MinimizerScanner::new(
            opts.k as isize,
            opts.l as isize,
            opts.spaced_seed_mask,
            !opts.input_is_protein,
            opts.toggle_mask,
            CURRENT_REVCOM_VERSION,
        )
    };
    for j in (0..seq.len()).step_by(opts.block_size) {
        let block_start = j;
        let block_finish = j
            .saturating_add(opts.block_size)
            .saturating_add(opts.k - 1)
            .min(seq.len());

        let gather = |scanner: &mut MinimizerScanner,
                      sub_start: usize,
                      insert: &mut dyn FnMut(usize, u64)| {
            let sub_finish = sub_start
                .saturating_add(opts.subblock_size)
                .saturating_add(opts.k - 1)
                .min(block_finish);
            scanner.load_sequence(seq, sub_start, sub_finish);
            let mut previous = None;
            while let Some(minimizer) = scanner.next_minimizer() {
                if scanner.is_ambiguous() || previous == Some(minimizer) {
                    continue;
                }
                previous = Some(minimizer);
                let hc = murmurhash3(minimizer);
                if opts.min_clear_hash_value != 0 && hc < opts.min_clear_hash_value {
                    continue;
                }
                let zone = (hc % SET_CT as u64) as usize;
                insert(zone, minimizer);
            }
        };
        let starts = block_start..block_finish;
        let minimizer_sets = if let Some(pool) = pool.filter(|_| starts.len() > opts.subblock_size)
        {
            let zones: Vec<_> = (0..SET_CT)
                .map(|_| parking_lot::Mutex::new(BTreeSet::new()))
                .collect();
            pool.install(|| {
                starts
                    .into_par_iter()
                    .step_by(opts.subblock_size)
                    .for_each_init(scanner, |scan, start| {
                        gather(scan, start, &mut |zone, key| {
                            zones[zone].lock().insert(key);
                        });
                    });
            });
            zones
                .into_iter()
                .map(parking_lot::Mutex::into_inner)
                .collect::<Vec<_>>()
        } else {
            let mut zones = vec![BTreeSet::new(); SET_CT];
            let mut scan = scanner();
            for start in starts.step_by(opts.subblock_size) {
                gather(&mut scan, start, &mut |zone, key| {
                    zones[zone].insert(key);
                });
            }
            zones
        };
        for minimizer in minimizer_sets.into_iter().flatten() {
            set_minimizer_lca(hash, minimizer, taxid, taxonomy)?;
        }
    }
    Ok(())
}

/// Fast (nondeterministic) sequence processing: scans `seq` for minimizers and
/// merges each into the hash table directly via `compare_and_set` + LCA, with no
/// safe-prefix arbitration. Faster than the deterministic path but the resulting
/// database depends on thread scheduling.
fn process_sequence_fast(
    seq: &str,
    taxid: HValue,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    scanner: &mut MinimizerScanner,
    min_clear_hash_value: u64,
) -> io::Result<()> {
    scanner.load_sequence(seq, 0, usize::MAX);
    while let Some(minimizer) = scanner.next_minimizer() {
        if scanner.is_ambiguous() {
            continue;
        }
        if min_clear_hash_value != 0 && murmurhash3(minimizer) < min_clear_hash_value {
            continue;
        }
        set_minimizer_lca(hash, minimizer, taxid, taxonomy)?;
    }
    Ok(())
}

fn sequence_taxid(
    sequence: &Sequence,
    id_to_taxon_map: &BTreeMap<String, TaxId>,
    taxonomy: &Taxonomy,
) -> TaxId {
    sequence_ids(&sequence.header, &sequence.comment)
        .filter_map(|seqid| id_to_taxon_map.get(seqid).copied())
        .filter(|&external| external != 0)
        .fold(0, |taxon, external| {
            taxonomy.lowest_common_ancestor(taxon, taxonomy.get_internal_id(external))
        })
}

struct BuildLog<'a> {
    output: &'a mut dyn Write,
    terminal: bool,
}

impl BuildLog<'_> {
    fn progress(&mut self, records: u64, letters: u64, protein: bool) -> io::Result<()> {
        if self.terminal {
            write!(
                self.output,
                "\rProcessed {records} sequences ({letters} {})...",
                if protein { "aa" } else { "bp" }
            )?;
        }
        Ok(())
    }

    fn completed(&mut self, records: u64, letters: u64, protein: bool) -> io::Result<()> {
        if self.terminal {
            write!(self.output, "\r")?;
        }
        writeln!(
            self.output,
            "Completed processing of {records} sequences, {letters} {}",
            if protein { "aa" } else { "bp" }
        )
    }
}

/// A quick but nondeterministic build: streams sequences in block-sized chunks
/// from stdin, resolves each header's taxid via the seqid-to-taxon map (LCA-ing
/// multiple IDs from non-redundant headers), and dispatches to the fast
/// minimizer-insertion path.
fn process_sequences_fast(
    opts: &BuildOptions,
    id_to_taxon_map: &BTreeMap<String, TaxId>,
    kraken_index: &CompactHashTable,
    taxonomy: &Taxonomy,
    mut reader: BatchSequenceReader,
    pool: Option<&rayon::ThreadPool>,
    log: &mut BuildLog<'_>,
) -> io::Result<u64> {
    use rayon::prelude::*;

    let mut processed_seq_ct = 0u64;
    let mut processed_ch_ct = 0u64;
    let make_scanner = || {
        MinimizerScanner::new(
            opts.k as isize,
            opts.l as isize,
            opts.spaced_seed_mask,
            !opts.input_is_protein,
            opts.toggle_mask,
            CURRENT_REVCOM_VERSION,
        )
    };
    let process =
        |scanner: &mut MinimizerScanner, mut sequence: Sequence| -> io::Result<(u64, u64)> {
            let taxid = sequence_taxid(&sequence, id_to_taxon_map, taxonomy);
            if taxid == 0 {
                return Ok((0, 0));
            }
            if opts.input_is_protein && !sequence.seq.is_empty() && !sequence.seq.ends_with('*') {
                sequence.seq.push('*');
            }
            process_sequence_fast(
                &sequence.seq,
                taxid as HValue,
                kraken_index,
                taxonomy,
                scanner,
                opts.min_clear_hash_value,
            )?;
            Ok((1, sequence.seq.len() as u64))
        };
    let sum =
        |(records_a, bases_a), (records_b, bases_b)| (records_a + records_b, bases_a + bases_b);
    let mut scanner = make_scanner();
    while reader.load_input_block(opts.block_size) {
        let (records, bases) = if let Some(pool) = pool {
            let sequences: Vec<_> = std::iter::from_fn(|| reader.take_sequence()).collect();
            pool.install(|| {
                sequences
                    .into_par_iter()
                    .map_init(make_scanner, process)
                    .try_reduce(|| (0, 0), |a, b| Ok(sum(a, b)))
            })?
        } else {
            std::iter::from_fn(|| reader.take_sequence())
                .map(|sequence| process(&mut scanner, sequence))
                .try_fold((0, 0), |a, b| b.map(|record| sum(a, record)))?
        };
        processed_seq_ct += records;
        processed_ch_ct += bases;
        log.progress(processed_seq_ct, processed_ch_ct, opts.input_is_protein)?;
    }
    reader.finish()?;
    log.completed(processed_seq_ct, processed_ch_ct, opts.input_is_protein)?;
    Ok(processed_seq_ct)
}

/// Slightly slower but deterministic build path: streams sequences in
/// block-sized chunks, resolves header taxids, and dispatches to the
/// ordered minimizer insertion routine so output is
/// independent of thread count.
fn process_sequences(
    opts: &BuildOptions,
    id_to_taxon_map: &BTreeMap<String, TaxId>,
    kraken_index: &CompactHashTable,
    taxonomy: &Taxonomy,
    mut reader: BatchSequenceReader,
    pool: Option<&rayon::ThreadPool>,
    log: &mut BuildLog<'_>,
) -> io::Result<u64> {
    let mut processed_seq_ct = 0u64;
    let mut processed_ch_ct = 0u64;

    while reader.load_input_block(opts.block_size) {
        while let Some(sequence) = reader.next_sequence() {
            let taxid = sequence_taxid(sequence, id_to_taxon_map, taxonomy);
            if taxid != 0 {
                let mut seq = sequence.seq.clone();
                if opts.input_is_protein && !seq.is_empty() && !seq.ends_with('*') {
                    seq.push('*');
                }
                process_sequence_deterministic(
                    &seq,
                    taxid as HValue,
                    kraken_index,
                    taxonomy,
                    opts,
                    pool,
                )?;
                processed_seq_ct += 1;
                processed_ch_ct += seq.len() as u64;
            }
        }
        log.progress(processed_seq_ct, processed_ch_ct, opts.input_is_protein)?;
    }
    reader.finish()?;
    log.completed(processed_seq_ct, processed_ch_ct, opts.input_is_protein)?;
    Ok(processed_seq_ct)
}

/// Parse `build_db` command-line arguments into `opts`, validating mutually
/// exclusive flags, required parameters, and the relationships between `k`/`l`
/// and block/subblock sizes. Mirrors the original `getopt`-based parser.
fn parse_command_line(args: &[String], opts: &mut BuildOptions) -> io::Result<()> {
    let args = crate::utilities::expand_options(args, "BbCrpHmnotSTklcM", &[])?;
    let host_size = |sig: i64| {
        usize::try_from(sig).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "build parameter exceeds host limits",
            )
        })
    };
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "-?" => return Err(crate::cli::help_requested(usage(0))),
            "-B" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -B value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidInput, "must have positive block size")
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "must have positive block size",
                    ));
                }
                opts.block_size = host_size(sig)?;
            }
            "-b" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -b value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "must have positive subblock size",
                        )
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "must have positive subblock size",
                    ));
                }
                opts.subblock_size = host_size(sig)?;
            }
            "-C" => {
                i += 1;
                opts.cht_cell_size = match args.get(i).map(String::as_str) {
                    Some("32") => 32,
                    Some("40") => 40,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "CHT cell size should be either 32 or 40 bits",
                        ))
                    }
                };
            }
            "-r" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -r value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "can't have negative bit storage",
                        )
                    })?;
                if sig < 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "can't have negative bit storage",
                    ));
                }
                if sig > 31 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "can't have more than 31 bits of storage for taxid",
                    ));
                }
                opts.requested_bits_for_taxid = host_size(sig)?;
            }
            "-p" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -p value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "can't have negative number of threads",
                        )
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "can't have negative number of threads",
                    ));
                }
                opts.num_threads = host_size(sig)?;
                if opts.num_threads > rayon::max_num_threads() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "thread count exceeds Rayon limit",
                    ));
                }
            }
            "-H" => {
                i += 1;
                opts.hashtable_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-m" => {
                i += 1;
                opts.id_to_taxon_map_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-n" => {
                i += 1;
                opts.ncbi_taxonomy_directory = args.get(i).cloned().unwrap_or_default();
            }
            "-o" => {
                i += 1;
                opts.options_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-t" => {
                i += 1;
                opts.taxonomy_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-S" => {
                i += 1;
                opts.spaced_seed_mask =
                    u64::from_str_radix(args.get(i).map(String::as_str).unwrap_or(""), 2).map_err(
                        |_| io::Error::new(io::ErrorKind::InvalidInput, "invalid spaced seed mask"),
                    )?;
            }
            "-T" => {
                i += 1;
                opts.toggle_mask =
                    u64::from_str_radix(args.get(i).map(String::as_str).unwrap_or(""), 2).map_err(
                        |_| io::Error::new(io::ErrorKind::InvalidInput, "invalid toggle mask"),
                    )?;
            }
            "-k" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -k value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidInput, "k must be positive integer")
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "k must be positive integer",
                    ));
                }
                opts.k = host_size(sig)?;
            }
            "-l" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -l value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(io::ErrorKind::InvalidInput, "l must be positive integer")
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "l must be positive integer",
                    ));
                }
                if sig > 31 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "l must be no more than 31",
                    ));
                }
                opts.l = host_size(sig)?;
            }
            "-c" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -c value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "capacity must be positive integer",
                        )
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "capacity must be positive integer",
                    ));
                }
                opts.capacity = host_size(sig)?;
            }
            "-M" => {
                i += 1;
                let sig = args
                    .get(i)
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing -M value"))?
                    .parse::<i64>()
                    .map_err(|_| {
                        io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "max capacity must be positive integer",
                        )
                    })?;
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "max capacity must be positive integer",
                    ));
                }
                opts.maximum_capacity = host_size(sig)?;
            }
            "-F" => opts.deterministic_build = false,
            "-X" => opts.input_is_protein = true,
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown option: {other}"),
                ))
            }
        }
        i += 1;
    }

    if opts.spaced_seed_mask != DEFAULT_SPACED_SEED_MASK {
        crate::utilities::expand_spaced_seed_mask(
            &mut opts.spaced_seed_mask,
            if opts.input_is_protein {
                BITS_PER_CHAR_PRO as i32
            } else {
                BITS_PER_CHAR_DNA as i32
            },
        );
    }
    if opts.hashtable_filename.is_empty()
        || opts.id_to_taxon_map_filename.is_empty()
        || opts.ncbi_taxonomy_directory.is_empty()
        || opts.options_filename.is_empty()
        || opts.taxonomy_filename.is_empty()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing mandatory filename parameter",
        ));
    }
    if opts.k == 0 || opts.l == 0 || opts.capacity == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing mandatory integer parameter",
        ));
    }
    if opts.k < opts.l {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "k cannot be less than l",
        ));
    }
    crate::minimizer::validate_lengths(opts.k, opts.l, !opts.input_is_protein)?;
    if opts.block_size < opts.subblock_size {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "block size cannot be less than subblock size",
        ));
    }
    if opts.maximum_capacity > opts.capacity {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "maximum capacity option shouldn't specify larger capacity than normal",
        ));
    }

    Ok(())
}

fn new_hash_table(
    capacity: usize,
    cell_size: usize,
    taxid_bits: usize,
) -> io::Result<CompactHashTable> {
    if !matches!(cell_size, 32 | 40) || !(1..=31).contains(&taxid_bits) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "unsupported compact hash table cell or taxid width",
        ));
    }
    // RC2 reconstructs 40-bit cells' key fragments with signed 32-bit
    // intermediates. At least nine value bits keep the key within 31 bits,
    // so the C++ reader can interpret databases written by this builder.
    let taxid_bits = if cell_size == 40 {
        taxid_bits.max(9)
    } else {
        taxid_bits
    };
    CompactHashTable::try_new(capacity, cell_size - taxid_bits, taxid_bits)
}

/// Return the build_db usage text. The `exit_code` argument is preserved for
/// API parity with the original C++ entry point but is unused here — callers
/// surface the string through a normal error path.
fn usage(_exit_code: i32) -> String {
    [
        "Usage: build_db <options>",
        "",
        "Options (*mandatory):",
        "* -H FILENAME   Kraken 2 hash table filename",
        "* -m FILENAME   Sequence ID to taxon map filename",
        "* -t FILENAME   Kraken 2 taxonomy filename",
        "* -n DIR        NCBI taxonomy directory name",
        "* -o FILENAME   Kraken 2 options filename",
        "* -k INT        Set length of k-mers",
        "* -l INT        Set length of minimizers",
        "* -c INT        Set capacity of hash table",
        "  -M INT        Set maximum capacity of hash table (MiniKraken)",
        "  -S BITSTRING  Spaced seed mask",
        "  -T BITSTRING  Minimizer toggle mask",
        "  -X            Input seqs. are proteins",
        "  -p INT        Number of threads",
        "  -F            Use fast, nondeterministic building method",
        "  -B INT        Read block size",
        "  -b INT        Read subblock size",
        "  -r INT        Bit storage requested for taxid",
        "  -C INT        Compact hash table cell width in bits (default: 32)",
    ]
    .join("\n")
}

/// CLI entry point for `build_db`: parses args, reads the seqid-to-taxon map,
/// generates and loads the taxonomy, sizes the compact hash table (honouring
/// `-M` MiniKraken subsampling), drives the deterministic or fast build over
/// stdin sequences, and writes `hash.k2d` and the IndexOptions file. Equivalent
/// to `main()` in the original `build_db.cc`.
pub fn build_db_main(args: &[String]) -> io::Result<()> {
    let mut opts = BuildOptions::default();
    parse_command_line(args, &mut opts)?;
    build_database(&mut opts)
}

/// Build the database from input sequences read from stdin.
pub fn build_database(opts: &mut BuildOptions) -> io::Result<()> {
    build_staged(opts, &[])
}

// Prepared builds already own a staging directory. Explicit output paths
// need one on each destination filesystem, including for the taxonomy
// generated before the first input record is read.
fn build_staged(opts: &mut BuildOptions, files: &[String]) -> io::Result<()> {
    use std::path::Path;
    let taxonomy = Path::new(&opts.ncbi_taxonomy_directory);
    let mut inputs = vec![
        opts.id_to_taxon_map_filename.clone(),
        taxonomy.join("nodes.dmp").to_string_lossy().into_owned(),
        taxonomy.join("names.dmp").to_string_lossy().into_owned(),
    ];
    if files.is_empty() {
        inputs.push("-".into());
    } else {
        inputs.extend_from_slice(files);
    }
    crate::utilities::check_output_paths(
        &inputs,
        &[
            &opts.taxonomy_filename,
            &opts.options_filename,
            &opts.hashtable_filename,
        ],
    )?;
    let mut pending = opts.clone();
    let mut stages = Vec::new();
    let mut outputs = Vec::new();
    let invalid = |msg| io::Error::new(io::ErrorKind::InvalidInput, msg);
    for (filename, allow_stream) in [
        (&mut pending.taxonomy_filename, false),
        (&mut pending.options_filename, true),
        (&mut pending.hashtable_filename, false),
    ] {
        if crate::utilities::is_stdout_path(filename) {
            if allow_stream {
                continue;
            }
            return Err(invalid("expected a regular database file"));
        }
        let path = Path::new(filename);
        if allow_stream
            && path
                .metadata()
                .is_ok_and(|meta| !meta.is_file() && !meta.is_dir())
        {
            continue;
        }
        let (target, _) = crate::utilities::staged_destination(path)?;
        let parent = target
            .parent()
            .ok_or_else(|| invalid("missing output directory"))?;
        let stage = tempfile::Builder::new()
            .prefix(".kraken-build-")
            .tempdir_in(parent)?;
        let staged = stage.path().join("data");
        *filename = staged
            .to_str()
            .ok_or_else(|| invalid("non-UTF-8 output path"))?
            .to_owned();
        outputs.push((staged, target));
        stages.push(stage);
    }
    build_database_from_files(
        &mut pending,
        files,
        &mut BuildLog {
            terminal: io::stderr().is_terminal(),
            output: &mut io::stderr(),
        },
    )?;
    crate::utilities::publish_paths(&outputs)?;
    opts.min_clear_hash_value = pending.min_clear_hash_value;
    Ok(())
}

fn build_database_from_files(
    opts: &mut BuildOptions,
    files: &[String],
    log: &mut BuildLog<'_>,
) -> io::Result<()> {
    crate::minimizer::validate_lengths(opts.k, opts.l, !opts.input_is_protein)?;
    if opts.block_size == 0
        || opts.subblock_size == 0
        || opts.subblock_size > opts.block_size
        || opts.capacity == 0
        || !(1..=rayon::max_num_threads()).contains(&opts.num_threads)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "require positive capacity, valid thread count and 0 < subblock size <= block size",
        ));
    }
    // Read ID-to-taxon map
    let id_map = read_id_to_taxon_map(&opts.id_to_taxon_map_filename)?;

    if id_map.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no mapped sequence IDs",
        ));
    }

    // Generate taxonomy
    generate_taxonomy(
        &opts.ncbi_taxonomy_directory,
        &id_map,
        &opts.taxonomy_filename,
    )?;
    writeln!(log.output, "Taxonomy parsed and converted.")?;

    // Load taxonomy
    let mut taxonomy = Taxonomy::from_file(&opts.taxonomy_filename, false)?;
    taxonomy.generate_external_to_internal_id_map();

    // Compute bits needed for taxid
    let mut bits_needed: usize = 1;
    while (1usize << bits_needed) < taxonomy.node_count() {
        bits_needed += 1;
    }
    if opts.requested_bits_for_taxid > 0 && bits_needed > opts.requested_bits_for_taxid {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "more bits required for storing taxid",
        ));
    }
    let bits_for_taxid = bits_needed.max(opts.requested_bits_for_taxid);

    // Handle maximum capacity (subsampling)
    let actual_capacity = if opts.maximum_capacity > 0 {
        if opts.maximum_capacity > opts.capacity {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "maximum capacity larger than requested capacity",
            ));
        }
        let frac = opts.maximum_capacity as f64 / opts.capacity as f64;
        opts.min_clear_hash_value = ((1.0 - frac) * u64::MAX as f64) as u64;
        opts.maximum_capacity
    } else {
        opts.min_clear_hash_value = 0;
        opts.capacity
    };

    let hash = new_hash_table(actual_capacity, opts.cht_cell_size, bits_for_taxid)?;
    writeln!(
        log.output,
        "CHT created with {} bits reserved for taxid.",
        hash.value_bits()
    )?;

    let pool = (opts.num_threads > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(opts.num_threads)
                .build()
        })
        .transpose()
        .map_err(io::Error::other)?;
    let process = if opts.deterministic_build {
        process_sequences
    } else {
        process_sequences_fast
    };
    let mut matched = false;
    if files.is_empty() {
        matched = process(
            opts,
            &id_map,
            &hash,
            &taxonomy,
            BatchSequenceReader::new(None)?,
            pool.as_ref(),
            log,
        )? > 0;
    } else {
        for file in files {
            matched |= process(
                opts,
                &id_map,
                &hash,
                &taxonomy,
                BatchSequenceReader::new(Some(file))?,
                pool.as_ref(),
                log,
            )? > 0;
        }
    }

    if !matched {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no input sequences matched the sequence ID map",
        ));
    }

    // Write outputs
    write!(log.output, "Writing data to disk... ")?;
    hash.write_table(&opts.hashtable_filename)?;

    let mut index_opts = IndexOptions::new();
    index_opts.k = opts.k;
    index_opts.l = opts.l;
    index_opts.spaced_seed_mask = opts.spaced_seed_mask;
    index_opts.toggle_mask = opts.toggle_mask;
    index_opts.dna_db = !opts.input_is_protein;
    index_opts.minimum_acceptable_hash_value = opts.min_clear_hash_value;
    index_opts.revcom_version = CURRENT_REVCOM_VERSION;

    index_opts.write_to_file(&opts.options_filename)?;
    writeln!(log.output, " complete.")?;

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standalone_build_preserves_all_outputs_on_failure() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path();
        let path = |name| db.join(name).to_str().unwrap().to_owned();
        std::fs::create_dir(db.join("other")).unwrap();
        std::fs::write(path("nodes.dmp"), "1\t|\t1\t|\tno rank\t|\n").unwrap();
        std::fs::write(
            path("names.dmp"),
            "1\t|\troot\t|\t\t|\tscientific name\t|\n",
        )
        .unwrap();
        std::fs::write(path("ids"), "a\t1\n").unwrap();
        let mut opts = BuildOptions {
            taxonomy_filename: path("taxo"),
            hashtable_filename: path("hash"),
            options_filename: path("other/opts"),
            ncbi_taxonomy_directory: path("."),
            id_to_taxon_map_filename: path("ids"),
            capacity: 1024,
            k: 5,
            l: 3,
            ..Default::default()
        };
        let files = [path("input")];
        let mut oversized = opts.clone();
        oversized.capacity = usize::MAX - 1;
        oversized.maximum_capacity = usize::MAX;
        assert!(build_staged(&mut oversized, &files)
            .unwrap_err()
            .to_string()
            .contains("maximum capacity larger"));
        for name in ["taxo", "hash", "other/opts"] {
            std::fs::write(path(name), "previous").unwrap();
        }
        for fast in [false, true] {
            opts.deterministic_build = !fast;
            for input in ["invalid FASTA\n", "", ">unknown\nACGTACGT\n"] {
                std::fs::write(&files[0], input).unwrap();
                assert!(build_staged(&mut opts, &files).is_err());
            }
        }
        for name in ["taxo", "hash", "other/opts"] {
            assert_eq!(std::fs::read(path(name)).unwrap(), b"previous");
        }
        std::fs::write(&files[0], ">a\nACGTACGT\n").unwrap();
        std::fs::hard_link(&files[0], path("input-alias")).unwrap();
        for name in ["ids", "nodes.dmp", "names.dmp", "input", "input-alias"] {
            let mut conflict = opts.clone();
            conflict.options_filename = path(name);
            let before = std::fs::read(path(name)).unwrap();
            assert!(build_staged(&mut conflict, &files).is_err());
            assert_eq!(std::fs::read(path(name)).unwrap(), before);
        }
        build_staged(&mut opts, &files).unwrap();
        assert!(
            CompactHashTable::from_file(&path("hash"), false)
                .unwrap()
                .size()
                > 0
        );
        assert_eq!(
            IndexOptions::read_from_file(&path("other/opts")).unwrap().k,
            5
        );
        assert_eq!(
            Taxonomy::from_file(&path("taxo"), false)
                .unwrap()
                .node_count(),
            2
        );
        opts.maximum_capacity = 512;
        build_staged(&mut opts, &files).unwrap();
        assert_ne!(opts.min_clear_hash_value, 0);
        opts.maximum_capacity = 0;
        build_staged(&mut opts, &files).unwrap();
        assert_eq!(opts.min_clear_hash_value, 0);
        assert_eq!(
            IndexOptions::read_from_file(&path("other/opts"))
                .unwrap()
                .minimum_acceptable_hash_value,
            0
        );
        let hash = CompactHashTable::new(13, 28, 4);
        let taxonomy = Taxonomy::from_file(&path("taxo"), false).unwrap();
        assert!(set_minimizer_lca(&hash, 42, 3, &taxonomy).is_err());
        assert_eq!(hash.get(42), 0);
        assert!(hash.compare_and_set(42, 3, &mut 0));
        assert!(set_minimizer_lca(&hash, 42, 1, &taxonomy).is_err());
        opts.options_filename = path("hash");
        assert!(build_staged(&mut opts, &files).is_err());
        std::fs::write(path("ids"), "a\t1\nb\tbad\n").unwrap();
        assert!(read_id_to_taxon_map(&path("ids")).is_err());
    }

    #[test]
    fn test_build_db_parse_command_line() {
        let args = vec![
            "build_db".to_string(),
            "-H".to_string(),
            "hash.k2d".to_string(),
            "-m".to_string(),
            "map.txt".to_string(),
            "-t".to_string(),
            "taxo.k2d".to_string(),
            "-n".to_string(),
            "taxonomy".to_string(),
            "-o".to_string(),
            "opts.k2d".to_string(),
            "-k".to_string(),
            "35".to_string(),
            "-l".to_string(),
            "15".to_string(),
            "-c".to_string(),
            "1000".to_string(),
            "-FXC40".to_string(),
        ];
        let mut opts = BuildOptions::default();
        parse_command_line(&args, &mut opts).unwrap();
        assert_eq!(opts.hashtable_filename, "hash.k2d");
        assert_eq!(opts.id_to_taxon_map_filename, "map.txt");
        assert_eq!(opts.taxonomy_filename, "taxo.k2d");
        assert_eq!(opts.ncbi_taxonomy_directory, "taxonomy");
        assert_eq!(opts.options_filename, "opts.k2d");
        assert_eq!(opts.k, 35);
        assert_eq!(opts.l, 15);
        assert_eq!(opts.capacity, 1000);
        assert_eq!(opts.cht_cell_size, 40);
        assert!(!opts.deterministic_build);
        assert!(opts.input_is_protein);
        let mut invalid = args;
        invalid.push(format!("-p{}", rayon::max_num_threads() + 1));
        assert!(parse_command_line(&invalid, &mut BuildOptions::default()).is_err());
        invalid.pop();
        invalid.push(format!("-k{}", usize::MAX as u128 + 6));
        assert!(parse_command_line(&invalid, &mut BuildOptions::default()).is_err());
        invalid.pop();
        invalid.push("-l16".to_string());
        assert!(parse_command_line(&invalid, &mut BuildOptions::default()).is_err());
    }

    #[test]
    fn sequence_id_map_rejects_conflicting_nonzero_taxids() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let name = file.path().to_str().unwrap();
        std::fs::write(name, "a\t7\na\t0\na\t7\n").unwrap();
        assert_eq!(read_id_to_taxon_map(name).unwrap()["a"], 7);
        std::fs::write(name, "a\t7\na\t0\na\t8\n").unwrap();
        let error = read_id_to_taxon_map(name).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("line 3"));
    }

    #[test]
    fn non_redundant_headers_preserve_utf8() {
        let file = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(
            file.path(),
            "# comment\n# 12 records\n#seqid\ttaxid\n#α\t7\nβ\u{a0}2\t8\n#\t42\n",
        )
        .unwrap();
        let map = read_id_to_taxon_map(file.path().to_str().unwrap()).unwrap();
        let ids = extract_ncbi_sequence_ids("#α first\x01β\u{a0}2 second");
        assert_eq!(map.len(), 3);
        assert_eq!(map["#"], 42);
        assert_eq!(map[&ids[0]], 7);
        assert_eq!(map[&ids[1]], 8);
        assert_eq!(
            extract_ncbi_sequence_ids("a desc\x01 not_an_id\x01b\x0bextra"),
            ["a", "b"]
        );
        let mut reader =
            BatchSequenceReader::from_reader(">α first\x01β second\nACGT\n".as_bytes());
        assert!(reader.load_batch(1));
        let record = reader.next_sequence().unwrap();
        assert_eq!(
            sequence_ids(&record.header, &record.comment).collect::<Vec<_>>(),
            ["α", "β"]
        );
        assert_eq!(extract_ncbi_sequence_ids("α first\x01β second"), ["α", "β"]);
    }

    #[test]
    fn subblock_boundaries_do_not_create_partial_windows() {
        let taxonomy = Taxonomy::from_file(
            concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d"),
            false,
        )
        .unwrap();
        let db = tempfile::tempdir().unwrap();
        let mut opts = BuildOptions {
            k: 9,
            l: 6,
            block_size: 103,
            subblock_size: 103,
            ..Default::default()
        };
        let mut seed = 137u64;
        let sequences: Vec<String> = (0..45)
            .map(|_| {
                (0..55)
                    .map(|_| {
                        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                        b"ACGT"[(seed >> 62) as usize] as char
                    })
                    .collect()
            })
            .collect();
        let build = |opts: &BuildOptions, pool: Option<&rayon::ThreadPool>| {
            let hash = CompactHashTable::new(5000, 30, 2);
            for seq in &sequences {
                process_sequence_deterministic(seq, 1, &hash, &taxonomy, opts, pool).unwrap();
            }
            let path = db.path().join("hash");
            hash.write_table(path.to_str().unwrap()).unwrap();
            std::fs::read(path).unwrap()
        };
        let whole = build(&opts, None);
        opts.subblock_size = 31;
        assert_eq!(build(&opts, None), whole);
        let workers = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        assert_eq!(build(&opts, Some(&workers)), whole);
    }

    #[test]
    fn test_build_db_usage() {
        let text = usage(0);
        assert!(text.contains("Usage: build_db <options>"));
        assert!(text.contains("* -H FILENAME"));
        assert!(text.contains("-F            Use fast, nondeterministic building method"));
    }
}

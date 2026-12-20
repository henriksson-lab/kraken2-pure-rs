use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};

use super::*;
use crate::estimate::{estimate_capacity_from_files, EstimateOptions};

#[path = "log_paths.rs"]
mod log_paths;
pub(crate) use log_paths::check_build_log;

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn selected_parts(db: &Path, selection: &str) -> io::Result<Vec<PathBuf>> {
    let root = db.canonicalize()?;
    let name = root
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| invalid("invalid parent database name"))?;
    let prefix = format!("{name}_part_");
    let mut available = BTreeMap::new();
    for entry in fs::read_dir(&root)? {
        let path = entry?.path();
        if let Some(number) = path
            .file_name()
            .and_then(|name| name.to_str())
            .and_then(|name| name.strip_prefix(&prefix))
            .and_then(|number| number.parse::<usize>().ok())
            .filter(|&number| number > 0)
        {
            if path.metadata()?.is_dir() && available.insert(number, path).is_some() {
                return Err(invalid(format!("duplicate database partition {number}")));
            }
        }
    }

    let mut selected = BTreeMap::new();
    let selection = selection.replace(' ', "");
    for range in selection.split(',') {
        if range == "all" {
            selected.extend(
                available
                    .iter()
                    .map(|(&number, path)| (number, path.clone())),
            );
            continue;
        }
        // RC2 accepts four inclusive range separators and open endpoints.
        // Intersect with available parts directly, even for very large bounds.
        let bounds = range
            .split_once("...")
            .or_else(|| range.split_once(".."))
            .or_else(|| range.split_once(['-', ':']));
        let (first, last) = if let Some((first, last)) = bounds {
            let parse = |value: &str, default| {
                if value.is_empty() {
                    Ok(default)
                } else {
                    value
                        .parse()
                        .map_err(|_| invalid(format!("invalid partition range {range:?}")))
                }
            };
            (parse(first, 1)?, parse(last, usize::MAX)?)
        } else {
            let number = range
                .parse()
                .map_err(|_| invalid(format!("invalid partition {range:?}")))?;
            (number, number)
        };
        if first == 0 || last < first {
            return Err(invalid(format!("invalid partition range {range:?}")));
        }
        if available.range(first..=last).next().is_none() {
            return Err(invalid(format!("no database partition matches {range:?}")));
        }
        selected.extend(
            available
                .range(first..=last)
                .map(|(&number, path)| (number, path.clone())),
        );
    }
    if selected.is_empty() {
        return Err(invalid(format!(
            "no {prefix} directories in {}",
            root.display()
        )));
    }
    Ok(selected.into_values().collect())
}

pub(crate) fn library_files(directory: &Path, paths: &mut Vec<PathBuf>) -> io::Result<()> {
    fn visit(
        directory: &Path,
        paths: &mut Vec<PathBuf>,
        ancestors: &mut Vec<PathBuf>,
    ) -> io::Result<()> {
        let target = directory.canonicalize()?;
        if ancestors.contains(&target) {
            return Err(invalid(format!(
                "library directory cycle at {}",
                directory.display()
            )));
        }
        ancestors.push(target);
        for entry in fs::read_dir(directory)? {
            let entry = entry?;
            let path = entry.path();
            let name = entry.file_name();
            let name = name.to_string_lossy();
            if name.starts_with(".kraken-download-") || name.starts_with(".kraken-backup-") {
                continue;
            }
            let metadata = path.metadata()?;
            if metadata.is_dir() {
                visit(&path, paths, ancestors)?;
            } else if metadata.is_file() {
                paths.push(path);
            }
        }
        ancestors.pop();
        Ok(())
    }
    visit(directory, paths, &mut Vec::new())
}

fn input_name(path: &Path) -> io::Result<String> {
    path.to_str()
        .map(str::to_owned)
        .ok_or_else(|| invalid(format!("build input path is not valid UTF-8: {path:?}")))
}

pub(crate) fn uncompressed_name(path: &Path) -> String {
    let mut name = path
        .file_name()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    for suffix in [".gz", ".bz2", ".xz"] {
        if let Some(base) = name.strip_suffix(suffix) {
            name = base.to_owned();
            break;
        }
    }
    name
}

fn is_fasta(path: &Path) -> bool {
    let name = uncompressed_name(path);
    [".fa", ".fasta", ".fna", ".faa"]
        .iter()
        .any(|extension| name.ends_with(extension))
}

fn is_preliminary(path: &Path) -> bool {
    // Preliminary files are opened directly by path. The wildcard between
    // the ASCII prefix and suffix need not be valid UTF-8.
    path.file_name().is_some_and(|name| {
        let bytes = name.as_encoded_bytes();
        bytes.starts_with(b"prelim_map") && bytes.ends_with(b".txt")
    })
}

// An equal timestamp is ambiguous on coarse-grained filesystems. Like RC2,
// reuse a map only if it is strictly newer than every preliminary input.
fn needs_new_map(paths: &[PathBuf], map: &Path) -> io::Result<bool> {
    let modified = match fs::metadata(map) {
        Ok(info) => info.modified()?,
        Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(true),
        Err(e) => return Err(e),
    };
    for path in paths.iter().filter(|p| is_preliminary(p)) {
        if path.metadata()?.modified()? >= modified {
            return Ok(true);
        }
    }
    Ok(false)
}

fn read_preliminary_map(
    paths: &[PathBuf],
    taxonomy: &Path,
    stage: &Path,
    warnings: &mut impl Write,
) -> io::Result<BTreeMap<String, TaxId>> {
    fn assign<T: PartialEq>(map: &mut BTreeMap<String, T>, id: String, value: T) -> io::Result<()> {
        use std::collections::btree_map::Entry;
        match map.entry(id) {
            Entry::Occupied(entry) if entry.get() != &value => {
                return Err(invalid(format!(
                    "conflicting preliminary mappings for {}",
                    entry.key()
                )));
            }
            Entry::Occupied(_) => {}
            Entry::Vacant(entry) => {
                entry.insert(value);
            }
        }
        Ok(())
    }

    let mut accessions = BTreeMap::new();
    let mut map = BTreeMap::new();
    for path in paths.iter().filter(|p| is_preliminary(p)) {
        for line in BufReader::new(File::open(path)?).lines() {
            let line = line?;
            let mut fields = line.split('\t');
            let (kind, id, value) = (fields.next(), fields.next(), fields.next());
            if !line.trim().is_empty()
                && !line.starts_with('#')
                && (id.is_none_or(|s| {
                    s.is_empty() || s.contains(|c: char| c.is_ascii_whitespace() || c == '\x0b')
                }) || value.is_none_or(|s| s.trim().is_empty()))
            {
                return Err(invalid(format!(
                    "invalid preliminary mapping in {}",
                    path.display()
                )));
            }
            match (kind, id, value) {
                (Some("TAXID"), Some(id), Some(value)) => {
                    let taxid: TaxId = value
                        .parse()
                        .map_err(|_| invalid(format!("invalid taxid in {}", path.display())))?;
                    assign(&mut map, id.to_owned(), taxid)?;
                }
                (Some("ACCNUM"), Some(id), Some(value)) => {
                    assign(&mut accessions, id.to_owned(), value.to_owned())?;
                }
                _ if line.trim().is_empty() || line.starts_with('#') => {}
                _ => {
                    return Err(invalid(format!(
                        "invalid preliminary mapping in {}",
                        path.display()
                    )))
                }
            }
        }
    }
    if !accessions.is_empty() {
        let path = stage.join("accessions");
        let mut file = File::create(&path)?;
        for (id, accession) in &accessions {
            writeln!(file, "{id}\t{accession}")?;
        }
        let mut tables = Vec::new();
        for entry in fs::read_dir(taxonomy)? {
            let path = entry?.path();
            if path.extension().is_some_and(|ext| ext == "accession2taxid") {
                tables.push(input_name(&path)?);
            }
        }
        tables.sort();
        if tables.is_empty() {
            return Err(invalid(
                "accession-to-taxid tables are required for ACCNUM entries",
            ));
        }
        let resolved =
            crate::lookup::lookup_with_warnings(&path.to_string_lossy(), &tables, warnings)?;
        for (id, accession) in accessions {
            if let Some(&taxid) = resolved.get(&accession).filter(|&&id| id != 0) {
                assign(&mut map, id, taxid)?;
            } else {
                writeln!(
                    warnings,
                    "Unresolved accession {accession} for sequence {id}"
                )?;
            }
        }
    }
    Ok(map)
}

fn validate_map(
    map: &mut BTreeMap<String, TaxId>,
    taxonomy: &Path,
    warnings: &mut impl Write,
) -> io::Result<bool> {
    use std::collections::HashSet;
    let mut nodes = HashSet::new();

    let parse_id = |field: Option<&str>, file: &str| {
        field
            .and_then(|id| id.trim().parse::<TaxId>().ok())
            .ok_or_else(|| invalid(format!("invalid taxid in {file}")))
    };
    for line in BufReader::new(File::open(taxonomy.join("nodes.dmp"))?).lines() {
        let line = line?;
        if !line.trim().is_empty() {
            nodes.insert(parse_id(line.split('|').next(), "nodes.dmp")?);
        }
    }
    let merged = if taxonomy.join("merged.dmp").try_exists()? {
        crate::taxonomy::ncbi_redirects(taxonomy)?
    } else {
        BTreeMap::new()
    };
    let mut changed = false;
    let mut visited = HashSet::new();
    for (id, taxid) in map.iter_mut() {
        if nodes.contains(taxid) && *taxid != 0 {
            continue;
        }
        changed = true;
        let old = *taxid;
        visited.clear();
        while !nodes.contains(taxid) {
            let Some(&next) = merged.get(taxid) else {
                break;
            };
            if !visited.insert(*taxid) {
                return Err(invalid(format!("cycle in merged.dmp for taxid {old}")));
            }
            *taxid = next;
        }
        if *taxid == 0 || !nodes.contains(taxid) {
            writeln!(
                warnings,
                "Ignoring sequence {id} with unknown taxid {old} in {}",
                taxonomy.display()
            )?;
            *taxid = 0;
        } else {
            writeln!(
                warnings,
                "Remapped taxid {old} to {taxid} for sequence {id}"
            )?;
        }
    }
    map.retain(|_, taxid| *taxid != 0);
    if map.is_empty() {
        return Err(invalid(
            "no valid sequence IDs remain after validating the taxon map",
        ));
    }
    Ok(changed)
}

fn table_capacity(estimate: usize, load_factor: f64) -> io::Result<usize> {
    // RC2 passes the decimal estimate to atoll, truncating the fraction.
    let capacity = (estimate as f64 + 8192.0) / load_factor;
    if capacity >= usize::MAX as f64 {
        return Err(invalid("estimated database capacity is too large"));
    }
    Ok(capacity as usize)
}

// A timestamp match alone is insufficient when the caller changes index
// parameters. Opening the hash in mapped mode checks its header and length
// without scanning or allocating the entire table.
fn matches_build(
    db: &Path,
    opts: &BuildOptions,
    capacity: Option<usize>,
    max_capacity: usize,
) -> io::Result<bool> {
    let index = IndexOptions::read_from_file(&db.join("opts.k2d").to_string_lossy())?;
    if index.k != opts.k
        || index.l != opts.l
        || index.dna_db == opts.input_is_protein
        || index.spaced_seed_mask != opts.spaced_seed_mask
        || index.toggle_mask != opts.toggle_mask
        || index.revcom_version != CURRENT_REVCOM_VERSION
    {
        return Ok(false);
    }
    let table = CompactHashTable::from_file(&db.join("hash.k2d").to_string_lossy(), true)?;
    if table.capacity() == 0 || table.key_bits() + table.value_bits() != opts.cht_cell_size {
        return Ok(false);
    }
    if let Some(requested) = capacity {
        let actual = if max_capacity == 0 {
            requested
        } else {
            requested.min(max_capacity)
        };
        let threshold = ((1.0 - actual as f64 / requested as f64) * u64::MAX as f64) as u64;
        if table.capacity() != actual || index.minimum_acceptable_hash_value != threshold {
            return Ok(false);
        }
    } else if (max_capacity != 0 && table.capacity() > max_capacity)
        || (index.minimum_acceptable_hash_value != 0 && table.capacity() != max_capacity)
    {
        return Ok(false);
    }
    let taxonomy = Taxonomy::from_file(&db.join("taxo.k2d").to_string_lossy(), false)?;
    let needed = (usize::BITS - (taxonomy.node_count() - 1).leading_zeros()) as usize;
    let bits = if opts.requested_bits_for_taxid == 0 {
        needed
    } else {
        opts.requested_bits_for_taxid
    };
    Ok(bits >= needed
        && table.value_bits()
            == if opts.cht_cell_size == 40 {
                bits.max(9)
            } else {
                bits
            })
}

const BUILD_INPUTS: &str = ".kraken-build-inputs";

// Comparing only current timestamps misses deletions and additions with
// preserved timestamps. Relative paths survive GTDB staging and relocation.
fn build_inputs(
    db: &Path,
    library: &[PathBuf],
    capacity: Option<usize>,
    max_capacity: usize,
    load_factor: f64,
    opts: &BuildOptions,
) -> io::Result<Vec<u8>> {
    let mut files: Vec<_> = library
        .iter()
        .filter(|p| is_preliminary(p) || is_fasta(p))
        .cloned()
        .collect();
    let taxonomy = db.join("taxonomy");
    if taxonomy.try_exists()? {
        for entry in fs::read_dir(taxonomy)? {
            let path = entry?.path();
            if path.extension().is_some_and(|ext| ext == "accession2taxid")
                || ["nodes.dmp", "names.dmp", "merged.dmp"]
                    .iter()
                    .any(|name| path.ends_with(name))
            {
                files.push(path);
            }
        }
    }
    files.sort();
    let mut stamp = Vec::new();
    let automatic = capacity.is_none().then_some(load_factor);
    // Deterministic builds sort minimizers separately within each block.
    writeln!(
        stamp,
        "v2 {capacity:?} {automatic:?} {max_capacity} {} {}",
        opts.deterministic_build, opts.block_size
    )?;
    for file in files {
        let metadata = file.metadata()?;
        let relative = file
            .strip_prefix(db)
            .map_err(|_| invalid("invalid build input path"))?;
        let source = if is_fasta(&file) || file.ends_with("names.dmp") {
            "index"
        } else {
            "map"
        };
        writeln!(
            stamp,
            "{source} {relative:?} {} {:?}",
            metadata.len(),
            metadata.modified()?
        )?;
    }
    Ok(stamp)
}

fn build_part(
    db: &Path,
    opts: &mut BuildOptions,
    capacity: Option<usize>,
    max_capacity: usize,
    load_factor: f64,
    log: &mut dyn Write,
) -> io::Result<()> {
    input_name(db)?;
    let _lock = crate::utilities::lock_database(db)?;
    let database_files = ["taxo.k2d", "opts.k2d", "hash.k2d"];
    let built = database_files.iter().all(|name| db.join(name).is_file());
    let original_map = db.join("seqid2taxid.map");
    let mut library = Vec::new();
    let library_dir = db.join("library");
    // A cleaned database has no library entry. A dangling symlink still
    // has an entry and must fail traversal instead of reusing the index.
    let has_library = match library_dir.symlink_metadata() {
        Ok(_) => true,
        Err(error) if error.kind() == io::ErrorKind::NotFound => false,
        Err(error) => return Err(error),
    };
    if !built || has_library {
        library_files(&library_dir, &mut library)?;
        let incompatible = if opts.input_is_protein {
            ".fna"
        } else {
            ".faa"
        };
        if let Some(path) = library
            .iter()
            .find(|p| uncompressed_name(p).ends_with(incompatible))
        {
            return Err(invalid(format!(
                "library does not match the selected sequence type: {}",
                path.display()
            )));
        }
    }
    let taxonomy = db.join("taxonomy");
    let has_prelim = library.iter().any(|path| is_preliminary(path));
    let mut stamp = build_inputs(db, &library, capacity, max_capacity, load_factor, opts)?;
    let inputs_len = stamp.len();
    let record_map = |stamp: &mut Vec<u8>, path: &Path| -> io::Result<()> {
        let metadata = path.metadata()?;
        stamp.truncate(inputs_len);
        writeln!(
            stamp,
            "resolved {} {:?}",
            metadata.len(),
            metadata.modified()?
        )
    };
    if original_map.try_exists()? {
        record_map(&mut stamp, &original_map)?;
    }
    let mut regenerate = needs_new_map(&library, &original_map)?;
    // A previous map can survive removal of any one of the index files.
    // Compare its sources even when the index itself must be recreated.
    let inputs_changed = if has_library {
        match fs::read(db.join(BUILD_INPUTS)) {
            Ok(previous) => {
                fn map_inputs(stamp: &[u8]) -> impl Iterator<Item = &[u8]> {
                    stamp
                        .split(|&byte| byte == b'\n')
                        .filter(|line| line.starts_with(b"map "))
                }
                regenerate |= has_prelim && map_inputs(&previous).ne(map_inputs(&stamp));
                previous != stamp
            }
            Err(error) if error.kind() == io::ErrorKind::NotFound => true,
            Err(error) => return Err(error),
        }
    } else {
        false
    };
    if !regenerate && has_prelim && taxonomy.try_exists()? {
        let map_time = original_map.metadata()?.modified()?;
        for entry in fs::read_dir(&taxonomy)? {
            let path = entry?.path();
            // The cached map has already discarded missing taxa and resolved
            // merged IDs. Re-evaluate raw IDs when those decisions can change.
            if (path.extension().is_some_and(|ext| ext == "accession2taxid")
                || path.ends_with("nodes.dmp")
                || path.ends_with("merged.dmp"))
                && path.metadata()?.modified()? > map_time
            {
                regenerate = true;
                break;
            }
        }
    }
    if built {
        // Keep a finished database usable after the library has been cleaned.
        let hash_time = db.join("hash.k2d").metadata()?.modified()?;
        let has_fasta = library.iter().any(|path| is_fasta(path));
        let rebuild = inputs_changed
            || if regenerate {
                has_prelim
            } else {
                original_map.metadata()?.modified()? > hash_time
            };
        if !rebuild {
            match matches_build(db, opts, capacity, max_capacity) {
                Ok(true) => {
                    writeln!(log, "{} is already built", db.display())?;
                    return Ok(());
                }
                Ok(false) => {}
                Err(error)
                    if has_fasta
                        && matches!(
                            error.kind(),
                            io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof
                        ) =>
                {
                    writeln!(log, "Rebuilding invalid index in {}: {error}", db.display())?;
                }
                Err(error) => return Err(error),
            }
        }
    }
    library.sort();
    let fasta_files: Vec<_> = library
        .iter()
        .filter(|path| is_fasta(path))
        .map(|path| input_name(path))
        .collect::<io::Result<_>>()?;
    if fasta_files.is_empty() {
        return Err(invalid(format!(
            "{} contains no library FASTA files",
            db.display()
        )));
    }
    let stage = tempfile::Builder::new()
        .prefix(".kraken-build-")
        .tempdir_in(db)?;
    let dir = stage.path();
    let mut warnings = &mut *log;
    let mut map = if regenerate {
        read_preliminary_map(&library, &taxonomy, dir, &mut warnings)?
    } else {
        read_id_to_taxon_map(&original_map.to_string_lossy())?
    };
    let make_map = validate_map(&mut map, &taxonomy, &mut warnings)? || regenerate;
    if make_map {
        let mut file = io::BufWriter::new(File::create(dir.join("seqid2taxid.map"))?);
        for (id, taxid) in &map {
            writeln!(file, "{id}\t{taxid}")?;
        }
        file.flush()?;
    }
    drop(map);
    opts.id_to_taxon_map_filename = if make_map {
        dir.join("seqid2taxid.map")
    } else {
        original_map
    }
    .to_string_lossy()
    .into_owned();
    opts.ncbi_taxonomy_directory = taxonomy.to_string_lossy().into_owned();
    opts.hashtable_filename = dir.join("hash.k2d").to_string_lossy().into_owned();
    opts.taxonomy_filename = dir.join("taxo.k2d").to_string_lossy().into_owned();
    opts.options_filename = dir.join("opts.k2d").to_string_lossy().into_owned();
    opts.min_clear_hash_value = 0;
    opts.capacity = match capacity {
        Some(capacity) => capacity,
        None => {
            let estimate = estimate_capacity_from_files(
                &fasta_files,
                &EstimateOptions {
                    k: opts.k,
                    l: opts.l,
                    input_is_protein: opts.input_is_protein,
                    threads: opts.num_threads,
                    block_size: opts.block_size,
                    spaced_seed_mask: opts.spaced_seed_mask,
                    toggle_mask: opts.toggle_mask,
                    ..Default::default()
                },
            )?;
            table_capacity(estimate, load_factor)?
        }
    };
    opts.maximum_capacity = if max_capacity > 0 {
        max_capacity.min(opts.capacity)
    } else {
        0
    };
    writeln!(log, "Building {}", db.display())?;
    build_database_from_files(
        opts,
        &fasta_files,
        &mut BuildLog {
            output: log,
            terminal: false,
        },
    )?;
    if make_map {
        record_map(&mut stamp, &dir.join("seqid2taxid.map"))?;
    }
    fs::write(dir.join(BUILD_INPUTS), stamp)?;
    let mut files = vec![BUILD_INPUTS];
    if make_map {
        files.push("seqid2taxid.map");
    }
    files.extend(database_files);
    crate::utilities::publish_files(dir, db, &files)
}

pub(super) fn validate_load_factor(load_factor: f64) -> io::Result<()> {
    if !load_factor.is_finite() || !(0.0 < load_factor && load_factor <= 1.0) {
        return Err(invalid(
            "load factor must be greater than zero and at most one",
        ));
    }
    Ok(())
}

pub(crate) fn build_prepared(
    database: &Path,
    selection: Option<&str>,
    args: &[String],
    capacity: Option<usize>,
    max_capacity: usize,
    load_factor: f64,
    log: &mut dyn Write,
) -> io::Result<()> {
    validate_load_factor(load_factor)?;
    let mut template = BuildOptions::default();
    parse_command_line(args, &mut template)?;
    let paths = match selection {
        Some(selection) => selected_parts(database, selection)?,
        None => vec![database.to_path_buf()],
    };
    for path in paths {
        build_part(
            &path,
            &mut template.clone(),
            capacity,
            max_capacity,
            load_factor,
            log,
        )?;
    }
    writeln!(log, "Finished building {}", database.display())?;
    log.flush()
}

#[test]
fn capacity_truncates_fractional_buckets() {
    assert_eq!(table_capacity(0, 0.7).unwrap(), 11702);
    assert_eq!(table_capacity(8, 0.5).unwrap(), 16400);
}

#[test]
fn validate_redirects_and_report_missing_accessions() {
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path();
    fs::write(db.join("nodes.dmp"), "1\t|\t1\t|\n2\t|\t1\t|\n").unwrap();
    fs::write(db.join("merged.dmp"), "3\t|\t4\t|\n4\t|\t2\t|\n").unwrap();
    fs::write(
        db.join("test.accession2taxid"),
        "accession\taccession.version\ttaxid\tgi\nA\tA.1\t3\t0\n",
    )
    .unwrap();
    let prelim = db.join("prelim_map1.txt");
    fs::write(
        &prelim,
        "ACCNUM\tgood\tA.1\nACCNUM\tmissing\tB.1\nTAXID\tbad\t99\n",
    )
    .unwrap();
    let mut warnings = Vec::new();
    let mut map = read_preliminary_map(&[prelim], db, db, &mut warnings).unwrap();
    assert!(validate_map(&mut map, db, &mut warnings).unwrap());
    assert_eq!(map, BTreeMap::from([("good".to_owned(), 2)]));
    let text = String::from_utf8(warnings).unwrap();
    assert!(text.contains("Unresolved accession B.1"));
    assert!(text.contains("unknown taxid 99"));
    assert!(text.contains("Remapped taxid 3 to 2"));
}

#[test]
fn rebuild_stale_map_and_preserve_existing_database_on_failure() {
    use std::time::{Duration, SystemTime};
    let temp = tempfile::tempdir().unwrap();
    let db = temp.path();
    let tax = db.join("taxonomy");
    let lib = db.join("library/test");
    fs::create_dir_all(&lib).unwrap();
    fs::create_dir(&tax).unwrap();
    fs::write(
        tax.join("names.dmp"),
        "1\t|\troot\t|\t\t|\tscientific name\t|\n2\t|\tTest\t|\t\t|\tscientific name\t|\n",
    )
    .unwrap();
    fs::write(
        tax.join("nodes.dmp"),
        "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tspecies\t|\n",
    )
    .unwrap();
    fs::write(tax.join("merged.dmp"), "3\t|\t2\t|\n").unwrap();
    fs::write(
        lib.join("reads.fa"),
        ">read\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();
    let prelim = lib.join("prelim_map.txt");
    let map = db.join("seqid2taxid.map");
    fs::write(&prelim, "TAXID\tread\t3\n").unwrap();
    fs::write(&map, "read\t1\n").unwrap();
    let stale = || {
        File::open(&map)
            .unwrap()
            .set_modified(SystemTime::UNIX_EPOCH + Duration::from_secs(60))
            .unwrap()
    };
    stale();
    let build = || {
        build_part(
            db,
            &mut BuildOptions {
                k: 15,
                l: 11,
                ..Default::default()
            },
            Some(512),
            0,
            0.7,
            &mut io::sink(),
        )
    };
    build().unwrap();
    assert_eq!(fs::read_to_string(&map).unwrap(), "read\t2\n");
    // Losing an index component must not bypass map input comparisons.
    fs::remove_file(db.join("opts.k2d")).unwrap();
    fs::write(&prelim, "TAXID\tread\t1\n").unwrap();
    File::open(&prelim)
        .unwrap()
        .set_modified(SystemTime::UNIX_EPOCH)
        .unwrap();
    build().unwrap();
    assert_eq!(fs::read_to_string(&map).unwrap(), "read\t1\n");
    fs::write(&prelim, "TAXID\tread\t3\n").unwrap();
    build().unwrap();
    assert_eq!(fs::read_to_string(&map).unwrap(), "read\t2\n");
    let mut changed = BuildOptions {
        k: 16,
        l: 11,
        cht_cell_size: 40,
        ..Default::default()
    };
    build_part(db, &mut changed, Some(600), 500, 0.7, &mut io::sink()).unwrap();
    assert!(matches_build(db, &changed, Some(600), 500).unwrap());
    assert!(!matches_build(db, &changed, Some(700), 500).unwrap());
    build().unwrap();
    fs::write(db.join("hash.k2d"), b"short").unwrap();
    build().unwrap();
    assert_eq!(
        CompactHashTable::from_file(&db.join("hash.k2d").to_string_lossy(), true)
            .unwrap()
            .capacity(),
        512
    );
    let auto = |factor| {
        build_part(
            db,
            &mut BuildOptions {
                k: 15,
                l: 11,
                ..Default::default()
            },
            None,
            0,
            factor,
            &mut io::sink(),
        )
    };
    auto(0.7).unwrap();
    let capacity = || {
        CompactHashTable::from_file(&db.join("hash.k2d").to_string_lossy(), true)
            .unwrap()
            .capacity()
    };
    let original_capacity = capacity();
    auto(0.5).unwrap();
    assert!(capacity() > original_capacity);
    build().unwrap();
    let before = fs::read(db.join("hash.k2d")).unwrap();
    let extra = lib.join("extra.fa");
    fs::write(&extra, ">read\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n").unwrap();
    build().unwrap();
    assert_ne!(before, fs::read(db.join("hash.k2d")).unwrap());
    fs::remove_file(extra).unwrap();
    build().unwrap();
    assert_eq!(before, fs::read(db.join("hash.k2d")).unwrap());
    let fasta = lib.join("reads.fa");
    fs::write(&fasta, ">read\nAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\n").unwrap();
    // Make the ordering unambiguous even on coarse-grained filesystems.
    let hash_time = db.join("hash.k2d").metadata().unwrap().modified().unwrap();
    File::open(&prelim)
        .unwrap()
        .set_modified(SystemTime::UNIX_EPOCH)
        .unwrap();
    File::open(&fasta)
        .unwrap()
        .set_modified(hash_time + Duration::from_secs(10))
        .unwrap();
    build().unwrap();
    let hash = fs::read(db.join("hash.k2d")).unwrap();
    assert_ne!(before, hash);
    fs::write(tax.join("merged.dmp"), "3\t|\t1\t|\n").unwrap();
    File::open(tax.join("merged.dmp"))
        .unwrap()
        .set_modified(SystemTime::now() + Duration::from_secs(10))
        .unwrap();
    build().unwrap();
    assert_eq!(fs::read_to_string(&map).unwrap(), "read\t1\n");
    let hash = fs::read(db.join("hash.k2d")).unwrap();
    fs::write(&prelim, "TAXID\tread\t999\n").unwrap();
    stale();
    assert!(build().is_err());
    assert_eq!(fs::read_to_string(&map).unwrap(), "read\t1\n");
    assert_eq!(fs::read(db.join("hash.k2d")).unwrap(), hash);

    // A manually supplied map may retain an older timestamp after copying.
    fs::remove_file(prelim).unwrap();
    build().unwrap();
    let old = fs::read(db.join("hash.k2d")).unwrap();
    fs::write(&map, "read\t2\n# replacement\n").unwrap();
    stale();
    build().unwrap();
    assert_ne!(old, fs::read(db.join("hash.k2d")).unwrap());
}

#[cfg(unix)]
#[test]
fn broken_library_link_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    std::os::unix::fs::symlink("missing", dir.path().join("input.fa")).unwrap();
    assert_eq!(
        library_files(dir.path(), &mut Vec::new())
            .unwrap_err()
            .kind(),
        io::ErrorKind::NotFound
    );
}

#[test]
fn partition_ranges_accept_k2_separators_and_spaces() {
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path().join("db");
    let root = dir.path().canonicalize().unwrap().join("db");
    let parts = [1, 2, 3, 5].map(|n| root.join(format!("db_part_{n}")));
    for part in &parts {
        fs::create_dir_all(part).unwrap();
    }
    for selection in ["1-3", "1:3", "1..3", "1 ... 3", "-3", ":3", "1, 2 - 3, 2"] {
        assert_eq!(selected_parts(&db, selection).unwrap(), parts[..3]);
    }
    for selection in ["3-", "3:", "3...", "3.."] {
        assert_eq!(selected_parts(&db, selection).unwrap(), parts[2..]);
    }
    for selection in ["3-2", "1:3:5", "1--2", "1....3", "1:-3", "2-3x", "0:2"] {
        assert!(selected_parts(&db, selection).is_err(), "{selection}");
    }
}

#[test]
fn rejects_ambiguous_part_numbers() {
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path().join("db");
    for name in ["db_part_1", "db_part_01"] {
        fs::create_dir_all(db.join(name)).unwrap();
    }
    assert!(selected_parts(&db, "all")
        .unwrap_err()
        .to_string()
        .contains("duplicate"));
}

#[test]
fn rejects_incompatible_download_before_building() {
    for (name, protein) in [
        ("library.faa", false),
        ("sample.FAA.gz", false),
        ("sample.fna.xz", true),
        ("library.fna.bz2", true),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let library = dir.path().join("library");
        fs::create_dir(&library).unwrap();
        fs::write(library.join(name), "").unwrap();
        let mut opts = BuildOptions {
            input_is_protein: protein,
            ..Default::default()
        };
        let error = build_part(dir.path(), &mut opts, None, 0, 0.7, &mut io::sink()).unwrap_err();
        assert!(error.to_string().contains("sequence type"));
    }
}

#[test]
fn reject_ambiguous_preliminary_maps_and_redirects() {
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path();
    let input = db.join("prelim_map.txt");
    fs::write(db.join("table.accession2taxid"), "A\tA.1\t2\n").unwrap();
    let read = || read_preliminary_map(std::slice::from_ref(&input), db, db, &mut Vec::new());
    for text in [
        "TAXID\ta\t1\nTAXID\ta\t2\n",
        "ACCNUM\ta\tA\nACCNUM\ta\tB\n",
        "TAXID\ta\t1\nACCNUM\ta\tA\n",
    ] {
        fs::write(&input, text).unwrap();
        assert!(read().unwrap_err().to_string().contains("conflicting"));
    }
    fs::write(&input, "TAXID\ta\t3\nTAXID\ta\t3\n").unwrap();
    let mut map = read().unwrap();
    fs::write(db.join("nodes.dmp"), "1 | 1 |\n2 | 1 |\n").unwrap();
    for redirects in ["3 | 1 |\n3 | 2 |", "3 | 0 |"] {
        fs::write(db.join("merged.dmp"), redirects).unwrap();
        assert!(validate_map(&mut map, db, &mut Vec::new()).is_err());
    }
}

#[cfg(unix)]
#[test]
fn dangling_library_root_cannot_reuse_a_cached_index() {
    let temp = tempfile::tempdir().unwrap();
    let db = temp.path();
    for name in ["hash.k2d", "taxo.k2d", "opts.k2d"] {
        fs::write(db.join(name), b"").unwrap();
    }
    std::os::unix::fs::symlink("missing", db.join("library")).unwrap();
    let error = build_part(
        db,
        &mut BuildOptions::default(),
        None,
        0,
        0.7,
        &mut io::sink(),
    )
    .unwrap_err();
    assert_eq!(error.kind(), io::ErrorKind::NotFound);
}

#[test]
fn block_size_changes_the_build_stamp() {
    let temp = tempfile::tempdir().unwrap();
    let mut opts = BuildOptions::default();
    let stamp = |opts: &BuildOptions| build_inputs(temp.path(), &[], None, 0, 0.7, opts).unwrap();
    let first = stamp(&opts);
    opts.block_size *= 2;
    assert_ne!(stamp(&opts), first);
}

#[cfg(unix)]
#[test]
fn preliminary_map_wildcard_accepts_non_utf8_names() {
    use std::os::unix::ffi::OsStrExt;
    let temp = tempfile::tempdir().unwrap();
    let db = temp.path();
    let name = std::ffi::OsStr::from_bytes(b"prelim_map_\xff.txt");
    let path = db.join(name);
    fs::write(&path, "TAXID\tread\t2\n").unwrap();
    let map = read_preliminary_map(&[path], db, db, &mut Vec::new()).unwrap();
    assert_eq!(map["read"], 2);
}

#[cfg(unix)]
#[test]
fn traverse_linked_libraries_and_report_cycles() {
    use std::os::unix::fs::symlink;
    let temp = tempfile::tempdir().unwrap();
    let library = temp.path().join("library");
    let external = temp.path().join("external");
    fs::create_dir(&library).unwrap();
    fs::create_dir(&external).unwrap();
    fs::write(external.join("reads.fa"), ">id\nACGT\n").unwrap();
    symlink(&external, library.join("link")).unwrap();
    let mut files = Vec::new();
    library_files(&library, &mut files).unwrap();
    assert_eq!(files, [library.join("link/reads.fa")]);
    symlink(&library, external.join("back")).unwrap();
    assert!(library_files(&library, &mut Vec::new())
        .unwrap_err()
        .to_string()
        .contains("cycle"));
}

#[test]
fn preliminary_ids_preserve_unicode_spaces_and_hash_prefixes() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("prelim_map.txt");
    fs::write(&path, "TAXID\t#x\u{a0}y\t3\n").unwrap();
    let map = read_preliminary_map(&[path], dir.path(), dir.path(), &mut Vec::new()).unwrap();
    assert_eq!(map["#x\u{a0}y"], 3);
}

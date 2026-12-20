use std::fs;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

use crate::compact_hash::CompactHashTable;
use crate::readcounts::TaxonCounters;
use crate::reports;
use crate::taxonomy::Taxonomy;
use crate::types::IndexOptions;

#[derive(Clone, Default)]
pub struct Options {
    pub hashtable_filename: String,
    pub taxonomy_filename: String,
    pub options_filename: String,
    pub output_filename: String,
    pub use_mpa_style: bool,
    pub report_zeros: bool,
    pub skip_counts: bool,
    pub memory_mapping: bool,
    pub num_threads: usize,
}

/// Format the low `digits` bits of `mask` as a binary string, MSB-first.
/// Used to print spaced-seed and toggle masks in the database header.
pub fn mask2str(mask: u64, digits: i32) -> String {
    let mut s = String::new();
    for i in (0..digits).rev() {
        s.push(if i < 64 && ((mask >> i) & 1) != 0 {
            '1'
        } else {
            '0'
        });
    }
    s
}

/// Parse `dump_table` command-line arguments into `opts`, validating that the
/// mandatory hash table, taxonomy, and options filenames were supplied. Mirrors
/// the original `getopt`-based parser.
pub fn parse_command_line(args: &[String], opts: &mut Options) -> io::Result<()> {
    let args = crate::utilities::expand_options(args, "HtoOp", &[])?;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "-?" => return Err(crate::cli::help_requested(usage(0))),
            "-H" => {
                i += 1;
                opts.hashtable_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-t" => {
                i += 1;
                opts.taxonomy_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-o" => {
                i += 1;
                opts.options_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-z" => opts.report_zeros = true,
            "-O" => {
                i += 1;
                opts.output_filename = args.get(i).cloned().unwrap_or_default();
            }
            "-m" => opts.use_mpa_style = true,
            "-s" => opts.skip_counts = true,
            "-p" => {
                i += 1;
                opts.num_threads = args[i].parse().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, "invalid thread count")
                })?;
                validate_threads(opts.num_threads)?;
            }
            "-M" => opts.memory_mapping = true,
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown option: {other}"),
                ))
            }
        }
        i += 1;
    }

    if opts.output_filename.is_empty() {
        opts.output_filename = "/dev/fd/1".to_string();
    }
    if opts.num_threads == 0 {
        opts.num_threads = 1;
    }

    if opts.hashtable_filename.is_empty()
        || opts.taxonomy_filename.is_empty()
        || opts.options_filename.is_empty()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing mandatory filename parameter",
        ));
    }

    Ok(())
}

/// Return the `dump_table` usage text. The `exit_code` argument is kept for
/// parity with the original C++ entry point but is unused — the caller surfaces
/// the string through a normal error path.
pub fn usage(_exit_code: i32) -> String {
    [
        "Usage: dump_table <options>",
        "",
        "Options (*mandatory):",
        "* -H FILENAME   Kraken 2 hash table filename",
        "* -t FILENAME   Kraken 2 taxonomy filename",
        "* -o FILENAME   Kraken 2 database options filename",
        "  -O FILENAME   Output filename (def: /dev/fd/1)",
        "  -p INT        Number of counting threads (default: 1)",
        "  -m            Use MPA style output instead of Kraken 2 output",
        "  -M            Use memory mapping to access hash & taxonomy",
        "  -s            Skip reporting minimizer counts, just show DB stats",
        "  -z            Report taxa with zero counts",
    ]
    .join("\n")
}

fn read_options(path: &str) -> io::Result<IndexOptions> {
    let opts = IndexOptions::read_from_file(path)?;
    crate::minimizer::validate_lengths(opts.k, opts.l, opts.dna_db)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, format!("{path}: {error}")))?;
    Ok(opts)
}

fn validate_threads(threads: usize) -> io::Result<()> {
    if !(1..=rayon::max_num_threads()).contains(&threads) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Inspection requires at least one thread and cannot exceed the Rayon thread limit",
        ));
    }
    Ok(())
}

fn count_taxa(
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    threads: usize,
) -> io::Result<(TaxonCounters, u64)> {
    let mut counters = TaxonCounters::new();
    let mut total = 0;
    for (taxid, count) in hash.get_value_counts_with_threads(threads)? {
        if taxid >= taxonomy.node_count() as u64 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("hash table references missing internal taxon {taxid}"),
            ));
        }
        total += count;
        counters.entry(taxid).or_default().n_reads = count;
    }
    if total != hash.size() as u64 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "hash table reports {} occupied cells but contains {total}",
                hash.size()
            ),
        ));
    }
    Ok((counters, total))
}

/// CLI entry point for `dump_table`: loads the compact hash table, taxonomy,
/// and IndexOptions, prints database statistics to stdout, and (unless
/// `--skip-counts`) tallies value counts per taxid and renders either a
/// Kraken-style or MetaPhlAn-style report. Equivalent to `main()` in the
/// original `dump_table.cc`.
pub fn dump_table_main(args: &[String]) -> io::Result<()> {
    let mut opts = Options {
        output_filename: "/dev/fd/1".to_string(),
        num_threads: 1,
        ..Default::default()
    };
    parse_command_line(args, &mut opts)?;

    let mut targets = vec![crate::utilities::KRAKEN_OUTPUT_STDOUT];
    let to_stdout =
        opts.output_filename == "-" || crate::utilities::is_stdout_path(&opts.output_filename);
    if !opts.skip_counts && !to_stdout {
        targets.push(&opts.output_filename);
    }
    let protected = index_inputs(&[
        &opts.hashtable_filename,
        &opts.taxonomy_filename,
        &opts.options_filename,
    ])?;
    check_database_outputs(&protected, &targets)?;
    let kraken_index = CompactHashTable::from_file(&opts.hashtable_filename, opts.memory_mapping)?;
    let mut taxonomy = Taxonomy::from_file(&opts.taxonomy_filename, opts.memory_mapping)?;
    kraken_index.validate_taxonomy_size(taxonomy.node_count())?;
    taxonomy.generate_external_to_internal_id_map();
    let idx_opts = read_options(&opts.options_filename)?;
    let counts = (!opts.skip_counts)
        .then(|| count_taxa(&kraken_index, &taxonomy, opts.num_threads))
        .transpose()?;

    let mut stdout = io::stdout().lock();
    write_metadata(&mut stdout, &idx_opts, &taxonomy, &kraken_index)?;
    stdout.flush()?;

    if let Some((taxid_counters, total_seqs)) = counts {
        // Reopening redirected stdout can truncate the header and any
        // earlier output from the caller. Reuse its current file offset.
        let mut file;
        let output: &mut dyn Write = match opts.output_filename.as_str() {
            _ if to_stdout => &mut stdout,
            path => {
                file = BufWriter::new(crate::utilities::create_output(path)?);
                &mut file
            }
        };
        if opts.use_mpa_style {
            reports::write_mpa_style(output, opts.report_zeros, &taxonomy, &taxid_counters)?;
        } else {
            reports::write_kraken_style(
                output,
                opts.report_zeros,
                false,
                &taxonomy,
                &taxid_counters,
                total_seqs,
                0,
            )?;
        }
        output.flush()?;
    }

    Ok(())
}

fn write_metadata(
    out: &mut impl Write,
    idx_opts: &IndexOptions,
    taxonomy: &Taxonomy,
    kraken_index: &CompactHashTable,
) -> io::Result<()> {
    writeln!(
        out,
        "# Database options: {} db, k = {}, l = {}",
        if idx_opts.dna_db {
            "nucleotide"
        } else {
            "protein"
        },
        idx_opts.k,
        idx_opts.l
    )?;
    writeln!(
        out,
        "# Spaced mask = {}",
        mask2str(
            idx_opts.spaced_seed_mask,
            (idx_opts.l
                * if idx_opts.dna_db {
                    crate::types::BITS_PER_CHAR_DNA
                } else {
                    crate::types::BITS_PER_CHAR_PRO
                }) as i32
        )
    )?;
    writeln!(
        out,
        "# Toggle mask = {}",
        mask2str(idx_opts.toggle_mask, 64)
    )?;
    writeln!(out, "# Total taxonomy nodes: {}", taxonomy.node_count())?;
    writeln!(out, "# Table size: {}", kraken_index.size())?;
    writeln!(out, "# Table capacity: {}", kraken_index.capacity())?;
    writeln!(
        out,
        "# Min clear hash value = {}",
        idx_opts.minimum_acceptable_hash_value
    )?;
    if idx_opts.revcom_version != crate::types::CURRENT_REVCOM_VERSION {
        writeln!(out, "# Built with outdated revcom version")?;
    }

    Ok(())
}

const DATABASE_FILES: [&str; 3] = ["hash.k2d", "taxo.k2d", "opts.k2d"];

// A single database can later be rebuilt or used as one partition of a
// merge. Protect its maps and both supported dump layouts even after clean,
// when creating a stray map would disable the binary taxonomy fallback.
fn sidecars(dir: &Path) -> impl Iterator<Item = PathBuf> + '_ {
    let taxonomy = dir.join("taxonomy");
    let nested = taxonomy.is_dir();
    [
        "seqid2taxid.map",
        "prelim_map.txt",
        ".kraken-build-inputs",
        ".kraken-build.lock",
        "nodes.dmp",
        "names.dmp",
        "merged.dmp",
    ]
    .into_iter()
    .map(|name| dir.join(name))
    .chain(
        ["nodes.dmp", "names.dmp", "merged.dmp"]
            .into_iter()
            .filter(move |_| nested)
            .map(move |name| taxonomy.join(name)),
    )
}

fn input_name(path: PathBuf) -> io::Result<String> {
    path.into_os_string()
        .into_string()
        .map_err(|_| invalid_path())
}

// A split build publishes combined maps and taxonomy in the parent,
// even if only one partition was selected or produced.
pub(crate) fn database_files(paths: &[PathBuf]) -> io::Result<Vec<String>> {
    let mut roots = std::collections::BTreeSet::new();
    let mut shared = std::collections::BTreeSet::new();
    // A partition may be selected via an alias outside its split root.
    // Keep both locations so outputs cannot overwrite either set of maps.
    let mut resolved = Vec::new();
    for dir in paths {
        match dir.canonicalize() {
            Ok(actual) if actual != *dir => resolved.push(actual),
            Ok(_) => {}
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
    }
    for dir in paths.iter().chain(&resolved) {
        roots.insert(dir.as_path());
        let Some(parent) = dir.parent() else { continue };
        let numbered = dir
            .file_name()
            .and_then(|name| name.to_str())
            .and_then(|name| name.rsplit_once("_part_"))
            .is_some_and(|(_, number)| number.parse::<usize>().is_ok());
        // User-created partitions can have arbitrary names.
        if numbered
            || parent.join("taxo.k2d").try_exists()?
            || parent.join("seqid2taxid.map").try_exists()?
            || parent.join("prelim_map.txt").try_exists()?
            || parent.join("taxonomy").is_dir()
            || parent.join("nodes.dmp").try_exists()?
        {
            roots.insert(parent);
            shared.insert(parent);
        }
    }
    // Creating even an empty index file in a sibling such as taxonomy/
    // would turn it into an incomplete partition on the next lookup.
    // Only scan identified split roots, once per root.
    let mut files = Vec::new();
    for parent in shared {
        for entry in fs::read_dir(parent)? {
            let child = entry?.path();
            if !roots.contains(child.as_path()) && partition_candidate(&child) && child.is_dir() {
                for name in DATABASE_FILES {
                    files.push(input_name(child.join(name))?);
                }
                if child.join("taxo.k2d").try_exists()? || child.join("hash.k2d").try_exists()? {
                    for path in sidecars(&child) {
                        files.push(input_name(path)?);
                    }
                }
            }
        }
    }
    for dir in roots {
        for path in DATABASE_FILES
            .map(|name| dir.join(name))
            .into_iter()
            .chain(sidecars(dir))
        {
            files.push(input_name(path)?);
        }
    }
    Ok(files)
}

// A parent containing just one arbitrarily named partition can have no
// markers of its own. Check index-shaped output names against the partition
// directories without scanning unrelated directories on every invocation.
pub(crate) fn check_database_outputs(inputs: &[String], outputs: &[&str]) -> io::Result<()> {
    crate::utilities::check_output_paths(inputs, outputs)?;
    for &output in outputs {
        if crate::utilities::is_stdout_path(output) {
            continue;
        }
        let target = crate::utilities::destination_path(output.into())?;
        if !DATABASE_FILES.iter().any(|name| target.ends_with(name)) {
            continue;
        }
        let Some(dir) = target.parent() else { continue };
        let mut checked = std::collections::HashSet::new();
        for input in inputs {
            let hash = Path::new(input);
            if !hash.ends_with("hash.k2d") {
                continue;
            }
            if let Some(root) = hash.parent().and_then(Path::parent) {
                if !checked.insert(root) {
                    continue;
                }
                let root = root.canonicalize()?;
                if dir == root || dir.parent() == Some(root.as_path()) || linked_child(&root, dir)?
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("output conflicts with database discovery: {output}"),
                    ));
                }
            }
        }
    }
    Ok(())
}

// A sibling link can make an otherwise external directory part of discovery.
fn linked_child(root: &Path, target: &Path) -> io::Result<bool> {
    for entry in fs::read_dir(root)? {
        let entry = entry?;
        if entry.file_type()?.is_symlink() && partition_candidate(&entry.path()) {
            match entry.path().canonicalize() {
                Ok(path) if path == target => return Ok(true),
                Ok(_) => {}
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => return Err(error),
            }
        }
    }
    Ok(false)
}

// Standalone tools also accept arbitrary index filenames. Infer sidecar
// locations only from standard component names, wherever they were supplied.
pub(crate) fn index_inputs(index: &[&str]) -> io::Result<Vec<String>> {
    let mut files = Vec::new();
    let mut dirs = Vec::new();
    for &file in index {
        let path = Path::new(file);
        if DATABASE_FILES.iter().any(|name| path.ends_with(name)) {
            if let Some(dir) = std::path::absolute(path)?.parent() {
                if !dirs.iter().any(|seen| seen == dir) {
                    dirs.push(dir.to_owned());
                }
                continue;
            }
        }
        files.push(file.to_owned());
    }
    files.extend(database_files(&dirs)?);
    Ok(files)
}

fn database_directory(
    path: &Path,
    search: Option<&std::ffi::OsStr>,
) -> io::Result<Option<PathBuf>> {
    let candidates = search
        .filter(|_| path.is_relative())
        .into_iter()
        .flat_map(std::env::split_paths)
        .map(|dir| dir.join(path));
    // Never let an inaccessible database silently select a different release.
    for candidate in std::iter::once(path.to_owned()).chain(candidates) {
        match candidate.metadata() {
            Ok(metadata) if metadata.is_dir() => return Ok(Some(candidate)),
            Ok(_) => continue,
            Err(error)
                if matches!(
                    error.kind(),
                    io::ErrorKind::NotFound | io::ErrorKind::NotADirectory
                ) =>
            {
                continue
            }
            Err(error) => {
                return Err(io::Error::new(
                    error.kind(),
                    format!("{}: {error}", candidate.display()),
                ))
            }
        }
    }
    Ok(None)
}

// A partition parent can contain unrelated directories. Once a child has
// any index component, silently skipping it would change classification.
pub(crate) fn is_partition(path: &Path) -> io::Result<bool> {
    if !path.metadata()?.is_dir() {
        return Ok(false);
    }
    has_database_files(path, true)
}

// Partition parents may contain a shared taxonomy without a hash table.
fn has_database_files(path: &Path, reject_partial: bool) -> io::Result<bool> {
    let mut missing = None;
    let mut found = false;
    let mut local_index = false;
    for name in DATABASE_FILES {
        let component = path.join(name);
        match component.symlink_metadata() {
            Err(error) if error.kind() == io::ErrorKind::NotFound => {
                missing.get_or_insert(component);
                continue;
            }
            Err(error) => {
                return Err(io::Error::new(
                    error.kind(),
                    format!("{}: {error}", component.display()),
                ))
            }
            Ok(_) => {
                found = true;
                local_index |= name != "taxo.k2d";
            }
        }
        let metadata = component.metadata().map_err(|error| {
            io::Error::new(error.kind(), format!("{}: {error}", component.display()))
        })?;
        if !metadata.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("expected a database file at {}", component.display()),
            ));
        }
    }
    if let Some(component) = missing {
        if !found || (!reject_partial && !local_index) {
            return Ok(false);
        }
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("incomplete partition: missing {}", component.display()),
        ));
    }
    Ok(found)
}

fn partition_candidate(path: &Path) -> bool {
    let name = path.file_name().unwrap_or_default().to_string_lossy();
    !name.starts_with(".kraken-build-") && !name.starts_with(".kraken-backup-")
}

pub(crate) fn child_databases(parent: &Path) -> io::Result<Vec<PathBuf>> {
    let mut paths = Vec::new();
    for entry in fs::read_dir(parent)? {
        let child = entry?.path();
        if partition_candidate(&child) && is_partition(&child)? {
            paths.push(std::path::absolute(child)?);
        }
    }
    Ok(paths)
}

pub(crate) fn resolve_databases(requested: &[String]) -> io::Result<Vec<PathBuf>> {
    resolve_in_search_path(requested, std::env::var_os("KRAKEN2_DB_PATH").as_deref())
}

pub(crate) fn resolve_in_search_path(
    requested: &[String],
    search: Option<&std::ffi::OsStr>,
) -> io::Result<Vec<PathBuf>> {
    let mut paths = Vec::new();
    if requested.is_empty() || requested.iter().any(String::is_empty) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty database name",
        ));
    }
    for db in requested {
        let parent = database_directory(Path::new(db), search)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no Kraken 2 database at {db}"),
            )
        })?;
        if has_database_files(&parent, false)? {
            paths.push(std::path::absolute(parent)?);
            continue;
        }
        if requested.len() == 1 {
            paths = child_databases(&parent)?;
            if !paths.is_empty() {
                paths.sort();
                continue;
            }
        }
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("no Kraken 2 database at {}", parent.display()),
        ));
    }
    Ok(paths)
}

pub(crate) fn inspect_databases(
    requested: &[String],
    output: Option<&str>,
    mapped: bool,
    skip_counts: bool,
    mpa_style: bool,
    report_zeros: bool,
    threads: usize,
) -> io::Result<()> {
    validate_threads(threads)?;
    let paths = resolve_databases(requested)?;
    let target = output
        .filter(|&p| p != "-")
        .unwrap_or(crate::utilities::KRAKEN_OUTPUT_STDOUT);
    check_database_outputs(&database_files(&paths)?, &[target])?;
    let multi = paths.len() > 1;
    let mut reports = Vec::new();
    let mut total = 0;
    let mut root_count = 0;
    let mut stats = Vec::new();
    for path in paths {
        let taxonomy = Taxonomy::from_file(
            path.join("taxo.k2d").to_str().ok_or_else(invalid_path)?,
            mapped,
        )?;
        let hash = CompactHashTable::from_file(
            path.join("hash.k2d").to_str().ok_or_else(invalid_path)?,
            mapped,
        )?;

        hash.validate_taxonomy_size(taxonomy.node_count())?;
        let opts = read_options(path.join("opts.k2d").to_str().ok_or_else(invalid_path)?)?;
        if !multi || skip_counts {
            writeln!(stats, "# Database: {}", path.display())?;
            write_metadata(&mut stats, &opts, &taxonomy, &hash)?;
        }
        if !skip_counts {
            let (counters, count) = count_taxa(&hash, &taxonomy, threads)?;
            total += count;
            root_count += counters.get(&1).map_or(0, |counter| counter.n_reads);
            reports.push((path, taxonomy, counters));
        }
    }

    let stdout = io::stdout();
    let mut out: Box<dyn Write> = match output {
        None | Some("-") => Box::new(stdout.lock()),
        Some(path) => Box::new(BufWriter::new(crate::utilities::create_output(path)?)),
    };
    out.write_all(&stats)?;
    if multi && !skip_counts && !mpa_style {
        // Both synthetic rows describe the whole database, not a partition.
        if report_zeros {
            writeln!(out, "0.00\t0\t0\tU\t0\tunclassified")?;
        }
        let percentage = partition_percentage(total, total);
        writeln!(out, "{percentage:.2}\t{total}\t{root_count}\tR\t1\troot\t")?;
    }
    for (path, taxonomy, counters) in reports {
        let mut report = Vec::new();
        if mpa_style {
            if multi {
                writeln!(out, "# Database: {}", path.display())?;
            }
            reports::write_mpa_style(&mut report, report_zeros, &taxonomy, &counters)?;
        } else {
            reports::write_kraken_style(
                &mut report,
                report_zeros,
                false,
                &taxonomy,
                &counters,
                total,
                0,
            )?;
        }
        if multi && !mpa_style {
            let report = std::str::from_utf8(&report)
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
            for line in report.lines() {
                if !matches!(line.split('\t').nth(4), Some("0" | "1")) {
                    // RC2 recalculates percentages after joining partitions.
                    let (_, row) = line.split_once('\t').ok_or_else(invalid_report)?;
                    let count = row
                        .split('\t')
                        .next()
                        .and_then(|n| n.parse::<u64>().ok())
                        .ok_or_else(invalid_report)?;
                    writeln!(out, "{:.2}\t{}", partition_percentage(count, total), row)?;
                }
            }
        } else {
            out.write_all(&report)?;
        }
    }
    out.flush()
}

fn invalid_report() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid partition report row")
}

fn partition_percentage(count: u64, total: u64) -> f64 {
    if total == 0 {
        0.0
    } else {
        (count as f64 / total as f64) * 100.0
    }
}

fn invalid_path() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidInput,
        "database path is not valid UTF-8",
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standalone_basenames_use_the_current_database_directory() {
        let cwd = std::env::current_dir().unwrap();
        assert_eq!(
            index_inputs(&["hash.k2d", "opts.k2d", "taxo.k2d"]).unwrap(),
            database_files(&[cwd]).unwrap()
        );
    }

    #[test]
    fn incomplete_database_never_falls_back_to_a_backup() {
        let root = tempfile::tempdir().unwrap();
        let db = root.path();
        let backup = db.join("backup");
        fs::create_dir(&backup).unwrap();
        for name in DATABASE_FILES {
            fs::write(backup.join(name), b"").unwrap();
        }
        for name in ["hash.k2d", "opts.k2d"] {
            fs::write(db.join(name), b"").unwrap();
            let error = resolve_in_search_path(&[db.display().to_string()], None).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            fs::remove_file(db.join(name)).unwrap();
        }
    }

    #[cfg(unix)]
    #[test]
    fn linked_sibling_cannot_become_a_partial_partition() {
        let root = tempfile::tempdir().unwrap();
        let other = tempfile::tempdir().unwrap();
        let child = root.path().join("arbitrary");
        fs::create_dir(&child).unwrap();
        std::os::unix::fs::symlink(other.path(), root.path().join("notes")).unwrap();
        let inputs = database_files(&[child]).unwrap();
        for dir in [root.path().join("notes"), other.path().to_owned()] {
            let target = dir.join("hash.k2d");
            assert!(check_database_outputs(&inputs, &[target.to_str().unwrap()]).is_err());
        }
    }

    #[test]
    fn split_database_outputs_cannot_create_partial_partitions() {
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let child = root.join("arbitrary");
        fs::create_dir(&child).unwrap();
        for name in DATABASE_FILES {
            fs::write(child.join(name), b"").unwrap();
        }
        let sibling = root.join("notes");
        fs::create_dir(&sibling).unwrap();
        let resolved = resolve_in_search_path(&[root.display().to_string()], None).unwrap();
        let hash = child.join("hash.k2d");
        for inputs in [
            database_files(&resolved).unwrap(),
            index_inputs(&[hash.to_str().unwrap()]).unwrap(),
        ] {
            for name in DATABASE_FILES {
                let target = sibling.join(name);
                let error =
                    check_database_outputs(&inputs, &[target.to_str().unwrap()]).unwrap_err();
                assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
                assert!(!target.exists());
            }
            check_database_outputs(&inputs, &[sibling.join("run.log").to_str().unwrap()]).unwrap();
        }
    }

    #[cfg(unix)]
    #[test]
    fn partition_alias_protects_real_parent_maps() {
        let db = tempfile::tempdir().unwrap();
        let work = tempfile::tempdir().unwrap();
        let part = db.path().join("release_part_1");
        fs::create_dir(&part).unwrap();
        let alias = work.path().join("current");
        std::os::unix::fs::symlink(part, &alias).unwrap();
        let inputs = database_files(&[alias]).unwrap();
        let map = db.path().join("seqid2taxid.map");
        assert!(check_database_outputs(&inputs, &[map.to_str().unwrap()]).is_err());
    }

    #[test]
    fn split_database_protects_combined_maps_even_with_one_child() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        let part = db.join("release_part_1");
        fs::create_dir(&part).unwrap();
        let sibling = db.join("release_part_2");
        fs::create_dir(&sibling).unwrap();
        for name in DATABASE_FILES {
            fs::write(sibling.join(name), b"").unwrap();
        }
        let sibling_map = sibling.join("seqid2taxid.map");
        fs::write(&sibling_map, "retained").unwrap();
        let map = db.join("seqid2taxid.map");
        fs::write(&map, b"original").unwrap();
        let alias = db.join("alias.log");
        fs::hard_link(&map, &alias).unwrap();
        let hash = part.join("hash.k2d");
        for inputs in [
            index_inputs(&[hash.to_str().unwrap()]).unwrap(),
            database_files(&[part]).unwrap(),
        ] {
            for output in [&map, &alias, &sibling_map, &db.join("prelim_map.txt")] {
                assert!(check_database_outputs(&inputs, &[output.to_str().unwrap()]).is_err());
            }
        }
    }

    #[test]
    fn sidecar_aliases_are_protected_for_single_and_partitioned_databases() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        fs::create_dir(db.join("taxonomy")).unwrap();
        fs::write(db.join("taxonomy/nodes.dmp"), b"original").unwrap();
        fs::hard_link(db.join("taxonomy/nodes.dmp"), db.join("alias.log")).unwrap();
        let hash = db.join("hash.k2d");
        for inputs in [
            index_inputs(&[hash.to_str().unwrap()]).unwrap(),
            database_files(&[db.to_owned()]).unwrap(),
            database_files(&[db.join("other"), db.to_owned()]).unwrap(),
        ] {
            for name in [
                "alias.log",
                "seqid2taxid.map",
                "taxonomy/names.dmp",
                "nodes.dmp",
            ] {
                let output = db.join(name);
                assert!(
                    check_database_outputs(&inputs, &[output.to_str().unwrap()]).is_err(),
                    "{name}"
                );
            }
            check_database_outputs(&inputs, &[db.join("run.log").to_str().unwrap()]).unwrap();
        }
    }

    #[test]
    fn database_search_supports_nested_relative_names() {
        let root = tempfile::tempdir().unwrap();
        let db = root.path().join("release/partition");
        fs::create_dir_all(&db).unwrap();
        for file in DATABASE_FILES {
            fs::write(db.join(file), b"").unwrap();
        }
        let search = std::env::join_paths([root.path()]).unwrap();
        let resolved =
            resolve_in_search_path(&["release/partition".into()], Some(&search)).unwrap();
        assert_eq!(resolved, [db]);
    }

    #[cfg(unix)]
    #[test]
    fn database_search_stops_on_metadata_errors() {
        let root = tempfile::tempdir().unwrap();
        let first = root.path().join("first");
        let second = root.path().join("second");
        let name = root.path().file_name().unwrap().to_str().unwrap();
        let db = second.join(name);
        fs::create_dir(&first).unwrap();
        fs::create_dir_all(&db).unwrap();
        for file in DATABASE_FILES {
            fs::write(db.join(file), b"").unwrap();
        }
        let search = std::env::join_paths([&first, &second]).unwrap();
        let resolve = || resolve_in_search_path(&[name.into()], Some(&search));
        assert_eq!(resolve().unwrap(), [db]);
        let broken = first.join(name);
        std::os::unix::fs::symlink(name, &broken).unwrap();
        let error = resolve().unwrap_err();
        assert_eq!(error.kind(), broken.metadata().unwrap_err().kind());
        assert!(error.to_string().contains(broken.to_str().unwrap()));
    }

    #[test]
    fn partition_search_rejects_partial_indexes_without_skipping_siblings() {
        let root = tempfile::tempdir().unwrap();
        let db = root.path();
        let complete = db.join("complete");
        let partial = db.join("partial");
        for dir in [&complete, &partial] {
            fs::create_dir(dir).unwrap();
            for name in DATABASE_FILES {
                fs::write(dir.join(name), b"").unwrap();
            }
        }
        fs::write(db.join("taxo.k2d"), b"").unwrap();
        fs::create_dir(db.join("taxonomy")).unwrap();
        fs::create_dir(db.join(".kraken-build-stage")).unwrap();
        fs::write(db.join(".kraken-build-stage/hash.k2d"), b"").unwrap();
        let resolve = || resolve_in_search_path(&[db.display().to_string()], None);
        let children = resolve().unwrap();
        assert_eq!(children, [complete, partial.clone()]);
        let hash = children[0].join("hash.k2d");
        for inputs in [
            database_files(&children).unwrap(),
            index_inputs(&[hash.to_str().unwrap()]).unwrap(),
        ] {
            assert!(
                check_database_outputs(&inputs, &[db.join("taxo.k2d").to_str().unwrap()]).is_err()
            );
        }
        for name in DATABASE_FILES {
            let component = partial.join(name);
            fs::remove_file(&component).unwrap();
            let error = resolve().unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert!(error.to_string().contains(component.to_str().unwrap()));
            fs::write(component, b"").unwrap();
        }
    }

    #[cfg(unix)]
    #[test]
    fn partition_search_propagates_metadata_errors() {
        let root = tempfile::tempdir().unwrap();
        let db = root.path();
        let complete = db.join("complete");
        let broken = db.join("broken");
        fs::create_dir(&complete).unwrap();
        fs::create_dir(&broken).unwrap();
        for name in DATABASE_FILES {
            fs::write(complete.join(name), b"").unwrap();
        }
        let path = broken.join("hash.k2d");
        std::os::unix::fs::symlink("hash.k2d", &path).unwrap();
        let error = resolve_in_search_path(&[db.display().to_string()], None).unwrap_err();
        assert_eq!(error.kind(), path.metadata().unwrap_err().kind());
        assert!(error.to_string().contains(path.to_str().unwrap()));
        let error = resolve_in_search_path(&[broken.display().to_string()], None).unwrap_err();
        assert_eq!(error.kind(), path.metadata().unwrap_err().kind());
        assert!(error.to_string().contains(path.to_str().unwrap()));
    }

    #[test]
    fn test_inspect_partition_directory_combines_report_totals() {
        let reference = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference");
        if !reference.is_dir() {
            return;
        }
        let temp = tempfile::tempdir().unwrap();
        let partitions = temp.path().join("partitions");
        for name in ["a", "b"] {
            let db = partitions.join(name);
            fs::create_dir_all(&db).unwrap();
            for file in DATABASE_FILES {
                fs::copy(reference.join(file), db.join(file)).unwrap();
            }
        }
        fs::create_dir(partitions.join("empty")).unwrap();
        for name in [".kraken-build-staged", ".kraken-backup-previous"] {
            let path = partitions.join(name);
            fs::create_dir(&path).unwrap();
            for file in DATABASE_FILES {
                fs::write(path.join(file), b"temporary").unwrap();
            }
        }
        let output = temp.path().join("inspect.tsv");
        inspect_databases(
            &[partitions.display().to_string()],
            output.to_str(),
            true,
            false,
            false,
            false,
            1,
        )
        .unwrap();
        let report = fs::read_to_string(&output).unwrap();
        inspect_databases(
            &[partitions.display().to_string()],
            output.to_str(),
            true,
            false,
            false,
            false,
            3,
        )
        .unwrap();
        assert_eq!(fs::read_to_string(&output).unwrap(), report);
        let mut lines = report.lines();
        let root: Vec<_> = lines.next().unwrap().split('\t').collect();
        let table = CompactHashTable::from_file(reference.join("hash.k2d").to_str().unwrap(), true)
            .unwrap();
        assert_eq!(root[1].parse::<usize>().unwrap(), 2 * table.size());
        assert_eq!(root[3..6], ["R", "1", "root"]);
        assert!(lines.all(|line| line.split('\t').nth(4) != Some("1")));
        inspect_databases(
            &[partitions.display().to_string()],
            output.to_str(),
            true,
            false,
            false,
            true,
            2,
        )
        .unwrap();
        let report = fs::read_to_string(&output).unwrap();
        assert_eq!(report.matches("\tU\t0\tunclassified").count(), 1);
        assert!(report.starts_with("0.00\t0\t0\tU\t0\tunclassified\n100.00\t"));
        for skip_counts in [false, true] {
            inspect_databases(
                &[partitions.display().to_string()],
                output.to_str(),
                false,
                skip_counts,
                !skip_counts,
                false,
                2,
            )
            .unwrap();
            let text = fs::read_to_string(&output).unwrap();
            assert_eq!(text.matches("# Database: ").count(), 2);
            if skip_counts {
                assert_eq!(text.matches("# Table capacity: ").count(), 2);
            } else {
                assert!(text
                    .lines()
                    .any(|line| !line.starts_with('#') && line.split('\t').count() == 2));
            }
        }
    }

    #[test]
    fn inspection_rejects_inconsistent_occupancy_before_opening_output() {
        use std::io::{Seek, SeekFrom};
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference");
        let db = tempfile::tempdir().unwrap();
        for name in DATABASE_FILES {
            fs::copy(source.join(name), db.path().join(name)).unwrap();
        }
        let mut hash = fs::File::options()
            .write(true)
            .open(db.path().join("hash.k2d"))
            .unwrap();
        hash.seek(SeekFrom::Start(8)).unwrap();
        hash.write_all(&0u64.to_le_bytes()).unwrap();
        drop(hash);
        let output = db.path().join("report");
        fs::write(&output, "previous").unwrap();
        for mapped in [true, false] {
            let error = inspect_databases(
                &[db.path().display().to_string()],
                output.to_str(),
                mapped,
                false,
                false,
                false,
                2,
            )
            .unwrap_err();
            assert!(error.to_string().contains("occupied cells"), "{error}");
            assert_eq!(fs::read(&output).unwrap(), b"previous");
        }
    }

    #[test]
    fn test_partition_rounding() {
        assert_eq!(format!("{:.2}", partition_percentage(23, 160)), "14.37");
    }

    #[test]
    fn test_mask2str() {
        assert_eq!(mask2str(0b1011, 4), "1011");
        assert_eq!(mask2str(0, 3), "000");
    }

    #[test]
    fn test_parse_command_line() {
        let args = vec![
            "dump_table".to_string(),
            "-H".to_string(),
            "hash".to_string(),
            "-t".to_string(),
            "taxo".to_string(),
            "-o".to_string(),
            "opts".to_string(),
            "-msz".to_string(),
        ];
        let mut opts = Options::default();
        parse_command_line(&args, &mut opts).unwrap();
        assert_eq!(opts.hashtable_filename, "hash");
        assert_eq!(opts.output_filename, "/dev/fd/1");
        assert!(opts.use_mpa_style);
        assert!(opts.report_zeros);
        assert!(opts.skip_counts);
        assert_eq!(opts.num_threads, 1);
        let mut args = args;
        args.push("-p3".into());
        parse_command_line(&args, &mut opts).unwrap();
        assert_eq!(opts.num_threads, 3);
        for invalid in [0, rayon::max_num_threads() + 1] {
            args.push(format!("-p{invalid}"));
            assert!(parse_command_line(&args, &mut opts).is_err());
            args.pop();
        }
    }

    #[test]
    fn test_usage() {
        let text = usage(0);
        assert!(text.contains("Usage: dump_table <options>"));
        assert!(text.contains("-H FILENAME"));
    }
}

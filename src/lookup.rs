use ahash::AHashMap as HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, IsTerminal, Write};
use std::path::Path;

use crate::mmap_file::MMapFile;
use crate::types::TaxId;

fn lookup_targets(filename: &str, mut add: impl FnMut(&str, &str)) -> io::Result<()> {
    for (number, line) in BufReader::new(File::open(filename)?).lines().enumerate() {
        let line = line?;
        // A tab-delimited target can have a literal '#' prefix in its FASTA ID.
        if line.trim().is_empty() || (line.starts_with('#') && !line.contains('\t')) {
            continue;
        }
        let mut fields = line.split('\t');
        let id = fields.next().unwrap();
        let key = fields.next().unwrap_or_default();
        if id == "#seqid" && matches!(key, "accession" | "accnum") {
            continue;
        }
        // The builder splits its map on ASCII whitespace. An ID containing
        // a second token could make that token the taxid on re-read.
        if id.is_empty()
            || id
                .bytes()
                .any(|b| b.is_ascii_whitespace() || matches!(b, 0 | 1 | 11))
            || key.trim().is_empty()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid lookup entry in {filename} at line {}", number + 1),
            ));
        }
        add(id, key);
    }
    Ok(())
}

fn invalid_mapping(path: &str, index: usize) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid accession mapping in {path} at line {}", index + 1),
    )
}

// Apply the same structural checks to streamed and mapped tables. Keep
// both identifiers borrowed, including on the multi-gigabyte CLI path.
fn parse_mapping<'a>(
    line: &'a str,
    path: &str,
    index: usize,
) -> io::Result<Option<([&'a str; 2], TaxId)>> {
    if line.trim().is_empty() || line.starts_with('#') || (index == 0 && line == "header") {
        return Ok(None);
    }
    let invalid = || invalid_mapping(path, index);
    let mut fields = line.split('\t');
    let accession = fields.next().ok_or_else(invalid)?;
    let version = fields.next().ok_or_else(invalid)?;
    let value = fields.next().ok_or_else(invalid)?;
    if accession == "accession" && version == "accession.version" && value == "taxid" {
        return Ok(None);
    }
    if accession.is_empty() && version.is_empty() {
        return Err(invalid());
    }
    let taxid = value.parse::<TaxId>().map_err(|_| invalid())?;
    Ok(Some(([accession, version], taxid)))
}

/// Look up accession numbers in NCBI accession-to-taxid map files.
///
/// `accession_file` is a TSV where column 2 of each line is an accession to
/// resolve (typically the `prelim_map.txt` produced by library scanning).
/// Each `map_files` entry follows the NCBI `accession2taxid` schema:
/// `accession\taccession.version\ttaxid\tgi` per line (optional header row);
/// both the bare accession and the `accession.version` form are matched.
/// Returns a map from accession (as originally listed in `accession_file`) to
/// its resolved [`TaxId`], with `0` for unmapped entries.
/// The first nonzero match wins. Conflicting later matches produce a warning.
pub fn lookup_accession_numbers(
    accession_file: &str,
    map_files: &[String],
) -> io::Result<HashMap<String, TaxId>> {
    lookup_with_warnings(accession_file, map_files, &mut io::stderr())
}

pub(crate) fn lookup_with_warnings(
    accession_file: &str,
    map_files: &[String],
    warnings: &mut impl Write,
) -> io::Result<HashMap<String, TaxId>> {
    // Read accessions to look up
    let mut accessions: HashMap<String, TaxId> = HashMap::new();
    lookup_targets(accession_file, |_, key| {
        accessions.insert(key.to_owned(), 0);
    })?;

    for map_file in map_files {
        let file = BufReader::new(File::open(map_file)?);
        for (number, line) in file.lines().enumerate() {
            let line = line?;
            let Some((keys, taxid)) = parse_mapping(&line, map_file, number)? else {
                continue;
            };
            for key in keys {
                if let Some(first) = accessions.get_mut(key) {
                    if taxid == 0 {
                        return Err(invalid_mapping(map_file, number));
                    }
                    if *first == 0 {
                        *first = taxid;
                    } else if *first != taxid {
                        writeln!(warnings, "Conflicting taxids for {key}: keeping {first}, ignoring {taxid} from {map_file}")?;
                    }
                }
            }
        }
    }

    Ok(accessions)
}

/// Open the destination for resolved `seqid\ttaxid` lines: a file if
/// `output_filename` is `Some`, otherwise stdout (matching the C++ behaviour
/// of writing to `std::cout`).
fn open_lookup_writer(output_filename: Option<&str>) -> io::Result<Box<dyn Write>> {
    match output_filename {
        Some(path) => Ok(Box::new(crate::utilities::create_output(path)?)),
        None => Ok(Box::new(io::stdout())),
    }
}

/// Core driver behind the `lookup_accession_numbers` CLI; writable target is
/// abstracted so tests can capture stdout.
///
/// `args[1]` is the `seqid\taccnum` lookup file (one accession may map to many
/// seqids). `args[2..]` are NCBI `accession2taxid` maps, each with an optional header
/// line followed by `accession\taccession.version\ttaxid\tgi` rows; files are
/// memory-mapped via [`MMapFile`] and scanned linearly. For each hit, every
/// associated `seqid\ttaxid` is written to `writer`; matched accessions are
/// removed from the working set so iteration stops as soon as everything has
/// been resolved. Any accessions still unmapped at the end are written to
/// `unmapped.txt` in the current directory (matching the C++ behaviour).
fn lookup_accession_numbers_main_inner(
    args: &[String],
    writer: &mut dyn Write,
    unmapped: &Path,
) -> io::Result<()> {
    if args.len() < 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "Usage: lookup_accession_numbers <lookup file> <accmaps>",
        ));
    }

    let mut target_lists: HashMap<String, Vec<String>> = HashMap::new();
    lookup_targets(&args[1], |id, key| {
        target_lists
            .entry(key.to_owned())
            .or_default()
            .push(id.to_owned());
    })?;

    let initial_target_count = target_lists.len();
    let mut stderr = io::stderr();
    let tty = stderr.is_terminal();
    if tty {
        write!(stderr, "\rFound 0/{initial_target_count} targets...")?;
        stderr.flush()?;
    }

    let mut accessions_searched = 0u64;
    for map_filename in &args[2..] {
        if target_lists.is_empty() {
            break;
        }
        let accmap_file = MMapFile::open_read_only(map_filename)?;
        let data = accmap_file.as_slice();
        // A final TSV row need not have a trailing newline. Avoid allocating
        // accession strings for every row of multi-gigabyte mapping tables.
        for (index, line) in data.split(|&byte| byte == b'\n').enumerate() {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let line =
                std::str::from_utf8(line).map_err(|_| invalid_mapping(map_filename, index))?;
            let Some((keys, taxid)) = parse_mapping(line, map_filename, index)? else {
                continue;
            };
            accessions_searched += 1;
            let mut matched = false;
            for key in keys {
                if let Some(seqids) = target_lists.remove(key) {
                    if taxid == 0 {
                        return Err(invalid_mapping(map_filename, index));
                    }
                    for seqid in seqids {
                        writeln!(writer, "{seqid}\t{taxid}")?;
                    }
                    matched = true;
                }
            }
            if matched {
                if tty {
                    write!(
                        stderr,
                        "\rFound {}/{} targets, searched through {} accession IDs...",
                        initial_target_count - target_lists.len(),
                        initial_target_count,
                        accessions_searched
                    )?;
                    stderr.flush()?;
                }
                if target_lists.is_empty() {
                    break;
                }
            }

            if accessions_searched.is_multiple_of(10_000_000) && tty {
                write!(
                    stderr,
                    "\rFound {}/{} targets, searched through {} accession IDs...",
                    initial_target_count - target_lists.len(),
                    initial_target_count,
                    accessions_searched
                )?;
                stderr.flush()?;
            }
        }
    }

    writer.flush()?;
    if tty {
        write!(stderr, "\r")?;
    }
    writeln!(
        stderr,
        "Found {}/{} targets, searched through {} accession IDs, search complete.",
        initial_target_count - target_lists.len(),
        initial_target_count,
        accessions_searched
    )?;

    if !target_lists.is_empty() {
        writeln!(
            stderr,
            "lookup_accession_numbers: {}/{} accession numbers remain unmapped, see unmapped.txt in DB directory",
            target_lists.len(),
            initial_target_count
        )?;
        if let Some(path) = unmapped.to_str() {
            crate::utilities::check_output_paths(
                &args[1..],
                &[crate::utilities::KRAKEN_OUTPUT_STDOUT, path],
            )?;
        }
        let mut ofs = crate::utilities::create_output(unmapped)?;
        for accnum in target_lists.keys() {
            writeln!(ofs, "{accnum}")?;
        }
    }

    Ok(())
}

/// CLI entry point for `lookup_accession_numbers`.
///
/// Forwards to [`lookup_accession_numbers_main_inner`] with stdout as the
/// output sink, matching the original C++ binary.
pub fn lookup_accession_numbers_main(args: &[String]) -> io::Result<()> {
    if args.len() >= 3 {
        crate::utilities::check_output_paths(
            &args[1..],
            &[crate::utilities::KRAKEN_OUTPUT_STDOUT],
        )?;
    }
    let mut writer = open_lookup_writer(None)?;
    lookup_accession_numbers_main_inner(args, &mut writer, Path::new("unmapped.txt"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;
    use tempfile::tempdir;

    /// Round-trip [`lookup_accession_numbers`] on tiny synthetic accession and
    /// map files, asserting both bare and `accession.version` resolution.
    #[test]
    fn test_lookup_accession_numbers_helper() {
        let dir = tempdir().unwrap();
        let accession_path = dir.path().join("lookup.txt");
        let map_path = dir.path().join("map.tsv");
        fs::write(&accession_path, "seq1\tACC1\nseq2\tACC2.1\n").unwrap();
        fs::write(
            &map_path,
            "accession\taccession.version\ttaxid\tgi\nACC1\tACC1.1\t111\t0\nACC2\tACC2.1\t222\t0\n",
        )
        .unwrap();

        let result = lookup_accession_numbers(
            accession_path.to_str().unwrap(),
            &[map_path.to_str().unwrap().to_string()],
        )
        .unwrap();
        assert_eq!(result.get("ACC1"), Some(&111));
        assert_eq!(result.get("ACC2.1"), Some(&222));
    }

    #[test]
    fn lookup_rejects_ids_that_would_shift_the_taxid_column() {
        let dir = tempdir().unwrap();
        let lookup = dir.path().join("lookup");
        let name = lookup.to_str().unwrap();
        for id in ["id 22", "id\x0b22", "id\r22", "id\x0122", "id\0"] {
            fs::write(&lookup, format!("{id}\tAC\n")).unwrap();
            let err = lookup_targets(name, |_, _| panic!("invalid target accepted")).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        }
        fs::write(&lookup, "id\u{a0}22\tAC\n").unwrap();
        lookup_targets(name, |id, _| assert_eq!(id, "id\u{a0}22")).unwrap();
    }

    #[test]
    fn conflicting_accessions_keep_first_taxid_and_warn() {
        let dir = tempdir().unwrap();
        let lookup = dir.path().join("lookup");
        let first = dir.path().join("first");
        let second = dir.path().join("second");
        fs::write(&lookup, "a\tACC\nb\tACC.1\n").unwrap();
        fs::write(&first, "ACC\tACC.1\t111\t0\n").unwrap();
        fs::write(&second, "ACC\tACC.1\t111\t0\nACC\tACC.1\t222\t0\n").unwrap();
        let mut warnings = Vec::new();
        let result = lookup_with_warnings(
            lookup.to_str().unwrap(),
            &[first.display().to_string(), second.display().to_string()],
            &mut warnings,
        )
        .unwrap();
        assert_eq!(result["ACC"], 111);
        assert_eq!(result["ACC.1"], 111);
        let warnings = String::from_utf8(warnings).unwrap();
        assert_eq!(warnings.lines().count(), 2);
        assert!(warnings.contains("keeping 111, ignoring 222"));
    }

    #[test]
    fn cli_resolves_versioned_accession_without_final_newline() {
        let dir = tempdir().unwrap();
        let lookup = dir.path().join("lookup");
        let table = dir.path().join("table");
        fs::write(&lookup, "# comment\n#one\tAC\n#\tAC.1\ntwo\tAC.1\n").unwrap();
        let args = [
            "lookup".to_string(),
            lookup.display().to_string(),
            table.display().to_string(),
        ];
        for prefix in [
            "",
            "header\n",
            "# metadata\naccession\taccession.version\ttaxid\tgi\n",
        ] {
            fs::write(&table, format!("{prefix}AC\tAC.1\t42\t0")).unwrap();
            let mut output = Vec::new();
            lookup_accession_numbers_main_inner(
                &args,
                &mut output,
                &dir.path().join("unmapped.txt"),
            )
            .unwrap();
            assert_eq!(output, b"#one\t42\n#\t42\ntwo\t42\n");
            let saved = dir.path().join("resolved.map");
            fs::write(&saved, output).unwrap();
            let map = crate::build_db::read_id_to_taxon_map(saved.to_str().unwrap()).unwrap();
            assert_eq!(map["#"], 42);
        }
        fs::write(&table, "header\nAC\tAC.1\tbad\t0\n").unwrap();
        assert_eq!(
            lookup_accession_numbers(&args[1], &args[2..])
                .unwrap_err()
                .kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            lookup_accession_numbers_main_inner(
                &args,
                &mut Vec::new(),
                &dir.path().join("unmapped.txt")
            )
            .unwrap_err()
            .kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn both_lookup_paths_reject_malformed_table_rows() {
        let dir = tempdir().unwrap();
        let lookup = dir.path().join("lookup");
        let table = dir.path().join("table");
        fs::write(&lookup, "seq\tAC\n").unwrap();
        let args = [
            "lookup".to_string(),
            lookup.display().to_string(),
            table.display().to_string(),
        ];
        for (contents, number) in [
            ("AC\n", 1),
            ("# metadata\nOTHER\tOTHER.1\nAC\tAC.1\t42\n", 2),
            (
                "accession\taccession.version\ttaxid\tgi\nOTHER\tOTHER.1\tbad\n",
                2,
            ),
        ] {
            fs::write(&table, contents).unwrap();
            let errors = [
                lookup_accession_numbers(&args[1], &args[2..]).unwrap_err(),
                lookup_accession_numbers_main_inner(
                    &args,
                    &mut Vec::new(),
                    &dir.path().join("unmapped.txt"),
                )
                .unwrap_err(),
            ];
            for err in errors {
                assert_eq!(err.kind(), io::ErrorKind::InvalidData);
                assert!(err.to_string().contains(&format!("line {number}")));
            }
        }
    }

    /// Verify the CLI driver writes resolved `seqid\ttaxid` lines to its
    /// output sink and records remaining accessions in `unmapped.txt`.
    #[test]
    fn test_lookup_accession_numbers_main_writes_unmapped() {
        let dir = tempdir().unwrap();

        let lookup_path = dir.path().join("lookup.txt");
        let map_path = dir.path().join("map.tsv");
        fs::write(&lookup_path, "seq1\tACC1\nseq2\tMISS2\n").unwrap();
        fs::write(
            &map_path,
            "accession\taccession.version\ttaxid\tgi\nACC1\tACC1.1\t123\t0\n",
        )
        .unwrap();

        let args = vec![
            "lookup_accession_numbers".to_string(),
            lookup_path.to_str().unwrap().to_string(),
            map_path.to_str().unwrap().to_string(),
        ];
        let mut output = Vec::new();
        lookup_accession_numbers_main_inner(&args, &mut output, &dir.path().join("unmapped.txt"))
            .unwrap();

        let unmapped = fs::read_to_string(dir.path().join("unmapped.txt")).unwrap();
        assert!(unmapped.contains("MISS2"));
        assert_eq!(String::from_utf8(output).unwrap(), "seq1\t123\n");
    }
}

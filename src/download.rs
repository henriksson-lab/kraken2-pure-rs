mod plasmid;
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use crate::utilities::{lock_database, publish_files};
use flate2::read::MultiGzDecoder;

const NCBI_FTP_BASE: &str = "https://ftp.ncbi.nlm.nih.gov";

fn download_path(path: &Path) -> io::Result<&str> {
    path.to_str().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "download path is not valid UTF-8",
        )
    })
}

fn download_to_file(path: &str, mut source: impl io::Read) -> io::Result<u64> {
    // Stage regular files, but never rename a temporary file over a FIFO,
    // stdout redirect or device. Preserve links to existing destinations.
    let mut bytes = 0;
    crate::utilities::write_converted_file(path, |out| {
        bytes = io::copy(&mut source, out)?;
        Ok(())
    })?;
    Ok(bytes)
}

/// Download a file from a URL using `ureq` and write it verbatim to
/// `output_path`. Replaces the `wget`/`curl` calls in the original
/// `download_*.sh` and `download_taxonomy.pl` scripts. Returns the number
/// of bytes written.
pub fn download_file(url: &str, output_path: &str) -> io::Result<u64> {
    writeln!(io::stderr(), "Downloading {} ...", url)?;
    let response = ureq::get(url)
        .call()
        .map_err(|e| io::Error::other(format!("HTTP error: {e}")))?;
    let body = response.into_body().into_reader();
    let bytes = download_to_file(output_path, body)?;
    writeln!(io::stderr(), "  Downloaded {bytes} bytes to {output_path}")?;
    Ok(bytes)
}

/// Download a gzip-compressed file and write the decompressed bytes to
/// `output_path`. Used for NCBI `accession2taxid.gz` maps; replaces the
/// `wget | gunzip` pipeline used by the original shell scripts. Returns the
/// number of decompressed bytes written.
pub fn download_and_decompress_gz(url: &str, output_path: &str) -> io::Result<u64> {
    decompress_with_log(url, output_path, &mut io::stderr())
}

fn decompress_with_log(url: &str, output_path: &str, log: &mut dyn Write) -> io::Result<u64> {
    writeln!(log, "Downloading and decompressing {} ...", url)?;
    let response = ureq::get(url)
        .call()
        .map_err(|e| io::Error::other(format!("HTTP error: {e}")))?;
    let body = response.into_body().into_reader();
    let decoder = MultiGzDecoder::new(body);
    let bytes = download_to_file(output_path, decoder)?;
    writeln!(log, "  Decompressed {bytes} bytes to {output_path}")?;
    Ok(bytes)
}

/// Download and extract a `.tar.gz` archive into `output_dir`, keeping only
/// the entries whose basename appears in `keep_files` (empty `keep_files`
/// extracts everything). Replaces the `tar -xzf` invocation used by the
/// original `download_taxonomy.pl` script when fetching `taxdump.tar.gz`.
fn download_and_extract_tar_gz(
    url: &str,
    output_dir: &Path,
    keep_files: &[&str],
    log: &mut dyn Write,
) -> io::Result<()> {
    writeln!(log, "Downloading and extracting {} ...", url)?;
    let response = ureq::get(url)
        .call()
        .map_err(|e| io::Error::other(format!("HTTP error: {e}")))?;
    let body = response.into_body().into_reader();
    let decoder = MultiGzDecoder::new(body);
    let mut archive = tar::Archive::new(decoder);
    for entry in archive.entries()? {
        let mut entry = entry?;
        if !entry.header().entry_type().is_file() {
            continue;
        }
        let path = entry.path()?.to_path_buf();
        let Some(filename) = path.file_name().and_then(|name| name.to_str()) else {
            continue;
        };
        if keep_files.is_empty() || keep_files.contains(&filename) {
            let output = output_dir.join(filename);
            let mut file = File::options().write(true).create_new(true).open(output)?;
            io::copy(&mut entry, &mut file)?;
        }
    }
    // Reading the last tar entry may stop before the gzip checksum.
    io::copy(&mut archive.into_inner(), &mut io::sink())?;
    Ok(())
}

/// Download the NCBI taxonomy into `db_dir/taxonomy/`.
///
/// Native Rust replacement for the Perl `download_taxonomy.pl` workflow:
/// fetches the appropriate `accession2taxid` map(s) (`prot.accession2taxid`
/// when `protein`, otherwise the `nucl_gb`/`nucl_wgs` pair) unless
/// `skip_maps` is set, then downloads and extracts `taxdump.tar.gz` keeping
/// only `nodes.dmp`, `names.dmp`, and `merged.dmp`.
pub fn download_taxonomy(db_dir: &str, skip_maps: bool, protein: bool) -> io::Result<()> {
    download_taxonomy_with_log(db_dir, skip_maps, protein, &mut io::stderr())
}

pub(crate) fn download_taxonomy_with_log(
    db_dir: &str,
    skip_maps: bool,
    protein: bool,
    log: &mut dyn Write,
) -> io::Result<()> {
    let taxonomy_dir = PathBuf::from(db_dir).join("taxonomy");
    fs::create_dir_all(&taxonomy_dir)?;

    let stage = tempfile::Builder::new()
        .prefix(".kraken-download-")
        .tempdir_in(&taxonomy_dir)?;
    let mut files = vec!["nodes.dmp", "names.dmp", "merged.dmp"];
    let taxdump_url = format!("{NCBI_FTP_BASE}/pub/taxonomy/taxdump.tar.gz");
    download_and_extract_tar_gz(&taxdump_url, stage.path(), &files, log)?;
    if !skip_maps {
        let maps: &[&str] = if protein {
            &["prot.accession2taxid"]
        } else {
            &["nucl_gb.accession2taxid", "nucl_wgs.accession2taxid"]
        };
        for name in maps {
            let url = format!("{NCBI_FTP_BASE}/pub/taxonomy/accession2taxid/{name}.gz");
            let out = stage.path().join(name);
            decompress_with_log(&url, download_path(&out)?, log)?;
        }
        files.extend_from_slice(maps);
    }
    validate_taxonomy_download(stage.path(), &files)?;
    let _lock = lock_database(Path::new(db_dir))?;
    publish_files(stage.path(), &taxonomy_dir, &files)?;
    writeln!(log, "Taxonomy downloaded to {}", taxonomy_dir.display())?;
    Ok(())
}

fn validate_taxonomy_download(stage: &Path, files: &[&str]) -> io::Result<()> {
    for &name in files {
        let metadata = stage.join(name).metadata()?;
        if !metadata.is_file() || (name != "merged.dmp" && metadata.len() == 0) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("missing or empty taxonomy data in {name}"),
            ));
        }
    }
    Ok(())
}

/// An entry from assembly_summary.txt.
struct AssemblyEntry {
    taxid: u64,
    #[allow(dead_code)]
    asm_level: String,
    ftp_path: String,
}

/// Parse an NCBI RefSeq `assembly_summary.txt` and return one
/// [`AssemblyEntry`] per Complete Genome / Chromosome assembly with a usable
/// `ftp_path` (field 19). Comment lines and rows with `ftp_path == "na"` or
/// blank lines are skipped. Truncated records return an error. Replaces the
/// `awk`/`grep` filtering used by the original `download_genomic_library.sh`.
fn parse_assembly_summary(path: &Path) -> io::Result<Vec<AssemblyEntry>> {
    let file = BufReader::new(File::open(path)?);
    let mut entries = Vec::new();

    for line in file.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 20 || fields[19].trim().is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("incomplete assembly summary for {}", fields[0]),
            ));
        }
        let asm_level = fields[11].to_string();
        let ftp_path = fields[19].to_string();

        if ftp_path == "na" {
            continue;
        }
        // Only include Complete Genome and Chromosome level assemblies
        if asm_level != "Complete Genome" && asm_level != "Chromosome" {
            continue;
        }
        let taxid = fields[5]
            .parse::<u64>()
            .ok()
            .filter(|&id| id > 0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid taxid for assembly {}", fields[0]),
                )
            })?;
        entries.push(AssemblyEntry {
            taxid,
            asm_level,
            ftp_path,
        });
    }
    Ok(entries)
}

/// Keep the current library intact until the incoming data includes a
/// sequence header and sequence content and all writes have succeeded.
fn stage_library(
    mut output: tempfile::NamedTempFile,
    path: &Path,
    sequences: u64,
    bases: u64,
) -> io::Result<()> {
    if sequences == 0 || bases == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "downloaded library contains no sequence data",
        ));
    }
    output.flush()?;
    let (path, permissions) = crate::utilities::staged_destination(path)?;
    if let Some(perms) = permissions {
        output.as_file().set_permissions(perms)?;
    }
    output.persist(path).map_err(|error| error.error)?;
    Ok(())
}

/// Download genomes from parsed assembly entries and write to `library.fna`
/// (or `library.faa` when `protein`).
///
/// For each entry, fetches `{ftp_path}/{basename}_genomic.fna.gz` (or the
/// `_protein.faa.gz` variant), streams it through gzip, and rewrites every
/// FASTA header to `>kraken:taxid|TAXID|<original-header>` so downstream
/// build steps can recover the taxid via [`scan_fasta_for_taxids`]. Returns
/// `(projects, sequences, bases)` counts. Replaces the bulk-download loop
/// in `download_genomic_library.sh`.
fn download_genomes(
    entries: &[AssemblyEntry],
    output_path: &Path,
    protein: bool,
) -> io::Result<(u64, u64, u64)> {
    if entries.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "no assemblies matched the library selection",
        ));
    }
    let suffix = if protein {
        "_protein.faa.gz"
    } else {
        "_genomic.fna.gz"
    };
    let (destination, perms) = crate::utilities::staged_destination(output_path)?;
    let directory = destination.parent().unwrap_or_else(|| Path::new("."));
    let mut output =
        crate::utilities::staged_output(directory, ".kraken-library-", perms.is_none())?;
    let mut projects = 0;
    let mut sequences = 0;
    let mut bases = 0;

    for entry in entries {
        let ftp_path = entry.ftp_path.trim_end_matches('/');
        let basename = ftp_path.rsplit('/').next().unwrap_or("");
        let url = if let Some(path) = ftp_path.strip_prefix("ftp://") {
            format!("https://{path}/{basename}{suffix}")
        } else {
            format!("{ftp_path}/{basename}{suffix}")
        };

        write!(
            io::stderr(),
            "\rDownloading {basename} (taxid {})...",
            entry.taxid
        )?;

        let response = ureq::get(&url)
            .call()
            .map_err(|error| io::Error::other(format!("failed to download {url}: {error}")))?;
        let body = response.into_body().into_reader();
        let reader = BufReader::new(MultiGzDecoder::new(body));
        let (records, letters) = append_assembly(reader, &mut output, entry.taxid)
            .map_err(|error| io::Error::new(error.kind(), format!("{url}: {error}")))?;
        sequences += records;
        bases += letters;
        projects += 1;
    }

    stage_library(output, &destination, sequences, bases)?;
    writeln!(
        io::stderr(),
        "\nCompleted: {projects} projects, {sequences} sequences, {} {}",
        bases,
        if protein { "aa" } else { "bp" }
    )?;
    Ok((projects, sequences, bases))
}

/// Validate each assembly separately so a previous successful download
/// cannot hide an empty or incomplete FASTA response.
fn append_assembly(reader: impl BufRead, output: impl Write, taxid: u64) -> io::Result<(u64, u64)> {
    append_fasta(reader, output, |out, header| {
        writeln!(out, ">kraken:taxid|{taxid}|{header}")
    })
}

// Validate the ID before a synthetic taxid prefix can hide an empty ID.
pub(crate) fn valid_fasta_header(header: &str) -> bool {
    header
        .as_bytes()
        .first()
        .is_some_and(|b| !b.is_ascii_whitespace() && !matches!(*b, 1 | 11))
        && !header.contains(['\0', '\r', '\n'])
}

pub(crate) fn valid_fasta_line(line: &str) -> bool {
    line.bytes()
        .all(|b| b.is_ascii_graphic() && !matches!(b, b'>' | b'@' | b'+'))
}

fn append_fasta<W: Write>(
    reader: impl BufRead,
    mut output: W,
    mut write_header: impl FnMut(&mut W, &str) -> io::Result<()>,
) -> io::Result<(u64, u64)> {
    let invalid = || io::Error::new(io::ErrorKind::InvalidData, "incomplete assembly FASTA");
    let mut sequences = 0;
    let mut bases = 0;
    let mut has_bases = false;
    for line in reader.lines() {
        let line = line?;
        if line.trim_ascii().is_empty() {
            continue;
        }
        if let Some(header) = line.strip_prefix('>') {
            if !valid_fasta_header(header) || (sequences > 0 && !has_bases) {
                return Err(invalid());
            }
            write_header(&mut output, header)?;
            sequences += 1;
            has_bases = false;
        } else {
            if sequences == 0 || !valid_fasta_line(&line) {
                return Err(invalid());
            }
            writeln!(output, "{line}")?;
            bases += line.len() as u64;
            has_bases = true;
        }
    }
    if !has_bases {
        return Err(invalid());
    }
    Ok((sequences, bases))
}

fn parse_taxid(value: &str) -> io::Result<u64> {
    value
        .parse::<u64>()
        .ok()
        .filter(|&id| id > 0 && value.bytes().all(|b| b.is_ascii_digit()))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid FASTA taxid"))
}

// Match the complete taxid field, including tags after a pipe-delimited
// accession. Accepting just a numeric prefix can silently change the taxon.
fn tagged_taxid(id: &str) -> io::Result<Option<u64>> {
    let mut fields = id.split('|');
    let mut taxid = None;
    while fields.any(|s| s == "kraken:taxid") {
        let value = parse_taxid(fields.next().unwrap_or_default())?;
        if taxid.is_some_and(|previous| previous != value) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "conflicting FASTA taxids",
            ));
        }
        taxid = Some(value);
    }
    Ok(taxid)
}

/// Extract `(seqid, taxid)` pairs from FASTA identifiers containing a
/// pipe-delimited `kraken:taxid|TAXID` tag. Repeated tags must agree.
///
/// Each control-A-separated header contributes its first token, including
/// any tags. Untagged identifiers are ignored.
pub fn scan_fasta_for_taxids(fasta_path: &Path) -> io::Result<Vec<(String, u64)>> {
    let file = BufReader::new(File::open(fasta_path)?);
    let mut mappings = Vec::new();

    for line in file.lines() {
        let line = line?;
        if !line.starts_with('>') {
            continue;
        }
        let header = &line[1..];
        for seqid in crate::build_db::sequence_ids(header, "") {
            if let Some(taxid) = tagged_taxid(seqid)? {
                mappings.push((seqid.to_string(), taxid));
            }
        }
    }
    Ok(mappings)
}

/// Download a genomic library from NCBI into `db_dir/library/<library_type>/`.
///
/// Replaces `kraken2-build --download-library` (the Perl/Bash
/// `download_genomic_library.sh`):
/// - `UniVec` / `UniVec_Core`: fetches the bare file from `pub/UniVec/`,
///   rewrites every FASTA header with the synthetic taxid 28384
///   ("other sequences"), and emits `prelim_map.txt`.
/// - `plasmid` uses the RefSeq file manifest and maps accessions.
/// - `archaea`, `bacteria`, `viral`, `fungi`, `plant`, `protozoa`, `human`,
///   downloads `assembly_summary.txt`, (for `human` filters to
///   Genome Reference Consortium assemblies), then calls
///   [`download_genomes`] over [`parse_assembly_summary`] results and writes
///   `prelim_map.txt`. Other `library_type` values are rejected.
///
/// Nucleotide libraries are masked by default.
/// Protein mode produces `library.faa` and nucleotide mode produces `library.fna`.
pub fn download_library(db_dir: &str, library_type: &str, protein: bool) -> io::Result<()> {
    download_library_with_masking(db_dir, library_type, protein, true)
}

fn mask_library(path: &Path) -> io::Result<()> {
    let path = path
        .to_str()
        .ok_or_else(|| io::Error::other("invalid library path"))?;
    crate::dust::k2mask_main(&[
        "k2mask".into(),
        "-i".into(),
        path.into(),
        "-o".into(),
        path.into(),
        "-r".into(),
        "x".into(),
    ])
}

pub(crate) fn download_library_with_masking(
    db_dir: &str,
    library_type: &str,
    protein: bool,
    mask: bool,
) -> io::Result<()> {
    let refseq_dir = match library_type {
        "UniVec" | "UniVec_Core" if !protein => None,
        "UniVec" | "UniVec_Core" => {
            return Err(io::Error::other(format!(
                "{library_type} is for nucleotide databases only"
            )))
        }
        "human" => Some("vertebrate_mammalian/Homo_sapiens"),
        "archaea" | "bacteria" | "viral" | "fungi" | "plant" | "protozoa" | "plasmid" => {
            Some(library_type)
        }
        _ => {
            return Err(io::Error::other(format!(
                "Unknown library type: {library_type}"
            )))
        }
    };
    let destination = PathBuf::from(db_dir).join("library").join(library_type);
    fs::create_dir_all(&destination)?;

    let library_file = if protein {
        "library.faa"
    } else {
        "library.fna"
    };

    let stage = tempfile::Builder::new()
        .prefix(".kraken-download-")
        .tempdir_in(&destination)?;
    let library_dir = stage.path();
    check_library_mode(&destination, library_file)?;
    let source_file = match refseq_dir {
        None => {
            let url = format!("{NCBI_FTP_BASE}/pub/UniVec/{library_type}");
            let raw_path = library_dir.join(library_type);
            download_file(&url, download_path(&raw_path)?)?;

            // Add taxid 28384 ("other sequences") to all headers
            let input = BufReader::new(File::open(&raw_path)?);
            let output_path = library_dir.join(library_file);
            let mut output =
                crate::utilities::staged_output(library_dir, ".kraken-library-", true)?;
            let (sequences, bases) = append_assembly(input, &mut output, 28384)?;
            stage_library(output, &output_path, sequences, bases)?;
            library_type
        }

        Some("plasmid") => {
            plasmid::stage(library_dir, library_file, |path, dest| {
                download_file(&format!("{NCBI_FTP_BASE}/{path}"), download_path(dest)?).map(|_| ())
            })?;
            "manifest.txt"
        }
        Some(remote_dir) => {
            // Download assembly_summary.txt
            let summary_url =
                format!("{NCBI_FTP_BASE}/genomes/refseq/{remote_dir}/assembly_summary.txt");
            let summary_path = library_dir.join("assembly_summary.txt");
            download_file(&summary_url, download_path(&summary_path)?)?;

            // For human, filter to GRC assemblies only
            if library_type == "human" {
                let content = fs::read_to_string(&summary_path)?;
                let filtered: String = content
                    .lines()
                    .filter(|l| l.starts_with('#') || l.contains("Genome Reference Consortium"))
                    .map(|l| format!("{l}\n"))
                    .collect();
                fs::write(&summary_path, filtered)?;
            }

            // Parse assembly summary and download genomes
            let entries = parse_assembly_summary(&summary_path)?;
            writeln!(
                io::stderr(),
                "Found {} complete genome entries for {library_type}",
                entries.len()
            )?;

            let output_path = library_dir.join(library_file);
            download_genomes(&entries, &output_path, protein)?;

            "assembly_summary.txt"
        }
    };
    if mask && !protein {
        mask_library(&library_dir.join(library_file))?;
    }
    let _lock = lock_database(Path::new(db_dir))?;
    if library_type == "plasmid" {
        check_library_mode(&destination, library_file)?;
        publish_files(
            library_dir,
            &destination,
            &[source_file, library_file, "prelim_map.txt"],
        )?;
    } else {
        finish_library(library_dir, &destination, source_file, library_file)?;
    }

    writeln!(
        io::stderr(),
        "Library {library_type} downloaded to {}",
        destination.display()
    )?;
    Ok(())
}

// Both modes share prelim_map.txt. Check before downloading and again under
// the database lock so concurrent downloads cannot publish a mixed library.
fn check_library_mode(destination: &Path, fasta: &str) -> io::Result<()> {
    let other = destination.join(if fasta == "library.faa" {
        "library.fna"
    } else {
        "library.faa"
    });
    // A dangling alias can become a second input when the new file lands.
    match other.symlink_metadata() {
        Ok(_) => {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("incompatible library already exists at {}", other.display()),
            ))
        }
        Err(error) if error.kind() == io::ErrorKind::NotFound => {}
        Err(error) => return Err(error),
    }
    // The builder also discovers compressed, case-variant and nested inputs.
    let incompatible = if fasta == "library.faa" {
        ".fna"
    } else {
        ".faa"
    };
    let mut files = Vec::new();
    crate::build_db::library_files(destination, &mut files)?;
    for path in files {
        let name = crate::build_db::uncompressed_name(&path);
        if name.ends_with(incompatible) || (name == fasta && path != destination.join(fasta)) {
            return Err(io::Error::new(
                io::ErrorKind::AlreadyExists,
                format!("conflicting library input at {}", path.display()),
            ));
        }
    }
    Ok(())
}

fn finish_library(stage: &Path, destination: &Path, source: &str, fasta: &str) -> io::Result<()> {
    check_library_mode(destination, fasta)?;
    let mappings = scan_fasta_for_taxids(&stage.join(fasta))?;
    if mappings.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "library contains no taxid mappings",
        ));
    }
    let mut map = io::BufWriter::new(File::create(stage.join("prelim_map.txt"))?);
    for (seqid, taxid) in mappings {
        writeln!(map, "TAXID\t{seqid}\t{taxid}")?;
    }
    map.flush()?;
    drop(map);
    publish_files(stage, destination, &[source, fasta, "prelim_map.txt"])
}

const CLEAN_ENTRIES: [&str; 6] = [
    ".kraken-build-inputs",
    "data",
    "library",
    "taxonomy",
    "seqid2taxid.map",
    "prelim_map.txt",
];

// Check every component of a link target. Canonicalizing only the final
// file would overlook a link inside data/ that points back outside it.
fn check_index_links(db: &Path, directory: &Path) -> io::Result<()> {
    let mut names = vec!["hash.k2d", "taxo.k2d", "opts.k2d"];
    // RC2 split databases can link each partition's taxonomy directory
    // to the parent's. A retained map makes both dumps mandatory for
    // merging, even when the binary indexes remain intact.
    // Without a map the binary fallback still requires a consistent
    // pair of dump files (both present or both absent).
    if directory.join("taxo.k2d").try_exists()? {
        if directory != db {
            names.push("seqid2taxid.map");
        } else if db.join("taxonomy").is_dir()
            && db.join("nodes.dmp").try_exists()? != db.join("names.dmp").try_exists()?
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cleanup would expose an incomplete pair of taxonomy dumps",
            ));
        }
        // The root's taxonomy directory is removed by clean, so check the
        // flat files that would remain visible after that removal.
        if directory != db && directory.join("taxonomy").is_dir() {
            names.extend(["taxonomy/nodes.dmp", "taxonomy/names.dmp"]);
        } else {
            names.extend(["nodes.dmp", "names.dmp"]);
        }
    }
    for name in names {
        let index = directory.join(name);
        match index.symlink_metadata() {
            Err(error) if error.kind() == io::ErrorKind::NotFound => continue,
            Err(error) => return Err(error),
            Ok(_) => {}
        }
        check_retained_link(db, &index)?;
    }
    Ok(())
}

fn check_retained_link(db: &Path, index: &Path) -> io::Result<()> {
    // Resolve once up front to report broken links and cycles.
    index.metadata()?;
    let mut path = index.to_owned();
    let mut hops = 0;
    loop {
        let mut next = None;
        for component in path.ancestors().collect::<Vec<_>>().into_iter().rev() {
            let Some(parent) = component.parent() else {
                continue;
            };
            let Some(file) = component.file_name() else {
                continue;
            };
            let removed = CLEAN_ENTRIES.iter().any(|&entry| {
                if cfg!(windows) {
                    file.eq_ignore_ascii_case(std::ffi::OsStr::new(entry))
                } else {
                    file == entry
                }
            });
            if removed && parent.canonicalize()? == db {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "cleanup would break {} via {}",
                        index.display(),
                        component.display()
                    ),
                ));
            }
            if component.symlink_metadata()?.is_symlink() {
                let mut target = parent.join(component.read_link()?);
                let rest = path.strip_prefix(component).expect("ancestor of index");
                if !rest.as_os_str().is_empty() {
                    target.push(rest);
                }
                next = Some(target);
                break;
            }
        }
        let Some(target) = next else { break };
        hops += 1;
        if hops > 64 {
            return Err(io::Error::other(format!(
                "too many links in {}",
                index.display()
            )));
        }
        path = target;
    }
    Ok(())
}

/// Remove intermediate build and download files while retaining the index.
pub fn clean_db(db_dir: &str) -> io::Result<()> {
    clean_db_with_log(db_dir, None)
}

pub(crate) fn check_clean_log(db: &Path, log: &str) -> io::Result<()> {
    let db = db.canonicalize()?;
    let target = crate::utilities::destination_path(log.into())?;
    for name in CLEAN_ENTRIES {
        let removed = crate::utilities::destination_path(db.join(name))?;
        if target.starts_with(removed) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cleanup would remove the log",
            ));
        }
    }
    // A partition may be only partly built, so check even directories
    // without all three index files. Cleanup retains partition libraries
    // and accession tables, which remain inputs to the next build.
    let mut roots = vec![db.clone()];
    for entry in fs::read_dir(&db)? {
        let path = entry?.path();
        match path.metadata() {
            Ok(meta) if meta.is_dir() => {
                if !CLEAN_ENTRIES.iter().any(|name| path == db.join(name))
                    && (path.join("library").try_exists()? || path.join("taxonomy").try_exists()?)
                {
                    crate::build_db::check_build_log(&path, None, false, log)?;
                }
                roots.push(path);
            }
            Ok(_) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
    }
    crate::dump_table::check_database_outputs(&crate::dump_table::database_files(&roots)?, &[log])
}

// Count logical file sizes without following directory links. The removal
// itself stays with remove_dir_all, which also leaves link targets alone.
fn cleanup_size(path: &Path) -> io::Result<u64> {
    let mut pending = vec![path.to_owned()];
    let mut total = 0u64;
    while let Some(path) = pending.pop() {
        let metadata = path.symlink_metadata()?;
        if metadata.is_dir() {
            for entry in fs::read_dir(path)? {
                pending.push(entry?.path());
            }
        } else {
            total = total
                .checked_add(metadata.len())
                .ok_or_else(|| io::Error::other("cleanup size overflow"))?;
        }
    }
    Ok(total)
}

pub(crate) fn clean_db_with_log(db_dir: &str, mut log: Option<&mut dyn Write>) -> io::Result<()> {
    let db = Path::new(db_dir);
    if !db.metadata()?.is_dir() {
        return Err(io::Error::new(
            io::ErrorKind::NotADirectory,
            db_dir.to_owned(),
        ));
    }
    let _lock = lock_database(db)?;
    let db = db.canonicalize()?;
    check_index_links(&db, &db)?;
    let mut retained_links = Vec::new();
    let mut has_partitions = false;
    for entry in fs::read_dir(&db)? {
        let entry = entry?;
        let dir = entry.path();
        if entry.file_type()?.is_symlink() && !CLEAN_ENTRIES.iter().any(|name| dir == db.join(name))
        {
            retained_links.push(dir.clone());
        }
        match dir.metadata() {
            Ok(meta) if meta.is_dir() => {
                has_partitions |= dir.join("hash.k2d").try_exists()?;
                check_index_links(&db, &dir)?;
            }
            Ok(_) => {}
            Err(error) if error.kind() == io::ErrorKind::NotFound => {}
            Err(error) => return Err(error),
        }
    }
    // Discovery stats every top-level entry, including non-index links.
    if has_partitions && !db.join("hash.k2d").try_exists()? {
        for link in retained_links {
            check_retained_link(&db, &link)?;
        }
    }
    let mut total = 0u64;
    for name in CLEAN_ENTRIES {
        let path = db.join(name);
        let meta = match path.symlink_metadata() {
            Ok(meta) => meta,
            Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
            Err(e) => return Err(e),
        };
        if let Some(log) = log.as_deref_mut() {
            total = total
                .checked_add(cleanup_size(&path)?)
                .ok_or_else(|| io::Error::other("cleanup size overflow"))?;
            writeln!(log, "Removing {}", path.display())?;
            log.flush()?;
        }
        if meta.is_dir() && matches!(name, "data" | "taxonomy" | "library") {
            fs::remove_dir_all(path)?;
        } else {
            fs::remove_file(path)?;
        }
    }
    if let Some(log) = log {
        writeln!(log, "Cleanup complete. Removed {total} bytes.")?;
        log.flush()
    } else {
        writeln!(io::stderr(), "Cleanup complete.")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn download_preserves_links_and_existing_data_on_read_error() {
        let dir = tempfile::tempdir().unwrap();
        let dest = dir.path().join("dest");
        let link = dir.path().join("link");
        std::os::unix::fs::symlink("dest", &link).unwrap();
        let path = link.to_str().unwrap();
        assert_eq!(download_to_file(path, &b"previous"[..]).unwrap(), 8);
        assert!(link.is_symlink());
        let truncated = MultiGzDecoder::new(&b"\x1f\x8b"[..]);
        assert!(download_to_file(path, truncated).is_err());
        assert_eq!(fs::read(&dest).unwrap(), b"previous");
        assert_eq!(download_to_file(path, &b"new"[..]).unwrap(), 3);
        assert!(link.is_symlink());
        assert_eq!(fs::read(dest).unwrap(), b"new");
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn download_propagates_device_write_failure() {
        let dir = tempfile::tempdir().unwrap();
        let link = dir.path().join("device");
        std::os::unix::fs::symlink("/dev/full", &link).unwrap();
        let err = download_to_file(link.to_str().unwrap(), &b"data"[..]).unwrap_err();
        assert_eq!(err.raw_os_error(), Some(libc::ENOSPC));
        assert!(link.is_symlink());
    }

    #[test]
    fn explicit_taxid_must_be_a_complete_positive_number() {
        assert_eq!(tagged_taxid("AC.1|kraken:taxid|42").unwrap(), Some(42));
        assert_eq!(tagged_taxid("AC.1|kraken:taxid|42|x").unwrap(), Some(42));
        assert_eq!(tagged_taxid("AC.1").unwrap(), None);
        assert_eq!(
            tagged_taxid("kraken:taxid|42|AC.1|kraken:taxid|42").unwrap(),
            Some(42)
        );
        for suffix in ["9", "42bad", ""] {
            let id = format!("kraken:taxid|42|AC.1|kraken:taxid|{suffix}");
            assert_eq!(
                tagged_taxid(&id).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        for field in ["", "0", "7bad", "+42", "18446744073709551616"] {
            let id = format!("AC.1|kraken:taxid|{field}|x");
            assert_eq!(
                tagged_taxid(&id).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    fn nucleotide_download_masks_repeats_and_preserves_headers() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("library.fna");
        fs::write(&path, format!(">NC_1.2 title\n{}\n", "A".repeat(100))).unwrap();
        mask_library(&path).unwrap();
        let output = fs::read_to_string(path).unwrap();
        assert!(output.starts_with(">NC_1.2 title\n"));
        assert_eq!(output.matches('x').count(), 100);
    }

    #[test]
    fn rejects_empty_taxonomy_except_redirects() {
        let dir = tempfile::tempdir().unwrap();
        let files = [
            "nodes.dmp",
            "names.dmp",
            "merged.dmp",
            "prot.accession2taxid",
        ];
        for file in files {
            fs::write(dir.path().join(file), "").unwrap();
        }
        for file in ["nodes.dmp", "names.dmp", "prot.accession2taxid"] {
            assert!(validate_taxonomy_download(dir.path(), &files).is_err());
            fs::write(dir.path().join(file), "data").unwrap();
        }
        validate_taxonomy_download(dir.path(), &files).unwrap();
    }

    #[test]
    fn invalid_library_does_not_create_directories() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().to_str().unwrap();
        assert!(download_library(db, "unknown", false).is_err());
        assert!(download_library(db, "UniVec", true).is_err());
        assert!(!dir.path().join("library").exists());
    }

    #[test]
    fn library_mode_matches_compressed_build_inputs() {
        for name in ["library.FAA.gz", "other.faa.XZ", "library.fna.bz2"] {
            let db = tempfile::tempdir().unwrap();
            fs::write(db.path().join(name), "original").unwrap();
            assert_eq!(
                check_library_mode(db.path(), "library.fna")
                    .unwrap_err()
                    .kind(),
                io::ErrorKind::AlreadyExists
            );
        }
    }

    #[cfg(unix)]
    #[test]
    fn invalid_download_path_encoding_is_an_error() {
        use std::os::unix::ffi::OsStrExt;
        let path = Path::new(std::ffi::OsStr::from_bytes(b"bad\xff/path"));
        assert!(download_path(path).is_err());
    }

    #[cfg(unix)]
    #[test]
    fn cleanup_preserves_partition_discovery_links() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        fs::create_dir(db.join("part")).unwrap();
        for name in ["hash.k2d", "taxo.k2d", "opts.k2d"] {
            fs::write(db.join("part").join(name), "index").unwrap();
        }
        fs::create_dir(db.join("data")).unwrap();
        fs::write(db.join("data/cache"), "old").unwrap();
        std::os::unix::fs::symlink("data/cache", db.join("latest")).unwrap();
        assert!(clean_db(db.to_str().unwrap()).is_err());
        assert_eq!(fs::read(db.join("latest")).unwrap(), b"old");
    }

    #[cfg(unix)]
    #[test]
    fn library_publication_rejects_dangling_opposite_mode_links() {
        for (incoming, other) in [
            ("library.fna", "library.faa"),
            ("library.faa", "library.fna"),
        ] {
            let db = tempfile::tempdir().unwrap();
            std::os::unix::fs::symlink(incoming, db.path().join(other)).unwrap();
            assert_eq!(
                check_library_mode(db.path(), incoming).unwrap_err().kind(),
                io::ErrorKind::AlreadyExists
            );
        }
    }

    #[test]
    fn library_and_map_are_published_together() {
        let destination = tempfile::tempdir().unwrap();
        let db = destination.path();
        let stage = tempfile::Builder::new()
            .prefix(".kraken-download-")
            .tempdir_in(db)
            .unwrap();
        let path = stage.path();
        let fasta = "library.fna";
        let map = "prelim_map.txt";
        fs::write(db.join(fasta), "old").unwrap();
        fs::write(db.join(map), "old map").unwrap();
        fs::write(path.join("library.faa"), ">kraken:taxid|42|abc\nAAAA\n").unwrap();
        assert_eq!(
            finish_library(path, db, "assembly_summary.txt", "library.faa")
                .unwrap_err()
                .kind(),
            io::ErrorKind::AlreadyExists
        );
        assert_eq!(fs::read(db.join(map)).unwrap(), b"old map");
        fs::write(path.join("UniVec"), "raw").unwrap();
        fs::write(path.join(fasta), ">kraken:taxid|42|abc\nACGT\n").unwrap();
        fs::create_dir(path.join(map)).unwrap();
        assert!(finish_library(path, db, "UniVec", fasta).is_err());
        assert_eq!(fs::read(db.join(fasta)).unwrap(), b"old");
        assert_eq!(fs::read(db.join(map)).unwrap(), b"old map");
        fs::remove_dir(path.join(map)).unwrap();
        finish_library(path, db, "UniVec", fasta).unwrap();
        assert_eq!(
            fs::read(db.join(map)).unwrap(),
            b"TAXID\tkraken:taxid|42|abc\t42\n"
        );
        assert_eq!(
            fs::read(db.join(fasta)).unwrap(),
            b">kraken:taxid|42|abc\nACGT\n"
        );
    }

    #[test]
    fn cleanup_log_protects_retained_partition_inputs() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        let partition = db.join("release_part_1");
        let library = partition.join("library/gtdb");
        let taxonomy = partition.join("taxonomy");
        fs::create_dir_all(&library).unwrap();
        fs::create_dir(&taxonomy).unwrap();
        for path in [
            library.join("prelim_map.txt"),
            library.join("library.fna"),
            taxonomy.join("nucl.accession2taxid"),
        ] {
            fs::write(&path, b"original").unwrap();
            let alias = db.join("alias.log");
            fs::hard_link(&path, &alias).unwrap();
            for target in [&path, &alias] {
                assert!(check_clean_log(db, target.to_str().unwrap()).is_err());
            }
            fs::remove_file(alias).unwrap();
        }
        assert!(check_clean_log(db, library.join("new.fna").to_str().unwrap()).is_err());
        check_clean_log(db, db.join("cleanup.log").to_str().unwrap()).unwrap();
    }

    #[test]
    fn cleanup_requires_existing_database_and_removes_intermediates() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path();
        assert!(clean_db(db.join("missing").to_str().unwrap()).is_err());
        fs::create_dir(db.join("data")).unwrap();
        fs::write(db.join("prelim_map.txt"), "mapping").unwrap();
        fs::write(db.join("hash.k2d"), "index").unwrap();
        assert!(clean_db(db.join("hash.k2d").to_str().unwrap()).is_err());
        clean_db(db.to_str().unwrap()).unwrap();
        assert!(!db.join("data").exists());
        assert!(!db.join("prelim_map.txt").exists());
        assert_eq!(fs::read(db.join("hash.k2d")).unwrap(), b"index");
    }

    #[test]
    fn cleanup_does_not_expose_a_partial_flat_taxonomy() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        fs::create_dir(db.join("taxonomy")).unwrap();
        for name in [
            "taxo.k2d",
            "taxonomy/nodes.dmp",
            "taxonomy/names.dmp",
            "seqid2taxid.map",
        ] {
            fs::write(db.join(name), "original").unwrap();
        }
        for name in ["nodes.dmp", "names.dmp"] {
            fs::write(db.join(name), "stale").unwrap();
            assert!(clean_db(db.to_str().unwrap()).is_err());
            assert!(db.join("taxonomy/nodes.dmp").exists());
            assert!(db.join("seqid2taxid.map").exists());
            fs::remove_file(db.join(name)).unwrap();
        }
        clean_db(db.to_str().unwrap()).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn cleanup_protects_flat_dumps_and_markerless_siblings() {
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path().join("arbitrary");
        let notes = temp.path().join("notes");
        fs::create_dir(&notes).unwrap();
        fs::create_dir_all(db.join("data")).unwrap();
        for file in [
            "hash.k2d",
            "opts.k2d",
            "taxo.k2d",
            "names.dmp",
            "data/nodes.dmp",
        ] {
            fs::write(db.join(file), "original").unwrap();
        }
        std::os::unix::fs::symlink("data/nodes.dmp", db.join("nodes.dmp")).unwrap();
        assert!(check_clean_log(&db, notes.join("hash.k2d").to_str().unwrap()).is_err());
        assert!(clean_db(db.to_str().unwrap()).is_err());
        assert_eq!(fs::read(db.join("nodes.dmp")).unwrap(), b"original");
    }

    #[cfg(unix)]
    #[test]
    fn cleanup_preserves_shared_partition_dumps_and_maps() {
        use std::os::unix::fs::symlink;
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        fs::create_dir(root.join("taxonomy")).unwrap();
        fs::write(root.join("taxonomy/nodes.dmp"), "nodes").unwrap();
        fs::write(root.join("taxonomy/names.dmp"), "names").unwrap();
        fs::write(root.join("seqid2taxid.map"), "shared").unwrap();
        fs::create_dir(root.join("data")).unwrap();
        for name in ["first", "second"] {
            let part = root.join(name);
            fs::create_dir(&part).unwrap();
            for file in ["hash.k2d", "opts.k2d", "taxo.k2d", "seqid2taxid.map"] {
                fs::write(part.join(file), "retained").unwrap();
            }
            symlink("../taxonomy", part.join("taxonomy")).unwrap();
        }
        let reject = || {
            let err = clean_db(root.to_str().unwrap()).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
            assert!(root.join("data").is_dir());
            assert!(root.join("taxonomy/nodes.dmp").is_file());
            assert!(root.join("seqid2taxid.map").is_file());
        };
        reject();
        for name in ["first", "second"] {
            fs::remove_file(root.join(name).join("taxonomy")).unwrap();
        }
        let part = root.join("first");
        symlink("../taxonomy/nodes.dmp", part.join("nodes.dmp")).unwrap();
        reject();
        fs::remove_file(part.join("nodes.dmp")).unwrap();
        fs::remove_file(part.join("seqid2taxid.map")).unwrap();
        symlink("../seqid2taxid.map", part.join("seqid2taxid.map")).unwrap();
        reject();
        fs::remove_file(part.join("seqid2taxid.map")).unwrap();
        fs::write(part.join("names.dmp"), "local").unwrap();
        symlink("../taxonomy/nodes.dmp", part.join("nodes.dmp")).unwrap();
        reject();
    }

    #[cfg(unix)]
    #[test]
    fn cleanup_preserves_index_links_and_intermediate_targets() {
        use std::os::unix::fs::symlink;
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path();
        fs::create_dir(db.join("library")).unwrap();
        fs::create_dir(db.join("data")).unwrap();
        fs::write(db.join("data/table"), "index").unwrap();
        fs::write(db.join("external"), "index").unwrap();
        symlink("../external", db.join("library/link")).unwrap();
        symlink("library", db.join("alias")).unwrap();
        for target in ["data/table", "alias/link"] {
            symlink(target, db.join("hash.k2d")).unwrap();
            assert!(clean_db(db.to_str().unwrap()).is_err());
            assert_eq!(fs::read(db.join("hash.k2d")).unwrap(), b"index");
            assert!(db.join("data/table").exists());
            fs::remove_file(db.join("hash.k2d")).unwrap();
        }
        symlink("external", db.join("hash.k2d")).unwrap();
        clean_db(db.to_str().unwrap()).unwrap();
        assert_eq!(fs::read(db.join("hash.k2d")).unwrap(), b"index");
    }

    #[test]
    fn each_assembly_requires_complete_records() {
        let mut output = Vec::new();
        assert_eq!(
            append_assembly(&b">a\nAC\n>b\nTT\n"[..], &mut output, 7).unwrap(),
            (2, 4)
        );
        assert_eq!(output, b">kraken:taxid|7|a\nAC\n>kraken:taxid|7|b\nTT\n");
        for text in [
            "",
            "AC\n",
            ">a\n>b\nAC\n",
            ">a\nAC\n>b\n",
            "> description\nAC\n",
            ">a\0b\nAC\n",
            ">a\nA\0C\n",
            ">a\nA C\n",
            ">a\nA>b\n",
            ">a\nAC\n+\n!!\n",
            ">a\nAC\n@b\nTT\n",
            ">a\nAé\n",
        ] {
            assert_eq!(
                append_assembly(text.as_bytes(), &mut output, 7)
                    .unwrap_err()
                    .kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    fn empty_library_preserves_previous_download() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("library.fna");
        let previous = b">existing\nAAAA\n";
        fs::write(&path, previous).unwrap();
        assert!(download_genomes(&[], &path, false).is_err());
        assert_eq!(fs::read(&path).unwrap(), previous);
        for (sequences, bases) in [(0, 0), (1, 0), (0, 4)] {
            let staged = tempfile::NamedTempFile::new_in(dir.path()).unwrap();
            assert!(stage_library(staged, &path, sequences, bases).is_err());
            assert_eq!(fs::read(&path).unwrap(), previous);
        }
    }

    #[test]
    fn scan_respects_control_a_and_ascii_id_boundaries() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let header = "kraken:taxid|7|a\u{a0}b\x01\x01kraken:taxid|8|c title\x01untagged";
        fs::write(file.path(), format!(">{header}\nACGT\n")).unwrap();
        assert_eq!(
            scan_fasta_for_taxids(file.path()).unwrap(),
            vec![
                ("kraken:taxid|7|a\u{a0}b".into(), 7),
                ("kraken:taxid|8|c".into(), 8)
            ]
        );
    }

    /// Verify that two synthetic `>kraken:taxid|TAXID|...` headers are parsed
    /// out of a FASTA file and their taxids extracted in order.
    #[test]
    fn test_scan_fasta_for_taxids() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        std::io::Write::write_all(
            &mut tmp.as_file(),
            b">kraken:taxid|562|NC_000913.3 E. coli\nACGT\n>kraken:taxid|9606|NC_000001.11 Human\nGGGG\n",
        ).unwrap();

        let mappings = scan_fasta_for_taxids(tmp.path()).unwrap();
        assert_eq!(mappings.len(), 2);
        assert_eq!(mappings[0].1, 562);
        assert_eq!(mappings[1].1, 9606);
    }

    /// Parse a synthetic `assembly_summary.txt` row and confirm taxid,
    /// assembly level, and FTP path land in the right [`AssemblyEntry`] fields.
    #[test]
    fn test_parse_assembly_summary() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        // Minimal assembly_summary format: field 5=taxid, 11=asm_level, 19=ftp_path
        let line = "GCF_000005845.2\tPRJNA225\tSAMN02436677\tna\t\t511145\t511145\tna\tReference Genome\tna\tna\tComplete Genome\tMajor\tFull\t2013/09/26\tASM584v2\tNational Center for Biotechnology Information\tGCA_000005845.2\t=\thttps://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2\n";
        std::io::Write::write_all(&mut tmp.as_file(), format!("# header\n{line}").as_bytes())
            .unwrap();

        let entries = parse_assembly_summary(tmp.path()).unwrap();
        assert_eq!(entries.len(), 1);
        assert_eq!(entries[0].taxid, 511145);
        assert_eq!(entries[0].asm_level, "Complete Genome");
        assert!(entries[0].ftp_path.contains("GCF_000005845"));
        fs::write(tmp.path(), format!("{line}GCF_999\ttruncated\n")).unwrap();
        assert!(parse_assembly_summary(tmp.path()).is_err());
        fs::write(tmp.path(), line.replace("511145", "unknown")).unwrap();
        assert!(parse_assembly_summary(tmp.path()).is_err());
    }
}

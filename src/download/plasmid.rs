use super::*;
use regex::Regex;
use std::collections::{BTreeMap, BTreeSet};

const ROOT: &str = "genomes/refseq/plasmid/";
const CATALOG: &str = "refseq/release/release-catalog/";

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

// Only accept simple file names, never paths or URLs from directory listings.
fn listing(html: &str, suffix: &str) -> io::Result<BTreeSet<String>> {
    let links = Regex::new(r#"(?i)\bhref\s*=\s*["']([a-z0-9_][a-z0-9_.-]*)["']"#).unwrap();
    let names: BTreeSet<_> = links
        .captures_iter(html)
        .filter(|m| m[1].ends_with(suffix))
        .map(|m| m[1].to_owned())
        .collect();
    if names.is_empty() {
        return Err(invalid(format!("no {suffix} files in RefSeq listing")));
    }
    Ok(names)
}

pub(super) fn stage(
    directory: &Path,
    fasta: &str,
    mut fetch: impl FnMut(&str, &Path) -> io::Result<()>,
) -> io::Result<()> {
    let tmp = directory.join("download.tmp");
    fetch(ROOT, &tmp)?;
    let suffix = if fasta == "library.faa" {
        ".faa.gz"
    } else {
        ".fna.gz"
    };
    let files = listing(&fs::read_to_string(&tmp)?, suffix)?;
    fetch(CATALOG, &tmp)?;
    let catalogs = listing(&fs::read_to_string(&tmp)?, ".installed")?;
    if catalogs.len() != 1 {
        return Err(invalid("ambiguous RefSeq release catalog"));
    }
    fetch(&format!("{CATALOG}{}", catalogs.first().unwrap()), &tmp)?;
    let mut checksums = BTreeMap::new();
    for line in BufReader::new(File::open(&tmp)?).lines() {
        let line = line?;
        let mut fields = line.split_whitespace();
        if let (Some(digest), Some(path)) = (fields.next(), fields.next()) {
            let name = path.rsplit('/').next().unwrap().trim_start_matches('*');
            if files.contains(name) {
                checksums.insert(name.to_owned(), digest.to_owned());
            }
        }
    }
    let mut manifest = File::create(directory.join("manifest.txt"))?;
    let mut output = io::BufWriter::new(File::create(directory.join(fasta))?);
    let mut map = io::BufWriter::new(File::create(directory.join("prelim_map.txt"))?);
    let accession = Regex::new(r"(?:^|\|)([A-Z]+_?[A-Z0-9]+)(?:\||\b|\.)").unwrap();
    for name in files {
        let path = format!("{ROOT}{name}");
        fetch(&path, &tmp)?;
        if let Some(expected) = checksums.get(&name) {
            let mut digest = md5::Context::new();
            io::copy(&mut File::open(&tmp)?, &mut digest)?;
            if !format!("{:x}", digest.finalize()).eq_ignore_ascii_case(expected) {
                return Err(invalid(format!("checksum mismatch for {name}")));
            }
        }
        let reader = BufReader::new(MultiGzDecoder::new(File::open(&tmp)?));
        append_fasta(reader, &mut output, |out, header| {
            let mut ids = crate::build_db::sequence_ids(header, "").peekable();
            if ids.peek().is_none() {
                return Err(invalid("empty plasmid identifier"));
            }
            for id in ids {
                if let Some(taxid) = tagged_taxid(id)? {
                    writeln!(map, "TAXID\t{id}\t{taxid}")?;
                } else if id.bytes().all(|b| b.is_ascii_digit()) {
                    writeln!(map, "TAXID\t{id}\t{}", parse_taxid(id)?)?;
                } else if let Some(m) = accession.captures(id) {
                    writeln!(map, "ACCNUM\t{id}\t{}", &m[1])?;
                } else {
                    return Err(invalid(format!("missing accession for {id}")));
                }
            }
            writeln!(out, ">{header}")
        })?;
        writeln!(manifest, "{path}")?;
    }
    output.flush()?;
    map.flush()?;
    manifest.flush()
}

#[test]
fn stages_sorted_plasmid_files_and_checks_downloads() {
    let dir = tempfile::tempdir().unwrap();
    let mut gzip = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gzip.write_all(">NZ_AB123.1\u{a0}x\x01\x01NZ_AB456.2 sample\nACGT\n".as_bytes())
        .unwrap();
    let data = gzip.finish().unwrap();
    for corrupt in [false, true] {
        let result = stage(dir.path(), "library.fna", |path, dest| match path {
            ROOT => fs::write(
                dest,
                r#"<a href="b.fna.gz"><a href='a.fna.gz'><a href="../bad.fna.gz"><a href="x.faa.gz">"#,
            ),
            CATALOG => fs::write(dest, r#"<a href="RefSeq-release1.installed">"#),
            "refseq/release/release-catalog/RefSeq-release1.installed" => {
                fs::write(dest, format!("{:x}  a.fna.gz\n", md5::compute(&data)))
            }
            "genomes/refseq/plasmid/a.fna.gz" if corrupt => fs::write(dest, "bad"),
            "genomes/refseq/plasmid/a.fna.gz" | "genomes/refseq/plasmid/b.fna.gz" => {
                fs::write(dest, &data)
            }
            _ => panic!("unexpected download {path}"),
        });
        if corrupt {
            assert!(result.unwrap_err().to_string().contains("checksum"));
        } else {
            result.unwrap();
            assert_eq!(
                fs::read_to_string(dir.path().join("manifest.txt")).unwrap(),
                format!("{ROOT}a.fna.gz\n{ROOT}b.fna.gz\n")
            );
            assert_eq!(
                fs::read_to_string(dir.path().join("prelim_map.txt")).unwrap(),
                "ACCNUM\tNZ_AB123.1\u{a0}x\tNZ_AB123\nACCNUM\tNZ_AB456.2\tNZ_AB456\n".repeat(2)
            );
        }
    }
}

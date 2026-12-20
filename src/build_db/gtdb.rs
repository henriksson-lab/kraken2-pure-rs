use std::collections::{BTreeSet, VecDeque};
use std::fs::{self, OpenOptions};
use std::io::{BufWriter, Read, Write};
use std::path::{Component, Path, PathBuf};

use flate2::read::MultiGzDecoder;
use regex::Regex;

use super::*;
use crate::taxonomy::ncbi_redirects;

pub(crate) const DEFAULT_SERVER: &str = "https://data.ace.uq.edu.au/public/gtdb/data";
const GROUPS: [&[&str]; 6] = [
    &["Archaea"],
    &["Bacillota"],
    &["Pseudomonadota"],
    &["Patescibacteriota", "Bacteroidota"],
    &["Actinomycetota", "Chloroflexota", "Planctomycetota"],
    &[
        "Acidobacteriota",
        "Verrucomicrobiota",
        "Desulfobacterota",
        "Myxococcota",
        "Spirochaetota",
        "Bdellovibrionota",
    ],
];

pub(crate) struct GtdbOptions<'a> {
    pub server: &'a str,
    pub files: &'a str,
    pub split: bool,
    pub representatives_only: bool,
    pub ncbi_taxonomy: bool,
    pub mask: bool,
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn open_asset(server: &str, path: &str) -> io::Result<Box<dyn Read>> {
    if let Some(directory) = server.strip_prefix("file://") {
        return Ok(Box::new(File::open(Path::new(directory).join(path))?));
    }
    let base = server.trim_end_matches('/');
    let url = if base.starts_with("https://") || base.starts_with("http://") {
        format!("{base}/{path}")
    } else {
        format!("https://{base}/{path}")
    };
    let response = ureq::get(&url)
        .call()
        .map_err(|error| io::Error::other(format!("could not download {url}: {error}")))?;
    Ok(Box::new(response.into_body().into_reader()))
}

fn asset_list(server: &str) -> io::Result<(String, String)> {
    let latest = "releases/latest";
    let mut list = String::new();
    let prefix = match open_asset(server, &format!("{latest}/MD5SUM.txt")) {
        Ok(mut reader) => {
            reader.read_to_string(&mut list)?;
            latest.to_owned()
        }
        Err(first_error) => {
            let mut version = String::new();
            open_asset(server, &format!("{latest}/VERSION.txt"))
                .map_err(|_| first_error)?
                .read_to_string(&mut version)?;
            let version = version
                .lines()
                .next()
                .unwrap_or_default()
                .trim()
                .trim_start_matches('v');
            if version.is_empty() || !version.bytes().all(|b| b.is_ascii_digit() || b == b'.') {
                return Err(invalid("invalid GTDB release version"));
            }
            let prefix = format!("releases/release{version}");
            open_asset(server, &format!("{prefix}/MD5SUM.txt"))?.read_to_string(&mut list)?;
            prefix
        }
    };
    Ok((prefix, list))
}

struct Asset<'a> {
    path: &'a str,
    digest: &'a str,
}

/// A local release mirror can be an append target, including via a hard
/// link. Protect both spellings tried by download_asset before logging.
pub(crate) fn check_mirror_log(server: &str, log: &str) -> io::Result<()> {
    let Some(directory) = server.strip_prefix("file://") else {
        return Ok(());
    };
    let root = Path::new(directory);
    let (prefix, list) = asset_list(server)?;
    let release = root.join(prefix);
    let mut inputs = vec![
        root.join("releases/latest/MD5SUM.txt"),
        root.join("releases/latest/VERSION.txt"),
        release.join("MD5SUM.txt"),
    ];
    for path in list
        .lines()
        .filter_map(|line| line.split_whitespace().nth(1))
    {
        let path = path.trim_start_matches('*');
        if Path::new(path)
            .components()
            .all(|c| matches!(c, Component::Normal(_) | Component::CurDir))
        {
            inputs.push(release.join(path));
            inputs.push(release.join(latest_path(path).as_ref()));
        }
    }
    let names = inputs
        .into_iter()
        .map(|p| {
            p.into_os_string()
                .into_string()
                .map_err(|_| invalid("invalid mirror input path"))
        })
        .collect::<io::Result<Vec<_>>>()?;
    crate::utilities::check_output_paths(&names, &[log])
}

// GTDB's latest release listing can omit tags still present in MD5SUM.txt.
fn latest_path(path: &str) -> std::borrow::Cow<'_, str> {
    static RELEASE_TAG: std::sync::OnceLock<Regex> = std::sync::OnceLock::new();
    RELEASE_TAG
        .get_or_init(|| Regex::new(r"_r\d+").unwrap())
        .replace_all(path, "")
}

fn download_asset(
    server: &str,
    prefix: &str,
    asset: &Asset<'_>,
    stage: &Path,
) -> io::Result<PathBuf> {
    let source = Path::new(asset.path);
    if source
        .components()
        .any(|component| !matches!(component, Component::Normal(_) | Component::CurDir))
    {
        return Err(invalid(format!(
            "invalid GTDB manifest path {:?}",
            asset.path
        )));
    }
    let basename = source
        .file_name()
        .ok_or_else(|| invalid("missing GTDB asset filename"))?;
    let path = stage.join(basename);
    let normalized = latest_path(asset.path);
    let mut body = open_asset(server, &format!("{prefix}/{}", asset.path))
        .or_else(|_| open_asset(server, &format!("{prefix}/{normalized}")))?;
    let mut file = File::create(&path)?;
    let mut digest = md5::Context::new();
    let mut buffer = vec![0u8; 128 * 1024];
    loop {
        let n = body.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        file.write_all(&buffer[..n])?;
        digest.consume(&buffer[..n]);
    }
    if !format!("{:x}", digest.finalize()).eq_ignore_ascii_case(asset.digest) {
        return Err(invalid(format!("checksum mismatch for {}", asset.path)));
    }
    Ok(path)
}

struct Genome {
    lineage: String,
    ncbi_id: Option<TaxId>,
    representative: bool,
    has_metadata: bool,
}

fn accession(value: &str) -> &str {
    value
        .strip_prefix("RS_")
        .or_else(|| value.strip_prefix("GB_"))
        .unwrap_or(value)
}

fn read_taxonomy(path: &Path, genomes: &mut BTreeMap<String, Genome>) -> io::Result<()> {
    for line in read_asset(path)?.lines() {
        let line = line?;
        let (id, lineage) = line
            .split_once('\t')
            .ok_or_else(|| invalid("invalid GTDB taxonomy row"))?;
        let lineage = lineage.trim().trim_end_matches(';');
        let mut lineage = lineage.split(';').collect::<Vec<_>>();
        if accession(id).trim().is_empty() || lineage.iter().any(|rank| rank.trim().is_empty()) {
            return Err(invalid("empty GTDB accession or lineage component"));
        }
        if lineage.iter().any(|rank| {
            rank.contains(['\t', '\0'])
                || !matches!(rank.split_once("__"), Some((code, _)) if !code.is_empty())
        }) {
            return Err(invalid(format!("invalid GTDB lineage for {id}")));
        }
        while lineage.last().is_some_and(|rank| rank.ends_with("__")) {
            lineage.pop();
        }
        if lineage.is_empty() {
            return Err(invalid("missing GTDB lineage"));
        }
        let lineage = lineage.join(";");
        if let Some(previous) = genomes.get(accession(id)) {
            if previous.lineage != lineage {
                return Err(invalid(format!("conflicting GTDB lineages for {id}")));
            }
            continue;
        }
        genomes.insert(
            accession(id).to_owned(),
            Genome {
                lineage,
                ncbi_id: None,
                representative: false,
                has_metadata: false,
            },
        );
    }
    Ok(())
}

fn read_asset(path: &Path) -> io::Result<BufReader<Box<dyn Read + Send>>> {
    Ok(BufReader::new(crate::seq::open_possibly_compressed(
        &path.to_string_lossy(),
    )?))
}

fn read_metadata(
    path: &Path,
    genomes: &mut BTreeMap<String, Genome>,
    settings: &GtdbOptions<'_>,
) -> io::Result<()> {
    let mut lines = read_asset(path)?.lines();
    let header = lines
        .next()
        .transpose()?
        .ok_or_else(|| invalid("empty GTDB metadata"))?;
    let fields: Vec<_> = header.split('\t').collect();
    let column = |name| fields.iter().position(|&field| field == name);
    let id = column("accession").ok_or_else(|| invalid("GTDB metadata has no accession column"))?;
    let ncbi = column("ncbi_taxid");
    let representative = column("gtdb_representative");
    if settings.ncbi_taxonomy && ncbi.is_none()
        || settings.representatives_only && representative.is_none()
    {
        return Err(invalid("missing selected GTDB metadata column"));
    }
    for line in lines {
        let line = line?;
        if line.trim().is_empty() {
            continue;
        }
        let values: Vec<_> = line.split('\t').collect();
        let field = |idx| {
            values
                .get(idx)
                .copied()
                .ok_or_else(|| invalid("truncated GTDB metadata row"))
        };
        let key = accession(field(id)?);
        if key.is_empty() {
            return Err(invalid("missing GTDB metadata accession"));
        }
        if let Some(genome) = genomes.get_mut(key) {
            let mut ncbi_id = None;
            let mut is_rep = false;
            if let Some(idx) = ncbi.filter(|_| settings.ncbi_taxonomy) {
                ncbi_id = match field(idx)? {
                    "" | "none" | "na" | "0" => None,
                    text => Some(
                        text.parse()
                            .map_err(|_| invalid(format!("invalid NCBI taxid for {key}")))?,
                    ),
                };
            }
            if let Some(idx) = representative.filter(|_| settings.representatives_only) {
                is_rep = match field(idx)? {
                    "t" => true,
                    "f" => false,
                    _ => return Err(invalid(format!("invalid representative flag for {key}"))),
                };
            }
            if genome.has_metadata && (genome.ncbi_id != ncbi_id || genome.representative != is_rep)
            {
                return Err(invalid(format!("conflicting GTDB metadata for {key}")));
            }
            genome.ncbi_id = ncbi_id;
            genome.representative = is_rep;
            genome.has_metadata = true;
        }
    }
    Ok(())
}

fn write_gtdb_taxonomy(
    genomes: &BTreeMap<String, Genome>,
    path: &Path,
) -> io::Result<BTreeMap<String, TaxId>> {
    let mut children: BTreeMap<&str, BTreeSet<&str>> = BTreeMap::new();
    for genome in genomes.values() {
        let mut lineage = genome.lineage.as_str();
        while let Some((parent, _)) = lineage.rsplit_once(';') {
            if !children.entry(parent).or_default().insert(lineage) {
                break;
            }
            lineage = parent;
        }
        if !lineage.contains(';') {
            children.entry("").or_default().insert(lineage);
        }
    }
    let mut names = BufWriter::new(File::create(path.join("names.dmp"))?);
    let mut nodes = BufWriter::new(File::create(path.join("nodes.dmp"))?);
    let mut queue = VecDeque::from([("", 1)]);
    let mut lineages = BTreeMap::new();
    while let Some((lineage, parent)) = queue.pop_front() {
        let id = lineages.len() as TaxId + 1;
        lineages.insert(lineage.to_owned(), id);
        let token = lineage.rsplit(';').next().unwrap_or("");
        let (code, name) = token.split_once("__").unwrap_or(("", "root"));
        let rank = match code {
            "d" => "domain",
            "p" => "phylum",
            "c" => "class",
            "o" => "order",
            "f" => "family",
            "g" => "genus",
            "s" => "species",
            _ => "no rank",
        };
        writeln!(names, "{id}\t|\t{name}\t|\t-\t|\tscientific name\t|")?;
        writeln!(nodes, "{id}\t|\t{parent}\t|\t{rank}\t|\t-\t|")?;
        if let Some(children) = children.get(lineage) {
            queue.extend(children.iter().map(|&child| (child, id)));
        }
    }
    names.flush()?;
    nodes.flush()?;
    Ok(lineages)
}

fn assembly_partition(lineage: &str) -> (usize, &str) {
    let phylum = lineage
        .split(';')
        .find_map(|rank| rank.strip_prefix("p__"))
        .unwrap_or("other");
    if lineage.split(';').any(|rank| rank == "d__Archaea") {
        return (1, "Archaea");
    }
    for (index, group) in GROUPS.iter().enumerate().skip(1) {
        if group.contains(&phylum) {
            return (index + 1, phylum);
        }
    }
    (GROUPS.len() + 1, phylum)
}

struct LibraryOutput {
    fasta: BufWriter<File>,
    map: BufWriter<File>,
}

struct Library<'a> {
    db: &'a Path,
    base_name: &'a str,
    genomes: &'a BTreeMap<String, Genome>,
    lineages: &'a BTreeMap<String, TaxId>,
    redirects: &'a BTreeMap<TaxId, TaxId>,
    options: &'a GtdbOptions<'a>,
    input_is_protein: bool,
    accession_pattern: Regex,
    outputs: BTreeMap<usize, LibraryOutput>,
    groups: BTreeMap<usize, BTreeSet<String>>,
}

impl Library<'_> {
    fn append(&mut self, assembly: &str, header: &str, sequence: &mut String) -> io::Result<()> {
        let Some(genome) = self.genomes.get(assembly) else {
            return Err(invalid(format!("no taxonomy for GTDB assembly {assembly}")));
        };
        if (self.options.representatives_only || self.options.ncbi_taxonomy) && !genome.has_metadata
        {
            return Err(invalid(format!("no metadata for GTDB assembly {assembly}")));
        }
        if self.options.representatives_only && !genome.representative {
            return Ok(());
        }
        let id = if self.options.ncbi_taxonomy {
            let Some(id) = genome.ncbi_id else {
                return Ok(());
            };
            let mut current = id;
            let mut seen = BTreeSet::new();
            while let Some(&next) = self.redirects.get(&current) {
                if !seen.insert(current) {
                    return Err(invalid(format!("cycle in merged.dmp for taxid {id}")));
                }
                current = next;
            }
            current
        } else {
            self.lineages[&genome.lineage]
        };
        let (part, group) = if self.options.split {
            assembly_partition(&genome.lineage)
        } else {
            (0, "GTDB")
        };
        self.groups
            .entry(part)
            .or_default()
            .insert(group.to_owned());
        let target = match self.outputs.entry(part) {
            std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
            std::collections::btree_map::Entry::Vacant(entry) => {
                let part_dir = if part == 0 {
                    self.db.to_path_buf()
                } else {
                    self.db.join(format!("{}_part_{part}", self.base_name))
                };
                let library = part_dir.join("library").join("gtdb");
                fs::create_dir_all(&library)?;
                let filename = if self.input_is_protein {
                    "library.faa"
                } else {
                    "library.fna"
                };
                entry.insert(LibraryOutput {
                    fasta: BufWriter::new(File::create(library.join(filename))?),
                    map: BufWriter::new(File::create(library.join("prelim_map.txt"))?),
                })
            }
        };
        let header = format!("kraken:taxid|{id}|{header}");
        // Only the primary ID gets the synthetic taxid prefix. Match the
        // builder's identifier boundaries even when there is no description.
        let seqid = super::sequence_ids(&header, "")
            .next()
            .ok_or_else(|| invalid("empty GTDB FASTA identifier"))?;
        writeln!(target.map, "TAXID\t{seqid}\t{id}")?;
        if self.options.mask && !self.input_is_protein {
            let mut bytes = std::mem::take(sequence).into_bytes();
            if !bytes.is_ascii() {
                return Err(invalid("GTDB sequence contains a non-ASCII base"));
            }
            crate::dust::mask_low_complexity(&mut bytes, 20);
            *sequence = String::from_utf8(bytes).unwrap();
        }
        writeln!(target.fasta, ">{header}\n{sequence}")?;
        Ok(())
    }

    fn import(&mut self, input: impl Read, member: Option<&str>) -> io::Result<()> {
        let mut input = BufReader::new(input);
        let mut prefix = Vec::new();
        input.by_ref().take(2).read_to_end(&mut prefix)?;
        let gzip = prefix == [0x1f, 0x8b];
        let input = io::Cursor::new(prefix).chain(input);
        let mut source: Box<dyn BufRead> = if gzip {
            Box::new(BufReader::new(MultiGzDecoder::new(input)))
        } else {
            Box::new(BufReader::new(input))
        };
        let mut header = String::new();
        let mut line = String::new();
        let mut sequence = String::new();
        loop {
            line.clear();
            let eof = source.read_line(&mut line)? == 0;
            if eof || line.starts_with('>') {
                if !header.is_empty() {
                    if sequence.is_empty() {
                        return Err(invalid(format!("empty GTDB sequence for {header:?}")));
                    }
                    let matched = self
                        .accession_pattern
                        .find(&header)
                        .map(|id| id.as_str().to_owned());
                    let assembly = member
                        .or(matched.as_deref())
                        .ok_or_else(|| invalid(format!("no assembly accession in {header:?}")))?;
                    self.append(assembly, &header, &mut sequence)?;
                    sequence.clear();
                }
                if eof {
                    return if header.is_empty() {
                        Err(invalid("empty GTDB FASTA file"))
                    } else {
                        Ok(())
                    };
                }
                header = line[1..].trim_ascii_end().to_owned();
                if !crate::download::valid_fasta_header(&header) {
                    return Err(invalid("empty GTDB identifier or invalid FASTA header"));
                }
            } else if !line.trim_ascii().is_empty() {
                if header.is_empty() {
                    return Err(invalid("sequence data before a GTDB FASTA header"));
                }
                let bases = line.trim_end_matches(['\r', '\n']);
                if !crate::download::valid_fasta_line(bases) {
                    return Err(invalid("invalid GTDB FASTA sequence"));
                }
                sequence.push_str(bases);
            }
        }
    }
}

fn append_file(path: &Path, output: &mut impl Write) -> io::Result<()> {
    io::copy(&mut File::open(path)?, output)?;
    Ok(())
}

fn matching_fasta(path: &str, protein: bool) -> bool {
    let path = path.strip_suffix(".gz").unwrap_or(path);
    path.ends_with(".fa")
        || path.ends_with(".fasta")
        || path.ends_with(if protein { ".faa" } else { ".fna" })
}

// A root index takes precedence over children during discovery, and all
// existing child indexes would otherwise join a newly installed split build.
fn check_destination(root: &Path) -> io::Result<()> {
    if crate::dump_table::is_partition(root)?
        || !crate::dump_table::child_databases(root)?.is_empty()
    {
        return Err(io::Error::new(
            io::ErrorKind::AlreadyExists,
            format!(
                "GTDB destination already contains a database: {}",
                root.display()
            ),
        ));
    }
    Ok(())
}

pub(crate) fn build_gtdb(
    db: &Path,
    settings: &GtdbOptions<'_>,
    args: &[String],
    capacity: Option<usize>,
    max_capacity: usize,
    load_factor: f64,
    log: &mut dyn Write,
) -> io::Result<()> {
    let mut build_options = BuildOptions::default();
    parse_command_line(args, &mut build_options)?;
    super::partitions::validate_load_factor(load_factor)?;
    let selector = Regex::new(settings.files).map_err(|error| invalid(error.to_string()))?;
    fs::create_dir_all(db)?;
    let root = db.canonicalize()?;
    let base_name = root
        .file_name()
        .and_then(|name| name.to_str())
        .ok_or_else(|| invalid("invalid GTDB database directory name"))?;
    let lock = OpenOptions::new()
        .create(true)
        .truncate(false)
        .write(true)
        .open(root.join(".kraken-gtdb.lock"))?;
    lock.lock()?;
    check_destination(&root)?;
    let stage = tempfile::Builder::new()
        .prefix(".gtdb-")
        .tempdir_in(&root)?;
    let source_dir = stage.path().join("assets");
    let prepared = stage.path().join("prepared").join(base_name);
    let taxonomy = prepared.join("taxonomy");
    fs::create_dir_all(&source_dir)?;
    fs::create_dir_all(&taxonomy)?;
    let (prefix, list) = asset_list(settings.server)?;
    let mut fasta = None;
    let mut meta_assets = Vec::new();
    let mut genomes = BTreeMap::new();
    for line in list.lines() {
        let mut fields = line.split_whitespace();
        let (Some(digest), Some(path)) = (fields.next(), fields.next()) else {
            continue;
        };
        let path = path.trim_start_matches('*');
        let asset = Asset { digest, path };
        if path.contains("metadata") && path.ends_with(".tsv.gz") {
            if settings.representatives_only || settings.ncbi_taxonomy {
                meta_assets.push(asset);
            }
        } else if path.contains("taxonomy") && (path.ends_with(".tsv") || path.ends_with(".tsv.gz"))
        {
            let local = download_asset(settings.server, &prefix, &asset, &source_dir)?;
            read_taxonomy(&local, &mut genomes)?;
        } else if fasta.is_none()
            && (selector.is_match(path) || selector.is_match(&latest_path(path)))
            && (path.ends_with(".tar.gz") || matching_fasta(path, build_options.input_is_protein))
        {
            fasta = Some(asset);
        }
    }
    if genomes.is_empty() {
        return Err(invalid("GTDB release has no usable taxonomy data"));
    }
    if (settings.representatives_only || settings.ncbi_taxonomy) && meta_assets.is_empty() {
        return Err(invalid(
            "GTDB release metadata is required for the selected options",
        ));
    }
    for asset in meta_assets {
        let local = download_asset(settings.server, &prefix, &asset, &source_dir)?;
        read_metadata(&local, &mut genomes, settings)?;
    }
    let fasta =
        fasta.ok_or_else(|| invalid(format!("no GTDB archive matches {:?}", settings.files)))?;
    let local = download_asset(settings.server, &prefix, &fasta, &source_dir)?;
    let (lineages, redirects) = if settings.ncbi_taxonomy {
        crate::download::download_taxonomy_with_log(&prepared.to_string_lossy(), true, false, log)?;
        (BTreeMap::new(), ncbi_redirects(&taxonomy)?)
    } else {
        (write_gtdb_taxonomy(&genomes, &taxonomy)?, BTreeMap::new())
    };

    let mut library = Library {
        db: &prepared,
        base_name,
        genomes: &genomes,
        lineages: &lineages,
        redirects: &redirects,
        options: settings,
        input_is_protein: build_options.input_is_protein,
        accession_pattern: Regex::new(r"GC[AF]_[0-9]{9}\.[0-9]+").unwrap(),
        outputs: BTreeMap::new(),
        groups: BTreeMap::new(),
    };
    if fasta.path.ends_with(".tar.gz") {
        let mut archive = tar::Archive::new(MultiGzDecoder::new(File::open(local)?));
        for member in archive.entries()? {
            let member = member?;
            if !member.header().entry_type().is_file() {
                continue;
            }
            let path = member.path()?.to_string_lossy().into_owned();
            if matching_fasta(&path, library.input_is_protein) {
                let accession = library.accession_pattern.find(&path).map(|id| id.as_str());
                library.import(member, accession)?;
            }
        }
        // Consume the gzip trailer, which can follow the tar end marker.
        io::copy(&mut archive.into_inner(), &mut io::sink())?;
    } else {
        library.import(File::open(local)?, None)?;
    }
    for (_, mut output) in library.outputs {
        output.fasta.flush()?;
        output.map.flush()?;
    }
    if library.groups.is_empty() {
        return Err(invalid("no GTDB sequences match the selected options"));
    }

    if settings.split {
        let mut readme = BufWriter::new(File::create(prepared.join("README.md"))?);
        writeln!(readme, "# GTDB database partitions\n")?;
        let mut combined_map = BufWriter::new(File::create(prepared.join("seqid2taxid.map"))?);
        let mut prelim = BufWriter::new(File::create(prepared.join("prelim_map.txt"))?);
        for (part, groups) in library.groups {
            let dir = prepared.join(format!("{base_name}_part_{part}"));
            let destination = dir.join("taxonomy");
            fs::create_dir(&destination)?;
            for name in ["names.dmp", "nodes.dmp", "merged.dmp"] {
                let source = taxonomy.join(name);
                if name != "merged.dmp" || source.try_exists()? {
                    fs::hard_link(&source, destination.join(name))
                        .or_else(|_| fs::copy(&source, destination.join(name)).map(|_| ()))?;
                }
            }
            writeln!(readme, "## Part {part}\n")?;
            for group in groups {
                writeln!(readme, "- {group}")?;
            }
            writeln!(readme)?;
            super::partitions::build_prepared(
                &dir,
                None,
                args,
                capacity,
                max_capacity,
                load_factor,
                log,
            )?;
            append_file(&dir.join("seqid2taxid.map"), &mut combined_map)?;
            append_file(&dir.join("library/gtdb/prelim_map.txt"), &mut prelim)?;
        }
        readme.flush()?;
        combined_map.flush()?;
        prelim.flush()?;
    } else {
        super::partitions::build_prepared(
            &prepared,
            None,
            args,
            capacity,
            max_capacity,
            load_factor,
            log,
        )?;
    }

    // Serialize the final install with normal rebuilds and cleanup. The
    // prepared root's temporary build lock belongs to the staging directory.
    let _publication = crate::utilities::lock_database(&root)?;
    check_destination(&root)?;
    let mut names = Vec::new();
    for entry in fs::read_dir(&prepared)? {
        let name = entry?
            .file_name()
            .into_string()
            .map_err(|_| invalid("invalid GTDB output name"))?;
        if name == ".kraken-build.lock" {
            continue;
        }
        let target = root.join(&name);
        match target.symlink_metadata() {
            Ok(_) => {
                return Err(invalid(format!(
                    "GTDB output already exists: {}",
                    target.display()
                )))
            }
            Err(error) if error.kind() == io::ErrorKind::NotFound => names.push(name),
            Err(error) => return Err(error),
        }
    }
    names.sort_by_key(|name| name == "hash.k2d");
    let names = names.iter().map(String::as_str).collect::<Vec<_>>();
    crate::utilities::publish_files(&prepared, &root, &names)?;
    writeln!(log, "Finished building {}", root.display())?;
    log.flush()
}

#[test]
fn rejects_empty_gtdb_records() {
    let dir = tempfile::tempdir().unwrap();
    let mut genomes = BTreeMap::new();
    let path = dir.path().join("tax.tsv");
    fs::write(&path, "RS_A\td__Example\n").unwrap();
    read_taxonomy(&path, &mut genomes).unwrap();
    let mut library = Library {
        db: dir.path(),
        base_name: "test",
        genomes: &genomes,
        lineages: &BTreeMap::new(),
        redirects: &BTreeMap::new(),
        options: &GtdbOptions {
            server: "",
            files: "",
            split: false,
            representatives_only: true,
            ncbi_taxonomy: false,
            mask: false,
        },
        input_is_protein: false,
        accession_pattern: Regex::new("x").unwrap(),
        outputs: BTreeMap::new(),
        groups: BTreeMap::new(),
    };
    assert!(library
        .append("A", "header", &mut "ACG".to_owned())
        .unwrap_err()
        .to_string()
        .contains("no metadata"));
    for data in ["", ">\n", ">a\n", ">a\n>b\nACG\n"] {
        let error = library.import(data.as_bytes(), None).unwrap_err();
        assert!(error.to_string().contains("empty GTDB"));
    }

    let options = GtdbOptions {
        representatives_only: false,
        ..*library.options
    };
    let lineages = BTreeMap::from([(genomes["A"].lineage.clone(), 42)]);
    library.options = &options;
    library.lineages = &lineages;
    for data in ["> desc\nAC\n", ">a\nA C\n", ">a\nA\0C\n", ">a\nA>b\n"] {
        assert!(library.import(data.as_bytes(), Some("A")).is_err());
        assert!(library.outputs.is_empty());
    }
    library
        .import(">a\u{a0}b\x01alias\nACGT\n".as_bytes(), Some("A"))
        .unwrap();
    library.outputs.get_mut(&0).unwrap().map.flush().unwrap();
    assert_eq!(
        fs::read_to_string(dir.path().join("library/gtdb/prelim_map.txt")).unwrap(),
        "TAXID\tkraken:taxid|42|a\u{a0}b\t42\n"
    );
}

#[test]
fn rejects_empty_lineage_components() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("taxonomy.tsv");
    for lineage in [
        ";p__Example",
        "d__Bacteria;;p__Example",
        "d__",
        "d__Bacteria;bad",
        "d__Bacteria\tnoise",
    ] {
        fs::write(&path, format!("RS_A\t{lineage}\n")).unwrap();
        assert!(read_taxonomy(&path, &mut BTreeMap::new()).is_err());
    }
    fs::write(&path, "RS_A\td__Bacteria;p__;\n").unwrap();
    let mut genomes = BTreeMap::new();
    read_taxonomy(&path, &mut genomes).unwrap();
    assert_eq!(genomes["A"].lineage, "d__Bacteria");
}

#[test]
fn metadata_requires_selected_fields_and_valid_redirects() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("metadata.tsv");
    let settings = GtdbOptions {
        server: "",
        files: "",
        split: false,
        representatives_only: true,
        ncbi_taxonomy: true,
        mask: false,
    };
    let mut genomes = BTreeMap::new();
    fs::write(&path, "RS_A\td__Example\n").unwrap();
    read_taxonomy(&path, &mut genomes).unwrap();
    let header = "accession\tncbi_taxid\tgtdb_representative";
    for row in ["RS_A\t42", "RS_A\tinvalid\tt", "RS_A\t42\tx"] {
        fs::write(&path, format!("{header}\n{row}\n")).unwrap();
        assert!(read_metadata(&path, &mut genomes, &settings).is_err());
    }
    fs::write(&path, format!("{header}\nRS_A\t42\tt\n")).unwrap();
    read_metadata(&path, &mut genomes, &settings).unwrap();
    assert_eq!(genomes["A"].ncbi_id, Some(42));
    assert!(genomes["A"].representative);
    fs::write(&path, format!("{header}\nRS_A\t43\tt\n")).unwrap();
    assert!(read_metadata(&path, &mut genomes, &settings).is_err());
    fs::write(&path, "GB_A\td__Different\n").unwrap();
    assert!(read_taxonomy(&path, &mut genomes).is_err());
    for text in ["1 | wrong | 2 |", "1 | 2 |\n1 | 3 |"] {
        fs::write(dir.path().join("merged.dmp"), text).unwrap();
        assert!(ncbi_redirects(dir.path()).is_err());
    }
}

#[test]
fn existing_indexes_cannot_hide_or_mix_with_a_new_release() {
    for nested in [false, true] {
        let dir = tempfile::tempdir().unwrap();
        let target = if nested {
            dir.path().join("other")
        } else {
            dir.path().to_path_buf()
        };
        fs::create_dir_all(&target).unwrap();
        check_destination(dir.path()).unwrap();
        for file in ["hash.k2d", "taxo.k2d", "opts.k2d"] {
            fs::write(target.join(file), "old").unwrap();
        }
        assert_eq!(
            check_destination(dir.path()).unwrap_err().kind(),
            io::ErrorKind::AlreadyExists
        );
        assert_eq!(fs::read(target.join("hash.k2d")).unwrap(), b"old");
    }
}

#[test]
fn version_fallback_reads_only_the_release_line() {
    let dir = tempfile::tempdir().unwrap();
    let releases = dir.path().join("releases");
    fs::create_dir_all(releases.join("latest")).unwrap();
    fs::create_dir_all(releases.join("release226.0")).unwrap();
    fs::write(
        releases.join("latest/VERSION.txt"),
        "v226.0\nadditional details\n",
    )
    .unwrap();
    fs::write(releases.join("release226.0/MD5SUM.txt"), "list").unwrap();
    let result = asset_list(&format!("file://{}", dir.path().display())).unwrap();
    assert_eq!(result, ("releases/release226.0".into(), "list".into()));
}

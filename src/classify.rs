use ahash::AHashMap as HashMap;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::time::{Duration, Instant};

use crate::aa_translate::translate_to_all_frames;
use crate::compact_hash::{CompactHashTable, Lookup};
use crate::hash::murmurhash3;
use crate::minimizer::MinimizerScanner;
use crate::readcounts::TaxonCounters;
use crate::reports;
use crate::seq::BatchSequenceReader;
use crate::taxonomy::Taxonomy;
use crate::types::*;

mod multi;

pub(crate) use multi::{classify_multi, merge_classifications, MergeOptions, MergePolicy};

/// Special taxon IDs used as markers in the taxa vector.
const MATE_PAIR_BORDER_TAXON: TaxId = TaxId::MAX;
const READING_FRAME_BORDER_TAXON: TaxId = TaxId::MAX - 1;
const AMBIGUOUS_SPAN_TAXON: TaxId = TaxId::MAX - 2;
const UNIQUE_MINIMIZER: TaxId = 1 << 63;

type IndexData = (IndexOptions, Taxonomy, CompactHashTable);

#[derive(Clone, Default)]
struct Options {
    index_filename: String,
    taxonomy_filename: String,
    options_filename: String,
    report_filename: String,
    classified_output_filename: String,
    unclassified_output_filename: String,
    kraken_output_filename: String,
    mpa_style_report: bool,
    report_kmer_data: bool,
    quick_mode: bool,
    report_zero_counts: bool,
    use_translated_search: bool,
    print_scientific_name: bool,
    confidence_threshold: f64,
    num_threads: usize,
    paired_end_processing: bool,
    single_file_pairs: bool,
    check_pair_order: bool,
    minimum_quality_score: u8,
    minimum_hit_groups: i64,
    use_memory_mapping: bool,
    match_input_order: bool,
    filenames: Vec<String>,
    daemon_mode: bool,
    tag_minimizers: bool,
    dump_filename: Option<String>,
}

impl Options {
    /// Reset every field to its default value before re-parsing a command
    /// line. Mirrors `Options::reset()` in the C++ source — used by daemon
    /// mode when handling a new request on the same `Options` instance.
    fn reset(&mut self) {
        self.quick_mode = false;
        self.confidence_threshold = 0.0;
        self.paired_end_processing = false;
        self.single_file_pairs = false;
        self.check_pair_order = false;
        self.num_threads = 1;
        self.mpa_style_report = false;
        self.report_kmer_data = false;
        self.report_zero_counts = false;
        self.use_translated_search = false;
        self.print_scientific_name = false;
        self.minimum_quality_score = 0;
        self.minimum_hit_groups = 0;
        self.use_memory_mapping = false;
        self.daemon_mode = false;
        self.tag_minimizers = false;
        self.dump_filename = None;
        self.match_input_order = false;

        self.index_filename.clear();
        self.taxonomy_filename.clear();
        self.options_filename.clear();
        self.report_filename.clear();
        self.classified_output_filename.clear();
        self.unclassified_output_filename.clear();
        self.kraken_output_filename.clear();
        self.filenames.clear();
    }
}

/// Classification options.
#[derive(Clone)]
pub struct ClassifyOptions {
    pub confidence_threshold: f64,
    pub minimum_quality_score: u8,
    pub minimum_hit_groups: i64,
    pub paired_end_processing: bool,
    pub single_file_pairs: bool,
    pub check_pair_order: bool,
    pub use_translated_search: bool,
    pub print_scientific_name: bool,
    pub quick_mode: bool,
    pub report_filename: String,
    pub report_kmer_data: bool,
    pub report_zero_counts: bool,
    pub mpa_style_report: bool,
    pub use_memory_mapping: bool,
    pub num_threads: usize,
}

impl Default for ClassifyOptions {
    fn default() -> Self {
        ClassifyOptions {
            confidence_threshold: 0.0,
            minimum_quality_score: 0,
            minimum_hit_groups: 0,
            paired_end_processing: false,
            single_file_pairs: false,
            check_pair_order: false,
            use_translated_search: false,
            print_scientific_name: false,
            quick_mode: false,
            report_filename: String::new(),
            report_kmer_data: false,
            report_zero_counts: false,
            mpa_style_report: false,
            use_memory_mapping: false,
            num_threads: 1,
        }
    }
}

/// Classification statistics.
#[derive(Default)]
pub struct ClassificationStats {
    pub total_sequences: u64,
    pub total_bases: u64,
    pub total_classified: u64,
    pub total_unclassified: u64,
}

fn read_classifier_options(path: &str) -> io::Result<IndexOptions> {
    let opts = IndexOptions::read_from_file(path)?;
    crate::minimizer::validate_lengths(opts.k, opts.l, opts.dna_db)
        .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, format!("{path}: {error}")))?;
    Ok(opts)
}

/// Load the three on-disk database files (`opts.k2d`, `taxo.k2d`, `hash.k2d`)
/// into the in-memory `IndexData` tuple consumed by the classifier. Also
/// derives `opts.use_translated_search` from the index header and builds the
/// taxonomy's external-to-internal id map. Port of C++ `load_index()`.
fn load_index(opts: &mut Options, log: &mut dyn Write) -> io::Result<IndexData> {
    // C++ load_index(): `cerr << "Loading database information...";`
    write!(log, "Loading database information...")?;
    let idx_opts = read_classifier_options(&opts.options_filename)?;
    opts.use_translated_search = !idx_opts.dna_db;
    let mut taxonomy = Taxonomy::from_file(&opts.taxonomy_filename, opts.use_memory_mapping)?;
    taxonomy.generate_external_to_internal_id_map();
    let hash = CompactHashTable::from_file(&opts.index_filename, opts.use_memory_mapping)?;
    hash.validate_taxonomy_size(taxonomy.node_count())?;
    writeln!(log, " done.")?;
    Ok((idx_opts, taxonomy, hash))
}

/// Split a whitespace-separated command line into argv tokens. Port of C++
/// `TokenizeString()`, used historically by the daemon's request loop.
#[allow(dead_code)]
fn tokenize_string(argv: &mut Vec<String>, s: &str) {
    argv.clear();
    argv.extend(
        s.split(' ')
            .filter(|t| !t.is_empty())
            .map(|t| t.to_string()),
    );
}

/// Format the end-of-run summary written to stderr — total sequences, base
/// pairs, throughput, and classified/unclassified counts. Port of C++
/// `ReportStats()`; the formatting matches the original `fprintf` output so
/// downstream parsers see identical text.
fn report_stats(start: Duration, end: Duration, stats: &ClassificationStats) -> String {
    let seconds = end.saturating_sub(start).as_secs_f64();
    let total_unclassified = stats.total_sequences.saturating_sub(stats.total_classified);
    let mbp = stats.total_bases as f64 / 1.0e6;
    let kseq_per_m = if seconds > 0.0 {
        stats.total_sequences as f64 / 1.0e3 / (seconds / 60.0)
    } else {
        0.0
    };
    let mbp_per_m = if seconds > 0.0 {
        mbp / (seconds / 60.0)
    } else {
        0.0
    };
    let classified_pct = if stats.total_sequences > 0 {
        stats.total_classified as f64 * 100.0 / stats.total_sequences as f64
    } else {
        0.0
    };
    let unclassified_pct = if stats.total_sequences > 0 {
        total_unclassified as f64 * 100.0 / stats.total_sequences as f64
    } else {
        0.0
    };

    format!(
        "{seq} sequences ({mbp:.2} Mbp) processed in {seconds:.3}s ({kseq:.1} Kseq/m, {mbp_m:.2} Mbp/m).\n  {classed} sequences classified ({classed_pct:.2}%)\n  {unclassed} sequences unclassified ({unclassed_pct:.2}%)\n",
        seq = stats.total_sequences,
        kseq = kseq_per_m,
        mbp_m = mbp_per_m,
        classed = stats.total_classified,
        classed_pct = classified_pct,
        unclassed = total_unclassified,
        unclassed_pct = unclassified_pct,
    )
}

/// Parse the `classify` binary's argv into an `Options` struct. Accepts the
/// same short flags as the original C++ `getopt` loop in `ParseCommandLine()`
/// and enforces the same mandatory-argument and value-range checks.
fn parse_command_line(args: &[String], opts: &mut Options) -> io::Result<()> {
    opts.reset();
    let mut words = args.iter().skip(1);
    while let Some(word) = words.next() {
        if word == "--" {
            opts.filenames.extend(words.cloned());
            break;
        }
        if !word.starts_with('-') || word == "-" {
            opts.filenames.push(word.clone());
            continue;
        }
        // getopt permits grouped switches. The first flag taking a value
        // consumes the remainder of this word or the next argument.
        let mut flags = word[1..].chars();
        while let Some(flag) = flags.next() {
            let invalid = || {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("missing or invalid argument for -{flag}"),
                )
            };
            let mut value = || {
                let attached = flags.as_str();
                flags = "".chars();
                if attached.is_empty() {
                    words
                        .next()
                        .map(String::as_str)
                        .filter(|v| !v.is_empty())
                        .ok_or_else(invalid)
                } else {
                    Ok(attached)
                }
            };
            match flag {
                'h' | '?' => return Err(crate::cli::help_requested(usage(0))),
                'H' => opts.index_filename = value()?.to_owned(),
                't' => opts.taxonomy_filename = value()?.to_owned(),
                'o' => opts.options_filename = value()?.to_owned(),
                'T' => {
                    opts.confidence_threshold = value()?.parse().map_err(|_| invalid())?;
                    if !(0.0..=1.0).contains(&opts.confidence_threshold) {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidInput,
                            "confidence threshold must be in [0, 1]",
                        ));
                    }
                }
                'q' => opts.quick_mode = true,
                'p' => {
                    opts.num_threads = value()?.parse().map_err(|_| invalid())?;
                    if !(1..=rayon::max_num_threads()).contains(&opts.num_threads) {
                        return Err(invalid());
                    }
                }
                'g' => {
                    opts.minimum_hit_groups = value()?.parse().map_err(|_| invalid())?;
                    if opts.minimum_hit_groups < 0 {
                        return Err(invalid());
                    }
                }
                'P' => opts.paired_end_processing = true,
                'c' => opts.check_pair_order = true,
                'S' => opts.single_file_pairs = true,
                'm' => opts.mpa_style_report = true,
                'K' => opts.report_kmer_data = true,
                'R' => opts.report_filename = value()?.to_owned(),
                'z' => opts.report_zero_counts = true,
                'C' => opts.classified_output_filename = value()?.to_owned(),
                'U' => opts.unclassified_output_filename = value()?.to_owned(),
                'O' => opts.kraken_output_filename = value()?.to_owned(),
                'n' => opts.print_scientific_name = true,
                'Q' => opts.minimum_quality_score = value()?.parse().map_err(|_| invalid())?,
                'M' => opts.use_memory_mapping = true,
                'F' => opts.tag_minimizers = true,
                'd' => opts.dump_filename = Some(value()?.to_owned()),
                'D' => opts.daemon_mode = true,
                _ => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("unknown classify option -{flag}"),
                    ))
                }
            }
        }
    }

    if opts.single_file_pairs {
        if opts.paired_end_processing {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "-P and -S are mutually exclusive",
            ));
        }
        opts.paired_end_processing = true;
    }
    if opts.index_filename.is_empty()
        || opts.taxonomy_filename.is_empty()
        || opts.options_filename.is_empty()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "mandatory filename missing",
        ));
    }
    if opts.mpa_style_report && opts.report_filename.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "-m requires -R be used",
        ));
    }
    Ok(())
}

/// Return the multi-line help text describing every flag of the `classify`
/// subcommand. Mirrors `usage()` from the C++ source. The `_exit_code`
/// parameter is retained for signature compatibility but is unused here —
/// callers decide how to exit.
fn usage(_exit_code: i32) -> String {
    [
        "Usage: classify [options] <fasta/fastq file(s)>",
        "",
        "Options: (*mandatory)",
        "* -H filename      Kraken 2 index filename",
        "* -t filename      Kraken 2 taxonomy filename",
        "* -o filename      Kraken 2 options filename",
        "  -q               Quick mode",
        "  -M               Use memory mapping to access hash & taxonomy",
        "  -T NUM           Confidence score threshold (def. 0)",
        "  -p NUM           Number of threads (def. 1)",
        "  -Q NUM           Minimum quality score (FASTQ only, def. 0)",
        "  -P               Process pairs of reads",
        "  -S               Process pairs with mates in same file",
        "  -c               Verify paired read identifiers match",
        "  -R filename      Print report to filename",
        "  -m               In comb. w/ -R, use mpa-style report",
        "  -z               In comb. w/ -R, report taxa w/ 0 count",
        "  -n               Print scientific name instead of taxid in Kraken output",
        "  -g NUM           Minimum number of hit groups needed for call",
        "  -C filename      Filename/format to have classified sequences",
        "  -U filename      Filename/format to have unclassified sequences",
        "  -O filename      Output file for normal Kraken output",
        "  -K               In comb. w/ -R, provide minimizer information in report",
        "  -F               Mark unique minimizers for classification merging",
        "  -d filename      Write binary taxon counters",
        "  -D               Start a daemon, this options is intended to be used with wrappers",
    ]
    .join("\n")
}

/// Resolve the classification tree using LTR scoring and confidence walk-up.
/// Exact port of C++ `ResolveTree()`.
pub fn resolve_tree(
    hit_counts: &HashMap<TaxId, u32>,
    taxonomy: &Taxonomy,
    total_minimizers: usize,
    confidence_threshold: f64,
) -> TaxId {
    let required_score = (confidence_threshold * total_minimizers as f64).ceil() as u32;
    if hit_counts.len() == 1 {
        let (&taxon, &count) = hit_counts.iter().next().unwrap();
        return if count >= required_score { taxon } else { 0 };
    }

    let mut max_taxon = 0;
    let mut max_score = 0;
    let lowest_hit = (hit_counts.len() > 2)
        .then(|| hit_counts.keys().copied().filter(|&taxon| taxon != 0).min())
        .flatten();
    for (&taxon, &count) in hit_counts {
        let mut score = if taxon == 0 { 0 } else { count };
        if hit_counts.len() == 2 {
            for (&other, &count) in hit_counts {
                if other != taxon && taxonomy.is_a_ancestor_of_b(other, taxon) {
                    score = score.wrapping_add(count);
                }
            }
        } else if let Some(lowest_hit) = lowest_hit {
            // Internal taxon IDs decrease toward the root. A parent below the
            // smallest hit cannot contribute to this candidate's path score.
            let mut ancestor = taxonomy.node(taxon).parent_id;
            while ancestor >= lowest_hit {
                score = score.wrapping_add(hit_counts.get(&ancestor).copied().unwrap_or(0));
                ancestor = taxonomy.node(ancestor).parent_id;
            }
        }
        if score > max_score {
            max_score = score;
            max_taxon = taxon;
        } else if score == max_score {
            max_taxon = taxonomy.lowest_common_ancestor(max_taxon, taxon);
        }
    }

    if max_taxon == 0 || hit_counts.get(&max_taxon).copied().unwrap_or(0) >= required_score {
        return max_taxon;
    }

    // Each hit contributes confidence support starting at the first ancestor
    // of the call that contains it. Accumulate support from deepest to root.
    if hit_counts.len() == 2 {
        let mut junctions = [(0, 0); 2];
        for (junction, (&taxon, &count)) in junctions
            .iter_mut()
            .zip(hit_counts.iter().filter(|&(&taxon, _)| taxon != 0))
        {
            *junction = (taxonomy.lowest_common_ancestor(max_taxon, taxon), count);
        }
        junctions.sort_unstable_by_key(|entry| std::cmp::Reverse(entry.0));
        if junctions[0].0 == junctions[1].0 {
            junctions[0].1 = junctions[0].1.wrapping_add(junctions[1].1);
            return first_supported_ancestor(&junctions[..1], required_score);
        }
        return first_supported_ancestor(&junctions, required_score);
    }

    let mut lineage = Vec::new();
    let mut ancestor = max_taxon;
    while ancestor != 0 {
        lineage.push((ancestor, 0u32));
        ancestor = taxonomy.node(ancestor).parent_id;
    }
    for (&taxon, &count) in hit_counts {
        if taxon != 0 {
            let intersection = taxonomy.lowest_common_ancestor(max_taxon, taxon);
            let idx = lineage.partition_point(|&(ancestor, _)| ancestor > intersection);
            lineage[idx].1 = lineage[idx].1.wrapping_add(count);
        }
    }
    first_supported_ancestor(&lineage, required_score)
}

fn first_supported_ancestor(lineage: &[(TaxId, u32)], required_score: u32) -> TaxId {
    let mut score = 0u32;
    for &(ancestor, hits) in lineage {
        score = score.wrapping_add(hits);
        if score >= required_score {
            return ancestor;
        }
    }
    0
}

/// Format the hit list string from the taxa vector.
/// Exact port of C++ `AddHitlistString()`.
pub fn add_hitlist_string(taxa: &[TaxId], taxonomy: &Taxonomy) -> String {
    let mut result = String::new();
    append_hitlist_string(taxa, taxonomy, &mut result);
    result
}

/// Same as [`add_hitlist_string`] but appends directly to an existing buffer,
/// avoiding the per-read String allocation.
pub fn append_hitlist_string(taxa: &[TaxId], taxonomy: &Taxonomy, out: &mut String) {
    append_runs(
        out,
        taxa.iter().map(|&taxon| HitRun { taxon, count: 1 }),
        taxonomy,
    );
}

#[derive(Clone, Copy)]
struct HitRun {
    taxon: TaxId,
    count: u32,
}

impl HitRun {
    // Mates, frames and tagged minimizers are distinct even when adjacent.
    fn extend(&mut self, next: Self) -> bool {
        if self.taxon == next.taxon
            && (self.taxon < UNIQUE_MINIMIZER || self.taxon == AMBIGUOUS_SPAN_TAXON)
        {
            if let Some(count) = self.count.checked_add(next.count) {
                self.count = count;
                return true;
            }
        }
        false
    }
}

fn push_hit_run(hits: &mut Vec<HitRun>, run: HitRun) {
    if !hits.last_mut().is_some_and(|last| last.extend(run)) {
        hits.push(run);
    }
}

fn append_hit_runs(line: &mut String, hits: &[HitRun], taxonomy: &Taxonomy) {
    append_runs(line, hits.iter().copied(), taxonomy);
}

fn append_runs(line: &mut String, mut hits: impl Iterator<Item = HitRun>, taxonomy: &Taxonomy) {
    let Some(mut previous) = hits.next() else {
        line.push_str("0:0");
        return;
    };
    for run in hits {
        if !previous.extend(run) {
            append_hitlist_entry(line, previous.taxon, previous.count, taxonomy, true);
            previous = run;
        }
    }
    append_hitlist_entry(line, previous.taxon, previous.count, taxonomy, false);
}

/// Append a single run-length entry (`taxid:count`, `A:count`, `|:|`, or
/// `-:-`) to the hit-list buffer. Handles the special marker taxa for
/// ambiguous spans, mate-pair boundaries, and reading-frame boundaries.
fn append_hitlist_entry(
    result: &mut String,
    code: TaxId,
    count: u32,
    taxonomy: &Taxonomy,
    with_trailing_space: bool,
) {
    use std::fmt::Write as FmtWrite;
    if code != MATE_PAIR_BORDER_TAXON && code != READING_FRAME_BORDER_TAXON {
        if code == AMBIGUOUS_SPAN_TAXON {
            let _ = write!(result, "A:{}", count);
        } else {
            if code & UNIQUE_MINIMIZER != 0 {
                result.push('*');
            }
            let ext_code = taxonomy.node(code & !UNIQUE_MINIMIZER).external_id;
            let _ = write!(result, "{}:{}", ext_code, count);
        }
        if with_trailing_space {
            result.push(' ');
        }
    } else {
        if code == MATE_PAIR_BORDER_TAXON {
            result.push_str("|:|");
        } else {
            result.push_str("-:-");
        }
        if with_trailing_space {
            result.push(' ');
        }
    }
}

/// Trim /1 or /2 from paired-end read names.
fn trim_pair_info(id: &str) -> &str {
    let bytes = id.as_bytes();
    if bytes.len() > 2 && bytes[bytes.len() - 2] == b'/' {
        let last = bytes[bytes.len() - 1];
        if last == b'1' || last == b'2' {
            return &id[..id.len() - 2];
        }
    }
    id
}

fn check_mates(first: &Sequence, second: &Sequence) -> io::Result<()> {
    // Slashes inside a read identifier are significant. Only the terminal
    // mate suffix may differ, in the order expected for a paired fragment.
    let agree = (!first.header.is_empty()
        && first.header == second.header
        && !first.header.ends_with("/1")
        && !first.header.ends_with("/2"))
        || first
            .header
            .strip_suffix("/1")
            .is_some_and(|id| !id.is_empty() && second.header.strip_suffix("/2") == Some(id));
    if agree {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "Unmatched pairs: mate 1 ({}) and mate 2 ({})",
                first.header, second.header
            ),
        ))
    }
}

/// Mask low-quality bases in a FASTQ sequence.
fn mask_low_quality_bases(seq: &mut Sequence, min_quality: u8) {
    if seq.quals.is_empty() {
        return;
    }
    let mut seq_bytes = std::mem::take(&mut seq.seq).into_bytes();
    let qual_bytes = seq.quals.as_bytes();
    for i in 0..seq_bytes.len().min(qual_bytes.len()) {
        // C++: `(dna.quals[i] - '!') < minimum_quality_score` on signed char/int
        if (qual_bytes[i] as i8 as i32) - (b'!' as i32) < min_quality as i32 {
            seq_bytes[i] = b'x';
        }
    }
    // Legacy infallible callers may supply non-ASCII bases.
    seq.seq = String::from_utf8(seq_bytes)
        .unwrap_or_else(|e| String::from_utf8_lossy(e.as_bytes()).into_owned());
}

fn masked_sequence(seq: &Sequence, threshold: u8) -> std::borrow::Cow<'_, Sequence> {
    let mut seq = std::borrow::Cow::Borrowed(seq);
    if threshold != 0 && !seq.quals.is_empty() {
        mask_low_quality_bases(seq.to_mut(), threshold);
    }
    seq
}

/// Classify a single sequence (or pair).
/// Returns the taxonomy call (0 = unclassified).
/// Use [try_classify_sequence] to handle mismatched database files.
pub fn classify_sequence(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    taxa: &mut Vec<TaxId>,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    output_buf: &mut String,
) -> TaxId {
    classify_in_memory_fragment(
        false,
        dna,
        dna2,
        hash,
        taxonomy,
        idx_opts,
        opts,
        scanner,
        taxa,
        hit_counts,
        tx_frames,
        curr_taxon_counts,
        output_buf,
    )
    .expect("classification failed")
}

/// Classify a sequence, reporting incompatible hash and taxonomy data.
pub fn try_classify_sequence(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    taxa: &mut Vec<TaxId>,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    output_buf: &mut String,
) -> io::Result<TaxId> {
    classify_in_memory_fragment(
        true,
        dna,
        dna2,
        hash,
        taxonomy,
        idx_opts,
        opts,
        scanner,
        taxa,
        hit_counts,
        tx_frames,
        curr_taxon_counts,
        output_buf,
    )
}

fn validate_classification_options(opts: &ClassifyOptions) -> io::Result<()> {
    if !(0.0..=1.0).contains(&opts.confidence_threshold)
        || opts.minimum_hit_groups < 0
        || !(1..=rayon::max_num_threads()).contains(&opts.num_threads)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "require confidence in [0, 1], nonnegative hit groups and thread count within Rayon limits",
        ));
    }
    Ok(())
}

fn valid_read_id(id: &str) -> bool {
    !id.is_empty()
        && !id
            .bytes()
            .any(|b| b.is_ascii_whitespace() || matches!(b, 0 | 11))
}

fn classify_in_memory_fragment(
    strict: bool,
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    taxa: &mut Vec<TaxId>,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    output_buf: &mut String,
) -> io::Result<TaxId> {
    if strict {
        validate_classification_options(opts)?;
        hash.validate_taxonomy_size(taxonomy.node_count())?;
        for read in std::iter::once(dna).chain(dna2) {
            if [&read.header, &read.comment, &read.seq, &read.quals]
                .iter()
                .any(|field| field.contains('\0'))
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "NUL byte in sequence record",
                ));
            }
            if !valid_read_id(&read.header) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "expected a nonempty sequence identifier without ASCII whitespace",
                ));
            }
            if !read.seq.is_ascii() || !read.quals.is_ascii() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "sequence and qualities must be ASCII",
                ));
            }
            if (read.format == SequenceFormat::Fastq || !read.quals.is_empty())
                && read.quals.len() != read.seq.len()
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "quality length differs from sequence length",
                ));
            }
        }
        if !scanner.matches_index(idx_opts) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "scanner does not match index options",
            ));
        }
        if opts.paired_end_processing || opts.single_file_pairs {
            let mate = dna2
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing second mate"))?;
            if opts.check_pair_order {
                check_mates(dna, mate)?;
            }
        } else if dna2.is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "second mate supplied in single-read mode",
            ));
        }
    }
    if taxonomy.node_count() < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "taxonomy lacks root node",
        ));
    }
    let mut effective = opts.clone();
    effective.use_translated_search = !idx_opts.dna_db;
    effective.paired_end_processing =
        dna2.is_some() && (opts.paired_end_processing || opts.single_file_pairs);
    let opts = &effective;
    let first = masked_sequence(dna, opts.minimum_quality_score);
    let second = dna2.map(|seq| masked_sequence(seq, opts.minimum_quality_score));
    let dna = first.as_ref();
    let dna2 = second.as_deref();
    taxa.clear();
    let (call, _) = classify_scored(
        dna,
        dna2,
        hash,
        taxonomy,
        idx_opts,
        opts,
        scanner,
        hit_counts,
        tx_frames,
        curr_taxon_counts,
        false,
        |taxon| taxa.push(taxon),
    )?;
    format_classification(dna, dna2, taxonomy, opts, call, output_buf, |out| {
        append_hitlist_string(taxa, taxonomy, out);
    });
    Ok(call)
}

#[allow(clippy::too_many_arguments)]
fn classify_sequence_impl(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    taxa: &mut Vec<HitRun>,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    tag_minimizers: bool,
    output_buf: Option<&mut String>,
) -> io::Result<TaxId> {
    taxa.clear();
    let collect_hits = output_buf.is_some() && !opts.quick_mode;
    let (call, below_threshold) = classify_scored(
        dna,
        dna2,
        hash,
        taxonomy,
        idx_opts,
        opts,
        scanner,
        hit_counts,
        tx_frames,
        curr_taxon_counts,
        tag_minimizers,
        |taxon| {
            if collect_hits {
                push_hit_run(taxa, HitRun { taxon, count: 1 });
            }
        },
    )?;
    if tag_minimizers && !below_threshold {
        for hit in taxa.iter_mut() {
            if hit.taxon < AMBIGUOUS_SPAN_TAXON {
                hit.taxon &= !UNIQUE_MINIMIZER;
            }
        }
    }
    if let Some(output_buf) = output_buf {
        format_classification(dna, dna2, taxonomy, opts, call, output_buf, |out| {
            append_hit_runs(out, taxa, taxonomy);
        });
    }
    Ok(call)
}

#[allow(clippy::too_many_arguments)]
fn classify_scored(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    tag_minimizers: bool,
    record_hit: impl FnMut(TaxId),
) -> io::Result<(TaxId, bool)> {
    let (total_kmers, minimizer_hit_groups) = scan_fragment(
        dna,
        dna2,
        hash,
        taxonomy.node_count(),
        idx_opts,
        opts,
        scanner,
        hit_counts,
        tx_frames,
        curr_taxon_counts,
        tag_minimizers,
        record_hit,
    )?;
    if !opts.report_filename.is_empty() && !opts.report_kmer_data {
        for &taxon in hit_counts.keys() {
            curr_taxon_counts.entry(taxon).or_default();
        }
    }

    let mut call = resolve_tree(hit_counts, taxonomy, total_kmers, opts.confidence_threshold);

    // Void call if too few hit groups
    let below_threshold = call != 0 && minimizer_hit_groups < opts.minimum_hit_groups;
    if below_threshold {
        call = 0;
    }

    if call != 0 && (!opts.report_filename.is_empty() || opts.report_kmer_data) {
        curr_taxon_counts
            .entry(call)
            .or_default()
            .increment_read_count();
    }

    Ok((call, below_threshold))
}

#[derive(Clone, Copy)]
enum ScanHit {
    Ambiguous,
    Repeat,
    Sampled,
    Lookup { minimizer: u64, index: usize },
}

#[allow(clippy::too_many_arguments)]
fn scan_fragment(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    hash: &CompactHashTable,
    node_count: usize,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    scanner: &mut MinimizerScanner,
    hit_counts: &mut HashMap<TaxId, u32>,
    tx_frames: &mut Vec<String>,
    curr_taxon_counts: &mut TaxonCounters,
    tag_minimizers: bool,
    mut record_hit: impl FnMut(TaxId),
) -> io::Result<(usize, i64)> {
    hit_counts.clear();
    const BATCH_SIZE: usize = 64;
    let batch_size = if opts.quick_mode { 1 } else { BATCH_SIZE };
    let mut buffer = [ScanHit::Ambiguous; BATCH_SIZE];
    let mut lookups = [Lookup::default(); BATCH_SIZE];
    let report_minimizers = opts.report_kmer_data;
    let frame_ct = if opts.use_translated_search { 6 } else { 1 };
    let mut minimizer_hit_groups: i64 = 0;
    let mut total_kmers = 0;
    let mate = dna2.filter(|_| opts.paired_end_processing);
    'mate_loop: for (mate_num, sequence) in std::iter::once(dna).chain(mate).enumerate() {
        let seq_str = &sequence.seq;

        if opts.use_translated_search {
            *tx_frames = translate_to_all_frames(seq_str);
        }

        for frame_idx in 0..frame_ct {
            let scan_seq = if opts.use_translated_search {
                &tx_frames[frame_idx]
            } else {
                seq_str
            };

            let mut windows = scanner.classification_windows(scan_seq);
            let mut last_minimizer = None;
            let mut last_taxon = 0;
            loop {
                let mut count = 0;
                let mut lookup_count = 0;
                for hit in &mut buffer[..batch_size] {
                    let Some((minimizer, ambiguous)) = windows.next() else {
                        break;
                    };
                    count += 1;
                    if ambiguous {
                        *hit = ScanHit::Ambiguous;
                    } else if last_minimizer == Some(minimizer) {
                        *hit = ScanHit::Repeat;
                    } else {
                        last_minimizer = Some(minimizer);
                        let hashed = murmurhash3(minimizer);
                        if hashed < idx_opts.minimum_acceptable_hash_value {
                            *hit = ScanHit::Sampled;
                        } else {
                            lookups[lookup_count] = hash.prepare_lookup(hashed);
                            *hit = ScanHit::Lookup {
                                minimizer,
                                index: lookup_count,
                            };
                            lookup_count += 1;
                        }
                    }
                }
                if count == 0 {
                    break;
                }
                hash.lookup_batch(&mut lookups[..lookup_count]);
                if count > u32::MAX as usize - total_kmers {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "too many k-mer positions in one fragment",
                    ));
                }
                for &hit in &buffer[..count] {
                    total_kmers += 1;
                    let taxon = match hit {
                        ScanHit::Ambiguous => AMBIGUOUS_SPAN_TAXON,
                        ScanHit::Repeat => {
                            if last_taxon != 0 {
                                *hit_counts.entry(last_taxon).or_insert(0) += 1;
                                if report_minimizers {
                                    curr_taxon_counts.entry(last_taxon).or_default().n_kmers += 1;
                                }
                            }
                            last_taxon
                        }
                        ScanHit::Sampled => {
                            last_taxon = 0;
                            0
                        }
                        ScanHit::Lookup { minimizer, index } => {
                            last_taxon = lookups[index].value as TaxId;
                            if last_taxon >= node_count as TaxId {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!(
                                        "hash table taxon {last_taxon} is absent from the taxonomy"
                                    ),
                                ));
                            }
                            if last_taxon != 0 {
                                *hit_counts.entry(last_taxon).or_insert(0) += 1;
                                minimizer_hit_groups += 1;
                                if report_minimizers {
                                    curr_taxon_counts
                                        .entry(last_taxon)
                                        .or_default()
                                        .add_kmer(minimizer);
                                }
                                if tag_minimizers {
                                    last_taxon | UNIQUE_MINIMIZER
                                } else {
                                    last_taxon
                                }
                            } else {
                                0
                            }
                        }
                    };
                    record_hit(taxon);
                    if opts.quick_mode
                        && !hit_counts.is_empty()
                        && minimizer_hit_groups >= opts.minimum_hit_groups
                    {
                        break 'mate_loop;
                    }
                }
            }

            if opts.use_translated_search && frame_idx != 5 {
                record_hit(READING_FRAME_BORDER_TAXON);
            }
        }

        if mate.is_some() && mate_num == 0 {
            record_hit(MATE_PAIR_BORDER_TAXON);
        }
    }

    Ok((total_kmers, minimizer_hit_groups))
}

fn format_classification(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    taxonomy: &Taxonomy,
    opts: &ClassifyOptions,
    call: TaxId,
    output_buf: &mut String,
    write_hits: impl FnOnce(&mut String),
) {
    format_classification_header(dna, dna2, taxonomy, opts, call, output_buf);
    if opts.quick_mode {
        use std::fmt::Write as FmtWrite;
        let _ = write!(output_buf, "{}:Q", taxonomy.node(call).external_id);
    } else {
        write_hits(output_buf);
    }
    output_buf.push('\n');
}

fn format_classification_header(
    dna: &Sequence,
    dna2: Option<&Sequence>,
    taxonomy: &Taxonomy,
    opts: &ClassifyOptions,
    call: TaxId,
    output_buf: &mut String,
) {
    // Build Kraken output line into reusable buffer
    use std::fmt::Write as FmtWrite;
    let koss = output_buf;
    koss.clear();
    koss.push_str(if call != 0 { "C\t" } else { "U\t" });

    if !opts.paired_end_processing {
        koss.push_str(&dna.header);
    } else {
        koss.push_str(trim_pair_info(&dna.header));
    }
    koss.push('\t');

    let ext_call = taxonomy.node(call).external_id;
    if opts.print_scientific_name {
        if call != 0 {
            let name = taxonomy.name_at_offset(taxonomy.node(call).name_offset);
            let _ = write!(koss, "{} (taxid {})", name, ext_call);
        } else {
            let _ = write!(koss, "unclassified (taxid {})", ext_call);
        }
    } else {
        let _ = write!(koss, "{}", ext_call);
    }
    koss.push('\t');

    if !opts.paired_end_processing {
        let _ = write!(koss, "{}", dna.seq.len());
    } else {
        let len2 = dna2.map(|d| d.seq.len()).unwrap_or(0);
        let _ = write!(koss, "{}|{}", dna.seq.len(), len2);
    }
    koss.push('\t');
}

/// Write the original FASTA or FASTQ header and the processed record.
fn write_sequence(out: &mut BufWriter<File>, seq: &Sequence) -> io::Result<()> {
    out.write_all(seq.to_fasta_string().as_bytes())
}

type SequenceOutputStreams = (Option<BufWriter<File>>, Option<BufWriter<File>>);

pub(crate) fn sequence_paths(template: Option<&str>, paired: bool) -> io::Result<Vec<String>> {
    let Some(template) = template else {
        return Ok(Vec::new());
    };
    if !paired {
        return Ok(vec![template.to_owned()]);
    }
    let Some((prefix, suffix)) = template.split_once('#') else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Paired filename format missing # character: {template}"),
        ));
    };
    if suffix.contains('#') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("Paired filename format has >1 # character: {template}"),
        ));
    }
    Ok(vec![
        format!("{prefix}_1{suffix}"),
        format!("{prefix}_2{suffix}"),
    ])
}

fn prepare_sequence_outputs(
    template: Option<&str>,
    paired: bool,
) -> io::Result<[Option<crate::utilities::OpenOutput>; 2]> {
    let paths = sequence_paths(template, paired)?;
    let mut files = paths.iter().map(crate::utilities::open_output);
    Ok([files.next().transpose()?, files.next().transpose()?])
}

/// Check future inputs too, before any results are written.
use crate::dump_table::check_database_outputs;

// Delay opening all per-read outputs until the first successfully processed
// fragment. Empty or unreadable inputs must leave existing files intact.
#[derive(Default)]
struct OutputHandles<'a> {
    tag_minimizers: bool,
    kraken_filename: Option<&'a str>,
    classified_filename: Option<&'a str>,
    unclassified_filename: Option<&'a str>,
    paired: bool,
    initialized: bool,
    report: Option<reports::PendingOutput<'a>>,
    dump: Option<reports::PendingOutput<'a>>,
    kraken: Option<BufWriter<File>>,
    classified: SequenceOutputStreams,
    unclassified: SequenceOutputStreams,
}

impl<'a> OutputHandles<'a> {
    fn validate_paths(
        &mut self,
        inputs: &[String],
        report: Option<&'a str>,
        dump: Option<&'a str>,
    ) -> io::Result<()> {
        if inputs
            .iter()
            .filter(|name| name.as_str() == "-")
            .nth(1)
            .is_some()
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "stdin can only be used once",
            ));
        }
        let classified = sequence_paths(self.classified_filename, self.paired)?;
        let unclassified = sequence_paths(self.unclassified_filename, self.paired)?;
        let paths = self
            .kraken_filename
            .into_iter()
            .chain(report)
            .chain(dump)
            .chain(classified.iter().chain(&unclassified).map(String::as_str))
            .collect::<Vec<_>>();
        check_database_outputs(inputs, &paths)?;
        self.report = report.map(reports::PendingOutput::new);
        self.dump = dump.map(reports::PendingOutput::new);
        Ok(())
    }

    fn initialize_outputs(&mut self) -> io::Result<()> {
        if self.initialized {
            return Ok(());
        }
        let kraken = self
            .kraken_filename
            .map(crate::utilities::open_output)
            .transpose()?;
        let [c1, c2] = prepare_sequence_outputs(self.classified_filename, self.paired)?;
        let [u1, u2] = prepare_sequence_outputs(self.unclassified_filename, self.paired)?;
        self.prepare_summaries()?;
        let start = |file: Option<crate::utilities::OpenOutput>| {
            file.map(|f| f.start().map(BufWriter::new)).transpose()
        };
        self.kraken = start(kraken)?;
        self.classified = (start(c1)?, start(c2)?);
        self.unclassified = (start(u1)?, start(u2)?);
        self.initialized = true;
        Ok(())
    }

    fn process_output(
        &mut self,
        call: TaxId,
        line: &str,
        first: &Sequence,
        second: Option<&Sequence>,
        stats: &mut ClassificationStats,
    ) -> io::Result<()> {
        self.initialize_outputs()?;
        stats.total_sequences += 1;
        stats.total_bases += (first.seq.len() + second.map_or(0, |seq| seq.seq.len())) as u64;
        let streams = if call == 0 {
            stats.total_unclassified += 1;
            &mut self.unclassified
        } else {
            stats.total_classified += 1;
            &mut self.classified
        };
        if let Some(out) = &mut self.kraken {
            out.write_all(line.as_bytes())?;
        }
        if let Some(out) = &mut streams.0 {
            write_sequence(out, first)?;
        }
        if let (Some(out), Some(second)) = (&mut streams.1, second) {
            write_sequence(out, second)?;
        }
        Ok(())
    }

    fn prepare_summaries(&mut self) -> io::Result<()> {
        for deferred in self.report.iter_mut().chain(&mut self.dump) {
            deferred.prepare()?;
        }
        Ok(())
    }

    fn finish_classification(
        mut self,
        opts: &ClassifyOptions,
        taxonomy: &Taxonomy,
        counters: &TaxonCounters,
        stats: &ClassificationStats,
    ) -> io::Result<()> {
        if !self.initialized {
            self.prepare_summaries()?;
        }
        let dump = self.dump.take();
        let report = self.report.take();
        self.finish()?;
        if let Some(output) = dump {
            reports::dump_taxon_counters(output, taxonomy, counters)?;
        }
        if let Some(output) = report {
            output.report(
                opts.mpa_style_report,
                opts.report_zero_counts,
                opts.report_kmer_data,
                taxonomy,
                counters,
                stats.total_sequences,
                stats.total_unclassified,
            )?;
        }
        Ok(())
    }

    // RC2 flushes every per-read stream at file boundaries. A producer
    // can wait for those results before opening the next input FIFO.
    fn flush_reads(&mut self) -> io::Result<()> {
        for out in [
            &mut self.kraken,
            &mut self.classified.0,
            &mut self.classified.1,
            &mut self.unclassified.0,
            &mut self.unclassified.1,
        ]
        .into_iter()
        .flatten()
        {
            out.flush()?;
        }
        Ok(())
    }

    fn finish(mut self) -> io::Result<()> {
        self.flush_reads()
    }
}

type Fragment = (Sequence, Option<Sequence>);

struct FragmentReader {
    first: BatchSequenceReader,
    second: Option<BatchSequenceReader>,
    interleaved: bool,
    missing_mate: bool,
    regular_files: bool,
}

impl FragmentReader {
    fn open(first: Option<&str>, second: Option<&str>, interleaved: bool) -> io::Result<Self> {
        let first = first.filter(|&path| path != "-");
        let regular = |path: &str| {
            path != "-" && std::fs::metadata(path).is_ok_and(|metadata| metadata.is_file())
        };
        let regular_files = first.is_some_and(regular) && second.is_none_or(regular);
        let (first, second) = BatchSequenceReader::for_classification(first, second)?;
        Ok(Self {
            first,
            second,
            interleaved,
            missing_mate: false,
            regular_files,
        })
    }

    #[cfg(test)]
    fn read_batch(&mut self) -> Vec<Fragment> {
        let mut batch = Vec::new();
        self.refill(&mut batch);
        batch
    }

    fn refill(&mut self, batch: &mut Vec<Fragment>) {
        const BATCH_BYTES: usize = 3 * 1024 * 1024;
        if self.missing_mate {
            batch.clear();
            return;
        }
        let paired = self.interleaved || self.second.is_some();
        let limit = if !self.regular_files {
            256
        } else if paired {
            1024
        } else {
            65536
        };
        let payload =
            |seq: &Sequence| seq.header.len() + seq.comment.len() + seq.seq.len() + seq.quals.len();
        let mut filled = 0;
        let mut remaining = BATCH_BYTES;
        while filled < limit && remaining != 0 {
            if filled == batch.len() {
                batch.push(Fragment::default());
            }
            let (first, second) = &mut batch[filled];
            // Read the two streams in lockstep. Filling a whole block from
            // the first pipe can stall a writer alternating between mates.
            if !self.first.read_one_into(first) {
                // Only probe the other stream for unmatched mates at clean
                // EOF. A producer may leave it open after a hard failure.
                if self.first.has_read_error() {
                    break;
                }
                if let Some(other) = &mut self.second {
                    self.missing_mate = other.read_one().is_some();
                }
                break;
            };
            remaining = remaining.saturating_sub(payload(first));
            if paired {
                let mate = second.get_or_insert_with(Sequence::default);
                let input = self.second.as_mut().unwrap_or(&mut self.first);
                if !input.read_one_into(mate) {
                    // Let finish report a malformed record or read failure first.
                    self.missing_mate = true;
                    break;
                }
                remaining = remaining.saturating_sub(payload(mate));
            }
            filled += 1;
        }
        // A short final batch must not emit leftover records from a prior fill.
        batch.truncate(filled);
    }

    fn finish(self) -> io::Result<()> {
        self.first.finish()?;
        if let Some(second) = self.second {
            second.finish()?;
        }
        if self.missing_mate {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "paired inputs have different numbers of mates",
            ));
        }
        Ok(())
    }
}

// Bound retained string storage when batches mix very long and short records.
fn recycle_batch(batch: &mut Vec<Fragment>) {
    let capacity = |s: &Sequence| {
        s.header.capacity() + s.comment.capacity() + s.seq.capacity() + s.quals.capacity()
    };
    let mut budget = 6 * 1024 * 1024;
    for (i, (first, second)) in batch.iter().enumerate() {
        let bytes = capacity(first) + second.as_ref().map_or(0, capacity);
        if bytes > budget {
            batch.truncate(i);
            break;
        }
        budget -= bytes;
    }
}

/// Use bounded read-ahead for regular files and keep output in input order.
fn process_fragment_batches<S: Send, T: Send>(
    mut reader: FragmentReader,
    threads: usize,
    init: impl Fn() -> S + Sync,
    classify: impl Fn(&mut S, &mut Fragment) -> io::Result<T> + Sync,
    mut write: impl FnMut(&Fragment, T) -> io::Result<()>,
) -> io::Result<()> {
    use rayon::prelude::*;

    if threads <= 1 {
        let mut state = init();
        let mut batch = Vec::new();
        loop {
            reader.refill(&mut batch);
            if batch.is_empty() {
                return reader.finish();
            }
            for fragment in &mut batch {
                let result = classify(&mut state, fragment)?;
                write(fragment, result)?;
            }
            recycle_batch(&mut batch);
        }
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;
    let mut results = Vec::new();
    let mut write_batch = |batch: &mut Vec<Fragment>| -> io::Result<()> {
        let batch_len = batch.len();
        pool.install(|| {
            batch
                .par_iter_mut()
                // Amortize workspace setup across short reads. Long records
                // can fill the byte budget well before the count limit.
                .with_min_len((batch_len / threads / 4).clamp(1, 16))
                .map_init(&init, &classify)
                .collect_into_vec(&mut results)
        });
        for (fragment, result) in batch.iter().zip(results.drain(..)) {
            write(fragment, result?)?;
        }
        recycle_batch(batch);
        Ok(())
    };
    if !reader.regular_files {
        // A pipe or stdin could block indefinitely after an output failure.
        // Keep reads synchronous for these inputs so no read-ahead must finish.
        let mut batch = Vec::new();
        loop {
            reader.refill(&mut batch);
            if batch.is_empty() {
                return reader.finish();
            }
            write_batch(&mut batch)?;
        }
    }

    std::thread::scope(|scope| {
        let (sender, receiver) = crossbeam::channel::bounded(1);
        // Return completed buffers opportunistically. Neither side waits
        // for recycling, so early read and write failures cannot deadlock.
        let (recycle, spare) = crossbeam::channel::bounded(1);
        let input = std::thread::Builder::new().spawn_scoped(scope, move || loop {
            let mut batch = spare.try_recv().unwrap_or_default();
            reader.refill(&mut batch);
            if batch.is_empty() {
                return reader.finish();
            }
            if sender.send(batch).is_err() {
                return Ok(());
            }
        })?;
        let output = (|| {
            for mut batch in &receiver {
                write_batch(&mut batch)?;
                let _ = recycle.try_send(batch);
            }
            Ok(())
        })();
        drop(receiver);
        let input = input
            .join()
            .unwrap_or_else(|_| Err(io::Error::other("sequence reader panicked")));
        output.and(input)
    })
}

struct ClassificationWorkspace {
    scanner: MinimizerScanner,
    taxa: Vec<HitRun>,
    hit_counts: HashMap<TaxId, u32>,
    tx_frames: Vec<String>,
}

fn process_files(
    filename1: Option<&str>,
    filename2: Option<&str>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    classify_opts: &ClassifyOptions,
    stats: &mut ClassificationStats,
    outputs: &mut OutputHandles<'_>,
    taxon_counters: &mut TaxonCounters,
) -> io::Result<()> {
    let reader = FragmentReader::open(filename1, filename2, classify_opts.single_file_pairs)?;
    let emit_output = outputs.kraken_filename.is_some();
    let tag_minimizers = outputs.tag_minimizers;
    let result = process_fragment_batches(
        reader,
        classify_opts.num_threads,
        || ClassificationWorkspace {
            scanner: MinimizerScanner::new(
                idx_opts.k as isize,
                idx_opts.l as isize,
                idx_opts.spaced_seed_mask,
                idx_opts.dna_db,
                idx_opts.toggle_mask,
                idx_opts.revcom_version,
            ),
            taxa: Vec::new(),
            hit_counts: HashMap::new(),
            tx_frames: Vec::new(),
        },
        |workspace, (first, second)| {
            if let Some(second) = second.as_ref() {
                if classify_opts.check_pair_order {
                    check_mates(first, second)?;
                }
            }
            if classify_opts.minimum_quality_score > 0 {
                mask_low_quality_bases(first, classify_opts.minimum_quality_score);
                if let Some(second) = second.as_mut() {
                    mask_low_quality_bases(second, classify_opts.minimum_quality_score);
                }
            }
            let mut counters = TaxonCounters::new();
            let mut output = if emit_output {
                String::with_capacity(first.header.len() + 64)
            } else {
                String::new()
            };
            let call = classify_sequence_impl(
                first,
                second.as_ref(),
                hash,
                taxonomy,
                idx_opts,
                classify_opts,
                &mut workspace.scanner,
                &mut workspace.taxa,
                &mut workspace.hit_counts,
                &mut workspace.tx_frames,
                &mut counters,
                tag_minimizers,
                emit_output.then_some(&mut output),
            )?;
            Ok((call, output, counters))
        },
        |(first, second), (call, output, counters)| {
            for (taxon, counter) in counters {
                taxon_counters.entry(taxon).or_default().merge(&counter);
            }
            outputs.process_output(call, &output, first, second.as_ref(), stats)
        },
    );
    outputs.flush_reads()?;
    result
}

use crate::utilities::KRAKEN_OUTPUT_STDOUT;

/// Run the full classification pipeline on input files.
fn classify_with_index_data(
    database_files: &[&str],
    input_files: &[String],
    tag_minimizers: bool,
    dump_filename: Option<&str>,
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
    kraken_output: Option<&str>,
    classified_output: Option<&str>,
    unclassified_output: Option<&str>,
    report_filename: Option<&str>,
) -> io::Result<ClassificationStats> {
    validate_classification_options(opts)?;
    let mut classify_opts = opts.clone();
    classify_opts.report_kmer_data |= dump_filename.is_some();
    classify_opts.use_translated_search = !idx_opts.dna_db;
    classify_opts.paired_end_processing |= classify_opts.single_file_pairs;
    if let Some(rf) = report_filename {
        classify_opts.report_filename = rf.to_string();
    }

    let mut stats = ClassificationStats::default();
    let mut taxon_counters = TaxonCounters::new();
    let mut outputs = OutputHandles {
        tag_minimizers,
        kraken_filename: kraken_output,
        classified_filename: classified_output,
        unclassified_filename: unclassified_output,
        paired: classify_opts.paired_end_processing,
        ..Default::default()
    };

    let mut protected = input_files.to_vec();
    if input_files.is_empty() {
        protected.push("-".into());
    }
    protected.extend(crate::dump_table::index_inputs(database_files)?);
    outputs.validate_paths(&protected, report_filename, dump_filename)?;
    if classify_opts.paired_end_processing
        && !classify_opts.single_file_pairs
        && !input_files.len().is_multiple_of(2)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "paired end processing used with unpaired file",
        ));
    }
    if input_files.is_empty() {
        if classify_opts.paired_end_processing && !classify_opts.single_file_pairs {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "paired end processing used with no files specified",
            ));
        }
        process_files(
            None,
            None,
            hash,
            taxonomy,
            idx_opts,
            &classify_opts,
            &mut stats,
            &mut outputs,
            &mut taxon_counters,
        )?;
    } else {
        let mut i = 0usize;
        while i < input_files.len() {
            if classify_opts.paired_end_processing && !classify_opts.single_file_pairs {
                process_files(
                    Some(input_files[i].as_str()),
                    Some(input_files[i + 1].as_str()),
                    hash,
                    taxonomy,
                    idx_opts,
                    &classify_opts,
                    &mut stats,
                    &mut outputs,
                    &mut taxon_counters,
                )?;
                i += 1;
            } else {
                let filename1 = if input_files[i] == "-" {
                    None
                } else {
                    Some(input_files[i].as_str())
                };
                process_files(
                    filename1,
                    None,
                    hash,
                    taxonomy,
                    idx_opts,
                    &classify_opts,
                    &mut stats,
                    &mut outputs,
                    &mut taxon_counters,
                )?;
            }
            i += 1;
        }
    }

    outputs.finish_classification(opts, taxonomy, &taxon_counters, &stats)?;
    Ok(stats)
}

/// Translate parsed command-line `Options` into the library
/// `ClassifyOptions`, run `classify_with_index_data`, then write the timing
/// summary to stderr. Port of C++ `classify()`.
fn classify(opts: &Options, index_data: &IndexData, log: &mut dyn Write) -> io::Result<()> {
    let started = Instant::now();
    let start = Duration::from_secs(0);
    let idx_opts = &index_data.0;
    let taxonomy = &index_data.1;
    let hash = &index_data.2;

    let classify_opts = ClassifyOptions {
        confidence_threshold: opts.confidence_threshold,
        minimum_quality_score: opts.minimum_quality_score,
        minimum_hit_groups: opts.minimum_hit_groups,
        paired_end_processing: opts.paired_end_processing,
        single_file_pairs: opts.single_file_pairs,
        check_pair_order: opts.check_pair_order,
        use_translated_search: !idx_opts.dna_db,
        print_scientific_name: opts.print_scientific_name,
        quick_mode: opts.quick_mode,
        report_filename: opts.report_filename.clone(),
        report_kmer_data: opts.report_kmer_data,
        report_zero_counts: opts.report_zero_counts,
        mpa_style_report: opts.mpa_style_report,
        use_memory_mapping: opts.use_memory_mapping,
        num_threads: opts.num_threads,
    };

    let stats = classify_with_index_data(
        &[
            &opts.index_filename,
            &opts.taxonomy_filename,
            &opts.options_filename,
        ],
        &opts.filenames,
        opts.tag_minimizers,
        opts.dump_filename.as_deref(),
        hash,
        taxonomy,
        idx_opts,
        &classify_opts,
        if opts.kraken_output_filename.is_empty() {
            Some(KRAKEN_OUTPUT_STDOUT)
        } else if opts.kraken_output_filename == "-" {
            None
        } else {
            Some(opts.kraken_output_filename.as_str())
        },
        if opts.classified_output_filename.is_empty() {
            None
        } else {
            Some(opts.classified_output_filename.as_str())
        },
        if opts.unclassified_output_filename.is_empty() {
            None
        } else {
            Some(opts.unclassified_output_filename.as_str())
        },
        if opts.report_filename.is_empty() {
            None
        } else {
            Some(opts.report_filename.as_str())
        },
    )?;
    let end = started.elapsed();
    write!(log, "{}", report_stats(start, end, &stats))?;
    Ok(())
}

/// Entry point used by the `classify` CLI subcommand. Parses argv, optionally
/// branches into daemon mode (Unix only), and otherwise loads the database
/// and runs classification. Mirrors `main()` in `kraken2/src/classify.cc`.
pub fn classify_main(args: &[String]) -> io::Result<()> {
    classify_with_log(args, &mut io::stderr())
}

pub(crate) fn classify_with_log(args: &[String], log: &mut dyn Write) -> io::Result<()> {
    let mut opts = Options::default();
    parse_command_line(args, &mut opts)?;

    if opts.daemon_mode {
        #[cfg(unix)]
        return serve_daemon(opts, log);
        #[cfg(not(unix))]
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "daemon mode is only supported on Unix",
        ));
    }

    let index_data = load_index(&mut opts, log)?;
    classify(&opts, &index_data, log)
}

/// Library-friendly classification entry point: load the three database
/// files from the supplied paths, then run the full pipeline against
/// `input_files`. Returns the aggregate `ClassificationStats` so callers
/// can render their own progress reports. An explicit report path overrides
/// [ClassifyOptions::report_filename]. When both are absent no report is written.
pub fn run_classify(
    input_files: &[String],
    hash_filename: &str,
    taxonomy_filename: &str,
    opts_filename: &str,
    opts: &ClassifyOptions,
    kraken_output: Option<&str>,
    classified_output: Option<&str>,
    unclassified_output: Option<&str>,
    report_filename: Option<&str>,
) -> io::Result<ClassificationStats> {
    let report_filename = report_filename
        .or_else(|| (!opts.report_filename.is_empty()).then_some(opts.report_filename.as_str()));
    // Load index options
    let idx_opts = read_classifier_options(opts_filename)?;

    // Load taxonomy
    let mut taxonomy = Taxonomy::from_file(taxonomy_filename, opts.use_memory_mapping)?;
    taxonomy.generate_external_to_internal_id_map();

    // Load hash table
    let hash = CompactHashTable::from_file(hash_filename, opts.use_memory_mapping)?;
    hash.validate_taxonomy_size(taxonomy.node_count())?;

    classify_with_index_data(
        &[hash_filename, taxonomy_filename, opts_filename],
        input_files,
        false,
        None,
        &hash,
        &taxonomy,
        &idx_opts,
        opts,
        kraken_output,
        classified_output,
        unclassified_output,
        report_filename,
    )
}

/// Result of classifying a single sequence.
#[derive(Debug, Clone)]
pub struct ClassificationResult {
    /// Taxonomy call (internal ID, 0 = unclassified).
    pub call: TaxId,
    /// External (NCBI) taxonomy ID.
    pub external_id: u64,
    /// Whether the sequence was classified.
    pub classified: bool,
    /// Kraken-format output line.
    pub kraken_line: String,
}

/// Classify a batch of sequences in memory, without file I/O.
///
/// This is the primary library API for classification. It takes loaded database
/// components and a slice of sequences, and returns classification results.
/// In paired mode adjacent entries form a fragment. A trailing unmatched read
/// is classified singly. Use [ClassifyDb::try_classify] for strict validation.
///
/// # Example
/// ```no_run
/// use kraken2_pure_rs::classify::{ClassifyOptions, classify_sequences_in_memory};
/// use kraken2_pure_rs::compact_hash::CompactHashTable;
/// use kraken2_pure_rs::taxonomy::Taxonomy;
/// use kraken2_pure_rs::types::{IndexOptions, Sequence};
///
/// let idx_opts = IndexOptions::read_from_file("db/opts.k2d").unwrap();
/// let mut taxonomy = Taxonomy::from_file("db/taxo.k2d", false).unwrap();
/// taxonomy.generate_external_to_internal_id_map();
/// let hash = CompactHashTable::from_file("db/hash.k2d", false).unwrap();
///
/// let seq = Sequence {
///     header: "read1".to_string(),
///     seq: "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_string(),
///     ..Default::default()
/// };
///
/// let opts = ClassifyOptions::default();
/// let results = classify_sequences_in_memory(
///     &[seq], &hash, &taxonomy, &idx_opts, &opts,
/// );
/// for r in &results {
///     println!("{}: taxid={}", if r.classified { "C" } else { "U" }, r.external_id);
/// }
/// ```
pub fn classify_sequences_in_memory(
    sequences: &[Sequence],
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
) -> Vec<ClassificationResult> {
    classify_in_memory_batch(false, sequences, hash, taxonomy, idx_opts, opts)
        .expect("classification failed")
}

/// Fallible counterpart of [classify_sequences_in_memory]. Incompatible
/// scanner options or hash and taxonomy files return an error.
pub fn try_classify_sequences_in_memory(
    sequences: &[Sequence],
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
) -> io::Result<Vec<ClassificationResult>> {
    classify_in_memory_batch(true, sequences, hash, taxonomy, idx_opts, opts)
}

fn classify_in_memory_batch(
    strict: bool,
    sequences: &[Sequence],
    hash: &CompactHashTable,
    taxonomy: &Taxonomy,
    idx_opts: &IndexOptions,
    opts: &ClassifyOptions,
) -> io::Result<Vec<ClassificationResult>> {
    if strict {
        validate_classification_options(opts)?;
        hash.validate_taxonomy_size(taxonomy.node_count())?;
    }
    crate::minimizer::validate_lengths(idx_opts.k, idx_opts.l, idx_opts.dna_db)?;
    let mut scanner = MinimizerScanner::new(
        idx_opts.k as isize,
        idx_opts.l as isize,
        idx_opts.spaced_seed_mask,
        idx_opts.dna_db,
        idx_opts.toggle_mask,
        idx_opts.revcom_version,
    );
    let mut taxa = Vec::new();
    let mut hit_counts = HashMap::new();
    let mut tx_frames = Vec::new();
    let mut taxon_counters = TaxonCounters::new();
    let mut output_buf = String::with_capacity(512);

    let width = if opts.paired_end_processing || opts.single_file_pairs {
        2
    } else {
        1
    };
    let mut results = Vec::with_capacity(sequences.len().div_ceil(width));

    for fragment in sequences.chunks(width) {
        let call = classify_in_memory_fragment(
            strict,
            &fragment[0],
            fragment.get(1),
            hash,
            taxonomy,
            idx_opts,
            opts,
            &mut scanner,
            &mut taxa,
            &mut hit_counts,
            &mut tx_frames,
            &mut taxon_counters,
            &mut output_buf,
        )?;

        let external_id = taxonomy.node(call).external_id;
        results.push(ClassificationResult {
            call,
            external_id,
            classified: call != 0,
            kraken_line: output_buf.clone(),
        });
    }

    Ok(results)
}

/// A loaded Kraken 2 database ready for classification.
///
/// Load once, classify many times. This is the recommended high-level API.
///
/// # Example
/// ```no_run
/// use kraken2_pure_rs::classify::{ClassifyDb, ClassifyOptions};
/// use kraken2_pure_rs::types::Sequence;
///
/// let db = ClassifyDb::from_directory("path/to/db").unwrap();
/// let opts = ClassifyOptions::default();
///
/// // Classify one sequence
/// let seq = Sequence {
///     header: "read1".to_string(),
///     seq: "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_string(),
///     ..Default::default()
/// };
/// let results = db.classify(&[seq], &opts);
///
/// // Classify another batch with the same loaded database
/// let results2 = db.classify(&[/* more sequences */], &opts);
/// ```
pub struct ClassifyDb {
    pub idx_opts: IndexOptions,
    pub taxonomy: Taxonomy,
    pub hash: CompactHashTable,
}

impl ClassifyDb {
    /// Load a database from a directory containing hash.k2d, taxo.k2d, opts.k2d.
    pub fn from_directory(db_dir: &str) -> io::Result<Self> {
        Self::from_files(
            &format!("{}/hash.k2d", db_dir),
            &format!("{}/taxo.k2d", db_dir),
            &format!("{}/opts.k2d", db_dir),
            false,
        )
    }

    /// Load a database from individual file paths.
    pub fn from_files(
        hash_path: &str,
        taxonomy_path: &str,
        opts_path: &str,
        memory_mapping: bool,
    ) -> io::Result<Self> {
        let idx_opts = read_classifier_options(opts_path)?;
        let mut taxonomy = Taxonomy::from_file(taxonomy_path, memory_mapping)?;
        taxonomy.generate_external_to_internal_id_map();
        let hash = CompactHashTable::from_file(hash_path, memory_mapping)?;
        hash.validate_taxonomy_size(taxonomy.node_count())?;
        Ok(ClassifyDb {
            idx_opts,
            taxonomy,
            hash,
        })
    }

    /// Reject incomplete pairs and honor the optional mate-name check.
    pub fn try_classify(
        &self,
        sequences: &[Sequence],
        opts: &ClassifyOptions,
    ) -> io::Result<Vec<ClassificationResult>> {
        try_classify_sequences_in_memory(
            sequences,
            &self.hash,
            &self.taxonomy,
            &self.idx_opts,
            opts,
        )
    }

    /// Classify adjacent mates together in paired mode. An odd final read
    /// is processed singly. Use [Self::try_classify] to reject unmatched mates.
    pub fn classify(
        &self,
        sequences: &[Sequence],
        opts: &ClassifyOptions,
    ) -> Vec<ClassificationResult> {
        classify_sequences_in_memory(sequences, &self.hash, &self.taxonomy, &self.idx_opts, opts)
    }

    /// Classify a single sequence. Convenience wrapper.
    pub fn classify_one(&self, seq: &Sequence, opts: &ClassifyOptions) -> ClassificationResult {
        self.classify(std::slice::from_ref(seq), opts)
            .into_iter()
            .next()
            .unwrap()
    }
}

/// Run a foreground daemon that reuses indexes across classification requests.
#[cfg(unix)]
pub fn run_daemon(
    hash_filename: &str,
    taxonomy_filename: &str,
    opts_filename: &str,
    options: &ClassifyOptions,
) -> io::Result<()> {
    serve_daemon(
        Options {
            index_filename: hash_filename.into(),
            taxonomy_filename: taxonomy_filename.into(),
            options_filename: opts_filename.into(),
            report_filename: options.report_filename.clone(),
            mpa_style_report: options.mpa_style_report,
            report_kmer_data: options.report_kmer_data,
            quick_mode: options.quick_mode,
            report_zero_counts: options.report_zero_counts,
            print_scientific_name: options.print_scientific_name,
            confidence_threshold: options.confidence_threshold,
            num_threads: options.num_threads,
            paired_end_processing: options.paired_end_processing,
            single_file_pairs: options.single_file_pairs,
            check_pair_order: options.check_pair_order,
            minimum_quality_score: options.minimum_quality_score,
            minimum_hit_groups: options.minimum_hit_groups,
            use_memory_mapping: options.use_memory_mapping,
            ..Options::default()
        },
        &mut io::stderr(),
    )
}

#[cfg(unix)]
fn serve_daemon(mut initial: Options, log: &mut dyn Write) -> io::Result<()> {
    use std::collections::hash_map::Entry;
    use std::io::BufRead;
    use std::path::PathBuf;

    struct PidFile(PathBuf);
    impl Drop for PidFile {
        fn drop(&mut self) {
            let _ = std::fs::remove_file(&self.0);
        }
    }

    fn key(options: &Options) -> (String, String, String, bool) {
        (
            options.index_filename.clone(),
            options.taxonomy_filename.clone(),
            options.options_filename.clone(),
            options.use_memory_mapping,
        )
    }

    fn finish_request(result: io::Result<()>, log: &mut dyn Write) -> io::Result<()> {
        if let Err(error) = result {
            writeln!(log, "Classification request failed: {error}")?;
        }
        let mut output = io::stdout().lock();
        writeln!(output, "DONE")?;
        output.flush()
    }

    let path = std::env::temp_dir().join("classify.pid");
    let mut file = File::options().write(true).create_new(true).open(&path)?;
    let _pid_file = PidFile(path);
    writeln!(file, "{}", std::process::id())?;
    file.flush()?;
    let index = load_index(&mut initial, log)?;
    let mut indexes = std::collections::HashMap::from([(key(&initial), index)]);
    writeln!(io::stderr(), "Database loaded. Daemon ready.")?;
    if !initial.filenames.is_empty() {
        finish_request(classify(&initial, &indexes[&key(&initial)], log), log)?;
    }

    let stdin = io::stdin();
    let mut line = String::new();
    loop {
        line.clear();
        // Release the lock before classifying. A request can itself read
        // sequence records using stdin.
        if stdin.lock().read_line(&mut line)? == 0 {
            break;
        }
        match line.trim() {
            "PING" => {
                writeln!(io::stderr(), "OK")?;
                continue;
            }
            "STOP" => {
                writeln!(io::stderr(), "OK")?;
                break;
            }
            "" => continue,
            _ => {}
        }

        let result = (|| {
            let args: Vec<_> = line.split_whitespace().map(str::to_owned).collect();
            let mut request = initial.clone();
            if args.iter().any(|arg| arg == "-H") {
                let mut args = args;
                if args.first().is_some_and(|arg| arg.starts_with('-')) {
                    args.insert(0, "classify".to_owned());
                }
                parse_command_line(&args, &mut request)?;
            } else {
                request.filenames = args;
            }
            if request.filenames.is_empty() || request.filenames.iter().any(|name| name == "-") {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "daemon requests must supply input files",
                ));
            }
            let index = match indexes.entry(key(&request)) {
                Entry::Occupied(entry) => entry.into_mut(),
                Entry::Vacant(entry) => entry.insert(load_index(&mut request, log)?),
            };
            classify(&request, index, log)
        })();
        finish_request(result, log)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    /// Resolve the directory containing pre-generated test database files,
    /// honoring `KRAKEN2_TEST_DATA_DIR` if set.
    fn test_data_dir() -> String {
        std::env::var("KRAKEN2_TEST_DATA_DIR")
            .unwrap_or_else(|_| "/tmp/kraken2_test_data".to_string())
    }

    #[test]
    fn pair_check_compares_the_entire_fragment_identifier() {
        let read = |name: &str| Sequence {
            header: name.into(),
            ..Default::default()
        };
        assert!(check_mates(&read("lane/read/1"), &read("lane/read/2")).is_ok());
        assert!(check_mates(&read("lane/read"), &read("lane/read")).is_ok());
        assert!(check_mates(&read("lane/read/1"), &read("lane/other/2")).is_err());
        assert!(check_mates(&read("lane/read/2"), &read("lane/read/1")).is_err());
        for id in ["", "lane/read/1", "lane/read/2"] {
            assert!(check_mates(&read(id), &read(id)).is_err());
        }
    }

    #[test]
    #[cfg(unix)]
    fn invalid_regular_mate_does_not_open_idle_fifo() {
        let dir = tempfile::tempdir().unwrap();
        let left = dir.path().join("first");
        let right = dir.path().join("second");
        fs::write(&left, b">\nAC\n").unwrap();
        assert!(std::process::Command::new("mkfifo")
            .arg(&right)
            .status()
            .unwrap()
            .success());
        let (send, receive) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let mut reader = FragmentReader::open(left.to_str(), right.to_str(), false).unwrap();
            assert!(reader.read_batch().is_empty());
            assert_eq!(
                reader.finish().unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );

            // If mate one ends cleanly we still need to check the second
            // input, including a failed deferred open.
            fs::write(&left, b"").unwrap();
            let mut reader = FragmentReader::open(left.to_str(), right.to_str(), false).unwrap();
            fs::remove_file(&right).unwrap();
            assert!(reader.read_batch().is_empty());
            assert_eq!(reader.finish().unwrap_err().kind(), io::ErrorKind::NotFound);
            send.send(()).unwrap();
        });
        receive
            .recv_timeout(std::time::Duration::from_secs(10))
            .unwrap();
    }

    #[test]
    fn first_mate_failure_does_not_wait_for_second_pipe() {
        struct IdlePipe;
        impl io::Read for IdlePipe {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                panic!("unexpected read of the idle mate")
            }
        }
        let mut reader = FragmentReader {
            first: BatchSequenceReader::from_reader(&b">\nAC\n"[..]),
            second: Some(BatchSequenceReader::second_mate(IdlePipe)),
            interleaved: false,
            missing_mate: false,
            regular_files: false,
        };
        assert!(reader.read_batch().is_empty());
        assert_eq!(
            reader.finish().unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn recycled_batches_replace_every_field_and_drop_unused_slots() {
        let first = "@old/1 old comment\nAAAA\n+\nIIII\n@old/2 old comment\nTTTT\n+\nIIII\n";
        let last = "@new/1\nC\n+\n!\n@new/2\nG\n+\n#\n";
        let mut reader = FragmentReader {
            first: BatchSequenceReader::from_reader(io::Cursor::new(first.repeat(1024) + last)),
            second: None,
            interleaved: true,
            missing_mate: false,
            regular_files: true,
        };
        let mut batch = Vec::new();
        reader.refill(&mut batch);
        assert_eq!(batch.len(), 1024);
        recycle_batch(&mut batch);
        reader.refill(&mut batch);
        assert_eq!(batch.len(), 1);
        let (left, right) = &batch[0];
        let right = right.as_ref().unwrap();
        assert_eq!(
            (&*left.header, &*left.comment, &*left.seq, &*left.quals),
            ("new/1", "", "C", "!")
        );
        assert_eq!(
            (&*right.header, &*right.comment, &*right.seq, &*right.quals),
            ("new/2", "", "G", "#")
        );
        reader.refill(&mut batch);
        assert!(batch.is_empty());
        reader.finish().unwrap();
    }

    #[test]
    fn paired_batches_finish_the_current_fragment_before_stopping() {
        let large = "A".repeat(2 * 1024 * 1024);
        for interleaved in [false, true] {
            let (first, second) = if interleaved {
                (
                    format!(">a/1\n{large}\n>a/2\n{large}\n>b/1\nA\n>b/2\nC\n"),
                    None,
                )
            } else {
                (
                    format!(">a/1\n{large}\n>b/1\nA\n"),
                    Some(format!(">a/2\n{large}\n>b/2\nC\n")),
                )
            };
            let make_reader = |s: String| BatchSequenceReader::from_reader(io::Cursor::new(s));
            let mut reader = FragmentReader {
                first: make_reader(first),
                second: second.map(make_reader),
                interleaved,
                missing_mate: false,
                regular_files: true,
            };
            for name in ["a", "b"] {
                let batch = reader.read_batch();
                assert_eq!(batch.len(), 1);
                let (left, right) = &batch[0];
                assert_eq!(left.header, format!("{name}/1"));
                assert_eq!(right.as_ref().unwrap().header, format!("{name}/2"));
            }
            assert!(reader.read_batch().is_empty());
            reader.finish().unwrap();
        }
    }

    #[test]
    fn reject_invalid_scanner_lengths_in_database() {
        let options = tempfile::NamedTempFile::new().unwrap();
        let path = options.path().to_str().unwrap();
        IndexOptions::new().write_to_file(path).unwrap();
        assert_eq!(
            read_classifier_options(path).err().unwrap().kind(),
            io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn hash_must_represent_local_taxonomy_before_any_reads() {
        let dir = tempfile::tempdir().unwrap();
        let base = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference");
        let mut db = ClassifyDb::from_directory(base).unwrap();
        db.hash = CompactHashTable::new(32, 31, 1);
        db.hash.validate_taxonomy_size(2).unwrap();
        assert!(db.hash.validate_taxonomy_size(3).is_err());
        assert!(db.try_classify(&[], &ClassifyOptions::default()).is_err());
        let path = dir.path().join("hash.k2d");
        let path = path.to_str().unwrap();
        db.hash.write_table(path).unwrap();
        for mapped in [false, true] {
            let err = ClassifyDb::from_files(
                path,
                &format!("{base}/taxo.k2d"),
                &format!("{base}/opts.k2d"),
                mapped,
            )
            .err()
            .unwrap();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert!(err.to_string().contains("value bits"));
        }
    }

    #[test]
    fn mismatched_hash_taxon_returns_invalid_data() {
        let mut db =
            ClassifyDb::from_directory(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference"))
                .unwrap();
        let opts = &db.idx_opts;
        let seq = Sequence {
            header: "read".into(),
            seq: "ACGT".repeat(12),
            ..Default::default()
        };
        let mut scanner = MinimizerScanner::new(
            opts.k as isize,
            opts.l as isize,
            opts.spaced_seed_mask,
            opts.dna_db,
            opts.toggle_mask,
            opts.revcom_version,
        );
        scanner.load_sequence(&seq.seq, 0, usize::MAX);
        db.hash = CompactHashTable::new(32, 16, 16);
        assert!(db.hash.compare_and_set(
            scanner.next_minimizer().unwrap(),
            db.taxonomy.node_count() as u32,
            &mut 0
        ));
        let err = db
            .try_classify(&[seq], &ClassifyOptions::default())
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("absent from the taxonomy"));
        db.hash = CompactHashTable::new(0, 16, 16);
        assert!(db.try_classify(&[], &ClassifyOptions::default()).is_err());
        assert!(db
            .try_classify(&[Sequence::default()], &ClassifyOptions::default())
            .is_err());
    }

    #[test]
    fn in_memory_modes_and_quality_match_file_semantics() {
        let mut db =
            ClassifyDb::from_directory(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference"))
                .unwrap();
        let first = Sequence {
            header: "x/1".into(),
            seq: "ACGT".repeat(12),
            quals: "!".repeat(48),
            format: SequenceFormat::Fastq,
            ..Default::default()
        };
        let mut second = first.clone();
        second.header = "x/2".into();
        let opts = ClassifyOptions {
            paired_end_processing: true,
            check_pair_order: true,
            minimum_quality_score: 10,
            ..Default::default()
        };
        let pair = [first, second];
        for id in ["", "a\tb", "a\nb", "a b", "a\x0bb"] {
            let mut read = pair[0].clone();
            read.header = id.into();
            let err = db
                .try_classify(&[read], &ClassifyOptions::default())
                .unwrap_err();
            assert!(err.to_string().contains("identifier"));
        }
        let calls = db.try_classify(&pair, &opts).unwrap();
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].kraken_line, "U\tx\t0\t48|48\tA:14 |:| A:14\n");
        assert_eq!(pair[0].seq, "ACGT".repeat(12));
        assert!(db.try_classify(&pair[..1], &opts).is_err());
        assert!(db
            .classify_one(&pair[0], &opts)
            .kraken_line
            .ends_with("\tA:14\n"));
        let mut malformed = pair.clone();
        malformed[1].quals.pop();
        assert!(db.try_classify(&malformed, &opts).is_err());
        for quality in [false, true] {
            let mut malformed = pair.clone();
            let field = if quality {
                &mut malformed[1].quals
            } else {
                &mut malformed[1].seq
            };
            field.replace_range(..2, "é");
            assert_eq!(
                db.try_classify(&malformed, &opts).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        for field in 0..4 {
            let mut malformed = pair.clone();
            let mate = &mut malformed[0];
            match field {
                0 => mate.header.push('\0'),
                1 => mate.comment.push('\0'),
                2 => mate.seq.replace_range(..1, "\0"),
                _ => mate.quals.replace_range(..1, "\0"),
            }
            assert!(db
                .try_classify(&malformed, &opts)
                .unwrap_err()
                .to_string()
                .contains("NUL"));
        }
        let mut mismatch = pair.clone();
        mismatch[1].header = "other/2".into();
        assert!(db.try_classify(&mismatch, &opts).is_err());

        for inputs in [&pair[..1], &mismatch[..]] {
            assert!(try_classify_sequences_in_memory(
                inputs,
                &db.hash,
                &db.taxonomy,
                &db.idx_opts,
                &opts
            )
            .is_err());
        }
        let idx = &db.idx_opts;
        let mut matching = MinimizerScanner::new(
            idx.k as isize,
            idx.l as isize,
            idx.spaced_seed_mask,
            idx.dna_db,
            idx.toggle_mask,
            idx.revcom_version,
        );
        let mut other = MinimizerScanner::new(5, 3, 0, true, 0, 1);
        for (scanner, options) in [
            (&mut other, &opts),
            (&mut matching, &ClassifyOptions::default()),
        ] {
            assert!(try_classify_sequence(
                &pair[0],
                Some(&pair[1]),
                &db.hash,
                &db.taxonomy,
                &db.idx_opts,
                options,
                scanner,
                &mut Vec::new(),
                &mut HashMap::new(),
                &mut Vec::new(),
                &mut TaxonCounters::new(),
                &mut String::new()
            )
            .is_err());
        }
        assert!(db
            .try_classify(
                &pair,
                &ClassifyOptions {
                    confidence_threshold: f64::NAN,
                    ..opts.clone()
                }
            )
            .is_err());

        db.idx_opts.dna_db = false;
        db.idx_opts.k = 10;
        db.idx_opts.l = 5;
        let result = db.classify_one(&pair[0], &ClassifyOptions::default());
        assert_eq!(result.kraken_line.matches("-:-").count(), 5);
        let short = Sequence {
            header: "short".into(),
            seq: "ACGTAC".into(),
            ..Default::default()
        };
        let result = db.classify_one(&short, &ClassifyOptions::default());
        assert_eq!(result.kraken_line, "U\tshort\t0\t6\t-:- -:- -:- -:- -:-\n");
    }

    #[test]
    fn missing_options_propagates_io_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("missing.k2d");
        let result = run_classify(
            &[],
            "",
            "",
            path.to_str().unwrap(),
            &ClassifyOptions::default(),
            None,
            None,
            None,
            None,
        );
        assert_eq!(result.err().unwrap().kind(), io::ErrorKind::NotFound);
    }

    #[test]
    fn test_tokenize_string() {
        let mut argv = Vec::new();
        tokenize_string(&mut argv, "classify -H db/hash.k2d -q reads.fq");
        assert_eq!(
            argv,
            vec!["classify", "-H", "db/hash.k2d", "-q", "reads.fq"]
        );
    }

    #[test]
    fn standalone_getopt_syntax_and_required_arguments() {
        let parse = |tail: &[&str]| {
            let mut opts = Options::default();
            let args = ["classify", "-Hhash", "-ttax", "-oopts"]
                .iter()
                .chain(tail)
                .map(|s| s.to_string())
                .collect::<Vec<_>>();
            parse_command_line(&args, &mut opts).map(|()| opts)
        };
        let opts = parse(&["-qMp2", "-T0.25", "-R", "out", "--", "-reads.fa", "-"]).unwrap();
        assert_eq!(opts.index_filename, "hash");
        assert!(opts.quick_mode && opts.use_memory_mapping);
        assert_eq!(opts.num_threads, 2);
        assert_eq!(opts.confidence_threshold, 0.25);
        assert_eq!(opts.filenames, ["-reads.fa", "-"]);
        assert!(parse(&[&format!("-p{}", rayon::max_num_threads() + 1)]).is_err());
        for flag in [
            "-R", "-Q", "-C", "-U", "-O", "-g", "-d", "-p", "-T", "-Q256", "-gabc",
        ] {
            assert!(parse(&[flag]).is_err(), "{flag}");
        }
    }

    /// `parse_command_line` populates flags and positional inputs as expected.
    #[test]
    fn test_parse_command_line() {
        let args = vec![
            "classify".to_string(),
            "-H".to_string(),
            "hash".to_string(),
            "-t".to_string(),
            "taxo".to_string(),
            "-o".to_string(),
            "opts".to_string(),
            "-P".to_string(),
            "-C".to_string(),
            "classified#.fq".to_string(),
            "-R".to_string(),
            "report.txt".to_string(),
            "reads_1.fq".to_string(),
            "reads_2.fq".to_string(),
        ];
        let mut opts = Options::default();
        parse_command_line(&args, &mut opts).unwrap();
        assert_eq!(opts.index_filename, "hash");
        assert!(opts.paired_end_processing);
        assert_eq!(opts.classified_output_filename, "classified#.fq");
        assert_eq!(opts.report_filename, "report.txt");
        assert_eq!(opts.filenames, vec!["reads_1.fq", "reads_2.fq"]);
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn flush_failure_is_reported_before_opening_next_input() {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("first.fa");
        fs::write(&first, ">read\nACGT\n").unwrap();
        let files = [
            first.display().to_string(),
            dir.path().join("missing.fa").display().to_string(),
        ];
        let db = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference");
        for (calls, unclassified) in [(Some("/dev/full"), None), (None, Some("/dev/full"))] {
            let result = run_classify(
                &files,
                &format!("{db}/hash.k2d"),
                &format!("{db}/taxo.k2d"),
                &format!("{db}/opts.k2d"),
                &ClassifyOptions::default(),
                calls,
                None,
                unclassified,
                None,
            );
            assert_eq!(result.err().unwrap().raw_os_error(), Some(libc::ENOSPC));
        }
    }

    /// `initialize_outputs` expands `#` templates for paired-end runs and
    /// opens every requested stream.
    #[test]
    fn test_initialize_outputs() {
        let dir =
            std::env::temp_dir().join(format!("kraken2_classify_outputs_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();

        let opts = Options {
            paired_end_processing: true,
            classified_output_filename: dir.join("classified#.fq").display().to_string(),
            unclassified_output_filename: dir.join("unclassified#.fq").display().to_string(),
            kraken_output_filename: dir.join("kraken.out").display().to_string(),
            ..Default::default()
        };

        let mut outputs = OutputHandles {
            paired: opts.paired_end_processing,
            classified_filename: Some(&opts.classified_output_filename),
            unclassified_filename: Some(&opts.unclassified_output_filename),
            kraken_filename: Some(&opts.kraken_output_filename),
            ..Default::default()
        };
        outputs.initialize_outputs().unwrap();
        assert!(outputs.initialized);
        assert!(outputs.classified.0.is_some());
        assert!(outputs.classified.1.is_some());
        assert!(outputs.unclassified.0.is_some());
        assert!(outputs.unclassified.1.is_some());
        assert!(outputs.kraken.is_some());
        outputs.finish().unwrap();

        let _ = fs::remove_dir_all(&dir);
    }

    /// `report_stats` formats sequence and base-pair counts with the same
    /// precision/spacing as the C++ implementation.
    #[test]
    fn test_report_stats() {
        let stats = ClassificationStats {
            total_sequences: 10,
            total_bases: 2_000_000,
            total_classified: 7,
            total_unclassified: 3,
        };
        let text = report_stats(Duration::from_secs(1), Duration::from_secs(3), &stats);
        assert!(text.contains("10 sequences"));
        assert!(text.contains("2.00 Mbp"));
        assert!(text.contains("7 sequences classified"));
        assert!(text.contains("3 sequences unclassified"));
    }

    /// Smoke-test `load_index` against the on-disk reference database when
    /// available.
    #[test]
    fn test_load_index() {
        let data_dir = std::path::PathBuf::from(test_data_dir());
        if !data_dir.exists() {
            return;
        }
        let mut opts = Options {
            index_filename: data_dir.join("hash.k2d").display().to_string(),
            taxonomy_filename: data_dir.join("taxo.k2d").display().to_string(),
            options_filename: data_dir.join("opts.k2d").display().to_string(),
            ..Default::default()
        };
        let (idx_opts, taxonomy, hash) = load_index(&mut opts, &mut io::stderr()).unwrap();
        assert_eq!(idx_opts.k, 35);
        assert!(taxonomy.node_count() > 0);
        assert!(hash.capacity() > 0);
    }

    /// Single-thread and multi-thread paired-end runs must produce byte-
    /// identical Kraken output and identical aggregate statistics. Guards
    /// against ordering regressions in the priority-queue output path.
    #[test]
    fn test_paired_multithread_matches_single_thread_stats_and_output() {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let ref_dir = root.join("tests/reference");
        if !ref_dir.exists() {
            return;
        }

        let mut taxonomy =
            Taxonomy::from_file(ref_dir.join("taxo.k2d").to_str().unwrap(), false).unwrap();
        taxonomy.generate_external_to_internal_id_map();
        let hash =
            CompactHashTable::from_file(ref_dir.join("hash.k2d").to_str().unwrap(), false).unwrap();
        let idx_opts =
            IndexOptions::read_from_file(ref_dir.join("opts.k2d").to_str().unwrap()).unwrap();

        let dir = tempfile::tempdir().unwrap();
        let r1 = dir.path().join("reads_1.fq");
        let r2 = dir.path().join("reads_2.fq");
        fs::write(
            &r1,
            "@r1/1\nAAAA\n+\nIIII\n@r2/1\nTTTT\n+\nIIII\n@r3/1\nCCCC\n+\nIIII\n@r4/1\nGGGG\n+\nIIII\n",
        )
        .unwrap();
        fs::write(
            &r2,
            "@r1/2\nAAAA\n+\nIIII\n@r2/2\nTTTT\n+\nIIII\n@r3/2\nCCCC\n+\nIIII\n@r4/2\nGGGG\n+\nIIII\n",
        )
        .unwrap();

        let common = ClassifyOptions {
            paired_end_processing: true,
            check_pair_order: true,
            ..Default::default()
        };

        let out1 = dir.path().join("single.out");
        let stats_single = classify_with_index_data(
            &[],
            &[
                r1.to_str().unwrap().to_string(),
                r2.to_str().unwrap().to_string(),
            ],
            false,
            None,
            &hash,
            &taxonomy,
            &idx_opts,
            &ClassifyOptions {
                num_threads: 1,
                ..common.clone()
            },
            Some(out1.to_str().unwrap()),
            None,
            None,
            None,
        )
        .unwrap();

        let out4 = dir.path().join("multi.out");
        let stats_multi = classify_with_index_data(
            &[],
            &[
                r1.to_str().unwrap().to_string(),
                r2.to_str().unwrap().to_string(),
            ],
            false,
            None,
            &hash,
            &taxonomy,
            &idx_opts,
            &ClassifyOptions {
                num_threads: 4,
                ..common.clone()
            },
            Some(out4.to_str().unwrap()),
            None,
            None,
            None,
        )
        .unwrap();

        assert_eq!(stats_single.total_sequences, 4);
        assert_eq!(stats_single.total_sequences, stats_multi.total_sequences);
        assert_eq!(stats_single.total_bases, stats_multi.total_bases);
        assert_eq!(stats_single.total_classified, stats_multi.total_classified);
        assert_eq!(
            stats_single.total_unclassified,
            stats_multi.total_unclassified
        );
        assert_eq!(
            fs::read_to_string(&out1).unwrap(),
            fs::read_to_string(out4).unwrap()
        );

        fs::write(&r2, "@different/2\nAAAA\n+\nIIII\n").unwrap();
        for num_threads in [1, 4] {
            let result = classify_with_index_data(
                &[],
                &[
                    r1.to_str().unwrap().to_string(),
                    r2.to_str().unwrap().to_string(),
                ],
                false,
                None,
                &hash,
                &taxonomy,
                &idx_opts,
                &ClassifyOptions {
                    num_threads,
                    ..common.clone()
                },
                Some(out1.to_str().unwrap()),
                None,
                None,
                None,
            );
            assert!(matches!(result, Err(error) if error.kind() == io::ErrorKind::InvalidData));
        }
    }

    #[test]
    fn test_resolve_tree_matches_exhaustive_scoring() {
        let path =
            std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference/taxo.k2d");
        if !path.is_file() {
            return;
        }
        let taxonomy = Taxonomy::from_file(path.to_str().unwrap(), false).unwrap();
        let node_count = taxonomy.node_count() as u64;

        for seed in 0..64 {
            for hits in 0..8 {
                let counts: HashMap<_, _> = (0..hits)
                    .map(|hit| {
                        let taxon = (seed * 7 + hit * 13) % node_count;
                        (taxon, (seed + hit * 3) as u32 % 11 + 1)
                    })
                    .collect();
                for confidence in [0.0, 0.1, 0.5, 0.8, 1.0] {
                    let mut candidate = 0;
                    let mut best = 0;
                    for &taxon in counts.keys() {
                        let path_score: u32 = counts
                            .iter()
                            .filter(|&(&hit, _)| taxonomy.is_a_ancestor_of_b(hit, taxon))
                            .map(|(_, &count)| count)
                            .sum();
                        if path_score > best {
                            best = path_score;
                            candidate = taxon;
                        } else if path_score == best {
                            candidate = taxonomy.lowest_common_ancestor(candidate, taxon);
                        }
                    }
                    let needed = f64::ceil(40.0 * confidence) as u32;
                    if counts.get(&candidate).copied().unwrap_or(0) < needed {
                        while candidate != 0 {
                            let support: u32 = counts
                                .iter()
                                .filter(|&(&hit, _)| taxonomy.is_a_ancestor_of_b(candidate, hit))
                                .map(|(_, &count)| count)
                                .sum();
                            if support >= needed {
                                break;
                            }
                            candidate = taxonomy.node(candidate).parent_id;
                        }
                    }
                    assert_eq!(resolve_tree(&counts, &taxonomy, 40, confidence), candidate);
                }
            }
        }
    }

    #[test]
    fn library_report_path_defaults_to_options_and_protects_inputs() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference");
        let dir = tempfile::tempdir().unwrap();
        let path = |name: &str| dir.path().join(name).to_str().unwrap().to_string();
        let input = path("reads.fa");
        fs::write(&input, ">read\nACGT\n").unwrap();
        let mut opts = ClassifyOptions {
            report_filename: path("default"),
            ..Default::default()
        };
        let run = |options: &ClassifyOptions, report: Option<&str>| {
            run_classify(
                std::slice::from_ref(&input),
                root.join("hash.k2d").to_str().unwrap(),
                root.join("taxo.k2d").to_str().unwrap(),
                root.join("opts.k2d").to_str().unwrap(),
                options,
                None,
                None,
                None,
                report,
            )
        };
        run(&opts, None).unwrap();
        let default = fs::read_to_string(path("default")).unwrap();
        assert!(default.contains("unclassified"));
        opts.report_filename = input.clone();
        assert!(run(&opts, None).is_err());
        run(&opts, Some(&path("explicit"))).unwrap();
        assert_eq!(fs::read_to_string(path("explicit")).unwrap(), default);
        assert_eq!(fs::read_to_string(input).unwrap(), ">read\nACGT\n");
    }

    /// Quick mode counts the hit that triggers its early exit.
    #[test]
    fn test_quick_mode_still_resolves_tree_like_cpp() {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let ref_dir = root.join("tests/reference");
        let input = root.join("kraken2/data/COVID_19.fa");
        if !ref_dir.exists() || !input.exists() {
            return;
        }

        let out = tempfile::NamedTempFile::new().unwrap();
        let opts = ClassifyOptions {
            quick_mode: true,
            minimum_hit_groups: 0,
            ..Default::default()
        };

        let stats = run_classify(
            &[input.to_str().unwrap().to_string()],
            ref_dir.join("hash.k2d").to_str().unwrap(),
            ref_dir.join("taxo.k2d").to_str().unwrap(),
            ref_dir.join("opts.k2d").to_str().unwrap(),
            &opts,
            Some(out.path().to_str().unwrap()),
            None,
            None,
            None,
        )
        .unwrap();

        assert_eq!(stats.total_sequences, 1);
        assert_eq!(stats.total_classified, 1);
        let text = fs::read_to_string(out.path()).unwrap();
        assert!(text.starts_with("C\tkraken:taxid|2697049|NC_045512.2\t2697049\t"));
        assert!(text.ends_with("\t2697049:Q\n"));
    }

    /// In paired-end mode with a `#`-templated classified-output filename,
    /// both `_1` and `_2` FASTA files must be written and tagged with the
    /// original read identifier.
    #[test]
    fn test_paired_classified_output_writes_both_mates() {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"));
        let ref_dir = root.join("tests/reference");
        let input = root.join("kraken2/data/COVID_19.fa");
        if !ref_dir.exists() || !input.exists() {
            return;
        }

        let dir = tempfile::tempdir().unwrap();
        let output_pattern = dir.path().join("classified#.fa");
        let opts = ClassifyOptions {
            paired_end_processing: true,
            ..Default::default()
        };

        let stats = run_classify(
            &[
                input.to_str().unwrap().to_string(),
                input.to_str().unwrap().to_string(),
            ],
            ref_dir.join("hash.k2d").to_str().unwrap(),
            ref_dir.join("taxo.k2d").to_str().unwrap(),
            ref_dir.join("opts.k2d").to_str().unwrap(),
            &opts,
            None,
            Some(output_pattern.to_str().unwrap()),
            None,
            None,
        )
        .unwrap();

        assert_eq!(stats.total_sequences, 1);
        assert_eq!(stats.total_classified, 1);
        assert!(!output_pattern.exists());
        let mate1 = fs::read_to_string(dir.path().join("classified_1.fa")).unwrap();
        let mate2 = fs::read_to_string(dir.path().join("classified_2.fa")).unwrap();
        let source = fs::read_to_string(input).unwrap();
        let header = source.lines().next();
        assert_eq!(mate1.lines().next(), header);
        assert_eq!(mate2.lines().next(), header);
        assert!(mate1.contains("ATTAAAGGTTTATACCTTCCCAGGTAACAAACCAACCAACTTTCGATCTCTTGTAGATCT"));
        assert!(mate2.contains("ATTAAAGGTTTATACCTTCCCAGGTAACAAACCAACCAACTTTCGATCTCTTGTAGATCT"));
    }
}

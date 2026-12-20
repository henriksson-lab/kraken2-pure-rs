use std::path::PathBuf;

use super::*;
use crate::taxonomy::NCBITaxonomy;

struct Partition {
    options: IndexOptions,
    hash: CompactHashTable,
    taxon_ids: Vec<TaxId>,
}

#[derive(Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub(crate) enum MergePolicy {
    ResolveLca,
    FirstClassified,
    LastClassified,
}

struct MultiIndex {
    taxonomy: Taxonomy,
    partitions: Vec<Partition>,
}

fn invalid_input(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

fn taxonomy_dir(path: &std::path::Path) -> PathBuf {
    let dir = path.join("taxonomy");
    if dir.is_dir() {
        dir
    } else {
        path.to_owned()
    }
}

fn merge_taxonomy(paths: &[PathBuf]) -> io::Result<Taxonomy> {
    if paths.is_empty() {
        return Err(invalid_input("no databases supplied"));
    }
    let mut source = NCBITaxonomy::for_merge();
    let mut maps = Vec::new();
    for path in paths {
        let dumps = taxonomy_dir(path);
        let nodes = dumps.join("nodes.dmp");
        let names = dumps.join("names.dmp");
        let map = path.join("seqid2taxid.map");
        if !map.try_exists()? && nodes.try_exists()? == names.try_exists()? {
            let index = Taxonomy::from_file(&path.join("taxo.k2d").to_string_lossy(), false)?;
            source.extend_index(&index)?;
        } else {
            if !names.is_file() {
                return Err(invalid_input(format!("missing {}", names.display())));
            }
            source.extend_dump(&nodes.to_string_lossy(), &names.to_string_lossy())?;
            maps.push(map);
        }
    }
    for map in maps {
        let taxa = crate::build_db::read_id_to_taxon_map(&map.to_string_lossy())
            .map_err(|error| io::Error::new(error.kind(), format!("{}: {error}", map.display())))?;
        for &taxon in taxa.values() {
            source.mark_node(taxon);
        }
    }
    let mut taxonomy = source.to_kraken_taxonomy()?;
    taxonomy.generate_external_to_internal_id_map();

    Ok(taxonomy)
}

fn partition_taxon_ids(
    path: &std::path::Path,
    taxonomy: &Taxonomy,
    mapped: bool,
) -> io::Result<Vec<TaxId>> {
    let part_taxonomy = Taxonomy::from_file(&path.join("taxo.k2d").to_string_lossy(), mapped)?;
    let taxon_ids: Vec<_> = part_taxonomy
        .nodes()
        .iter()
        .map(|node| taxonomy.get_internal_id(node.external_id))
        .collect();
    for (node, &merged) in part_taxonomy
        .nodes()
        .iter()
        .skip(1)
        .zip(taxon_ids.iter().skip(1))
    {
        if merged == 0 || taxon_ids[node.parent_id as usize] != taxonomy.node(merged).parent_id {
            return Err(invalid_input(format!(
                "{} has an incompatible taxonomy at taxid {}",
                path.display(),
                node.external_id
            )));
        }
    }
    Ok(taxon_ids)
}

impl MultiIndex {
    fn open(paths: &[PathBuf], mapped: bool) -> io::Result<Self> {
        let taxonomy = merge_taxonomy(paths)?;

        let mut partitions = Vec::with_capacity(paths.len());
        for path in paths {
            let taxon_ids = partition_taxon_ids(path, &taxonomy, mapped)?;
            let options = read_classifier_options(&path.join("opts.k2d").to_string_lossy())?;
            // All partitions are searched together. Map the tables so their
            // combined size does not dictate the process's heap allocation.
            let hash = CompactHashTable::from_file(&path.join("hash.k2d").to_string_lossy(), true)?;
            hash.validate_taxonomy_size(taxon_ids.len())?;
            partitions.push(Partition {
                options,
                hash,
                taxon_ids,
            });
        }
        let options = &partitions[0].options;
        if partitions
            .iter()
            .any(|part| part.options.k != options.k || part.options.dna_db != options.dna_db)
        {
            return Err(invalid_input(
                "database partitions must have matching k-mer length and sequence type",
            ));
        }
        Ok(Self {
            taxonomy,
            partitions,
        })
    }
}

struct Workspace {
    scanners: Vec<MinimizerScanner>,
    part_hits: Vec<HitRun>,
    combined_hits: Vec<HitRun>,
    merged_hits: Vec<HitRun>,
    counts: HashMap<TaxId, u32>,
    frames: Vec<String>,
}

impl Workspace {
    fn new(index: &MultiIndex) -> Self {
        let scanners = index
            .partitions
            .iter()
            .map(|part| {
                let opts = &part.options;
                MinimizerScanner::new(
                    opts.k as isize,
                    opts.l as isize,
                    opts.spaced_seed_mask,
                    opts.dna_db,
                    opts.toggle_mask,
                    opts.revcom_version,
                )
            })
            .collect();
        Self {
            scanners,
            part_hits: Vec::new(),
            combined_hits: Vec::new(),
            merged_hits: Vec::new(),
            counts: HashMap::new(),
            frames: Vec::new(),
        }
    }

    fn classify(
        &mut self,
        mut first: Sequence,
        mut second: Option<Sequence>,
        index: &MultiIndex,
        options: &ClassifyOptions,
        policy: MergePolicy,
        emit_kraken_output: bool,
    ) -> io::Result<MultiOutput> {
        if let Some(second) = &second {
            if options.check_pair_order {
                check_mates(&first, second)?;
            }
        }
        if options.minimum_quality_score > 0 {
            mask_low_quality_bases(&mut first, options.minimum_quality_score);
            if let Some(second) = &mut second {
                mask_low_quality_bases(second, options.minimum_quality_score);
            }
        }

        let mut counters = TaxonCounters::new();
        let mut called = false;
        let mut selected = 0;
        self.combined_hits.clear();
        let final_partition = index.partitions.len() - 1;
        // The upstream wrapper merges the last two indices first, then folds
        // earlier indices in reverse order. A successful intermediate call
        // consumes its unique-minimizer tags.
        for (step, (partition, scanner)) in index
            .partitions
            .iter()
            .zip(&mut self.scanners)
            .rev()
            .enumerate()
        {
            let mut part_counters = TaxonCounters::new();
            self.part_hits.clear();
            let (total, groups) = scan_fragment(
                &first,
                second.as_ref(),
                &partition.hash,
                partition.taxon_ids.len(),
                &partition.options,
                options,
                scanner,
                &mut self.counts,
                &mut self.frames,
                &mut part_counters,
                true,
                |taxon| push_hit_run(&mut self.part_hits, HitRun { taxon, count: 1 }),
            )?;
            if options.report_kmer_data {
                for (id, counter) in part_counters {
                    counters
                        .entry(partition.taxon_ids[id as usize])
                        .or_default()
                        .kmers
                        .merge(&counter.kmers);
                }
            }

            self.counts.clear();
            for hit in &mut self.part_hits {
                if hit.taxon < AMBIGUOUS_SPAN_TAXON {
                    let taxon = hit.taxon & !UNIQUE_MINIMIZER;
                    let mapped = *partition.taxon_ids.get(taxon as usize).ok_or_else(|| {
                        invalid_input("hash table contains a taxon absent from its taxonomy")
                    })?;
                    hit.taxon = mapped | (hit.taxon & UNIQUE_MINIMIZER);
                    if mapped != 0 {
                        *self.counts.entry(mapped).or_insert(0) += hit.count;
                    }
                }
            }
            let part_call = if groups < options.minimum_hit_groups {
                0
            } else {
                let threshold = if policy == MergePolicy::ResolveLca {
                    0.0
                } else {
                    options.confidence_threshold
                };
                resolve_tree(&self.counts, &index.taxonomy, total, threshold)
            };
            let part_called = part_call != 0;
            // Traversal runs from the last database to the first. Preserve the
            // merged hit list even when the policy selects an individual call.
            if part_called && (policy == MergePolicy::FirstClassified || selected == 0) {
                selected = part_call;
            }
            if part_called {
                clear_tags(&mut self.part_hits);
            }

            if step == 0 {
                std::mem::swap(&mut self.combined_hits, &mut self.part_hits);
                called = part_called;
                continue;
            }

            let final_pass = step == final_partition;
            let confidence = if final_pass {
                options.confidence_threshold
            } else {
                0.0
            };
            let call = resolve_merged_hits(
                &self.combined_hits,
                &self.part_hits,
                &mut self.merged_hits,
                &index.taxonomy,
                &mut self.counts,
                called || part_called,
                options.minimum_hit_groups,
                confidence,
                final_pass,
            )?;
            let call = if final_pass && policy != MergePolicy::ResolveLca {
                selected
            } else {
                call
            };
            called = call != 0;
            std::mem::swap(&mut self.combined_hits, &mut self.merged_hits);

            if final_pass {
                if !options.report_filename.is_empty() {
                    if options.report_kmer_data {
                        for (&id, &count) in &self.counts {
                            counters.entry(id).or_default().n_kmers = count as u64;
                        }
                    }
                    if called {
                        counters.entry(call).or_default().increment_read_count();
                    }
                }
                let mut line = String::new();
                if emit_kraken_output {
                    format_classification_header(
                        &first,
                        second.as_ref(),
                        &index.taxonomy,
                        options,
                        call,
                        &mut line,
                    );
                    append_hit_runs(&mut line, &self.combined_hits, &index.taxonomy);
                    line.push('\n');
                }
                return Ok(MultiOutput {
                    call,
                    line,
                    first,
                    second,
                    counters,
                });
            }
        }
        Err(invalid_input(
            "at least two databases are required for a classification merge",
        ))
    }
}

fn clear_tags(hits: &mut [HitRun]) {
    for hit in hits {
        if hit.taxon < AMBIGUOUS_SPAN_TAXON {
            hit.taxon &= !UNIQUE_MINIMIZER;
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn resolve_merged_hits(
    combined: &[HitRun],
    partition: &[HitRun],
    merged: &mut Vec<HitRun>,
    taxonomy: &Taxonomy,
    counts: &mut HashMap<TaxId, u32>,
    previous_call: bool,
    minimum_hit_groups: i64,
    confidence: f64,
    final_pass: bool,
) -> io::Result<TaxId> {
    let (groups, total) = merge_runs(combined, partition, taxonomy, merged, counts)?;
    let call = if !previous_call && groups < minimum_hit_groups {
        0
    } else {
        resolve_tree(counts, taxonomy, total, confidence)
    };
    if call != 0 || final_pass {
        clear_tags(merged);
    }
    Ok(call)
}

struct MultiOutput {
    call: TaxId,
    line: String,
    first: Sequence,
    second: Option<Sequence>,
    counters: TaxonCounters,
}

pub(crate) fn classify_multi(
    args: &[String],
    paths: &[PathBuf],
    policy: MergePolicy,
    log: &mut dyn Write,
) -> io::Result<()> {
    let mut opts = Options::default();
    parse_command_line(args, &mut opts)?;
    if opts.quick_mode || opts.daemon_mode {
        return Err(invalid_input(
            "--quick and --daemon require a single database",
        ));
    }
    let started = Instant::now();
    let index = MultiIndex::open(paths, opts.use_memory_mapping)?;
    let options = ClassifyOptions {
        confidence_threshold: opts.confidence_threshold,
        minimum_quality_score: opts.minimum_quality_score,
        minimum_hit_groups: opts.minimum_hit_groups,
        paired_end_processing: opts.paired_end_processing,
        single_file_pairs: opts.single_file_pairs,
        check_pair_order: opts.check_pair_order,
        use_translated_search: !index.partitions[0].options.dna_db,
        print_scientific_name: opts.print_scientific_name,
        report_filename: opts.report_filename,
        report_kmer_data: opts.report_kmer_data,
        report_zero_counts: opts.report_zero_counts,
        mpa_style_report: opts.mpa_style_report,
        ..Default::default()
    };

    let mut outputs = OutputHandles {
        kraken_filename: match opts.kraken_output_filename.as_str() {
            "" => Some(KRAKEN_OUTPUT_STDOUT),
            "-" => None,
            filename => Some(filename),
        },
        classified_filename: (!opts.classified_output_filename.is_empty())
            .then_some(opts.classified_output_filename.as_str()),
        unclassified_filename: (!opts.unclassified_output_filename.is_empty())
            .then_some(opts.unclassified_output_filename.as_str()),
        paired: options.paired_end_processing,
        ..Default::default()
    };
    let mut protected = crate::dump_table::database_files(paths)?;
    protected.extend_from_slice(&opts.filenames);
    outputs.validate_paths(
        &protected,
        (!options.report_filename.is_empty()).then_some(options.report_filename.as_str()),
        None,
    )?;
    let emit_kraken_output = outputs.kraken_filename.is_some();
    let mut stats = ClassificationStats::default();
    let mut counters = TaxonCounters::new();
    let separated = options.paired_end_processing && !options.single_file_pairs;
    let group_size = if separated { 2 } else { 1 };
    for files in opts.filenames.chunks(group_size) {
        let filename = files[0].as_str();
        let reader = FragmentReader::open(
            (filename != "-").then_some(filename),
            files.get(1).map(String::as_str),
            options.single_file_pairs,
        )?;
        let result = process_fragment_batches(
            reader,
            opts.num_threads,
            || Workspace::new(&index),
            |workspace, (first, second)| {
                workspace.classify(first, second, &index, &options, policy, emit_kraken_output)
            },
            |result| {
                let MultiOutput {
                    call,
                    line,
                    first,
                    second,
                    counters: local,
                } = result;
                outputs.process_output(call, &line, &first, second.as_ref(), &mut stats)?;
                for (taxon, counter) in local {
                    counters.entry(taxon).or_default().merge(&counter);
                }
                Ok(())
            },
        );
        outputs.flush_reads()?;
        result?;
    }
    outputs.finish_classification(&options, &index.taxonomy, &counters, &stats)?;
    write!(
        log,
        "{}",
        report_stats(Duration::ZERO, started.elapsed(), &stats)
    )?;
    Ok(())
}

struct ClassificationRecord<'a> {
    classified: bool,
    name: &'a str,
    length: &'a str,
    hits: Vec<HitRun>,
}

// A taxid in the merged taxonomy may be absent from the database that
// produced this file. Keep one bit per merged node per partition.
struct PartitionTaxa(Vec<u64>);

impl PartitionTaxa {
    fn new(taxonomy: &Taxonomy, ids: impl IntoIterator<Item = TaxId>) -> Self {
        let mut words = vec![0; taxonomy.node_count().div_ceil(64)];
        for id in ids {
            words[id as usize / 64] |= 1u64 << (id % 64);
        }
        Self(words)
    }

    fn resolve(&self, taxonomy: &Taxonomy, external: TaxId) -> io::Result<TaxId> {
        if external == 0 {
            return Ok(0);
        }
        let id = taxonomy.get_internal_id(external);
        if id == 0 || self.0[id as usize / 64] & (1u64 << (id % 64)) == 0 {
            return Err(invalid_input(format!(
                "taxid {external} is absent from the corresponding database partition"
            )));
        }
        Ok(id)
    }
}

fn read_record<'a>(
    line: &'a str,
    taxonomy: &Taxonomy,
    partition: &PartitionTaxa,
) -> io::Result<ClassificationRecord<'a>> {
    let bad_line = || invalid_input("invalid Kraken classification record");
    let mut fields = line.trim_end_matches(['\r', '\n']).splitn(5, '\t');
    let classified = match fields.next() {
        Some("C") => true,
        Some("U") => false,
        _ => return Err(bad_line()),
    };
    let name = fields
        .next()
        .filter(|s| valid_read_id(s))
        .ok_or_else(bad_line)?;
    let call = fields.next().ok_or_else(bad_line)?;
    let call = call
        .strip_suffix(')')
        .and_then(|s| s.rsplit_once(" (taxid "))
        .map_or(call, |(_, id)| id);
    let id = call.parse::<TaxId>().map_err(|_| bad_line())?;
    let call = partition.resolve(taxonomy, id)?;
    if classified != (id != 0) {
        return Err(bad_line());
    }
    let length = fields.next().ok_or_else(bad_line)?;
    let mut lengths = length.split('|');
    let mut bases = lengths
        .next()
        .ok_or_else(bad_line)?
        .parse::<u64>()
        .map_err(|_| bad_line())?;
    let mut remaining = bases;
    let mut frame = 0;
    let mut mate_seen = false;
    let mut hits = Vec::new();
    let mut positions = 0u32;
    let list = fields
        .next()
        .filter(|s| !s.trim().is_empty())
        .ok_or_else(bad_line)?;
    for token in list.split_whitespace() {
        let run = match token {
            "|:|" => {
                if mate_seen {
                    return Err(bad_line());
                }
                mate_seen = true;
                bases = lengths
                    .next()
                    .ok_or_else(bad_line)?
                    .parse::<u64>()
                    .map_err(|_| bad_line())?;
                remaining = bases;
                frame = 0;
                HitRun {
                    taxon: MATE_PAIR_BORDER_TAXON,
                    count: 1,
                }
            }
            "-:-" => {
                frame += 1;
                if frame > 5 {
                    return Err(bad_line());
                }
                remaining = bases;
                HitRun {
                    taxon: READING_FRAME_BORDER_TAXON,
                    count: 1,
                }
            }
            _ => {
                let (taxon, count) = token.split_once(':').ok_or_else(bad_line)?;
                if count == "Q" {
                    return Err(invalid_input(
                        "cannot merge classifications produced with --quick",
                    ));
                }
                let count = count.parse().map_err(|_| bad_line())?;
                if count == 0 && list.trim() != "0:0" {
                    return Err(bad_line());
                }
                positions = positions.checked_add(count).ok_or_else(|| {
                    invalid_input("too many k-mer positions in one classification record")
                })?;
                remaining = remaining
                    .checked_sub(u64::from(count))
                    .ok_or_else(bad_line)?;
                let taxon = if taxon == "A" {
                    AMBIGUOUS_SPAN_TAXON
                } else {
                    let prefix = taxon.strip_prefix('*');
                    let external = prefix.unwrap_or(taxon).parse().map_err(|_| bad_line())?;
                    let internal = partition.resolve(taxonomy, external)?;
                    if prefix.is_some() && external == 0 {
                        return Err(bad_line());
                    }
                    internal
                        | if prefix.is_some() {
                            UNIQUE_MINIMIZER
                        } else {
                            0
                        }
                };
                HitRun { taxon, count }
            }
        };
        if run.count != 0 {
            hits.push(run);
        }
    }
    // A classified record bypasses the merged hit-group threshold. Its
    // call must have support, including when a tie or confidence walk
    // selected an ancestor with no direct hits.
    if lengths.next().is_some()
        || (classified
            && !hits.iter().any(|hit| {
                hit.taxon < AMBIGUOUS_SPAN_TAXON
                    && taxonomy.is_a_ancestor_of_b(call, hit.taxon & !UNIQUE_MINIMIZER)
            }))
    {
        return Err(bad_line());
    }
    Ok(ClassificationRecord {
        classified,
        name,
        length,
        hits,
    })
}

fn merge_runs(
    first: &[HitRun],
    second: &[HitRun],
    taxonomy: &Taxonomy,
    merged: &mut Vec<HitRun>,
    counts: &mut HashMap<TaxId, u32>,
) -> io::Result<(i64, usize)> {
    let mut left = first.iter().copied();
    let mut right = second.iter().copied();
    let (mut a, mut b) = (left.next(), right.next());
    let mut groups = 0;
    let mut total = 0;
    counts.clear();
    merged.clear();
    while let (Some(mut first), Some(mut second)) = (a, b) {
        let count = first.count.min(second.count);
        let taxon = if first.taxon >= AMBIGUOUS_SPAN_TAXON || second.taxon >= AMBIGUOUS_SPAN_TAXON {
            if first.taxon != second.taxon {
                return Err(invalid_input(
                    "partition hit lists have different sequence boundaries",
                ));
            }
            if first.taxon == AMBIGUOUS_SPAN_TAXON {
                total += count as usize;
            }
            first.taxon
        } else {
            total += count as usize;
            let tag = (first.taxon | second.taxon) & UNIQUE_MINIMIZER;
            let taxon = taxonomy.lowest_common_ancestor(
                first.taxon & !UNIQUE_MINIMIZER,
                second.taxon & !UNIQUE_MINIMIZER,
            );
            if tag != 0 {
                groups += i64::from(count);
            }
            if taxon != 0 {
                *counts.entry(taxon).or_insert(0) += count;
            }
            taxon | tag
        };
        push_hit_run(merged, HitRun { taxon, count });
        first.count -= count;
        second.count -= count;
        a = if first.count == 0 {
            left.next()
        } else {
            Some(first)
        };
        b = if second.count == 0 {
            right.next()
        } else {
            Some(second)
        };
    }
    if a.is_some() || b.is_some() {
        return Err(invalid_input(
            "partition hit lists cover different k-mer positions",
        ));
    }
    Ok((groups, total))
}

pub(crate) struct MergeOptions {
    pub output: Option<String>,
    pub report: Option<String>,
    pub use_names: bool,
    pub report_zeros: bool,
    pub mpa_style: bool,
    pub threads: usize,
}

fn frame_positions(bases: u64, frame: u64, index: &IndexOptions) -> u64 {
    // translate_to_all_frames places the first complete codon at index 2
    // and its reverse complement at index 5.
    let symbols = if index.dna_db {
        bases
    } else {
        bases.saturating_sub((frame + 1) % 3) / 3
    };
    symbols.saturating_sub(index.k as u64 - 1)
}

// RC2 run-length encodes consecutive frame borders but writes a single
// "-:-" without the run length. Restore only borders enclosing empty frames.
// The final position check still verifies all six spans for each mate.
fn restore_frame_borders(record: &mut ClassificationRecord<'_>, index: &IndexOptions) {
    if index.dna_db {
        return;
    }
    let hits = &mut record.hits;
    let mut start = 0;
    for length in record.length.split('|') {
        let Ok(bases) = length.parse::<u64>() else {
            return; // check_positions reports invalid lengths.
        };
        let mut end = start;
        let mut borders = 0;
        while end < hits.len() && hits[end].taxon != MATE_PAIR_BORDER_TAXON {
            borders += usize::from(hits[end].taxon == READING_FRAME_BORDER_TAXON);
            end += 1;
        }
        if borders < 5 {
            let mut frame = 0;
            let mut i = start;
            while i < end {
                let hit = hits[i];
                i += 1;
                if hit.taxon != READING_FRAME_BORDER_TAXON {
                    continue;
                }
                frame += 1;
                while frame < 5 && frame_positions(bases, frame, index) == 0 {
                    hits.insert(i, hit);
                    frame += 1;
                    end += 1;
                    i += 1;
                }
            }
        }
        start = end + 1;
    }
}

// Two identically truncated hit lists pass the pairwise merge checks.
// Verify the merged spans against the original read lengths and index.
fn check_positions(length: &str, hits: &[HitRun], index: &IndexOptions) -> io::Result<()> {
    let bad = || invalid_input("classification positions disagree with read length or database");
    let mut mates = hits.split(|hit| hit.taxon == MATE_PAIR_BORDER_TAXON);
    for length in length.split('|') {
        let bases = length.parse::<u64>().map_err(|_| bad())?;
        let mut frames = mates
            .next()
            .ok_or_else(bad)?
            .split(|hit| hit.taxon == READING_FRAME_BORDER_TAXON);
        for frame in 0..if index.dna_db { 1 } else { 6 } {
            let expected = frame_positions(bases, frame, index);
            let actual: u64 = frames
                .next()
                .ok_or_else(bad)?
                .iter()
                .map(|hit| u64::from(hit.count))
                .sum();
            if actual != expected {
                return Err(bad());
            }
        }
        if frames.next().is_some() {
            return Err(bad());
        }
    }
    if mates.next().is_some() {
        return Err(bad());
    }
    Ok(())
}

fn merge_saved_line(
    lines: &[String],
    index: &IndexOptions,
    taxonomy: &Taxonomy,
    partitions: &[PartitionTaxa],
    use_names: bool,
    merged: &mut Vec<HitRun>,
    counts: &mut HashMap<TaxId, u32>,
) -> io::Result<(TaxId, Vec<u8>)> {
    let mut first = read_record(&lines[0], taxonomy, &partitions[0])?;
    restore_frame_borders(&mut first, index);
    let mut classified = first.classified;
    let mut combined = first.hits;
    let mut call = 0;
    for (step, line) in lines.iter().enumerate().skip(1) {
        let mut next = read_record(line, taxonomy, &partitions[step])?;
        if first.name != next.name || first.length != next.length {
            return Err(invalid_input(format!(
                "classification files disagree at read {:?} and {:?}",
                first.name, next.name
            )));
        }
        restore_frame_borders(&mut next, index);
        call = resolve_merged_hits(
            &combined,
            &next.hits,
            merged,
            taxonomy,
            counts,
            classified || next.classified,
            2,
            0.0,
            step + 1 == lines.len(),
        )?;
        classified = call != 0;
        std::mem::swap(&mut combined, merged);
    }

    check_positions(first.length, &combined, index)?;
    let mut out = Vec::new();
    let external = taxonomy.node(call).external_id;
    let status = if classified { 'C' } else { 'U' };
    write!(&mut out, "{status}\t{}\t", first.name)?;
    if use_names {
        let name = if classified {
            taxonomy.name_at_offset(taxonomy.node(call).name_offset)
        } else {
            "unclassified"
        };
        write!(&mut out, "{name} (taxid {external})")?;
    } else {
        write!(&mut out, "{external}")?;
    }
    write!(&mut out, "\t{}\t", first.length)?;
    let mut line = String::new();
    append_hit_runs(&mut line, &combined, taxonomy);
    writeln!(&mut out, "{line}")?;
    Ok((call, out))
}

// A mismatch in the last record can invalidate the entire merge. Stage
// both files, replay streams first, and publish regular files together.
struct MergeOutput<'a> {
    staged: tempfile::NamedTempFile,
    destination: Option<PathBuf>,
    stream: Option<&'a str>,
}

impl<'a> MergeOutput<'a> {
    fn new(name: Option<&'a str>) -> io::Result<Self> {
        let stream = || -> io::Result<Self> {
            Ok(Self {
                staged: tempfile::NamedTempFile::new()?,
                destination: None,
                stream: name,
            })
        };
        let Some(path) = name else { return stream() };
        if crate::utilities::is_stdout_path(path) {
            return stream();
        }
        if std::fs::metadata(path).is_ok_and(|meta| !meta.is_file() && !meta.is_dir()) {
            return stream();
        }
        let (dest, permissions) = crate::utilities::staged_destination(std::path::Path::new(path))?;
        let parent = dest
            .parent()
            .ok_or_else(|| invalid_input("missing output directory"))?;
        let staged =
            crate::utilities::staged_output(parent, ".kraken-merge-", permissions.is_none())?;
        Ok(Self {
            staged,
            destination: Some(dest),
            stream: None,
        })
    }

    fn publish(outputs: impl IntoIterator<Item = Self>) -> io::Result<()> {
        use std::io::Seek;
        let mut files = Vec::new();
        let mut staged_paths = Vec::new();
        for mut output in outputs {
            if let Some(dest) = output.destination {
                let staged = output.staged.into_temp_path();
                files.push((staged.to_path_buf(), dest));
                staged_paths.push(staged);
            } else {
                output.staged.rewind()?;
                let mut writer: Box<dyn Write> = match output.stream {
                    Some(path) => Box::new(crate::utilities::create_output(path)?),
                    None => Box::new(io::stdout().lock()),
                };
                io::copy(&mut output.staged, &mut writer)?;
                writer.flush()?;
            }
        }
        crate::utilities::publish_paths(&files)
    }
}

// A long read can contain millions of runs per partition. Finish the
// current read across all files before enforcing the payload budget.
fn read_saved_batch(
    readers: &mut [impl io::BufRead],
    mut budget: usize,
) -> io::Result<Vec<Vec<String>>> {
    let mut batch = Vec::new();
    for _ in 0..128 {
        let mut lines = vec![String::new(); readers.len()];
        let mut ended = 0;
        for (reader, line) in readers.iter_mut().zip(&mut lines) {
            let bytes = reader.read_line(line)?;
            budget = budget.saturating_sub(bytes);
            ended += usize::from(bytes == 0);
        }
        if ended == readers.len() {
            break;
        }
        if ended != 0 {
            return Err(invalid_input(
                "classification files have different numbers of reads",
            ));
        }
        batch.push(lines);
        if budget == 0 {
            break;
        }
    }
    Ok(batch)
}

#[test]
fn saved_batch_bounds_payload_without_splitting_a_read() {
    let mut readers = [&b"a\nb\nc\n"[..], &b"1234\n5\n"[..]];
    let first = read_saved_batch(&mut readers, 5).unwrap();
    assert_eq!(first, [["a\n", "1234\n"]]);
    let second = read_saved_batch(&mut readers, 4).unwrap();
    assert_eq!(second, [["b\n", "5\n"]]);
    assert!(read_saved_batch(&mut readers, 4).is_err());
}

pub(crate) fn merge_classifications(
    databases: &[PathBuf],
    filenames: &[String],
    options: &MergeOptions,
    log: &mut dyn Write,
) -> io::Result<()> {
    if !(1..=rayon::max_num_threads()).contains(&options.threads) {
        return Err(invalid_input(
            "merging requires a thread count within Rayon limits",
        ));
    }
    if filenames.len() < 2 || filenames.len() != databases.len() {
        return Err(invalid_input(
            "provide one classification file for each of at least two databases",
        ));
    }
    let targets = std::iter::once(
        options
            .output
            .as_deref()
            .filter(|&p| p != "-")
            .unwrap_or(KRAKEN_OUTPUT_STDOUT),
    )
    .chain(options.report.as_deref())
    .collect::<Vec<_>>();
    let mut protected = crate::dump_table::database_files(databases)?;
    protected.extend_from_slice(filenames);
    check_database_outputs(&protected, &targets)?;
    let taxonomy = merge_taxonomy(databases)?;
    let mut partitions = Vec::with_capacity(databases.len());
    let mut load_options = |path: &PathBuf| {
        // Stale dumps can silently change LCAs even when all saved hit IDs
        // still exist. Require the same parent relationships as live merging.
        let ids = partition_taxon_ids(path, &taxonomy, false)?;
        partitions.push(PartitionTaxa::new(&taxonomy, ids));
        read_classifier_options(&path.join("opts.k2d").to_string_lossy())
    };
    let index = load_options(&databases[0])?;
    for db in &databases[1..] {
        let other = load_options(db)?;
        if other.k != index.k || other.dna_db != index.dna_db {
            return Err(invalid_input(
                "database partitions must have matching k-mer length and sequence type",
            ));
        }
    }
    // Match the reverse merge order of the saved files.
    partitions.reverse();
    let mut readers = crate::seq::open_saved_inputs(filenames)?;
    readers.reverse();
    use rayon::prelude::*;

    let mut output = MergeOutput::new(options.output.as_deref().filter(|&p| p != "-"))?;
    let mut report = options
        .report
        .as_deref()
        .map(|name| MergeOutput::new(Some(name)))
        .transpose()?;
    let mut out = BufWriter::new(output.staged.as_file_mut());
    let mut counters = TaxonCounters::new();
    let (mut total, mut unclassified) = (0, 0);
    let pool = (options.threads > 1)
        .then(|| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(options.threads)
                .build()
        })
        .transpose()
        .map_err(io::Error::other)?;
    let mut merged = Vec::new();
    let mut counts = HashMap::new();
    loop {
        let batch = read_saved_batch(&mut readers, 3 * 1024 * 1024)?;
        if batch.is_empty() {
            break;
        }
        let write = |result: io::Result<(TaxId, Vec<u8>)>| -> io::Result<()> {
            let (call, line) = result?;
            total += 1;
            if call == 0 {
                unclassified += 1;
            } else {
                counters.entry(call).or_default().increment_read_count();
            }
            out.write_all(&line)
        };
        if let Some(pool) = &pool {
            let results = pool.install(|| {
                batch
                    .par_iter()
                    .map_init(
                        || (Vec::new(), HashMap::new()),
                        |(merged, counts), lines| {
                            merge_saved_line(
                                lines,
                                &index,
                                &taxonomy,
                                &partitions,
                                options.use_names,
                                merged,
                                counts,
                            )
                        },
                    )
                    .collect::<Vec<_>>()
            });
            results.into_iter().try_for_each(write)?;
        } else {
            batch
                .iter()
                .map(|lines| {
                    merge_saved_line(
                        lines,
                        &index,
                        &taxonomy,
                        &partitions,
                        options.use_names,
                        &mut merged,
                        &mut counts,
                    )
                })
                .try_for_each(write)?;
        }
    }
    out.flush()?;
    drop(out);
    if let Some(report) = &mut report {
        let mut writer = BufWriter::new(report.staged.as_file_mut());
        if options.mpa_style {
            reports::write_mpa_style(&mut writer, options.report_zeros, &taxonomy, &counters)?;
        } else {
            reports::write_kraken_style(
                &mut writer,
                options.report_zeros,
                false,
                &taxonomy,
                &counters,
                total,
                unclassified,
            )?;
        }
        writer.flush()?;
    }
    MergeOutput::publish(report.into_iter().chain([output]))?;

    let classified = total - unclassified;
    let percent = |count: u64| count as f64 * 100.0 / total.max(1) as f64;
    writeln!(log, "{total} sequences processed")?;
    writeln!(
        log,
        "  {classified} sequences classified ({:.2}%)",
        percent(classified)
    )?;
    writeln!(
        log,
        "  {unclassified} sequences unclassified ({:.2}%)",
        percent(unclassified)
    )?;
    log.flush()
}

#[test]
fn saved_merge_restores_only_collapsed_empty_frame_borders() {
    let tax = Taxonomy::from_file(
        concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d"),
        false,
    )
    .unwrap();
    let partitions = [PartitionTaxa::new(&tax, []), PartitionTaxa::new(&tax, [])];
    let mut index = IndexOptions::new();
    index.dna_db = false;
    index.k = 2;
    index.l = 2;
    let merge = |length: &str, a: &str, b: &str| {
        let lines = [a, b].map(|hits| format!("U\tread\t0\t{length}\t{hits}\n"));
        merge_saved_line(
            &lines,
            &index,
            &tax,
            &partitions,
            false,
            &mut Vec::new(),
            &mut HashMap::new(),
        )
    };
    for (length, collapsed, expanded) in [
        ("3", "-:-", "-:- -:- -:- -:- -:-"),
        ("6", "-:- 0:1 -:- 0:1", "-:- -:- 0:1 -:- -:- -:- 0:1"),
        (
            "7",
            "0:1 -:- 0:1 -:- 0:1 -:- 0:1",
            "0:1 -:- -:- 0:1 -:- 0:1 -:- -:- 0:1",
        ),
        (
            "6|3",
            "-:- 0:1 -:- 0:1 |:| -:-",
            "-:- -:- 0:1 -:- -:- -:- 0:1 |:| -:- -:- -:- -:- -:-",
        ),
    ] {
        let expected = format!("U\tread\t0\t{length}\t{expanded}\n");
        for (a, b) in [
            (collapsed, expanded),
            (expanded, collapsed),
            (collapsed, collapsed),
        ] {
            assert_eq!(merge(length, a, b).unwrap().1, expected.as_bytes());
        }
    }
    for (length, bad) in [
        ("3", "-:- -:-"),
        ("6", "-:- 0:1 -:-"),
        ("7", "-:- 0:1 -:- 0:1"),
        ("8", "0:1 -:- 0:1 -:- 0:1 -:- 0:1"),
    ] {
        assert!(merge(length, bad, bad).is_err());
    }
}

#[test]
fn saved_record_rejects_excess_positions_before_merging() {
    let taxonomy = Taxonomy::from_file(
        concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d"),
        false,
    )
    .unwrap();
    let mut index = read_classifier_options(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/reference/opts.k2d"
    ))
    .unwrap();
    let partitions = [
        PartitionTaxa::new(&taxonomy, []),
        PartitionTaxa::new(&taxonomy, []),
    ];
    let line = "U\tread\t0\t36\t0:1";
    let lines = [line.to_string(), line.to_string()];
    assert!(merge_saved_line(
        &lines,
        &index,
        &taxonomy,
        &partitions,
        false,
        &mut Vec::new(),
        &mut HashMap::new()
    )
    .is_err());
    index.dna_db = false;
    index.k = 2;
    let frames = read_record(
        "U\tread\t0\t6|3\t-:- -:- 0:1 -:- -:- -:- 0:1 |:| -:- -:- -:- -:- -:-",
        &taxonomy,
        &partitions[0],
    )
    .unwrap();
    check_positions(frames.length, &frames.hits, &index).unwrap();
    assert!(check_positions("7|3", &frames.hits, &index).is_err());
    let line = "U\tread\t0\t4294967296\t0:4294967295 A:1";
    assert!(read_record(line, &taxonomy, &partitions[0]).is_err());
}

#[test]
fn merge_unions_compatible_partition_taxonomies() {
    let dir = tempfile::tempdir().unwrap();
    let mut paths = Vec::new();
    for taxid in [2, 3] {
        let db = dir.path().join(taxid.to_string());
        std::fs::create_dir(&db).unwrap();
        std::fs::write(
            db.join("nodes.dmp"),
            format!("1\t|\t1\t|\tno rank\t|\n{taxid}\t|\t1\t|\tspecies\t|\n"),
        )
        .unwrap();
        std::fs::write(db.join("names.dmp"),format!("1\t|\troot\t|\t\t|\tscientific name\t|\n{taxid}\t|\tname{taxid}\t|\t\t|\tscientific name\t|\n")).unwrap();
        std::fs::write(
            db.join("seqid2taxid.map"),
            format!("read{taxid}\t{taxid}\n"),
        )
        .unwrap();
        paths.push(db);
    }
    for _ in 0..2 {
        let tax = merge_taxonomy(&paths).unwrap();
        for id in [2, 3] {
            let node = tax.node(tax.get_internal_id(id));
            assert_eq!(tax.name_at_offset(node.name_offset), format!("name{id}"));
            assert_eq!(node.parent_id, 1);
        }
        let both = PartitionTaxa::new(&tax, [1, 2, 3].map(|id| tax.get_internal_id(id)));
        for line in [
            "C\tread\t2\t35\t3:1",
            "C\tread\t3\t37\tA:1 *2:1 0:1",
            "U\t\t0\t35\t0:1",
            "C\t   \t2\t35\t2:1",
            "U\tbad id\t0\t35\t0:1",
            "U\tbad\0id\t0\t35\t0:1",
            "U\tbad\rid\t0\t35\t0:1",
        ] {
            assert!(read_record(line, &tax, &both).is_err(), "{line}");
        }
        // The root can be selected by a tie or by walking up from 2.
        for line in [
            "C\tread\t1\t36\t2:1 3:1",
            "C\tread\t1\t37\t2:2 3:1",
            "C\tread\t2\t35\t*2:1",
        ] {
            assert!(read_record(line, &tax, &both).is_ok(), "{line}");
        }
        let partition = PartitionTaxa::new(&tax, [tax.get_internal_id(3)]);
        for wrong in [
            "C\tread\t2\t35\t3:1",
            "C\tread\t3\t35\t2:1",
            "U\tread\t0\t35\t*2:1",
        ] {
            assert!(read_record(wrong, &tax, &partition).is_err());
        }
        assert!(read_record("C\tread\tname3 (taxid 3)\t35\t3:1", &tax, &partition).is_ok());
        assert!(read_record("U\tread\t0\t25\t0:0", &tax, &partition).is_ok());
        assert!(read_record("U\tread\t0\t25|30\t|:|", &tax, &partition).is_ok());
        for line in [
            "U\tread\t0\t2|3\t0:2",
            "U\tread\t0\t2\t|:|",
            "U\tread\t0\t2|3\t|:| |:|",
            "U\tread\t0\t2|3\t0:2 |:| A:4",
            "U\tread\t0\t35\t",
            "C\tread\t0\t35\t3:1",
            "C\tread\t3\t35\t0:1",
            "U\tread\t0\t35\t*0:2",
            "U\tread\t0\tbad\t0:0",
        ] {
            assert!(read_record(line, &tax, &partition).is_err());
        }
        paths.reverse();
    }
}

#[cfg(unix)]
#[test]
fn saved_merge_keeps_stdout_aliases_as_streams() {
    for path in ["/dev/stdout", "/dev/fd/1", "/proc/self/fd/1"] {
        let output = MergeOutput::new(Some(path)).unwrap();
        assert_eq!(output.stream, Some(path));
        assert!(output.destination.is_none());
    }
}

#[test]
fn saved_merge_rejects_stale_taxonomy_before_reading_calls() {
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path();
    let nodes = db.join("nodes.dmp");
    let original = "1\t|\t1\t|\tno rank\t|\n2\t|\t1\t|\tgenus\t|\n3\t|\t2\t|\tspecies\t|\n";
    std::fs::write(&nodes, original).unwrap();
    std::fs::write(
        db.join("names.dmp"),
        (1..=3)
            .map(|id| format!("{id}\t|\tname{id}\t|\t\t|\tscientific name\t|\n"))
            .collect::<String>(),
    )
    .unwrap();
    std::fs::write(db.join("seqid2taxid.map"), "a\t2\nb\t3\n").unwrap();
    let paths = [db.to_owned(), db.to_owned()];
    merge_taxonomy(&paths)
        .unwrap()
        .write_to_disk(db.join("taxo.k2d").to_str().unwrap())
        .unwrap();
    std::fs::write(nodes, original.replace("3\t|\t2", "3\t|\t1")).unwrap();
    let options = MergeOptions {
        output: None,
        report: None,
        use_names: false,
        report_zeros: false,
        mpa_style: false,
        threads: 1,
    };
    let err = merge_classifications(&paths, &["a".into(), "b".into()], &options, &mut Vec::new())
        .unwrap_err();
    assert!(
        err.to_string().contains("incompatible taxonomy at taxid 3"),
        "{err}"
    );
}

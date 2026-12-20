use std::io::{self, BufWriter, Write};

use crate::readcounts::{ReadCounter, TaxonCounters};
use crate::taxonomy::Taxonomy;
use crate::types::TaxonCounts;

fn validate_counters(taxonomy: &Taxonomy, counters: &TaxonCounters) -> io::Result<u64> {
    let count = taxonomy.node_count() as u64;
    if count < 2 || counters.keys().any(|&id| id >= count) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "report counters do not match the taxonomy",
        ));
    }
    // Every clade is a subset of these nonnegative totals.
    let mut reads = 0u64;
    let mut kmers = 0u64;
    for counter in counters.values() {
        let overflow = || io::Error::new(io::ErrorKind::InvalidData, "report counter overflow");
        reads = reads.checked_add(counter.n_reads).ok_or_else(overflow)?;
        kmers = kmers.checked_add(counter.n_kmers).ok_or_else(overflow)?;
    }
    // Taxon zero has no clade. The caller supplies unclassified separately.
    Ok(reads - counters.get(&0).map_or(0, ReadCounter::read_count))
}

/// Keep the lock from setup through the final write. Open pipes only when
/// ready to write so a reader waiting for per-read data cannot deadlock.
pub(crate) struct PendingOutput<'a> {
    path: &'a str,
    file: Option<crate::utilities::OpenOutput>,
}

impl<'a> PendingOutput<'a> {
    pub(crate) fn new(path: &'a str) -> Self {
        Self { path, file: None }
    }

    pub(crate) fn prepare(&mut self) -> io::Result<()> {
        match std::fs::metadata(self.path) {
            Ok(meta) if !meta.is_file() && !meta.is_dir() => return Ok(()),
            Err(error) if error.kind() != io::ErrorKind::NotFound => return Err(error),
            _ => {}
        }
        self.file = Some(crate::utilities::open_output(self.path)?);
        Ok(())
    }

    fn writer(self) -> io::Result<BufWriter<std::fs::File>> {
        let file = match self.file {
            Some(file) => file.start()?,
            None => crate::utilities::create_output(self.path)?,
        };
        Ok(BufWriter::new(file))
    }

    pub(crate) fn report(
        self,
        mpa: bool,
        zeros: bool,
        kmers: bool,
        taxonomy: &Taxonomy,
        counters: &TaxonCounters,
        total: u64,
        unclassified: u64,
    ) -> io::Result<()> {
        if mpa {
            validate_counters(taxonomy, counters)?;
        } else {
            validate_kraken_counters(taxonomy, counters, total, unclassified)?;
        }
        let mut out = self.writer()?;
        if mpa {
            write_mpa_style(&mut out, zeros, taxonomy, counters)?;
        } else {
            write_kraken_style(
                &mut out,
                zeros,
                kmers,
                taxonomy,
                counters,
                total,
                unclassified,
            )?;
        }
        out.flush()
    }
}

/// Write RC2's taxon-counter interchange format in stable taxon order.
pub(crate) fn dump_taxon_counters(
    output: PendingOutput<'_>,
    taxonomy: &Taxonomy,
    counters: &TaxonCounters,
) -> io::Result<()> {
    validate_counters(taxonomy, counters)?;
    if counters
        .keys()
        .any(|&id| taxonomy.node(id).external_id > u32::MAX as u64)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "taxid exceeds counter format",
        ));
    }
    let mut out = output.writer()?;
    out.write_all(b"TC\0\0\x01")?;
    out.write_all(&(counters.len() as u64).to_le_bytes())?;
    let mut entries: Vec<_> = counters.iter().collect();
    entries.sort_unstable_by_key(|(id, _)| **id);
    for (&id, counter) in entries {
        // The dump uses taxid_t (32 bits), unlike TaxonomyNode.external_id.
        let external = u32::try_from(taxonomy.node(id).external_id).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "taxid exceeds counter format")
        })?;
        out.write_all(&external.to_le_bytes())?;
        for value in [counter.n_reads, counter.n_kmers] {
            out.write_all(&value.to_le_bytes())?;
        }
        counter.kmers.write_dump(&mut out)?;
    }
    out.write_all(b"TCEND")?;
    out.flush()
}

/// Compute clade counts by propagating call counts up the taxonomy tree.
pub fn get_clade_counts(tax: &Taxonomy, call_counts: &TaxonCounts) -> TaxonCounts {
    let mut clade_counts = TaxonCounts::new();
    for (&taxid, &count) in call_counts {
        let mut tid = taxid;
        while tid != 0 {
            let total = clade_counts.entry(tid).or_insert(0);
            *total = total.saturating_add(count);
            tid = tax.node(tid).parent_id;
        }
    }
    clade_counts
}

/// Compute clade counters by propagating call counters up the taxonomy tree.
pub fn get_clade_counters(tax: &Taxonomy, call_counters: &TaxonCounters) -> TaxonCounters {
    let mut clade_counters = TaxonCounters::new();
    for (&taxid, counter) in call_counters {
        let mut tid = taxid;
        while tid != 0 {
            clade_counters.entry(tid).or_default().merge(counter);
            tid = tax.node(tid).parent_id;
        }
    }
    clade_counters
}

/// Map an NCBI rank string to its single-character MetaPhlAn (MPA) code.
/// Returns `None` for ranks not represented in MPA-style reports.
fn rank_to_mpa_code(rank: &str) -> Option<char> {
    match rank {
        "superkingdom" | "domain" => Some('d'),
        "kingdom" => Some('k'),
        "phylum" => Some('p'),
        "class" => Some('c'),
        "order" => Some('o'),
        "family" => Some('f'),
        "genus" => Some('g'),
        "species" => Some('s'),
        _ => None,
    }
}

/// Map an NCBI rank string to its single-character Kraken report code
/// (uppercase variant of the MPA code). Returns `None` for ranks not
/// shown in standard Kraken reports.
fn rank_to_kraken_code(rank: &str) -> Option<char> {
    match rank {
        "superkingdom" | "domain" => Some('D'),
        "kingdom" => Some('K'),
        "phylum" => Some('P'),
        "class" => Some('C'),
        "order" => Some('O'),
        "family" => Some('F'),
        "genus" => Some('G'),
        "species" => Some('S'),
        _ => None,
    }
}

/// Write one tab-separated MPA-style report line: `taxonomy_line\tclade_count`.
pub fn print_mpa_style_report_line(
    ofs: &mut dyn Write,
    clade_count: u64,
    taxonomy_line: &str,
) -> io::Result<()> {
    writeln!(ofs, "{}\t{}", taxonomy_line, clade_count)?;
    Ok(())
}

/// Keep sibling iterators on the heap so taxonomy depth cannot exhaust
/// the thread stack. Each child inherits the state returned by its parent.
fn walk_report<S: Copy>(
    taxonomy: &Taxonomy,
    initial: S,
    before: impl Fn(&u64, &u64) -> bool,
    mut visit: impl FnMut(u64, S, usize) -> io::Result<Option<S>>,
) -> io::Result<()> {
    let mut stack = vec![(vec![1u64].into_iter(), initial)];
    while let Some((siblings, inherited)) = stack.last_mut() {
        let Some(id) = siblings.next() else {
            stack.pop();
            continue;
        };
        let state = *inherited;
        let Some(next) = visit(id, state, stack.len() - 1)? else {
            continue;
        };
        let node = taxonomy.node(id);
        if node.child_count != 0 {
            let mut children: Vec<_> =
                (node.first_child..node.first_child + node.child_count).collect();
            // Reproduce libstdc++ tie ordering before pruning zero-count nodes.
            crate::utilities::cxx_std_sort(&mut children, &before);
            stack.push((children.into_iter(), next));
        }
    }
    Ok(())
}

/// Generate an MPA-style report.
pub fn report_mpa_style(
    filename: &str,
    report_zeros: bool,
    taxonomy: &Taxonomy,
    call_counters: &TaxonCounters,
) -> io::Result<()> {
    PendingOutput::new(filename).report(true, report_zeros, false, taxonomy, call_counters, 0, 0)
}

pub(crate) fn write_mpa_style(
    ofs: &mut dyn Write,
    report_zeros: bool,
    taxonomy: &Taxonomy,
    call_counters: &TaxonCounters,
) -> io::Result<()> {
    validate_counters(taxonomy, call_counters)?;
    let mut call_counts = TaxonCounts::new();
    for (&taxid, counter) in call_counters {
        call_counts.insert(taxid, counter.read_count());
    }
    let clade_counts = get_clade_counts(taxonomy, &call_counts);

    let mut taxonomy_names = Vec::new();
    let count = |id: &u64| clade_counts.get(id).copied().unwrap_or(0);
    walk_report(
        taxonomy,
        0usize,
        |a, b| count(a) > count(b),
        |taxid, named_ancestors, _| {
            let clade_count = count(&taxid);
            if !report_zeros && clade_count == 0 {
                return Ok(None);
            }
            taxonomy_names.truncate(named_ancestors);
            let node = taxonomy.node(taxid);
            if let Some(code) = rank_to_mpa_code(taxonomy.rank_at_offset(node.rank_offset)) {
                let name = taxonomy.name_at_offset(node.name_offset);
                taxonomy_names.push(format!("{code}__{name}"));
                print_mpa_style_report_line(ofs, clade_count, &taxonomy_names.join("|"))?;
            }
            Ok(Some(taxonomy_names.len()))
        },
    )
}

/// Print a single line of Kraken-style report.
fn print_kraken_style_report_line(
    ofs: &mut dyn Write,
    report_kmer_data: bool,
    total_seqs: u64,
    clade_counter: &ReadCounter,
    taxon_counter: &ReadCounter,
    rank_str: &str,
    taxid: u64,
    sci_name: &str,
    depth: usize,
) -> io::Result<()> {
    let pct = 100.0 * clade_counter.read_count() as f64 / total_seqs.max(1) as f64;

    // Match C++ sprintf("%6.2f", ...) exactly
    write!(
        ofs,
        "{:6.2}\t{}\t{}\t",
        pct,
        clade_counter.read_count(),
        taxon_counter.read_count()
    )?;
    if report_kmer_data {
        write!(
            ofs,
            "{}\t{}\t",
            clade_counter.kmer_count(),
            clade_counter.distinct_kmer_count()
        )?;
    }
    write!(ofs, "{}\t{}\t", rank_str, taxid)?;
    write!(ofs, "{:width$}", "", width = depth * 2)?;
    writeln!(ofs, "{}", sci_name)?;
    Ok(())
}

fn validate_kraken_counters(
    taxonomy: &Taxonomy,
    counters: &TaxonCounters,
    total: u64,
    unclassified: u64,
) -> io::Result<()> {
    let classified = validate_counters(taxonomy, counters)?;
    // Inspection uses the combined denominator for each partition.
    if total
        .checked_sub(unclassified)
        .is_none_or(|n| classified > n)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "classified and unclassified counts exceed report total",
        ));
    }
    let mut precision = None;
    let mut observed = 0u64;
    for sketch in counters
        .values()
        .map(|c| &c.kmers)
        .filter(|s| s.n_observed() != 0)
    {
        if *precision.get_or_insert(sketch.precision()) != sketch.precision() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "incompatible HyperLogLog precisions",
            ));
        }
        observed = observed.checked_add(sketch.n_observed()).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "HyperLogLog observation count overflow",
            )
        })?;
    }
    Ok(())
}

/// Generate a Kraken-style report.
pub fn report_kraken_style(
    filename: &str,
    report_zeros: bool,
    report_kmer_data: bool,
    taxonomy: &Taxonomy,
    call_counters: &TaxonCounters,
    total_seqs: u64,
    total_unclassified: u64,
) -> io::Result<()> {
    PendingOutput::new(filename).report(
        false,
        report_zeros,
        report_kmer_data,
        taxonomy,
        call_counters,
        total_seqs,
        total_unclassified,
    )
}

pub(crate) fn write_kraken_style(
    ofs: &mut dyn Write,
    report_zeros: bool,
    report_kmer_data: bool,
    taxonomy: &Taxonomy,
    call_counters: &TaxonCounters,
    total_seqs: u64,
    total_unclassified: u64,
) -> io::Result<()> {
    validate_kraken_counters(taxonomy, call_counters, total_seqs, total_unclassified)?;
    let clade_counters = get_clade_counters(taxonomy, call_counters);

    // Special handling of unclassified
    if total_unclassified != 0 || report_zeros {
        let rc = ReadCounter {
            n_reads: total_unclassified,
            ..Default::default()
        };
        print_kraken_style_report_line(
            ofs,
            report_kmer_data,
            total_seqs,
            &rc,
            &rc,
            "U",
            0,
            "unclassified",
            0,
        )?;
    }

    let empty = ReadCounter::default();
    let count = |id: &u64| clade_counters.get(id).map(ReadCounter::read_count);
    walk_report(
        taxonomy,
        ('R', None),
        |a, b| count(a) > count(b),
        |taxid, (parent_code, parent_depth), depth| {
            let clade_counter = clade_counters.get(&taxid).unwrap_or(&empty);
            if !report_zeros && clade_counter.read_count() == 0 {
                return Ok(None);
            }
            let node = taxonomy.node(taxid);
            let rank = taxonomy.rank_at_offset(node.rank_offset);
            let (code, rank_depth) = match rank_to_kraken_code(rank) {
                Some(code) => (code, 0usize),
                None => (parent_code, parent_depth.map_or(0, |d: usize| d + 1)),
            };
            let rank_str = if rank_depth == 0 {
                code.to_string()
            } else {
                format!("{code}{rank_depth}")
            };
            print_kraken_style_report_line(
                ofs,
                report_kmer_data,
                total_seqs,
                clade_counter,
                call_counters.get(&taxid).unwrap_or(&empty),
                &rank_str,
                node.external_id,
                taxonomy.name_at_offset(node.name_offset),
                depth,
            )?;
            Ok(Some((code, Some(rank_depth))))
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn deep_taxonomy_reports_do_not_recurse() {
        let dir = tempfile::tempdir().unwrap();
        let nodes = dir.path().join("nodes");
        let names = dir.path().join("names");
        let mut node_file = BufWriter::new(std::fs::File::create(&nodes).unwrap());
        let mut name_file = BufWriter::new(std::fs::File::create(&names).unwrap());
        let last = 2048;
        for id in 1..=last {
            let rank = if id == last { "species" } else { "no rank" };
            writeln!(node_file, "{id}\t|\t{}\t|\t{rank}\t|", (id - 1).max(1)).unwrap();
            writeln!(name_file, "{id}\t|\tn{id}\t|\t\t|\tscientific name\t|").unwrap();
        }
        node_file.flush().unwrap();
        name_file.flush().unwrap();
        let mut source =
            crate::taxonomy::NCBITaxonomy::new(nodes.to_str().unwrap(), names.to_str().unwrap())
                .unwrap();
        source.mark_node(last);
        let tax = source.to_kraken_taxonomy().unwrap();
        let mut calls = TaxonCounters::new();
        calls.entry(last).or_default().increment_read_count();
        let mut out = Vec::new();
        write_mpa_style(&mut out, false, &tax, &calls).unwrap();
        assert_eq!(out, b"s__n2048\t1\n");
        out.clear();
        write_kraken_style(&mut out, false, false, &tax, &calls, 1, 0).unwrap();
        assert_eq!(out.iter().filter(|&&b| b == b'\n').count(), last as usize);
        assert!(out.ends_with(b"n2048\n"));
    }

    #[test]
    fn reports_accept_custom_precision_and_reject_incompatible_sketches() {
        let tax = Taxonomy::from_file(
            concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d"),
            false,
        )
        .unwrap();
        let mut counts = TaxonCounters::new();
        let counter = counts.entry(2).or_default();
        counter.kmers = crate::hyperloglog::HyperLogLogPlusMinus::new(8);
        counter.add_kmer(42);
        counter.increment_read_count();
        counts.entry(1).or_default().increment_read_count();
        let mut out = Vec::new();
        write_kraken_style(&mut out, false, true, &tax, &counts, 2, 0).unwrap();
        assert!(String::from_utf8(out)
            .unwrap()
            .starts_with("100.00\t2\t1\t1\t1\t"));
        counts.entry(1).or_default().add_kmer(55);
        let mut out = Vec::new();
        let error = write_kraken_style(&mut out, false, true, &tax, &counts, 2, 0).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(out.is_empty());
    }

    #[test]
    fn invalid_report_counters_do_not_truncate_existing_files() {
        let tax = Taxonomy::from_file(
            concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d"),
            false,
        )
        .unwrap();
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("report");
        let path = file.to_str().unwrap();
        std::fs::write(path, "old").unwrap();
        let mut counts = TaxonCounters::new();
        counts
            .entry(tax.node_count() as u64)
            .or_default()
            .increment_read_count();
        assert!(report_mpa_style(path, false, &tax, &counts).is_err());
        assert!(report_kraken_style(path, false, false, &tax, &counts, 1, 0).is_err());
        assert!(dump_taxon_counters(PendingOutput::new(path), &tax, &counts).is_err());
        counts.clear();
        counts.entry(1).or_default().n_reads = u64::MAX;
        counts.entry(2).or_default().n_reads = 1;
        assert!(report_mpa_style(path, false, &tax, &counts).is_err());
        assert_eq!(std::fs::read(path).unwrap(), b"old");
    }

    #[test]
    fn report_totals_allow_partitions_and_reject_excess_counts_before_writing() {
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d");
        let tax = Taxonomy::from_file(path, false).unwrap();
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("report");
        let path = file.to_str().unwrap();
        std::fs::write(path, "old").unwrap();
        let mut calls = TaxonCounters::new();
        calls.entry(1).or_default().n_reads = 2;
        for (total, unclassified) in [(1, 0), (2, 1), (2, 3), (u64::MAX, u64::MAX)] {
            let err = report_kraken_style(path, false, false, &tax, &calls, total, unclassified)
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert_eq!(std::fs::read(path).unwrap(), b"old");
        }
        let mut out = Vec::new();
        assert!(write_kraken_style(&mut out, false, false, &tax, &calls, 0, 0).is_err());
        assert!(out.is_empty());
        write_kraken_style(&mut out, false, false, &tax, &calls, 4, 0).unwrap();
        assert!(out.starts_with(b" 50.00\t2\t2\t"));
    }

    #[test]
    fn report_preserves_full_external_taxid() {
        let mut out = Vec::new();
        let counter = ReadCounter::default();
        print_kraken_style_report_line(
            &mut out,
            false,
            1,
            &counter,
            &counter,
            "S",
            u32::MAX as u64 + 1,
            "example",
            0,
        )
        .unwrap();
        assert!(String::from_utf8(out)
            .unwrap()
            .ends_with("\tS\t4294967296\texample\n"));
    }

    #[test]
    fn report_writers_propagate_first_failure() {
        struct Broken;
        impl Write for Broken {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::other("write failed"))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/taxo.k2d");
        let tax = Taxonomy::from_file(path, false).unwrap();
        let counts = TaxonCounters::new();
        assert!(write_mpa_style(&mut Broken, true, &tax, &counts).is_err());
        assert!(write_kraken_style(&mut Broken, true, false, &tax, &counts, 0, 0).is_err());
    }

    #[test]
    fn test_print_mpa_style_report_line() {
        let mut out = Vec::new();
        print_mpa_style_report_line(&mut out, 17, "d__Bacteria|p__Firmicutes").unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            "d__Bacteria|p__Firmicutes\t17\n"
        );
    }
}

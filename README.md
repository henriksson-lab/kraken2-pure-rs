# kraken2-pure-rs

A Rust port of [Kraken 2](https://github.com/DerrickWood/kraken2) — a taxonomic sequence classification system for DNA/RNA sequences.

The translation targets upstream Kraken 2.18.0-RC2 at commit
`8d0e7ad9429c`. The [upstream commit ledger](UPSTREAM_UPDATE_LEDGER.md)
records how the changes apply to the Rust implementation.

This crate provides both a command-line tool and a library for classifying biological sequences against a Kraken 2 database.

* 2026-12-21 — 0.3.0 updates the port to Kraken 2.18.0-RC2 with 40-bit hash tables, partitioned databases, multi-database classification, and correctness fixes. Some Rust API signatures changed.
* 2026-12-19: 0.2.1, new audit with several fixes. Byte-identical to original on real data; older databases now load; half the RAM when loading
* 2026-08-01: CI added
* 2026-05-02: Made it easier to access internals as a library
* 2026-04-29: Latest audit, passes on real data test.  If you decide to use it, ensure to compare the output on our own data with the original Kraken 2 software, as bugs may still remain. On par, possibly 20% faster, than original KRAKEN2 (take with a pinch of salt)


## This is an LLM-mediated faithful (hopefully) translation, not the original code! 

Most users should probably first see if the existing original code works for them, unless they have reason otherwise. The original source
may have newer features and it has had more love in terms of fixing bugs. We preserve upstream behavior where it is correct. Known upstream bugs are fixed in the Rust port,
and intentional differences are recorded in the [upstream commit ledger](UPSTREAM_UPDATE_LEDGER.md).

There are however cases when you might prefer this Rust version. We generally agree with [this manifesto](https://rewrites.bio/) but more specifically:
* We have had many issues with ensuring that our software works using existing containers (Docker, PodMan, Singularity). One size does not fit all and it eats our resources trying to keep up with every way of delivering software
* Common package managers do not work well. It was great when we had a few Linux distributions with stable procedures, but now there are just too many ecosystems (Homebrew, Conda). Conda has an NP-complete resolver which does not scale. Homebrew is only so-stable. And our dependencies in Python still break. These can no longer be considered professional serious options. Meanwhile, Cargo enables multiple versions of packages to be available, even within the same program(!)
* The future is the web. We deploy software in the web browser, and until now that has meant Javascript. This is a language where even the == operator is broken. Typescript is one step up, but a game changer is the ability to compile Rust code into webassembly, enabling performance and sharing of code with the backend. Translating code to Rust enables new ways of deployment and running code in the browser has especial benefits for science - researchers do not have deep pockets to run servers, so pushing compute to the user enables deployment that otherwise would be impossible
* Old CLI-based utilities are bad for the environment(!). A large amount of compute resources are spent creating and communicating via small files, which we can bypass by using code as libraries. Even better, we can avoid frequent reloading of databases by hoisting this stage, with up to 100x speedups in some cases. Less compute means faster compute and less electricity wasted
* LLM-mediated translations may actually be safer to use than the original code. This article shows that [running the same code on different operating systems can give somewhat different answers](https://doi.org/10.1038/nbt.3820). This is a gap that Rust+Cargo can reduce. Typesafe interfaces also reduce coding mistakes and error handling, as opposed to typical command-line scripting

But:

* **This approach should still be considered experimental**. The LLM technology is immature and has sharp corners. But there are opportunities to reap, and the genie is not going back into the bottle. This translation is as much aimed to learn how to improve the technology and get feedback on the results.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug reports to the original developers**. Use our Github issues page instead.
* **Do not treat any benchmark here as a general performance claim**. They are used to evaluate the translation on specific workloads. Current measurements are kept in [BENCHMARKS.md](BENCHMARKS.md), and the current `classify` comparison is a fair optimized-build benchmark for this repository rather than a marketing number
* **Check the original Github pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information
* **If you are the author of the original code and wish to move to Rust, you can obtain ownership of this repository and crate**. Until then, our commitment is to offer an as-faithful-as-possible translation of a snapshot of your code. If we find serious bugs, we will report them to you. Otherwise we will just replicate them, to ensure comparability across studies that claim to use package XYZ v.666. Think of this like a fancy Ubuntu .deb-package of your software - that is how we treat it

This blurb might be out of date. Go to [this page](https://github.com/henriksson-lab/rustification) for the latest information and further information about how we approach translation


## Installation

```bash
cargo install --path .
```

Or build from source:

```bash
cargo build --release
```

For best performance, build with native CPU optimizations:

```bash
RUSTFLAGS="-C target-cpu=native" cargo build --release
```

## CLI Usage

### Classify sequences

```bash
# Classify sequences against a database
kraken2 classify -d /path/to/db -O output.txt input.fa

# With confidence threshold
kraken2 classify -d /path/to/db -T 0.2 -O output.txt input.fa

# Paired-end reads (two files)
kraken2 classify -d /path/to/db -P -O output.txt reads_1.fq reads_2.fq

# Paired-end reads (interleaved single file)
kraken2 classify -d /path/to/db -S -O output.txt interleaved.fq

# Check that mate identifiers match
kraken2 classify -d /path/to/db -P --check-pair-order reads_1.fq reads_2.fq

# Classify against a partition directory or an explicit list of databases
kraken2 classify -d /path/to/partitioned-db reads.fq
kraken2 classify -d /path/to/db1,/path/to/db2 reads.fq

# Multi-threaded
kraken2 classify -d /path/to/db -p 8 -O output.txt input.fa

# Generate a report
kraken2 classify -d /path/to/db -R report.txt -O output.txt input.fa

# Gzip, bzip2, and xz inputs are detected automatically
kraken2 classify -d /path/to/db -O output.txt input.fa.gz

# Memory-mapped database (lower RAM usage)
kraken2 classify -d /path/to/db --memory-mapping -O output.txt input.fa

# Print scientific names instead of taxids
kraken2 classify -d /path/to/db --use-names -O output.txt input.fa
```

### Build a database

The builder defaults to 32-bit hash table cells. Use `--cht-cell-size 40` for
five-byte cells. For compatibility with Kraken 2.18.0-RC2 readers, Rust reserves
at least nine bits for taxon IDs when it builds a 40-bit table.

```bash
# Download taxonomy from NCBI
kraken2 download -d mydb --taxonomy

# Download a genomic library (e.g. viral)
kraken2 download -d mydb --library viral

# Resolve the preliminary map, estimate capacity and build the index
kraken2 build --db mydb

# Clean intermediate files
kraken2 clean -d mydb
```

Use `kraken2 clean -d mydb --log clean.log` to append removal progress
and logical byte totals. Cleanup stops before deleting files if a retained
partition depends on a map or taxonomy file that would be removed.

Nucleotide library downloads mask low-complexity regions by default.
Use `kraken2 download -d mydb --library viral --no-masking` to retain the
original sequence. Protein downloads remain unmasked. Keep protein and
nucleotide libraries in separate database directories. Plasmid downloads
use the RefSeq manifest and require accession-to-taxid tables for the build.

For prepared libraries containing `taxonomy/` and `library/`, use
`kraken2 build --db mydb`. To build selected prepared partitions, use
`kraken2 build --db mydb --parts 1,3..5` or `--parts all`. Inclusive ranges
also accept `3-5`, `3:5` and `3...5`. Omit either endpoint for an open range.
To download and build a partitioned GTDB release, use
`kraken2 build --db gtdb --special gtdb --gtdb-files gtdb_genome_reps --gtdb-split-database`.

Use `--max-db-size 1GiB` to cap the prepared hash table payload. The limit
rounds down to a whole number of 4-byte or 5-byte cells. It excludes the
header and other database files. Use either `--max-db-size` or `--max-capacity`.
Use `--log build.log` to append prepared build progress and errors to a file.

Prepared builds follow linked library directories and reject cycles,
conflicting taxon assignments, and FASTA file extensions that indicate the
wrong sequence type. When a partition directory contains an incomplete
index, classification and inspection report the missing component.

Deterministic builds use `--threads` for subblock scanning and insert
minimizers in a fixed order. Inspection uses `--threads` to count large
tables. Prepared builds use `KRAKEN2_NUM_THREADS` when `--threads` is omitted
and otherwise default to one worker. Standalone tools accept `-p`.
With `--db`, the default block size is 16,384. An omitted or zero
`--sub-block-size` divides the block size by the thread count, rounding up.
Standalone builds retain their 10 MiB blocks and 1,024-byte subblocks.
Build and capacity estimation finish the current record when they reach
the block size in bytes. Each batch contains at most 65,536 records.

Prepared builds record relative input paths, sizes, modification times,
block size and sizing settings in `.kraken-build-inputs`. A prepared
database with a library and an older or missing record is rebuilt once. Changes to the library or index settings
trigger a rebuild. The input check does not hash file contents.
Prepared builds regenerate `seqid2taxid.map` when preliminary inputs change
or a preliminary map is at least as recent as the generated map. They follow `merged.dmp` redirects and warn about
unresolved accessions and unknown taxon IDs. An empty selection or an
empty sequence download leaves an existing library in place.

Hash table snapshots use a temporary file in the destination directory
and replace the regular file after writing succeeds. The directory must
be writable and have room for the new snapshot. Existing mappings continue
to see the previous file. Library callers should handle the `io::Result`
returned by `set_minimizer_lca` when inserting into a table.
Both `estimate::process_sequence` and `CompactHashCell::populate` return
`io::Result<()>`. Invalid cell widths, keys and values leave the cell unchanged.
The DUST score fields `SDust::rw`, `SDust::rv` and `PerfectInterval::right`
and the start and finish coordinates in `PerfectInterval` and `MaskRange`
now use `i64`.

`kraken2 --version` and `kraken2 -v` print the Rust crate version.
With no input filename, `kraken2 classify` reads standard input. Use
`-` for either mate in a pair of input files, at most once per command.
Input headers must be valid UTF-8, and sequence and quality bytes must be ASCII.
Use `--interleaved` for alternating mates on one stream or `--paired` for
separate files. The two flags are mutually exclusive. Use `--log FILE`
to append classification diagnostics to a file.
On Unix, explicit stdout paths such as `/dev/stdout` preserve shell append
redirects. Use `--output - --report /dev/stdout` to print only the report.
Classification rejects two outputs that would share stdout.
It flushes per-read and sequence outputs after each file or file pair,
before opening the next input.

On Unix the paired reader drains either pipe as data arrives, including
when one mate uses piped standard input and the other uses a named FIFO.
If the first read fails, classification reports the error without waiting
for the second mate. A clean end of input still triggers a mate-count check.
Queued input above 1 MiB per pipe uses temporary storage. Classification
batches stop at a complete fragment after reaching 3 MiB of record data or
the record count limit. A single large fragment can exceed that budget.

For library callers, `run_classify` uses `ClassifyOptions::report_filename`
when the explicit report argument is `None`. An explicit path takes precedence.

The standalone `classify` binary accepts `-F` for hit tags used during
merging and `-d FILE` for an RC2 binary taxon-counter dump. It accepts
combined flags such as `-qM`, attached arguments such as `-p2`, and `--`
before filenames that start with a dash.

If a FASTQ record has a mismatched quality length, classification uses the
available scores for masking, preserves the read's position, and writes that
read as FASTA in sequence output. The command reports the error after
processing the input and exits with status 65.

Multi-database classification uses each database's taxonomy dumps and
`seqid2taxid.map`. After cleanup removes the map, it can merge the retained
`taxo.k2d` files. This mode memory-maps the partition hash tables and supports
confidence filtering, reports, and classified/unclassified sequence output.
The default `--merge-policy resolve-lca` resolves the combined hits.
With `first-classified` or `last-classified`, the call comes from the first or
last database in the supplied order that classifies the read at the requested
confidence. The hit list still combines all databases.

Both live and saved merges reject conflicting taxonomy parents. Saved merges
also check that read names and lengths match across files and that hit lists
cover the expected positions in each mate and reading frame.
Saved merges batch up to 128 reads and stop after the read that brings
the combined input across all partitions to 3 MiB.
On Unix, saved results can arrive on separate named pipes in any order.
Each pipe must have a distinct underlying file.
To combine previously saved classifications, pass the databases and outputs in
matching order to `kraken2 merge-classifications --db db1,db2 db1.tsv db2.tsv`.

### Inspect a database

```bash
kraken2 inspect -d /path/to/db
kraken2 inspect -d /path/to/db --skip-counts
```

When `-d` is omitted, `inspect` uses `KRAKEN2_DEFAULT_DB` and searches
`KRAKEN2_DB_PATH`. The default thread count follows `KRAKEN2_NUM_THREADS`.
Classification, inspection and saved merges reject output and log paths
that would overwrite standard database files, including shared partition maps.

## Library Usage

### Classify sequences (load once, classify many)

```rust
use kraken2_pure_rs::classify::{ClassifyDb, ClassifyOptions};
use kraken2_pure_rs::types::Sequence;

// Load database once
let db = ClassifyDb::from_directory("path/to/db").unwrap();
let opts = ClassifyOptions::default();

// Classify a batch of sequences
let sequences = vec![
    Sequence {
        header: "read1".to_string(),
        seq: "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_string(),
        ..Default::default()
    },
];

let results = db.classify(&sequences, &opts);
for r in &results {
    println!("{}: taxid={}", if r.classified { "C" } else { "U" }, r.external_id);
}

// Classify more batches with the same loaded database — no reload cost
let results2 = db.classify(&more_sequences, &opts);

// Or classify a single sequence
let result = db.classify_one(&single_seq, &opts);
```

For paired batches, set `paired_end_processing` and pass alternating mates.
`ClassifyDb::try_classify` returns an error for a missing mate and verifies
names when `check_pair_order` is enabled. The original `classify` method
accepts an odd batch and processes the last record singly. Both methods
apply quality masking without changing the caller's sequences and select
translated search from the database type.

### Read sequences from any source

```rust
use kraken2_pure_rs::seq::BatchSequenceReader;

// From a file (auto-detects gzip, bzip2 and xz)
let mut reader = BatchSequenceReader::new(Some("input.fa.gz")).unwrap();

// From in-memory data
let data = b">seq1\nACGT\n>seq2\nTTTT\n";
let mut reader = BatchSequenceReader::from_reader(std::io::Cursor::new(data));

reader.load_block(1_000_000);
while let Some(seq) = reader.next_sequence() {
    println!("{}: {} bp", seq.header, seq.seq.len());
}
```

### Build a taxonomy programmatically

```rust
use kraken2_pure_rs::taxonomy::NCBITaxonomy;

let mut ncbi_tax = NCBITaxonomy::new("nodes.dmp", "names.dmp").unwrap();
ncbi_tax.mark_node(2697049); // SARS-CoV-2
ncbi_tax.mark_node(694009);  // SARS coronavirus
ncbi_tax.convert_to_kraken_taxonomy("taxo.k2d").unwrap();
```

### Work with minimizers

```rust
use kraken2_pure_rs::minimizer::MinimizerScanner;
use kraken2_pure_rs::types::*;

let mut scanner = MinimizerScanner::new(
    35, 31,
    DEFAULT_SPACED_SEED_MASK,
    true,  // DNA mode
    DEFAULT_TOGGLE_MASK,
    CURRENT_REVCOM_VERSION,
);

scanner.load_sequence("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT", 0, usize::MAX);
while let Some(minimizer) = scanner.next_minimizer() {
    if !scanner.is_ambiguous() {
        println!("Minimizer: {}", minimizer);
    }
}
```

## Output Format

## Benchmark Notes

Original benchmark baseline: upstream Kraken 2 commit `e2dae1035468` (`v2.17.1-11-ge2dae10`).

The current stored benchmark is in [BENCHMARKS.md](BENCHMARKS.md).

The most recent real-data `classify` benchmark uses a `5,000,000` read-pair subset (`1,510 Mbp` per mate) from `/husky/henriksson/atrandi/rawdata/241206_novaseq_wgs3/filtered`, taskset-pinned to 16 cores, 3 interleaved trials per row, output to `/dev/null`, against the repository reference DB. The rerun used the archived benchmark Rust binary `.bench/classify.release.lto-on` and bundled C++ `kraken2/src/classify`; detailed commands and per-trial rows are staged in `benchmarks/kraken-rs.tsv` in the presentation repo.

| Threads | C++ median | Rust median | Rust faster by |
|---|---:|---:|---:|
| `-p 1` | `82.58 s` | `62.09 s` | `25%` |
| `-p 4` | `21.53 s` | `18.21 s` | `15%` |
| `-p 8` | `11.69 s` | `17.19 s` | `-47%` |

A 600k smoke output from the same binaries was byte-identical (SHA-256 `2c8fa322800bf7c26784e913b655b7ac3a7a5a6684d0fd90962928c162bee658`). Preserved 5M `-p 4` outputs are also byte-identical (SHA-256 `226edc173dfa4d048b3992c7fe2344064d65765e01279d4175e1c2f43fc62f9b`). The timed rerun wrote output to `/dev/null`.

Earlier `600,000` read-pair runs are kept in [BENCHMARKS.md](BENCHMARKS.md) for context. On a `-p 4` `600k` measurement, peak RSS was C++ `187,568 kB` vs Rust `59,812 kB` (`68%` less for Rust).

Those numbers are specific to these workloads and should be read as translation-evaluation data, not as a blanket speed claim. For this repository they are a fair benchmark: both sides used normal optimized builds, neither side used `-march=native`, and checking Rust with and without LTO showed only a small effect.

The classification output follows the standard Kraken 2 format:

```
C/U  header  taxid  length  hitlist
```

- `C` = classified, `U` = unclassified
- `header` = sequence ID
- `taxid` = NCBI taxonomy ID (0 if unclassified)
- `length` = sequence length in bp (or `len1|len2` for paired reads)
- `hitlist` = space-separated `taxid:count` pairs


## Citing

Please cite the original software:

> Wood, D.E., Lu, J. & Langmead, B. Improved metagenomic analysis with Kraken 2. Genome Biol 20, 257 (2019). https://doi.org/10.1186/s13059-019-1891-0

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029

## License

MIT (derived from the original source)

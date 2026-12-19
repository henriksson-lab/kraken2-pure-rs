//! Command-line interface for the `kraken2` binary.
//!
//! The original C++ project shipped several standalone executables glued together by
//! Perl wrappers (`kraken2`, `kraken2-build`, `kraken2-inspect`). Here every subcommand
//! is hung off a single `clap` parser, and the dispatcher translates parsed arguments
//! back into the legacy positional/short-flag argv expected by each translated
//! `*_main` function in the library. That indirection keeps the underlying ported
//! code unchanged while giving end users a single uniform CLI.

use clap::{Parser, Subcommand};

use crate::blast;
use crate::build_db;
use crate::classify;
use crate::dump_table;
use crate::dust;
use crate::estimate;
use crate::lookup;
use crate::mmtest;

/// Top-level `clap` parser for the `kraken2` binary; delegates to one of the
/// [`Commands`] subcommands.
#[derive(Parser)]
#[command(name = "kraken2", about = "Taxonomic sequence classification system")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

/// Subcommands exposed by the `kraken2` binary. Each variant corresponds to one of the
/// original C++ tools (or, for the trailing passthroughs, to a translated standalone).
#[derive(Subcommand)]
enum Commands {
    /// Classify sequences against a Kraken 2 database
    ///
    /// Mirrors the `kraken2` Perl wrapper: `--db` may be a name looked up in
    /// `$KRAKEN2_DB_PATH` (default from `$KRAKEN2_DEFAULT_DB`), `--threads`
    /// defaults to `$KRAKEN2_NUM_THREADS` (else 1), and unique prefixes of
    /// long options are accepted (Getopt::Long).
    #[command(infer_long_args = true)]
    Classify {
        /// Name or path of Kraken 2 DB (default: $KRAKEN2_DEFAULT_DB)
        #[arg(long, short = 'd')]
        db: Option<String>,

        /// Number of threads (default: $KRAKEN2_NUM_THREADS, else 1)
        #[arg(long, short = 'p')]
        threads: Option<usize>,

        /// Quick mode (use first hit group)
        #[arg(long)]
        quick: bool,

        /// Confidence threshold (0.0-1.0)
        #[arg(long, short = 'T', default_value = "0.0")]
        confidence: f64,

        /// Minimum hit groups for classification
        #[arg(long, short = 'g', default_value = "2")]
        minimum_hit_groups: i64,

        /// Paired-end processing (two input files)
        #[arg(long, short = 'P')]
        paired: bool,

        /// Single-file paired-end (interleaved mates in one file)
        #[arg(long, short = 'S')]
        single_file_pairs: bool,

        /// Output classified sequences to file
        #[arg(long, short = 'C')]
        classified_out: Option<String>,

        /// Output unclassified sequences to file
        #[arg(long, short = 'U')]
        unclassified_out: Option<String>,

        /// Kraken output file (- to suppress)
        #[arg(long, short = 'O')]
        output: Option<String>,

        /// Report file
        #[arg(long, short = 'R')]
        report: Option<String>,

        /// MPA-style report
        #[arg(long)]
        use_mpa_style: bool,

        /// Report zero-count taxa
        #[arg(long)]
        report_zero_counts: bool,

        /// Include minimizer data in report
        #[arg(long)]
        report_minimizer_data: bool,

        /// Use memory mapping for database
        #[arg(long)]
        memory_mapping: bool,

        /// Print scientific names instead of taxids
        #[arg(long)]
        use_names: bool,

        /// Minimum base quality score (FASTQ)
        #[arg(long, short = 'Q', default_value = "0")]
        minimum_base_quality: u8,

        /// Input files are compressed with gzip (also auto-detected)
        #[arg(long)]
        gzip_compressed: bool,

        /// Input files are compressed with bzip2 (also auto-detected)
        #[arg(long)]
        bzip2_compressed: bool,

        /// Accepted for compatibility with the kraken2 wrapper (no effect there either)
        #[arg(long)]
        only_classified_output: bool,

        /// Run as daemon (persistent database, reads commands from stdin)
        #[arg(long, short = 'D')]
        daemon: bool,

        /// Input files
        input: Vec<String>,
    },

    /// Build a Kraken 2 database
    Build {
        /// Hash table output file
        #[arg(long, short = 'H')]
        hashtable: String,

        /// Taxonomy output file
        #[arg(long, short = 't')]
        taxonomy: String,

        /// Options output file
        #[arg(long, short = 'o')]
        options: String,

        /// Sequence ID to taxon map file
        #[arg(long, short = 'm')]
        id_map: String,

        /// NCBI taxonomy directory
        #[arg(long, short = 'n')]
        ncbi_taxonomy_dir: String,

        /// K-mer length
        #[arg(long, short = 'k')]
        kmer_len: usize,

        /// Minimizer length
        #[arg(long, short = 'l')]
        minimizer_len: usize,

        /// Hash table capacity
        #[arg(long, short = 'c')]
        capacity: usize,

        /// Maximum capacity (for subsampled DBs)
        #[arg(long, short = 'M', default_value = "0")]
        max_capacity: usize,

        /// Number of threads
        #[arg(long, short = 'p', default_value = "1")]
        threads: usize,

        /// Input is protein sequences
        #[arg(long, short = 'X')]
        protein: bool,

        /// Fast (nondeterministic) building
        #[arg(long, short = 'F')]
        fast_build: bool,

        /// Block size
        #[arg(long, short = 'B', default_value = "10485760")]
        block_size: usize,

        /// Subblock size
        #[arg(long, short = 'b', default_value = "1024")]
        subblock_size: usize,

        /// Bits for taxid storage
        #[arg(long, short = 'r', default_value = "0")]
        taxid_bits: usize,

        /// Spaced seed mask (binary string)
        #[arg(long, short = 'S')]
        spaced_seed: Option<String>,

        /// Toggle mask (binary string)
        #[arg(long)]
        toggle_mask: Option<String>,
    },

    /// Estimate hash table capacity needed
    Estimate {
        /// K-mer length
        #[arg(long, short = 'k')]
        kmer_len: usize,

        /// Minimizer length
        #[arg(long, short = 'l')]
        minimizer_len: usize,

        /// Max qualifying hash sections (1-1024)
        #[arg(long, short = 'n', default_value = "4")]
        n: usize,

        /// Input is protein
        #[arg(long, short = 'X')]
        protein: bool,

        /// Number of threads
        #[arg(long, short = 'p', default_value = "1")]
        threads: usize,

        /// Read block size
        #[arg(long, short = 'B', default_value = "31457280")]
        block_size: usize,

        /// Spaced seed mask (binary string)
        #[arg(long, short = 'S')]
        spaced_seed: Option<String>,

        /// Toggle mask (binary string)
        #[arg(long)]
        toggle_mask: Option<String>,
    },

    /// Download taxonomy or library data from NCBI
    Download {
        /// Database directory
        #[arg(long, short = 'd')]
        db: String,

        /// Download taxonomy (nodes.dmp, names.dmp)
        #[arg(long)]
        taxonomy: bool,

        /// Download a library (archaea, bacteria, viral, fungi, plant, protozoa, human, plasmid, UniVec, UniVec_Core)
        #[arg(long)]
        library: Option<String>,

        /// Protein database
        #[arg(long)]
        protein: bool,

        /// Skip accession-to-taxid map downloads
        #[arg(long)]
        skip_maps: bool,
    },

    /// Clean up intermediate files after database build
    Clean {
        /// Database directory
        #[arg(long, short = 'd')]
        db: String,
    },

    /// Inspect a Kraken 2 database
    Inspect {
        /// Database directory
        #[arg(long, short = 'd')]
        db: String,

        /// Use memory mapping
        #[arg(long)]
        memory_mapping: bool,

        /// Skip counts (just show DB stats)
        #[arg(long)]
        skip_counts: bool,

        /// MPA-style output
        #[arg(long)]
        use_mpa_style: bool,

        /// Report zero-count taxa
        #[arg(long)]
        report_zero_counts: bool,

        /// Number of threads
        #[arg(long, short = 'p', default_value = "1")]
        threads: usize,
    },

    /// Convert a BLAST database to FASTA format
    Blast2fasta {
        /// BLAST database prefix (without .nin/.pin extension)
        #[arg(long, short = 'i')]
        input: String,

        /// Output FASTA file
        #[arg(long, short = 'o')]
        output: String,

        /// Include taxid in headers
        #[arg(long)]
        include_taxid: bool,
    },

    /// Dump a Kraken 2 table using the translated dump_table entrypoint
    DumpTable {
        #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
        args: Vec<String>,
    },

    /// Look up accession numbers using the translated standalone tool
    LookupAccessionNumbers {
        #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
        args: Vec<String>,
    },

    /// Mask low-complexity regions using the translated k2mask entrypoint
    K2mask {
        #[arg(trailing_var_arg = true, allow_hyphen_values = true)]
        args: Vec<String>,
    },

    /// Run the translated minimizer scanner smoke-test tool
    Mmtest,
}

/// Push a bare boolean-style flag (no value) into the translated-argv vector.
fn push_flag(args: &mut Vec<String>, flag: &str) {
    args.push(flag.to_string());
}

/// Push a `-flag value` pair into the translated-argv vector. `value` is rendered via
/// `ToString`, mirroring how the original C++ tools accept stringly-typed arguments.
fn push_option<T: ToString>(args: &mut Vec<String>, flag: &str, value: T) {
    args.push(flag.to_string());
    args.push(value.to_string());
}

/// `kraken2` wrapper: `$threads = $ENV{"KRAKEN2_NUM_THREADS"} || 1`.
fn wrapper_default_threads() -> usize {
    std::env::var("KRAKEN2_NUM_THREADS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&n| n != 0)
        .unwrap_or(1)
}

/// Port of `kraken2lib::find_db`: resolve a DB name or path. Returns the
/// wrapper's `die` message (newline-terminated) on failure.
fn wrapper_find_db(supplied: Option<String>) -> Result<String, String> {
    let supplied = match supplied {
        Some(s) => s,
        None => std::env::var("KRAKEN2_DEFAULT_DB").map_err(|_| {
            "Must specify DB with either --db or $KRAKEN2_DEFAULT_DB\n".to_string()
        })?,
    };
    let db_path_env = std::env::var("KRAKEN2_DB_PATH").ok();
    let db_prefix = if supplied.contains('/') {
        supplied
    } else {
        let dirs: Vec<String> = match &db_path_env {
            Some(p) => {
                // Perl: s/^:/.:/; s/:$/:./; s/::/:.:/ (first occurrence only)
                let mut p = p.clone();
                if p.starts_with(':') {
                    p.replace_range(0..1, ".:");
                }
                if p.ends_with(':') {
                    let n = p.len();
                    p.replace_range(n - 1..n, ":.");
                }
                if let Some(i) = p.find("::") {
                    p.replace_range(i..i + 2, ":.:");
                }
                // Perl split drops trailing empty fields
                let mut v: Vec<String> = p.split(':').map(str::to_string).collect();
                while v.last().is_some_and(|s| s.is_empty()) {
                    v.pop();
                }
                v
            }
            None => vec![".".to_string()],
        };
        match dirs
            .iter()
            .map(|d| format!("{d}/{supplied}"))
            .find(|c| std::path::Path::new(c).is_dir())
        {
            Some(c) => c,
            None => {
                let printed = match &db_path_env {
                    Some(p) => format!("\"{p}\""),
                    None => "undefined".to_string(),
                };
                return Err(format!(
                    "unable to find {supplied} in $KRAKEN2_DB_PATH ({printed})\n"
                ));
            }
        }
    };
    for f in ["taxo.k2d", "hash.k2d", "opts.k2d"] {
        if !std::path::Path::new(&format!("{db_prefix}/{f}")).exists() {
            return Err(format!(
                "database (\"{db_prefix}\") does not contain necessary file {f}\n"
            ));
        }
    }
    Ok(db_prefix)
}

/// Build the legacy positional/short-flag argv expected by `classify::classify_main`
/// from the high-level user-facing options. Expands the `--db DIR` shortcut into the
/// three separate `-H/-t/-o` file paths the C++ tool consumes.
#[allow(clippy::too_many_arguments)]
fn classify_args(
    db: String,
    threads: usize,
    quick: bool,
    confidence: f64,
    minimum_hit_groups: i64,
    paired: bool,
    single_file_pairs: bool,
    classified_out: Option<String>,
    unclassified_out: Option<String>,
    output: Option<String>,
    report: Option<String>,
    use_mpa_style: bool,
    report_zero_counts: bool,
    report_minimizer_data: bool,
    memory_mapping: bool,
    use_names: bool,
    minimum_base_quality: u8,
    daemon: bool,
    input: Vec<String>,
) -> Vec<String> {
    let mut args = vec!["classify".to_string()];
    push_option(&mut args, "-H", format!("{db}/hash.k2d"));
    push_option(&mut args, "-t", format!("{db}/taxo.k2d"));
    push_option(&mut args, "-o", format!("{db}/opts.k2d"));
    push_option(&mut args, "-p", threads);
    push_option(&mut args, "-T", confidence);
    push_option(&mut args, "-g", minimum_hit_groups);
    push_option(&mut args, "-Q", minimum_base_quality);
    if quick {
        push_flag(&mut args, "-q");
    }
    if paired {
        push_flag(&mut args, "-P");
    }
    if single_file_pairs {
        push_flag(&mut args, "-S");
    }
    if use_mpa_style {
        push_flag(&mut args, "-m");
    }
    if report_zero_counts {
        push_flag(&mut args, "-z");
    }
    if report_minimizer_data {
        push_flag(&mut args, "-K");
    }
    if memory_mapping {
        push_flag(&mut args, "-M");
    }
    if use_names {
        push_flag(&mut args, "-n");
    }
    if daemon {
        push_flag(&mut args, "-D");
    }
    if let Some(path) = report {
        push_option(&mut args, "-R", path);
    }
    if let Some(path) = classified_out {
        push_option(&mut args, "-C", path);
    }
    if let Some(path) = unclassified_out {
        push_option(&mut args, "-U", path);
    }
    if let Some(path) = output {
        push_option(&mut args, "-O", path);
    }
    args.extend(input);
    args
}

/// Build the legacy argv expected by `build_db::build_db_main`. Skips optional flags
/// (`-M`, `-X`, `-F`, `-S`, `-T`) when the corresponding CLI option was not supplied.
#[allow(clippy::too_many_arguments)]
fn build_db_args(
    hashtable: String,
    taxonomy: String,
    options: String,
    id_map: String,
    ncbi_taxonomy_dir: String,
    kmer_len: usize,
    minimizer_len: usize,
    capacity: usize,
    max_capacity: usize,
    threads: usize,
    protein: bool,
    fast_build: bool,
    block_size: usize,
    subblock_size: usize,
    taxid_bits: usize,
    spaced_seed: Option<String>,
    toggle_mask: Option<String>,
) -> Vec<String> {
    let mut args = vec!["build_db".to_string()];
    push_option(&mut args, "-H", hashtable);
    push_option(&mut args, "-t", taxonomy);
    push_option(&mut args, "-o", options);
    push_option(&mut args, "-m", id_map);
    push_option(&mut args, "-n", ncbi_taxonomy_dir);
    push_option(&mut args, "-k", kmer_len);
    push_option(&mut args, "-l", minimizer_len);
    push_option(&mut args, "-c", capacity);
    push_option(&mut args, "-p", threads);
    push_option(&mut args, "-B", block_size);
    push_option(&mut args, "-b", subblock_size);
    push_option(&mut args, "-r", taxid_bits);
    if max_capacity > 0 {
        push_option(&mut args, "-M", max_capacity);
    }
    if protein {
        push_flag(&mut args, "-X");
    }
    if fast_build {
        push_flag(&mut args, "-F");
    }
    if let Some(mask) = spaced_seed {
        push_option(&mut args, "-S", mask);
    }
    if let Some(mask) = toggle_mask {
        push_option(&mut args, "-T", mask);
    }
    args
}

/// Build the legacy argv expected by `estimate::estimate_capacity_main`.
#[allow(clippy::too_many_arguments)]
fn estimate_args(
    kmer_len: usize,
    minimizer_len: usize,
    n: usize,
    protein: bool,
    threads: usize,
    block_size: usize,
    spaced_seed: Option<String>,
    toggle_mask: Option<String>,
) -> Vec<String> {
    let mut args = vec!["estimate_capacity".to_string()];
    push_option(&mut args, "-k", kmer_len);
    push_option(&mut args, "-l", minimizer_len);
    push_option(&mut args, "-n", n);
    push_option(&mut args, "-p", threads);
    push_option(&mut args, "-B", block_size);
    if protein {
        push_flag(&mut args, "-X");
    }
    if let Some(mask) = spaced_seed {
        push_option(&mut args, "-S", mask);
    }
    if let Some(mask) = toggle_mask {
        push_option(&mut args, "-T", mask);
    }
    args
}

/// Build the legacy argv expected by `blast::blast_to_fasta_main`. The BLAST database
/// prefix is passed positionally after the optional `-o` / `-t` flags.
fn blast_to_fasta_args(input: String, output: String, include_taxid: bool) -> Vec<String> {
    let mut args = vec!["blast_to_fasta".to_string()];
    push_option(&mut args, "-o", output);
    if include_taxid {
        push_flag(&mut args, "-t");
    }
    args.push(input);
    args
}

/// Prepend `prog` as argv[0] and forward the remaining arguments verbatim. Used for
/// subcommands (`dump_table`, `lookup_accession_numbers`, `k2mask`) whose translated
/// `*_main` parses its own legacy-style argv directly.
fn passthrough_args(prog: &str, args: Vec<String>) -> Vec<String> {
    let mut full_args = vec![prog.to_string()];
    full_args.extend(args);
    full_args
}

/// Parse the given argv (typically `std::env::args()`) and dispatch to the matching
/// subcommand entry point.
///
/// Each subcommand maps to one translated `*_main` in the library:
/// * `classify` — query a Kraken 2 database with FASTA/FASTQ reads and emit per-read
///   assignments plus an optional Kraken/MPA report (`classify::classify_main`).
/// * `build` — build a `hash.k2d` / `taxo.k2d` / `opts.k2d` database from a sequence
///   library and taxonomy (`build_db::build_db_main`).
/// * `estimate` — estimate the hash-table capacity needed for a library before
///   building (`estimate::estimate_capacity_main`); prints the recommended size.
/// * `download` — fetch taxonomy dumps and/or reference library FASTAs from NCBI.
/// * `clean` — remove intermediate library/taxonomy files left over after a build.
/// * `inspect` — load a built database and print either summary stats (`--skip-counts`)
///   or a Kraken/MPA-style report of stored value counts.
/// * `blast2fasta` — convert a BLAST nucleotide DB into FASTA, optionally annotating
///   headers with taxids.
/// * `dump_table`, `lookup_accession_numbers`, `k2mask` — passthrough wrappers around
///   the corresponding translated standalone tools.
/// * `mmtest` — minimizer-scanner smoke test; prints its self-test transcript.
///
/// Returns the integer exit status that should be passed to `std::process::exit`.
pub fn run_cli_from<I, T>(args: I) -> i32
where
    I: IntoIterator<Item = T>,
    T: Into<std::ffi::OsString> + Clone,
{
    let cli = Cli::parse_from(args);

    match cli.command {
        Commands::Classify {
            db,
            threads,
            quick,
            confidence,
            minimum_hit_groups,
            paired,
            single_file_pairs,
            classified_out,
            unclassified_out,
            output,
            report,
            use_mpa_style,
            report_zero_counts,
            report_minimizer_data,
            memory_mapping,
            use_names,
            minimum_base_quality,
            gzip_compressed,
            bzip2_compressed,
            only_classified_output: _,
            daemon,
            input,
        } => {
            // Argument checks of the kraken2 wrapper, in its order.
            let threads = threads.unwrap_or_else(wrapper_default_threads);
            if input.is_empty() && !daemon {
                eprintln!("Need to specify input filenames!");
                return 64;
            }
            let db = match wrapper_find_db(db) {
                Ok(db) => db,
                Err(msg) => {
                    eprint!("kraken2: {msg}");
                    return 255;
                }
            };
            let wrapper_checks = || -> Result<(), String> {
                for f in ["taxo.k2d", "hash.k2d", "opts.k2d"] {
                    let file = format!("{db}/{f}");
                    if !std::path::Path::new(&file).exists() {
                        return Err(format!("{file} does not exist!\n"));
                    }
                }
                if paired && (input.len() % 2 != 0 || input.is_empty()) {
                    return Err("--paired requires positive and even number filenames\n".into());
                }
                if gzip_compressed && bzip2_compressed {
                    return Err("can't use both gzip and bzip2 compression flags\n".into());
                }
                if confidence < 0.0 {
                    return Err("confidence threshold must be nonnegative\n".into());
                }
                if confidence > 1.0 {
                    return Err("confidence threshold must be no greater than 1\n".into());
                }
                if minimum_hit_groups < 0 {
                    return Err("minimum number of hit groups must be nonnegative\n".into());
                }
                Ok(())
            };
            if let Err(msg) = wrapper_checks() {
                eprint!("kraken2: {msg}");
                return 255;
            }
            // Compressed input (gzip/bzip2, incl. multi-member) is detected
            // per file by magic bytes in seq.rs, so the compression flags need
            // no further handling.
            let args = classify_args(
                db,
                threads,
                quick,
                confidence,
                minimum_hit_groups,
                paired,
                single_file_pairs,
                classified_out,
                unclassified_out,
                output,
                report,
                use_mpa_style,
                report_zero_counts,
                report_minimizer_data,
                memory_mapping,
                use_names,
                minimum_base_quality,
                daemon,
                input,
            );
            if let Err(e) = classify::classify_main(&args) {
                eprintln!("Error: {e}");
                return 1;
            }
        }

        Commands::Build {
            hashtable,
            taxonomy,
            options,
            id_map,
            ncbi_taxonomy_dir,
            kmer_len,
            minimizer_len,
            capacity,
            max_capacity,
            threads,
            protein,
            fast_build,
            block_size,
            subblock_size,
            taxid_bits,
            spaced_seed,
            toggle_mask,
        } => {
            let args = build_db_args(
                hashtable,
                taxonomy,
                options,
                id_map,
                ncbi_taxonomy_dir,
                kmer_len,
                minimizer_len,
                capacity,
                max_capacity,
                threads,
                protein,
                fast_build,
                block_size,
                subblock_size,
                taxid_bits,
                spaced_seed,
                toggle_mask,
            );
            if let Err(e) = build_db::build_db_main(&args) {
                eprintln!("Error building database: {}", e);
                return 1;
            }
        }

        Commands::Estimate {
            kmer_len,
            minimizer_len,
            n,
            protein,
            threads,
            block_size,
            spaced_seed,
            toggle_mask,
        } => {
            let args = estimate_args(
                kmer_len,
                minimizer_len,
                n,
                protein,
                threads,
                block_size,
                spaced_seed,
                toggle_mask,
            );
            match estimate::estimate_capacity_main(&args) {
                Ok(capacity) => println!("{}", capacity),
                Err(e) => {
                    eprintln!("Error: {}", e);
                    return 1;
                }
            }
        }

        Commands::Inspect {
            db,
            memory_mapping,
            skip_counts,
            use_mpa_style,
            report_zero_counts,
            threads: _,
        } => {
            let hash_file = format!("{}/hash.k2d", db);
            let taxo_file = format!("{}/taxo.k2d", db);
            let opts_file = format!("{}/opts.k2d", db);

            // Load taxonomy
            let mut taxonomy =
                match crate::taxonomy::Taxonomy::from_file(&taxo_file, memory_mapping) {
                    Ok(t) => t,
                    Err(e) => {
                        eprintln!("Error loading taxonomy: {}", e);
                        return 1;
                    }
                };
            taxonomy.generate_external_to_internal_id_map();

            // Load hash table
            let hash = match crate::compact_hash::CompactHashTable::from_file(
                &hash_file,
                memory_mapping,
            ) {
                Ok(h) => h,
                Err(e) => {
                    eprintln!("Error loading hash table: {}", e);
                    return 1;
                }
            };

            if skip_counts {
                println!("Database options:");
                if let Ok(idx_opts) = crate::types::IndexOptions::read_from_file(&opts_file) {
                    println!("  k = {}", idx_opts.k);
                    println!("  l = {}", idx_opts.l);
                    println!("  DNA database: {}", idx_opts.dna_db);
                }
                println!("  Capacity: {}", hash.capacity());
                println!("  Size: {}", hash.size());
                println!("  Occupancy: {:.4}", hash.occupancy());
            } else {
                // Get value counts and produce report
                let value_counts = hash.get_value_counts();
                let mut taxon_counters = crate::readcounts::TaxonCounters::new();
                for (&taxid, &count) in &value_counts {
                    let counter = taxon_counters.entry(taxid).or_default();
                    counter.n_reads = count;
                }

                let total = value_counts.values().sum::<u64>();
                if use_mpa_style {
                    let _ = crate::reports::report_mpa_style(
                        "/dev/stdout",
                        report_zero_counts,
                        &taxonomy,
                        &taxon_counters,
                    );
                } else {
                    let _ = crate::reports::report_kraken_style(
                        "/dev/stdout",
                        report_zero_counts,
                        false,
                        &taxonomy,
                        &taxon_counters,
                        total,
                        0,
                    );
                }
            }
        }

        Commands::Download {
            db,
            taxonomy,
            library,
            protein,
            skip_maps,
        } => {
            if taxonomy {
                if let Err(e) = crate::download::download_taxonomy(&db, skip_maps, protein) {
                    eprintln!("Error downloading taxonomy: {e}");
                    return 1;
                }
            }
            if let Some(ref lib_type) = library {
                if let Err(e) = crate::download::download_library(&db, lib_type, protein) {
                    eprintln!("Error downloading library: {e}");
                    return 1;
                }
            }
            if !taxonomy && library.is_none() {
                eprintln!("Specify --taxonomy and/or --library TYPE");
                return 1;
            }
        }

        Commands::Clean { db } => {
            if let Err(e) = crate::download::clean_db(&db) {
                eprintln!("Error cleaning database: {e}");
                return 1;
            }
        }

        Commands::Blast2fasta {
            input,
            output,
            include_taxid,
        } => {
            let args = blast_to_fasta_args(input, output, include_taxid);
            if let Err(e) = blast::blast_to_fasta_main(&args) {
                eprintln!("Error converting BLAST database: {e}");
                return 1;
            }
        }

        Commands::DumpTable { args } => {
            let args = passthrough_args("dump_table", args);
            if let Err(e) = dump_table::dump_table_main(&args) {
                eprintln!("Error dumping table: {e}");
                return 1;
            }
        }

        Commands::LookupAccessionNumbers { args } => {
            let args = passthrough_args("lookup_accession_numbers", args);
            if let Err(e) = lookup::lookup_accession_numbers_main(&args) {
                eprintln!("Error looking up accession numbers: {e}");
                return 1;
            }
        }

        Commands::K2mask { args } => {
            let args = passthrough_args("k2mask", args);
            if let Err(e) = dust::k2mask_main(&args) {
                eprintln!("Error masking low-complexity sequence: {e}");
                return 1;
            }
        }

        Commands::Mmtest => {
            print!("{}", mmtest::mmtest_main());
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Spot-check that the CLI-side `classify_args` builder emits the legacy short flags
    /// (`-H`, `-m`, `-K`) and positional input expected by `classify::classify_main`.
    #[test]
    fn test_classify_args_routes_to_translated_flags() {
        let args = classify_args(
            "db".to_string(),
            4,
            true,
            0.2,
            3,
            true,
            false,
            Some("classified#.fq".to_string()),
            Some("unclassified#.fq".to_string()),
            Some("-".to_string()),
            Some("report.txt".to_string()),
            true,
            true,
            true,
            true,
            true,
            7,
            false,
            vec!["reads.fq".to_string()],
        );
        assert_eq!(args[0], "classify");
        assert!(args.contains(&"-H".to_string()));
        assert!(args.contains(&"-m".to_string()));
        assert!(args.contains(&"-K".to_string()));
        assert!(args.contains(&"reads.fq".to_string()));
    }

    /// Pin the default value of `--minimum-hit-groups` to `2`, matching the original
    /// Perl wrapper's hard-coded default.
    #[test]
    fn test_classify_cli_default_minimum_hit_groups_matches_wrapper() {
        let cli = Cli::try_parse_from(["kraken2", "classify", "--db", "db", "reads.fq"]).unwrap();
        match cli.command {
            Commands::Classify {
                minimum_hit_groups, ..
            } => assert_eq!(minimum_hit_groups, 2),
            _ => panic!("expected classify command"),
        }
    }

    /// `--db` is optional (wrapper falls back to $KRAKEN2_DEFAULT_DB) and
    /// `--threads` has no hard default (wrapper uses $KRAKEN2_NUM_THREADS).
    #[test]
    fn test_classify_cli_wrapper_style_options() {
        let cli = Cli::try_parse_from(["kraken2", "classify", "--conf", "0.5", "reads.fq"]).unwrap();
        match cli.command {
            Commands::Classify { db, threads, confidence, .. } => {
                assert!(db.is_none());
                assert!(threads.is_none());
                assert_eq!(confidence, 0.5);
            }
            _ => panic!("expected classify command"),
        }
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().join("mydb");
        std::fs::create_dir(&db).unwrap();
        for f in ["taxo.k2d", "hash.k2d", "opts.k2d"] {
            std::fs::write(db.join(f), b"").unwrap();
        }
        let p = db.display().to_string();
        assert_eq!(wrapper_find_db(Some(p.clone())).unwrap(), p);
        let err = wrapper_find_db(Some("no_such_db_xyz".into())).unwrap_err();
        assert!(err.starts_with("unable to find no_such_db_xyz in $KRAKEN2_DB_PATH"));
    }

    /// Spot-check that `build_db_args` forwards the optional `-F`, `-X`, and `-M`
    /// flags when their corresponding CLI options are set.
    #[test]
    fn test_build_db_args_routes_to_translated_flags() {
        let args = build_db_args(
            "hash.k2d".to_string(),
            "taxo.k2d".to_string(),
            "opts.k2d".to_string(),
            "seqid.map".to_string(),
            "taxonomy".to_string(),
            35,
            31,
            1000,
            500,
            2,
            true,
            true,
            4096,
            512,
            12,
            Some("101".to_string()),
            Some("11".to_string()),
        );
        assert_eq!(args[0], "build_db");
        assert!(args.contains(&"-F".to_string()));
        assert!(args.contains(&"-X".to_string()));
        assert!(args.contains(&"-M".to_string()));
    }

    /// Spot-check that `estimate_args` emits `-X`, `-S`, and `-T` for the protein
    /// flag and the optional spaced-seed/toggle masks.
    #[test]
    fn test_estimate_args_routes_to_translated_flags() {
        let args = estimate_args(
            35,
            31,
            4,
            true,
            2,
            4096,
            Some("101".to_string()),
            Some("11".to_string()),
        );
        assert_eq!(args[0], "estimate_capacity");
        assert!(args.contains(&"-X".to_string()));
        assert!(args.contains(&"-S".to_string()));
        assert!(args.contains(&"-T".to_string()));
    }

    /// Spot-check the `blast2fasta` argv builder: `-o` for output, `-t` for include-taxid,
    /// and the input prefix appended positionally.
    #[test]
    fn test_blast_to_fasta_args_routes_to_translated_flags() {
        let args = blast_to_fasta_args("db/core_nt.00".to_string(), "out.fna".to_string(), true);
        assert_eq!(args[0], "blast_to_fasta");
        assert!(args.contains(&"-o".to_string()));
        assert!(args.contains(&"-t".to_string()));
        assert!(args.contains(&"db/core_nt.00".to_string()));
    }

    /// Check that `passthrough_args` puts the program name in argv[0] and preserves
    /// the rest of the user-provided argv untouched.
    #[test]
    fn test_passthrough_args_prefixes_program_name() {
        let args = passthrough_args("dump_table", vec!["-H".to_string(), "hash".to_string()]);
        assert_eq!(args, vec!["dump_table", "-H", "hash"]);
    }
}

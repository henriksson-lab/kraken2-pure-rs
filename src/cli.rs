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

// The library entry points return io::Result. Keep help distinguishable
// from parsing failures without inspecting translated error messages.
#[derive(Debug)]
struct RequestedHelp(String);

impl std::fmt::Display for RequestedHelp {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for RequestedHelp {}

pub(crate) fn help_requested(text: String) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidInput, RequestedHelp(text))
}

fn is_help(error: &std::io::Error) -> bool {
    error
        .get_ref()
        .is_some_and(|inner| inner.is::<RequestedHelp>())
}

/// Run a standalone legacy tool and translate its result into a process status.
/// Invalid Unicode on the command line must not panic or silently change paths.
#[doc(hidden)]
pub fn run_standalone(
    tool: fn(&[String]) -> std::io::Result<()>,
    data_error: u8,
    usage_error: u8,
) -> std::process::ExitCode {
    use std::io::{self, Write};
    let args = std::env::args_os()
        .map(|arg| {
            arg.into_string().map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "command-line argument is not valid UTF-8",
                )
            })
        })
        .collect::<io::Result<Vec<_>>>();
    let Err(error) = args.and_then(|args| tool(&args)) else {
        return std::process::ExitCode::SUCCESS;
    };
    let code = if writeln!(io::stderr().lock(), "{error}").is_err() {
        1
    } else if is_help(&error) {
        0
    } else {
        match error.kind() {
            io::ErrorKind::InvalidInput => usage_error,
            io::ErrorKind::InvalidData => data_error,
            _ => 1,
        }
    };
    std::process::ExitCode::from(code)
}

/// Top-level `clap` parser for the `kraken2` binary; delegates to one of the
/// [`Commands`] subcommands.
#[derive(Parser)]
#[command(
    name = "kraken2",
    version,
    disable_version_flag = true,
    about = "Taxonomic sequence classification system"
)]
struct Cli {
    /// Print the Rust crate version
    #[arg(long, short = 'v', short_alias = 'V', action = clap::ArgAction::Version)]
    version: Option<bool>,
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
        #[arg(long, short = 'P', conflicts_with = "single_file_pairs")]
        paired: bool,

        /// Select the final call across databases in the order supplied
        #[arg(long, value_enum, default_value = "resolve-lca")]
        merge_policy: classify::MergePolicy,

        /// Append classification diagnostics to this file
        #[arg(long, value_name = "FILENAME")]
        log: Option<String>,

        /// Single-file paired-end (interleaved mates in one file)
        #[arg(long = "interleaved", short = 'S', visible_alias = "single-file-pairs")]
        single_file_pairs: bool,

        /// Verify that paired reads have matching identifiers
        #[arg(long)]
        check_pair_order: bool,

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

    /// Merge saved Kraken classification output from multiple databases
    MergeClassifications {
        /// Database paths, separated by commas or supplied with repeated --db
        #[arg(long, short = 'd', required = true, value_delimiter = ',')]
        db: Vec<String>,
        #[arg(long)]
        use_names: bool,
        #[arg(long)]
        report: Option<String>,
        #[arg(long)]
        report_zero_counts: bool,
        #[arg(long)]
        use_mpa_style: bool,
        #[arg(long, short = 'o', alias = "out")]
        output: Option<String>,
        #[arg(long, short = 'p')]
        threads: Option<usize>,
        /// Append merge diagnostics and summary statistics to this file
        #[arg(long)]
        log: Option<String>,
        /// Classification files in the same order as the databases
        #[arg(required = true)]
        input: Vec<String>,
    },

    /// Build a Kraken 2 database
    Build {
        /// Database directory with prepared taxonomy and library files
        #[arg(long, short = 'd')]
        db: Option<String>,

        /// Build selected partitions, e.g. all, 1,3..5, 2-4 or 3:6
        #[arg(long, alias = "part", requires = "db", allow_hyphen_values = true)]
        parts: Option<String>,

        /// Append prepared build progress and diagnostics to this file
        #[arg(long, requires = "db")]
        log: Option<String>,

        /// Build a GTDB release archive
        #[arg(long, requires_all = ["db", "gtdb_files"], conflicts_with = "parts", value_parser = ["gtdb"])]
        special: Option<String>,

        /// Pattern selecting the GTDB genome or protein archive
        #[arg(long, requires = "special")]
        gtdb_files: Option<String>,

        /// Server or file:// release mirror for GTDB assets
        #[arg(long, requires = "special")]
        gtdb_server: Option<String>,

        /// Group GTDB assemblies into taxonomy-based database partitions
        #[arg(long, requires = "special")]
        gtdb_split_database: bool,

        /// Include GTDB representatives only
        #[arg(long, requires = "special")]
        gtdb_representatives_only: bool,

        /// Use NCBI taxon IDs in a GTDB build
        #[arg(long, requires = "special")]
        gtdb_use_ncbi_taxonomy: bool,

        /// Skip low-complexity masking in a GTDB build
        #[arg(long, requires = "special")]
        no_masking: bool,

        /// Target occupancy when estimating capacity from a prepared library
        #[arg(long, requires = "db", default_value_t = 0.7)]
        load_factor: f64,

        /// Number of alternating spaces in the prepared-library minimizer seed
        #[arg(long, requires = "db", conflicts_with = "spaced_seed")]
        minimizer_spaces: Option<usize>,

        /// Hash table output file
        #[arg(
            long,
            short = 'H',
            required_unless_present = "db",
            conflicts_with = "db"
        )]
        hashtable: Option<String>,

        /// Taxonomy output file
        #[arg(
            long,
            short = 't',
            required_unless_present = "db",
            conflicts_with = "db"
        )]
        taxonomy: Option<String>,

        /// Options output file
        #[arg(
            long,
            short = 'o',
            required_unless_present = "db",
            conflicts_with = "db"
        )]
        options: Option<String>,

        /// Sequence ID to taxon map file
        #[arg(
            long,
            short = 'm',
            required_unless_present = "db",
            conflicts_with = "db"
        )]
        id_map: Option<String>,

        /// NCBI taxonomy directory
        #[arg(
            long,
            short = 'n',
            required_unless_present = "db",
            conflicts_with = "db"
        )]
        ncbi_taxonomy_dir: Option<String>,

        /// K-mer length
        #[arg(long, short = 'k', alias = "kmer-len", required_unless_present = "db")]
        kmer_len: Option<usize>,

        /// Minimizer length
        #[arg(
            long,
            short = 'l',
            alias = "minimizer-len",
            required_unless_present = "db"
        )]
        minimizer_len: Option<usize>,

        /// Hash table capacity
        #[arg(long, short = 'c', required_unless_present = "db")]
        capacity: Option<usize>,

        /// Maximum capacity (for subsampled DBs)
        #[arg(long, short = 'M', default_value = "0")]
        max_capacity: usize,

        /// Maximum prepared hash table size in bytes, optionally with a unit such as MB or GiB
        #[arg(long, requires = "db", conflicts_with = "max_capacity", value_parser = parse_db_bytes)]
        max_db_size: Option<u64>,

        /// Number of threads (with --db, defaults to $KRAKEN2_NUM_THREADS or 1)
        #[arg(long, short = 'p')]
        threads: Option<usize>,

        /// Input is protein sequences
        #[arg(long, short = 'X')]
        protein: bool,

        /// Fast (nondeterministic) building
        #[arg(long, short = 'F')]
        fast_build: bool,

        /// Block size (default 16384 with --db, 10485760 otherwise)
        #[arg(long, short = 'B')]
        block_size: Option<usize>,

        /// Subblock size (with --db, zero or omitted divides the block among threads)
        #[arg(long, short = 'b', visible_alias = "sub-block-size")]
        subblock_size: Option<usize>,

        /// Bits for taxid storage
        #[arg(
            long,
            short = 'r',
            visible_alias = "minimum-bits-for-taxid",
            default_value = "0"
        )]
        taxid_bits: usize,

        /// Compact hash table cell width in bits (32 or 40)
        #[arg(long, short = 'C', default_value = "32", value_parser = ["32", "40"])]
        cht_cell_size: String,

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

        /// Skip low-complexity masking for downloaded nucleotide libraries
        #[arg(long, requires = "library")]
        no_masking: bool,

        /// Skip accession-to-taxid map downloads
        #[arg(long)]
        skip_maps: bool,
    },

    /// Clean up intermediate files after database build
    Clean {
        /// Database directory
        #[arg(long, short = 'd')]
        db: String,

        /// Append cleanup progress and diagnostics to this file
        #[arg(long, value_name = "FILENAME")]
        log: Option<String>,
    },

    /// Inspect a Kraken 2 database
    Inspect {
        /// Database or partition directory (default: $KRAKEN2_DEFAULT_DB)
        #[arg(long, short = 'd', num_args = 1.., value_delimiter = ',')]
        db: Vec<String>,

        /// Write the report to this file (default: stdout)
        #[arg(long, short = 'o', alias = "out")]
        output: Option<String>,

        /// Append inspection diagnostics to this file
        #[arg(long, value_name = "FILENAME")]
        log: Option<String>,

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

        /// Number of threads (default: $KRAKEN2_NUM_THREADS, else 1)
        #[arg(long, short = 'p')]
        threads: Option<usize>,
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
        None => std::env::var("KRAKEN2_DEFAULT_DB")
            .map_err(|_| "Must specify DB with either --db or $KRAKEN2_DEFAULT_DB\n".to_string())?,
    };
    if supplied.is_empty() {
        return Err("empty database name".into());
    }
    if supplied.contains('/') || (cfg!(windows) && supplied.contains('\\')) {
        return Ok(supplied);
    }
    let search = std::env::var_os("KRAKEN2_DB_PATH");
    let dirs = search.as_deref().unwrap_or(std::ffi::OsStr::new("."));
    if !dirs.is_empty() {
        for dir in std::env::split_paths(dirs) {
            let dir = if dir.as_os_str().is_empty() {
                std::path::Path::new(".")
            } else {
                dir.as_path()
            };
            let candidate = dir.join(&supplied);
            match candidate.metadata() {
                Ok(metadata) if metadata.is_dir() => {
                    return candidate
                        .into_os_string()
                        .into_string()
                        .map_err(|_| "database path is not valid UTF-8".into());
                }
                Ok(_) => continue,
                Err(err) if err.kind() == std::io::ErrorKind::NotFound => continue,
                Err(err) => return Err(format!("{}: {err}", candidate.display())),
            }
        }
    }
    let printed = search
        .map(|p| format!("\"{}\"", p.to_string_lossy()))
        .unwrap_or_else(|| "undefined".into());
    Err(format!(
        "unable to find {supplied} in $KRAKEN2_DB_PATH ({printed})\n"
    ))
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
    check_pair_order: bool,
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
    if check_pair_order {
        push_flag(&mut args, "-c");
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
    push_flag(&mut args, "--");
    args.extend(input);
    args
}

fn parse_db_bytes(input: &str) -> Result<u64, String> {
    let input = input.trim();
    let digits = input.bytes().take_while(u8::is_ascii_digit).count();
    let invalid = || format!("invalid or overflowing database size {input:?}");
    let number = input[..digits].parse::<u64>().map_err(|_| invalid())?;
    let suffix = input[digits..].trim_start().to_ascii_lowercase();
    // RC2 accepts long unit names, including its spellings of KiB and GiB.
    let multiplier = match suffix.as_str() {
        "" | "b" | "byte" | "bytes" => 1,
        "kb" | "kilobyte" | "kilobytes" => 1_000,
        "mb" | "megabyte" | "megabytes" => 1_000_000,
        "gb" | "gigabyte" | "gigabytes" => 1_000_000_000,
        "tb" | "terabyte" | "terabytes" => 1_000_000_000_000,
        "kib" | "kibibyte" | "kibibytes" | "kebibyte" | "kebibytes" => 1 << 10,
        "mib" | "mebibyte" | "mebibytes" => 1 << 20,
        "gib" | "gibibyte" | "gibibytes" | "gebibyte" | "gebibytes" => 1 << 30,
        "tib" | "tebibyte" | "tebibytes" => 1 << 40,
        _ => return Err(invalid()),
    };
    number
        .checked_mul(multiplier)
        .filter(|&n| n > 0)
        .ok_or_else(invalid)
}

fn max_db_cells(bytes: u64, cell_bits: &str) -> Result<usize, &'static str> {
    let width = match cell_bits {
        "32" => 4,
        "40" => 5,
        _ => return Err("unsupported hash cell width"),
    };
    let cells =
        usize::try_from(bytes / width).map_err(|_| "database capacity exceeds host limits")?;
    if cells == 0 {
        return Err("--max-db-size must hold at least one hash cell");
    }
    Ok(cells)
}

// k2 chooses block boundaries before calling build_db. The deterministic
// insertion order depends on those boundaries, even with one worker.
fn build_block_sizes(
    prepared: bool,
    block: Option<usize>,
    subblock: Option<usize>,
    threads: usize,
) -> (usize, usize) {
    if prepared {
        let block = block.unwrap_or(16384);
        // The build_db parser will report an invalid thread count.
        let subblock = subblock
            .filter(|&n| n != 0)
            .unwrap_or_else(|| block.div_ceil(threads.max(1)));
        (block, subblock)
    } else {
        let defaults = build_db::BuildOptions::default();
        (
            block.unwrap_or(defaults.block_size),
            subblock.unwrap_or(defaults.subblock_size),
        )
    }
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
    cht_cell_size: String,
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
    push_option(&mut args, "-C", cht_cell_size);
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

/// Prepend `prog` as argv[0] and forward the remaining arguments verbatim. Used for
/// subcommands (`dump_table`, `lookup_accession_numbers`, `k2mask`) whose translated
/// `*_main` parses its own legacy-style argv directly.
fn passthrough_args(prog: &str, args: Vec<String>) -> Vec<String> {
    let mut full_args = vec![prog.to_string()];
    full_args.extend(args);
    full_args
}

// These paths are already returning a failure. A failed stderr write
// must not turn a normal CLI error into a panic in a library caller.
fn report_failure(message: std::fmt::Arguments<'_>) {
    use std::io::Write;
    let _ = writeln!(std::io::stderr().lock(), "{message}");
}

fn diagnostic_stream(
    log: Option<&str>,
    protected: impl FnOnce() -> std::io::Result<Vec<String>>,
) -> Option<Box<dyn std::io::Write>> {
    open_diagnostics(log, |path| {
        crate::dump_table::check_database_outputs(&protected()?, &[path])
    })
}

fn open_diagnostics(
    log: Option<&str>,
    check: impl FnOnce(&str) -> std::io::Result<()>,
) -> Option<Box<dyn std::io::Write>> {
    if let Some(path) = log {
        if let Err(error) = check(path) {
            report_failure(format_args!("Cannot open log {path}: {error}"));
            return None;
        }
    }
    match log {
        Some(path) if crate::utilities::is_stdout_path(path) => Some(Box::new(std::io::stdout())),
        Some(path) => match std::fs::OpenOptions::new()
            .append(true)
            .create(true)
            .open(path)
        {
            Ok(file) => Some(Box::new(file)),
            Err(error) => {
                report_failure(format_args!("Cannot open log {path}: {error}"));
                None
            }
        },
        None => Some(Box::new(std::io::stderr())),
    }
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
/// * `blast2fasta` — convert a nucleotide or protein BLAST DB into FASTA, optionally annotating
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
    let cli = match Cli::try_parse_from(args) {
        Ok(cli) => cli,
        Err(error) => {
            return if error.print().is_ok() {
                error.exit_code()
            } else {
                1
            }
        }
    };

    match cli.command {
        Commands::Classify {
            db,
            threads,
            quick,
            confidence,
            minimum_hit_groups,
            paired,
            single_file_pairs,
            check_pair_order,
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
            merge_policy,
            log,
            mut input,
        } => {
            // Argument checks of the kraken2 wrapper, in its order.
            let threads = threads.unwrap_or_else(wrapper_default_threads);
            if input.is_empty() && !daemon && !paired {
                input.push("-".to_owned());
            }
            let requested = db.or_else(|| std::env::var("KRAKEN2_DEFAULT_DB").ok());
            // Discover partitions under the directory chosen by the Perl
            // wrapper search. Retrying a bare name with the k2 resolver can
            // silently pick an unrelated database in the current directory.
            let resolved = match requested {
                Some(names) if names.contains(',') => {
                    let names = names.split(',').map(str::to_owned).collect::<Vec<_>>();
                    crate::dump_table::resolve_databases(&names)
                }
                name => match wrapper_find_db(name) {
                    Ok(path) => crate::dump_table::resolve_in_search_path(&[path], None),
                    Err(message) => {
                        report_failure(format_args!("kraken2: {}", message.trim_end()));
                        return 255;
                    }
                },
            };
            let partitions = match resolved {
                Ok(paths) => paths,
                Err(error) => {
                    report_failure(format_args!("kraken2: {error}"));
                    return 255;
                }
            };
            let Some(db) = partitions[0].to_str() else {
                report_failure(format_args!("kraken2: database path is not valid UTF-8"));
                return 255;
            };
            let db = db.to_owned();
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
                report_failure(format_args!("kraken2: {}", msg.trim_end()));
                return 255;
            }
            // Compressed input (gzip/bzip2, incl. multi-member) is detected
            // per file by magic bytes in seq.rs, so the compression flags need
            // no further handling.
            use std::io::Write;
            let Some(mut diagnostics) = diagnostic_stream(log.as_deref(), || {
                let mut files = crate::dump_table::database_files(&partitions)?;
                files.extend_from_slice(&input);
                if output.is_none() {
                    files.push(crate::utilities::KRAKEN_OUTPUT_STDOUT.into());
                }
                files.extend(
                    output
                        .iter()
                        .filter(|p| p.as_str() != "-")
                        .chain(&report)
                        .cloned(),
                );
                for template in [&classified_out, &unclassified_out] {
                    files.extend(classify::sequence_paths(
                        template.as_deref(),
                        paired || single_file_pairs,
                    )?);
                }
                Ok(files)
            }) else {
                return 1;
            };
            let args = classify_args(
                db,
                threads,
                quick,
                confidence,
                minimum_hit_groups,
                paired,
                single_file_pairs,
                check_pair_order,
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
            let result = if partitions.len() > 1 {
                classify::classify_multi(&args, &partitions, merge_policy, &mut diagnostics)
            } else {
                classify::classify_with_log(&args, &mut diagnostics)
            };
            if let Err(e) = result {
                if writeln!(diagnostics, "Error: {e}").is_err() {
                    report_failure(format_args!("Error: {e}"));
                }
                return if e.kind() == std::io::ErrorKind::InvalidData {
                    65
                } else {
                    1
                };
            }
        }

        Commands::MergeClassifications {
            db,
            use_names,
            report,
            report_zero_counts,
            use_mpa_style,
            output,
            threads,
            log,
            input,
        } => {
            use std::io::Write;
            let Some(mut diagnostics) = diagnostic_stream(log.as_deref(), || {
                let mut files =
                    crate::dump_table::database_files(&crate::dump_table::resolve_databases(&db)?)?;
                files.push(
                    output
                        .as_deref()
                        .filter(|&p| p != "-")
                        .unwrap_or(crate::utilities::KRAKEN_OUTPUT_STDOUT)
                        .to_owned(),
                );
                files.extend_from_slice(&input);
                files.extend(report.iter().cloned());
                Ok(files)
            }) else {
                return 1;
            };
            let result = crate::dump_table::resolve_databases(&db).and_then(|paths| {
                classify::merge_classifications(
                    &paths,
                    &input,
                    &classify::MergeOptions {
                        output,
                        report,
                        use_names,
                        report_zeros: report_zero_counts,
                        mpa_style: use_mpa_style,
                        threads: threads.unwrap_or_else(wrapper_default_threads),
                    },
                    &mut diagnostics,
                )
            });
            if let Err(error) = result {
                if writeln!(diagnostics, "Error merging classifications: {error}").is_err() {
                    report_failure(format_args!("Error merging classifications: {error}"));
                }
                return 1;
            }
        }

        Commands::Build {
            db,
            parts,
            log,
            special,
            gtdb_files,
            gtdb_server,
            gtdb_split_database,
            gtdb_representatives_only,
            gtdb_use_ncbi_taxonomy,
            no_masking,
            load_factor,
            minimizer_spaces,
            hashtable,
            taxonomy,
            options,
            id_map,
            ncbi_taxonomy_dir,
            kmer_len,
            minimizer_len,
            capacity,
            max_capacity,
            max_db_size,
            threads,
            protein,
            fast_build,
            block_size,
            subblock_size,
            taxid_bits,
            cht_cell_size,
            spaced_seed,
            toggle_mask,
        } => {
            use std::io::Write;
            let Some(mut diagnostics) = open_diagnostics(log.as_deref(), |path| {
                if let Some(server) = &gtdb_server {
                    build_db::check_mirror_log(server, path)?;
                }
                let root = db
                    .as_deref()
                    .ok_or_else(|| std::io::Error::other("missing database directory"))?;
                build_db::check_build_log(
                    std::path::Path::new(root),
                    parts.as_deref(),
                    special.is_some(),
                    path,
                )
            }) else {
                return 1;
            };
            let fail = |out: &mut dyn Write, error: &dyn std::fmt::Display| {
                if writeln!(out, "Error building database: {error}")
                    .and_then(|_| out.flush())
                    .is_err()
                {
                    report_failure(format_args!("Error building database: {error}"));
                }
                1
            };
            let (default_k, default_l, default_spaces) =
                if protein { (15, 12, 0) } else { (35, 31, 7) };
            let kmer_len = kmer_len.unwrap_or(default_k);
            let minimizer_len = minimizer_len.unwrap_or(default_l);
            let spaced_seed = if db.is_some() && spaced_seed.is_none() {
                let spaces = minimizer_spaces.unwrap_or(default_spaces);
                if spaces > minimizer_len / 4 || minimizer_len > 31 {
                    return fail(&mut diagnostics, &"invalid minimizer length or spacing");
                }
                Some("1".repeat(minimizer_len - 2 * spaces) + &"01".repeat(spaces))
            } else {
                spaced_seed
            };
            let threads = threads.unwrap_or_else(|| {
                if db.is_some() {
                    wrapper_default_threads()
                } else {
                    1
                }
            });
            let (block_size, subblock_size) =
                build_block_sizes(db.is_some(), block_size, subblock_size, threads);
            let max_capacity = match max_db_size {
                None => max_capacity,
                Some(bytes) => match max_db_cells(bytes, &cht_cell_size) {
                    Ok(cells) => cells,
                    Err(error) => {
                        return fail(&mut diagnostics, &error);
                    }
                },
            };
            let args = build_db_args(
                hashtable.unwrap_or_else(|| "hash.k2d".to_owned()),
                taxonomy.unwrap_or_else(|| "taxo.k2d".to_owned()),
                options.unwrap_or_else(|| "opts.k2d".to_owned()),
                id_map.unwrap_or_else(|| "seqid2taxid.map".to_owned()),
                ncbi_taxonomy_dir.unwrap_or_else(|| "taxonomy".to_owned()),
                kmer_len,
                minimizer_len,
                capacity.unwrap_or(1),
                if db.is_none() { max_capacity } else { 0 },
                threads,
                protein,
                fast_build,
                block_size,
                subblock_size,
                taxid_bits,
                cht_cell_size,
                spaced_seed,
                toggle_mask,
            );
            let result = if let Some(db) = db {
                let db = std::path::Path::new(&db);
                if special.is_some() {
                    let settings = build_db::GtdbOptions {
                        server: gtdb_server.as_deref().unwrap_or(build_db::GTDB_SERVER),
                        files: gtdb_files.as_deref().expect("required with --special"),
                        split: gtdb_split_database,
                        representatives_only: gtdb_representatives_only,
                        ncbi_taxonomy: gtdb_use_ncbi_taxonomy,
                        mask: !no_masking,
                    };
                    build_db::build_gtdb(
                        db,
                        &settings,
                        &args,
                        capacity,
                        max_capacity,
                        load_factor,
                        &mut diagnostics,
                    )
                } else {
                    build_db::build_prepared(
                        db,
                        parts.as_deref(),
                        &args,
                        capacity,
                        max_capacity,
                        load_factor,
                        &mut diagnostics,
                    )
                }
            } else {
                build_db::build_db_main(&args)
            };
            if let Err(e) = result.and_then(|_| diagnostics.flush()) {
                return fail(&mut diagnostics, &e);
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
            if let Err(e) = estimate::run_estimate_cli(&args) {
                report_failure(format_args!("Error: {e}"));
                return 1;
            }
        }

        Commands::Inspect {
            db,
            output,
            memory_mapping,
            skip_counts,
            use_mpa_style,
            report_zero_counts,
            threads,
            log,
        } => {
            use std::io::Write;
            let threads = threads.unwrap_or_else(wrapper_default_threads);
            // Explicit database lists use the k2 resolver. For the Perl
            // wrapper default, select a single directory in DB_PATH order.
            let db = if db.is_empty() {
                match wrapper_find_db(None).and_then(|path| {
                    std::path::absolute(path)
                        .map_err(|e| e.to_string())?
                        .into_os_string()
                        .into_string()
                        .map_err(|_| "database path is not valid UTF-8".to_owned())
                }) {
                    Ok(path) => vec![path],
                    Err(error) => {
                        report_failure(format_args!(
                            "Error inspecting database: {}",
                            error.trim_end()
                        ));
                        return 1;
                    }
                }
            } else {
                db
            };
            let Some(mut diagnostics) = diagnostic_stream(log.as_deref(), || {
                let mut files =
                    crate::dump_table::database_files(&crate::dump_table::resolve_databases(&db)?)?;
                files.push(
                    output
                        .as_deref()
                        .filter(|&p| p != "-")
                        .unwrap_or(crate::utilities::KRAKEN_OUTPUT_STDOUT)
                        .to_owned(),
                );

                Ok(files)
            }) else {
                return 1;
            };
            if let Err(error) = crate::dump_table::inspect_databases(
                &db,
                output.as_deref(),
                memory_mapping,
                skip_counts,
                use_mpa_style,
                report_zero_counts,
                threads,
            ) {
                if writeln!(diagnostics, "Error inspecting database: {error}").is_err() {
                    report_failure(format_args!("Error inspecting database: {error}"));
                }
                return 1;
            }
        }

        Commands::Download {
            db,
            taxonomy,
            library,
            protein,
            skip_maps,
            no_masking,
        } => {
            if taxonomy {
                if let Err(e) = crate::download::download_taxonomy(&db, skip_maps, protein) {
                    report_failure(format_args!("Error downloading taxonomy: {e}"));
                    return 1;
                }
            }
            if let Some(ref lib_type) = library {
                if let Err(e) = crate::download::download_library_with_masking(
                    &db,
                    lib_type,
                    protein,
                    !no_masking,
                ) {
                    report_failure(format_args!("Error downloading library: {e}"));
                    return 1;
                }
            }
            if !taxonomy && library.is_none() {
                report_failure(format_args!("Specify --taxonomy and/or --library TYPE"));
                return 1;
            }
        }

        Commands::Clean { db, log } => {
            use std::io::Write;
            let Some(mut diagnostics) = open_diagnostics(log.as_deref(), |path| {
                crate::download::check_clean_log(std::path::Path::new(&db), path)
            }) else {
                return 1;
            };
            if let Err(e) = crate::download::clean_db_with_log(
                &db,
                log.as_ref().and(Some(diagnostics.as_mut())),
            ) {
                if writeln!(diagnostics, "Error cleaning database: {e}").is_err() {
                    report_failure(format_args!("Error cleaning database: {e}"));
                }
                return 1;
            }
        }

        Commands::Blast2fasta {
            input,
            output,
            include_taxid,
        } => {
            if let Err(e) = blast::blast_to_fasta(&input, &output, include_taxid) {
                report_failure(format_args!("Error converting BLAST database: {e}"));
                return 1;
            }
        }

        Commands::DumpTable { args } => {
            let args = passthrough_args("dump_table", args);
            if let Err(e) = dump_table::dump_table_main(&args) {
                if is_help(&e) {
                    use std::io::Write;
                    return i32::from(writeln!(std::io::stderr().lock(), "{e}").is_err());
                }
                report_failure(format_args!("Error dumping table: {e}"));
                return 1;
            }
        }

        Commands::LookupAccessionNumbers { args } => {
            let args = passthrough_args("lookup_accession_numbers", args);
            if let Err(e) = lookup::lookup_accession_numbers_main(&args) {
                report_failure(format_args!("Error looking up accession numbers: {e}"));
                return 1;
            }
        }

        Commands::K2mask { args } => {
            let args = passthrough_args("k2mask", args);
            if let Err(e) = dust::k2mask_main(&args) {
                report_failure(format_args!("Error masking low-complexity sequence: {e}"));
                return 1;
            }
        }

        Commands::Mmtest => {
            if let Err(e) = mmtest::run_mmtest_cli() {
                report_failure(format_args!("Error writing minimizer output: {e}"));
                return 1;
            }
        }
    }
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clean_log_appends_and_protects_database_and_cleanup_paths() {
        use std::fs;
        let temp = tempfile::tempdir().unwrap();
        let db = temp.path();
        let partition = db.join("partition");
        fs::create_dir(&partition).unwrap();
        fs::write(partition.join("hash.k2d"), b"index").unwrap();
        fs::hard_link(partition.join("hash.k2d"), db.join("alias.log")).unwrap();
        fs::create_dir(db.join("data")).unwrap();
        fs::write(db.join("data/cache"), b"contents").unwrap();
        let clean = |log: &std::path::Path| {
            run_cli_from([
                "kraken2",
                "clean",
                "--db",
                db.to_str().unwrap(),
                "--log",
                log.to_str().unwrap(),
            ])
        };
        assert_eq!(clean(&db.join("alias.log")), 1);
        assert_eq!(clean(&db.join("data/new.log")), 1);
        #[cfg(target_os = "linux")]
        assert_eq!(clean(std::path::Path::new("/dev/full")), 1);
        assert_eq!(fs::read(db.join("data/cache")).unwrap(), b"contents");
        let path = db.join("clean.log");
        fs::write(&path, "prior\n").unwrap();
        assert_eq!(clean(&path), 0);
        assert!(!db.join("data").exists());
        assert_eq!(fs::read(db.join("alias.log")).unwrap(), b"index");
        let log = fs::read_to_string(path).unwrap();
        assert!(log.starts_with("prior\nRemoving "));
        assert!(log.contains("Removed 8 bytes"));
    }

    #[test]
    fn library_dispatcher_returns_parse_status() {
        assert_eq!(run_cli_from(["kraken2", "--version"]), 0);
        assert_eq!(run_cli_from(["kraken2", "--not-an-option"]), 2);
    }

    #[test]
    fn explicit_help_is_distinct_from_invalid_arguments() {
        for tool in [
            classify::classify_main as fn(&[String]) -> std::io::Result<()>,
            build_db::build_db_main,
            dump_table::dump_table_main,
            estimate::run_estimate_cli,
            blast::blast_to_fasta_main,
        ] {
            assert!(is_help(&tool(&["tool".into(), "-h".into()]).unwrap_err()));
            assert!(!is_help(&tool(&["tool".into()]).unwrap_err()));
        }
    }

    #[test]
    fn blast_prefix_is_passed_as_data() {
        let cli =
            Cli::try_parse_from(["kraken2", "blast2fasta", "--input=-h", "-o", "out"]).unwrap();
        let Commands::Blast2fasta { input, .. } = cli.command else {
            panic!("expected blast2fasta")
        };
        assert_eq!(input, "-h");
    }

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
            true,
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
        assert!(args.contains(&"-c".to_string()));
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
        let cli =
            Cli::try_parse_from(["kraken2", "classify", "--conf", "0.5", "reads.fq"]).unwrap();
        match cli.command {
            Commands::Classify {
                db,
                threads,
                confidence,
                ..
            } => {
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

    #[test]
    fn prepared_build_accepts_open_start_partition_range() {
        let cli =
            Cli::try_parse_from(["kraken2", "build", "--db", "db", "--parts", "-3,5"]).unwrap();
        let Commands::Build { parts, .. } = cli.command else {
            panic!("expected build");
        };
        assert_eq!(parts.as_deref(), Some("-3,5"));
    }

    #[test]
    fn prepared_build_byte_limit_uses_whole_cells() {
        let args = ["kraken2", "build", "--db", "db", "--max-db-size", "1 KiB"];
        let cli = Cli::try_parse_from(args).unwrap();
        let Commands::Build { max_db_size, .. } = cli.command else {
            panic!("expected build")
        };
        assert_eq!(max_db_size, Some(1024));
        assert_eq!(max_db_cells(1024, "32"), Ok(256));
        assert_eq!(max_db_cells(1024, "40"), Ok(204));
        assert!(max_db_cells(4, "40").is_err());
        assert!(Cli::try_parse_from(args.into_iter().chain(["--max-capacity", "9"])).is_err());
        for (size, bytes) in [
            ("16", 16),
            ("1MB", 1_000_000),
            ("2 GiB", 2 << 30),
            ("3 terabytes", 3_000_000_000_000),
            ("1 gebibyte", 1 << 30),
        ] {
            assert_eq!(parse_db_bytes(size).unwrap(), bytes);
        }
        for size in [
            "",
            "0",
            "-1",
            "1.5GB",
            "7 MB!",
            "1MiB2",
            "18446744073709551615 TB",
        ] {
            assert!(parse_db_bytes(size).is_err(), "{size}");
        }
    }

    #[test]
    fn prepared_build_matches_k2_block_defaults_and_aliases() {
        assert_eq!(build_block_sizes(true, None, None, 1), (16384, 16384));
        assert_eq!(build_block_sizes(true, Some(512), None, 3), (512, 171));
        assert_eq!(build_block_sizes(false, None, None, 1), (10485760, 1024));
        assert_eq!(build_block_sizes(false, Some(512), Some(0), 1), (512, 0));
        let cli = Cli::try_parse_from([
            "kraken2",
            "build",
            "--db",
            "db",
            "--threads",
            "3",
            "--sub-block-size",
            "0",
            "--minimum-bits-for-taxid",
            "8",
        ])
        .unwrap();
        let Commands::Build {
            block_size,
            subblock_size,
            threads,
            taxid_bits,
            ..
        } = cli.command
        else {
            panic!("expected build");
        };
        assert_eq!(taxid_bits, 8);
        assert_eq!(
            build_block_sizes(true, block_size, subblock_size, threads.unwrap()),
            (16384, 5462)
        );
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
            "40".to_string(),
            Some("101".to_string()),
            Some("11".to_string()),
        );
        assert_eq!(args[0], "build_db");
        assert!(args.contains(&"-F".to_string()));
        assert!(args.contains(&"-X".to_string()));
        assert!(args.windows(2).any(|pair| pair == ["-C", "40"]));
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

    /// Check that `passthrough_args` puts the program name in argv[0] and preserves
    /// the rest of the user-provided argv untouched.
    #[test]
    fn test_passthrough_args_prefixes_program_name() {
        let args = passthrough_args("dump_table", vec!["-H".to_string(), "hash".to_string()]);
        assert_eq!(args, vec!["dump_table", "-H", "hash"]);
    }
}

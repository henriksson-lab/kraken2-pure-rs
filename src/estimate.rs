use parking_lot::Mutex;
use std::collections::HashSet;
use std::io::{self, Write};

use rayon::prelude::*;

use crate::hash::murmurhash3;
use crate::minimizer::MinimizerScanner;
use crate::seq::BatchSequenceReader;
use crate::types::*;

const RANGE_SECTIONS: usize = 1024;
const RANGE_MASK: u64 = (RANGE_SECTIONS - 1) as u64;
const MAX_N: usize = RANGE_SECTIONS;
const DEFAULT_N: usize = 4;
const DEFAULT_BLOCK_SIZE: usize = 30 * 1024 * 1024;

/// Options for capacity estimation.
pub struct EstimateOptions {
    pub k: usize,
    pub l: usize,
    pub n: usize,
    pub input_is_protein: bool,
    pub threads: usize,
    pub block_size: usize,
    pub spaced_seed_mask: u64,
    pub toggle_mask: u64,
}

impl Default for EstimateOptions {
    /// Return the default capacity-estimation options matching the C++ defaults:
    /// no `k`/`l` set (caller must supply), `n = DEFAULT_N` (4), single-threaded,
    /// 30 MB block size, DNA input, and the default spaced-seed / toggle masks.
    fn default() -> Self {
        EstimateOptions {
            k: 0,
            l: 0,
            n: DEFAULT_N,
            input_is_protein: false,
            threads: 1,
            block_size: DEFAULT_BLOCK_SIZE,
            spaced_seed_mask: DEFAULT_SPACED_SEED_MASK,
            toggle_mask: DEFAULT_TOGGLE_MASK,
        }
    }
}

/// Parse the `estimate_capacity` command-line arguments into [`EstimateOptions`].
///
/// Mirrors the C++ `ParseCommandLine`: short flags `-k`, `-l`, `-n`, `-X`, `-S`,
/// `-T`, `-B`, `-p` are recognised. `-S` and `-T` accept binary bit strings and
/// `-S` triggers spaced-seed mask expansion based on whether input is protein.
/// Errors with `InvalidInput` for missing/illegal values; `-h`/`-?` returns the
/// usage text as an `InvalidInput` error.
pub fn parse_command_line(args: &[String], opts: &mut EstimateOptions) -> io::Result<()> {
    let args = crate::utilities::expand_options(args, "pBnklST", &[])?;
    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" | "-?" => return Err(crate::cli::help_requested(usage(0))),
            "-p" => {
                i += 1;
                let sig = args
                    .get(i)
                    .and_then(|s| s.parse::<isize>().ok())
                    .unwrap_or(0);
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "must have at least 1 thread",
                    ));
                }
                opts.threads = sig as usize;
            }
            "-B" => {
                i += 1;
                let sig = args
                    .get(i)
                    .and_then(|s| s.parse::<isize>().ok())
                    .unwrap_or(0);
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "block size must be positive",
                    ));
                }
                opts.block_size = sig as usize;
            }
            "-n" => {
                i += 1;
                let sig = args
                    .get(i)
                    .and_then(|s| s.parse::<isize>().ok())
                    .unwrap_or(0);
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "n must be positive integer",
                    ));
                }
                if sig as usize > MAX_N {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("n must be no more than {}", MAX_N),
                    ));
                }
                opts.n = sig as usize;
            }
            "-k" => {
                i += 1;
                let sig = args
                    .get(i)
                    .and_then(|s| s.parse::<isize>().ok())
                    .unwrap_or(0);
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "k must be positive integer",
                    ));
                }
                opts.k = sig as usize;
            }
            "-l" => {
                i += 1;
                let sig = args
                    .get(i)
                    .and_then(|s| s.parse::<isize>().ok())
                    .unwrap_or(0);
                if sig < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "l must be positive integer",
                    ));
                }
                if sig > 31 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "l must be no more than 31",
                    ));
                }
                opts.l = sig as usize;
            }
            "-X" => opts.input_is_protein = true,
            "-S" => {
                i += 1;
                opts.spaced_seed_mask = args
                    .get(i)
                    .and_then(|s| u64::from_str_radix(s, 2).ok())
                    .ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidInput, "invalid binary mask")
                    })?;
            }
            "-T" => {
                i += 1;
                opts.toggle_mask = args
                    .get(i)
                    .and_then(|s| u64::from_str_radix(s, 2).ok())
                    .ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidInput, "invalid binary mask")
                    })?;
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown option: {other}"),
                ))
            }
        }
        i += 1;
    }

    if opts.spaced_seed_mask != DEFAULT_SPACED_SEED_MASK {
        crate::utilities::expand_spaced_seed_mask(
            &mut opts.spaced_seed_mask,
            if opts.input_is_protein {
                BITS_PER_CHAR_PRO as i32
            } else {
                BITS_PER_CHAR_DNA as i32
            },
        );
    }
    if opts.k == 0 || opts.l == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "missing mandatory integer parameter",
        ));
    }
    if opts.k < opts.l {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "k cannot be less than l",
        ));
    }
    validate_estimate(opts)
}

/// Return the human-readable usage text for `estimate_capacity`.
///
/// Unlike the C++ `usage()` (which writes to stderr and `exit()`s), this
/// version returns the message as a `String` so callers decide how to surface it.
pub fn usage(_exit_code: i32) -> String {
    [
        "Usage: estimate_capacity <options>",
        "",
        "Options (*mandatory):",
        "* -k INT        Set length of k-mers",
        "* -l INT        Set length of minimizers",
        "  -n INT        Set maximum qualifying hash code",
        "  -X            Input sequences are proteins",
        "  -S BITSTRING  Spaced seed mask",
        "  -T BITSTRING  Minimizer ordering toggle mask",
        "  -B INT        Read block size",
        "  -p INT        Number of threads",
    ]
    .join("\n")
}

/// Process a single sequence for capacity estimation.
///
/// Scans `seq` with a [`MinimizerScanner`] configured from `opts`, hashes each
/// non-ambiguous minimizer with MurmurHash3, and inserts it into the bucket in
/// `sets` selected by the low `log2(RANGE_SECTIONS)` bits of the hash, but only
/// when that bucket index is `< opts.n` (the range-partitioning sample size).
/// Protein sequences are terminated with `*` if they aren't already.
/// Non-ASCII input, invalid dimensions or an undersized bucket array return an error before
/// the supplied sets are modified.
pub fn process_sequence(
    seq: &str,
    opts: &EstimateOptions,
    sets: &mut [HashSet<u64>],
) -> io::Result<()> {
    validate_estimate(opts)?;
    if !seq.is_ascii() || seq.contains('\0') {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "sequence must be ASCII without NUL bytes",
        ));
    }
    if sets.len() < opts.n {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "not enough estimate buckets",
        ));
    }
    process_validated_sequence(seq, opts, sets);
    Ok(())
}

fn process_validated_sequence(seq: &str, opts: &EstimateOptions, sets: &mut [HashSet<u64>]) {
    let mut seq_str = seq.to_string();

    // Add terminator for protein sequences if not already there
    if opts.input_is_protein && !seq_str.is_empty() && !seq_str.ends_with('*') {
        seq_str.push('*');
    }

    let mut scanner = MinimizerScanner::new(
        opts.k as isize,
        opts.l as isize,
        opts.spaced_seed_mask,
        !opts.input_is_protein,
        opts.toggle_mask,
        CURRENT_REVCOM_VERSION,
    );
    scanner.load_sequence(&seq_str, 0, usize::MAX);

    while let Some(minimizer) = scanner.next_minimizer() {
        if scanner.is_ambiguous() {
            continue;
        }
        let hash_code = murmurhash3(minimizer);
        let idx = (hash_code & RANGE_MASK) as usize;
        if idx < opts.n {
            sets[idx].insert(minimizer);
        }
    }
}

/// Drive the parallel range-partitioned minimizer estimation.
///
/// Spawns `opts.threads` rayon workers that pull sequences from a shared
/// [`BatchSequenceReader`] (reading FASTA/FASTQ from stdin). Each worker
/// maintains its own vector of `opts.n` `HashSet`s tracking distinct minimizers
/// whose hash code falls in the first `n` of `RANGE_SECTIONS` (1024) buckets;
/// per-worker sets are merged at the end. The returned capacity estimate
/// extrapolates the observed distinct count by `RANGE_SECTIONS / opts.n`
/// (with `+1` to guarantee a non-zero result), matching the C++
/// `ProcessSequences` formula. Empty input returns zero.
pub fn process_sequences(opts: &EstimateOptions) -> io::Result<usize> {
    validate_estimate(opts)?;
    let threads = opts.threads.max(1);
    let n = opts.n;
    let block_size = opts.block_size;
    let mut reader = BatchSequenceReader::new(None)?;
    if !reader.load_batch(1) {
        reader.finish()?;
        return Ok(0);
    }
    let reader = Mutex::new(reader);

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(io::Error::other)?;

    let vector_of_sets: Vec<Vec<HashSet<u64>>> = pool.install(|| {
        (0..threads)
            .into_par_iter()
            .map(|_| {
                let mut sets: Vec<HashSet<u64>> = (0..n).map(|_| HashSet::new()).collect();
                loop {
                    let seq_str: Option<String> = {
                        let mut r = reader.lock();
                        let mut got = r.next_sequence().map(|s| s.seq.clone());
                        while got.is_none() {
                            if !r.load_input_block(block_size) {
                                break;
                            }
                            got = r.next_sequence().map(|s| s.seq.clone());
                        }
                        got
                    };
                    match seq_str {
                        Some(s) => process_validated_sequence(&s, opts, &mut sets),
                        None => break,
                    }
                }
                sets
            })
            .collect()
    });

    reader.into_inner().finish()?;
    let mut iter = vector_of_sets.into_iter();
    let mut sets = iter
        .next()
        .unwrap_or_else(|| (0..n).map(|_| HashSet::new()).collect());
    for worker_sets in iter {
        for (j, s) in worker_sets.into_iter().enumerate() {
            sets[j].extend(s);
        }
    }

    extrapolate(&sets)
}

/// Entry point used by the `estimate_capacity` CLI shim.
///
/// Parses `args`, then runs [`process_sequences`] which reads sequences from
/// stdin and returns the extrapolated distinct-minimizer count.
pub fn estimate_capacity_main(args: &[String]) -> io::Result<usize> {
    let mut opts = EstimateOptions::default();
    parse_command_line(args, &mut opts)?;
    process_sequences(&opts)
}

/// Write a capacity estimate only when stdin contains sequences.
pub fn run_estimate_cli(args: &[String]) -> io::Result<()> {
    let capacity = estimate_capacity_main(args)?;
    if capacity != 0 {
        let mut out = io::stdout().lock();
        writeln!(out, "{capacity}")?;
        out.flush()?;
    }
    Ok(())
}

/// Estimate the number of distinct minimizers in the input (from stdin).
///
/// Single-threaded library variant of [`process_sequences`]: streams FASTA/FASTQ
/// from stdin in `opts.block_size` chunks, accumulating distinct minimizers in
/// `opts.n` range-partitioned `HashSet`s, then extrapolates the sample by
/// `RANGE_SECTIONS / opts.n`. Returns the estimated capacity.
pub fn estimate_capacity(opts: &EstimateOptions) -> io::Result<usize> {
    estimate_inputs(std::iter::once(None), opts)
}

/// Estimate capacity from a list of files (instead of stdin).
///
/// Library-friendly counterpart to [`estimate_capacity`] that opens each input
/// file in turn through [`BatchSequenceReader`] and accumulates a single shared
/// set of range-partitioned distinct-minimizer buckets across all inputs before
/// extrapolating by `RANGE_SECTIONS / opts.n`.
pub fn estimate_capacity_from_files(
    filenames: &[String],
    opts: &EstimateOptions,
) -> io::Result<usize> {
    estimate_inputs(filenames.iter().map(|name| Some(name.as_str())), opts)
}

fn estimate_inputs<'a>(
    inputs: impl Iterator<Item = Option<&'a str>>,
    opts: &EstimateOptions,
) -> io::Result<usize> {
    validate_estimate(opts)?;
    let mut sets: Vec<HashSet<u64>> = (0..opts.n).map(|_| HashSet::new()).collect();
    let mut saw_record = false;
    for input in inputs {
        let mut reader = BatchSequenceReader::new(input)?;
        while reader.load_input_block(opts.block_size) {
            while let Some(seq) = reader.next_sequence() {
                saw_record = true;
                process_validated_sequence(&seq.seq, opts, &mut sets);
            }
        }
        reader.finish()?;
    }
    if !saw_record {
        return Ok(0);
    }
    extrapolate(&sets)
}

fn extrapolate(sets: &[HashSet<u64>]) -> io::Result<usize> {
    let count = 1 + sets.iter().map(|s| s.len() as u128).sum::<u128>();
    usize::try_from(count * RANGE_SECTIONS as u128 / sets.len() as u128).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "estimated capacity exceeds host limits",
        )
    })
}

fn validate_estimate(opts: &EstimateOptions) -> io::Result<()> {
    crate::minimizer::validate_lengths(opts.k, opts.l, !opts.input_is_protein)?;
    if opts.block_size == 0 || !(1..=rayon::max_num_threads()).contains(&opts.threads) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "block size must be positive and thread count must be within Rayon limits",
        ));
    }
    let n = opts.n;
    if !(1..=MAX_N).contains(&n) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "n must be between 1 and 1024",
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn estimate_distinguishes_empty_files_from_short_sequences() {
        let input = tempfile::NamedTempFile::new().unwrap();
        let paths = [input.path().to_str().unwrap().to_owned()];
        let opts = EstimateOptions {
            k: 5,
            l: 3,
            n: 1024,
            ..Default::default()
        };
        assert_eq!(estimate_capacity_from_files(&paths, &opts).unwrap(), 0);
        std::fs::write(input.path(), ">short\nAC\n").unwrap();
        assert_eq!(estimate_capacity_from_files(&paths, &opts).unwrap(), 1);
        assert!(estimate_capacity_from_files(
            &paths,
            &EstimateOptions {
                block_size: 0,
                ..opts
            }
        )
        .is_err());
        assert!(estimate_capacity_from_files(&paths, &EstimateOptions { n: 0, ..opts }).is_err());
    }

    /// Verify that `-k`, `-l`, `-n`, `-B`, `-p` flags populate [`EstimateOptions`].
    #[test]
    fn test_parse_command_line() {
        let args = vec![
            "estimate_capacity".to_string(),
            "-k".to_string(),
            "35".to_string(),
            "-l".to_string(),
            "31".to_string(),
            "-n".to_string(),
            "4".to_string(),
            "-B".to_string(),
            "1024".to_string(),
            "-p".to_string(),
            "2".to_string(),
        ];
        let mut opts = EstimateOptions::default();
        parse_command_line(&args, &mut opts).unwrap();
        assert_eq!(opts.k, 35);
        assert_eq!(opts.l, 31);
        assert_eq!(opts.n, 4);
        assert_eq!(opts.block_size, 1024);
        assert_eq!(opts.threads, 2);
    }

    #[test]
    fn attached_and_invalid_options() {
        let parse = |args: &str| {
            let args = args
                .split_whitespace()
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let mut opts = EstimateOptions::default();
            parse_command_line(&args, &mut opts).map(|()| opts)
        };
        assert_eq!(parse("estimate_capacity -k5 -l3 -n1024").unwrap().n, 1024);
        assert!(parse("estimate_capacity -k20 -l16 -X").is_err());
        assert!(parse("estimate_capacity -X -k20 -l15").is_ok());
        assert!(parse(&format!(
            "estimate_capacity -k5 -l3 -p{}",
            rayon::max_num_threads() + 1
        ))
        .is_err());
        for bad in ["-a", "-n", "-Sabc", "-T"] {
            assert!(parse(&format!("estimate_capacity -k5 -l3 {bad}")).is_err());
        }
    }

    /// Sanity-check that `usage()` mentions the program name and the `-k` flag.
    #[test]
    fn test_usage() {
        let text = usage(0);
        assert!(text.contains("Usage: estimate_capacity <options>"));
        assert!(text.contains("-k INT"));
    }

    /// Smoke-test that processing a short DNA string produces at least one
    /// minimizer in the range-partitioned hash-set buckets.
    #[test]
    fn test_process_sequence() {
        let opts = EstimateOptions {
            k: 5,
            l: 3,
            n: RANGE_SECTIONS,
            ..Default::default()
        };
        let mut sets: Vec<HashSet<u64>> = (0..opts.n).map(|_| HashSet::new()).collect();
        assert!(process_sequence("ACGTACGTACGT", &opts, &mut sets[..opts.n - 1]).is_err());
        assert!(process_sequence("A", &EstimateOptions::default(), &mut sets).is_err());
        assert!(process_sequence("ACGTACGTé", &opts, &mut sets).is_err());
        assert!(process_sequence("ACGT\0ACGT", &opts, &mut sets).is_err());
        assert!(sets.iter().all(HashSet::is_empty));
        process_sequence("ACGTACGTACGT", &opts, &mut sets).unwrap();
        assert!(sets.iter().map(|s| s.len()).sum::<usize>() > 0);
    }
}

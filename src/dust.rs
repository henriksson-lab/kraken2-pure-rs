use std::collections::VecDeque;
use std::io::{self, Write};
use std::path::Path;

use rayon::prelude::*;

use crate::seq::BatchSequenceReader;
use crate::types::Sequence;

const DEFAULT_WINDOW_SIZE: i32 = 64;
const DEFAULT_THRESHOLD: i32 = 20;
const DEFAULT_LINE_WIDTH: usize = 72;
const DEFAULT_BATCH_SIZE: usize = 64;
const INPUT_BLOCK_BYTES: usize = 8 * 1024 * 1024;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PerfectInterval {
    pub start: i64,
    pub finish: i64,
    pub left: i32,
    pub right: i64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MaskRange {
    pub start: i64,
    pub finish: i64,
}

#[derive(Debug, Clone)]
pub struct SDust {
    pub kmers: VecDeque<i32>,
    pub perfect_intervals: Vec<PerfectInterval>,
    pub ranges: Vec<MaskRange>,
    pub seq: Sequence,
    pub cw: [i32; 64],
    pub cv: [i32; 64],
    // A window with n equal triplets contributes n*(n-1)/2.
    pub rw: i64,
    pub rv: i64,
    pub l: i32,
    pub window_size: i32,
    pub threshold: i32,
    pub replace_masked_with: Option<u8>,
}

impl Default for SDust {
    fn default() -> Self {
        Self {
            kmers: VecDeque::new(),
            perfect_intervals: Vec::new(),
            ranges: Vec::new(),
            seq: Sequence::default(),
            cw: [0; 64],
            cv: [0; 64],
            rw: 0,
            rv: 0,
            l: 0,
            window_size: DEFAULT_WINDOW_SIZE,
            threshold: DEFAULT_THRESHOLD,
            replace_masked_with: None,
        }
    }
}

impl SDust {
    /// Construct an `SDust` instance with all defaults (window size 64,
    /// threshold 20, lowercase masking). Convenience alias used by callers
    /// that don't need to override any parameters.
    pub fn default_new() -> Self {
        Self::default()
    }

    /// Construct a tuned `SDust` instance. `window_size` controls the
    /// sliding-window length over triplets, `threshold` is the score gate
    /// (higher = stricter, default 20), and `replace_masked_with` overrides
    /// the default lowercase-masking policy with a fixed character.
    pub fn new(window_size: i32, threshold: i32, replace_masked_with: Option<u8>) -> Self {
        Self {
            window_size: window_size.max(3),
            threshold: threshold.max(0),
            replace_masked_with,
            ..Default::default()
        }
    }

    /// Clear all per-sequence state (k-mer queue, perfect intervals, mask
    /// ranges, counters) so the same `SDust` can be reused for the next
    /// contiguous run of valid DNA characters.
    pub fn reset(&mut self) {
        self.kmers.clear();
        self.perfect_intervals.clear();
        self.ranges.clear();
        self.cw.fill(0);
        self.cv.fill(0);
        self.l = 0;
        self.rw = 0;
        self.rv = 0;
    }

    /// Return the byte that should replace `c` at a masked position. Defaults
    /// to the ASCII lowercase of `c`; overridden when the user passes
    /// `-r/--replace-masked-with` to use a fixed character (e.g. `N`).
    fn process_masked_nucleotide(&self, c: u8) -> u8 {
        self.replace_masked_with
            .filter(u8::is_ascii)
            .unwrap_or_else(|| c.to_ascii_lowercase())
    }
}

/// Map an ASCII nucleotide byte to a 2-bit code: A/a=0, C/c=1, G/g=2,
/// T/t=3, and anything else (including N and IUPAC ambiguity codes) to 4
/// to signal "not a valid DNA base". Mirrors the `asc2dna` lookup table in
/// the original C++.
fn asc2dna(c: u8) -> u8 {
    match c {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

/// Return the usage text for `k2mask`, parameterised by the program name as
/// it appeared in argv[0].
pub fn usage(prog: &str) -> String {
    format!(
        "usage: {prog} [-T | -level threshold] [-W | -window window size] [-i | -in input file]\n [-w | -width sequence width] [-o | -out output file] [-r | -replace-masked-with char]\n [-f | -outfmt output format] [-t | -threads threads]\n"
    )
}

/// Return `true` if `filename` refers to an existing path. Mirrors the
/// `fileExists` helper from the original C++ `k2mask`.
pub fn file_exists(filename: &str) -> bool {
    Path::new(filename).exists()
}

/// Case-insensitive equality check for two ASCII strings, mirroring the
/// `stricasecmp` helper from the original C++ used to compare format names.
pub fn stricasecmp(s1: &str, s2: &str) -> bool {
    s1.eq_ignore_ascii_case(s2)
}

/// Advance the SDust sliding window by one triplet `t` (a packed 3-base
/// integer in 0..64). Maintains the dual counters `cw`/`rw` (whole window)
/// and `cv`/`rv` (suffix subwindow used for "perfect" detection): increments
/// for the new triplet, evicts the oldest triplet when the window is full,
/// and trims the suffix whenever the new triplet would drive its score over
/// twice the threshold. These invariants are what let `find_perfect` run in
/// amortised constant time per base.
pub fn shift_window(sd: &mut SDust, t: i32) {
    let mut s;
    if sd.kmers.len() as i32 >= sd.window_size.max(3) - 2 {
        s = sd.kmers.pop_front().unwrap();
        sd.cw[s as usize] -= 1;
        sd.rw -= i64::from(sd.cw[s as usize]);
        if sd.l > sd.kmers.len() as i32 {
            sd.l -= 1;
            sd.cv[s as usize] -= 1;
            sd.rv -= i64::from(sd.cv[s as usize]);
        }
    }
    sd.kmers.push_back(t);
    sd.l += 1;
    sd.rw += i64::from(sd.cw[t as usize]);
    sd.cw[t as usize] += 1;
    sd.rv += i64::from(sd.cv[t as usize]);
    sd.cv[t as usize] += 1;
    if i64::from(sd.cv[t as usize]) * 10 > i64::from(sd.threshold) * 2 {
        loop {
            let idx = sd.kmers.len() - sd.l as usize;
            s = sd.kmers[idx];
            sd.cv[s as usize] -= 1;
            sd.rv -= i64::from(sd.cv[s as usize]);
            sd.l -= 1;
            if s == t {
                break;
            }
        }
    }
}

/// Flush perfect intervals that have fallen out of the active window into
/// `ranges`, merging adjacent or overlapping intervals with the previous
/// range. Called once per window-step; intervals whose `start < window_start`
/// are committed and removed from `perfect_intervals`.
pub fn save_masked_regions(sd: &mut SDust, window_start: impl Into<i64>) {
    let window_start = window_start.into();
    let mut saved = false;
    if sd.perfect_intervals.is_empty() || sd.perfect_intervals.last().unwrap().start >= window_start
    {
        return;
    }
    let p = *sd.perfect_intervals.last().unwrap();
    if let Some(last_range) = sd.ranges.last_mut() {
        let start = last_range.start;
        let finish = last_range.finish;
        if p.start <= finish {
            *last_range = MaskRange {
                start,
                finish: p.finish.max(finish),
            };
            saved = true;
        }
    }
    if !saved {
        sd.ranges.push(MaskRange {
            start: p.start,
            finish: p.finish,
        });
    }
    while let Some(last) = sd.perfect_intervals.last() {
        if last.start < window_start {
            sd.perfect_intervals.pop();
        } else {
            break;
        }
    }
}

/// Identify maximal "perfect" low-complexity intervals inside the current
/// window and insert them into `perfect_intervals` sorted by start position.
/// Walks the suffix of the k-mer queue from right to left, updating a copy of
/// the suffix counter array; an interval is recorded whenever its score
/// `right * 10 > threshold * length` and it dominates any previously stored
/// interval at the same anchor. Caller must have already ensured the current
/// window is above threshold (`rw * 10 > l * threshold`).
pub fn find_perfect(sd: &mut SDust, window_start: impl Into<i64>) {
    let window_start = window_start.into();
    let mut cv = sd.cv;
    let mut max_left = 0;
    let mut max_right = 0i64;
    let mut new_left;
    let mut new_right = sd.rv;

    for i in (0..=(sd.kmers.len() as i32 - sd.l - 1)).rev() {
        let kmer = sd.kmers[i as usize];
        new_right += i64::from(cv[kmer as usize]);
        cv[kmer as usize] += 1;
        new_left = sd.kmers.len() as i32 - i - 1;
        if i128::from(new_right) * 10 > i128::from(sd.threshold) * i128::from(new_left) {
            let mut j = 0usize;
            while j < sd.perfect_intervals.len()
                && sd.perfect_intervals[j].start >= i64::from(i) + window_start
            {
                let p = sd.perfect_intervals[j];
                if max_right == 0
                    || i128::from(p.right) * i128::from(max_left)
                        > i128::from(max_right) * i128::from(p.left)
                {
                    max_left = p.left;
                    max_right = p.right;
                }
                j += 1;
            }
            if max_right == 0
                || i128::from(new_right) * i128::from(max_left)
                    >= i128::from(max_right) * i128::from(new_left)
            {
                max_left = new_left;
                max_right = new_right;
                let p = PerfectInterval {
                    start: i64::from(i) + window_start,
                    finish: sd.kmers.len() as i64 + 2 + window_start,
                    left: new_left,
                    right: new_right,
                };
                sd.perfect_intervals.insert(j, p);
            }
        }
    }
}

/// Run the symmetric DUST algorithm over `seq[..size]`. For each valid base,
/// shift the triplet code into the window, save any committed perfect
/// intervals, advance the window counters, and (when the whole-window score
/// crosses threshold) call `find_perfect` to record new candidate intervals.
/// `_offset` is retained for parity with the C++ signature; positions are
/// recorded relative to the start of the slice.
pub fn run_symmetric_dust(sd: &mut SDust, seq: &mut [u8], size: usize, _offset: i32) {
    let mut triplet = 0i32;
    let mut window_start = 0i64;
    let mut l = 0i64;
    for &base_char in seq.iter().take(size) {
        let base = asc2dna(base_char);
        if base < 4 {
            l += 1;
            triplet = ((triplet << 2) | i32::from(base)) & 63;
            if l >= 3 {
                window_start = (l - i64::from(sd.window_size.max(3))).max(0);
                save_masked_regions(sd, window_start);
                shift_window(sd, triplet);
                if i128::from(sd.rw) * 10 > i128::from(sd.l) * i128::from(sd.threshold) {
                    find_perfect(sd, window_start);
                }
            }
        }
    }
    while !sd.perfect_intervals.is_empty() {
        save_masked_regions(sd, window_start);
        window_start += 1;
    }
}

/// Write `seq` to `out` as a FASTA record, wrapping the sequence body at
/// `width` characters per line. The optional comment is appended to the
/// header line separated by a single space.
pub fn print_fasta(seq: &Sequence, out: &mut dyn Write, width: usize) -> io::Result<()> {
    if width == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "width must be positive",
        ));
    }
    // Wrapping can promote a marker inside a sequence to the first byte
    // of a line, which changes how a subsequent FASTA reader parses it.
    if !crate::download::valid_fasta_header(&seq.header)
        || seq.comment.contains(['\0', '\r', '\n'])
        || !crate::download::valid_fasta_line(&seq.seq)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid masked FASTA record",
        ));
    }
    write!(out, ">{}", seq.header)?;
    if !seq.comment.is_empty() {
        write!(out, " {}", seq.comment)?;
    }
    writeln!(out)?;
    let bytes = seq.seq.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let end = (i + width).min(bytes.len());
        out.write_all(&bytes[i..end])?;
        writeln!(out)?;
        i = end;
    }
    out.flush()
}

/// Mask the sequence held in `sd.seq` in place. Splits the sequence at
/// invalid bases (N and other non-ACGT bytes), uppercases each run of valid
/// DNA, runs symmetric DUST over the run, then rewrites each computed range
/// using `process_masked_nucleotide`. The internal state is reset between
/// runs so the same `SDust` can process multiple contiguous regions of one
/// record.
pub fn mask(sd: &mut SDust) -> &mut SDust {
    let mut seq_bytes = std::mem::take(&mut sd.seq.seq).into_bytes();
    mask_bytes(sd, &mut seq_bytes);
    sd.seq.seq = String::from_utf8(seq_bytes).expect("masking changes only ASCII bytes");
    sd
}

fn mask_bytes(sd: &mut SDust, seq_bytes: &mut [u8]) {
    let mut i = 0usize;
    while i < seq_bytes.len() {
        if asc2dna(seq_bytes[i]) != 4 {
            let start = i;
            loop {
                seq_bytes[i] = seq_bytes[i].to_ascii_uppercase();
                if i + 1 == seq_bytes.len() || asc2dna(seq_bytes[i + 1]) == 4 {
                    break;
                }
                i += 1;
            }
            run_symmetric_dust(sd, &mut seq_bytes[start..=i], i - start + 1, start as i32);
            for range in &sd.ranges {
                for pos in range.start..range.finish {
                    seq_bytes[start + pos as usize] =
                        sd.process_masked_nucleotide(seq_bytes[start + pos as usize]);
                }
            }
            sd.reset();
        }
        i += 1;
    }
}

/// Build a fresh `SDust` with the supplied parameters, hand it ownership of
/// `seq`, mask it, and return the masked `Sequence`. Used as the per-task
/// worker for the rayon parallel pipeline so each thread has its own state.
fn mask_owned(
    mut seq: Sequence,
    window_size: i32,
    threshold: i32,
    replace_masked_with: Option<u8>,
) -> Sequence {
    let mut sd = SDust::new(window_size, threshold, replace_masked_with);
    sd.seq = std::mem::take(&mut seq);
    mask(&mut sd);
    sd.seq
}

fn validate_mask_paths(infile: &str, outfile: &str) -> io::Result<()> {
    // Regular output files are staged, so in-place masking is supported.
    // Appending directly to an input through stdout can feed it back forever.
    let mut stream = crate::utilities::is_stdout_path(outfile);
    if !stream {
        match std::fs::metadata(outfile) {
            Ok(meta) => stream = !meta.is_file(),
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
    }
    if stream {
        let input = if infile == "/dev/stdin" { "-" } else { infile };
        crate::utilities::check_output_paths(&[input.to_owned()], &[outfile])?;
    }
    Ok(())
}

/// CLI entry point for `k2mask`. Parses arguments (window, threshold, in/out
/// paths, output format, thread count, replacement character), reads FASTA
/// records in batches, and writes wrapped FASTA output. With multiple
/// threads, the caller drives I/O and waits while the pool masks each batch.
pub fn k2mask_main(args: &[String]) -> io::Result<()> {
    let prog = args.first().map(String::as_str).unwrap_or("k2mask");
    let mut line_width = DEFAULT_LINE_WIDTH;
    let mut threads = 1usize;
    let mut infile = "/dev/stdin".to_string();
    let mut outfile = "/dev/stdout".to_string();
    let mut window_size = DEFAULT_WINDOW_SIZE;
    let mut threshold = DEFAULT_THRESHOLD;
    let mut replace_masked_with: Option<u8> = None;

    let args = crate::utilities::expand_options(
        args,
        "WTiowftr",
        &[
            ("window", 'W'),
            ("level", 'T'),
            ("in", 'i'),
            ("out", 'o'),
            ("width", 'w'),
            ("outfmt", 'f'),
            ("threads", 't'),
            ("replace-masked-with", 'r'),
            ("help", 'h'),
        ],
    )?;
    let mut i = 1usize;
    while i < args.len() {
        let invalid = || io::Error::new(io::ErrorKind::InvalidInput, usage(prog));
        match args[i].as_str() {
            "-W" => {
                i += 1;
                window_size = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .filter(|&w| w >= 3)
                    .ok_or_else(invalid)?;
            }
            "-T" => {
                i += 1;
                threshold = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .filter(|&t| t >= 0)
                    .ok_or_else(invalid)?;
            }
            "-i" => {
                i += 1;
                infile = args[i].clone();
            }
            "-o" => {
                i += 1;
                outfile = args[i].clone();
            }
            "-w" => {
                i += 1;
                line_width = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .filter(|&w| w > 0)
                    .ok_or_else(invalid)?;
            }
            "-f" => {
                i += 1;
                let arg = args[i].as_str();
                if !stricasecmp(arg, "fasta") {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("{prog}:  currently only supports outputting FASTA."),
                    ));
                }
            }
            "-t" => {
                i += 1;
                threads = args
                    .get(i)
                    .and_then(|s| s.parse().ok())
                    .filter(|n| (1..=rayon::max_num_threads()).contains(n))
                    .ok_or_else(invalid)?;
            }
            "-r" => {
                i += 1;
                let arg = args[i].as_str();
                // Wrapped output may put this character at the start of a
                // line. Do not let a mask create a header or comment.
                if arg.len() != 1
                    || !arg.as_bytes()[0].is_ascii_graphic()
                    || matches!(arg.as_bytes()[0], b'>' | b'@' | b'+' | b';' | b'#')
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("{prog}: -r expects a single printable FASTA sequence character"),
                    ));
                }
                replace_masked_with = Some(arg.as_bytes()[0]);
            }
            "-h" => {
                return Err(io::Error::new(io::ErrorKind::InvalidInput, usage(prog)));
            }
            _ => {
                return Err(io::Error::new(io::ErrorKind::InvalidInput, usage(prog)));
            }
        }
        i += 1;
    }

    validate_mask_paths(&infile, &outfile)?;
    let mut reader = if infile == "/dev/stdin" {
        BatchSequenceReader::new(None)?
    } else {
        BatchSequenceReader::new(Some(&infile))?
    };

    crate::utilities::write_converted_file(&outfile, |out| {
        // The caller waits in pool.install, so all requested threads can mask.
        let worker_threads = threads;
        let pool = (threads > 1)
            .then(|| {
                rayon::ThreadPoolBuilder::new()
                    .num_threads(worker_threads)
                    .build()
            })
            .transpose()
            .map_err(io::Error::other)?;
        while reader.load_bounded_batch(DEFAULT_BATCH_SIZE.max(worker_threads), INPUT_BLOCK_BYTES) {
            let batch: Vec<_> = std::iter::from_fn(|| reader.take_sequence()).collect();
            let processed: Vec<Sequence> = if let Some(pool) = &pool {
                pool.install(|| {
                    batch
                        .into_par_iter()
                        .map(|seq| mask_owned(seq, window_size, threshold, replace_masked_with))
                        .collect()
                })
            } else {
                batch
                    .into_iter()
                    .map(|seq| mask_owned(seq, window_size, threshold, replace_masked_with))
                    .collect()
            };
            for seq in &processed {
                print_fasta(seq, out, line_width)?;
            }
        }
        reader.finish()
    })
}

/// Compatibility wrapper retained for existing callers.
pub fn mask_low_complexity(seq: &mut [u8], threshold: usize) {
    let threshold = i32::try_from(threshold).unwrap_or(i32::MAX);
    let mut sd = SDust::new(DEFAULT_WINDOW_SIZE, threshold, None);
    mask_bytes(&mut sd, seq);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mask_accepts_long_and_attached_options() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("input");
        let output = dir.path().join("output");
        std::fs::write(&input, ">seq\nACGTACGT\n").unwrap();
        assert!(k2mask_main(&[
            "k2mask".into(),
            format!("-t{}", rayon::max_num_threads() + 1)
        ])
        .is_err());
        for flags in ["-width 4", "--width=4", "-w4", "-w 4"] {
            let mut args = vec![
                "k2mask".to_string(),
                format!("-in={}", input.display()),
                format!("-o{}", output.display()),
            ];
            args.extend(flags.split_whitespace().map(str::to_owned));
            k2mask_main(&args).unwrap();
            assert_eq!(
                std::fs::read_to_string(&output).unwrap(),
                ">seq\nACGT\nACGT\n"
            );
        }
    }

    #[test]
    fn mask_replacement_cannot_change_record_boundaries() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("input");
        let output = dir.path().join("output");
        std::fs::write(&input, format!(">id\n{}\n", "A".repeat(80))).unwrap();
        std::fs::write(&output, "previous").unwrap();
        let run = |symbol: &str| {
            k2mask_main(&[
                "k2mask".into(),
                format!("-i{}", input.display()),
                format!("-o{}", output.display()),
                "-r".into(),
                symbol.into(),
            ])
        };
        for symbol in [">", "@", "+", ";", "#", " ", "\t", "\r", "\n", "\0", "\x7f"] {
            assert_eq!(run(symbol).unwrap_err().kind(), io::ErrorKind::InvalidInput);
            assert_eq!(std::fs::read(&output).unwrap(), b"previous");
        }
        for symbol in ["N", "x", "X", "*", "-"] {
            run(symbol).unwrap();
            let masked = std::fs::read_to_string(&output).unwrap();
            assert!(masked.lines().nth(1).unwrap().contains(symbol));
        }
    }

    #[cfg(unix)]
    #[test]
    fn mask_rejects_shared_fifo_before_open() {
        let dir = tempfile::tempdir().unwrap();
        let pipe = dir.path().join("pipe");
        let link = dir.path().join("link");
        assert!(std::process::Command::new("mkfifo")
            .arg(&pipe)
            .status()
            .unwrap()
            .success());
        std::fs::hard_link(&pipe, &link).unwrap();
        let error =
            validate_mask_paths(pipe.to_str().unwrap(), link.to_str().unwrap()).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
    }

    #[cfg(unix)]
    #[test]
    fn mask_stages_symlink_to_input() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("input");
        let link = dir.path().join("link");
        std::fs::write(&input, ">abc\nACGT\n").unwrap();
        std::os::unix::fs::symlink(&input, &link).unwrap();
        k2mask_main(&[
            "k2mask".into(),
            format!("-i{}", input.display()),
            format!("-o{}", link.display()),
        ])
        .unwrap();
        assert!(link.is_symlink());
        assert_eq!(std::fs::read(input).unwrap(), b">abc\nACGT\n");
    }

    #[test]
    fn mask_keeps_previous_output_if_input_is_malformed() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("input");
        let output = dir.path().join("output");
        std::fs::write(&input, "@ok\nACGT\n+\nIIII\n@bad\nACGT\n+\nI\n").unwrap();
        std::fs::write(&output, "previous").unwrap();
        let args = [
            "k2mask".to_string(),
            format!("-i{}", input.display()),
            format!("-o{}", output.display()),
        ];
        assert!(k2mask_main(&args).is_err());
        for marker in ['>', '+', '@'] {
            std::fs::write(&input, format!(">id\nAC{marker}GT\n")).unwrap();
            let mut wrapped = args.to_vec();
            wrapped.push("-w2".into());
            assert_eq!(
                k2mask_main(&wrapped).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        assert_eq!(std::fs::read(output).unwrap(), b"previous");
    }

    #[test]
    fn mask_does_not_publish_a_truncated_compressed_input() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("input");
        let output = dir.path().join("output");
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(&b">x\nACGT\n".repeat(DEFAULT_BATCH_SIZE + 1))
            .unwrap();
        let mut data = gz.finish().unwrap();
        data.pop();
        std::fs::write(&input, data).unwrap();
        std::fs::write(&output, "previous").unwrap();
        let args = [
            "k2mask".to_string(),
            "-t2".to_string(),
            format!("-i{}", input.display()),
            format!("-o{}", output.display()),
        ];
        assert!(k2mask_main(&args).is_err());
        assert_eq!(std::fs::read(output).unwrap(), b"previous");
    }

    #[test]
    fn uracil_breaks_dust_runs_and_high_thresholds_do_not_overflow() {
        let mut seq = *b"aaaaauaaaaa";
        mask_low_complexity(&mut seq, DEFAULT_THRESHOLD as usize);
        assert_eq!(&seq, b"AAAAAuAAAAA");
        mask_low_complexity(&mut seq, i32::MAX as usize);
        assert_eq!(&seq, b"AAAAAuAAAAA");
    }

    #[test]
    fn long_record_offsets_do_not_wrap() {
        let mut sd = SDust::new(64, 0, None);
        for _ in 0..4 {
            shift_window(&mut sd, 0);
        }
        let start = i64::from(i32::MAX) - 1;
        find_perfect(&mut sd, start);
        save_masked_regions(&mut sd, start + 10);
        assert_eq!(
            sd.ranges,
            [MaskRange {
                start,
                finish: start + 6
            }]
        );
    }

    #[test]
    fn large_window_scores_and_thresholds_do_not_wrap() {
        let mut sd = SDust::new(100_000, i32::MAX, None);
        let mut data = vec![b'A'; 100_000];
        let len = data.len();
        run_symmetric_dust(&mut sd, &mut data, len, 0);
        assert_eq!(sd.rw, 99_998_i64 * 99_997 / 2);
        assert_eq!(sd.rw, sd.rv);
        assert!(sd.ranges.is_empty());
        let mut data = *b"aaaaaaaaaaaa\xffaaaaaaaaaaaa";
        mask_low_complexity(&mut data, usize::MAX);
        assert_eq!(&data, b"AAAAAAAAAAAA\xffAAAAAAAAAAAA");
    }

    #[test]
    fn test_file_exists_and_stricasecmp() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        assert!(file_exists(tmp.path().to_str().unwrap()));
        assert!(stricasecmp("FaStA", "fasta"));
        assert!(!stricasecmp("fasta", "fastq"));
    }

    #[test]
    fn test_shift_window_updates_counts() {
        let mut sd = SDust::default();
        shift_window(&mut sd, 3);
        shift_window(&mut sd, 3);
        assert_eq!(sd.kmers.len(), 2);
        assert_eq!(sd.cw[3], 2);
        assert!(sd.rw >= 1);
    }

    #[test]
    fn test_mask_low_complexity_masks_repeats() {
        let mut seq = b"AAAAAAAAAAAAAAAAAAAA".to_vec();
        mask_low_complexity(&mut seq, DEFAULT_THRESHOLD as usize);
        assert!(seq.iter().any(u8::is_ascii_lowercase));
    }

    #[test]
    fn test_print_fasta_wraps_lines() {
        let seq = Sequence {
            header: "seq1".to_string(),
            comment: "comment".to_string(),
            seq: "ACGTACGT".to_string(),
            ..Default::default()
        };
        let mut out = Vec::new();
        print_fasta(&seq, &mut out, 4).unwrap();
        assert_eq!(
            String::from_utf8(out).unwrap(),
            ">seq1 comment\nACGT\nACGT\n"
        );
    }

    #[test]
    fn test_k2mask_main_writes_masked_fasta() {
        let input = tempfile::NamedTempFile::new().unwrap();
        std::fs::write(input.path(), b">r1\nAAAAAAAAAAAAAAA\n>r2\nACGTNACGT\n").unwrap();
        let output = tempfile::NamedTempFile::new().unwrap();
        let args = vec![
            "k2mask".to_string(),
            "-i".to_string(),
            input.path().to_str().unwrap().to_string(),
            "-o".to_string(),
            output.path().to_str().unwrap().to_string(),
            "-w".to_string(),
            "6".to_string(),
            "-t".to_string(),
            "2".to_string(),
        ];
        k2mask_main(&args).unwrap();
        let text = std::fs::read_to_string(output.path()).unwrap();
        assert!(text.contains(">r1"));
        assert!(text.contains(">r2"));
        assert!(text.contains("aaaaaa") || text.contains("AAAAAA"));
    }

    #[test]
    fn test_mask_preserves_non_dna_gaps() {
        let mut sd = SDust::default();
        sd.seq.seq = "AAAAANNNNAAAAA".to_string();
        mask(&mut sd);
        assert_eq!(&sd.seq.seq[5..9], "NNNN");
    }

    #[test]
    fn test_usage_contains_expected_flags() {
        let text = usage("k2mask");
        assert!(text.contains("usage: k2mask"));
        assert!(text.contains("-replace-masked-with"));
    }
}

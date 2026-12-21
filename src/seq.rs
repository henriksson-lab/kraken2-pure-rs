#[cfg(unix)]
mod paired_pipes;
use std::fs::File;
use std::io::{self, BufReader, Read};

use crate::types::{Sequence, SequenceFormat};

/// Batched sequence reader for FASTA/FASTQ files.
/// Replaces the C++ BatchSequenceReader (which wraps kseq.h).
/// Supports gzip, bzip2 and xz input detected by magic bytes.
pub struct BatchSequenceReader {
    kseq: KSeq,
    seqs: Vec<Sequence>,
    curr: usize,
    size: usize,
    file_format: SequenceFormat,
    first_fault: Option<String>,
    fault_count: usize,
}

// ---------------------------------------------------------------------------
// The parser follows kseq record boundaries with RC2 format detection
// and deferred reporting for malformed FASTQ quality strings.
const KS_BUFSIZE: usize = 64 * 1024;
const KS_SEP_SPACE: i32 = 0;
const KS_SEP_LINE: i32 = 2;

/// C-locale `isspace`.
#[inline]
fn c_isspace(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

struct KStream {
    f: Box<dyn Read + Send>,
    buf: Vec<u8>,
    begin: usize,
    end: usize,
    is_eof: bool,
    error: Option<io::Error>,
}

impl KStream {
    fn new(f: Box<dyn Read + Send>) -> Self {
        KStream {
            f,
            buf: vec![0u8; KS_BUFSIZE],
            begin: 0,
            end: 0,
            is_eof: false,
            error: None,
        }
    }

    /// Refill the buffer and retain any read error for the caller.
    fn fill(&mut self) -> usize {
        loop {
            match self.f.read(&mut self.buf) {
                Ok(n) => return n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(error) => {
                    self.error = Some(error);
                    return 0;
                }
            }
        }
    }

    #[inline]
    fn eof(&self) -> bool {
        self.is_eof && self.begin >= self.end
    }

    #[inline]
    fn getc(&mut self) -> i32 {
        if self.is_eof && self.begin >= self.end {
            return -1;
        }
        if self.begin >= self.end {
            self.begin = 0;
            self.end = self.fill();
            if self.end == 0 {
                self.is_eof = true;
                return -1;
            }
        }
        let c = self.buf[self.begin] as i32;
        self.begin += 1;
        c
    }

    fn getuntil2(
        &mut self,
        delimiter: i32,
        s: &mut Vec<u8>,
        mut dret: Option<&mut i32>,
        append: bool,
    ) -> i64 {
        let mut gotany = false;
        if let Some(d) = dret.as_deref_mut() {
            *d = 0;
        }
        if !append {
            s.clear();
        }
        loop {
            if self.begin >= self.end {
                if !self.is_eof {
                    self.begin = 0;
                    self.end = self.fill();
                    if self.end == 0 {
                        self.is_eof = true;
                        break;
                    }
                } else {
                    break;
                }
            }
            let window = &self.buf[self.begin..self.end];
            let off = if delimiter == KS_SEP_LINE {
                memchr::memchr(b'\n', window)
            } else {
                // KS_SEP_SPACE (the only other mode kseq_read uses)
                window.iter().position(|&b| c_isspace(b))
            };
            let i = match off {
                Some(o) => self.begin + o,
                None => self.end,
            };
            gotany = true;
            s.extend_from_slice(&self.buf[self.begin..i]);
            self.begin = i + 1;
            if i < self.end {
                if let Some(d) = dret.as_deref_mut() {
                    *d = self.buf[i] as i32;
                }
                break;
            }
        }
        if !gotany && self.eof() {
            return -1;
        }
        if delimiter == KS_SEP_LINE && s.last() == Some(&b'\r') {
            s.pop();
        }
        s.len() as i64
    }
}

struct KSeq {
    f: KStream,
    name: Vec<u8>,
    comment: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    last_char: i32,
    quality_record: bool,
    recover_records: bool,
}

impl KSeq {
    fn new(f: Box<dyn Read + Send>) -> Self {
        KSeq {
            f: KStream::new(f),
            name: Vec::new(),
            comment: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            last_char: 0,
            quality_record: false,
            recover_records: false,
        }
    }

    /// Only blank lines and comments may precede a record marker, including
    /// after a complete FASTQ quality span.
    fn find_header(&mut self, first_record: bool) -> io::Result<()> {
        let mut at_start = first_record;
        loop {
            let mut first = self.f.getc();
            // The BOM belongs to the stream, before any blank or comment lines.
            // Read through getc so compressed and fragmented input behave alike.
            if at_start && first == 0xef && self.f.getc() == 0xbb && self.f.getc() == 0xbf {
                first = self.f.getc();
            }
            at_start = false;
            if first < 0 {
                return self.f.error.take().map_or(Ok(()), Err);
            }
            if matches!(first as u8, b'>' | b'@') {
                self.last_char = first;
                return Ok(());
            }
            let comment = matches!(first as u8, b'#' | b';');
            let mut c = first;
            while c >= 0 && c != b'\n' as i32 {
                if c == 0 || (!comment && !matches!(c as u8, b' ' | b'\r' | b'\t')) {
                    return Err(self.f.error.take().unwrap_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            if first_record {
                                "unrecognized sequence file format"
                            } else {
                                "unexpected data after FASTQ quality values"
                            },
                        )
                    }));
                }
                c = self.f.getc();
            }
        }
    }

    /// Handle complete four-line FASTQ records already in the current buffer.
    /// Multiline records and records that cross a refill use the general parser.
    fn read_fastq_record(&mut self) -> Option<i64> {
        if self.last_char != 0 || self.f.begin >= self.f.end {
            return None;
        }
        let block = &self.f.buf[self.f.begin..self.f.end];
        if block.first() != Some(&b'@') {
            return None;
        }
        let mut lines = memchr::memchr_iter(b'\n', block);
        let (header_end, seq_end, plus_end, qual_end) =
            (lines.next()?, lines.next()?, lines.next()?, lines.next()?);
        fn strip_cr(line: &[u8]) -> &[u8] {
            line.strip_suffix(b"\r").unwrap_or(line)
        }
        let header = &block[1..header_end];
        let sequence = &block[header_end + 1..seq_end];
        let plus = &block[seq_end + 1..plus_end];
        let qual = &block[plus_end + 1..qual_end];
        if plus.first() != Some(&b'+')
            || sequence.is_empty()
            || matches!(sequence.first(), Some(b'@' | b'>' | b'+'))
        {
            return None;
        }
        let sequence = strip_cr(sequence);
        let qual = strip_cr(qual);
        if sequence.len() != qual.len() {
            return None;
        }

        let name_end = header
            .iter()
            .position(|&byte| c_isspace(byte))
            .unwrap_or(header.len());
        self.name.clear();
        self.name.extend_from_slice(&header[..name_end]);
        self.comment.clear();
        if name_end < header.len() {
            self.comment
                .extend_from_slice(strip_cr(&header[name_end + 1..]));
        }
        self.seq.clear();
        self.seq.extend_from_slice(sequence);
        self.qual.clear();
        self.qual.extend_from_slice(qual);
        self.quality_record = true;
        self.f.begin += qual_end + 1;
        Some(sequence.len() as i64)
    }

    /// Returns >=0 (sequence length), -1 (end of file), -2 (truncated or
    /// mismatched quality string), exactly as kseq_read().
    fn read(&mut self, first_record: bool) -> i64 {
        if let Some(len) = self.read_fastq_record() {
            return len;
        }
        self.quality_record = false;
        if self.last_char == 0 {
            if let Err(error) = self.find_header(first_record) {
                self.f.error = Some(error);
                return -1;
            }
            if self.last_char == 0 {
                return -1;
            }
        }
        let ks = &mut self.f;
        // Recovery changes how a malformed read is reported, not its format.
        let expects_quality = self.last_char == b'@' as i32;
        self.last_char = 0;
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        let mut c = 0;
        if ks.getuntil2(KS_SEP_SPACE, &mut self.name, Some(&mut c), false) < 0 {
            ks.error.get_or_insert_with(|| {
                io::Error::new(io::ErrorKind::InvalidData, "truncated sequence header")
            });
            return -1;
        }
        if c != b'\n' as i32 {
            ks.getuntil2(KS_SEP_LINE, &mut self.comment, None, false);
        }
        loop {
            c = ks.getc();
            if c == -1 || c == b'>' as i32 || c == b'+' as i32 || c == b'@' as i32 {
                break;
            }
            if c == b'\n' as i32 {
                continue;
            }
            self.seq.push(c as u8);
            ks.getuntil2(KS_SEP_LINE, &mut self.seq, None, true);
        }
        if c == b'>' as i32 || c == b'@' as i32 {
            self.last_char = c;
        }
        if c != b'+' as i32 {
            return if expects_quality {
                -2
            } else {
                self.seq.len() as i64
            };
        }
        if !expects_quality {
            ks.error = Some(io::Error::new(
                io::ErrorKind::InvalidData,
                "unexpected FASTQ separator in a FASTA record",
            ));
            return -1;
        }
        loop {
            c = ks.getc();
            if c == -1 || c == b'\n' as i32 {
                break;
            }
        }
        if c == -1 {
            return -2;
        }
        // An empty read still needs a (blank) quality line.
        loop {
            if ks.getuntil2(KS_SEP_LINE, &mut self.qual, None, true) < 0 {
                return -2;
            }
            if self.qual.len() >= self.seq.len() {
                break;
            }
        }
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return -2;
        }
        self.quality_record = true;
        self.seq.len() as i64
    }
}

// The public Sequence uses UTF-8 strings. Replacing bad bytes with U+FFFD
// would silently change identifiers, base counts and quality positions.
fn assign_record(out: &mut Sequence, raw: &KSeq) -> io::Result<()> {
    fn assign(dst: &mut String, src: &[u8], field: &str, ascii: bool) -> io::Result<()> {
        let invalid = || {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "invalid {} in sequence {field}",
                    if ascii { "ASCII" } else { "UTF-8" }
                ),
            )
        };
        if memchr::memchr(0, src).is_some() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("NUL byte in sequence {field}"),
            ));
        }
        if ascii && !src.is_ascii() {
            return Err(invalid());
        }
        let text = std::str::from_utf8(src).map_err(|_| invalid())?;
        dst.clear();
        dst.push_str(text);
        Ok(())
    }
    if raw.name.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "empty sequence identifier",
        ));
    }
    assign(&mut out.header, &raw.name, "identifier", false)?;
    assign(&mut out.comment, &raw.comment, "comment", false)?;
    assign(&mut out.seq, &raw.seq, "bases", true)?;
    assign(&mut out.quals, &raw.qual, "qualities", true)?;
    Ok(())
}

/// Open a file, auto-detecting compression from its magic bytes.
///
/// Matches the `kraken2` wrapper, which sniffs the gzip (`1f 8b`) / bzip2
/// (`BZh`) magic and pipes input through `gzip -dc` / `bzip2 -dc`; those
/// decode multi-member streams (concatenated gzip, bgzip), so the
/// multi-member decoders are used here.
pub(crate) fn open_possibly_compressed(filename: &str) -> io::Result<Box<dyn Read + Send>> {
    detect_compression(File::open(filename)?)
}

// An inherited stdin may be nonblocking. Like RC2's ReadSome, wait for
// the producer on EAGAIN. Polling preserves the caller's descriptor flags.
#[cfg(unix)]
struct WaitForInput<R>(R);

#[cfg(unix)]
impl<R: Read + std::os::fd::AsRawFd> Read for WaitForInput<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        loop {
            match self.0.read(buf) {
                Err(e) if e.kind() == io::ErrorKind::WouldBlock => {}
                result => return result,
            }
            let mut fd = libc::pollfd {
                fd: self.0.as_raw_fd(),
                events: libc::POLLIN,
                revents: 0,
            };
            // SAFETY: fd is one initialized pollfd. The reader owns its
            // descriptor throughout the call.
            if unsafe { libc::poll(&mut fd, 1, -1) } < 0 {
                return Err(io::Error::last_os_error());
            }
        }
    }
}

fn sequence_stdin() -> impl Read + Send {
    #[cfg(unix)]
    return WaitForInput(io::stdin());
    #[cfg(not(unix))]
    return io::stdin();
}

pub(crate) fn open_saved_inputs(
    paths: &[String],
) -> io::Result<Vec<BufReader<Box<dyn Read + Send>>>> {
    #[cfg(unix)]
    let readers = paired_pipes::saved_inputs(paths)?
        .into_iter()
        .map(detect_compression);
    #[cfg(not(unix))]
    let readers = paths.iter().map(|path| open_possibly_compressed(path));
    readers.map(|reader| reader.map(BufReader::new)).collect()
}

fn detect_compression(reader: impl Read + Send + 'static) -> io::Result<Box<dyn Read + Send>> {
    let mut reader = BufReader::new(reader);
    // A pipe can split the signature across several reads. Stop probing as
    // soon as no signature matches, then replay every byte to the decoder.
    let signatures: &[&[u8]] = &[b"\x1f\x8b", b"BZh", b"\xfd7zXZ\0"];
    let mut prefix = Vec::with_capacity(6);
    while signatures
        .iter()
        .any(|sig| sig.len() > prefix.len() && sig.starts_with(&prefix))
    {
        let mut byte = [0];
        // An underlying UnexpectedEof is a read error, distinct from a
        // normal short file. read_exact would collapse these two cases.
        match reader.read(&mut byte) {
            Ok(0) => break,
            Ok(_) => prefix.push(byte[0]),
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    let kind = signatures.iter().position(|sig| *sig == prefix);
    let file = io::Cursor::new(prefix).chain(reader);
    match kind {
        Some(0) => Ok(Box::new(flate2::read::MultiGzDecoder::new(file))),
        Some(1) => Ok(Box::new(bzip2::read::MultiBzDecoder::new(file))),
        Some(2) => Ok(Box::new(lzma_rust2::XzReader::new(file, true))),
        _ => Ok(Box::new(file)),
    }
}

impl BatchSequenceReader {
    /// Open a file for reading. If filename is None, reads from stdin.
    /// Automatically decompresses gzip, bzip2 and xz files.
    pub fn new(filename: Option<&str>) -> io::Result<Self> {
        let reader: Box<dyn Read + Send> = match filename {
            Some(f) => open_possibly_compressed(f)?,
            None => detect_compression(sequence_stdin())?,
        };

        Ok(BatchSequenceReader {
            kseq: KSeq::new(reader),
            seqs: Vec::new(),
            curr: 0,
            size: 0,
            file_format: SequenceFormat::AutoDetect,
            first_fault: None,
            fault_count: 0,
        })
    }

    /// Create a reader from any `Read` source (e.g., in-memory bytes).
    ///
    /// # Example
    /// ```
    /// use kraken2_pure_rs::seq::BatchSequenceReader;
    /// let data = b">seq1\nACGT\n>seq2\nTTTT\n";
    /// let mut reader = BatchSequenceReader::from_reader(std::io::Cursor::new(data));
    /// reader.load_block(1000);
    /// let seq = reader.next_sequence().unwrap();
    /// assert_eq!(seq.header, "seq1");
    /// ```
    pub fn from_reader<R: Read + Send + 'static>(reader: R) -> Self {
        BatchSequenceReader {
            kseq: KSeq::new(Box::new(reader)),
            seqs: Vec::new(),
            curr: 0,
            size: 0,
            file_format: SequenceFormat::AutoDetect,
            first_fault: None,
            fault_count: 0,
        }
    }

    /// Load a block of sequences totaling at least `block_size` bases.
    /// Returns true if at least one sequence was loaded.
    pub fn load_block(&mut self, block_size: usize) -> bool {
        let mut total = 0;
        self.size = 0;
        self.curr = 0;

        while total < block_size {
            if self.size >= self.seqs.len() {
                self.seqs.push(Sequence::default());
            }
            // Take ownership of the slot temporarily so we can pass &mut Sequence
            // without simultaneously borrowing &mut self.
            let mut slot = std::mem::take(&mut self.seqs[self.size]);
            let ok = self.read_one_into(&mut slot);
            let seq_len = slot.seq.len();
            self.seqs[self.size] = slot;
            if !ok {
                break;
            }
            self.size += 1;
            total += seq_len;
        }

        self.size > 0
    }

    /// Load a batch of exactly `record_count` sequences.
    /// Returns true if at least one sequence was loaded.
    pub fn load_batch(&mut self, record_count: usize) -> bool {
        self.load_bounded_batch(record_count, usize::MAX)
    }

    /// Build and estimation stream blocks by payload bytes. Bound the number
    /// of record slots independently, even when every record is empty.
    pub(crate) fn load_input_block(&mut self, bytes: usize) -> bool {
        self.load_bounded_batch(65_536, bytes)
    }

    /// Stop at the first whole record reaching the payload budget. Keep a
    /// separate count limit so small or empty records cannot grow unbounded.
    pub(crate) fn load_bounded_batch(&mut self, record_count: usize, mut remaining: usize) -> bool {
        self.curr = 0;
        self.size = 0;

        // A large record can occur at a different slot in every block.
        // Reuse at most one block's worth of old string allocations.
        if remaining != usize::MAX {
            let mut reuse = remaining;
            if let Some(first) = self.seqs.iter().position(|slot| {
                let bytes = slot.header.capacity()
                    + slot.comment.capacity()
                    + slot.seq.capacity()
                    + slot.quals.capacity();
                if bytes > reuse {
                    return true;
                }
                reuse -= bytes;
                false
            }) {
                self.seqs.truncate(first);
            }
        }

        for i in 0..record_count {
            if i == self.seqs.len() {
                self.seqs.push(Sequence::default());
            }
            let mut slot = std::mem::take(&mut self.seqs[i]);
            let ok = self.read_one_into(&mut slot);
            let bytes = slot.header.len() + slot.comment.len() + slot.seq.len() + slot.quals.len();
            self.seqs[i] = slot;
            if !ok {
                break;
            }
            self.size += 1;
            remaining = remaining.saturating_sub(bytes);
            if remaining == 0 {
                break;
            }
        }

        self.size > 0
    }

    /// Get the next sequence from the current batch.
    pub fn next_sequence(&mut self) -> Option<&Sequence> {
        if self.size > 0 && self.curr < self.size {
            let idx = self.curr;
            self.curr += 1;
            Some(&self.seqs[idx])
        } else {
            None
        }
    }

    pub(crate) fn take_sequence(&mut self) -> Option<Sequence> {
        if self.curr >= self.size {
            return None;
        }
        let idx = self.curr;
        self.curr += 1;
        Some(std::mem::take(&mut self.seqs[idx]))
    }

    /// Last-detected file format (FASTA or FASTQ). `AutoDetect` until the
    /// first record has been read.
    pub fn file_format(&self) -> SequenceFormat {
        self.file_format
    }

    /// Read one sequence (FASTA or FASTQ) from the stream.
    /// Mimics kseq.h behavior: header is text after @/> up to whitespace,
    /// comment is the rest of the header line.
    pub(crate) fn read_one(&mut self) -> Option<Sequence> {
        let mut s = Sequence::default();
        if self.read_one_into(&mut s) {
            Some(s)
        } else {
            None
        }
    }

    pub(crate) fn second_mate(stream: impl Read + Send + 'static) -> Self {
        Self::deferred_mate(move || Ok(Box::new(stream)))
    }

    // Don't wait for mate two's writer or signature until the first record
    // is valid or a clean EOF requires checking for an extra mate.
    fn deferred_mate(
        open: impl FnOnce() -> io::Result<Box<dyn Read + Send>> + Send + 'static,
    ) -> Self {
        type Opener = Box<dyn FnOnce() -> io::Result<Box<dyn Read + Send>> + Send>;
        struct Deferred {
            open: Option<Opener>,
            decoded: Box<dyn Read + Send>,
        }
        impl Read for Deferred {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                if let Some(open) = self.open.take() {
                    self.decoded = detect_compression(open()?)?;
                }
                self.decoded.read(buf)
            }
        }
        let mut reader = Self::from_reader(Deferred {
            open: Some(Box::new(open)),
            decoded: Box::new(io::empty()),
        });
        reader.kseq.recover_records = true;
        reader
    }

    /// Open both ends of a FIFO pair before probing either compression
    /// signature. A producer may wait for both open calls before sending data.
    pub(crate) fn for_classification(
        first: Option<&str>,
        second: Option<&str>,
    ) -> io::Result<(Self, Option<Self>)> {
        fn open(path: &str) -> io::Result<Box<dyn Read + Send>> {
            match path {
                "-" => Ok(Box::new(sequence_stdin())),
                _ => Ok(Box::new(File::open(path)?)),
            }
        }
        fn prepare(stream: Box<dyn Read + Send>) -> io::Result<BatchSequenceReader> {
            let mut reader = BatchSequenceReader::from_reader(detect_compression(stream)?);
            reader.kseq.recover_records = true;
            Ok(reader)
        }
        #[cfg(unix)]
        if let Some(right) = second {
            use std::os::unix::fs::FileTypeExt;
            let left = first.unwrap_or("-");
            let is_pipe = |path: &str| -> io::Result<bool> {
                let meta = if path == "-" {
                    crate::utilities::stdin_file()?.metadata()?
                } else {
                    std::fs::metadata(path)?
                };
                Ok(meta.file_type().is_fifo())
            };
            if is_pipe(left)? {
                if is_pipe(right)? {
                    let (left, right) = paired_pipes::open(left, right)?;
                    return Ok((prepare(Box::new(left))?, Some(Self::second_mate(right))));
                }
                let right = open(right)?;
                let left = open(left)?;
                return Ok((prepare(left)?, Some(Self::second_mate(right))));
            }
            if right != "-" && is_pipe(right)? {
                let path = right.to_owned();
                let second = Self::deferred_mate(move || open(&path));
                return Ok((prepare(open(left)?)?, Some(second)));
            }
        }
        let first = open(first.unwrap_or("-"))?;
        let second = second.map(open).transpose()?;
        Ok((prepare(first)?, second.map(Self::second_mate)))
    }

    /// Distinguish a hard read failure from clean EOF without consuming
    /// the error that finish() must report.
    pub(crate) fn has_read_error(&self) -> bool {
        self.kseq.f.error.is_some()
    }

    /// Return any input error after the last block has been consumed.
    pub fn finish(mut self) -> io::Result<()> {
        if let Some(error) = self.kseq.f.error.take() {
            return Err(error);
        }
        if let Some(mut message) = self.first_fault {
            if self.fault_count > 1 {
                message.push_str(&format!(
                    ", and {} further malformed records",
                    self.fault_count - 1
                ));
            }
            message.push_str(". Their bases were classified with the rest");
            return Err(io::Error::new(io::ErrorKind::InvalidData, message));
        }
        Ok(())
    }

    /// Refill an existing record, reusing its string allocations.
    pub(crate) fn read_one_into(&mut self, out: &mut Sequence) -> bool {
        if self.kseq.f.error.is_some() {
            return false;
        }
        let status = self
            .kseq
            .read(self.file_format == SequenceFormat::AutoDetect);
        if self.kseq.f.error.is_some() {
            return false;
        }
        if status == -2 {
            let message = || {
                format!(
                    "malformed FASTQ record {:?} has {} bases and {} quality values",
                    String::from_utf8_lossy(&self.kseq.name),
                    self.kseq.seq.len(),
                    self.kseq.qual.len()
                )
            };
            if !self.kseq.recover_records {
                self.kseq.f.error = Some(io::Error::new(io::ErrorKind::InvalidData, message()));
                return false;
            }
            self.fault_count += 1;
            self.first_fault.get_or_insert_with(message);
        } else if status < 0 {
            return false;
        }
        if let Err(error) = assign_record(out, &self.kseq) {
            self.kseq.f.error = Some(error);
            return false;
        }
        // A malformed read retains its measured scores for masking but
        // is written as FASTA so we do not emit mismatched FASTQ lengths.
        self.file_format = if self.kseq.quality_record && status >= 0 {
            SequenceFormat::Fastq
        } else {
            SequenceFormat::Fasta
        };
        out.format = self.file_format;
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[cfg(unix)]
    #[test]
    fn nonblocking_input_waits_for_signature_and_payload() {
        use std::os::unix::fs::OpenOptionsExt;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("input");
        assert!(std::process::Command::new("mkfifo")
            .arg(&path)
            .status()
            .unwrap()
            .success());
        let reader = File::options()
            .read(true)
            .custom_flags(libc::O_NONBLOCK)
            .open(&path)
            .unwrap();
        let mut writer = File::options().write(true).open(path).unwrap();
        let sender = std::thread::spawn(move || {
            for bytes in [&b">"[..], b"read\nACGT\n"] {
                std::thread::sleep(std::time::Duration::from_millis(10));
                writer.write_all(bytes).unwrap();
            }
        });
        let stream = detect_compression(WaitForInput(reader)).unwrap();
        let mut reader = BatchSequenceReader::from_reader(stream);
        assert_eq!(reader.read_one().unwrap().seq, "ACGT");
        reader.finish().unwrap();
        sender.join().unwrap();
    }

    #[test]
    fn bounded_batches_keep_whole_records_and_preserve_order() {
        let mut reader =
            BatchSequenceReader::from_reader(&b"@a\nAAAA\n+\n!!!!\n>b\nTT\n>c\nA\n"[..]);
        assert!(reader.load_bounded_batch(64, 8));
        assert_eq!(reader.next_sequence().unwrap().header, "a");
        assert!(reader.next_sequence().is_none());
        assert!(reader.load_bounded_batch(64, 8));
        assert_eq!(reader.next_sequence().unwrap().header, "b");
        assert_eq!(reader.next_sequence().unwrap().header, "c");
        reader.finish().unwrap();
    }

    #[test]
    fn input_blocks_release_oversized_slots_between_reads() {
        let large = "A".repeat(4096);
        let input = format!(">a\n{large}\n>b\nT\n>c\n{large}\n>d\nG\n");
        let mut reader = BatchSequenceReader::from_reader(io::Cursor::new(input));
        assert!(reader.load_input_block(128));
        assert_eq!(reader.next_sequence().unwrap().seq, large);
        assert!(reader.load_input_block(128));
        assert_eq!(reader.next_sequence().unwrap().seq, "T");
        assert_eq!(reader.next_sequence().unwrap().seq, large);
        assert!(reader.load_input_block(128));
        assert_eq!(reader.next_sequence().unwrap().seq, "G");
        assert!(reader.seqs.iter().all(|slot| slot.seq.capacity() <= 128));
        reader.finish().unwrap();
    }

    #[test]
    fn input_blocks_bound_empty_reads_and_count_header_bytes() {
        let mut reader = BatchSequenceReader::from_reader(io::Cursor::new(
            ">a\n".repeat(65_537) + ">b long header\nAC\n>c\nGT\n",
        ));
        assert!(reader.load_input_block(usize::MAX));
        assert_eq!(reader.size, 65_536);
        assert!(reader.load_input_block(8));
        assert_eq!(reader.next_sequence().unwrap().header, "a");
        assert_eq!(reader.next_sequence().unwrap().header, "b");
        assert!(reader.next_sequence().is_none());
        assert!(reader.load_input_block(8));
        assert_eq!(reader.next_sequence().unwrap().header, "c");
        assert!(!reader.load_input_block(8));
        reader.finish().unwrap();
    }

    #[test]
    fn large_batch_request_only_allocates_for_available_reads() {
        let mut reader = BatchSequenceReader::from_reader(&b">x\nACGT\n"[..]);
        assert!(reader.load_batch(usize::MAX));
        assert_eq!(reader.next_sequence().unwrap().header, "x");
        assert!(reader.next_sequence().is_none());
        reader.finish().unwrap();
    }

    #[test]
    fn invalid_bytes_are_reported_without_rewriting_records() {
        for data in [
            &b">x\xff\nAC\n"[..],
            b">x \xff\nAC\n",
            b">x\0bad\nAC\n",
            b"@x\nAC\n+\n!\0\n",
            b">",
            b"@",
            b">\nACGT\n",
            b"@ comment\nA\n+\n!\n",
            b">read\nAC\n+\n!!\n",
            b">x\nA\xff\n",
            b"@x\nAA\n+\n!\xff\n",
            b"@x\nAA\n+\n\xc3\xa9\n",
        ] {
            let mut reader = BatchSequenceReader::from_reader(data);
            reader.kseq.recover_records = true;
            assert!(!reader.load_batch(1));
            assert_eq!(
                reader.finish().unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
        let mut reader = BatchSequenceReader::from_reader(">@é δ\nACGT\n".as_bytes());
        assert!(reader.load_batch(1));
        assert_eq!(reader.next_sequence().unwrap().comment, "δ");
        reader.finish().unwrap();
    }

    #[test]
    fn compression_probe_propagates_unexpected_eof_from_source() {
        struct Broken;
        impl Read for Broken {
            fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
                Err(io::ErrorKind::UnexpectedEof.into())
            }
        }
        assert!(
            matches!(detect_compression(Broken), Err(e) if e.kind() == io::ErrorKind::UnexpectedEof)
        );
        let mut second = BatchSequenceReader::second_mate(Broken);
        assert!(second.read_one().is_none());
        assert_eq!(
            second.finish().unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
    }

    #[test]
    fn concatenated_compressed_streams_report_truncated_last_member() {
        let input = b">x\nAAAA\n";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(input).unwrap();
        let mut bz = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::fast());
        bz.write_all(input).unwrap();
        // xz -1 of the same input. The crate only enables XZ decoding.
        let xz = vec![
            253, 55, 122, 88, 90, 0, 0, 4, 230, 214, 180, 70, 2, 0, 33, 1, 16, 0, 0, 0, 168, 112,
            142, 134, 1, 0, 7, 62, 120, 10, 65, 65, 65, 65, 10, 0, 88, 131, 190, 226, 72, 135, 109,
            216, 0, 1, 32, 8, 187, 25, 217, 187, 31, 182, 243, 125, 1, 0, 0, 0, 0, 4, 89, 90,
        ];
        for member in [gz.finish().unwrap(), bz.finish().unwrap(), xz] {
            for truncated in [false, true] {
                let mut bytes = member.repeat(2);
                if truncated {
                    bytes.pop();
                }
                let stream = detect_compression(io::Cursor::new(bytes)).unwrap();
                let mut reader = BatchSequenceReader::from_reader(stream);
                let mut count = 0;
                while reader.load_batch(1) {
                    count += 1;
                }
                if !truncated {
                    assert_eq!(count, 2);
                }
                assert_eq!(
                    reader.finish().is_err(),
                    truncated,
                    "signature {:?}",
                    &member[..3]
                );
            }
        }
    }

    #[test]
    fn short_compression_probes_replay_the_prefix() {
        struct Slow<R>(R);
        impl<R: Read> Read for Slow<R> {
            fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
                let limit = buf.len().min(1);
                self.0.read(&mut buf[..limit])
            }
        }
        let input = b">x\nAAAA\n";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(input).unwrap();
        let mut bz = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::fast());
        bz.write_all(input).unwrap();
        for bytes in [gz.finish().unwrap(), bz.finish().unwrap(), input.to_vec()] {
            let mut second = BatchSequenceReader::second_mate(Slow(io::Cursor::new(bytes.clone())));
            assert_eq!(second.read_one().unwrap().seq, "AAAA");
            assert!(second.read_one().is_none());
            second.finish().unwrap();
            let mut reader = detect_compression(Slow(io::Cursor::new(bytes))).unwrap();
            let mut decoded = Vec::new();
            reader.read_to_end(&mut decoded).unwrap();
            assert_eq!(decoded, input);
        }
    }

    #[test]
    fn leading_bom_across_reads_and_after_decompression() {
        let data = b"\xef\xbb\xbf# comment\n>x\nACGT\n";
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        gz.write_all(data).unwrap();
        let fragmented = data[..1].chain(&data[1..2]).chain(&data[2..]);
        let compressed = detect_compression(io::Cursor::new(gz.finish().unwrap())).unwrap();
        for mut reader in [
            BatchSequenceReader::from_reader(fragmented),
            BatchSequenceReader::from_reader(compressed),
        ] {
            assert!(reader.load_block(100));
            assert_eq!(reader.next_sequence().unwrap().seq, "ACGT");
            reader.finish().unwrap();
        }
    }

    #[test]
    fn classification_checks_the_first_non_comment_line() {
        let mut reader = BatchSequenceReader::from_reader(
            &b"# contact alice@example.org\n; score > 0\n \t\n>x\nAAAA\n"[..],
        );
        assert!(reader.load_block(100));
        assert_eq!(reader.next_sequence().unwrap().header, "x");
        assert!(reader.next_sequence().is_none());
        let mut bad = BatchSequenceReader::from_reader(&b"not a sequence\n>x\nAAAA\n"[..]);
        assert!(!bad.load_batch(1));
        assert_eq!(bad.finish().unwrap_err().kind(), io::ErrorKind::InvalidData);
    }

    #[test]
    fn blank_crlf_lines_and_comments_between_records() {
        let input = b">a\r\n\r\nACGT\r\n\r\n@b\r\nAA\r\n+\r\n!!\r\n# me@example.org > other\r\n@c\r\nTT\r\n+\r\nII\r\n";
        let mut reader = BatchSequenceReader::from_reader(&input[..]);
        for (name, seq) in [("a", "ACGT"), ("b", "AA"), ("c", "TT")] {
            assert!(reader.load_batch(1));
            let record = reader.next_sequence().unwrap();
            assert_eq!(record.header, name);
            assert_eq!(record.seq, seq);
        }
        assert!(!reader.load_batch(1));
        reader.finish().unwrap();
    }

    #[test]
    fn unexpected_lines_after_quality_are_not_silently_discarded() {
        for input in [
            &b"@r\nAC\n+\n!!\nEXTRA\n@next\nGT\n+\n!!\n"[..],
            b"@r\nAC\n+\n!!\n# comment\n\n  EXTRA",
        ] {
            for recover in [false, true] {
                let mut reader = BatchSequenceReader::from_reader(input);
                reader.kseq.recover_records = recover;
                assert!(reader.load_batch(2));
                assert_eq!(reader.next_sequence().unwrap().header, "r");
                assert!(reader.next_sequence().is_none());
                assert!(!reader.load_batch(1));
                let error = reader.finish().unwrap_err();
                assert_eq!(error.kind(), io::ErrorKind::InvalidData);
                assert!(error.to_string().contains("unexpected data"));
            }
        }
    }

    #[test]
    fn classification_reports_missing_plus_and_keeps_following_read() {
        let mut reader = BatchSequenceReader::from_reader(&b"@bad\nAC\n@good\nGT\n+\n!!\n"[..]);
        reader.kseq.recover_records = true;
        assert!(reader.load_batch(3));
        assert_eq!(reader.next_sequence().unwrap().seq, "AC");
        assert_eq!(reader.next_sequence().unwrap().header, "good");
        assert!(reader.finish().unwrap_err().to_string().contains("bad"));
    }

    #[test]
    fn empty_fastq_requires_quality_line_and_preserves_format() {
        let mut reader = BatchSequenceReader::from_reader(&b"@empty\n\n+\n\n@broken\n\n+\n"[..]);
        assert!(reader.load_batch(2));
        assert_eq!(
            reader.next_sequence().unwrap().to_fasta_string(),
            "@empty\n\n+\n\n"
        );
        assert!(reader.next_sequence().is_none());
        assert!(reader.finish().unwrap_err().to_string().contains("broken"));
    }

    #[test]
    fn test_finish_distinguishes_malformed_fastq_from_eof() {
        let data = b"@first\nAA\n+\nII\n@truncated\nTT\n+\nI\n";
        let mut reader = BatchSequenceReader::from_reader(std::io::Cursor::new(data));
        assert!(reader.load_block(100));
        assert_eq!(reader.next_sequence().unwrap().header, "first");
        assert!(reader.next_sequence().is_none());
        assert!(!reader.load_block(100));
        let error = reader.finish().unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        assert!(error.to_string().contains("truncated"));
    }

    #[test]
    fn test_finish_propagates_read_errors() {
        struct BrokenInput;

        impl Read for BrokenInput {
            fn read(&mut self, _buffer: &mut [u8]) -> io::Result<usize> {
                Err(io::Error::other("broken sequence input"))
            }
        }

        let mut reader = BatchSequenceReader::from_reader(BrokenInput);
        assert!(!reader.load_batch(2));
        assert_eq!(
            reader.finish().unwrap_err().to_string(),
            "broken sequence input"
        );
    }

    #[test]
    fn test_read_fasta() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        write!(
            tmp.as_file(),
            ">seq1 some comment\nACGTACGT\nGGGG\n>seq2\nTTTT\n"
        )
        .unwrap();

        let mut reader = BatchSequenceReader::new(Some(tmp.path().to_str().unwrap())).unwrap();
        assert!(reader.load_block(1000));

        let s1 = reader.next_sequence().unwrap();
        assert_eq!(s1.header, "seq1");
        assert_eq!(s1.comment, "some comment");
        assert_eq!(s1.seq, "ACGTACGTGGGG");
        assert_eq!(s1.format, SequenceFormat::Fasta);

        let s2 = reader.next_sequence().unwrap();
        assert_eq!(s2.header, "seq2");
        assert_eq!(s2.seq, "TTTT");

        assert!(reader.next_sequence().is_none());
    }

    #[test]
    fn test_read_fastq() {
        let tmp = tempfile::NamedTempFile::new().unwrap();
        write!(
            tmp.as_file(),
            "@read1 desc\nACGT\n+\nIIII\n@read2\nTTTT\n+\nJJJJ\n"
        )
        .unwrap();

        let mut reader = BatchSequenceReader::new(Some(tmp.path().to_str().unwrap())).unwrap();
        assert!(reader.load_block(1000));

        let s1 = reader.next_sequence().unwrap();
        assert_eq!(s1.header, "read1");
        assert_eq!(s1.comment, "desc");
        assert_eq!(s1.seq, "ACGT");
        assert_eq!(s1.quals, "IIII");
        assert_eq!(s1.format, SequenceFormat::Fastq);

        let s2 = reader.next_sequence().unwrap();
        assert_eq!(s2.header, "read2");
        assert_eq!(s2.seq, "TTTT");
        assert_eq!(s2.quals, "JJJJ");
    }

    #[test]
    fn test_read_test_fasta() {
        let data_dir = format!("{}/kraken2/data", env!("CARGO_MANIFEST_DIR"));
        let covid = format!("{}/COVID_19.fa", data_dir);
        if !std::path::Path::new(&covid).exists() {
            return; // skip if test data not available
        }
        let mut reader = BatchSequenceReader::new(Some(&covid)).unwrap();
        assert!(reader.load_block(100_000));
        let seq = reader.next_sequence().unwrap();
        assert!(!seq.header.is_empty());
        assert!(seq.seq.len() > 29000); // COVID genome is ~29.9kb
        assert_eq!(seq.format, SequenceFormat::Fasta);
    }
}

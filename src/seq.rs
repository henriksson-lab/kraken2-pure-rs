use std::fs::File;
use std::io::{self, BufReader, Read};

use crate::types::{Sequence, SequenceFormat};

/// Batched sequence reader for FASTA/FASTQ files.
/// Replaces the C++ BatchSequenceReader (which wraps kseq.h).
/// Uses a simple line-based parser to match kseq.h behavior exactly.
/// Supports gzip and bzip2 compressed input (auto-detected by magic bytes).
pub struct BatchSequenceReader {
    kseq: KSeq,
    seqs: Vec<Sequence>,
    curr: usize,
    size: usize,
    file_format: SequenceFormat,
}

// ---------------------------------------------------------------------------
// Byte-exact port of kseq.h (KSEQ_INIT(int, read), 16384-byte buffer), which
// the C++ BatchSequenceReader wraps. Record boundaries, name/comment split,
// CR handling, empty-line skipping and the -2 "bad quality" return all follow
// kseq_read() so that every input parses as it does in C++.
// ---------------------------------------------------------------------------

const KS_BUFSIZE: usize = 16384;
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
}

impl KStream {
    fn new(f: Box<dyn Read + Send>) -> Self {
        KStream { f, buf: vec![0u8; KS_BUFSIZE], begin: 0, end: 0, is_eof: false }
    }

    /// `read(2)` into the buffer; read errors are treated as end of file.
    fn fill(&mut self) -> usize {
        loop {
            match self.f.read(&mut self.buf) {
                Ok(n) => return n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(_) => return 0,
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
                window.iter().position(|&b| b == b'\n')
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
        if delimiter == KS_SEP_LINE && s.len() > 1 && s[s.len() - 1] == b'\r' {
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
        }
    }

    /// Returns >=0 (sequence length), -1 (end of file), -2 (truncated or
    /// mismatched quality string), exactly as kseq_read().
    fn read(&mut self) -> i64 {
        let ks = &mut self.f;
        let mut c: i32;
        if self.last_char == 0 {
            loop {
                c = ks.getc();
                if c == -1 || c == b'>' as i32 || c == b'@' as i32 {
                    break;
                }
            }
            if c == -1 {
                return -1;
            }
            self.last_char = c;
        }
        self.comment.clear();
        self.seq.clear();
        self.qual.clear();
        c = 0;
        if ks.getuntil2(KS_SEP_SPACE, &mut self.name, Some(&mut c), false) < 0 {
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
            return self.seq.len() as i64;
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
        while ks.getuntil2(KS_SEP_LINE, &mut self.qual, None, true) >= 0
            && self.qual.len() < self.seq.len()
        {}
        self.last_char = 0;
        if self.seq.len() != self.qual.len() {
            return -2;
        }
        self.seq.len() as i64
    }
}

#[inline]
fn assign_bytes(dst: &mut String, src: &[u8]) {
    dst.clear();
    match std::str::from_utf8(src) {
        Ok(s) => dst.push_str(s),
        Err(_) => dst.push_str(&String::from_utf8_lossy(src)),
    }
}

/// Open a file, auto-detecting compression from its magic bytes.
///
/// Matches the `kraken2` wrapper, which sniffs the gzip (`1f 8b`) / bzip2
/// (`BZh`) magic and pipes input through `gzip -dc` / `bzip2 -dc`; those
/// decode multi-member streams (concatenated gzip, bgzip), so the
/// multi-member decoders are used here.
fn open_possibly_compressed(filename: &str) -> io::Result<Box<dyn Read + Send>> {
    use std::io::BufRead;
    let mut file = BufReader::new(File::open(filename)?);
    let magic = file.fill_buf()?;
    if magic.starts_with(&[0x1f, 0x8b]) {
        Ok(Box::new(flate2::read::MultiGzDecoder::new(file)))
    } else if magic.starts_with(b"BZh") {
        Ok(Box::new(bzip2::read::MultiBzDecoder::new(file)))
    } else {
        Ok(Box::new(file))
    }
}

impl BatchSequenceReader {
    /// Open a file for reading. If filename is None, reads from stdin.
    /// Automatically decompresses gzip and bzip2 files (detected by magic bytes).
    pub fn new(filename: Option<&str>) -> io::Result<Self> {
        let reader: Box<dyn Read + Send> = match filename {
            Some(f) => open_possibly_compressed(f)?,
            None => Box::new(io::stdin()),
        };

        Ok(BatchSequenceReader {
            kseq: KSeq::new(reader),
            seqs: Vec::new(),
            curr: 0,
            size: 0,
            file_format: SequenceFormat::AutoDetect,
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
        if self.seqs.len() < record_count {
            self.seqs.resize_with(record_count, Sequence::default);
        }
        self.curr = 0;
        self.size = 0;

        for i in 0..record_count {
            let mut slot = std::mem::take(&mut self.seqs[i]);
            let ok = self.read_one_into(&mut slot);
            self.seqs[i] = slot;
            if !ok {
                break;
            }
            self.size += 1;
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

    /// Last-detected file format (FASTA or FASTQ). `AutoDetect` until the
    /// first record has been read.
    pub fn file_format(&self) -> SequenceFormat {
        self.file_format
    }

    /// Read one sequence (FASTA or FASTQ) from the stream.
    /// Mimics kseq.h behavior: header is text after @/> up to whitespace,
    /// comment is the rest of the header line.
    #[allow(dead_code)]
    fn read_one(&mut self) -> Option<Sequence> {
        let mut s = Sequence::default();
        if self.read_one_into(&mut s) {
            Some(s)
        } else {
            None
        }
    }

    /// Refill an existing `Sequence` from the stream, reusing its String
    /// buffers. Returns false when kseq_read() returns < 0 (end of file, or
    /// -2 for a bad quality string — which, as in C++, ends the current
    /// block; a later load continues after it). Port of `copy_from_kseq`.
    fn read_one_into(&mut self, out: &mut Sequence) -> bool {
        if self.kseq.read() < 0 {
            return false;
        }
        assign_bytes(&mut out.header, &self.kseq.name);
        assign_bytes(&mut out.comment, &self.kseq.comment);
        assign_bytes(&mut out.seq, &self.kseq.seq);
        if !self.kseq.qual.is_empty() {
            self.file_format = SequenceFormat::Fastq;
            out.format = SequenceFormat::Fastq;
            assign_bytes(&mut out.quals, &self.kseq.qual);
        } else {
            self.file_format = SequenceFormat::Fasta;
            out.format = SequenceFormat::Fasta;
            // C++ leaves the previous record's quals in a reused slot; they
            // are never read for FASTA records. Clear for tidiness.
            out.quals.clear();
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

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

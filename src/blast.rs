//! BLAST database to FASTA converter.
//! Port of C `blast_to_fasta.c`, `blast_defline.c`, `blast_utils.c`.
//!
//! Converts BLAST binary database files (.nin/.pin, .nhr/.phr, .nsq/.psq)
//! into standard FASTA format with optional taxid annotations.

use std::fs::File;
use std::io::{self, Read, Seek, Write};
use std::path::Path;

/// 2-bit nucleotide decoding table (BLAST uses NCBI2na encoding).
const NCBI2NA_DECODE: [u8; 4] = *b"ACGT";

/// 4-bit nucleotide decoding table (NCBI4na encoding for ambiguities).
#[allow(dead_code)]
const NCBI4NA_DECODE: [u8; 16] = *b"-ACMGRSVTWYHKDBN";
const MASK2DNA: [u8; 17] = *b"?ACMGRSVTWYHKDBNN";

#[derive(Debug, Clone, Default)]
struct BlastString {
    string: Vec<u8>,
    cap: u32,
    len: u32,
}

struct BlastIdxData {
    idx_file: File,
    fmt_version: u32,
    db_seq_type: u32,
    volume: u32,
    title: BlastString,
    lmdb_file: BlastString,
    date: BlastString,
    num_oids: u32,
    vol_len: u64,
    max_seq_len: u32,
    hdr_arr: Vec<u8>,
    seq_arr: Vec<u8>,
    amb_arr: Vec<u8>,
}

struct BlastHdrData {
    hdr_file: Option<File>,
    fasta_hdr: BlastString,
    deflines: Vec<BlastDefline>,
    asn1: Asn1Data,
}

struct BlastSeqData {
    seq_file: File,
    buffer: BlastString,
    seq: BlastString,
    amb_data: Vec<Amb>,
    curr_pos: u32,
    amb_data_cap: u32,
}

type Integer = u32;
type VisibleString = Vec<u8>;

const SEQ_LOCAL: i32 = 0;
const SEQ_GIBBSQ: i32 = 1;
const SEQ_GIBBMT: i32 = 2;
const SEQ_GIIM: i32 = 3;
const SEQ_GENBANK: i32 = 4;
const SEQ_EMBL: i32 = 5;
const SEQ_PIR: i32 = 6;
const SEQ_SWISSPROT: i32 = 7;
const SEQ_PATENT: i32 = 8;
const SEQ_OTHER: i32 = 9;
const SEQ_GENERAL: i32 = 10;
const SEQ_GI: i32 = 11;
const SEQ_DDBJ: i32 = 12;
const SEQ_PRF: i32 = 13;
const SEQ_PDB: i32 = 14;
const SEQ_TPG: i32 = 15;
const SEQ_TPE: i32 = 16;
const SEQ_TPD: i32 = 17;
const SEQ_GPIPE: i32 = 18;
const SEQ_NAMED_ANNOT_TRACK: i32 = 19;
const SEQ_NONE: i32 = 20;

#[derive(Debug)]
struct Asn1Data {
    asn1_file: File,
    buffer: Vec<u8>,
    buf_len: usize,
    buf_cap: usize,
    curr_pos: usize,
    curr_oid: u32,
    block_lens: Vec<u32>,
    num_oids: u32,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct DateStd {
    year: Integer,
    month: Integer,
    day: Integer,
    season: VisibleString,
    hour: Integer,
    minute: Integer,
    second: Integer,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct Date {
    str_value: VisibleString,
    std: DateStd,
    date_type: i32,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct TextSeqId {
    name: VisibleString,
    acc: VisibleString,
    rel: VisibleString,
    ver: Integer,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct GiImportId {
    id: Integer,
    db: VisibleString,
    release: VisibleString,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct IdPat {
    country: VisibleString,
    number: VisibleString,
    app_number: VisibleString,
    doc_number_type: i32,
    doc_type: VisibleString,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct PatentSeqId {
    seqid: Integer,
    cit: IdPat,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct ObjectId {
    id: Integer,
    str_value: VisibleString,
    id_type: i32,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct DbTag {
    db: VisibleString,
    tag: ObjectId,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct PdbSeqId {
    mol: VisibleString,
    chain: Integer,
    rel: Date,
    chain_id: VisibleString,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct SeqId {
    obj_id: ObjectId,
    int_id: u64,
    db_tag_id: DbTag,
    pat_id: PatentSeqId,
    pdb_id: PdbSeqId,
    text_id: TextSeqId,
    giim_id: GiImportId,
    seq_id_type: i32,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
struct BlastDefline {
    title: VisibleString,
    seq_ids: Vec<SeqId>,
    taxid: Integer,
    memberships: Vec<Integer>,
    links: Vec<Integer>,
    other_info: Vec<Integer>,
}

/// Count the number of leading zero bits in `x` (Hacker's Delight).
///
/// Returns 32 when `x == 0`. Ported from `nlz` in `blast_utils.c`.
#[cfg(test)]
fn nlz(mut x: u32) -> u32 {
    if x == 0 {
        return 32;
    }

    let mut n = 1;
    if (x >> 16) == 0 {
        n += 16;
        x <<= 16;
    }
    if (x >> 24) == 0 {
        n += 8;
        x <<= 8;
    }
    if (x >> 28) == 0 {
        n += 4;
        x <<= 4;
    }
    if (x >> 30) == 0 {
        n += 2;
        x <<= 2;
    }
    n - (x >> 31)
}

/// Round up to a power of two when representable, otherwise use the exact size.
/// Ported from `next_power_of_2` in `blast_utils.c`.
fn next_power_of_2(n: u32) -> u32 {
    n.checked_next_power_of_two().unwrap_or(n)
}

/// Grow `data` so that it can hold `new_size` elements of `element_size`
/// bytes each. Mirrors C's `realloc`-based `alloc_memory` from
/// `blast_utils.c`; the Rust port resizes a `Vec<u8>` in place.
fn alloc_memory(data: &mut Vec<u8>, element_size: u32, old_size: u32, new_size: u32) {
    if new_size > old_size {
        data.resize((element_size * new_size) as usize, 0);
    }
}

/// Read exactly `element_size * buffer_len` bytes from `reader` into
/// `buffer`. Returns the number of full elements read. Ports
/// `read_into_buffer` from `blast_utils.c` (a thin `fread` wrapper).
fn read_into_buffer<R: Read>(
    reader: &mut R,
    buffer: &mut [u8],
    element_size: u32,
    buffer_len: u32,
) -> io::Result<u32> {
    let bytes_to_read = (element_size * buffer_len) as usize;
    reader.read_exact(&mut buffer[..bytes_to_read])?;
    Ok(buffer_len)
}

/// Construct an empty `BlastString`. Ports `init_string` from
/// `blast_to_fasta.c`.
fn init_string() -> BlastString {
    BlastString::default()
}

/// Length in bytes of the logical string (excluding capacity slack).
fn string_length(s: &BlastString) -> u32 {
    s.len
}

/// Allocated capacity of the underlying buffer.
#[allow(dead_code)]
fn string_capacity(s: &BlastString) -> u32 {
    s.cap
}

/// Reset the string to length zero without releasing its buffer.
fn string_clear(s: &mut BlastString) {
    s.len = 0;
}

/// Borrow the logical contents of the string (does not include any NUL
/// terminator).
fn string_data(s: &BlastString) -> &[u8] {
    &s.string[..s.len as usize]
}

/// Mutable variant of [`string_data`].
#[allow(dead_code)]
fn string_data_mut(s: &mut BlastString) -> &mut [u8] {
    let len = s.len as usize;
    &mut s.string[..len]
}

/// Ensure the buffer has a trailing NUL byte and return a C-string slice
/// suitable for printing. Ports `to_c_string` from `blast_to_fasta.c`.
fn to_c_string(s: &mut BlastString) -> &[u8] {
    let len = s.len as usize;
    if s.string.len() <= len {
        s.string.resize(len + 1, 0);
        s.cap = s.cap.max((len + 1) as u32);
    }
    s.string[len] = 0;
    &s.string[..=len]
}

/// Append a single byte to the string, growing the buffer geometrically
/// when capacity is exhausted. Ports `string_append_char` from
/// `blast_to_fasta.c`.
fn string_append_char(s: &mut BlastString, c: u8) {
    if s.len + 1 >= s.cap {
        let new_cap = next_power_of_2(s.cap + 1);
        alloc_memory(&mut s.string, 1, s.cap, new_cap);
        s.cap = new_cap;
    }
    s.string[s.len as usize] = c;
    s.len += 1;
}

/// Append the decimal representation of `num` to the string. Ports
/// `string_append_int` from `blast_to_fasta.c` (the C version uses
/// `log10`/`pow`; this is the integer-only equivalent).
fn string_append_int(s: &mut BlastString, mut num: u32) {
    if num == 0 {
        string_append_char(s, b'0');
        return;
    }

    let mut divisor = 1;
    while divisor <= num / 10 {
        divisor *= 10;
    }
    while divisor > 0 {
        let digit = (num / divisor) as u8 + b'0';
        num %= divisor;
        divisor /= 10;
        string_append_char(s, digit);
    }
}

/// Append a `&str`'s UTF-8 bytes to the string. Ports
/// `string_append_str` from `blast_to_fasta.c`.
fn string_append_str(s: &mut BlastString, string: &str) {
    for &byte in string.as_bytes() {
        string_append_char(s, byte);
    }
}

/// Copy `len` bytes from `s2` starting at `s2_start` into `s1` starting
/// at `s1_start`, growing `s1` if necessary. Returns the number of bytes
/// actually copied. Ports `string_copy` from `blast_to_fasta.c`.
#[allow(dead_code)]
fn string_copy(
    s1: &mut BlastString,
    s2: &BlastString,
    s1_start: u32,
    s2_start: u32,
    mut len: u32,
) -> u32 {
    if s1_start > s1.len || s2_start > s2.len {
        return 0;
    }

    len = len.min(s2.len.saturating_sub(s2_start));
    let required_len = s1_start + len;
    if s1.cap < required_len + 1 {
        let new_len = next_power_of_2(required_len + 1);
        alloc_memory(&mut s1.string, 1, s1.cap, new_len);
        s1.cap = new_len;
    }

    let src = s2.string[s2_start as usize..(s2_start + len) as usize].to_vec();
    s1.string[s1_start as usize..required_len as usize].copy_from_slice(&src);
    s1.len = required_len;
    len
}

/// Append `len` bytes from `s2` (starting at `s2_start`) to the end of
/// `s1`. Ports `string_append` from `blast_to_fasta.c`.
#[allow(dead_code)]
fn string_append(s1: &mut BlastString, s2: &BlastString, s2_start: u32, len: u32) -> u32 {
    string_copy(s1, s2, s1.len, s2_start, len)
}

/// Ensure the string has capacity for at least `size + 1` bytes (the
/// extra byte reserves room for a NUL terminator). Ports
/// `string_reserve` from `blast_to_fasta.c`.
fn string_reserve(s: &mut BlastString, size: u32) {
    alloc_memory(&mut s.string, 1, s.cap, size + 1);
    if size > s.cap {
        s.cap = size + 1;
    }
}

/// Read `amt` bytes from `reader` directly into the string buffer at
/// `offset`. Ports `string_read_from_file` from `blast_to_fasta.c`.
#[allow(dead_code)]
fn string_read_from_file<R: Read>(
    string: &mut BlastString,
    reader: &mut R,
    offset: u32,
    amt: u32,
) -> io::Result<()> {
    string_reserve(string, amt + offset);
    let start = offset as usize;
    let end = start + amt as usize;
    let bytes_read = read_into_buffer(reader, &mut string.string[start..end], 1, amt)?;
    string.len = bytes_read + offset;
    Ok(())
}

/// Release the buffer backing the string and reset length/capacity to
/// zero. Ports `free_string` from `blast_to_fasta.c`.
fn free_string(s: &mut BlastString) {
    s.string.clear();
    s.string.shrink_to_fit();
    s.cap = 0;
    s.len = 0;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Amb32 {
    offset: u32,
    length: u8,
    value: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Amb64 {
    offset: u32,
    unused: u16,
    length: u16,
    value: u8,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Amb {
    Amb32(Amb32),
    Amb64(Amb64),
}

/// Decode a 32-bit packed ambiguity record into its `(offset, length,
/// value)` fields. The C version (`u32_to_amb32` in `blast_to_fasta.c`)
/// relies on a bitfield struct + reinterpret cast; we unpack the bits
/// explicitly: offset in the low 24 bits, then 4 bits of length, then 4
/// bits of value.
fn u32_to_amb32(n: u32) -> Amb32 {
    Amb32 {
        offset: n & 0x00ff_ffff,
        length: ((n >> 24) & 0x0f) as u8,
        value: ((n >> 28) & 0x0f) as u8,
    }
}

/// Decode a 64-bit packed ambiguity record. Counterpart of [`u32_to_amb32`]
/// for the format-1 (large-genome) ambiguity table; offset is the low
/// 32 bits, then 16 unused bits, 12 length bits, and 4 value bits.
/// Ports `u64_to_amb64` from `blast_to_fasta.c`.
fn u64_to_amb64(n: u64) -> Amb64 {
    Amb64 {
        offset: (n & 0xffff_ffff) as u32,
        unused: ((n >> 32) & 0xffff) as u16,
        length: ((n >> 48) & 0x0fff) as u16,
        value: ((n >> 60) & 0x0f) as u8,
    }
}

/// Read a big-endian 32-bit integer. Ports `read_int` from `blast_to_fasta.c`.
fn read_int(file: &mut File) -> io::Result<u32> {
    read_be_u32(file)
}

/// NCBI writes the volume length with WriteInt8LE in both index versions.
fn read_volume_length(file: &mut File) -> io::Result<u64> {
    let mut buf = [0u8; 8];
    file.read_exact(&mut buf)?;
    Ok(u64::from_le_bytes(buf))
}

/// Read a fixed-length array of `element_size * length` bytes into a
/// freshly allocated buffer (with one extra element reserved, matching
/// the C allocator). Ports `read_array` from `blast_to_fasta.c`.
fn read_array(file: &mut File, element_size: u32, length: u32) -> io::Result<Vec<u8>> {
    let mut array = vec![0u8; (element_size * (length + 1)) as usize];
    let read_len = (element_size * length) as usize;
    file.read_exact(&mut array[..read_len])?;
    Ok(array)
}

fn invalid_blast(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

/// Open `filename` for reading. Ports `open_file` from `blast_utils.c`
/// (with the C `errx`-on-failure behaviour replaced by an `io::Error`).
fn open_file(filename: &str) -> io::Result<File> {
    File::open(filename)
}

/// Read a length-prefixed (big-endian u32 length) string from a BLAST
/// index file. Ports `read_string` from `blast_to_fasta.c`.
fn read_string(file: &mut File) -> io::Result<BlastString> {
    let len = read_int(file)?;
    if u64::from(len)
        > file
            .metadata()?
            .len()
            .saturating_sub(file.stream_position()?)
        || len >= u32::MAX - 1
    {
        return Err(invalid_blast("invalid BLAST index string length"));
    }
    let mut string = init_string();
    string_reserve(&mut string, len + 1);
    file.read_exact(&mut string.string[..len as usize])?;
    string.len = len;
    Ok(string)
}

/// Open the BLAST `.nin`/`.pin` index file and construct an empty
/// [`BlastIdxData`]. Call [`read_idx_data`] afterwards to populate it.
/// Ports `init_idx_data` from `blast_to_fasta.c`.
fn init_idx_data(filename: &str) -> io::Result<BlastIdxData> {
    Ok(BlastIdxData {
        idx_file: open_file(filename)?,
        fmt_version: 0,
        db_seq_type: 0,
        volume: 0,
        title: init_string(),
        lmdb_file: init_string(),
        date: init_string(),
        num_oids: 0,
        vol_len: 0,
        max_seq_len: 0,
        hdr_arr: Vec::new(),
        seq_arr: Vec::new(),
        amb_arr: Vec::new(),
    })
}

/// Parse the BLAST index header: format version, sequence type, volume
/// number, title/lmdb/date strings, OID count, volume length, max
/// sequence length, and the three big-endian offset arrays
/// (`hdr_arr`, `seq_arr`, `amb_arr`). Ports `read_idx_data` from
/// `blast_to_fasta.c`.
fn read_idx_data(idx_data: &mut BlastIdxData) -> io::Result<()> {
    idx_data.fmt_version = read_int(&mut idx_data.idx_file)?;
    idx_data.db_seq_type = read_int(&mut idx_data.idx_file)?;
    match idx_data.fmt_version {
        4 => {}
        5 => idx_data.volume = read_int(&mut idx_data.idx_file)?,
        _ => return Err(invalid_blast("unsupported BLAST index version")),
    }
    idx_data.title = read_string(&mut idx_data.idx_file)?;
    if idx_data.fmt_version == 5 {
        idx_data.lmdb_file = read_string(&mut idx_data.idx_file)?;
    }
    idx_data.date = read_string(&mut idx_data.idx_file)?;
    idx_data.num_oids = read_int(&mut idx_data.idx_file)?;
    idx_data.vol_len = read_volume_length(&mut idx_data.idx_file)?;
    idx_data.max_seq_len = read_int(&mut idx_data.idx_file)?;

    let protein = idx_data.db_seq_type == 1;
    let array_bytes = idx_data
        .num_oids
        .checked_add(1)
        .and_then(|n| n.checked_mul(4))
        .ok_or_else(|| invalid_blast("too many BLAST offset entries"))?;
    if idx_data
        .idx_file
        .metadata()?
        .len()
        .saturating_sub(idx_data.idx_file.stream_position()?)
        < u64::from(array_bytes) * if protein { 2 } else { 3 }
    {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    idx_data.hdr_arr = read_array(&mut idx_data.idx_file, 1, array_bytes)?;
    idx_data.seq_arr = read_array(&mut idx_data.idx_file, 1, array_bytes)?;
    if !protein {
        idx_data.amb_arr = read_array(&mut idx_data.idx_file, 1, array_bytes)?;
    }
    Ok(())
}

/// Release the buffers owned by an index-data struct. Ports
/// `free_idx_data` from `blast_to_fasta.c`.
fn free_idx_data(idx_data: &mut BlastIdxData) {
    free_string(&mut idx_data.title);
    free_string(&mut idx_data.lmdb_file);
    free_string(&mut idx_data.date);
    idx_data.hdr_arr.clear();
    idx_data.seq_arr.clear();
    idx_data.amb_arr.clear();
}

/// Read the `index`-th big-endian `u32` from a packed offset array
/// (`hdr_arr`/`seq_arr`/`amb_arr`). The C code reads `uint32_t *`
/// arrays directly and applies `ntohl`.
fn offset_at(offsets: &[u8], index: u32) -> u32 {
    let start = (index as usize) * 4;
    u32::from_be_bytes(offsets[start..start + 4].try_into().unwrap())
}

/// Store a `u32` (big-endian) at the `index`-th slot of a packed offset
/// array. Used when rewriting the header-offset array into per-OID
/// block lengths in [`init_hdr_data`].
fn set_offset(offsets: &mut [u8], index: u32, value: u32) {
    let start = (index as usize) * 4;
    offsets[start..start + 4].copy_from_slice(&value.to_be_bytes());
}

// The writer pads the index date, but the last header and sequence
// offsets include every byte in their respective data files.
fn check_volume_end(file: &File, end: u64) -> io::Result<()> {
    match file.metadata()?.len().cmp(&end) {
        std::cmp::Ordering::Less => Err(io::ErrorKind::UnexpectedEof.into()),
        std::cmp::Ordering::Equal => Ok(()),
        std::cmp::Ordering::Greater => Err(invalid_blast("unindexed trailing BLAST data")),
    }
}

/// Open the BLAST ASN.1 header file (`.nhr`/`.phr`) and construct an
/// [`Asn1Data`] cursor pre-populated with the per-OID block lengths.
/// Ports `init_asn1` from `blast_defline.c`.
fn init_asn1(filename: &str, block_lens: &[u32], num_oids: u32) -> io::Result<Asn1Data> {
    let asn1_file = open_file(filename)?;
    check_volume_end(&asn1_file, block_lens.iter().map(|&n| u64::from(n)).sum())?;
    Ok(Asn1Data {
        asn1_file,
        buffer: Vec::new(),
        buf_len: 0,
        buf_cap: 0,
        curr_pos: 0,
        curr_oid: 0,
        block_lens: block_lens.to_vec(),
        num_oids,
    })
}

/// Release the read-ahead buffer owned by an [`Asn1Data`] cursor.
/// Ports `free_asn1` from `blast_defline.c`.
fn free_asn1(asn1: &mut Asn1Data) {
    asn1.buffer.clear();
    asn1.buffer.shrink_to_fit();
    asn1.buf_len = 0;
    asn1.buf_cap = 0;
    asn1.curr_pos = 0;
}

/// Append the next OID's ASN.1 block to the in-memory buffer, growing
/// the buffer geometrically when needed. Returns the number of bytes
/// loaded (0 once all OIDs are exhausted). Ports `load_more_data` from
/// `blast_defline.c`.
fn load_more_data(asn1_data: &mut Asn1Data) -> io::Result<usize> {
    if asn1_data.curr_oid == asn1_data.num_oids {
        return Ok(0);
    }

    let block_len = asn1_data.block_lens[asn1_data.curr_oid as usize] as usize;
    asn1_data.curr_oid += 1;
    if (asn1_data.buf_cap - asn1_data.buf_len) < block_len {
        let new_cap = next_power_of_2((asn1_data.buf_len + block_len) as u32) as usize;
        alloc_memory(
            &mut asn1_data.buffer,
            1,
            asn1_data.buf_cap as u32,
            new_cap as u32,
        );
        asn1_data.buf_cap = new_cap;
    }
    read_into_buffer(
        &mut asn1_data.asn1_file,
        &mut asn1_data.buffer[asn1_data.buf_len..asn1_data.buf_len + block_len],
        1,
        block_len as u32,
    )?;
    asn1_data.buf_len += block_len;

    Ok(block_len)
}

/// Consume one byte within this OID, never borrowing from the next record. Ports
/// `asn1_get_byte` from `blast_defline.c`.
fn asn1_get_byte(asn1_data: &mut Asn1Data) -> io::Result<u8> {
    let byte = asn1_peek_byte(asn1_data)?;
    asn1_data.curr_pos += 1;
    Ok(byte)
}

/// Rewind the ASN.1 cursor by one byte. Ports `asn1_backtrack` from
/// `blast_defline.c`.
fn asn1_backtrack(asn1_data: &mut Asn1Data) {
    asn1_data.curr_pos -= 1;
}

/// Look at the next byte without consuming it. Ports `asn1_peek_byte` from `blast_defline.c`.
fn asn1_peek_byte(asn1_data: &mut Asn1Data) -> io::Result<u8> {
    if asn1_data.curr_pos >= asn1_data.buf_len {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }
    Ok(asn1_data.buffer[asn1_data.curr_pos])
}

/// The BLAST header format uses indefinite lengths for constructed values.
fn asn1_sequence_start(asn1_data: &mut Asn1Data) -> io::Result<()> {
    if asn1_get_byte(asn1_data)? != 0x30 || asn1_get_byte(asn1_data)? != 0x80 {
        return Err(invalid_blast("expected indefinite-length ASN.1 SEQUENCE"));
    }
    Ok(())
}

fn asn1_indefinite_tag_end(asn1_data: &mut Asn1Data) -> io::Result<()> {
    if asn1_get_byte(asn1_data)? != 0 || asn1_get_byte(asn1_data)? != 0 {
        return Err(invalid_blast("expected ASN.1 end marker"));
    }
    Ok(())
}

fn asn1_is_end_of_sequence(asn1_data: &mut Asn1Data) -> io::Result<bool> {
    let first = asn1_get_byte(asn1_data)?;
    let second = asn1_peek_byte(asn1_data)?;
    asn1_backtrack(asn1_data);
    Ok(first == 0 && second == 0)
}

/// Decode an ASN.1 `VisibleString` (tag `0x1A`) into `string`.
/// Handles both short-form length (one octet) and long-form length
/// (the high bit signals an octet count for the actual length value).
/// Returns the decoded string length. Ports `asn1_get_visible_string`
/// from `blast_defline.c`.
fn asn1_get_visible_string(
    asn1_data: &mut Asn1Data,
    string: &mut VisibleString,
) -> io::Result<u32> {
    let mut str_len = 0u32;
    let tag = asn1_get_byte(asn1_data)?;
    if tag != 0x1A {
        return Err(invalid_blast("expected ASN.1 VisibleString"));
    }
    let octets = u32::from(asn1_get_byte(asn1_data)?);

    if (octets & 0x80) == 0x80 {
        let num_octets = octets & (0x80 - 1);
        if !(1..=4).contains(&num_octets) {
            return Err(invalid_blast("invalid ASN.1 string length"));
        }
        for _ in 0..num_octets {
            str_len = (str_len << 8) | u32::from(asn1_get_byte(asn1_data)?);
        }
    } else {
        str_len = octets;
    }
    if str_len as usize > asn1_data.buf_len - asn1_data.curr_pos {
        return Err(io::ErrorKind::UnexpectedEof.into());
    }

    let start = asn1_data.curr_pos;
    let end = start + str_len as usize;
    *string = asn1_data.buffer[start..end].to_vec();
    asn1_data.curr_pos = end;

    Ok(str_len)
}

/// Decode an ASN.1 INTEGER (tag `0x02`) into `num`. The integer's
/// length is given by the byte following the tag; we accumulate the
/// big-endian bytes with checked arithmetic. GI identifiers can exceed 32 bits. Ports `asn1_get_integer` from
/// `blast_defline.c`.
fn asn1_get_integer<T: TryFrom<u64>>(asn1_data: &mut Asn1Data, num: &mut T) -> io::Result<i32> {
    let tag = asn1_get_byte(asn1_data)?;
    if tag != 0x02 {
        return Err(invalid_blast("expected ASN.1 INTEGER"));
    }

    let int_len = u32::from(asn1_get_byte(asn1_data)?);
    if int_len == 0 || int_len >= 128 {
        return Err(invalid_blast("invalid ASN.1 INTEGER length"));
    }
    let overflow = || invalid_blast("ASN.1 INTEGER out of range");
    let mut value = 0u64;
    for _ in 0..int_len {
        value = value.checked_mul(256).ok_or_else(overflow)? + u64::from(asn1_get_byte(asn1_data)?);
    }

    *num = T::try_from(value).map_err(|_| overflow())?;
    Ok(1)
}

/// Consume an explicit context-specific tag (one byte field number
/// plus one length byte) and return the field number. Ports
/// `get_explicit_tag` from `blast_defline.c`.
fn get_explicit_tag(asn1_data: &mut Asn1Data) -> io::Result<u8> {
    let field_no = asn1_get_byte(asn1_data)?;
    if field_no & 0xE0 != 0xA0 || asn1_get_byte(asn1_data)? != 0x80 {
        return Err(invalid_blast("invalid explicit ASN.1 tag"));
    }
    Ok(field_no)
}

/// If the next tag matches `field_tag`, consume an explicit-tag-wrapped
/// VisibleString into `destination`; otherwise leave the cursor
/// unchanged. Ports `asn1_get_optional_visible_string_field` from
/// `blast_defline.c`.
fn asn1_get_optional_visible_string_field(
    asn1_data: &mut Asn1Data,
    field_tag: u8,
    destination: &mut VisibleString,
) -> io::Result<()> {
    if asn1_peek_byte(asn1_data)? == field_tag {
        let _ = get_explicit_tag(asn1_data)?;
        let _ = asn1_get_visible_string(asn1_data, destination)?;
        asn1_indefinite_tag_end(asn1_data)?;
    }
    Ok(())
}

/// Like [`asn1_get_optional_visible_string_field`] but for INTEGER
/// fields. Ports `asn1_get_optional_integer_field` from
/// `blast_defline.c`.
fn asn1_get_optional_integer_field(
    asn1_data: &mut Asn1Data,
    field_tag: u8,
    destination: &mut Integer,
) -> io::Result<()> {
    if asn1_peek_byte(asn1_data)? == field_tag {
        let _ = get_explicit_tag(asn1_data)?;
        let _ = asn1_get_integer(asn1_data, destination)?;
        asn1_indefinite_tag_end(asn1_data)?;
    }
    Ok(())
}

/// Consume an explicit-tag-wrapped INTEGER field that must be present.
/// Ports `asn1_get_mandatory_integer_field` from `blast_defline.c`.
fn asn1_get_mandatory_integer_field(
    asn1_data: &mut Asn1Data,
    destination: &mut Integer,
) -> io::Result<()> {
    let _ = get_explicit_tag(asn1_data)?;
    let _ = asn1_get_integer(asn1_data, destination)?;
    asn1_indefinite_tag_end(asn1_data)?;
    Ok(())
}

/// Consume an explicit-tag-wrapped VisibleString field that must be
/// present. Ports `asn1_get_mandatory_visible_string_field` from
/// `blast_defline.c`.
fn asn1_get_mandatory_visible_string_field(
    asn1_data: &mut Asn1Data,
    destination: &mut VisibleString,
) -> io::Result<()> {
    let _ = get_explicit_tag(asn1_data)?;
    let _ = asn1_get_visible_string(asn1_data, destination)?;
    asn1_indefinite_tag_end(asn1_data)?;
    Ok(())
}

/// Decode an ASN.1 `Date` value (either a free-form `0xA0` string or a
/// `Date-std` structure with year/month/day/season/hour/minute/second
/// fields). Ports `get_date` from `blast_defline.c`.
fn get_date(asn1_data: &mut Asn1Data, d: &mut Date) -> io::Result<i32> {
    let field_no = asn1_peek_byte(asn1_data)?;
    if field_no == 0xA0 {
        asn1_get_mandatory_visible_string_field(asn1_data, &mut d.str_value)?;
        d.date_type = 1;
    } else {
        let _ = get_explicit_tag(asn1_data)?;
        asn1_sequence_start(asn1_data)?;
        asn1_get_mandatory_integer_field(asn1_data, &mut d.std.year)?;
        asn1_get_optional_integer_field(asn1_data, 0xA1, &mut d.std.month)?;
        asn1_get_optional_integer_field(asn1_data, 0xA2, &mut d.std.day)?;
        asn1_get_optional_visible_string_field(asn1_data, 0xA3, &mut d.std.season)?;
        asn1_get_optional_integer_field(asn1_data, 0xA4, &mut d.std.hour)?;
        asn1_get_optional_integer_field(asn1_data, 0xA5, &mut d.std.minute)?;
        asn1_get_optional_integer_field(asn1_data, 0xA6, &mut d.std.second)?;
        asn1_indefinite_tag_end(asn1_data)?;
        asn1_indefinite_tag_end(asn1_data)?;
        d.date_type = 2;
    }

    Ok(1)
}

/// Decode an ASN.1 `Dbtag` (database name + object id). Ports
/// `get_db_tag` from `blast_defline.c`.
fn get_db_tag(asn1_data: &mut Asn1Data, tag: &mut DbTag) -> io::Result<i32> {
    *tag = DbTag::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_mandatory_visible_string_field(asn1_data, &mut tag.db)?;
    let _ = get_object_id(asn1_data, &mut tag.tag)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `PDB-seq-id` (molecule + chain + optional release
/// date + optional chain id). Ports `get_pdb_seq_id` from
/// `blast_defline.c`.
fn get_pdb_seq_id(asn1_data: &mut Asn1Data, seqid: &mut PdbSeqId) -> io::Result<i32> {
    *seqid = PdbSeqId::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_mandatory_visible_string_field(asn1_data, &mut seqid.mol)?;
    asn1_get_optional_integer_field(asn1_data, 0xA1, &mut seqid.chain)?;
    if asn1_peek_byte(asn1_data)? == 0xA2 {
        let _ = get_explicit_tag(asn1_data)?;
        let _ = get_date(asn1_data, &mut seqid.rel)?;
        asn1_indefinite_tag_end(asn1_data)?;
    }
    asn1_get_optional_visible_string_field(asn1_data, 0xA3, &mut seqid.chain_id)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Giimport-id` (numeric id plus optional db/release
/// strings). Ports `get_gi_import_id` from `blast_defline.c`.
fn get_gi_import_id(asn1_data: &mut Asn1Data, seqid: &mut GiImportId) -> io::Result<i32> {
    *seqid = GiImportId::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_mandatory_integer_field(asn1_data, &mut seqid.id)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA1, &mut seqid.db)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA2, &mut seqid.release)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Textseq-id` (name/accession/release/version).
/// Ports `get_text_seq_id` from `blast_defline.c`.
fn get_text_seq_id(asn1_data: &mut Asn1Data, seqid: &mut TextSeqId) -> io::Result<i32> {
    *seqid = TextSeqId::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA0, &mut seqid.name)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA1, &mut seqid.acc)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA2, &mut seqid.rel)?;
    asn1_get_optional_integer_field(asn1_data, 0xA3, &mut seqid.ver)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Patent-seq-id` (sequence index plus patent
/// citation). Ports `get_patent_seq_id` from `blast_defline.c`.
fn get_patent_seq_id(asn1_data: &mut Asn1Data, seqid: &mut PatentSeqId) -> io::Result<i32> {
    *seqid = PatentSeqId::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_mandatory_integer_field(asn1_data, &mut seqid.seqid)?;
    // The citation has an explicit [1] wrapper. Also accept the bare
    // sequence handled by the original converter.
    let wrapped = asn1_peek_byte(asn1_data)? == 0xA1;
    if wrapped {
        get_explicit_tag(asn1_data)?;
    }
    get_id_pat(asn1_data, &mut seqid.cit)?;
    if wrapped {
        asn1_indefinite_tag_end(asn1_data)?;
    }
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Object-id` — either an integer (`0xA0` branch) or
/// a VisibleString. The `id_type` field records which arm was taken.
/// Ports `get_object_id` from `blast_defline.c`.
fn get_object_id(asn1_data: &mut Asn1Data, id: &mut ObjectId) -> io::Result<i32> {
    *id = ObjectId::default();

    let _ = get_explicit_tag(asn1_data)?;
    if asn1_peek_byte(asn1_data)? == 0xA0 {
        asn1_get_mandatory_integer_field(asn1_data, &mut id.id)?;
        id.id_type = 1;
    } else {
        asn1_get_mandatory_visible_string_field(asn1_data, &mut id.str_value)?;
        id.id_type = 2;
    }
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Id-pat` patent identifier (country + either a
/// patent number or an application number, plus an optional document
/// type). Ports `get_id_pat` from `blast_defline.c`.
fn get_id_pat(asn1_data: &mut Asn1Data, id: &mut IdPat) -> io::Result<i32> {
    *id = IdPat::default();

    asn1_sequence_start(asn1_data)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA0, &mut id.country)?;
    let tag = get_explicit_tag(asn1_data)?;
    // The number may be a nested CHOICE or a direct VisibleString.
    let nested = asn1_peek_byte(asn1_data)? != 0x1A;
    let choice = if nested && tag == 0xA1 {
        get_explicit_tag(asn1_data)?
    } else {
        match tag {
            0xA1 => 0xA0,
            0xA2 => 0xA1,
            _ => return Err(invalid_blast("invalid patent number tag")),
        }
    };
    match choice {
        0xA0 => {
            asn1_get_visible_string(asn1_data, &mut id.number)?;
            id.doc_number_type = 1;
        }
        0xA1 => {
            asn1_get_visible_string(asn1_data, &mut id.app_number)?;
            id.doc_number_type = 2;
        }
        _ => return Err(invalid_blast("invalid patent number choice")),
    }
    if nested {
        asn1_indefinite_tag_end(asn1_data)?;
    }
    asn1_indefinite_tag_end(asn1_data)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA2, &mut id.doc_type)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA3, &mut id.doc_type)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode an ASN.1 `Seq-id` CHOICE. Dispatches on the explicit
/// context-specific tag (`0xA0`–`0xB3`) to one of the typed seq-id
/// parsers and records the chosen variant in `seqid.seq_id_type`.
/// Returns the variant code (or [`SEQ_NONE`] when the next byte is not
/// a recognised seq-id tag). Ports `get_seq_id` from `blast_defline.c`.
fn get_seq_id(asn1_data: &mut Asn1Data, seqid: &mut SeqId) -> io::Result<i32> {
    let field_no = asn1_peek_byte(asn1_data)?;
    match field_no {
        0xA0 => {
            let _ = get_object_id(asn1_data, &mut seqid.obj_id)?;
            seqid.seq_id_type = SEQ_LOCAL;
        }
        0xA1 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = asn1_get_integer(asn1_data, &mut seqid.int_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_GIBBSQ;
        }
        0xA2 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = asn1_get_integer(asn1_data, &mut seqid.int_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_GIBBMT;
        }
        0xA3 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_gi_import_id(asn1_data, &mut seqid.giim_id)?;
            seqid.seq_id_type = SEQ_GIIM;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA4 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            seqid.seq_id_type = SEQ_GENBANK;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA5 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            seqid.seq_id_type = SEQ_EMBL;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA6 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            seqid.seq_id_type = SEQ_PIR;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA7 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            seqid.seq_id_type = SEQ_SWISSPROT;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA8 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_patent_seq_id(asn1_data, &mut seqid.pat_id)?;
            seqid.seq_id_type = SEQ_PATENT;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xA9 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            seqid.seq_id_type = SEQ_OTHER;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xAA => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_db_tag(asn1_data, &mut seqid.db_tag_id)?;
            seqid.seq_id_type = SEQ_GENERAL;
            asn1_indefinite_tag_end(asn1_data)?;
        }
        0xAB => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = asn1_get_integer(asn1_data, &mut seqid.int_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_GI;
        }
        0xAC => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_DDBJ;
        }
        0xAD => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_PRF;
        }
        0xAE => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_pdb_seq_id(asn1_data, &mut seqid.pdb_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_PDB;
        }
        0xAF => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_TPG;
        }
        0xB0 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_TPE;
        }
        0xB1 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_TPD;
        }
        0xB2 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_GPIPE;
        }
        0xB3 => {
            let _ = get_explicit_tag(asn1_data)?;
            let _ = get_text_seq_id(asn1_data, &mut seqid.text_id)?;
            asn1_indefinite_tag_end(asn1_data)?;
            seqid.seq_id_type = SEQ_NAMED_ANNOT_TRACK;
        }
        _ => {
            seqid.seq_id_type = SEQ_NONE;
        }
    }

    Ok(seqid.seq_id_type)
}

/// Decode an ASN.1 SEQUENCE OF INTEGER into `vec`, stopping when the
/// next tag is no longer `0x02`. Ports `get_ints` from
/// `blast_defline.c`.
fn get_ints(asn1_data: &mut Asn1Data, vec: &mut Vec<Integer>) -> io::Result<i32> {
    let mut value = 0;
    asn1_sequence_start(asn1_data)?;
    loop {
        if asn1_peek_byte(asn1_data)? == 0x02 {
            let _ = asn1_get_integer(asn1_data, &mut value)?;
            vec.push(value);
        } else {
            break;
        }
    }
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode the optional `Blast-def-line.memberships` field (tag `0xA3`).
/// Returns 0 if the field is absent. Ports `get_memberships` from
/// `blast_defline.c`.
fn get_memberships(asn1_data: &mut Asn1Data, memberships: &mut Vec<Integer>) -> io::Result<i32> {
    if asn1_peek_byte(asn1_data)? != 0xA3 {
        return Ok(0);
    }

    let _ = get_explicit_tag(asn1_data)?;
    let _ = get_ints(asn1_data, memberships)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode the optional `Blast-def-line.links` field (tag `0xA4`).
/// Returns 0 if the field is absent. Ports `get_links` from
/// `blast_defline.c`.
fn get_links(asn1_data: &mut Asn1Data, links: &mut Vec<Integer>) -> io::Result<i32> {
    if asn1_peek_byte(asn1_data)? != 0xA4 {
        return Ok(0);
    }

    let _ = get_explicit_tag(asn1_data)?;
    let _ = get_ints(asn1_data, links)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode the optional `Blast-def-line.other-info` field (tag `0xA5`).
/// Returns 0 if the field is absent. Ports `get_other_info` from
/// `blast_defline.c`.
fn get_other_info(asn1_data: &mut Asn1Data, other_info: &mut Vec<Integer>) -> io::Result<i32> {
    if asn1_peek_byte(asn1_data)? != 0xA5 {
        return Ok(0);
    }

    let _ = get_explicit_tag(asn1_data)?;
    let _ = get_ints(asn1_data, other_info)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(1)
}

/// Decode a single `Blast-def-line` SEQUENCE: title, seq-id list,
/// optional taxid, and optional memberships/links/other-info vectors.
/// Ports `get_blast_defline` from `blast_defline.c`.
fn get_blast_defline(asn1_data: &mut Asn1Data, defline: &mut BlastDefline) -> io::Result<()> {
    asn1_sequence_start(asn1_data)?;
    asn1_get_optional_visible_string_field(asn1_data, 0xA0, &mut defline.title)?;
    if get_explicit_tag(asn1_data)? != 0xA1 {
        return Err(invalid_blast("expected BLAST seq-id list"));
    }
    asn1_sequence_start(asn1_data)?;
    loop {
        let mut id = SeqId::default();
        let seq_id_type = get_seq_id(asn1_data, &mut id)?;
        if seq_id_type == SEQ_NONE {
            break;
        }
        defline.seq_ids.push(id);
    }
    asn1_indefinite_tag_end(asn1_data)?;
    asn1_indefinite_tag_end(asn1_data)?;
    asn1_get_optional_integer_field(asn1_data, 0xA2, &mut defline.taxid)?;
    let _ = get_memberships(asn1_data, &mut defline.memberships)?;
    let _ = get_links(asn1_data, &mut defline.links)?;
    let _ = get_other_info(asn1_data, &mut defline.other_info)?;
    asn1_indefinite_tag_end(asn1_data)?;

    Ok(())
}

/// Construct an empty `BlastDefline`. Ports `init_blast_defline` from
/// `blast_defline.c`.
fn init_blast_defline() -> BlastDefline {
    BlastDefline::default()
}

/// Clear all fields of `defline` without freeing the backing vectors,
/// so the slot can be reused for the next OID. Ports
/// `reset_blast_defline` from `blast_defline.c`.
fn reset_blast_defline(defline: &mut BlastDefline) {
    defline.title.clear();
    defline.seq_ids.clear();
    defline.memberships.clear();
    defline.links.clear();
    defline.other_info.clear();
    defline.taxid = 0;
}

/// Release the dynamic storage held by `defline`. Ports
/// `destroy_blast_defline` from `blast_defline.c`.
fn destroy_blast_defline(defline: &mut BlastDefline) {
    reset_blast_defline(defline);
    defline.seq_ids.shrink_to_fit();
    defline.memberships.shrink_to_fit();
    defline.links.shrink_to_fit();
    defline.other_info.shrink_to_fit();
}

/// Decode the top-level `SEQUENCE OF Blast-def-line` for the current
/// OID block, growing `deflines` as needed and returning the number of
/// deflines parsed (or 0 when the cursor is past the last OID). Ports
/// `get_blast_deflines` from `blast_defline.c`.
fn get_blast_deflines(
    asn1_data: &mut Asn1Data,
    deflines: &mut Vec<BlastDefline>,
) -> io::Result<i32> {
    let mut i = 0usize;

    asn1_data.buf_len = 0;
    asn1_data.curr_pos = 0;

    if load_more_data(asn1_data)? == 0 {
        return Ok(0);
    }
    asn1_sequence_start(asn1_data)?;
    loop {
        if i == deflines.len() {
            deflines.push(init_blast_defline());
        }
        reset_blast_defline(&mut deflines[i]);
        get_blast_defline(asn1_data, &mut deflines[i])?;
        i += 1;
        if asn1_is_end_of_sequence(asn1_data)? {
            break;
        }
    }
    asn1_indefinite_tag_end(asn1_data)?;

    if asn1_data.curr_pos != asn1_data.buf_len {
        return Err(invalid_blast("trailing data in BLAST header"));
    }
    Ok(i as i32)
}

/// Convert the cumulative header-offset array into per-OID block
/// lengths and construct a [`BlastHdrData`] that streams ASN.1 deflines
/// out of `filename`. Ports `init_hdr_data` from `blast_to_fasta.c`.
fn init_hdr_data(
    filename: &str,
    hdr_offsets: &mut [u8],
    num_oids: u32,
) -> io::Result<BlastHdrData> {
    if offset_at(hdr_offsets, 0) != 0 {
        return Err(invalid_blast("invalid first header offset"));
    }
    for i in 1..(num_oids + 1) {
        let delta = offset_at(hdr_offsets, i)
            .checked_sub(offset_at(hdr_offsets, i - 1))
            .filter(|&n| n != 0)
            .ok_or_else(|| invalid_blast("invalid BLAST header offsets"))?;
        set_offset(hdr_offsets, i - 1, delta);
    }
    let mut block_lens = Vec::with_capacity(num_oids as usize);
    for i in 0..num_oids {
        block_lens.push(offset_at(hdr_offsets, i));
    }
    set_offset(hdr_offsets, num_oids, 0);

    Ok(BlastHdrData {
        hdr_file: None,
        fasta_hdr: init_string(),
        deflines: Vec::new(),
        asn1: init_asn1(filename, &block_lens, num_oids)?,
    })
}

/// Release every resource owned by `hdr`: cached deflines, the FASTA
/// header buffer, the ASN.1 cursor, and the optional header file
/// handle. Ports `free_hdr_data` from `blast_to_fasta.c`.
fn free_hdr_data(hdr: &mut BlastHdrData) {
    for defline in &mut hdr.deflines {
        destroy_blast_defline(defline);
    }
    hdr.deflines.clear();
    free_string(&mut hdr.fasta_hdr);
    free_asn1(&mut hdr.asn1);
    hdr.hdr_file = None;
}

/// Format a `Dbtag` as `db_id` (using the integer or string variant of
/// the inner `ObjectId`). Ports `db_tag_to_string` from
/// `blast_to_fasta.c`.
fn db_tag_to_string(s: &mut BlastString, tag: &DbTag) {
    string_append_bytes(s, &tag.db);
    string_append_char(s, b'_');
    object_id_to_string(s, &tag.tag);
}

fn object_id_to_string(s: &mut BlastString, id: &ObjectId) {
    if id.id_type == 1 {
        string_append_int(s, id.id);
    } else {
        string_append_bytes(s, &id.str_value);
    }
}

/// Format a `Textseq-id` as `accession[.version]`. Ports
/// `text_seq_id_to_string` from `blast_to_fasta.c`.
fn text_seq_id_to_string(s: &mut BlastString, seqid: &TextSeqId) {
    if seqid.acc.is_empty() {
        string_append_bytes(s, &seqid.name);
        return;
    }
    string_append_bytes(s, &seqid.acc);
    if seqid.ver > 0 {
        string_append_char(s, b'.');
        string_append_int(s, seqid.ver);
    }
}

/// Format a `PDB-seq-id` as `mol[_chain_id]` or `mol_<chain-byte>` when
/// only the legacy numeric chain field is set. Ports
/// `pdb_seq_id_to_string` from `blast_to_fasta.c`.
fn pdb_seq_id_to_string(s: &mut BlastString, seqid: &PdbSeqId) {
    string_append_bytes(s, &seqid.mol);
    if !seqid.chain_id.is_empty() {
        string_append_char(s, b'_');
        string_append_bytes(s, &seqid.chain_id);
    } else if seqid.chain != 0 {
        string_append_char(s, b'_');
        string_append_char(s, seqid.chain as u8);
    }
}

/// Emit the FASTA header for the `curr_defline`-th defline: leading
/// `>`, optional `kraken:taxid|...|` prefix, concatenated seq-ids, and
/// the defline title. Ports `defline_to_header` from
/// `blast_to_fasta.c`.
fn defline_to_header(
    s: &mut BlastString,
    deflines: &[BlastDefline],
    include_taxid: bool,
    curr_defline: usize,
) -> io::Result<()> {
    string_append_char(s, b'>');
    let defline = &deflines[curr_defline];

    if include_taxid && defline.taxid != 0 {
        string_append_str(s, "kraken:taxid|");
        string_append_int(s, defline.taxid);
        string_append_char(s, b'|');
    }

    let id_start = s.len;
    for seq_id in &defline.seq_ids {
        match seq_id.seq_id_type {
            // RC2 explicitly omits GI aliases. Other ID variants must read
            // the field populated by get_seq_id, even without an accession.
            SEQ_GI => {}
            SEQ_LOCAL => object_id_to_string(s, &seq_id.obj_id),
            SEQ_GIBBSQ | SEQ_GIBBMT => {
                string_append_str(
                    s,
                    if seq_id.seq_id_type == SEQ_GIBBSQ {
                        "bbs|"
                    } else {
                        "bbm|"
                    },
                );
                string_append_str(s, &seq_id.int_id.to_string());
            }
            SEQ_GIIM => {
                string_append_str(s, "gim|");
                string_append_int(s, seq_id.giim_id.id);
            }
            SEQ_PATENT => {
                let patent = &seq_id.pat_id;
                let citation = &patent.cit;
                let number = if citation.doc_number_type == 1 {
                    string_append_str(s, "pat|");
                    &citation.number
                } else {
                    string_append_str(s, "pgp|");
                    &citation.app_number
                };
                string_append_bytes(s, &citation.country);
                string_append_char(s, b'|');
                string_append_bytes(s, number);
                string_append_char(s, b'|');
                string_append_int(s, patent.seqid);
            }
            SEQ_PDB => pdb_seq_id_to_string(s, &seq_id.pdb_id),
            SEQ_GENERAL => db_tag_to_string(s, &seq_id.db_tag_id),
            _ => text_seq_id_to_string(s, &seq_id.text_id),
        }
    }

    // A GI-only defline would otherwise have no FASTA identifier.
    if s.len == id_start {
        if let Some(gi) = defline.seq_ids.iter().find(|id| id.seq_id_type == SEQ_GI) {
            string_append_str(s, "gi|");
            string_append_str(s, &gi.int_id.to_string());
            string_append_char(s, b'|');
        }
    }

    // Neither the taxid prefix nor an earlier defline supplies this ID.
    if string_data(s)
        .get(id_start as usize)
        .is_none_or(|b| b.is_ascii_whitespace() || matches!(*b, 1 | 11))
    {
        return Err(invalid_blast("missing BLAST sequence identifier"));
    }
    string_append_char(s, b' ');
    string_append_bytes(s, &defline.title);
    Ok(())
}

/// Concatenate the FASTA headers for all `num_deflines` parsed
/// deflines, separated by spaces (matching BLAST's "merged" header
/// output format). Ports `deflines_to_header` from
/// `blast_to_fasta.c`.
fn deflines_to_header(
    s: &mut BlastString,
    deflines: &[BlastDefline],
    include_taxid: bool,
    num_deflines: i32,
) -> io::Result<()> {
    for i in 0..(num_deflines as usize) {
        if string_length(s) > 0 {
            string_append_char(s, b' ');
        }
        defline_to_header(s, deflines, include_taxid, i)?;
    }
    Ok(())
}

/// Convenience wrapper that pulls the next OID's deflines into the
/// cached vector inside `hdr_data`. Ports `get_deflines` from
/// `blast_to_fasta.c`.
fn get_deflines(hdr_data: &mut BlastHdrData) -> io::Result<i32> {
    get_blast_deflines(&mut hdr_data.asn1, &mut hdr_data.deflines)
}

/// Both .nsq and .psq begin with a single NUL before the first OID.
fn open_sequence_file(filename: &str) -> io::Result<File> {
    let mut seq_file = open_file(filename)?;
    let mut first_byte = [0u8; 1];
    seq_file.read_exact(&mut first_byte)?;
    if first_byte != [0] {
        return Err(invalid_blast("missing BLAST sequence file sentinel"));
    }
    Ok(seq_file)
}

/// Validate packed block bounds. Allocate the decoded sequence from
/// its checked length, never the untrusted index maximum.
fn init_seq_data(filename: &str, end: u32) -> io::Result<BlastSeqData> {
    let seq_file = open_sequence_file(filename)?;
    check_volume_end(&seq_file, u64::from(end))?;
    let seq = init_string();
    let buffer = init_string();

    Ok(BlastSeqData {
        seq_file,
        buffer,
        seq,
        amb_data: Vec::new(),
        curr_pos: 0,
        amb_data_cap: 0,
    })
}

/// Compute the largest delta between consecutive offsets in a
/// cumulative offset array, i.e. the biggest single block we'll need
/// to buffer. Ports `max_block_size` from `blast_to_fasta.c`.
fn max_block_size(offsets: &[u8], num_oids: u32) -> io::Result<u32> {
    let mut max_length = 0;
    for i in 1..=num_oids {
        let delta = offset_at(offsets, i)
            .checked_sub(offset_at(offsets, i - 1))
            .filter(|&n| n > 0 && n < u32::MAX - 1)
            .ok_or_else(|| invalid_blast("invalid BLAST sequence offsets"))?;
        max_length = max_length.max(delta);
    }
    Ok(max_length)
}

/// An OID has ambiguity data iff the sequence block ends before the
/// ambiguity-table offset. Ports `has_ambiguous_data` from
/// `blast_to_fasta.c`.
fn has_ambiguous_data(block_end: u32, amb_start: u32) -> bool {
    block_end != amb_start
}

/// Compute the number of nucleotides in a packed 2-bit block: if the
/// number of nucleotides doesn't fill a full byte, the last byte
/// encodes both nucleotides and the remainder count. Ports
/// `get_nucleotide_length` from `blast_to_fasta.c`.
#[allow(dead_code)]
fn get_nucleotide_length(data: &[u8], data_length: usize) -> u32 {
    let remainder = data[data_length] as u32;
    ((data_length - 1) as u32) * 4 + remainder
}

fn reserve_sequence(s: &mut BlastString, len: u32) -> io::Result<()> {
    let size = len
        .checked_add(2)
        .ok_or_else(|| invalid_blast("BLAST sequence too long"))?;
    if size as usize > s.string.len() {
        s.string
            .try_reserve_exact(size as usize - s.string.len())
            .map_err(|_| io::ErrorKind::OutOfMemory)?;
        s.string.resize(size as usize, 0);
        s.cap = size;
    }
    Ok(())
}

/// Read the next OID's raw sequence block into `seq.buffer`. Ports
/// `read_seq_block` from `blast_to_fasta.c`.
fn read_seq_block(seq: &mut BlastSeqData, block_length: u32) -> io::Result<()> {
    string_clear(&mut seq.buffer);
    reserve_sequence(&mut seq.buffer, block_length)?;
    seq.buffer.len = read_into_buffer(
        &mut seq.seq_file,
        &mut seq.buffer.string[..block_length as usize],
        1,
        block_length,
    )?;
    Ok(())
}

/// Parse the per-OID ambiguity table appended to the sequence block.
///
/// The first big-endian `u32` encodes both the record count and a
/// format flag: the high bit set means each entry is a 64-bit
/// `amb64_t` (used for large genomes), otherwise entries are 32-bit
/// `amb32_t`. `format` is set to 1 / 0 accordingly, and the returned
/// value is the number of decoded records (for format 1 it's half the
/// raw count, matching the C `amb_data_len /= 2;` step). Ports
/// `read_ambiguous_data` from `blast_to_fasta.c`.
fn read_ambiguous_data(
    input: &[u8],
    output: &mut Vec<Amb>,
    output_length: u32,
    format: &mut u32,
) -> io::Result<u32> {
    let header = input
        .get(..4)
        .ok_or_else(|| invalid_blast("missing BLAST ambiguity count"))?;
    let mut amb_data_len = u32::from_be_bytes(header.try_into().unwrap());
    *format = u32::from((amb_data_len & 0x8000_0000) == 0x8000_0000);
    amb_data_len &= 0x7fff_ffff;
    // The writer places the next OID immediately after the declared
    // 32-bit words, with two words per extended entry and no padding.
    let payload = input.len() - 4;
    if !payload.is_multiple_of(4)
        || amb_data_len as usize != payload / 4
        || (*format == 1 && !amb_data_len.is_multiple_of(2))
    {
        return Err(invalid_blast("invalid BLAST ambiguity count"));
    }
    if amb_data_len > output_length {
        output.resize(
            amb_data_len as usize,
            Amb::Amb32(Amb32 {
                offset: 0,
                length: 0,
                value: 0,
            }),
        );
    }

    let mut pos = 4usize;
    if *format == 1 {
        let count = amb_data_len / 2;
        for i in 0..count as usize {
            let segment = u64::from_be_bytes(input[pos..pos + 8].try_into().unwrap());
            output[i] = Amb::Amb64(u64_to_amb64(segment));
            pos += 8;
        }
        Ok(count)
    } else {
        for i in 0..amb_data_len as usize {
            let segment = u32::from_be_bytes(input[pos..pos + 4].try_into().unwrap());
            output[i] = Amb::Amb32(u32_to_amb32(segment));
            pos += 4;
        }
        Ok(amb_data_len)
    }
}

/// Decode the 2-bit packed nucleotide block in `seq.buffer` into ASCII
/// bases in `seq.seq`, then overlay any ambiguous regions using the
/// [`MASK2DNA`] table.
///
/// The final byte of the packed block holds both the trailing
/// nucleotides and a 2-bit count of how many of them are valid (the C
/// version decrements `unamb_data_len` then walks the four 2-bit
/// fields high-to-low). Ports `reconstruct_sequence` from
/// `blast_to_fasta.c`.
fn reconstruct_sequence(
    seq: &mut BlastSeqData,
    mut unamb_data_len: u32,
    amb_data_len: u32,
) -> io::Result<()> {
    let buffer = string_data(&seq.buffer);
    let final_byte = buffer[(unamb_data_len - 1) as usize];
    unamb_data_len -= 1;
    let mut nucs_in_final_byte = u32::from(final_byte & 0x3);
    let nuc_len = unamb_data_len
        .checked_mul(4)
        .and_then(|len| len.checked_add(nucs_in_final_byte))
        .filter(|&n| n < u32::MAX - 1)
        .ok_or_else(|| invalid_blast("BLAST sequence too long"))?;

    reserve_sequence(&mut seq.seq, nuc_len)?;
    let seq_buf = &mut seq.seq.string;
    let mut j = 0usize;
    for i in 0..(unamb_data_len as usize) {
        let byte = buffer[i];
        seq_buf[j] = NCBI2NA_DECODE[((byte >> 6) & 0x3) as usize];
        seq_buf[j + 1] = NCBI2NA_DECODE[((byte >> 4) & 0x3) as usize];
        seq_buf[j + 2] = NCBI2NA_DECODE[((byte >> 2) & 0x3) as usize];
        seq_buf[j + 3] = NCBI2NA_DECODE[(byte & 0x3) as usize];
        j += 4;
    }

    let mut k = 3i32;
    while final_byte != 0 && nucs_in_final_byte > 0 {
        seq_buf[j] = NCBI2NA_DECODE[((final_byte >> ((k << 1) as u8)) & 0x3) as usize];
        j += 1;
        nucs_in_final_byte -= 1;
        k -= 1;
    }

    for amb in seq.amb_data.iter().take(amb_data_len as usize) {
        let (start, length, value) = match amb {
            Amb::Amb32(a) => (a.offset, u32::from(a.length), a.value),
            Amb::Amb64(a) => (a.offset, u32::from(a.length), a.value),
        };
        let end = start
            .checked_add(length)
            .filter(|&end| end < nuc_len)
            .ok_or_else(|| invalid_blast("BLAST ambiguity outside sequence"))?;
        seq_buf[start as usize..=end as usize].fill(MASK2DNA[value as usize]);
    }
    seq_buf[nuc_len as usize] = 0;
    seq.seq.len = nuc_len;
    Ok(())
}

/// Read and decode the next OID's sequence. Looks up the sequence and
/// ambiguity offsets in `idx_data`, reads the raw block, parses any
/// ambiguity records, reconstructs the ASCII sequence, and advances
/// the internal cursor. Ports `next_sequence` from `blast_to_fasta.c`.
fn next_sequence(seq: &mut BlastSeqData, idx_data: &BlastIdxData) -> io::Result<i32> {
    let i = seq.curr_pos;
    let mut format = 0;
    let mut amb_data_len = 0;
    let seq_start = offset_at(&idx_data.seq_arr, i);
    let seq_end = offset_at(&idx_data.seq_arr, i + 1);
    let amb_start = offset_at(&idx_data.amb_arr, i);

    if amb_start <= seq_start || amb_start > seq_end {
        return Err(invalid_blast("invalid BLAST ambiguity offset"));
    }
    read_seq_block(seq, seq_end - seq_start)?;
    if has_ambiguous_data(seq_end, amb_start) {
        let buffer = string_data(&seq.buffer);
        amb_data_len = read_ambiguous_data(
            &buffer[(amb_start - seq_start) as usize..],
            &mut seq.amb_data,
            seq.amb_data_cap,
            &mut format,
        )?;
        if amb_data_len > seq.amb_data_cap {
            seq.amb_data_cap = amb_data_len;
        }
    }

    let unamb_data_len = amb_start - seq_start;
    reconstruct_sequence(seq, unamb_data_len, amb_data_len)?;
    seq.curr_pos += 1;

    Ok(0)
}

// Check the complete rendered header, including the numeric PDB chain byte,
// before writing any part of it. One header must occupy exactly one line.
fn write_fasta_header(header: &BlastString, out: &mut dyn Write) -> io::Result<()> {
    let bytes = string_data(header);
    if memchr::memchr3(0, b'\r', b'\n', bytes).is_some() || std::str::from_utf8(bytes).is_err() {
        return Err(invalid_blast("invalid BLAST FASTA header"));
    }
    out.write_all(bytes)?;
    out.write_all(b"\n")
}

/// Write `seq` to `out` wrapped at `seq_width` columns, terminating
/// each line with `\n`. Ports `write_sequence` from
/// `blast_to_fasta.c`.
fn write_sequence(seq: &BlastString, seq_width: usize, out: &mut dyn Write) -> io::Result<()> {
    let raw_seq = string_data(seq);
    let full_width_lines = (seq.len as usize) / seq_width;
    let remainder = (seq.len as usize) % seq_width;

    for i in 0..full_width_lines {
        out.write_all(&raw_seq[i * seq_width..(i + 1) * seq_width])?;
        out.write_all(b"\n")?;
    }
    if remainder > 0 {
        out.write_all(
            &raw_seq[full_width_lines * seq_width..full_width_lines * seq_width + remainder],
        )?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

/// Release the buffers owned by `seq_data`. Ports `free_seq_data`
/// from `blast_to_fasta.c`.
fn free_seq_data(seq_data: &mut BlastSeqData) {
    free_string(&mut seq_data.buffer);
    free_string(&mut seq_data.seq);
    seq_data.amb_data.clear();
    seq_data.amb_data.shrink_to_fit();
}

/// Append every byte in `bytes` to the string. Rust helper used in
/// place of the C `(const char *)` casts that feed
/// `string_append_str` from raw `visible_string` buffers.
fn string_append_bytes(s: &mut BlastString, bytes: &[u8]) {
    for &byte in bytes {
        string_append_char(s, byte);
    }
}

/// Return the string's bytes without the trailing NUL added by
/// [`to_c_string`]. Useful for logging where the NUL would clutter
/// the output.
fn c_string_bytes(s: &mut BlastString) -> &[u8] {
    let data = to_c_string(s);
    &data[..data.len().saturating_sub(1)]
}

/// Read a 4-byte big-endian u32.
fn read_be_u32(file: &mut File) -> io::Result<u32> {
    let mut buf = [0u8; 4];
    file.read_exact(&mut buf)?;
    Ok(u32::from_be_bytes(buf))
}

/// Decode a 2-bit packed nucleotide sequence.
#[allow(dead_code)]
fn decode_ncbi2na(packed: &[u8], length: usize) -> Vec<u8> {
    let mut seq = Vec::with_capacity(length);
    for &byte in packed {
        for shift in (0..4).rev() {
            if seq.len() >= length {
                break;
            }
            let code = (byte >> (shift * 2)) & 0x03;
            seq.push(NCBI2NA_DECODE[code as usize]);
        }
    }
    seq.truncate(length);
    seq
}

/// Convert a BLAST database to FASTA format.
///
/// `db_prefix` is the path without extension (e.g., "mydb" for mydb.nin, mydb.nhr, mydb.nsq).
/// `output_path` is the FASTA output file path.
/// `include_taxid` adds kraken:taxid| prefix to headers if true.
pub fn blast_to_fasta(db_prefix: &str, output_path: &str, include_taxid: bool) -> io::Result<()> {
    // Determine file extensions based on database type
    let idx_nuc = format!("{db_prefix}.nin");
    let idx_pro = format!("{db_prefix}.pin");

    if Path::new(&idx_nuc).try_exists()? {
        return convert_nucleotide_volume(db_prefix, output_path, include_taxid, false, 80);
    }
    if !Path::new(&idx_pro).try_exists()? {
        return Err(io::Error::other(format!(
            "Cannot find BLAST index at {db_prefix}.nin or {db_prefix}.pin"
        )));
    }
    let mut idx = init_idx_data(&idx_pro)?;
    read_idx_data(&mut idx)?;
    if idx.db_seq_type != 1 {
        return Err(invalid_blast("expected a protein BLAST index"));
    }
    writeln!(
        io::stderr(),
        "BLAST database: {}",
        String::from_utf8_lossy(c_string_bytes(&mut idx.title))
    )?;
    writeln!(io::stderr(), "  Type: protein")?;
    writeln!(io::stderr(), "  Sequences: {}", idx.num_oids)?;
    writeln!(io::stderr(), "  Format version: {:#x}", idx.fmt_version)?;
    let hdr_path = format!("{db_prefix}.phr");
    let seq_path = format!("{db_prefix}.psq");
    if offset_at(&idx.seq_arr, 0) != 1 {
        return Err(invalid_blast("invalid first protein sequence offset"));
    }
    let longest = max_block_size(&idx.seq_arr, idx.num_oids)?.saturating_sub(1);
    // Strictly increasing offsets include one trailing sentinel per OID.
    let letters = u64::from(offset_at(&idx.seq_arr, idx.num_oids)) - 1 - u64::from(idx.num_oids);
    if letters != idx.vol_len || longest > idx.max_seq_len {
        return Err(invalid_blast("inconsistent BLAST protein sequence lengths"));
    }
    let file = open_sequence_file(&seq_path)?;
    check_volume_end(&file, u64::from(offset_at(&idx.seq_arr, idx.num_oids)))?;
    let mut seq = io::BufReader::new(file);
    let mut hdr = init_hdr_data(&hdr_path, &mut idx.hdr_arr, idx.num_oids)?;
    crate::utilities::check_output_paths(&[idx_pro, hdr_path, seq_path], &[output_path])?;
    crate::utilities::write_converted_file(output_path, |output| {
        for oid in 0..idx.num_oids {
            let count = get_deflines(&mut hdr)?;
            if count == 0 {
                return Err(invalid_blast("missing BLAST header"));
            }
            string_clear(&mut hdr.fasta_hdr);
            deflines_to_header(&mut hdr.fasta_hdr, &hdr.deflines, include_taxid, count)?;
            write_fasta_header(&hdr.fasta_hdr, output)?;

            // The strictly increasing offsets include one trailing zero per OID.
            let mut remaining = offset_at(&idx.seq_arr, oid + 1) - offset_at(&idx.seq_arr, oid) - 1;
            let mut line = [0u8; 70];
            while remaining > 0 {
                let n = remaining.min(line.len() as u32) as usize;
                seq.read_exact(&mut line[..n])?;
                for code in &mut line[..n] {
                    *code = ncbi_aa_decode(*code)?;
                }
                output.write_all(&line[..n])?;
                output.write_all(b"\n")?;
                remaining -= n as u32;
            }
            seq.read_exact(&mut line[..1])?;
            if line[0] != 0 {
                return Err(invalid_blast("missing protein sequence terminator"));
            }
        }
        Ok(())
    })?;
    writeln!(
        io::stderr(),
        "Wrote {} sequences to {output_path}",
        idx.num_oids
    )?;
    Ok(())
}

/// Render the one-line usage banner used by the CLI. Ports the
/// `usage` function from `blast_to_fasta.c`.
fn blast_to_fasta_usage(prog: &str) -> String {
    format!("{prog} [-hst] [-o out_file] [-w width] blast_volume")
}

/// Render the full multi-line `-h` help text. Ports the `help`
/// function from `blast_to_fasta.c`.
fn blast_to_fasta_help(prog: &str) -> String {
    [
        blast_to_fasta_usage(prog),
        "  blast_volume: the base name of the blast volume e.g. core_nt.00".to_string(),
        "  -h: print this help message and exit".to_string(),
        "  -o: The filename that the output gets saved to (default: <blast_volume>.fna)"
            .to_string(),
        "  -s: BLAST merges the headers of FASTA entries with identical sequences, this option outputs a complete FASTA record for every such header".to_string(),
        "  -t: Prepend the tax ID to the FASTA header with format kraken:taxid|12345|"
            .to_string(),
        "  -w: The width of the FASTA sequences (default: 80)".to_string(),
    ]
    .join("\n")
}

/// CLI entry point matching the original C `main` in `blast_to_fasta.c`.
///
/// Parses `-h/-o/-s/-t/-w` flags plus a single positional `blast_volume`
/// base name, opens the matching `.nin`/`.nhr`/`.nsq` files, and writes
/// FASTA output (one record per OID, or one per defline when `-s` is
/// supplied; `-t` prepends `kraken:taxid|<id>|` headers).
pub fn blast_to_fasta_main(args: &[String]) -> io::Result<()> {
    let prog = args
        .first()
        .cloned()
        .unwrap_or_else(|| "blast_to_fasta".to_string());
    let mut seq_width = 80usize;
    let mut split_hdr = false;
    let mut include_taxid = false;
    let mut out_filename: Option<String> = None;
    let (args, operands) = crate::utilities::expand_options_with_operands(args, "ow", &[])?;

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "-h" => return Err(crate::cli::help_requested(blast_to_fasta_help(&prog))),
            "-o" => {
                i += 1;
                out_filename = Some(args.get(i).cloned().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, blast_to_fasta_usage(&prog))
                })?);
            }
            "-s" => split_hdr = true,
            "-t" => include_taxid = true,
            "-w" => {
                i += 1;
                seq_width = args
                    .get(i)
                    .and_then(|s| s.parse::<usize>().ok())
                    .ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidInput, "-w has to be at least 1")
                    })?;
                if seq_width < 1 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "-w has to be at least 1",
                    ));
                }
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    blast_to_fasta_usage(&prog),
                ))
            }
        }
        i += 1;
    }

    if operands.len() > 1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            blast_to_fasta_usage(&prog),
        ));
    }
    let volume = operands.into_iter().next().ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "Missing basename of BLAST volume\n{}",
                blast_to_fasta_usage(&prog)
            ),
        )
    })?;
    let out_filename = out_filename.unwrap_or_else(|| format!("{volume}.fna"));

    convert_nucleotide_volume(&volume, &out_filename, include_taxid, split_hdr, seq_width)
}

fn convert_nucleotide_volume(
    volume: &str,
    out_filename: &str,
    include_taxid: bool,
    split_hdr: bool,
    seq_width: usize,
) -> io::Result<()> {
    let idx_path = format!("{volume}.nin");
    let hdr_path = format!("{volume}.nhr");
    let seq_path = format!("{volume}.nsq");

    let mut idx_data = init_idx_data(&idx_path)?;
    read_idx_data(&mut idx_data)?;
    if idx_data.db_seq_type != 0 {
        return Err(invalid_blast("expected a nucleotide BLAST index"));
    }
    if offset_at(&idx_data.seq_arr, 0) != 1 {
        return Err(invalid_blast("invalid first nucleotide sequence offset"));
    }
    max_block_size(&idx_data.seq_arr, idx_data.num_oids)?;
    let end = offset_at(&idx_data.seq_arr, idx_data.num_oids);
    let mut hdr_data = init_hdr_data(&hdr_path, &mut idx_data.hdr_arr, idx_data.num_oids)?;
    let mut seq_data = init_seq_data(&seq_path, end)?;

    writeln!(
        io::stderr(),
        "The version of this database is {:X}",
        idx_data.fmt_version
    )?;
    writeln!(
        io::stderr(),
        "Sequence type is: {}",
        if idx_data.db_seq_type == 0 {
            "nucleotide"
        } else {
            "protein"
        }
    )?;
    writeln!(io::stderr(), "Volume number: {}", idx_data.volume)?;
    writeln!(
        io::stderr(),
        "Title of volume: {}",
        String::from_utf8_lossy(c_string_bytes(&mut idx_data.title))
    )?;
    writeln!(
        io::stderr(),
        "Date created: {}",
        String::from_utf8_lossy(c_string_bytes(&mut idx_data.date))
    )?;
    writeln!(io::stderr(), "Number of OIDs: {}", idx_data.num_oids)?;
    writeln!(
        io::stderr(),
        "Maximum sequence length: {}",
        idx_data.max_seq_len
    )?;

    crate::utilities::check_output_paths(&[idx_path, hdr_path, seq_path], &[out_filename])?;
    crate::utilities::write_converted_file(out_filename, |out_file| {
        let mut letters = 0u64;
        for _ in 0..idx_data.num_oids {
            let num_headers = get_deflines(&mut hdr_data)?;
            if num_headers == 0 {
                return Err(invalid_blast("missing BLAST header"));
            }
            next_sequence(&mut seq_data, &idx_data)?;
            // Each OID contributes once even if multiple headers are emitted.
            letters += u64::from(seq_data.seq.len);
            if seq_data.seq.len > idx_data.max_seq_len || letters > idx_data.vol_len {
                return Err(invalid_blast(
                    "inconsistent BLAST nucleotide sequence lengths",
                ));
            }
            if split_hdr {
                for header_idx in 0..(num_headers as usize) {
                    string_clear(&mut hdr_data.fasta_hdr);
                    defline_to_header(
                        &mut hdr_data.fasta_hdr,
                        &hdr_data.deflines,
                        include_taxid,
                        header_idx,
                    )?;
                    write_fasta_header(&hdr_data.fasta_hdr, out_file)?;
                    write_sequence(&seq_data.seq, seq_width, out_file)?;
                }
            } else {
                string_clear(&mut hdr_data.fasta_hdr);
                deflines_to_header(
                    &mut hdr_data.fasta_hdr,
                    &hdr_data.deflines,
                    include_taxid,
                    num_headers,
                )?;
                write_fasta_header(&hdr_data.fasta_hdr, out_file)?;
                write_sequence(&seq_data.seq, seq_width, out_file)?;
            }
        }

        if letters != idx_data.vol_len {
            return Err(invalid_blast("inconsistent BLAST nucleotide volume length"));
        }
        Ok(())
    })?;
    free_idx_data(&mut idx_data);
    free_hdr_data(&mut hdr_data);
    free_seq_data(&mut seq_data);
    Ok(())
}

/// Decode NCBI amino acid encoding to ASCII.
fn ncbi_aa_decode(code: u8) -> io::Result<u8> {
    const AA_TABLE: &[u8] = b"-ABCDEFGHIKLMNPQRSTVWXYZU*OJ";
    AA_TABLE
        .get(code as usize)
        .copied()
        .ok_or_else(|| invalid_blast("invalid BLAST protein residue code"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    /// Write `bytes` to a unique temp-dir file named after `name` and
    /// return its path; used to feed fixture data into the file-based
    /// helpers under test.
    fn write_temp_file(name: &str, bytes: &[u8]) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(format!("{name}_{}.bin", std::process::id()));
        std::fs::write(&path, bytes).unwrap();
        path
    }

    #[test]
    /// Verify the Hacker's-Delight `nlz` and `next_power_of_2`
    /// implementations against a handful of boundary values.
    fn test_blast_utils_nlz_and_next_power_of_2() {
        assert_eq!(nlz(0), 32);
        assert_eq!(nlz(1), 31);
        assert_eq!(nlz(0x8000_0000), 0);
        assert_eq!(next_power_of_2(1), 1);
        assert_eq!(next_power_of_2(2), 2);
        assert_eq!(next_power_of_2(3), 4);
        assert_eq!(next_power_of_2(17), 32);
    }

    #[test]
    /// Smoke-test the growable `BlastString` helpers
    /// (append/copy/append/c-string/clear/free).
    fn test_blast_string_helpers() {
        let mut s = init_string();
        string_append_str(&mut s, "abc");
        string_append_char(&mut s, b'_');
        string_append_int(&mut s, 42);
        assert_eq!(string_length(&s), 6);
        assert_eq!(string_data(&s), b"abc_42");

        let mut t = init_string();
        let copied = string_copy(&mut t, &s, 0, 4, 2);
        assert_eq!(copied, 2);
        assert_eq!(string_data(&t), b"42");

        let appended = string_append(&mut t, &s, 0, 3);
        assert_eq!(appended, 3);
        assert_eq!(string_data(&t), b"42abc");

        let c_string = to_c_string(&mut t);
        assert_eq!(&c_string[..5], b"42abc");
        assert_eq!(c_string[5], 0);

        string_clear(&mut t);
        assert_eq!(string_length(&t), 0);
        free_string(&mut t);
        assert_eq!(string_capacity(&t), 0);
    }

    #[test]
    /// Exercise `read_into_buffer` plus the bitfield decoders
    /// `u32_to_amb32` / `u64_to_amb64`.
    fn test_blast_read_helpers_and_ambiguity_unpack() {
        let mut cursor = Cursor::new(vec![0x12, 0x34, 0x56, 0x78, b'h', b'i']);
        let mut buf = [0u8; 4];
        let count = read_into_buffer(&mut cursor, &mut buf, 1, 4).unwrap();
        assert_eq!(count, 4);
        assert_eq!(&buf, &[0x12, 0x34, 0x56, 0x78]);

        let amb32 = u32_to_amb32(0xA5BC_DEFA);
        assert_eq!(amb32.offset, 0x00BC_DEFA);
        assert_eq!(amb32.length, 0x5);
        assert_eq!(amb32.value, 0xA);

        let amb64 = u64_to_amb64(0xB123_4567_89AB_CDEF);
        assert_eq!(amb64.offset, 0x89AB_CDEF);
        assert_eq!(amb64.unused, 0x4567);
        assert_eq!(amb64.length, 0x123);
        assert_eq!(amb64.value, 0xB);
    }

    #[test]
    fn ambiguity_count_must_cover_all_indexed_words() {
        let decode = |bytes: &[u8]| read_ambiguous_data(bytes, &mut Vec::new(), 0, &mut 0);
        assert_eq!(decode(&[0, 0, 0, 1, 0xf0, 0, 0, 1]).unwrap(), 1);
        assert_eq!(
            decode(&[0x80, 0, 0, 2, 0xf0, 0, 0, 0, 0, 0, 0, 1]).unwrap(),
            1
        );
        for invalid in [
            &[0, 0, 0, 0, 0xf0, 0, 0, 1][..],
            &[0, 0, 0, 1, 0xf0, 0, 0, 1, 0],
            &[0x80, 0, 0, 1, 0xf0, 0, 0, 0],
            &[0x80, 0, 0, 2, 0xf0, 0, 0, 0],
        ] {
            assert_eq!(
                decode(invalid).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
        }
    }

    #[test]
    /// Round-trip a minimal synthetic `.nin` header through
    /// `init_idx_data`/`read_idx_data`, asserting every parsed field.
    fn test_blast_index_helpers() {
        let path = write_temp_file(
            "blast_idx_test",
            &[
                0, 0, 0, 5, // fmt_version
                0, 0, 0, 2, // db_seq_type
                0, 0, 0, 3, // volume
                0, 0, 0, 1, b'T', // title
                0, 0, 0, 1, b'L', // lmdb
                0, 0, 0, 1, b'D', // date
                0, 0, 0, 1, // num_oids
                7, 0, 0, 0, 1, 0, 0, 0, // vol_len
                0, 0, 0, 9, // max_seq_len
                0, 0, 0, 0, 0, 0, 0, 5, // hdr arr
                0, 0, 0, 0, 0, 0, 0, 6, // seq arr
                0, 0, 0, 0, 0, 0, 0, 7, // amb arr
            ],
        );

        let mut idx = init_idx_data(path.to_str().unwrap()).unwrap();
        read_idx_data(&mut idx).unwrap();
        assert_eq!(idx.fmt_version, 5);
        assert_eq!(idx.db_seq_type, 2);
        assert_eq!(idx.volume, 3);
        assert_eq!(string_data(&idx.title), b"T");
        assert_eq!(idx.num_oids, 1);
        assert_eq!(idx.vol_len, (1u64 << 32) + 7);
        assert_eq!(idx.max_seq_len, 9);
        assert_eq!(idx.hdr_arr.len(), 9);
        free_idx_data(&mut idx);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    /// Walk a tiny synthetic ASN.1 blob to validate the low-level
    /// cursor primitives (sequence start, visible string, integer,
    /// end-of-sequence detection).
    fn test_asn1_cursor_helpers() {
        let path = write_temp_file(
            "asn1_cursor_test",
            &[
                0x30, 0x80, // sequence start
                0x1A, 0x03, b'a', b'b', b'c', // visible string
                0x02, 0x02, 0x01, 0x2C, // integer 300
                0x00, 0x00, // end tag
            ],
        );
        let mut asn1 = init_asn1(path.to_str().unwrap(), &[13], 1).unwrap();
        load_more_data(&mut asn1).unwrap();

        asn1_sequence_start(&mut asn1).unwrap();
        let mut s = VisibleString::new();
        assert_eq!(asn1_get_visible_string(&mut asn1, &mut s).unwrap(), 3);
        assert_eq!(s, b"abc");
        let mut value = 0;
        assert_eq!(asn1_get_integer(&mut asn1, &mut value).unwrap(), 1);
        assert_eq!(value, 300);
        assert!(asn1_is_end_of_sequence(&mut asn1).unwrap());
        assert_eq!(asn1.curr_pos, 11);
        asn1_indefinite_tag_end(&mut asn1).unwrap();

        asn1.buffer[..7].copy_from_slice(&[2, 5, 1, 0, 0, 0, 7]);
        asn1.curr_pos = 0;
        let mut taxid = 0u32;
        assert_eq!(
            asn1_get_integer(&mut asn1, &mut taxid).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        asn1.curr_pos = 0;
        let mut gi = 0u64;
        asn1_get_integer(&mut asn1, &mut gi).unwrap();
        assert_eq!(gi, (1u64 << 32) + 7);
        free_asn1(&mut asn1);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    /// Cover the explicit-tag field helpers
    /// (`asn1_get_optional_*_field`) and the `get_date` dispatch on
    /// the string vs. structured branch.
    fn test_asn1_explicit_fields_and_date() {
        let path = write_temp_file(
            "asn1_fields_test",
            &[
                0xA0, 0x80, 0x1A, 0x03, b'x', b'y', b'z', 0x00, 0x00, // optional string
                0xA1, 0x80, 0x02, 0x01, 0x07, 0x00, 0x00, // optional int
                0xA0, 0x80, 0x1A, 0x04, b'2', b'0', b'2', b'6', 0x00, 0x00, // date string
            ],
        );
        let mut asn1 = init_asn1(path.to_str().unwrap(), &[26], 1).unwrap();
        load_more_data(&mut asn1).unwrap();

        let mut s = VisibleString::new();
        asn1_get_optional_visible_string_field(&mut asn1, 0xA0, &mut s).unwrap();
        assert_eq!(s, b"xyz");

        let mut value = 0;
        asn1_get_optional_integer_field(&mut asn1, 0xA1, &mut value).unwrap();
        assert_eq!(value, 7);

        let mut d = Date::default();
        assert_eq!(get_date(&mut asn1, &mut d).unwrap(), 1);
        assert_eq!(d.date_type, 1);
        assert_eq!(d.str_value, b"2026");

        std::fs::remove_file(path).unwrap();
    }

    #[test]
    /// End-to-end test of `get_blast_deflines`: hand-crafted ASN.1
    /// payload with a title, a `seq_gi` seq-id, a taxid, and a
    /// memberships vector.
    fn test_blast_defline_readers() {
        let path = write_temp_file(
            "blast_defline_test",
            &[
                0x30, 0x80, // deflines sequence
                0x30, 0x80, // defline sequence
                0xA0, 0x80, 0x1A, 0x05, b't', b'i', b't', b'l', b'e', 0x00, 0x00, // title
                0xA1, 0x80, 0x30, 0x80, // seq-id list wrapper
                0xAB, 0x80, 0x02, 0x01, 0x2A, 0x00, 0x00, // gi seq-id
                0x00, 0x00, // seq-id list sequence end
                0x00, 0x00, // seq-id wrapper end
                0xA2, 0x80, 0x02, 0x02, 0x03, 0xE8, 0x00, 0x00, // taxid 1000
                0xA3, 0x80, 0x30, 0x80, // memberships wrapper/list
                0x02, 0x01, 0x01, 0x02, 0x01, 0x02, // memberships
                0x00, 0x00, // memberships sequence end
                0x00, 0x00, // memberships wrapper end
                0x00, 0x00, // defline sequence end
                0x00, 0x00, // deflines sequence end
            ],
        );
        let mut asn1 = init_asn1(path.to_str().unwrap(), &[56], 1).unwrap();
        let mut deflines = Vec::new();

        assert_eq!(get_blast_deflines(&mut asn1, &mut deflines).unwrap(), 1);
        assert_eq!(deflines.len(), 1);
        assert_eq!(deflines[0].title, b"title");
        assert_eq!(deflines[0].taxid, 1000);
        assert_eq!(deflines[0].memberships, vec![1, 2]);
        assert_eq!(deflines[0].seq_ids.len(), 1);
        assert_eq!(deflines[0].seq_ids[0].seq_id_type, SEQ_GI);
        assert_eq!(deflines[0].seq_ids[0].int_id, 42);

        destroy_blast_defline(&mut deflines[0]);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn headers_retain_ids_without_text_accessions() {
        let cases: &[(&[u8], &[u8])] = &[
            (
                &[0xa0, 128, 0xa1, 128, 26, 2, b'x', b'y', 0, 0, 0, 0],
                b">xy title",
            ),
            (&[0xa0, 128, 0xa0, 128, 2, 1, 42, 0, 0, 0, 0], b">42 title"),
            (&[0xa1, 128, 2, 1, 42, 0, 0], b">bbs|42 title"),
            (&[0xa2, 128, 2, 1, 42, 0, 0], b">bbm|42 title"),
            (
                &[0xa3, 128, 48, 128, 0xa0, 128, 2, 1, 42, 0, 0, 0, 0, 0, 0],
                b">gim|42 title",
            ),
            (
                &[0xa6, 128, 48, 128, 0xa0, 128, 26, 1, b'x', 0, 0, 0, 0, 0, 0],
                b">x title",
            ),
            (
                &[
                    0xa8, 128, 48, 128, 0xa0, 128, 2, 1, 3, 0, 0, 0xa1, 128, 48, 128, 0xa0, 128,
                    26, 2, b'U', b'S', 0, 0, 0xa1, 128, 0xa0, 128, 26, 1, b'7', 0, 0, 0, 0, 0, 0,
                    0, 0, 0, 0, 0, 0,
                ],
                b">pat|US|7|3 title",
            ),
        ];
        for (encoded, expected) in cases {
            let path = write_temp_file("blast_seqid", encoded);
            let mut cursor = init_asn1(path.to_str().unwrap(), &[encoded.len() as u32], 1).unwrap();
            load_more_data(&mut cursor).unwrap();
            let mut seqid = SeqId::default();
            get_seq_id(&mut cursor, &mut seqid).unwrap();
            let defline = BlastDefline {
                title: b"title".to_vec(),
                seq_ids: vec![seqid],
                ..Default::default()
            };
            let mut header = init_string();
            defline_to_header(&mut header, &[defline], false, 0).unwrap();
            assert_eq!(string_data(&header), *expected);
            std::fs::remove_file(path).unwrap();
        }
    }

    #[test]
    fn every_defline_requires_a_rendered_identifier() {
        for seq_ids in [vec![], vec![SeqId::default()]] {
            let missing = BlastDefline {
                title: b"title".to_vec(),
                taxid: 7,
                seq_ids,
                ..Default::default()
            };
            let valid = BlastDefline {
                seq_ids: vec![SeqId {
                    seq_id_type: SEQ_GI,
                    int_id: 42,
                    ..Default::default()
                }],
                ..Default::default()
            };
            let lines = [valid, missing];
            for include_taxid in [false, true] {
                let err =
                    deflines_to_header(&mut init_string(), &lines, include_taxid, 2).unwrap_err();
                assert_eq!(err.kind(), io::ErrorKind::InvalidData);
                assert!(err
                    .to_string()
                    .contains("missing BLAST sequence identifier"));
            }
        }
    }

    #[test]
    /// Exercise the header construction (`deflines_to_header` with a
    /// taxid prefix) and the sequence reconstruction path
    /// (`max_block_size`, `next_sequence`, `write_sequence`,
    /// `get_nucleotide_length`) on minimal hand-built fixtures.
    fn test_blast_header_and_sequence_helpers() {
        let mut hdr_offsets = vec![];
        hdr_offsets.extend_from_slice(&0u32.to_be_bytes());
        hdr_offsets.extend_from_slice(&37u32.to_be_bytes());
        let hdr_path = write_temp_file(
            "blast_hdr_blocks",
            &[
                0x30, 0x80, 0x30, 0x80, 0xA0, 0x80, 0x1A, 0x01, b'a', 0x00, 0x00, 0xA1, 0x80, 0x30,
                0x80, 0xAB, 0x80, 0x02, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xA2, 0x80,
                0x02, 0x01, 0x07, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            ],
        );
        let mut hdr = init_hdr_data(hdr_path.to_str().unwrap(), &mut hdr_offsets, 1).unwrap();
        assert_eq!(get_deflines(&mut hdr).unwrap(), 1);
        free_hdr_data(&mut hdr);
        std::fs::remove_file(hdr_path).unwrap();

        let mut header = init_string();
        let mut defline = init_blast_defline();
        defline.title = b"a".to_vec();
        defline.taxid = 7;
        defline.seq_ids.push(SeqId {
            seq_id_type: SEQ_GI,
            int_id: 1,
            ..Default::default()
        });
        defline.seq_ids.push(SeqId {
            text_id: TextSeqId {
                acc: b"ACC".to_vec(),
                ver: 2,
                ..Default::default()
            },
            seq_id_type: SEQ_GENBANK,
            ..Default::default()
        });
        deflines_to_header(&mut header, &[defline], true, 1).unwrap();
        assert_eq!(c_string_bytes(&mut header), b">kraken:taxid|7|ACC.2 a");

        let mut seq_offsets = vec![];
        seq_offsets.extend_from_slice(&0u32.to_be_bytes());
        seq_offsets.extend_from_slice(&2u32.to_be_bytes());
        let mut amb_offsets = vec![];
        amb_offsets.extend_from_slice(&2u32.to_be_bytes());
        amb_offsets.extend_from_slice(&2u32.to_be_bytes());
        let seq_path = write_temp_file("blast_seq_blocks", &[0, 0b00_01_10_11, 0b00_00_00_00]);
        let mut seq = init_seq_data(seq_path.to_str().unwrap(), 3).unwrap();
        let idx = BlastIdxData {
            idx_file: File::open(&seq_path).unwrap(),
            fmt_version: 0,
            db_seq_type: 0,
            volume: 0,
            title: init_string(),
            lmdb_file: init_string(),
            date: init_string(),
            num_oids: 1,
            vol_len: 0,
            max_seq_len: 8,
            hdr_arr: vec![],
            seq_arr: seq_offsets,
            amb_arr: amb_offsets,
        };
        assert_eq!(max_block_size(&idx.seq_arr, 1).unwrap(), 2);
        assert!(!has_ambiguous_data(2, 2));
        assert_eq!(next_sequence(&mut seq, &idx).unwrap(), 0);
        assert_eq!(string_data(&seq.seq), b"ACGT");
        assert_eq!(get_nucleotide_length(&[0, 0, 0, 2], 3), 10);

        let mut out = Vec::new();
        write_sequence(&seq.seq, 3, &mut out).unwrap();
        assert_eq!(&out, b"ACG\nT\n");

        free_seq_data(&mut seq);
        std::fs::remove_file(seq_path).unwrap();
    }

    #[test]
    fn test_ncbi_decode() {
        assert_eq!(decode_ncbi2na(&[0b00_01_10_11], 4), b"ACGT");
        assert_eq!(ncbi_aa_decode(1).unwrap(), b'A');
        assert_eq!(ncbi_aa_decode(21).unwrap(), b'X');
        assert!(ncbi_aa_decode(28).is_err());
        assert!(ncbi_aa_decode(255).is_err());
    }

    fn reject_unindexed_data(base: &std::path::Path, out: &std::path::Path, extensions: [&str; 2]) {
        let previous = std::fs::read(out).unwrap();
        for extension in extensions {
            let path = base.with_extension(extension);
            let data = std::fs::read(&path).unwrap();
            std::fs::write(&path, [&data[..], &[0]].concat()).unwrap();
            let error =
                blast_to_fasta(base.to_str().unwrap(), out.to_str().unwrap(), false).unwrap_err();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
            assert_eq!(std::fs::read(out).unwrap(), previous);
            std::fs::write(path, data).unwrap();
        }
    }

    #[test]
    fn protein_v5_reads_lmdb_taxid_and_terminator() {
        let dir = tempfile::tempdir().unwrap();
        let base = dir.path().join("volume");
        let out = dir.path().join("out");
        let header = [
            0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 1, b'a', 0, 0, 0xa1, 0x80, 0x30, 0x80, 0xab,
            0x80, 2, 1, 1, 0, 0, 0, 0, 0, 0, 0xa2, 0x80, 2, 1, 7, 0, 0, 0, 0, 0, 0,
        ];
        let index: Vec<_> = [
            5,
            1,
            0,
            0,
            4,
            u32::from_be_bytes(*b"lmdb"),
            0,
            1,
            3u32.swap_bytes(),
            0,
            3,
            0,
            header.len() as u32,
            1,
            5,
        ]
        .into_iter()
        .flat_map(u32::to_be_bytes)
        .collect();
        std::fs::write(base.with_extension("pin"), &index).unwrap();
        std::fs::write(base.with_extension("phr"), header).unwrap();
        let psq = base.with_extension("psq");
        std::fs::write(&psq, [0, 1, 2, 3, 0]).unwrap();
        let convert = |taxid| blast_to_fasta(base.to_str().unwrap(), out.to_str().unwrap(), taxid);
        assert_eq!(
            crate::cli::run_cli_from([
                "kraken2",
                "blast2fasta",
                "--input",
                base.to_str().unwrap(),
                "--output",
                out.to_str().unwrap(),
                "--include-taxid",
            ]),
            0
        );
        assert_eq!(
            std::fs::read(&out).unwrap(),
            b">kraken:taxid|7|gi|1| a\nABC\n"
        );
        convert(false).unwrap();
        reject_unindexed_data(&base, &out, ["phr", "psq"]);
        assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        for byte in [0, b'\r', b'\n', 0xff] {
            let mut bad_title = header;
            bad_title[8] = byte;
            std::fs::write(base.with_extension("phr"), bad_title).unwrap();
            assert_eq!(
                convert(true).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
            assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        }
        std::fs::write(base.with_extension("phr"), header).unwrap();
        std::fs::write(&psq, [0, 1, 255, 3, 0]).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        std::fs::write(&psq, [0, 1, 2, 3, 0]).unwrap();
        let mut inconsistent = index.clone();
        inconsistent[32..40].copy_from_slice(&4u64.to_le_bytes());
        std::fs::write(base.with_extension("pin"), inconsistent).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        let mut shifted = index.clone();
        shifted[52..56].copy_from_slice(&2u32.to_be_bytes());
        std::fs::write(base.with_extension("pin"), shifted).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        std::fs::write(base.with_extension("pin"), &index).unwrap();
        std::fs::write(&psq, [1, 1, 2, 3, 0]).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        std::fs::write(&psq, [0, 1, 2, 3, 4]).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(std::fs::read(&out).unwrap(), b">gi|1| a\nABC\n");
        std::fs::write(&psq, [0, 1, 2, 3]).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        std::fs::write(base.with_extension("pin"), &index[..index.len() - 1]).unwrap();
        assert_eq!(
            convert(true).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
    }

    #[test]
    fn one_record_blast_volume_produces_text_fasta() {
        let dir = tempfile::tempdir().unwrap();
        let base = dir.path().join("volume");
        let out = dir.path().join("out");
        let header = [
            0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 1, b'a', 0, 0, 0xa1, 0x80, 0x30, 0x80, 0xab,
            0x80, 2, 1, 1, 0, 0, 0, 0, 0, 0, 0xa2, 0x80, 2, 1, 7, 0, 0, 0, 0, 0, 0,
        ];
        let index: Vec<_> = [
            5,
            0,
            0,
            0,
            0,
            0,
            1,
            4u32.swap_bytes(),
            0,
            4,
            0,
            header.len() as u32,
            1,
            3,
            3,
            3,
        ]
        .into_iter()
        .flat_map(u32::to_be_bytes)
        .collect();
        // The metadata maximum must never determine the allocation.
        let mut index = index;
        index[36..40].copy_from_slice(&u32::MAX.to_be_bytes());
        std::fs::write(base.with_extension("nin"), &index).unwrap();
        std::fs::write(base.with_extension("nhr"), header).unwrap();
        std::fs::write(base.with_extension("nsq"), [0, 0x1b, 0]).unwrap();
        let args = [
            "blast_to_fasta".to_string(),
            format!("-o{}", out.display()),
            "-stw3".to_string(),
            base.display().to_string(),
        ];
        blast_to_fasta_main(&args).unwrap();
        assert_eq!(
            std::fs::read(&out).unwrap(),
            b">kraken:taxid|7|gi|1| a\nACG\nT\n"
        );
        blast_to_fasta(base.to_str().unwrap(), out.to_str().unwrap(), true).unwrap();
        assert_eq!(
            std::fs::read(&out).unwrap(),
            b">kraken:taxid|7|gi|1| a\nACGT\n"
        );
        // V4 omits the volume number and LMDB filename.
        let mut v4 = index.clone();
        v4[3] = 4;
        v4.drain(16..20);
        v4.drain(8..12);
        std::fs::write(base.with_extension("nin"), &v4).unwrap();
        blast_to_fasta(base.to_str().unwrap(), out.to_str().unwrap(), true).unwrap();
        reject_unindexed_data(&base, &out, ["nhr", "nsq"]);
        std::fs::write(base.with_extension("nsq"), [0, 0x1b, 1]).unwrap();
        assert_eq!(
            blast_to_fasta_main(&args).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(
            std::fs::read(&out).unwrap(),
            b">kraken:taxid|7|gi|1| a\nACGT\n"
        );
        std::fs::write(base.with_extension("nsq"), [0, 0x1b, 0]).unwrap();
        std::fs::write(base.with_extension("nin"), &index).unwrap();
        for index in [0, 1, 5, 9, 11, 29, 32] {
            let mut corrupted = header;
            corrupted[index] = 0xff;
            std::fs::write(base.with_extension("nhr"), corrupted).unwrap();
            assert_eq!(
                blast_to_fasta_main(&args).unwrap_err().kind(),
                io::ErrorKind::InvalidData
            );
            assert_eq!(
                std::fs::read(&out).unwrap(),
                b">kraken:taxid|7|gi|1| a\nACGT\n"
            );
        }
        std::fs::write(base.with_extension("nhr"), &header[..12]).unwrap();
        assert_eq!(
            blast_to_fasta_main(&args).unwrap_err().kind(),
            io::ErrorKind::UnexpectedEof
        );
        std::fs::write(base.with_extension("nhr"), header).unwrap();
        std::fs::write(base.with_extension("nsq"), [0, 0x1b]).unwrap();
        assert!(blast_to_fasta_main(&args).is_err());
    }

    #[test]
    /// Pin down the usage banner and the `-h` help text so any
    /// rewording shows up as a test failure.
    fn test_blast_to_fasta_usage_and_help() {
        assert_eq!(
            blast_to_fasta_usage("blast_to_fasta"),
            "blast_to_fasta [-hst] [-o out_file] [-w width] blast_volume"
        );
        assert!(blast_to_fasta_help("blast_to_fasta").contains("kraken:taxid|12345|"));
    }

    #[test]
    /// Invoking the CLI with no positional argument must yield the
    /// "Missing basename of BLAST volume" error.
    fn test_blast_to_fasta_main_requires_volume() {
        let err = blast_to_fasta_main(&["blast_to_fasta".to_string()]).unwrap_err();
        assert!(err.to_string().contains("Missing basename of BLAST volume"));
    }
}

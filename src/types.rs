/// Taxonomy node ID (internal or external).
pub type TaxId = u64;

/// Hash table key type (64-bit minimizer hash).
pub type HKey = u64;

/// Hash table value type (32-bit taxonomy ID).
pub type HValue = u32;

/// Map from taxonomy IDs to counts.
pub type TaxonCounts = ahash::AHashMap<TaxId, u64>;

/// Maximum taxonomy ID value.
pub const TAXID_MAX: TaxId = u64::MAX;

/// Database index options — must exactly match C++ struct layout.
/// Verified via offsetof(): total size = 64 bytes on 64-bit Linux.
///
/// Layout:
///   offset  0: k (8 bytes, usize)
///   offset  8: l (8 bytes, usize)
///   offset 16: spaced_seed_mask (8 bytes, u64)
///   offset 24: toggle_mask (8 bytes, u64)
///   offset 32: dna_db (1 byte, bool)
///   offset 33: _padding (7 bytes)
///   offset 40: minimum_acceptable_hash_value (8 bytes, u64)
///   offset 48: revcom_version (4 bytes, i32)
///   offset 52: db_version (4 bytes, i32)
///   offset 56: db_type (4 bytes, i32)
///   offset 60: _padding2 (4 bytes)
///   total:  64 bytes
#[repr(C)]
#[derive(Debug, Clone, Copy, Default)]
pub struct IndexOptions {
    pub k: usize,
    pub l: usize,
    pub spaced_seed_mask: u64,
    pub toggle_mask: u64,
    pub dna_db: bool,
    _padding: [u8; 7],
    pub minimum_acceptable_hash_value: u64,
    pub revcom_version: i32,
    pub db_version: i32,
    pub db_type: i32,
    _padding2: [u8; 4],
}

impl IndexOptions {
    /// Construct a zero-initialized `IndexOptions`. All fields (including
    /// padding) are set to 0, matching how the C++ build path initializes
    /// the struct before writing to disk.
    pub fn new() -> Self {
        Self::default()
    }

    /// The reference format uses little-endian 64-bit sizes regardless of
    /// the Rust host. Legacy files can omit trailing version fields.
    pub fn read_from_file(filename: &str) -> std::io::Result<Self> {
        use std::io::{self, Read};
        let mut file = crate::mmap_file::open_shared(filename)?;
        let mut bytes = [0u8; 64];
        file.read_exact(&mut bytes[..33])?;
        let mut tail = &mut bytes[33..];
        let length = 33 + io::copy(&mut file.take(31), &mut tail)?;
        // Legacy records may omit whole trailing fields. A truncated
        // threshold or version must not be interpreted as a smaller value.
        if matches!(length, 41..=47 | 49..=51 | 53..=55 | 57..=59) {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "partial index options field",
            ));
        }
        if bytes[32] > 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid DNA database flag",
            ));
        }
        let word = |i| u64::from_le_bytes(bytes[i..i + 8].try_into().unwrap());
        let int = |i| i32::from_le_bytes(bytes[i..i + 4].try_into().unwrap());
        let size = |i| {
            usize::try_from(word(i)).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "index size exceeds host range")
            })
        };
        Ok(Self {
            k: size(0)?,
            l: size(8)?,
            spaced_seed_mask: word(16),
            toggle_mask: word(24),
            dna_db: bytes[32] != 0,
            minimum_acceptable_hash_value: word(40),
            revcom_version: int(48),
            db_version: int(52),
            db_type: int(56),
            _padding: bytes[33..40].try_into().unwrap(),
            _padding2: bytes[60..64].try_into().unwrap(),
        })
    }

    pub fn write_to_file(&self, filename: &str) -> std::io::Result<()> {
        let mut bytes = [0u8; 64];
        for (offset, value) in [
            (0, self.k as u64),
            (8, self.l as u64),
            (16, self.spaced_seed_mask),
            (24, self.toggle_mask),
            (40, self.minimum_acceptable_hash_value),
        ] {
            bytes[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
        }
        bytes[32] = u8::from(self.dna_db);
        // Keep reserved bytes on a round trip. New options initialize them to zero.
        bytes[33..40].copy_from_slice(&self._padding);
        bytes[60..64].copy_from_slice(&self._padding2);
        for (offset, value) in [
            (48, self.revcom_version),
            (52, self.db_version),
            (56, self.db_type),
        ] {
            bytes[offset..offset + 4].copy_from_slice(&value.to_le_bytes());
        }
        std::io::Write::write_all(&mut crate::utilities::create_output(filename)?, &bytes)
    }
}

/// Taxonomy node — must exactly match C++ struct layout.
/// 7 x u64 = 56 bytes, no padding needed.
#[repr(C)]
#[derive(Debug, Clone, Copy, Default)]
pub struct TaxonomyNode {
    pub parent_id: u64,
    pub first_child: u64,
    pub child_count: u64,
    pub name_offset: u64,
    pub rank_offset: u64,
    pub external_id: u64,
    pub godparent_id: u64,
}

/// Compact hash table cell — 32 bits: key in high bits, value in low bits.
#[repr(C)]
#[derive(Debug, Clone, Copy, Default)]
pub struct CompactHashCell {
    pub data: u32,
}

impl CompactHashCell {
    /// Extract the compacted key (high bits) from this cell. The returned
    /// value is the truncated MurmurHash3 of the original key — the full
    /// key is never stored.
    #[inline]
    pub fn hashed_key(&self, value_bits: usize) -> HKey {
        (self.data >> value_bits) as HKey
    }

    /// Extract the stored value (low `value_bits` bits) from this cell.
    #[inline]
    pub fn value(&self, value_bits: usize) -> HValue {
        self.data & ((1u32 << value_bits) - 1)
    }

    /// Pack a compacted key and value into the 32-bit cell. The key goes in
    /// the high bits, the value in the low `value_bits` bits.
    ///
    /// Invalid widths and oversized values return an error without changing the cell.
    #[inline]
    pub fn populate(
        &mut self,
        compacted_key: HKey,
        val: HValue,
        key_bits: usize,
        value_bits: usize,
    ) -> std::io::Result<()> {
        if !(1..32).contains(&value_bits)
            || key_bits != 32 - value_bits
            || compacted_key >= 1u64 << key_bits
            || val >= 1u32 << value_bits
        {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "invalid compact hash cell layout, key or value",
            ));
        }
        self.data = ((compacted_key as u32) << value_bits) | val;
        Ok(())
    }
}

/// Sequence format (FASTA or FASTQ).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SequenceFormat {
    #[default]
    AutoDetect,
    Fasta,
    Fastq,
}

/// A biological sequence with header, comment, bases, and optional quality scores.
#[derive(Debug, Clone, Default)]
pub struct Sequence {
    pub format: SequenceFormat,
    pub header: String,
    pub comment: String,
    pub seq: String,
    pub quals: String,
}

impl Sequence {
    /// Convert sequence to FASTA/FASTQ string representation.
    /// Port of C++ `Sequence::to_string()`.
    pub fn to_fasta_string(&self) -> String {
        let mut s = String::new();
        match self.format {
            SequenceFormat::Fastq => {
                s.push('@');
                s.push_str(&self.header);
                if !self.comment.is_empty() {
                    s.push(' ');
                    s.push_str(&self.comment);
                }
                s.push('\n');
                s.push_str(&self.seq);
                s.push_str("\n+\n");
                s.push_str(&self.quals);
                s.push('\n');
            }
            _ => {
                s.push('>');
                s.push_str(&self.header);
                if !self.comment.is_empty() {
                    s.push(' ');
                    s.push_str(&self.comment);
                }
                s.push('\n');
                s.push_str(&self.seq);
                s.push('\n');
            }
        }
        s
    }
}

impl std::fmt::Display for Sequence {
    /// Delegate to [`to_fasta_string`](Sequence::to_fasta_string) so that
    /// `format!("{}", seq)` round-trips a record back into FASTA/FASTQ text.
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.to_fasta_string())
    }
}

/// Constants matching C++ mmscanner.h
pub const DEFAULT_TOGGLE_MASK: u64 = 0xe37e28c4271b5a2d;
pub const DEFAULT_SPACED_SEED_MASK: u64 = 0;
pub const BITS_PER_CHAR_DNA: usize = 2;
pub const BITS_PER_CHAR_PRO: usize = 4;
pub const CURRENT_REVCOM_VERSION: i32 = 1;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn invalid_cell_fields_leave_the_previous_key_and_value_intact() {
        let mut cell = CompactHashCell::default();
        cell.populate(2, 15, 28, 4).unwrap();
        assert!(cell.populate(1 << 28, 0, 28, 4).is_err());
        for (key_bits, value_bits, value) in [
            (28, 4, 16),
            (27, 4, 1),
            (32, 0, 0),
            (0, 32, 1),
            (1, usize::MAX, 1),
        ] {
            assert!(cell.populate(0, value, key_bits, value_bits).is_err());
            assert_eq!(cell.hashed_key(4), 2);
            assert_eq!(cell.value(4), 15);
        }
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn test_index_options_size() {
        assert_eq!(std::mem::size_of::<IndexOptions>(), 64);
    }

    #[test]
    fn test_index_options_roundtrip() {
        let mut opts = IndexOptions::new();
        opts.k = 35;
        opts.l = 31;
        opts.spaced_seed_mask = 0;
        opts.toggle_mask = DEFAULT_TOGGLE_MASK;
        opts.dna_db = true;
        opts.minimum_acceptable_hash_value = 0;
        opts.revcom_version = CURRENT_REVCOM_VERSION;

        let tmp = tempfile::NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap();

        opts.write_to_file(path).unwrap();
        let loaded = IndexOptions::read_from_file(path).unwrap();

        assert_eq!(loaded.k, 35);
        assert_eq!(loaded.l, 31);
        assert_eq!(loaded.toggle_mask, DEFAULT_TOGGLE_MASK);
        assert!(loaded.dna_db);
        assert_eq!(loaded.revcom_version, CURRENT_REVCOM_VERSION);
    }

    #[test]
    fn test_index_options_short_legacy_file() {
        // Older Kraken 2 databases (e.g. 2019 GTDB r89) ship a 56-byte opts.k2d.
        // C++ reads only file-size bytes into a zeroed struct; we must too.
        let mut opts = IndexOptions::new();
        opts.k = 35;
        opts.l = 31;
        opts.toggle_mask = DEFAULT_TOGGLE_MASK;
        opts.dna_db = true;
        opts.revcom_version = 1;
        opts.db_version = 7;
        opts.db_type = 9;
        let tmp = tempfile::NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap();
        opts.write_to_file(path).unwrap();
        let mut bytes = std::fs::read(path).unwrap();
        bytes.truncate(56);
        std::fs::write(path, &bytes).unwrap();

        let loaded = IndexOptions::read_from_file(path).unwrap();
        assert_eq!(loaded.k, 35);
        assert_eq!(loaded.l, 31);
        assert_eq!(loaded.toggle_mask, DEFAULT_TOGGLE_MASK);
        assert!(loaded.dna_db);
        assert_eq!(loaded.revcom_version, 1);
        assert_eq!(loaded.db_version, 7);
        assert_eq!(loaded.db_type, 0); // beyond file end: zero, as in C++
    }

    #[test]
    fn options_reject_partial_fields_and_invalid_database_flags() {
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();
        let mut bytes = [0u8; 64];
        for len in [33, 40, 48, 52, 56, 60, 64] {
            std::fs::write(path, &bytes[..len]).unwrap();
            IndexOptions::read_from_file(path).unwrap();
        }
        for len in [32, 41, 47, 49, 51, 53, 55, 57, 59] {
            std::fs::write(path, &bytes[..len]).unwrap();
            assert_eq!(
                IndexOptions::read_from_file(path).unwrap_err().kind(),
                std::io::ErrorKind::UnexpectedEof
            );
        }
        bytes[32] = 2;
        std::fs::write(path, bytes).unwrap();
        assert_eq!(
            IndexOptions::read_from_file(path).unwrap_err().kind(),
            std::io::ErrorKind::InvalidData
        );
    }

    #[test]
    fn test_index_options_matches_reference() {
        // Compare Rust-written IndexOptions with C++-generated reference
        let ref_path = format!("{}/tests/reference/opts.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            return;
        }
        // Read reference, write with Rust, compare bytes (roundtrip)
        let opts = IndexOptions::read_from_file(&ref_path).unwrap();
        let tmp = tempfile::NamedTempFile::new().unwrap();
        opts.write_to_file(tmp.path().to_str().unwrap()).unwrap();

        let ref_bytes = std::fs::read(&ref_path).unwrap();
        let rust_bytes = std::fs::read(tmp.path()).unwrap();
        assert_eq!(
            ref_bytes, rust_bytes,
            "IndexOptions roundtrip differs from C++ reference"
        );
    }

    #[test]
    fn test_index_options_read_reference() {
        let ref_path = format!("{}/tests/reference/opts.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            return;
        }
        let opts = IndexOptions::read_from_file(&ref_path).unwrap();
        assert_eq!(opts.k, 35);
        assert_eq!(opts.l, 31);
        assert!(opts.dna_db);
        assert_eq!(opts.revcom_version, 1);
    }
}

use crate::types::*;

/// Require a nonempty window and reserve one bit above the packed l-mer.
pub(crate) fn validate_lengths(k: usize, l: usize, dna: bool) -> std::io::Result<()> {
    let bits = if dna {
        BITS_PER_CHAR_DNA
    } else {
        BITS_PER_CHAR_PRO
    };
    let max_l = 63 / bits;
    if l == 0 || l > max_l || k < l || k > isize::MAX as usize {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "invalid k={k}, l={l}: require 1 <= l <= {max_l} and l <= k <= {}",
                isize::MAX
            ),
        ));
    }
    Ok(())
}

#[derive(Clone, Copy)]
struct MinimizerData {
    candidate: u64,
    pos: isize,
}

/// Sliding-window deque whose capacity doubles when a larger k-mer needs it.
const INITIAL_QUEUE_CAPACITY: usize = 64;

struct MinQueue {
    data: Vec<MinimizerData>,
    head: usize,
    len: usize,
}

impl MinQueue {
    /// Construct an empty deque. The backing array is pre-filled with
    /// zeroed `MinimizerData` so reads of un-written slots are safe.
    #[inline]
    fn new() -> Self {
        Self {
            data: vec![
                MinimizerData {
                    candidate: 0,
                    pos: 0,
                };
                INITIAL_QUEUE_CAPACITY
            ],
            head: 0,
            len: 0,
        }
    }

    /// Reset to empty without touching the backing array.
    #[inline]
    fn clear(&mut self) {
        self.head = 0;
        self.len = 0;
    }

    /// True iff no elements are currently in the deque.
    #[inline]
    fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Borrow the oldest element (the current window minimum candidate).
    /// Caller must ensure the deque is non-empty.
    #[inline]
    fn front(&self) -> &MinimizerData {
        debug_assert!(self.len > 0);
        &self.data[self.head]
    }

    /// Borrow the most recently pushed element. Caller must ensure the
    /// deque is non-empty.
    #[inline]
    fn back(&self) -> &MinimizerData {
        debug_assert!(self.len > 0);
        &self.data[(self.head + self.len - 1) & (self.data.len() - 1)]
    }

    /// Push onto the tail, growing without changing queue order when needed.
    #[inline]
    fn push_back(&mut self, x: MinimizerData) {
        if self.len == self.data.len() {
            self.data.rotate_left(self.head);
            self.data.resize(
                self.len * 2,
                MinimizerData {
                    candidate: 0,
                    pos: 0,
                },
            );
            self.head = 0;
        }
        let idx = (self.head + self.len) & (self.data.len() - 1);
        self.data[idx] = x;
        self.len += 1;
    }

    /// Drop the tail element (used to discard candidates dominated by a
    /// new arrival in the sliding-window minimum).
    #[inline]
    fn pop_back(&mut self) {
        debug_assert!(self.len > 0);
        self.len -= 1;
    }

    /// Drop the head element (used when the current minimum falls out of
    /// the window).
    #[inline]
    fn pop_front(&mut self) {
        debug_assert!(self.len > 0);
        self.head = (self.head + 1) & (self.data.len() - 1);
        self.len -= 1;
    }
}

/// Minimizer scanner — extracts minimizers from DNA or protein sequences.
/// Exact port of C++ `MinimizerScanner` from `mmscanner.h/cc`.
///
/// For each `k`-mer the scanner reports the minimum (under XOR-with-toggle
/// ordering) `l`-mer occurring within it. A sliding-window minimum is
/// maintained in a monotone deque (`MinQueue`) so amortised cost per
/// k-mer is O(1). DNA `l`-mers are canonicalised by taking
/// `min(lmer, reverse_complement(lmer))`; protein sequences are encoded
/// using a reduced 15-letter alphabet (4 bits per character) packed in
/// **AGCT** order (not ACGT). Ambiguous bases (anything outside the
/// alphabet) reset the scanner state and mark subsequent minimizers as
/// ambiguous until the next clean l-mer.
pub struct MinimizerScanner {
    seq: Vec<u8>,
    k: isize,
    l: isize,
    str_pos: usize,
    start: usize,
    finish: usize,
    spaced_seed_mask: u64,
    dna: bool,
    toggle_mask: u64,
    lmer: u64,
    lmer_mask: u64,
    last_minimizer: u64,
    loaded_ch: isize,
    queue: MinQueue,
    queue_pos: isize,
    last_ambig: u64,
    lookup_table: [u8; 256],
    revcom_version: i32,
}

impl MinimizerScanner {
    /// Create a scanner for length-`k` k-mers over length-`l` minimizers.
    ///
    /// `spaced_seed_mask` may be 0 (use the full l-mer) or a non-zero
    /// mask that ANDs the canonical l-mer to spaced positions. `toggle_mask`
    /// XORs the l-mer before/after the minimum search so the ordering can be
    /// shifted away from lexicographic (zero recovers lexicographic order).
    /// `revcom_version` selects between two reverse-complement bit packings
    /// (0 = legacy, 1 = current); old databases need 0.
    pub fn new(
        k: isize,
        l: isize,
        spaced_seed_mask: u64,
        dna: bool,
        toggle_mask: u64,
        revcom_version: i32,
    ) -> Self {
        Self::try_new(k, l, spaced_seed_mask, dna, toggle_mask, revcom_version)
            .expect("invalid minimizer scanner lengths")
    }

    /// Check window and packing limits before constructing the scanner.
    pub fn try_new(
        k: isize,
        l: isize,
        spaced_seed_mask: u64,
        dna: bool,
        toggle_mask: u64,
        revcom_version: i32,
    ) -> std::io::Result<Self> {
        validate_lengths(k as usize, l as usize, dna)?;
        let bits_per_char = if dna {
            BITS_PER_CHAR_DNA
        } else {
            BITS_PER_CHAR_PRO
        };

        let mut lmer_mask: u64 = 1;
        lmer_mask <<= l as u64 * bits_per_char as u64;
        lmer_mask -= 1;

        let toggle_mask = toggle_mask & lmer_mask;

        let mut lookup_table = [0xFFu8; 256];

        if dna {
            Self::set_lookup(&mut lookup_table, b'A', 0x00);
            Self::set_lookup(&mut lookup_table, b'C', 0x01);
            Self::set_lookup(&mut lookup_table, b'G', 0x02);
            Self::set_lookup(&mut lookup_table, b'T', 0x03);
        } else {
            // Reduced 15-letter protein alphabet
            Self::set_lookup(&mut lookup_table, b'*', 0x00);
            Self::set_lookup(&mut lookup_table, b'U', 0x00);
            Self::set_lookup(&mut lookup_table, b'O', 0x00);
            Self::set_lookup(&mut lookup_table, b'A', 0x01);
            Self::set_lookup(&mut lookup_table, b'N', 0x02);
            Self::set_lookup(&mut lookup_table, b'Q', 0x02);
            Self::set_lookup(&mut lookup_table, b'S', 0x02);
            Self::set_lookup(&mut lookup_table, b'C', 0x03);
            Self::set_lookup(&mut lookup_table, b'D', 0x04);
            Self::set_lookup(&mut lookup_table, b'E', 0x04);
            Self::set_lookup(&mut lookup_table, b'F', 0x05);
            Self::set_lookup(&mut lookup_table, b'G', 0x06);
            Self::set_lookup(&mut lookup_table, b'H', 0x07);
            Self::set_lookup(&mut lookup_table, b'I', 0x08);
            Self::set_lookup(&mut lookup_table, b'L', 0x08);
            Self::set_lookup(&mut lookup_table, b'K', 0x09);
            Self::set_lookup(&mut lookup_table, b'P', 0x0a);
            Self::set_lookup(&mut lookup_table, b'R', 0x0b);
            Self::set_lookup(&mut lookup_table, b'M', 0x0c);
            Self::set_lookup(&mut lookup_table, b'V', 0x0c);
            Self::set_lookup(&mut lookup_table, b'T', 0x0d);
            Self::set_lookup(&mut lookup_table, b'W', 0x0e);
            Self::set_lookup(&mut lookup_table, b'Y', 0x0f);
        }

        Ok(MinimizerScanner {
            seq: Vec::new(),
            k,
            l,
            str_pos: 0,
            start: 0,
            finish: 0,
            spaced_seed_mask,
            dna,
            toggle_mask,
            lmer: 0,
            lmer_mask,
            last_minimizer: !0u64,
            loaded_ch: 0,
            queue: MinQueue::new(),
            queue_pos: 0,
            last_ambig: 0,
            lookup_table,
            revcom_version,
        })
    }

    pub(crate) fn matches_index(&self, index: &IndexOptions) -> bool {
        self.k as usize == index.k
            && self.l as usize == index.l
            && self.dna == index.dna_db
            && self.spaced_seed_mask == index.spaced_seed_mask
            && self.toggle_mask == (index.toggle_mask & self.lmer_mask)
            && self.revcom_version == index.revcom_version
    }

    /// Register both the upper- and lower-case form of `ch` in the lookup
    /// table with the same encoded value.
    fn set_lookup(table: &mut [u8; 256], ch: u8, val: u8) {
        table[ch as usize] = val;
        table[ch.to_ascii_lowercase() as usize] = val;
    }

    /// Reset the scanner onto a new sequence buffer covering the half-open
    /// range `[start, finish)`. Clamps `finish` to the sequence length and
    /// short-circuits to an exhausted state if the interval is shorter than
    /// a single l-mer. Clears the sliding-window queue and ambiguous-base
    /// tracking.
    pub fn load_sequence(&mut self, seq: &str, start: usize, finish: usize) {
        // A builder subblock can be much smaller than the full sequence.
        // Keep absolute positions but only copy the bytes we will visit.
        self.finish = finish.min(seq.len());
        self.start = start.min(self.finish);
        self.seq.clear();
        self.seq
            .extend_from_slice(&seq.as_bytes()[self.start..self.finish]);
        self.str_pos = self.start;
        if self.seq.len() < self.l as usize {
            self.str_pos = self.finish;
        }

        self.queue.clear();
        self.queue_pos = 0;
        self.loaded_ch = 0;
        self.last_minimizer = !0u64;
        self.last_ambig = 0;
    }

    /// Stream one (minimum, ambiguous) pair per complete window.
    /// The default DNA window has five candidates. Keeping the last four
    /// in registers avoids maintaining a deque for such a short minimum.
    pub(crate) fn classification_windows<'a>(
        &'a mut self,
        sequence: &'a str,
    ) -> impl Iterator<Item = (u64, bool)> + 'a {
        let short = self.dna && self.revcom_version != 0 && self.k - self.l == 4;
        if !short {
            self.load_sequence(sequence, 0, usize::MAX);
        }
        let mut bases = sequence.bytes().enumerate();
        let mut forward = 0u64;
        let mut reverse = 0u64;
        let mut previous = [0u64; 4];
        let mut clean = 0usize;
        let seed = if self.spaced_seed_mask == 0 {
            u64::MAX
        } else {
            self.spaced_seed_mask
        };
        std::iter::from_fn(move || {
            if !short {
                let value = self.next_minimizer()?;
                return Some((value, self.is_ambiguous()));
            }
            for (i, base) in bases.by_ref() {
                let code = self.lookup_table[base as usize];
                if code == 0xff {
                    clean = 0;
                } else {
                    clean += 1;
                    forward = ((forward << 2) | u64::from(code)) & self.lmer_mask;
                    reverse = (reverse >> 2) | (u64::from(code ^ 3) << (2 * (self.l - 1)));
                }
                // RC2 resumes with four clean candidates when the oldest
                // base is ambiguous. Exclude the stale fifth candidate.
                let current = (forward.min(reverse) & seed) ^ self.toggle_mask;
                let [a, b, c, d] = previous;
                previous = [b, c, d, current];
                if i + 1 >= self.k as usize {
                    let a = if clean == self.k as usize - 1 {
                        u64::MAX
                    } else {
                        a
                    };
                    let minimum = a.min(b).min(c.min(d)).min(current);
                    return Some((minimum ^ self.toggle_mask, clean < self.k as usize - 1));
                }
            }
            None
        })
    }

    /// Returns the next minimizer, or None if exhausted.
    #[inline]
    pub fn next_minimizer(&mut self) -> Option<u64> {
        if self.dna {
            self.next_minimizer_inner::<{ BITS_PER_CHAR_DNA as u32 }, true>()
        } else {
            self.next_minimizer_inner::<{ BITS_PER_CHAR_PRO as u32 }, false>()
        }
    }

    /// Inner body of `next_minimizer` parameterized on the alphabet so LLVM
    /// can constant-fold `bits_per_char` (shift amounts) and the DNA branch.
    /// Also inlined into both monomorphizations.
    #[inline]
    fn next_minimizer_inner<const BITS: u32, const DNA: bool>(&mut self) -> Option<u64> {
        if self.str_pos >= self.finish {
            return None;
        }

        const fn ambig(bits: u32) -> u64 {
            (1u64 << bits) - 1
        }
        let ambig_code: u64 = ambig(BITS);
        let mut changed_minimizer = false;

        while !changed_minimizer {
            // Incorporate next character(s)
            if self.loaded_ch == self.l {
                self.loaded_ch -= 1;
            }
            while self.loaded_ch < self.l && self.str_pos < self.finish {
                self.loaded_ch += 1;
                self.lmer <<= BITS;
                self.last_ambig <<= BITS;

                let base = self.seq[self.str_pos - self.start];
                let lookup_code = self.lookup_table[base as usize];
                self.str_pos += 1;

                if lookup_code == 0xFF {
                    self.queue.clear();
                    self.queue_pos = 0;
                    self.lmer = 0;
                    self.loaded_ch = 0;
                    self.last_ambig |= ambig_code;
                } else {
                    self.lmer |= lookup_code as u64;
                }
                self.lmer &= self.lmer_mask;
                self.last_ambig &= self.lmer_mask;

                if (self.str_pos - self.start) >= self.k as usize && self.loaded_ch < self.l {
                    return Some(self.last_minimizer);
                }
            }

            if self.loaded_ch < self.l {
                return None;
            }

            let canonical_lmer = if DNA {
                self.canonical_representation(self.lmer, self.l as u8)
            } else {
                self.lmer
            };

            let canonical_lmer = if self.spaced_seed_mask != 0 {
                canonical_lmer & self.spaced_seed_mask
            } else {
                canonical_lmer
            };

            let candidate_lmer = canonical_lmer ^ self.toggle_mask;

            if self.k == self.l {
                self.last_minimizer = candidate_lmer ^ self.toggle_mask;
                return Some(self.last_minimizer);
            }

            // Sliding window minimum
            while !self.queue.is_empty() && self.queue.back().candidate > candidate_lmer {
                self.queue.pop_back();
            }

            if self.queue.is_empty() && self.queue_pos >= self.k - self.l {
                changed_minimizer = true;
            }

            self.queue.push_back(MinimizerData {
                candidate: candidate_lmer,
                pos: self.queue_pos,
            });

            if self.queue.front().pos < self.queue_pos - self.k + self.l {
                self.queue.pop_front();
                changed_minimizer = true;
            }

            if self.queue_pos == self.k - self.l {
                changed_minimizer = true;
            }
            self.queue_pos += 1;

            if self.str_pos - self.start >= self.k as usize {
                break;
            }
        }

        debug_assert!(!self.queue.is_empty());
        self.last_minimizer = self.queue.front().candidate ^ self.toggle_mask;
        Some(self.last_minimizer)
    }

    /// Check if the current minimizer position is ambiguous.
    #[inline]
    pub fn is_ambiguous(&self) -> bool {
        // Match RC2's recovery after k - l clean candidates. Commit
        // b3ee4e5 required the entire k-mer to be clean in both paths.
        // When k == l the queue is unused and last_ambig decides.
        self.queue_pos < self.k - self.l || self.last_ambig != 0
    }

    /// Reverse complement of a k-mer (DNA only).
    /// Exact port of C++ `MinimizerScanner::reverse_complement()`.
    #[inline]
    fn reverse_complement(&self, mut kmer: u64, n: u8) -> u64 {
        // Reverse bit pairs
        kmer = ((kmer & 0xCCCCCCCCCCCCCCCC) >> 2) | ((kmer & 0x3333333333333333) << 2);
        kmer = ((kmer & 0xF0F0F0F0F0F0F0F0) >> 4) | ((kmer & 0x0F0F0F0F0F0F0F0F) << 4);
        kmer = ((kmer & 0xFF00FF00FF00FF00) >> 8) | ((kmer & 0x00FF00FF00FF00FF) << 8);
        kmer = ((kmer & 0xFFFF0000FFFF0000) >> 16) | ((kmer & 0x0000FFFF0000FFFF) << 16);
        kmer = kmer.rotate_left(32);

        // Complement
        if self.revcom_version == 0 {
            (!kmer) & ((1u64 << (n as u64 * 2)) - 1)
        } else {
            ((!kmer) >> (64 - n as u64 * 2)) & ((1u64 << (n as u64 * 2)) - 1)
        }
    }

    /// Canonical representation = min(kmer, reverse_complement(kmer)).
    #[inline]
    fn canonical_representation(&self, kmer: u64, n: u8) -> u64 {
        let revcom = self.reverse_complement(kmer, n);
        if kmer < revcom {
            kmer
        } else {
            revcom
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classification_windows_match_general_scanner() {
        for (k, l, dna, version) in [
            (5, 1, true, 1),
            (12, 8, true, 1),
            (35, 31, true, 1),
            (35, 31, true, 0),
            (15, 11, false, 1),
            (31, 31, true, 1),
            (37, 31, true, 1),
        ] {
            for (seed, toggle) in [(0, 0), (0x1234_5678_9999_5678, 0x87ab_cdef_3000_1122)] {
                let mut reference = MinimizerScanner::new(k, l, seed, dna, toggle, version);
                let mut fast = MinimizerScanner::new(k, l, seed, dna, toggle, version);
                let text = "aCgTTGCAAAGTCTTGCgagacatTGGCCGTTTCTA".repeat(4);
                for len in [0, k as usize - 1, k as usize, text.len()] {
                    for pos in 0..=len {
                        let mut seq = text[..len].to_string();
                        if pos < len {
                            seq.replace_range(pos..pos + 1, "N");
                        }
                        reference.load_sequence(&seq, 0, usize::MAX);
                        let mut actual = fast.classification_windows(&seq);
                        while let Some(value) = reference.next_minimizer() {
                            let (observed, ambiguous) = actual.next().unwrap();
                            assert_eq!(ambiguous, reference.is_ambiguous());
                            if !ambiguous {
                                assert_eq!(observed, value);
                            }
                        }
                        assert_eq!(actual.next(), None);
                    }
                }
            }
        }
    }

    #[test]
    fn rejects_invalid_scanner_dimensions() {
        for (k, l, dna) in [
            (-1, 3, true),
            (0, 0, true),
            (3, 4, true),
            (32, 32, true),
            (16, 16, false),
        ] {
            assert!(MinimizerScanner::try_new(k, l, 0, dna, 0, 1).is_err());
        }
    }

    fn collect_minimizers(seq: &str, k: isize, l: isize) -> (Vec<u64>, Vec<bool>) {
        let mut scanner = MinimizerScanner::new(
            k,
            l,
            DEFAULT_SPACED_SEED_MASK,
            true,
            DEFAULT_TOGGLE_MASK,
            CURRENT_REVCOM_VERSION,
        );
        scanner.load_sequence(seq, 0, usize::MAX);
        let mut mins = Vec::new();
        let mut ambs = Vec::new();
        while let Some(m) = scanner.next_minimizer() {
            mins.push(m);
            ambs.push(scanner.is_ambiguous());
        }
        (mins, ambs)
    }

    #[test]
    fn test_minimizer_produces_output() {
        let seq = "ACGATCGACGACGATCGATCGATCGATCGATCGATCGATCG";
        let (mins, _) = collect_minimizers(seq, 10, 5);
        assert!(
            !mins.is_empty(),
            "Should produce minimizers for a 41-char sequence with k=10 l=5"
        );
    }

    #[test]
    fn test_minimizer_consistency() {
        // Same input should always give same output
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let (m1, a1) = collect_minimizers(seq, 15, 8);
        let (m2, a2) = collect_minimizers(seq, 15, 8);
        assert_eq!(m1, m2);
        assert_eq!(a1, a2);
    }

    #[test]
    fn test_minimizer_ambiguous_bases() {
        // Sequence with N's should report ambiguous positions
        let seq = "NNNNNACGATCGACGATCGATCGATCGATCGATCGATCG";
        let (mins, ambs) = collect_minimizers(seq, 10, 5);
        assert!(!mins.is_empty());
        // First minimizers should be ambiguous (N's at start)
        assert!(
            ambs[0],
            "First minimizer should be ambiguous due to leading N's"
        );
        // Later minimizers should not be ambiguous
        let first_clear = ambs.iter().position(|&a| !a);
        assert!(
            first_clear.is_some(),
            "Should have some non-ambiguous minimizers"
        );
    }

    #[test]
    fn test_minimizer_all_same_bases() {
        // Homopolymer: all A's. Should produce minimizers.
        let seq = "AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA";
        let (mins, _) = collect_minimizers(seq, 10, 5);
        assert!(!mins.is_empty());
        // All minimizers from a homopolymer should be the same
        let first = mins[0];
        for &m in &mins[1..] {
            assert_eq!(m, first, "Homopolymer should yield identical minimizers");
        }
    }

    #[test]
    fn test_minimizer_k_equals_l() {
        // When k==l, should short-circuit to direct l-mer output
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT";
        let (mins, _) = collect_minimizers(seq, 10, 10);
        assert!(!mins.is_empty());
        // Should have (len - k + 1) minimizers
        assert_eq!(mins.len(), seq.len() - 10 + 1);
    }

    #[test]
    fn subrange_matches_fresh_scan() {
        let seq = "ACGTTGCATCGAATCG";
        let mut scanner =
            MinimizerScanner::new(6, 3, 0, true, DEFAULT_TOGGLE_MASK, CURRENT_REVCOM_VERSION);
        scanner.load_sequence(seq, 5, seq.len());
        let mins: Vec<_> = std::iter::from_fn(|| scanner.next_minimizer()).collect();
        assert_eq!(mins, collect_minimizers(&seq[5..], 6, 3).0);
    }

    #[test]
    fn ambiguity_recovery_matches_rc2() {
        for seq in ["ACGTNACGTACGT", "NNACNNACGTN", "ACGTACGTACGT"] {
            for k in 1..=8 {
                for l in 1..=k {
                    // With multiple candidates, RC2 permits an N only at
                    // the very start of the window. A sole candidate must
                    // be entirely clean.
                    let skip = usize::from(k != l);
                    let expected = seq
                        .as_bytes()
                        .windows(k)
                        .map(|w| w[skip..].contains(&b'N'))
                        .collect::<Vec<_>>();
                    let (_, flags) = collect_minimizers(seq, k as isize, l as isize);
                    assert_eq!(flags, expected, "{seq}, k={k} l={l}");
                }
            }
        }
        let seq = format!("AN{}", "A".repeat(149));
        let (_, flags) = collect_minimizers(&seq, 35, 31);
        assert_eq!(flags.len(), 117);
        assert!(flags[0]);
        assert!(flags[1..].iter().all(|&ambiguous| !ambiguous));
    }

    #[test]
    fn test_minimizer_count() {
        // For a clean sequence of length L with k-mer length k,
        // we should get exactly L - k + 1 minimizers (one per k-mer position)
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"; // 40 bp
        let k = 10isize;
        let l = 5isize;
        let (mins, _) = collect_minimizers(seq, k, l);
        assert_eq!(
            mins.len(),
            seq.len() - k as usize + 1,
            "Expected {} minimizers, got {}",
            seq.len() - k as usize + 1,
            mins.len()
        );
    }

    #[test]
    fn test_minimizer_different_params() {
        let seq = "ACGATCGACGACGATCGATCGATCGATCGATCGATCGATCG";
        // Different k/l should generally give different minimizer sequences
        let (m1, _) = collect_minimizers(seq, 10, 5);
        let (m2, _) = collect_minimizers(seq, 15, 8);
        // They should have different lengths at minimum
        assert_ne!(m1.len(), m2.len());
    }
}

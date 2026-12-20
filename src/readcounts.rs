use crate::hyperloglog::HyperLogLogPlusMinus;
use std::collections::HashSet;

/// ReadCounts with HyperLogLog for distinct k-mer estimation (default mode).
/// Infallible counter operations saturate at `u64::MAX`.
#[derive(Clone, Default)]
pub struct ReadCounts {
    pub n_reads: u64,
    pub n_kmers: u64,
    pub kmers: HyperLogLogPlusMinus,
}

impl ReadCounts {
    /// Construct an empty `ReadCounts` (zero reads, zero k-mers, empty HLL).
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of reads counted for this taxon.
    pub fn read_count(&self) -> u64 {
        self.n_reads
    }

    /// Increment the read counter by one. Mirrors C++ `incrementReadCount()`.
    pub fn increment_read_count(&mut self) {
        self.n_reads = self.n_reads.saturating_add(1);
    }

    /// Total number of k-mers observed (with multiplicity).
    pub fn kmer_count(&self) -> u64 {
        self.n_kmers
    }

    /// Estimated number of distinct k-mers (HyperLogLog cardinality).
    pub fn distinct_kmer_count(&self) -> u64 {
        self.kmers.size()
    }

    /// Record a k-mer: bumps the total count and inserts it into the HLL
    /// sketch used for the distinct-k-mer estimate.
    pub fn add_kmer(&mut self, kmer: u64) {
        self.n_kmers = self.n_kmers.saturating_add(1);
        self.kmers.insert(kmer);
    }

    /// Combine another counter into this one — used to aggregate per-thread
    /// counters at the end of classification. Mirrors C++ `operator+=`.
    pub fn merge(&mut self, other: &ReadCounts) {
        self.n_reads = self.n_reads.saturating_add(other.n_reads);
        self.n_kmers = self.n_kmers.saturating_add(other.n_kmers);
        // An empty clade accumulator has no precision of its own yet.
        if other.kmers.n_observed() != 0 {
            if self.kmers.n_observed() == 0 {
                self.kmers.clone_from(&other.kmers);
            } else {
                self.kmers.merge(&other.kmers);
            }
        }
    }
}

impl std::ops::AddAssign for ReadCounts {
    /// Forwards to [`merge`](Self::merge) so `a += b` matches the C++
    /// `operator+=` semantics.
    fn add_assign(&mut self, other: Self) {
        self.merge(&other);
    }
}

/// ReadCounts with exact counting via HashSet (when EXACT_COUNTING is needed).
/// Infallible counter operations saturate at `u64::MAX`.
#[derive(Clone, Default)]
pub struct ReadCountsExact {
    pub n_reads: u64,
    pub n_kmers: u64,
    pub kmers: HashSet<u64>,
}

impl ReadCountsExact {
    /// Construct an empty exact counter.
    pub fn new() -> Self {
        Self::default()
    }

    /// Number of reads counted for this taxon.
    pub fn read_count(&self) -> u64 {
        self.n_reads
    }

    /// Increment the read counter by one.
    pub fn increment_read_count(&mut self) {
        self.n_reads = self.n_reads.saturating_add(1);
    }

    /// Total number of k-mers observed (with multiplicity).
    pub fn kmer_count(&self) -> u64 {
        self.n_kmers
    }

    /// Exact distinct-k-mer count (set cardinality).
    pub fn distinct_kmer_count(&self) -> u64 {
        self.kmers.len() as u64
    }

    /// Record a k-mer: bumps the total count and inserts it into the
    /// exact-set of distinct k-mers.
    pub fn add_kmer(&mut self, kmer: u64) {
        self.n_kmers = self.n_kmers.saturating_add(1);
        self.kmers.insert(kmer);
    }

    /// Combine another exact counter into this one. Mirrors the C++
    /// `operator+=` plus the set-union overload at the bottom of
    /// `readcounts.h`.
    pub fn merge(&mut self, other: &ReadCountsExact) {
        self.n_reads = self.n_reads.saturating_add(other.n_reads);
        self.n_kmers = self.n_kmers.saturating_add(other.n_kmers);
        self.kmers.extend(&other.kmers);
    }
}

/// Type alias matching C++ READCOUNTER (default = HLL-based).
pub type ReadCounter = ReadCounts;

/// Map from taxid to read counters.
pub type TaxonCounters = std::collections::BTreeMap<u64, ReadCounter>;

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repeated_merges_do_not_wrap_totals() {
        let mut sketch = ReadCounts::new();
        let mut exact = ReadCountsExact::new();
        sketch.increment_read_count();
        exact.increment_read_count();
        sketch.add_kmer(42);
        exact.add_kmer(42);
        for _ in 0..64 {
            sketch.merge(&sketch.clone());
            exact.merge(&exact.clone());
        }
        assert_eq!(sketch.read_count(), u64::MAX);
        assert_eq!(exact.read_count(), u64::MAX);
        assert_eq!(sketch.kmer_count(), u64::MAX);
        assert_eq!(exact.kmer_count(), u64::MAX);
        assert_eq!(sketch.distinct_kmer_count(), 1);
        assert_eq!(exact.distinct_kmer_count(), 1);
    }
}

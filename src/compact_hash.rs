use std::cell::UnsafeCell;
use std::fs::File;
use std::io::{self, Read, Write};
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};

use parking_lot::Mutex;

use crate::hash::murmurhash3;
use crate::mmap_file::MMapFile;
use crate::types::*;

const LOCK_ZONES: usize = 256;

const HEADER_LEN: usize = 32;

// Do not create a worker and a private histogram for tiny ranges.
const MIN_CELLS_PER_COUNTER: usize = 64 * 1024;

#[derive(Clone, Copy, Default)]
pub(crate) struct Lookup {
    hash: u64,
    index: usize,
    pub value: HValue,
}

enum Cells {
    Owned32(Vec<AtomicU32>),
    Owned40(Vec<UnsafeCell<[u8; 5]>>),
    Mapped(MMapFile),
}

impl Cells {
    fn try_new(capacity: usize, width: usize) -> io::Result<Self> {
        // Both cell representations admit all-zero bytes. Allocate through
        // calloc so buffered loading can fill pages without first writing zeros.
        let cells = match width {
            4 => Self::Owned32(unsafe { zeroed_cells(capacity)? }),
            5 => Self::Owned40(unsafe { zeroed_cells(capacity)? }),
            _ => unreachable!("unsupported compact hash cell width"),
        };
        #[cfg(target_os = "linux")]
        let cells = {
            let mut cells = cells;
            advise_huge_pages(cells.bytes_mut());
            cells
        };
        Ok(cells)
    }

    fn bytes_mut(&mut self) -> &mut [u8] {
        // Both owned representations have no padding and allow every bit pattern.
        unsafe {
            match self {
                Self::Owned32(cells) => {
                    std::slice::from_raw_parts_mut(cells.as_mut_ptr().cast(), cells.len() * 4)
                }
                Self::Owned40(cells) => {
                    std::slice::from_raw_parts_mut(cells.as_mut_ptr().cast(), cells.len() * 5)
                }
                Self::Mapped(_) => unreachable!("mapped storage is read-only"),
            }
        }
    }

    /// The caller must prevent all cell writes while using this slice.
    unsafe fn bytes(&self) -> &[u8] {
        match self {
            Self::Owned32(cells) => {
                std::slice::from_raw_parts(cells.as_ptr().cast(), cells.len() * 4)
            }
            Self::Owned40(cells) => {
                std::slice::from_raw_parts(cells.as_ptr().cast(), cells.len() * 5)
            }
            Self::Mapped(mapping) => &mapping.as_slice()[HEADER_LEN..],
        }
    }
}

const _: () = assert!(std::mem::size_of::<AtomicU32>() == 4);

#[cfg(target_os = "linux")]
fn advise_huge_pages(bytes: &mut [u8]) {
    const HUGE_PAGE: usize = 2 * 1024 * 1024;
    if bytes.len() < HUGE_PAGE {
        return;
    }
    let start = bytes.as_mut_ptr();
    let offset = start.align_offset(HUGE_PAGE);
    let len = bytes.len().saturating_sub(offset) / HUGE_PAGE * HUGE_PAGE;
    if len != 0 {
        // Advise only fully aligned pages wholly inside this cell allocation.
        // This is an optional performance hint. Unsupported kernels must
        // still be able to load and build the table with normal pages.
        if unsafe { libc::madvise(start.add(offset).cast(), len, libc::MADV_HUGEPAGE) } != 0 {
            let error = io::Error::last_os_error();
            if error.raw_os_error() != Some(libc::EINVAL) {
                let _ = writeln!(
                    io::stderr(),
                    "Huge pages unavailable, using normal pages ({error})"
                );
            }
        }
    }
}

fn read_table_cells(mut file: &File, cells: &mut [u8]) -> io::Result<()> {
    #[cfg(unix)]
    {
        const MIN_WORKER_BYTES: usize = 4 * 1024 * 1024;
        let threads = std::env::var("K2_DB_READ_THREADS")
            .ok()
            .map(|value| value.parse::<i32>().unwrap_or(1).max(1) as usize)
            .unwrap_or(8)
            .min(64)
            .min(cells.len() / MIN_WORKER_BYTES);
        if threads > 1 {
            return read_cells_at(file, cells, threads);
        }
    }
    file.read_exact(cells)
}

#[cfg(unix)]
fn read_cells_at(file: &File, cells: &mut [u8], threads: usize) -> io::Result<()> {
    use std::os::unix::fs::FileExt;
    use std::thread;

    let chunk_size = cells.len().div_ceil(threads).max(1);
    thread::scope(|scope| {
        let mut readers = Vec::new();
        for (index, chunk) in cells.chunks_mut(chunk_size).enumerate() {
            let offset = (HEADER_LEN + index * chunk_size) as u64;
            readers.push(
                thread::Builder::new()
                    .spawn_scoped(scope, move || file.read_exact_at(chunk, offset))?,
            );
        }
        let mut status = Ok(());
        for reader in readers {
            let result = reader
                .join()
                .unwrap_or_else(|_| Err(io::Error::other("hash table reader panicked")));
            status = status.and(result);
        }
        status
    })
}

/// T must have nonzero size and be valid when zero-initialized.
unsafe fn zeroed_cells<T>(capacity: usize) -> io::Result<Vec<T>> {
    if capacity == 0 {
        return Ok(Vec::new());
    }
    let layout = std::alloc::Layout::array::<T>(capacity).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "hash table allocation too large",
        )
    })?;
    let cells = std::alloc::alloc_zeroed(layout).cast::<T>();
    if cells.is_null() {
        return Err(io::ErrorKind::OutOfMemory.into());
    }
    Ok(Vec::from_raw_parts(cells, capacity, capacity))
}

/// Kraken 2's compact probabilistic hash table with 32- or 40-bit cells.
pub struct CompactHashTable {
    capacity: usize,
    size: AtomicUsize,
    key_bits: usize,
    value_bits: usize,
    cell_width: usize,
    value_mask: u64,
    cells: Cells,
    zone_locks: Vec<Mutex<()>>,
}

impl CompactHashTable {
    pub fn new(capacity: usize, key_bits: usize, value_bits: usize) -> Self {
        Self::try_new(capacity, key_bits, value_bits).expect("cannot create compact hash table")
    }

    /// Construct a table, reporting invalid layouts and failed cell allocations.
    pub fn try_new(capacity: usize, key_bits: usize, value_bits: usize) -> io::Result<Self> {
        let width = Self::cell_width(key_bits, value_bits)?;
        Ok(Self::with_cells(
            capacity,
            0,
            key_bits,
            value_bits,
            width,
            Cells::try_new(capacity, width)?,
        ))
    }

    fn cell_width(key_bits: usize, value_bits: usize) -> io::Result<usize> {
        match key_bits.checked_add(value_bits) {
            Some(bits @ (32 | 40)) if key_bits > 0 && (1..=31).contains(&value_bits) => {
                Ok(bits / 8)
            }
            _ => Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid compact hash table cell layout",
            )),
        }
    }

    fn with_cells(
        capacity: usize,
        size: usize,
        key_bits: usize,
        value_bits: usize,
        cell_width: usize,
        cells: Cells,
    ) -> Self {
        Self {
            capacity,
            size: AtomicUsize::new(size),
            key_bits,
            value_bits,
            cell_width,
            value_mask: (1u64 << value_bits) - 1,
            cells,
            zone_locks: (0..LOCK_ZONES).map(|_| Mutex::new(())).collect(),
        }
    }

    /// Builders reserve enough value bits for every internal ID, including
    /// zero. Check the partition's own node count before remapping its IDs.
    pub(crate) fn validate_taxonomy_size(&self, nodes: usize) -> io::Result<()> {
        if self.capacity == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "empty hash table capacity",
            ));
        }
        if nodes < 2 || nodes as u64 > self.value_mask + 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "incompatible taxonomy with {nodes} nodes and hash table with {} value bits",
                    self.value_bits
                ),
            ));
        }
        Ok(())
    }

    /// The file starts with four little-endian 64-bit fields (capacity,
    /// occupancy, key bits, and value bits), followed by packed cells.
    pub fn from_file(filename: &str, memory_mapping: bool) -> io::Result<Self> {
        let mut file = crate::mmap_file::open_shared(filename)?;
        let mut header = [0; HEADER_LEN];
        file.read_exact(&mut header)?;
        let read_field = |offset| {
            let bytes = header[offset..offset + 8].try_into().unwrap();
            usize::try_from(u64::from_le_bytes(bytes)).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "hash table header field is too large",
                )
            })
        };
        let (capacity, size, key_bits, value_bits) = (
            read_field(0)?,
            read_field(8)?,
            read_field(16)?,
            read_field(24)?,
        );
        let width = Self::cell_width(key_bits, value_bits)?;
        let expected_len = capacity
            .checked_mul(width)
            .and_then(|bytes| bytes.checked_add(HEADER_LEN))
            .filter(|&bytes| capacity != 0 && bytes <= isize::MAX as usize && size <= capacity)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid compact hash table capacity",
                )
            })?;
        if file.metadata()?.len() != expected_len as u64 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "capacity mismatch in hash table file",
            ));
        }

        let cells = if memory_mapping {
            let mapping = MMapFile::map_shared(file)?;
            if mapping.as_slice().len() != expected_len {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "capacity mismatch in hash table mapping",
                ));
            }
            Cells::Mapped(mapping)
        } else {
            let mut cells = Cells::try_new(capacity, width)?;
            read_table_cells(&file, cells.bytes_mut())?;
            cells
        };
        Ok(Self::with_cells(
            capacity, size, key_bits, value_bits, width, cells,
        ))
    }

    pub fn from_cstr(filename: &str, memory_mapping: bool) -> io::Result<Self> {
        Self::from_file(filename, memory_mapping)
    }

    #[inline]
    fn read_cell(&self, idx: usize) -> u64 {
        // Owned 40-bit cells need the same lock for readers and writers.
        let _lock = matches!(self.cells, Cells::Owned40(_))
            .then(|| self.zone_locks[idx % LOCK_ZONES].lock());
        self.read_cell_locked(idx)
    }

    #[inline]
    fn read_cell_locked(&self, idx: usize) -> u64 {
        match &self.cells {
            Cells::Owned32(cells) => u32::from_le(cells[idx].load(Ordering::Relaxed)) as u64,
            // The caller holds this cell's zone lock.
            Cells::Owned40(cells) => Self::decode_cell(unsafe { &*cells[idx].get() }),
            Cells::Mapped(mapping) => {
                let start = HEADER_LEN + idx * self.cell_width;
                Self::decode_cell(&mapping.as_slice()[start..start + self.cell_width])
            }
        }
    }

    #[inline]
    fn decode_cell(bytes: &[u8]) -> u64 {
        let low = u32::from_le_bytes(bytes[..4].try_into().unwrap()) as u64;
        low | (bytes.get(4).copied().unwrap_or(0) as u64) << 32
    }

    fn store_cell_locked(&self, idx: usize, compacted_key: HKey, value: HValue) {
        assert!(
            value as u64 <= self.value_mask,
            "value does not fit in hash cell"
        );
        let data = (compacted_key << self.value_bits) | value as u64;
        match &self.cells {
            Cells::Owned32(cells) => cells[idx].store((data as u32).to_le(), Ordering::Relaxed),
            // Both compare-and-set paths hold the cell's zone lock.
            Cells::Owned40(cells) => unsafe {
                (*cells[idx].get()).copy_from_slice(&data.to_le_bytes()[..5]);
            },
            Cells::Mapped(_) => unreachable!("mapped storage is read-only"),
        }
    }

    #[inline]
    fn cell_value(&self, cell: u64) -> HValue {
        (cell & self.value_mask) as HValue
    }

    /// Write a snapshot in the upstream Kraken 2 hash table format.
    pub fn write_table(&self, filename: &str) -> io::Result<()> {
        if self.capacity == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot write a zero-capacity database",
            ));
        }
        // Never truncate an inode that might back a live mapping. Publish
        // only after the entire snapshot has been written successfully.
        if crate::utilities::is_stdout_path(filename) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a regular hash table file",
            ));
        }
        let (path, existing) =
            crate::utilities::staged_destination(std::path::Path::new(filename))?;
        let parent = path.parent().unwrap_or_else(|| std::path::Path::new("."));
        let mut snapshot = crate::utilities::staged_output(parent, ".hash-", existing.is_none())?;
        if let Some(permissions) = existing {
            snapshot.as_file().set_permissions(permissions)?;
        }
        // Freeze writers so the header and cells describe the same table.
        let _locks: Vec<_> = self.zone_locks.iter().map(Mutex::lock).collect();
        let mut file = io::BufWriter::new(&mut snapshot);
        for field in [self.capacity, self.size(), self.key_bits, self.value_bits] {
            file.write_all(&(field as u64).to_le_bytes())?;
        }
        // All writes require a zone lock, and the locks above cover the table.
        file.write_all(unsafe { self.cells.bytes() })?;
        file.flush()?;
        drop(file);
        snapshot.persist(path).map_err(|error| error.error)?;
        Ok(())
    }

    /// Look up a value by key. Returns 0 if not found.
    /// Exact port of C++ `CompactHashTable::Get()`.
    ///
    /// The key is mixed with MurmurHash3 and then truncated; the high
    /// `key_bits` of the hash are compared against `hashed_key` stored in
    /// each probed cell. A value of `0` indicates an empty cell and
    /// terminates the probe. Cell `i+step (mod capacity)` is examined
    /// next using linear probing (`step = 1`); the probe also terminates
    /// after wrapping back to the starting index.
    pub fn get(&self, key: u64) -> HValue {
        let lookup = self.prepare_lookup(murmurhash3(key));
        self.probe(lookup)
    }

    #[inline]
    pub(crate) fn prepare_lookup(&self, hash: u64) -> Lookup {
        let index = if self.capacity == 0 {
            0
        } else {
            (hash % self.capacity as u64) as usize
        };
        Lookup {
            hash,
            index,
            value: 0,
        }
    }

    pub(crate) fn lookup_batch(&self, lookups: &mut [Lookup]) {
        if self.capacity == 0 {
            lookups.iter_mut().for_each(|lookup| lookup.value = 0);
            return;
        }
        if let [lookup] = lookups {
            lookup.value = self.probe(*lookup);
            return;
        }
        static PREFETCH_DISTANCE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        let distance = *PREFETCH_DISTANCE.get_or_init(|| {
            std::env::var("K2_PREFETCH_DIST")
                .ok()
                .and_then(|value| value.parse().ok())
                .unwrap_or(8)
        });
        if distance != 0 {
            for lookup in lookups.iter().take(distance) {
                self.prefetch(lookup.index);
            }
        }
        for i in 0..lookups.len() {
            if distance != 0 {
                if let Some(next) = lookups.get(i.saturating_add(distance)) {
                    self.prefetch(next.index);
                }
            }
            lookups[i].value = self.probe(lookups[i]);
        }
    }

    #[inline]
    fn prefetch(&self, index: usize) {
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        {
            // The index was computed modulo capacity, so each pointer is
            // inside its backing allocation throughout the hint.
            let pointer = match &self.cells {
                Cells::Owned32(cells) => cells[index].as_ptr().cast::<u8>().cast_const(),
                Cells::Owned40(cells) => cells[index].get().cast::<u8>().cast_const(),
                Cells::Mapped(mapping) => {
                    mapping.as_slice()[HEADER_LEN + index * self.cell_width..].as_ptr()
                }
            };
            #[cfg(target_arch = "x86_64")]
            unsafe {
                std::arch::x86_64::_mm_prefetch(pointer.cast(), std::arch::x86_64::_MM_HINT_T0);
            }
            #[cfg(target_arch = "aarch64")]
            unsafe {
                std::arch::asm!("prfm pldl1keep, [{pointer}]", pointer = in(reg) pointer,
                                options(readonly, nostack, preserves_flags));
            }
        }
        #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
        let _ = index;
    }

    #[inline]
    fn probe(&self, lookup: Lookup) -> HValue {
        if self.capacity == 0 {
            return 0;
        }
        let hc = lookup.hash;
        let compacted_key = hc >> (64 - self.key_bits);
        let mut idx = lookup.index;
        let first_idx = idx;

        loop {
            let cell = self.read_cell(idx);
            let value = self.cell_value(cell);
            if value == 0 {
                break; // empty cell
            }
            if cell >> self.value_bits == compacted_key {
                return value;
            }
            // Linear probing advances by exactly one. Wrap without
            // repeating an integer division on every collision.
            idx += 1;
            if idx == self.capacity {
                idx = 0;
            }
            if idx == first_idx {
                break; // exhausted table
            }
        }
        0
    }

    /// Find the index where a key would be stored. Returns Some(idx) if found.
    /// Exact port of C++ `CompactHashTable::FindIndex()`.
    pub fn find_index(&self, key: u64) -> Option<usize> {
        if self.capacity == 0 {
            return None;
        }
        let hc = murmurhash3(key);
        let compacted_key = hc >> (64 - self.key_bits);
        let mut idx = (hc % self.capacity as u64) as usize;
        let first_idx = idx;
        let mut step: usize = 0;

        loop {
            let cell = self.read_cell(idx);
            let value = self.cell_value(cell);
            if value == 0 {
                return None; // empty cell
            }
            if cell >> self.value_bits == compacted_key {
                return Some(idx);
            }
            if step == 0 {
                step = self.second_hash(hc);
            }
            idx = (idx + step) % self.capacity;
            if idx == first_idx {
                break;
            }
        }
        None
    }

    /// Compare-and-set: if the cell's value matches *old_value, update to new_value.
    /// Otherwise, set *old_value to the current cell value.
    /// Returns true if the set was successful.
    /// Exact port of C++ `CompactHashTable::CompareAndSet()`.
    ///
    /// Thread safety is provided by the 256 `parking_lot::Mutex` zone locks
    /// (C++ used `omp_lock_t zone_locks_[LOCK_ZONES]`); the lock for
    /// `idx % LOCK_ZONES` is held while reading and writing a cell. Refuses
    /// to write if the table is file-backed (mmap'd read-only) or if the
    /// caller-supplied `new_value` is zero (zero is the sentinel for empty
    /// cells). Use [Self::try_compare_and_set] for retry loops.
    pub fn compare_and_set(&self, key: u64, new_value: HValue, old_value: &mut HValue) -> bool {
        self.try_compare_and_set(key, new_value, old_value)
            .unwrap_or(false)
    }

    pub(crate) fn is_read_only(&self) -> bool {
        matches!(self.cells, Cells::Mapped(_))
    }

    /// Only a stale expected value returns Ok(false), with the observed
    /// value in old_value. Permanent failures must not be retried.
    pub fn try_compare_and_set(
        &self,
        key: u64,
        new_value: HValue,
        old_value: &mut HValue,
    ) -> io::Result<bool> {
        if self.is_read_only() {
            return Err(io::Error::new(
                io::ErrorKind::PermissionDenied,
                "mapped hash table is read-only",
            ));
        }
        if new_value == 0 || u64::from(new_value) > self.value_mask {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid hash table value",
            ));
        }
        if self.capacity == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "empty hash table",
            ));
        }

        let hc = murmurhash3(key);
        let compacted_key = hc >> (64 - self.key_bits);
        let mut idx = (hc % self.capacity as u64) as usize;
        let first_idx = idx;
        let mut step: usize = 0;
        let mut set_successful = false;

        loop {
            let zone = idx % LOCK_ZONES;
            let _lock = self.zone_locks[zone].lock();

            let cell = self.read_cell_locked(idx);
            let cell_value = self.cell_value(cell);
            if cell_value == 0 || cell >> self.value_bits == compacted_key {
                // Found our slot
                if *old_value == cell_value {
                    self.store_cell_locked(idx, compacted_key, new_value);
                    if *old_value == 0 {
                        self.size.fetch_add(1, Ordering::Relaxed);
                    }
                    set_successful = true;
                } else {
                    *old_value = cell_value;
                }
                drop(_lock);
                return Ok(set_successful);
            }

            drop(_lock);

            if step == 0 {
                step = self.second_hash(hc);
            }
            idx = (idx + step) % self.capacity;
            if idx == first_idx {
                return Err(io::Error::other(
                    "compact hash table capacity exceeded (occupancy 100%)",
                ));
            }
        }
    }

    /// Direct update of a slot returned by [Self::find_index]. Reject a
    /// mismatched compact key even if the expected taxon happens to match.
    /// New insertions must use the first available slot on the probe path.
    pub fn direct_compare_and_set(
        &self,
        idx: usize,
        key: u64,
        new_value: HValue,
        old_value: &mut HValue,
    ) -> bool {
        if matches!(self.cells, Cells::Mapped(_))
            || idx >= self.capacity
            || new_value == 0
            || u64::from(new_value) > self.value_mask
        {
            return false;
        }
        let hc = murmurhash3(key);
        let compacted_key = hc >> (64 - self.key_bits);

        {
            // Equal compact keys may occupy different probe chains. Validate
            // reachability on updates as well as insertions. Cells are never
            // deleted or rekeyed, so we can release each lock before the next.
            let mut probe = (hc % self.capacity as u64) as usize;
            while probe != idx {
                let cell = self.read_cell(probe);
                if self.cell_value(cell) == 0 || cell >> self.value_bits == compacted_key {
                    return false;
                }
                probe = (probe + self.second_hash(hc)) % self.capacity;
            }
        }
        let zone = idx % LOCK_ZONES;
        let _lock = self.zone_locks[zone].lock();

        let cell = self.read_cell_locked(idx);
        let cell_value = self.cell_value(cell);
        if cell_value != 0 && cell >> self.value_bits != compacted_key {
            return false;
        }
        if *old_value == cell_value {
            self.store_cell_locked(idx, compacted_key, new_value);
            if *old_value == 0 {
                self.size.fetch_add(1, Ordering::Relaxed);
            }
            true
        } else {
            *old_value = cell_value;
            false
        }
    }

    /// Histogram of stored values across all occupied cells.
    pub fn get_value_counts(&self) -> TaxonCounts {
        self.count_range(0..self.capacity)
    }

    fn count_range(&self, range: std::ops::Range<usize>) -> TaxonCounts {
        let mut counts = TaxonCounts::new();
        for i in range {
            let val = self.cell_value(self.read_cell(i)) as u64;
            if val != 0 {
                *counts.entry(val).or_insert(0) += 1;
            }
        }
        counts
    }

    /// As in RC2, count disjoint ranges locally before summing the integer
    /// counts. The number of private maps is bounded by the worker count.
    pub(crate) fn get_value_counts_with_threads(&self, threads: usize) -> io::Result<TaxonCounts> {
        use rayon::prelude::*;

        let workers = threads.min(self.capacity / MIN_CELLS_PER_COUNTER);
        if workers < 2 {
            return Ok(self.get_value_counts());
        }
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .map_err(io::Error::other)?;
        let chunk = self.capacity.div_ceil(workers);
        Ok(pool.install(|| {
            (0..self.capacity)
                .into_par_iter()
                .step_by(chunk)
                .map(|start| self.count_range(start..(start + chunk).min(self.capacity)))
                .reduce(TaxonCounts::new, |mut a, mut b| {
                    if a.len() < b.len() {
                        std::mem::swap(&mut a, &mut b);
                    }
                    for (id, count) in b {
                        *a.entry(id).or_default() += count;
                    }
                    a
                })
        }))
    }

    /// Compute the linear-probing step. Always returns 1 in the current
    /// build (matches `#ifdef LINEAR_PROBING` branch in the C++). The
    /// double-hashing alternative `(hc >> 8) | 1` is documented in the
    /// C++ source but disabled by default.
    #[inline]
    fn second_hash(&self, _first_hash: u64) -> usize {
        1
    }

    /// Number of cells in the table (fixed at construction time).
    pub fn capacity(&self) -> usize {
        self.capacity
    }

    /// Number of occupied cells. Tracked via an `AtomicUsize` so
    /// `compare_and_set` callers from multiple threads see consistent counts.
    pub fn size(&self) -> usize {
        self.size.load(Ordering::Relaxed)
    }

    /// Width of the truncated key (the hash prefix) packed into each cell.
    /// The key and value widths sum to the configured cell width.
    pub fn key_bits(&self) -> usize {
        self.key_bits
    }

    /// Width of the value packed into the low bits of each cell.
    /// The key and value widths sum to the configured cell width.
    pub fn value_bits(&self) -> usize {
        self.value_bits
    }

    /// Fraction of cells currently occupied (`size / capacity`). Above
    /// roughly 0.95 the linear-probing path lengths blow up and the table
    /// should be enlarged.
    pub fn occupancy(&self) -> f64 {
        if self.capacity == 0 {
            return 0.0;
        }
        self.size() as f64 / self.capacity as f64
    }

    /// No-op consume of the table. Provided for symmetry with the C++
    /// destructor; Rust drops the storage automatically.
    pub fn destroy(self) {}
}

// Mutable 40-bit cells use zone locks for every access. The 32-bit cells
// are atomic, and mapped cells are immutable.
unsafe impl Sync for CompactHashTable {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_probe_wraps_and_stops_after_a_full_cycle() {
        let keys: Vec<_> = (0..100)
            .filter(|&key| murmurhash3(key) % 3 == 2)
            .take(4)
            .collect();
        for width in [32, 40] {
            let table = CompactHashTable::new(3, width - 8, 8);
            for (i, &key) in keys[..3].iter().enumerate() {
                let value = (i + 1) as HValue;
                assert!(table.compare_and_set(key, value, &mut 0));
                assert_eq!(table.get(key), value);
            }
            assert_eq!(table.get(keys[3]), 0);
        }
    }

    #[test]
    fn parallel_counts_match_serial_across_uneven_ranges() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("hash.k2d");
        let path = path.to_str().unwrap();
        for width in [32, 40] {
            let table = CompactHashTable::new(3 * MIN_CELLS_PER_COUNTER + 1, width - 10, 10);
            for key in 0..1024 {
                assert!(table.compare_and_set(key, 1 + (key % 7) as HValue, &mut 0));
            }
            let expected = table.get_value_counts();
            assert_eq!(expected.values().sum::<u64>(), 1024);
            table.write_table(path).unwrap();
            for mapped in [false, true] {
                let loaded = CompactHashTable::from_file(path, mapped).unwrap();
                assert_eq!(loaded.get_value_counts_with_threads(3).unwrap(), expected);
            }
        }
    }

    #[test]
    fn direct_updates_cannot_replace_or_hide_keys() {
        for bits in [32, 40] {
            let table = CompactHashTable::new(13, bits - 4, 4);
            let first = (murmurhash3(42) % 13) as usize;
            let next = (first + 1) % 13;
            assert!(!table.direct_compare_and_set(next, 42, 3, &mut 0));
            assert!(table.direct_compare_and_set(first, 42, 3, &mut 0));
            assert!(!table.direct_compare_and_set(first, 43, 7, &mut 3));
            assert!(!table.direct_compare_and_set(next, 42, 7, &mut 0));
            assert_eq!(table.get(42), 3);
            assert_eq!(table.size(), 1);
            let collision = (43..)
                .find(|&key| murmurhash3(key) % 13 == first as u64)
                .unwrap();
            assert!(table.direct_compare_and_set(next, collision, 5, &mut 0));
            assert_eq!(table.get(collision), 5);
        }
    }

    #[test]
    fn direct_updates_check_probe_path_even_for_equal_compact_keys() {
        for bits in [32, 40] {
            let key_bits = bits - 31;
            let table = CompactHashTable::new(13, key_bits, 31);
            let first = murmurhash3(42);
            let other = (43..)
                .find(|&k| {
                    let hash = murmurhash3(k);
                    hash >> (64 - key_bits) == first >> (64 - key_bits) && hash % 13 != first % 13
                })
                .unwrap();
            assert!(table.compare_and_set(42, 3, &mut 0));
            assert!(table.compare_and_set(other, 3, &mut 0));
            let slot = table.find_index(42).unwrap();
            assert!(!table.direct_compare_and_set(slot, other, 7, &mut 3));
            assert_eq!(table.get(42), 3);
            assert_eq!(table.get(other), 3);
        }
    }

    #[test]
    fn direct_updates_reject_invalid_slots_and_values() {
        for bits in [32, 40] {
            let table = CompactHashTable::new(1, bits - 4, 4);
            assert!(!table.direct_compare_and_set(1, 42, 1, &mut 0));
            assert!(!table.direct_compare_and_set(0, 42, 16, &mut 0));
            assert_eq!(table.size(), 0);
        }
    }

    #[test]
    fn empty_and_oversized_tables() {
        for key_bits in [22, 30] {
            let empty = CompactHashTable::try_new(0, key_bits, 10).unwrap();
            assert_eq!(empty.find_index(42), None);
            assert_eq!(empty.get(42), 0);
            assert_eq!(empty.occupancy(), 0.0);
            let error = CompactHashTable::try_new(usize::MAX, key_bits, 10)
                .err()
                .unwrap();
            assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        }
    }

    #[test]
    fn zero_capacity_is_not_a_usable_database() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("hash.k2d");
        let path = path.to_str().unwrap();
        let header = [0u64, 0, 28, 4].map(u64::to_le_bytes).concat();
        std::fs::write(path, &header).unwrap();
        for mapped in [false, true] {
            let error = CompactHashTable::from_file(path, mapped).err().unwrap();
            assert_eq!(error.kind(), io::ErrorKind::InvalidData);
        }
        std::fs::write(path, b"previous").unwrap();
        assert!(CompactHashTable::new(0, 28, 4).write_table(path).is_err());
        assert_eq!(std::fs::read(path).unwrap(), b"previous");
    }

    #[cfg(unix)]
    #[test]
    fn snapshot_follows_link_to_new_file() {
        let dir = tempfile::tempdir().unwrap();
        let link = dir.path().join("hash.k2d");
        std::os::unix::fs::symlink("target", &link).unwrap();
        let table = CompactHashTable::new(13, 28, 4);
        assert!(table.compare_and_set(42, 5, &mut 0));
        table.write_table(link.to_str().unwrap()).unwrap();
        assert!(link.is_symlink());
        let target = dir.path().join("target");
        let loaded = CompactHashTable::from_file(target.to_str().unwrap(), true).unwrap();
        assert_eq!(loaded.get(42), 5);
    }

    #[test]
    fn mapped_snapshot_survives_atomic_replacements() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("hash.k2d");
        let path = path.to_str().unwrap();
        for bits in [32, 40] {
            let table = CompactHashTable::new(13, bits - 4, 4);
            assert!(table.compare_and_set(42, 5, &mut 0));
            table.write_table(path).unwrap();
            let mapped = CompactHashTable::from_file(path, true).unwrap();
            let err = crate::build_db::set_minimizer_lca(
                &mapped,
                42,
                3,
                &crate::taxonomy::Taxonomy::new(),
            )
            .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
            mapped.write_table(path).unwrap();
            assert_eq!(mapped.get(42), 5);
            assert!(table.compare_and_set(42, 7, &mut 5));
            table.write_table(path).unwrap();
            assert_eq!(mapped.get(42), 5);
            assert_eq!(CompactHashTable::from_file(path, true).unwrap().get(42), 7);
            assert_eq!(CompactHashTable::from_file(path, false).unwrap().get(42), 7);
        }
    }

    #[test]
    fn permanent_insertion_errors_are_not_retried() {
        let table = CompactHashTable::new(1, 28, 4);
        let mut old = 0;
        assert!(table.try_compare_and_set(42, 0, &mut old).is_err());
        assert!(table.try_compare_and_set(42, 16, &mut old).is_err());
        assert!(table.try_compare_and_set(42, 5, &mut old).unwrap());
        assert!(!table.try_compare_and_set(42, 7, &mut old).unwrap());
        assert_eq!(old, 5);
        assert!(table.try_compare_and_set(43, 7, &mut old).is_err());
    }

    #[test]
    fn test_40_bit_table_disk_layout_and_readers() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("hash.k2d");
        let path = path.to_str().unwrap();
        let table = CompactHashTable::new(13, 37, 3);
        let key = (1..).find(|&key| murmurhash3(key) >> 59 != 0).unwrap();
        let mut old = 0;
        assert!(table.compare_and_set(key, 5, &mut old));
        table.write_table(path).unwrap();

        let data = std::fs::read(path).unwrap();
        assert_eq!(data.len(), 32 + 13 * 5);
        let hash = murmurhash3(key);
        let offset = 32 + (hash % 13) as usize * 5;
        let expected = ((hash >> 27) << 3) | 5;
        assert_eq!(&data[offset..offset + 5], &expected.to_le_bytes()[..5]);

        for mapped in [false, true] {
            let loaded = CompactHashTable::from_file(path, mapped).unwrap();
            assert_eq!(loaded.get(key), 5);
            assert_eq!(loaded.find_index(key), Some((hash % 13) as usize));
            assert_eq!(loaded.get_value_counts().get(&5), Some(&1));
        }
    }

    #[test]
    fn test_compact_hash_basic_operations() {
        let cht = CompactHashTable::new(1000, 22, 10);

        assert_eq!(cht.capacity(), 1000);
        assert_eq!(cht.size(), 0);
        assert_eq!(cht.key_bits(), 22);
        assert_eq!(cht.value_bits(), 10);

        // Insert via compare_and_set
        let mut old_val: u32 = 0;
        assert!(cht.compare_and_set(42, 5, &mut old_val));
        assert_eq!(cht.size(), 1);
        assert_eq!(cht.get(42), 5);

        // Update via compare_and_set
        old_val = 5;
        assert!(cht.compare_and_set(42, 7, &mut old_val));
        assert_eq!(cht.get(42), 7);

        // Failed compare_and_set (wrong old value)
        old_val = 99;
        assert!(!cht.compare_and_set(42, 10, &mut old_val));
        assert_eq!(old_val, 7); // old_value updated to current value
    }

    #[test]
    fn test_compact_hash_write_read_roundtrip() {
        let cht = CompactHashTable::new(100, 22, 10);

        // Insert some values
        let keys = [10u64, 20, 30, 42, 100, 200, 500];
        let vals = [1u32, 2, 3, 4, 5, 6, 7];
        for (&k, &v) in keys.iter().zip(vals.iter()) {
            let mut old = 0u32;
            cht.compare_and_set(k, v, &mut old);
        }

        let tmp_dir = tempfile::tempdir().unwrap();
        let filepath = tmp_dir.path().join("test_hash.k2d");

        // Write
        cht.write_table(filepath.to_str().unwrap()).unwrap();

        // Read back
        let cht2 = CompactHashTable::from_file(filepath.to_str().unwrap(), false).unwrap();

        assert_eq!(cht2.capacity(), cht.capacity());
        assert_eq!(cht2.size(), cht.size());
        assert_eq!(cht2.key_bits(), cht.key_bits());
        assert_eq!(cht2.value_bits(), cht.value_bits());

        // Verify all values
        for (&k, &v) in keys.iter().zip(vals.iter()) {
            assert_eq!(cht2.get(k), v, "Value mismatch for key {}", k);
        }
    }

    #[test]
    fn test_compact_hash_load_reference() {
        // Load the C++-generated reference hash table and verify it works
        let ref_path = format!("{}/tests/reference/hash.k2d", env!("CARGO_MANIFEST_DIR"));
        if !std::path::Path::new(&ref_path).exists() {
            eprintln!("Skipping: reference data not available");
            return;
        }
        let cht = CompactHashTable::from_file(&ref_path, false).unwrap();
        assert_eq!(cht.capacity(), 92526);
        assert!(cht.size() > 0);
        assert_eq!(cht.key_bits() + cht.value_bits(), 32);

        // Verify write+read roundtrip produces identical binary
        let tmp_dir = tempfile::tempdir().unwrap();
        let out_path = tmp_dir.path().join("roundtrip.k2d");
        cht.write_table(out_path.to_str().unwrap()).unwrap();
        let ref_bytes = std::fs::read(&ref_path).unwrap();
        let out_bytes = std::fs::read(&out_path).unwrap();
        assert_eq!(
            ref_bytes, out_bytes,
            "Write roundtrip of reference hash table differs"
        );
    }
}

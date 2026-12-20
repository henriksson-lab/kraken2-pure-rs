use memmap2::{Mmap, MmapMut};
use std::fs::{File, OpenOptions};
use std::io;

/// Hold the same shared lock across header validation and data reads,
/// regardless of whether the caller subsequently maps the file.
pub(crate) fn open_shared(filename: &str) -> io::Result<File> {
    let file = File::open(filename)?;
    file.try_lock_shared()?;
    Ok(file)
}

#[cfg(unix)]
pub(crate) fn file_id(file: &File) -> io::Result<(u64, u64)> {
    use std::os::unix::fs::MetadataExt;
    let metadata = file.metadata()?;
    Ok((metadata.dev(), metadata.ino()))
}

#[cfg(windows)]
pub(crate) fn file_id(file: &File) -> io::Result<(u64, [u8; 16])> {
    use std::os::windows::io::AsRawHandle;
    use windows_sys::Win32::Storage::FileSystem::{
        FileIdInfo, GetFileInformationByHandleEx, FILE_ID_INFO,
    };
    let mut info = FILE_ID_INFO::default();
    // The handle remains open and the output buffer matches FileIdInfo.
    let ok = unsafe {
        GetFileInformationByHandleEx(
            file.as_raw_handle(),
            FileIdInfo,
            std::ptr::from_mut(&mut info).cast(),
            std::mem::size_of::<FILE_ID_INFO>() as u32,
        )
    };
    if ok == 0 {
        return Err(io::Error::last_os_error());
    }
    Ok((info.VolumeSerialNumber, info.FileId.Identifier))
}

/// Memory-mapped file wrapper using memmap2.
/// Replaces the C++ MMapFile class.
///
/// These constructors use cooperative file locks to prevent a
/// writable mapping from overlapping another mapping of the same inode.
/// External writers must still avoid modifying a live mapping in place.
#[derive(Default)]
pub struct MMapFile(Mapping);

// Keep the mapping and its locked file together. Exposing either field would
// allow safe callers to detach the mapping from its lock with mem::replace.
#[derive(Default)]
enum Mapping {
    ReadOnly {
        mmap: Mmap,
        _file: File,
    },
    ReadWrite {
        mmap: MmapMut,
        _file: File,
    },
    #[default]
    Empty,
}

impl MMapFile {
    /// Create an empty (invalid) MMapFile.
    pub fn new() -> Self {
        Self::default()
    }

    /// Open a file for read-only memory mapping.
    pub fn open_read_only(filename: &str) -> io::Result<Self> {
        Self::map_shared(open_shared(filename)?)
    }

    /// Keep a validated file handle from open_shared across path replacements.
    pub(crate) fn map_shared(file: File) -> io::Result<Self> {
        // The backing file must remain immutable for the mapping's lifetime.
        // Our snapshot writer replaces the directory entry atomically.
        let mmap = unsafe { Mmap::map(&file)? };
        Ok(Self(Mapping::ReadOnly { mmap, _file: file }))
    }

    /// Open or create a file for read-write memory mapping.
    pub fn open_read_write(filename: &str, size: Option<u64>) -> io::Result<Self> {
        let mut mapping = Self::default();
        mapping.open_file(filename, false, size)?;
        Ok(mapping)
    }

    /// The caller holds the exclusive file lock before any resize.
    fn map_exclusive(file: &File, size: Option<u64>) -> io::Result<MmapMut> {
        let old_len = file.metadata()?.len();
        if let Some(sz) = size {
            file.set_len(sz)?;
        }

        // The exclusive lock is held until the mapping has been dropped.
        let mmap = match unsafe { MmapMut::map_mut(file) } {
            Ok(mmap) => mmap,
            Err(error) => {
                // Undo an extension if the OS could not allocate the view.
                // Shrinking a file is destructive and cannot be undone here.
                if size.is_some_and(|sz| sz > old_len) {
                    file.set_len(old_len)?;
                }
                return Err(error);
            }
        };
        Ok(mmap)
    }

    /// Open (or create) `filename` and replace this instance's mapping with
    /// the new one. Convenience wrapper around the constructors above that
    /// mirrors the C++ `MMapFile::OpenFile` signature.
    pub fn open_file(
        &mut self,
        filename: &str,
        read_only: bool,
        create_size: Option<u64>,
    ) -> io::Result<()> {
        // memmap2 represents the mapping as a Rust slice. Reject impossible
        // lengths before creating a file, dropping a mapping or resizing it.
        if !read_only && create_size.is_some_and(|size| size > isize::MAX as u64) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "memory map length exceeds the host slice limit",
            ));
        }
        // Surface writeback failures before opening or resizing any file.
        self.sync_file()?;
        let file = OpenOptions::new()
            .read(true)
            .write(!read_only)
            .create(!read_only && create_size.is_some())
            .open(filename)?;
        let same_file = match &self.0 {
            #[cfg(any(unix, windows))]
            Mapping::ReadOnly { _file, .. } | Mapping::ReadWrite { _file, .. } => {
                file_id(_file)? == file_id(&file)?
            }
            #[cfg(not(any(unix, windows)))]
            Mapping::ReadOnly { .. } | Mapping::ReadWrite { .. } => false,
            Mapping::Empty => false,
        };
        let upgrading = same_file && matches!(self.0, Mapping::ReadOnly { .. });
        if same_file {
            if upgrading && read_only {
                return Ok(());
            }
            if !upgrading && !read_only {
                let Some(size) = create_size.filter(|&size| size != self.filesize() as u64) else {
                    return Ok(());
                };
                return self.resize_locked(size, Self::map_exclusive);
            }
            // Drop the mapping and its lock before changing mode.
            *self = Self::default();
        }
        if read_only {
            file.try_lock_shared()?;
        } else if let Err(error) = file.try_lock() {
            // A competing reader can prevent an upgrade. Reacquire
            // shared access on this file before restoring our mapping.
            if upgrading {
                file.try_lock_shared()?;
                *self = Self::map_shared(file)?;
            }
            return Err(error.into());
        }
        *self = if read_only {
            Self::map_shared(file)?
        } else {
            let mmap = match Self::map_exclusive(&file, create_size) {
                Ok(view) => view,
                Err(error) => {
                    if upgrading {
                        file.unlock()?;
                        file.try_lock_shared()?;
                        *self = Self::map_shared(file)?;
                    }
                    return Err(error);
                }
            };
            Self(Mapping::ReadWrite { mmap, _file: file })
        };
        Ok(())
    }

    // Unmap before resizing but retain the original locked handle.
    // Reopening the lock would let another writer in.
    fn resize_locked(
        &mut self,
        size: u64,
        remap: impl FnOnce(&File, Option<u64>) -> io::Result<MmapMut>,
    ) -> io::Result<()> {
        let Mapping::ReadWrite { mmap, _file } = std::mem::take(&mut self.0) else {
            unreachable!();
        };
        drop(mmap);
        let (mmap, result) = match remap(&_file, Some(size)) {
            Ok(view) => (view, Ok(())),
            Err(error) => (Self::map_exclusive(&_file, None)?, Err(error)),
        };
        self.0 = Mapping::ReadWrite { mmap, _file };
        result
    }

    /// Get a read-only pointer to the mapped data.
    pub fn as_slice(&self) -> &[u8] {
        match &self.0 {
            Mapping::ReadOnly { mmap, .. } => &mmap[..],
            Mapping::ReadWrite { mmap, .. } => &mmap[..],
            Mapping::Empty => &[],
        }
    }

    /// Get a mutable pointer to the mapped data (read-write mode only).
    pub fn as_mut_slice(&mut self) -> Option<&mut [u8]> {
        match &mut self.0 {
            Mapping::ReadWrite { mmap, .. } => Some(&mut mmap[..]),
            _ => None,
        }
    }

    /// Raw pointer to the mapped region, matching the C++ `MMapFile::fptr()`
    /// API. Returns null when the mapping is empty. Prefer [`as_slice`]
    /// (`Self::as_slice`) in Rust code; this is kept for byte-level callers.
    pub fn fptr(&self) -> *const u8 {
        let bytes = self.as_slice();
        if bytes.is_empty() {
            std::ptr::null()
        } else {
            bytes.as_ptr()
        }
    }

    /// Get the file size.
    pub fn filesize(&self) -> usize {
        match &self.0 {
            Mapping::ReadOnly { mmap, .. } => mmap.len(),
            Mapping::ReadWrite { mmap, .. } => mmap.len(),
            Mapping::Empty => 0,
        }
    }

    /// Prefetch a read-only mapping. Return any OS error from the hint.
    pub fn load_file(&self) -> io::Result<()> {
        if let Mapping::ReadOnly { mmap, .. } = &self.0 {
            #[cfg(unix)]
            mmap.advise(memmap2::Advice::WillNeed)?;
            #[cfg(not(unix))]
            for byte in mmap.iter().step_by(4096) {
                std::hint::black_box(*byte);
            }
        }
        Ok(())
    }

    /// Sync changes to disk (read-write mode only).
    pub fn sync(&self) -> io::Result<()> {
        match &self.0 {
            Mapping::ReadWrite { mmap, .. } => mmap.flush(),
            _ => Ok(()),
        }
    }

    /// Alias for [`sync`](`Self::sync`) using the C++ method name.
    pub fn sync_file(&self) -> io::Result<()> {
        self.sync()
    }

    /// Sync any pending writes to disk and drop the mapping (mirrors the
    /// C++ `CloseFile()` method). Subsequent calls become no-ops.
    pub fn close_file(&mut self) -> io::Result<()> {
        if matches!(self.0, Mapping::Empty) {
            return Ok(());
        }
        self.sync_file()?;
        *self = Self::default();
        Ok(())
    }

    /// Check if this is a valid (opened) mapping.
    pub fn is_valid(&self) -> bool {
        !matches!(self.0, Mapping::Empty)
    }
}

impl Drop for MMapFile {
    /// Flush pending changes on drop (best effort; errors are swallowed —
    /// matches the C++ destructor which calls `SyncFile()` unconditionally).
    fn drop(&mut self) {
        let _ = self.sync_file();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use tempfile::NamedTempFile;

    #[test]
    fn impossible_resize_leaves_current_mapping_intact() {
        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap();
        let mut map = MMapFile::open_read_write(path, Some(3)).unwrap();
        map.as_mut_slice().unwrap().copy_from_slice(b"abc");
        let error = map.open_file(path, false, Some(u64::MAX)).unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::InvalidInput);
        assert_eq!(map.as_slice(), b"abc");
        assert_eq!(tmp.as_file().metadata().unwrap().len(), 3);
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn failed_resize_retains_lock_and_restores_view() {
        let temp = NamedTempFile::new().unwrap();
        let path = temp.path().to_str().unwrap();
        std::fs::write(path, b"abc").unwrap();
        let mut writer = MMapFile::open_read_write(path, None).unwrap();
        let error = writer
            .resize_locked(4, |_, _| {
                assert!(MMapFile::open_read_only(path).is_err());
                Err(io::ErrorKind::PermissionDenied.into())
            })
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::PermissionDenied);
        assert_eq!(writer.as_slice(), b"abc");
        assert!(MMapFile::open_read_write(path, None).is_err());
        writer.open_file(path, false, Some(4)).unwrap();
        assert_eq!(writer.as_slice(), b"abc\0");
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn empty_mappings_have_no_data_pointer() {
        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap();
        let mut map = MMapFile::open_read_only(path).unwrap();
        assert!(map.fptr().is_null());
        map.open_file(path, false, Some(0)).unwrap();
        assert!(map.fptr().is_null());
        map.close_file().unwrap();
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn conflicting_mappings_are_rejected_before_resize() {
        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap();
        std::fs::write(path, b"abc").unwrap();
        let mut first = MMapFile::open_read_only(path).unwrap();
        let second = MMapFile::open_read_only(path).unwrap();
        assert!(crate::utilities::create_output(path).is_err());
        assert_eq!(first.as_slice(), b"abc");
        assert!(MMapFile::open_read_write(path, Some(0)).is_err());
        assert!(first.open_file(path, false, Some(0)).is_err());
        assert_eq!(first.as_slice(), b"abc");
        assert_eq!(tmp.as_file().metadata().unwrap().len(), 3);
        drop((first, second));
        let mut writer = MMapFile::open_read_write(path, None).unwrap();
        assert!(MMapFile::open_read_only(path).is_err());
        assert!(MMapFile::open_read_write(path, None).is_err());
        writer.open_file(path, false, Some(4)).unwrap();
        assert_eq!(writer.filesize(), 4);
    }

    #[cfg(any(unix, windows))]
    #[test]
    fn buffered_and_mapped_loaders_respect_writers() {
        let temp = NamedTempFile::new().unwrap();
        let path = temp.path().to_str().unwrap();
        for (bytes, hash) in [
            (
                include_bytes!("../tests/reference/taxo.k2d").as_slice(),
                false,
            ),
            (
                include_bytes!("../tests/reference/hash.k2d").as_slice(),
                true,
            ),
        ] {
            std::fs::write(path, bytes).unwrap();
            let _writer = MMapFile::open_read_write(path, None).unwrap();
            for mapped in [false, true] {
                if hash {
                    assert!(
                        crate::compact_hash::CompactHashTable::from_file(path, mapped).is_err()
                    );
                } else {
                    assert!(crate::taxonomy::Taxonomy::from_file(path, mapped).is_err());
                }
            }
        }
    }

    #[test]
    fn replacing_mapping_flushes_and_failed_open_retains_previous_mapping() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("data");
        let path = path.to_str().unwrap();
        let mut map = MMapFile::open_read_write(path, Some(3)).unwrap();
        map.as_mut_slice().unwrap().copy_from_slice(b"abc");
        let missing = dir.path().join("missing");
        assert!(map
            .open_file(missing.to_str().unwrap(), true, None)
            .is_err());
        assert_eq!(map.as_slice(), b"abc");
        map.open_file(path, true, None).unwrap();
        assert_eq!(map.as_slice(), b"abc");
        assert!(map.as_mut_slice().is_none());
    }

    #[test]
    fn test_open_file_read_only_and_close_file() {
        let tmp = NamedTempFile::new().unwrap();
        std::fs::write(tmp.path(), b"abc").unwrap();

        let mut mmap = MMapFile::new();
        mmap.open_file(tmp.path().to_str().unwrap(), true, None)
            .unwrap();
        assert!(mmap.is_valid());
        assert_eq!(mmap.filesize(), 3);
        mmap.load_file().unwrap();
        assert!(!mmap.fptr().is_null());

        mmap.close_file().unwrap();
        assert!(!mmap.is_valid());
        assert_eq!(mmap.filesize(), 0);
    }

    #[test]
    fn test_open_file_read_write_and_sync_file() {
        let tmp = NamedTempFile::new().unwrap();
        let path = tmp.path().to_str().unwrap().to_string();

        let mut mmap = MMapFile::new();
        mmap.open_file(&path, false, Some(4)).unwrap();
        if let Some(buf) = mmap.as_mut_slice() {
            buf.copy_from_slice(b"rust");
        }
        mmap.sync_file().unwrap();
        mmap.close_file().unwrap();

        assert_eq!(std::fs::read(path).unwrap(), b"rust");
    }
}

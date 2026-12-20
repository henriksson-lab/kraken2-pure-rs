use std::{fs, io, path::Path};

/// Expand a spaced seed mask by a given bit expansion factor.
/// Each bit in the original mask is expanded to `factor` bits.
/// E.g., 010110 expanded by factor 2 becomes 001100111100.
///
/// Exact port of C++ `ExpandSpacedSeedMask()` from `utilities.cc`.
pub fn expand_spaced_seed_mask(mask: &mut u64, bit_expansion_factor: i32) {
    let mut new_mask: u64 = 0;
    let bits: u64 = (1u64 << bit_expansion_factor) - 1;

    for i in (0..64 / bit_expansion_factor).rev() {
        new_mask <<= bit_expansion_factor;
        if (*mask >> i) & 1 != 0 {
            new_mask |= bits;
        }
    }
    *mask = new_mask;
}

/// Split a string by a delimiter, up to max_fields pieces.
/// Exact port of C++ `SplitString()` from `utilities.cc`.
pub fn split_string(s: &str, delim: &str, max_fields: usize) -> Vec<String> {
    let mut output = Vec::new();
    let mut pos1 = 0;
    let mut field_ct = 0;

    while field_ct < max_fields {
        field_ct += 1;
        if let Some(pos2) = s[pos1..].find(delim) {
            output.push(s[pos1..pos1 + pos2].to_string());
            pos1 += pos2 + delim.len();
        } else {
            output.push(s[pos1..].to_string());
            break;
        }
    }
    output
}

// Resolve a missing final component, including links whose target will be
// created by a subsequent output open. canonicalize catches symlink cycles.
pub(crate) fn destination_path(mut path: std::path::PathBuf) -> io::Result<std::path::PathBuf> {
    loop {
        match path.canonicalize() {
            Ok(existing) => return Ok(existing),
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
        let parent = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        if path.is_symlink() {
            path = parent.join(path.read_link()?);
            continue;
        }
        // Preserve directory-only suffixes on missing paths. Rejoining
        // file_name() would turn "missing/" or "missing/." into "missing".
        if !has_file_suffix(&path) {
            return Ok(path);
        }
        return Ok(match (parent.canonicalize(), path.file_name()) {
            (Ok(dir), Some(file)) => dir.join(file),
            _ => path,
        });
    }
}

#[cfg(any(unix, windows))]
pub(crate) fn stdin_file() -> io::Result<fs::File> {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        Ok(io::stdin().as_fd().try_clone_to_owned()?.into())
    }
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        Ok(io::stdin().as_handle().try_clone_to_owned()?.into())
    }
}

/// A `File` writing to a duplicate of the process's stdout (fd 1 / the
/// stdout handle). Duplicating, rather than opening `/dev/stdout`, keeps
/// `>>` redirects from being truncated.
pub(crate) fn stdout_as_file() -> io::Result<fs::File> {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        Ok(fs::File::from(io::stdout().as_fd().try_clone_to_owned()?))
    }
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        Ok(fs::File::from(
            io::stdout().as_handle().try_clone_to_owned()?,
        ))
    }
}

/// Private sentinel for `classify_with_index_data`'s `kraken_output`:
/// write per-read output to stdout (C++ default when `-O` is not given).
pub(crate) const KRAKEN_OUTPUT_STDOUT: &str = "\0<stdout>";

pub(crate) fn is_stdout_path(path: &str) -> bool {
    if path == KRAKEN_OUTPUT_STDOUT {
        return true;
    }
    // Stop before resolving the descriptor itself. Following it to the
    // redirected file would lose the distinction between a path and fd 1.
    let mut current = Path::new(path).to_owned();
    for _ in 0..40 {
        if ["/dev/stdout", "/dev/fd/1", "/proc/self/fd/1"]
            .iter()
            .any(|name| current == Path::new(name))
        {
            return true;
        }
        #[cfg(target_os = "linux")]
        if current.file_name().is_some_and(|name| name == "1")
            && current
                .parent()
                .and_then(|p| p.canonicalize().ok())
                .is_some_and(|p| {
                    let process = Path::new("/proc").join(std::process::id().to_string());
                    p == process.join("fd")
                        || (p.ends_with("fd")
                            && p.parent()
                                .and_then(Path::parent)
                                .is_some_and(|dir| dir == process.join("task")))
                })
        {
            return true;
        }
        let Ok(target) = current.read_link() else {
            break;
        };
        current.pop();
        current.push(target);
    }
    false
}

// Include pipes so redirected stdin/stdout and hard-linked FIFOs cannot
// feed a command's output back into its own input. Terminals may be shared.
fn track_path_identity(metadata: &fs::Metadata) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileTypeExt;
        if metadata.file_type().is_fifo() {
            return true;
        }
    }
    metadata.is_file()
}

#[cfg(unix)]
fn track_stream_identity(file: &fs::File) -> io::Result<bool> {
    Ok(track_path_identity(&file.metadata()?))
}

#[cfg(windows)]
fn track_stream_identity(file: &fs::File) -> io::Result<bool> {
    use std::os::windows::io::AsRawHandle;
    use windows_sys::Win32::Storage::FileSystem::{GetFileType, FILE_TYPE_DISK, FILE_TYPE_UNKNOWN};
    // The borrowed file keeps the handle valid throughout this call.
    let kind = unsafe { GetFileType(file.as_raw_handle()) };
    if kind == FILE_TYPE_UNKNOWN {
        let error = io::Error::last_os_error();
        if error.raw_os_error() != Some(0) {
            return Err(error);
        }
    }
    Ok(kind == FILE_TYPE_DISK)
}

pub(crate) fn check_output_paths(inputs: &[String], outputs: &[&str]) -> io::Result<()> {
    if outputs.is_empty() {
        return Ok(());
    }
    let mut seen = std::collections::HashSet::new();
    #[cfg(any(unix, windows))]
    let mut inodes = std::collections::HashSet::new();
    for (path, output) in inputs
        .iter()
        .map(|p| (p.as_str(), false))
        .chain(outputs.iter().map(|&p| (p, true)))
    {
        let conflict = || {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("conflicting output path: {path}"),
            )
        };
        // Also compare destinations that do not exist yet, e.g. a report
        // and a per-read output under two names for the same directory.
        #[cfg(any(unix, windows))]
        if !output && path == "-" {
            let stdin = stdin_file()?;
            if track_stream_identity(&stdin)? {
                inodes.insert(crate::mmap_file::file_id(&stdin)?);
            }
        }
        if is_stdout_path(path) {
            if !seen.insert(std::path::PathBuf::from(KRAKEN_OUTPUT_STDOUT)) && output {
                return Err(conflict());
            }
            let stdout = stdout_as_file()?;
            if track_stream_identity(&stdout)?
                && !inodes.insert(crate::mmap_file::file_id(&stdout)?)
                && output
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "stdout conflicts with another file",
                ));
            }
            continue;
        }
        let normalized = destination_path(path.into())?;
        if !seen.insert(normalized) && output {
            return Err(conflict());
        }
        #[cfg(any(unix, windows))]
        {
            match std::fs::metadata(path) {
                Ok(metadata) if track_path_identity(&metadata) => {
                    #[cfg(unix)]
                    let id = {
                        use std::os::unix::fs::MetadataExt;
                        (metadata.dev(), metadata.ino())
                    };
                    #[cfg(windows)]
                    let id = {
                        use std::os::windows::fs::OpenOptionsExt;
                        let file = fs::File::options().read(true).access_mode(0).open(path)?;
                        crate::mmap_file::file_id(&file)?
                    };
                    if !inodes.insert(id) && output {
                        return Err(conflict());
                    }
                }
                Ok(_) => {}
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => return Err(error),
            }
        }
    }
    Ok(())
}

fn has_file_suffix(path: &Path) -> bool {
    path.file_name().is_some_and(|name| {
        path.as_os_str()
            .as_encoded_bytes()
            .ends_with(name.as_encoded_bytes())
    })
}

// A rename only needs permission on the directory. Require the same write
// access as a direct output open, without truncating the existing file.
pub(crate) fn staged_destination(
    path: &Path,
) -> io::Result<(std::path::PathBuf, Option<fs::Permissions>)> {
    let path = destination_path(path.to_owned())?;
    if !has_file_suffix(&path) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected a file name",
        ));
    }
    let perms = match path.metadata() {
        Ok(meta) if meta.is_file() => {
            fs::File::options().write(true).open(&path)?;
            Some(meta.permissions())
        }
        Ok(_) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected a regular output file",
            ))
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => None,
        Err(e) => return Err(e),
    };
    Ok((path, perms))
}

pub(crate) fn staged_output(
    parent: &Path,
    prefix: &str,
    new_file: bool,
) -> io::Result<tempfile::NamedTempFile> {
    let mut builder = tempfile::Builder::new();
    builder.prefix(prefix);
    #[cfg(unix)]
    if new_file {
        use std::os::unix::fs::PermissionsExt;
        builder.permissions(fs::Permissions::from_mode(0o666));
    }
    #[cfg(not(unix))]
    let _ = new_file;
    builder.tempfile_in(parent)
}

/// Publish a converted regular file only after the input and output both
/// finish successfully. Preserve existing links by replacing their target.
pub(crate) fn write_converted_file(
    name: &str,
    write: impl FnOnce(&mut dyn io::Write) -> io::Result<()>,
) -> io::Result<()> {
    use io::Write;
    if is_stdout_path(name) {
        let mut stdout = io::stdout().lock();
        write(&mut stdout)?;
        return stdout.flush();
    }
    if fs::metadata(name).is_ok_and(|meta| !meta.is_file()) {
        let mut stream = io::BufWriter::new(create_output(name)?);
        write(&mut stream)?;
        return stream.flush();
    }
    let (path, permissions) = staged_destination(Path::new(name))?;
    let mut temporary = staged_output(
        path.parent().unwrap_or(Path::new(".")),
        ".kraken-convert-",
        permissions.is_none(),
    )?;
    {
        let mut output = io::BufWriter::new(&mut temporary);
        write(&mut output)?;
        output.flush()?;
    }
    if let Some(perms) = permissions {
        temporary.as_file().set_permissions(perms)?;
    }
    temporary.persist(path).map_err(|e| e.error)?;
    Ok(())
}

/// Obtain the same exclusive lock as writable mappings before truncation.
/// FIFOs and devices support streaming writes without resizing.
pub(crate) fn create_output(path: impl AsRef<Path>) -> io::Result<fs::File> {
    open_output(path)?.start()
}

pub(crate) struct OpenOutput {
    file: fs::File,
    truncate: bool,
}

impl OpenOutput {
    pub(crate) fn start(self) -> io::Result<fs::File> {
        if self.truncate {
            self.file.set_len(0)?;
        }
        Ok(self.file)
    }
}

/// Keep the decision to truncate with the opened handle. A duplicated
/// stdout may itself refer to a regular file opened for append.
pub(crate) fn open_output(path: impl AsRef<Path>) -> io::Result<OpenOutput> {
    if path.as_ref().to_str().is_some_and(is_stdout_path) {
        return Ok(OpenOutput {
            file: stdout_as_file()?,
            truncate: false,
        });
    }
    let file = fs::File::options()
        .write(true)
        .create(true)
        .truncate(false)
        .open(path)?;
    let truncate = file.metadata()?.is_file();
    if truncate {
        file.try_lock()?;
    }
    Ok(OpenOutput { file, truncate })
}

/// Serialize prepared database builds, download publication, and cleanup.
pub(crate) fn lock_database(db: &Path) -> io::Result<fs::File> {
    let lock = fs::OpenOptions::new()
        .create(true)
        .truncate(false)
        .write(true)
        .open(db.join(".kraken-build.lock"))?;
    lock.lock()?;
    Ok(lock)
}

/// Install related files in order, withdrawing the previous set in reverse
/// order so a final readiness marker (e.g. hash.k2d) is absent during changes.
/// Handles ordinary I/O failures. Multiple renames are not crash-atomic.
pub(crate) fn publish_files(stage: &Path, dest: &Path, names: &[&str]) -> io::Result<()> {
    let files: Vec<_> = names
        .iter()
        .map(|name| (stage.join(name), dest.join(name)))
        .collect();
    publish_paths(&files)
}

/// Each staged file and its backup live on the filesystem of its destination.
/// Standalone build_db permits three independent output directories.
pub(crate) fn publish_paths(files: &[(std::path::PathBuf, std::path::PathBuf)]) -> io::Result<()> {
    let mut backups = Vec::new();
    let mut previous = Vec::new();
    let mut installed = Vec::new();
    let result = (|| -> io::Result<()> {
        for (staged, path) in files.iter().rev() {
            match path.symlink_metadata() {
                // Direct file writers resolve links before staging. Grouped
                // publication cannot safely redirect one member elsewhere.
                Ok(meta) if meta.is_file() => {
                    fs::File::options().write(true).open(path)?;
                    if staged.symlink_metadata()?.is_file() {
                        fs::set_permissions(staged, meta.permissions())?;
                    }
                    let parent = path
                        .parent()
                        .ok_or_else(|| io::Error::other("missing output directory"))?;
                    let backup = tempfile::Builder::new()
                        .prefix(".kraken-backup-")
                        .tempdir_in(parent)?;
                    let saved = backup.path().join("previous");
                    fs::rename(path, &saved)?;
                    backups.push(backup);
                    previous.push((saved, path));
                }
                Ok(_) => {
                    return Err(io::Error::other(format!(
                        "cannot replace {}",
                        path.display()
                    )))
                }
                Err(e) if e.kind() == io::ErrorKind::NotFound => continue,
                Err(e) => return Err(e),
            }
        }
        for (staged, path) in files {
            fs::rename(staged, path)?;
            installed.push((path, staged));
        }
        Ok(())
    })();
    if let Err(error) = result {
        let mut failures = Vec::new();
        for (path, staged) in installed.into_iter().rev() {
            if let Err(e) = fs::rename(path, staged) {
                failures.push(format!("withdraw {}: {e}", path.display()));
            }
        }
        for (saved, path) in previous.into_iter().rev() {
            if let Err(e) = fs::rename(saved, path) {
                failures.push(format!("restore {}: {e}", path.display()));
            }
        }
        if !failures.is_empty() {
            return Err(io::Error::other(format!(
                "{error}; rollback failed ({}), retained backups at {}",
                failures.join(", "),
                backups
                    .into_iter()
                    .map(|dir| dir.keep().display().to_string())
                    .collect::<Vec<_>>()
                    .join(", ")
            )));
        }
        return Err(error);
    }
    Ok(())
}

/// Expand getopt-style grouped flags and attached values for the standalone
/// tools. Values are consumed verbatim, including filenames starting with '-'.
/// k2mask also uses getopt_long_only, which accepts either one or two hyphens.
pub(crate) fn expand_options(
    args: &[String],
    takes_value: &str,
    aliases: &[(&str, char)],
) -> std::io::Result<Vec<String>> {
    let (expanded, operands) = expand_options_with_operands(args, takes_value, aliases)?;
    if let Some(word) = operands.first() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unexpected operand: {word}"),
        ));
    }
    Ok(expanded)
}

pub(crate) fn expand_options_with_operands(
    args: &[String],
    takes_value: &str,
    aliases: &[(&str, char)],
) -> io::Result<(Vec<String>, Vec<String>)> {
    use std::io::{Error, ErrorKind};
    let mut operands = Vec::new();
    let mut expanded: Vec<_> = args.first().cloned().into_iter().collect();
    let mut words = args.iter().skip(1);
    while let Some(word) = words.next() {
        let invalid = || {
            Error::new(
                ErrorKind::InvalidInput,
                format!("invalid or incomplete option: {word}"),
            )
        };
        if word == "--" {
            operands.extend(words.cloned());
            break;
        }
        if !word.starts_with('-') || word == "-" {
            operands.push(word.clone());
            continue;
        }
        let body = word
            .strip_prefix('-')
            .filter(|s| !s.is_empty())
            .ok_or_else(invalid)?;
        let long = body.strip_prefix('-').unwrap_or(body);
        let (name, attached) = long
            .split_once('=')
            .map_or((long, None), |(n, v)| (n, Some(v)));
        if let Some(&(_, flag)) = aliases.iter().find(|&&(alias, _)| alias == name) {
            expanded.push(format!("-{flag}"));
            if takes_value.contains(flag) {
                let value = attached.or_else(|| words.next().map(String::as_str));
                expanded.push(
                    value
                        .filter(|v| !v.is_empty())
                        .ok_or_else(invalid)?
                        .to_owned(),
                );
            } else if attached.is_some() {
                return Err(invalid());
            }
            continue;
        }
        let mut flags = body.chars();
        while let Some(flag) = flags.next() {
            expanded.push(format!("-{flag}"));
            if takes_value.contains(flag) {
                let value = if flags.as_str().is_empty() {
                    words
                        .next()
                        .filter(|v| !v.is_empty())
                        .ok_or_else(invalid)?
                        .as_str()
                } else {
                    flags.as_str()
                };
                expanded.push(value.to_owned());
                break;
            }
        }
    }
    Ok((expanded, operands))
}

/// Exact port of libstdc++ `std::sort` (introsort + final insertion sort,
/// `_S_threshold = 16`), as used by the C++ reports. `std::sort` is not
/// stable: for more than 16 elements, equal elements end up in an order that
/// differs from a stable sort, which changes report line order for tied
/// siblings. `less` is the C++ comparator (strict weak ordering).
pub(crate) fn cxx_std_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], mut less: F) {
    const THRESHOLD: usize = 16;
    let n = v.len();
    if n == 0 {
        return;
    }
    let depth_limit = 2 * (usize::BITS - 1 - n.leading_zeros()) as usize;
    introsort_loop(v, 0, n, depth_limit, &mut less);
    // __final_insertion_sort
    if n > THRESHOLD {
        insertion_sort(v, 0, THRESHOLD, &mut less);
        for i in THRESHOLD..n {
            unguarded_linear_insert(v, i, &mut less);
        }
    } else {
        insertion_sort(v, 0, n, &mut less);
    }

    fn introsort_loop<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        first: usize,
        mut last: usize,
        mut depth_limit: usize,
        less: &mut F,
    ) {
        while last - first > THRESHOLD {
            if depth_limit == 0 {
                // __partial_sort(first, last, last): make_heap + sort_heap
                heap_sort(&mut v[first..last], less);
                return;
            }
            depth_limit -= 1;
            // __unguarded_partition_pivot
            let mid = first + (last - first) / 2;
            move_median_to_first(v, first, first + 1, mid, last - 1, less);
            let cut = unguarded_partition(v, first + 1, last, first, less);
            introsort_loop(v, cut, last, depth_limit, less);
            last = cut;
        }
    }

    fn move_median_to_first<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        result: usize,
        a: usize,
        b: usize,
        c: usize,
        less: &mut F,
    ) {
        if less(&v[a], &v[b]) {
            if less(&v[b], &v[c]) {
                v.swap(result, b);
            } else if less(&v[a], &v[c]) {
                v.swap(result, c);
            } else {
                v.swap(result, a);
            }
        } else if less(&v[a], &v[c]) {
            v.swap(result, a);
        } else if less(&v[b], &v[c]) {
            v.swap(result, c);
        } else {
            v.swap(result, b);
        }
    }

    fn unguarded_partition<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut first: usize,
        mut last: usize,
        pivot: usize,
        less: &mut F,
    ) -> usize {
        loop {
            while less(&v[first], &v[pivot]) {
                first += 1;
            }
            last -= 1;
            while less(&v[pivot], &v[last]) {
                last -= 1;
            }
            if first >= last {
                return first;
            }
            v.swap(first, last);
            first += 1;
        }
    }

    fn insertion_sort<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        first: usize,
        last: usize,
        less: &mut F,
    ) {
        if first == last {
            return;
        }
        for i in first + 1..last {
            if less(&v[i], &v[first]) {
                let val = v[i];
                v.copy_within(first..i, first + 1);
                v[first] = val;
            } else {
                unguarded_linear_insert(v, i, less);
            }
        }
    }

    fn unguarded_linear_insert<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut last: usize,
        less: &mut F,
    ) {
        let val = v[last];
        let mut next = last - 1;
        while less(&val, &v[next]) {
            v[last] = v[next];
            last = next;
            next -= 1;
        }
        v[last] = val;
    }

    fn heap_sort<T: Copy, F: FnMut(&T, &T) -> bool>(v: &mut [T], less: &mut F) {
        let len = v.len();
        // make_heap
        if len >= 2 {
            let mut parent = (len - 2) / 2;
            loop {
                let value = v[parent];
                adjust_heap(v, parent, len, value, less);
                if parent == 0 {
                    break;
                }
                parent -= 1;
            }
        }
        // sort_heap
        let mut last = len;
        while last > 1 {
            last -= 1;
            // __pop_heap(first, last, last)
            let value = v[last];
            v[last] = v[0];
            adjust_heap(v, 0, last, value, less);
        }
    }

    fn adjust_heap<T: Copy, F: FnMut(&T, &T) -> bool>(
        v: &mut [T],
        mut hole: usize,
        len: usize,
        value: T,
        less: &mut F,
    ) {
        let top = hole;
        let mut second = hole;
        while second < (len - 1) / 2 {
            second = 2 * (second + 1);
            if less(&v[second], &v[second - 1]) {
                second -= 1;
            }
            v[hole] = v[second];
            hole = second;
        }
        if len & 1 == 0 && second == (len - 2) / 2 {
            second = 2 * (second + 1);
            v[hole] = v[second - 1];
            hole = second - 1;
        }
        // __push_heap
        let mut parent = if hole > 0 { (hole - 1) / 2 } else { 0 };
        while hole > top && less(&v[parent], &value) {
            v[hole] = v[parent];
            hole = parent;
            parent = if hole > 0 { (hole - 1) / 2 } else { 0 };
        }
        v[hole] = value;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn staged_write_rejects_directory_syntax() {
        let dir = tempfile::tempdir().unwrap();
        let target = dir.path().join("missing");
        for suffix in ["/", "/."] {
            let path = format!("{}{suffix}", target.display());
            assert!(write_converted_file(&path, |_| Ok(())).is_err());
            assert!(!target.exists());
        }
    }

    #[cfg(unix)]
    #[test]
    fn staged_write_checks_access_before_replacing_a_file() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let target = dir.path().join("protected");
        fs::write(&target, b"original").unwrap();
        fs::set_permissions(&target, fs::Permissions::from_mode(0o444)).unwrap();
        // Privileged users can also open a mode 0444 file directly.
        if fs::File::options().write(true).open(&target).is_err() {
            assert!(
                write_converted_file(target.to_str().unwrap(), |_| panic!("unexpected write"))
                    .is_err()
            );
            assert_eq!(fs::read(&target).unwrap(), b"original");
        }
        fs::set_permissions(&target, fs::Permissions::from_mode(0o600)).unwrap();
        write_converted_file(target.to_str().unwrap(), |out| {
            for entry in fs::read_dir(dir.path())? {
                assert_eq!(entry?.metadata()?.permissions().mode() & 0o077, 0);
            }
            out.write_all(b"new")
        })
        .unwrap();
        assert_eq!(fs::read(&target).unwrap(), b"new");
    }

    #[cfg(unix)]
    #[test]
    fn output_does_not_truncate_live_mapping_through_an_alias() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("input");
        let alias = dir.path().join("alias");
        fs::write(&data, b"preserve").unwrap();
        fs::hard_link(&data, &alias).unwrap();
        let mapped = crate::mmap_file::MMapFile::open_read_only(data.to_str().unwrap()).unwrap();
        assert!(create_output(&alias).is_err());
        assert_eq!(fs::read(&data).unwrap(), b"preserve");
        drop(mapped);
        drop(create_output(&alias).unwrap());
        assert_eq!(fs::metadata(&data).unwrap().len(), 0);
    }

    #[cfg(unix)]
    #[test]
    fn grouped_publication_leaves_linked_destinations_intact() {
        let db = tempfile::tempdir().unwrap();
        let stage = tempfile::tempdir_in(db.path()).unwrap();
        let link = db.path().join("data");
        fs::write(db.path().join("original"), "old").unwrap();
        std::os::unix::fs::symlink("original", &link).unwrap();
        fs::write(stage.path().join("data"), "new").unwrap();
        assert!(publish_files(stage.path(), db.path(), &["data"]).is_err());
        assert!(link.is_symlink());
        assert_eq!(fs::read(link).unwrap(), b"old");
    }

    #[cfg(unix)]
    #[test]
    fn grouped_publication_retains_existing_access_modes() {
        use std::os::unix::fs::PermissionsExt;
        let db = tempfile::tempdir().unwrap();
        let stage = tempfile::tempdir_in(db.path()).unwrap();
        let file = db.path().join("data");
        fs::write(&file, "old").unwrap();
        fs::set_permissions(&file, fs::Permissions::from_mode(0o600)).unwrap();
        fs::write(stage.path().join("data"), "new").unwrap();
        fs::set_permissions(stage.path().join("data"), fs::Permissions::from_mode(0o644)).unwrap();
        publish_files(stage.path(), db.path(), &["data"]).unwrap();
        assert_eq!(fs::read(&file).unwrap(), b"new");
        assert_eq!(file.metadata().unwrap().permissions().mode() & 0o777, 0o600);
    }

    #[test]
    fn failed_publication_withdraws_partition_directories() {
        let db = tempfile::tempdir().unwrap();
        let stage = tempfile::tempdir_in(db.path()).unwrap();
        fs::create_dir(stage.path().join("part")).unwrap();
        fs::write(stage.path().join("part/hash.k2d"), "new").unwrap();
        assert!(publish_files(stage.path(), db.path(), &["part", "missing"]).is_err());
        assert!(!db.path().join("part").exists());
        assert_eq!(
            fs::read(stage.path().join("part/hash.k2d")).unwrap(),
            b"new"
        );
    }

    #[test]
    fn failed_publication_restores_previous_set() {
        let db = tempfile::tempdir().unwrap();
        let stage = tempfile::tempdir_in(db.path()).unwrap();
        let names = ["seqid2taxid.map", "taxo.k2d", "opts.k2d", "hash.k2d"];
        for name in &names[1..] {
            fs::write(db.path().join(name), "old").unwrap();
        }
        for name in &names {
            fs::write(stage.path().join(name), "new").unwrap();
        }
        // The extra missing member fails after the other files were installed.
        let mut batch = names.to_vec();
        batch.push("missing");
        assert!(publish_files(stage.path(), db.path(), &batch).is_err());
        assert!(!db.path().join(names[0]).exists());
        for name in &names[1..] {
            assert_eq!(fs::read(db.path().join(name)).unwrap(), b"old");
        }
    }

    #[test]
    fn test_expand_spaced_seed_mask() {
        // 010110 expanded by 2 -> 001100111100
        let mut mask = 0b010110u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0b001100111100);

        // All zeros stays zero
        let mut mask = 0u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0);

        // All ones: 1111 expanded by 3 -> 111111111111
        let mut mask = 0b1111u64;
        expand_spaced_seed_mask(&mut mask, 3);
        assert_eq!(mask, 0b111111111111);

        // 111000 expanded by 2 -> 110000000000 (wait, let me think)
        // Actually: bit 0=0, bit 1=0, bit 2=0, bit 3=1, bit 4=1, bit 5=1
        // Expansion iterates i from (64/factor - 1) down to 0
        // For factor=2, 64/2=32, i from 31..0
        // For mask=0b111000 (=56), bits 3,4,5 are set
        let mut mask = 0b111000u64;
        expand_spaced_seed_mask(&mut mask, 2);
        assert_eq!(mask, 0b111111000000);
    }

    #[test]
    fn test_split_string() {
        assert_eq!(
            split_string("a\tb\tc", "\t", usize::MAX),
            vec!["a", "b", "c"]
        );
        assert_eq!(split_string("a\tb\tc", "\t", 2), vec!["a", "b"]);
        assert_eq!(split_string("hello", "\t", usize::MAX), vec!["hello"]);
        assert_eq!(
            split_string("a::b::c", "::", usize::MAX),
            vec!["a", "b", "c"]
        );
    }
}

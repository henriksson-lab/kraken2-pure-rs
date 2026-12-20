//! Drain ready pipes when a producer writes inputs sequentially.
//! A record or compressed block can exceed the kernel pipe capacity.
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::os::fd::AsRawFd;
use std::sync::{Arc, Mutex};

const MEMORY_LIMIT: usize = 1024 * 1024;

struct Input {
    file: File,
    eof: bool,
    queued: tempfile::SpooledTempFile,
    offset: u64,
    end: u64,
}

impl Input {
    fn new(file: File) -> Self {
        Self {
            file,
            eof: false,
            queued: tempfile::spooled_tempfile(MEMORY_LIMIT),
            offset: 0,
            end: 0,
        }
    }

    fn descriptor(&self) -> libc::pollfd {
        libc::pollfd {
            fd: if self.eof { -1 } else { self.file.as_raw_fd() },
            events: libc::POLLIN,
            revents: 0,
        }
    }

    fn buffer_ready_bytes(&mut self) -> io::Result<()> {
        let mut bytes = [0; super::KS_BUFSIZE];
        let n = self.file.read(&mut bytes)?;
        if n == 0 {
            self.eof = true;
        } else {
            // A stream can stay a fixed distance ahead without ever
            // emptying its queue. Reclaim the consumed prefix before
            // appending, copying at most as much as has been consumed.
            let remaining = self.end - self.offset;
            if self.offset >= MEMORY_LIMIT as u64 && self.offset >= remaining {
                let mut fresh = tempfile::spooled_tempfile(MEMORY_LIMIT);
                self.queued.seek(SeekFrom::Start(self.offset))?;
                if io::copy(&mut self.queued, &mut fresh)? != remaining {
                    return Err(io::ErrorKind::UnexpectedEof.into());
                }
                self.queued = fresh;
                self.end = remaining;
                self.offset = 0;
            }
            self.queued.seek(SeekFrom::Start(self.end))?;
            self.queued.write_all(&bytes[..n])?;
            self.end += n as u64;
        }
        Ok(())
    }

    fn read_queued(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        if self.offset < self.end {
            self.queued.seek(SeekFrom::Start(self.offset))?;
            let n = self.queued.read(buf)?;
            if n == 0 {
                return Err(io::ErrorKind::UnexpectedEof.into());
            }
            self.offset += n as u64;
            if self.offset == self.end {
                self.queued = tempfile::spooled_tempfile(MEMORY_LIMIT);
                self.offset = 0;
                self.end = 0;
            }
            return Ok(n);
        }
        Ok(0)
    }
}

// Input parsers run on the same thread. Keep descriptors with the group
// so polling large saved merges doesn't allocate on every read.
struct Group {
    inputs: Vec<Input>,
    descriptors: Vec<libc::pollfd>,
}

pub(super) struct Pipe(Arc<Mutex<Group>>, usize);

impl Read for Pipe {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut group = self
            .0
            .lock()
            .map_err(|_| io::Error::other("pipe lock poisoned"))?;
        let Group {
            inputs,
            descriptors,
        } = &mut *group;
        let active = &mut inputs[self.1];
        if buf.is_empty() || active.offset < active.end || active.eof {
            return active.read_queued(buf);
        }
        loop {
            descriptors.clear();
            descriptors.extend(inputs.iter().map(Input::descriptor));
            let count = descriptors
                .len()
                .try_into()
                .map_err(|_| io::Error::other("too many pipes"))?;
            // SAFETY: count matches the initialized, writable pollfd array.
            // The mutex keeps all owning Files alive for the blocking call.
            if unsafe { libc::poll(descriptors.as_mut_ptr(), count, -1) } < 0 {
                let err = io::Error::last_os_error();
                if err.kind() == io::ErrorKind::Interrupted {
                    continue;
                }
                return Err(err);
            }
            if descriptors[self.1].revents != 0 {
                let input = &mut inputs[self.1];
                let n = input.file.read(buf)?;
                input.eof = n == 0;
                return Ok(n);
            }
            for (input, fd) in inputs.iter_mut().zip(descriptors.iter()) {
                if fd.revents != 0 {
                    input.buffer_ready_bytes()?;
                }
            }
        }
    }
}

fn open_fifo(path: &str) -> io::Result<File> {
    use std::os::unix::fs::OpenOptionsExt;
    File::options()
        .read(true)
        .custom_flags(libc::O_NONBLOCK)
        .open(path)
}

fn group(files: Vec<File>) -> io::Result<impl Iterator<Item = Pipe>> {
    let count = files.len();
    let mut ids = std::collections::HashSet::new();
    for file in &files {
        if !ids.insert(crate::mmap_file::file_id(file)?) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "inputs must use distinct FIFOs",
            ));
        }
    }
    let shared = Arc::new(Mutex::new(Group {
        inputs: files.into_iter().map(Input::new).collect(),
        descriptors: Vec::with_capacity(count),
    }));
    Ok((0..count).map(move |index| Pipe(shared.clone(), index)))
}

pub(super) fn open(left: &str, right: &str) -> io::Result<(Pipe, Pipe)> {
    let reader = |path: &str| {
        if path == "-" {
            return crate::utilities::stdin_file();
        }
        open_fifo(path)
    };
    let mut pipes = group(vec![reader(left)?, reader(right)?])?;
    Ok((pipes.next().unwrap(), pipes.next().unwrap()))
}

// Open every FIFO before probing the first compression signature. Regular
// files need no polling and should never be copied into a queue.
pub(super) fn saved_inputs(paths: &[String]) -> io::Result<Vec<Box<dyn Read + Send>>> {
    use std::os::unix::fs::FileTypeExt;
    let mut pipes = Vec::new();
    let mut streams = Vec::new();
    for path in paths {
        if std::fs::metadata(path)?.file_type().is_fifo() {
            pipes.push(open_fifo(path)?);
            streams.push(None);
        } else {
            streams.push(Some(File::open(path)?));
        }
    }
    let mut pipes = group(pipes)?;
    Ok(streams
        .into_iter()
        .map(|regular| -> Box<dyn Read + Send> {
            match regular {
                Some(file) => Box::new(file),
                None => Box::new(pipes.next().expect("one reader for every FIFO")),
            }
        })
        .collect())
}

#[test]
fn continuously_backlogged_pipe_reclaims_consumed_bytes() {
    let mut source = tempfile::tempfile().unwrap();
    source.write_all(b"new").unwrap();
    source.rewind().unwrap();
    let mut input = Input::new(source);
    input.queued.write_all(&vec![0; MEMORY_LIMIT]).unwrap();
    input.queued.write_all(b"old").unwrap();
    input.end = MEMORY_LIMIT as u64 + 3;
    let mut prefix = vec![0; MEMORY_LIMIT];
    let mut consumed = 0;
    while consumed < MEMORY_LIMIT {
        consumed += input.read_queued(&mut prefix[consumed..]).unwrap();
    }
    input.buffer_ready_bytes().unwrap();
    assert_eq!((input.offset, input.end), (0, 6));
    let mut bytes = [0; 6];
    assert_eq!(input.read_queued(&mut bytes).unwrap(), bytes.len());
    assert_eq!(&bytes, b"oldnew");
}

#[test]
fn saved_readers_drain_multiple_fifos_in_any_order() {
    use std::time::Duration;
    let dir = tempfile::tempdir().unwrap();
    let paths = ["a", "b", "c"].map(|name| dir.path().join(name).display().to_string());
    assert!(std::process::Command::new("mkfifo")
        .args(&paths)
        .status()
        .unwrap()
        .success());
    let alias = dir.path().join("alias");
    std::fs::hard_link(&paths[0], &alias).unwrap();
    assert!(
        matches!(saved_inputs(&[paths[0].clone(), alias.display().to_string()]), Err(e) if e.kind() == io::ErrorKind::InvalidInput)
    );

    // The writer fills each pipe before opening the next one. Its order
    // differs from both the argument order and the merge order.
    let (send, receive) = std::sync::mpsc::channel();
    let destinations = paths.clone();
    let writer = std::thread::spawn(move || {
        for i in [1, 2, 0] {
            let mut file = File::options().write(true).open(&destinations[i]).unwrap();
            file.write_all(&vec![b'a' + i as u8; MEMORY_LIMIT + 1])
                .unwrap();
        }
    });
    let reader = std::thread::spawn(move || {
        let inputs = super::open_saved_inputs(&paths).unwrap();
        for (i, mut stream) in inputs.into_iter().enumerate().rev() {
            let mut bytes = Vec::new();
            stream.read_to_end(&mut bytes).unwrap();
            assert_eq!(bytes.len(), MEMORY_LIMIT + 1);
            assert!(bytes.iter().all(|&b| b == b'a' + i as u8));
        }
        send.send(()).unwrap();
    });
    receive.recv_timeout(Duration::from_secs(10)).unwrap();
    writer.join().unwrap();
    reader.join().unwrap();
}

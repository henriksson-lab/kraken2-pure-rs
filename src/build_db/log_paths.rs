use super::{invalid, is_fasta, is_preliminary, library_files, selected_parts, BUILD_INPUTS};
use crate::utilities::{check_output_paths, destination_path};
use std::io;
use std::path::{Path, PathBuf};

/// Validate before opening an append log. Even creating an empty file can
/// change partition discovery or cause a staged GTDB install to fail.
pub(crate) fn check_build_log(
    db: &Path,
    selection: Option<&str>,
    gtdb: bool,
    log: &str,
) -> io::Result<()> {
    let target = destination_path(log.into())?;
    let mut protected = Vec::new();
    let root = destination_path(db.to_owned())?;
    let mut roots = std::collections::BTreeSet::from([root.clone()]);
    if let Some(selection) = selection {
        roots.extend(selected_parts(db, selection)?);
    }
    let prefix = root
        .file_name()
        .and_then(|n| n.to_str())
        .map(|n| format!("{n}_part_"));
    let partition = |p: &Path| {
        p.file_name()
            .and_then(|n| n.to_str())
            .and_then(|n| n.strip_prefix(prefix.as_deref()?))
            .is_some_and(|n| n.parse::<usize>().is_ok())
    };
    if gtdb {
        protected.extend(
            ["README.md", ".kraken-gtdb.lock", "taxonomy", "library"].map(|p| root.join(p)),
        );
        if target.parent() == Some(root.as_path()) && partition(&target) {
            return Err(invalid("log conflicts with a GTDB partition"));
        }
    }
    // A log must not damage an unselected partition or create a partial
    // index that changes child database discovery.
    if root.try_exists()? {
        for entry in std::fs::read_dir(&root)? {
            let child = entry?.path();
            match child.metadata() {
                Ok(meta) if meta.is_dir() => {
                    let indexes = ["hash.k2d", "opts.k2d", "taxo.k2d"].map(|p| child.join(p));
                    if partition(&child) || indexes.iter().any(|p| p.is_file()) {
                        roots.insert(child);
                    } else {
                        protected.extend(indexes);
                    }
                }
                Ok(_) => {}
                Err(error) if error.kind() == io::ErrorKind::NotFound => {}
                Err(error) => return Err(error),
            }
        }
    }
    for root in roots {
        protected.extend(
            [
                "hash.k2d",
                "opts.k2d",
                "taxo.k2d",
                BUILD_INPUTS,
                ".kraken-build.lock",
                "seqid2taxid.map",
                "prelim_map.txt",
                "nodes.dmp",
                "names.dmp",
                "merged.dmp",
            ]
            .map(|p| root.join(p)),
        );
        let taxonomy = root.join("taxonomy");
        protected.extend(["nodes.dmp", "names.dmp", "merged.dmp"].map(|p| taxonomy.join(p)));
        if taxonomy.try_exists()? {
            let table = |p: &Path| p.extension().is_some_and(|ext| ext == "accession2taxid");
            if table(&target) && target.parent() == Some(taxonomy.canonicalize()?.as_path()) {
                return Err(invalid("log would be read as an accession map"));
            }
            for entry in std::fs::read_dir(taxonomy)? {
                let path = entry?.path();
                if table(&path) {
                    protected.push(path);
                }
            }
        }
        let library = root.join("library");
        if library.try_exists()? {
            let input = |p: &Path| is_fasta(p) || is_preliminary(p);
            let mut files = Vec::new();
            library_files(&library, &mut files)?;
            // A new log is absent from the traversal above. The library
            // can also include links to directories outside the database.
            if input(&target) && !target.try_exists()? {
                check_future_input(&library, &target)?;
            }
            protected.extend(files.into_iter().filter(|p| input(p)));
        }
    }
    let mut paths = Vec::new();
    for path in protected {
        match path.into_os_string().into_string() {
            Ok(name) => paths.push(name),
            Err(name) => check_non_utf8_input(&PathBuf::from(name), &target)?,
        }
    }
    check_output_paths(&paths, &[log])
}

fn check_future_input(library: &Path, target: &Path) -> io::Result<()> {
    let mut pending = vec![library.to_owned()];
    let mut seen = std::collections::HashSet::new();
    while let Some(dir) = pending.pop() {
        let directory = dir.canonicalize()?;
        if target.parent() == Some(directory.as_path()) {
            return Err(invalid("log would be read as a library input"));
        }
        if seen.insert(directory) {
            for entry in std::fs::read_dir(dir)? {
                let path = entry?.path();
                if path.metadata()?.is_dir() {
                    pending.push(path);
                }
            }
        }
    }
    Ok(())
}

// A preliminary map may contain non-UTF-8 bytes in the wildcard part of
// its filename. Compare the underlying files without lossy conversion.
fn check_non_utf8_input(input: &Path, log: &Path) -> io::Result<()> {
    if input.try_exists()? && log.try_exists()? {
        #[cfg(unix)]
        let same = {
            use std::os::unix::fs::MetadataExt;
            let a = input.metadata()?;
            let b = log.metadata()?;
            (a.dev(), a.ino()) == (b.dev(), b.ino())
        };
        #[cfg(windows)]
        let same = {
            use crate::mmap_file::file_id;
            file_id(&std::fs::File::open(input)?)? == file_id(&std::fs::File::open(log)?)?
        };
        if same {
            return Err(invalid("log conflicts with a build input"));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn protects_prepared_inputs_and_future_outputs() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().join("db");
        let part = db.join("db_part_2");
        fs::create_dir_all(part.join("taxonomy")).unwrap();
        fs::create_dir_all(part.join("library/x")).unwrap();
        let check =
            |path: &str| check_build_log(&db, Some("2"), false, part.join(path).to_str().unwrap());
        check("build.log").unwrap();
        let other = db.join("db_part_1");
        fs::create_dir(&other).unwrap();
        fs::write(other.join("hash.k2d"), b"index").unwrap();
        fs::hard_link(other.join("hash.k2d"), part.join("sibling.log")).unwrap();
        assert!(check("sibling.log").is_err());
        fs::write(other.join("seqid2taxid.map"), "read\t2\n").unwrap();
        for path in [
            "seqid2taxid.map",
            "taxo.k2d",
            "nodes.dmp",
            "names.dmp",
            "taxonomy/nodes.dmp",
        ] {
            assert!(
                check_build_log(&db, Some("2"), false, other.join(path).to_str().unwrap()).is_err()
            );
        }
        for path in [
            "hash.k2d",
            "opts.k2d",
            "taxo.k2d",
            BUILD_INPUTS,
            "seqid2taxid.map",
            "library/x/new.fna.gz",
            "library/x/prelim_map.txt",
            "taxonomy/nodes.dmp",
            "taxonomy/merged.dmp",
            "taxonomy/x.accession2taxid",
        ] {
            assert!(check(path).is_err(), "{path}");
        }
        fs::write(part.join("library/x/reads.fa"), ">read\nAC\n").unwrap();
        fs::hard_link(part.join("library/x/reads.fa"), part.join("alias.log")).unwrap();
        assert!(check("alias.log").is_err());
    }

    #[test]
    #[cfg(unix)]
    fn protects_new_logs_with_input_names_under_linked_libraries() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().join("db");
        let outside = dir.path().join("outside");
        std::fs::create_dir_all(db.join("library")).unwrap();
        std::fs::create_dir_all(outside.join("nested")).unwrap();
        std::os::unix::fs::symlink(&outside, db.join("library/link")).unwrap();
        let check =
            |name: &str| check_build_log(&db, None, false, dir.path().join(name).to_str().unwrap());
        check("outside/nested/build.log").unwrap();
        check("other.fa").unwrap();
        assert!(check("outside/nested/new.fa").is_err());
        assert!(check("db/library/link/prelim_map.txt").is_err());
    }

    #[test]
    fn protects_gtdb_publication_names() {
        let dir = tempfile::tempdir().unwrap();
        let db = dir.path().join("db");
        fs::create_dir(&db).unwrap();
        let check = |name: &str| check_build_log(&db, None, true, db.join(name).to_str().unwrap());
        check("build.log").unwrap();
        for path in [
            "README.md",
            "taxonomy",
            "library",
            "db_part_1",
            "prelim_map.txt",
        ] {
            assert!(check(path).is_err(), "{path}");
        }
    }
}

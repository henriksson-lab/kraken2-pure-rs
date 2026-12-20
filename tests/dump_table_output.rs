use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::Command;

fn dump() -> Command {
    let db = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference");
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_dump_table"));
    cmd.arg("-H")
        .arg(db.join("hash.k2d"))
        .arg("-t")
        .arg(db.join("taxo.k2d"))
        .arg("-o")
        .arg(db.join("opts.k2d"));
    cmd
}

#[test]
fn dump_preserves_redirected_stdout_and_separates_explicit_report() {
    let dir = tempfile::tempdir().unwrap();
    let metadata = dump().arg("-s").output().unwrap();
    assert!(metadata.status.success());
    assert!(metadata.stdout.starts_with(b"# Database options:"));
    for flags in [vec![], vec!["-m"]] {
        let piped = dump().args(&flags).output().unwrap();
        assert!(piped.status.success());
        let report = piped
            .stdout
            .strip_prefix(metadata.stdout.as_slice())
            .unwrap();
        assert!(!report.is_empty());

        let redirected = dir.path().join("stdout");
        let mut file = fs::File::create(&redirected).unwrap();
        let prefix = b"previous output\n";
        file.write_all(prefix).unwrap();
        assert!(dump().args(&flags).stdout(file).status().unwrap().success());
        assert_eq!(
            fs::read(redirected).unwrap(),
            [prefix.as_slice(), &piped.stdout].concat()
        );

        let path = dir.path().join("report");
        let explicit = dump().args(&flags).arg("-O").arg(&path).output().unwrap();
        assert!(explicit.status.success());
        assert_eq!(explicit.stdout, metadata.stdout);
        assert_eq!(fs::read(path).unwrap(), report);
    }
}

#[test]
fn inspection_rejects_mismatched_hash_and_bad_options_before_writing() {
    use kraken2_pure_rs::compact_hash::CompactHashTable;
    use kraken2_pure_rs::types::IndexOptions;
    let dir = tempfile::tempdir().unwrap();
    let db = dir.path();
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/reference");
    let report = db.join("report");
    let log = db.join("inspect.log");
    fs::write(&report, "previous").unwrap();
    for file in ["opts.k2d", "taxo.k2d"] {
        fs::copy(source.join(file), db.join(file)).unwrap();
    }
    let table = CompactHashTable::new(8, 8, 24);
    assert!(table.compare_and_set(1, 0xff_ffff, &mut 0));
    table
        .write_table(db.join("hash.k2d").to_str().unwrap())
        .unwrap();
    let inspect = || {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_kraken2"));
        cmd.current_dir(db).args([
            "inspect",
            "--db",
            ".",
            "--log",
            "inspect.log",
            "--output",
            "report",
        ]);
        cmd
    };
    for flag in ["--use-mpa-style", "--memory-mapping"] {
        let output = inspect().arg(flag).output().unwrap();
        assert_eq!(output.status.code(), Some(1));
        assert!(output.stderr.is_empty());
        assert_eq!(fs::read(&report).unwrap(), b"previous");
    }
    assert_eq!(
        fs::read_to_string(&log)
            .unwrap()
            .matches("missing internal taxon")
            .count(),
        2
    );
    let status = Command::new(env!("CARGO_BIN_EXE_dump_table"))
        .current_dir(db)
        .args(["-Hhash.k2d", "-ttaxo.k2d", "-oopts.k2d", "-Oreport"])
        .output()
        .unwrap();
    assert_eq!(status.status.code(), Some(1));
    assert!(status.stdout.is_empty());
    assert_eq!(fs::read(&report).unwrap(), b"previous");
    let mut opts = IndexOptions::new();
    opts.k = 35;
    opts.l = 34;
    opts.dna_db = true;
    opts.write_to_file(db.join("opts.k2d").to_str().unwrap())
        .unwrap();
    assert_eq!(
        inspect().arg("--skip-counts").status().unwrap().code(),
        Some(1)
    );
    assert_eq!(fs::read(report).unwrap(), b"previous");
}

//! CLI shim for the `lookup_accession_numbers` binary.
//!
//! Thin wrapper that forwards `argv` to
//! [`kraken2_pure_rs::lookup::lookup_accession_numbers_main`]. Resolved
//! `seqid\ttaxid` lines are written to stdout; an `unmapped.txt` file is
//! produced in the current directory for any unresolved accessions, matching
//! the original C++ `lookup_accession_numbers` executable.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(
        kraken2_pure_rs::lookup::lookup_accession_numbers_main,
        1,
        64,
    )
}

//! Standalone CLI shim around [`kraken2_pure_rs::mmtest::mmtest_main`]. Prints
//! the minimizer self-test output to stdout; mirrors the original C++
//! `mmtest` executable.

/// Run the minimizer self-test and print its output to stdout.
fn main() {
    if let Err(error) = kraken2_pure_rs::mmtest::run_mmtest_cli() {
        use std::io::Write;
        let _ = writeln!(
            std::io::stderr().lock(),
            "Error writing minimizer output: {error}"
        );
        std::process::exit(1);
    }
}

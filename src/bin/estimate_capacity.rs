//! CLI shim for the `estimate_capacity` binary.
//!
//! Thin wrapper that forwards `argv` to
//! [`kraken2_pure_rs::estimate::run_estimate_cli`] and prints the
//! returned distinct-minimizer capacity estimate to stdout. Mirrors the
//! original C++ `estimate_capacity` executable.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::estimate::run_estimate_cli, 1, 64)
}

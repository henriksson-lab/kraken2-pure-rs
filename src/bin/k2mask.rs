//! CLI shim for `k2mask`. Forwards argv to
//! [`kraken2_pure_rs::dust::k2mask_main`] and exits non-zero on error.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::dust::k2mask_main, 1, 1)
}

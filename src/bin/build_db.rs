//! CLI shim for `build_db`. Forwards argv to
//! [`kraken2_pure_rs::build_db::build_db_main`] and exits non-zero on error.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::build_db::build_db_main, 1, 64)
}

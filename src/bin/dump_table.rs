//! CLI shim for `dump_table`. Forwards argv to
//! [`kraken2_pure_rs::dump_table::dump_table_main`] and exits non-zero on error.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::dump_table::dump_table_main, 1, 64)
}

//! CLI entry point for the `blast_to_fasta` tool.
//!
//! Thin wrapper around [`kraken2_pure_rs::blast::blast_to_fasta_main`].
//! See the `blast` module for full BLAST-database → FASTA conversion logic.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::blast::blast_to_fasta_main, 1, 1)
}

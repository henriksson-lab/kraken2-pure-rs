//! Tiny CLI shim that forwards `classify` invocations to the library's
//! `classify_main`. Matches the original `classify` binary entry point in
//! `kraken2/src/classify.cc`.

fn main() -> std::process::ExitCode {
    kraken2_pure_rs::cli::run_standalone(kraken2_pure_rs::classify::classify_main, 65, 64)
}

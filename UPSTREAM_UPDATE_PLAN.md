# Update the Kraken 2 Rust translation

Update the port from upstream `e2dae1035468` (`v2.17.1-11-ge2dae10`) through `8d0e7ad9429c08cb60840fc63b8f0c5c901af449` (`2.18.0-RC2`). Review all 158 commits, including merges. [Pinned upstream comparison](https://github.com/DerrickWood/kraken2/compare/e2dae10354682e8a06d8bf0c7bee2cf425499225...8d0e7ad9429c08cb60840fc63b8f0c5c901af449)

## Baseline and commit coverage

1. Run the existing Rust test suite and capture representative CLI outputs with a small offline database. Build the target C++ revision in a separate checkout for differential checks.
2. Walk upstream history in ancestry order. Track each SHA and its disposition in the [commit ledger](UPSTREAM_UPDATE_LEDGER.md). Record the Rust batch for ported changes and a short reason when behavior is already covered, specific to the C++ implementation, or superseded by a later commit. Check merge commits for changes introduced during the merge.
3. Group each feature with its known correctness follow-ups. Split larger groups where all exposed behavior can be verified. Run the relevant tests before landing each batch.

## Implementation batches

| Batch | Scope | Acceptance check |
|---|---|---|
| Compact hash table format | Add 40-bit cells and builder selection. Include `9a0c250`, `52c5763`, and `10163dc` together. The last commit corrects the earlier 32-bit builder path, which instantiated 40-bit cells. | Existing 32-bit databases still open. Rust and C++ can read each other's 32- and 40-bit databases through buffered and memory-mapped paths. |
| Partitioned databases and classification | Group split GTDB builds with the follow-up fixes for directory creation and top-level maps. Cover partition detection and inspection, multi-database merges, confidence, minimum hit groups, minimizer reports, output flags, and exit status. | Offline fixtures cover two, three, and four partitions. Compare classifications, reports, sequence outputs, and error behavior with upstream. |
| Sequence input and single-database correctness | Cover FASTA/FASTQ parsing, paired-read validation, minimizer counting, quick mode, masking, and the follow-ups for malformed input and trailing records. | Exercise paired and unpaired reads, long records, malformed input, and stdin. Compare output and exit status with upstream. |
| Build, download, and CLI fixes | Review and port applicable changes to fast builds, taxonomy mapping, download handling, inspection, and CLI option forwarding. Reuse Rust paths that already provide the target behavior. | Exercise affected CLI workflows with local fixtures and verify flags, error handling, and exit codes. |
| Performance | Review parallel table loads, batched lookups, lower-memory classification, and taxonomy scoring against the current Rust implementation. | Require matching outputs before measuring runtime and peak memory on the same fixtures. |

## Completion

- Run the full Rust test suite and cross-language compatibility checks against the pinned target.
- Reconcile all 158 upstream SHAs in the ledger.
- Advance the reference submodule and document the new translation baseline. Keep the existing benchmark baseline identified with its original revision so the recorded measurements remain traceable.

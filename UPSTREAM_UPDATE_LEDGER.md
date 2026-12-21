# Kraken 2 upstream commit ledger

Baseline `e2dae1035468`. Target `8d0e7ad9429c`. See the [update plan](UPSTREAM_UPDATE_PLAN.md).

The list records the review in ancestry order, including upstream-only changes and Rust equivalents.

| Upstream SHA | Subject | Disposition |
|---|---|---|
| `9a0c250` | Add support for adjustable CHT cell size, 32 and 40 currently supported. | Ported 32- and 40-bit table layouts, builder selection and 32-bit default. RC2-compatible 40-bit builds reserve at least nine value bits. |
| `8dc3c80` | Add support for building gtdb_genome_reps in parts | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `52c5763` | Add support for configurable CHT cell size | Ported 32- and 40-bit table layouts, builder selection and 32-bit default. RC2-compatible 40-bit builds reserve at least nine value bits. |
| `73e8833` | Fix missing parenthesis | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `ecbfdd1` | general bug fixes and improvements | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `1d106b4` | Fix directory creation issues when building gtdb by parts | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `ef19e39` | Activate multidatabase classification when database directory contains split databases | Ported partition discovery and multi-database classification. Exercised with two, three, and four databases. |
| `bb1162f` | Fix crash when classifying across two databases | Ported partition discovery and multi-database classification. Exercised with two, three, and four databases. |
| `a4a9e66` | General bug fixes | Covered by GTDB partition import and Rust report generation. The old Python reporting implementation was later removed upstream. |
| `782bc49` | Speed up merging of classification files | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `367d7e2` | Remove dead code, add support for MPA style reporting and fix unclassified counts in report | Ported MPA reports and final unclassified counts for multi-database merges. Uses the shared Rust report writers. |
| `9ccc05c` | General improvements to merging | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `494da9e` | Generate README for how GTDB database has been split | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `861c928` | Write README to file not stdout | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `7c0eb91` | Do not use NCBI API when fetching accession download links | Rust derives assembly download URLs from local assembly summaries and uses HTTPS for legacy FTP URLs. The Python NCBI URL lookup is unnecessary on this path. |
| `10163dc` | Fix minor errors in build_db and k2 | Ported corrected CHT builder dispatch. The GTDB NCBI path consults locally downloaded merged.dmp for secondary tax IDs. |
| `ea6b9be` | Fix spurious "capacity exceeded" abort in CompareAndSet | Already covered by the Rust compare-and-set return before advancing the probe. |
| `78c4dbf` | Merge pull request #1030 from BenLangmead/fix/compareandset-post-success-abort | Merge reviewed with its component commits. No separate combined source changes. |
| `9ae4fcc` | Fix a bug when merging even number of files and fix issues with daemon mode | Compared even-sized merges with RC2. The Rust foreground daemon caches indexes by request and reuses the normal classification path. |
| `4381bd2` | Fix double-free of index data at classify exit | Already covered by Rust ownership of loaded indexes. |
| `f731428` | Back the compact hash table with huge pages where available | Ported Linux huge-page advice for large aligned cell regions and parallel positional reads for large Unix buffered tables. |
| `6da8399` | Load the hash table with parallel reads to saturate fast storage | Ported Linux huge-page advice for large aligned cell regions and parallel positional reads for large Unix buffered tables. |
| `a41ca6e` | Speed up FASTQ input reading: upstream kseq (memchr) + 64KB buffer | Ported the 64 KiB reader buffer, memchr line scanning and a complete four-line FASTQ fast path. |
| `65d9201` | Batch minimizer lookups with software prefetch in classify | Ported batched hashed lookups and software prefetch on x86-64 and AArch64. Quick mode looks up one position at a time. |
| `6c480d2` | Merge branch 'tf_perf_optimizations' | Classifier integration covered by reader error propagation, huge-page advice, parallel table loading and batched lookups. |
| `4ddbad9` | Add support for inspecting partitioned databases | Ported partition discovery and combined inspection reports. Verified against upstream on stdout and in files. |
| `1c61802` | Fix an issue causing NCBI API bound URLs to be quoted twice | Rust sends artifact URLs directly to its HTTP client. The Python quoting helper and duplicate quoting path are absent. |
| `144163f` | Fix issues with merge | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `d2717bd` | Create top level seqid2taxid.map and prelim_map.txt when building GTDB in parts | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `fa8099b` | Fix syntax error in append_file | Ported as the GTDB partition build group, including generation of the partition README and top-level maps. Exercised with a local release mirror. |
| `bf15597` | set default value for confidence_threshold | Ported final-merge confidence with a default of zero. Verified filtered output and reports against RC2. |
| `5562ec3` | Speed up merging of multi-database classifications | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `267475d` | Fix an issue causing inspect command to error out when outputting to stdout | Covered by Rust stdout and file output, verified with partitioned inspection. |
| `d15d5bf` | Fix formatting issues in MANUAL.markdown | Upstream manual formatting only. |
| `22a960e` | Add initial support for ReadTheDocs | Upstream documentation build only. |
| `1bcd7ba` | Add awk to readthedoc deps | Upstream documentation build only. |
| `8af8f63` | Use gawk instead of awk | Upstream documentation build only. |
| `1dd9190` | Try to manually generate rst files | Upstream documentation build only. |
| `a40f489` | Change to required directory then run make | Upstream documentation build only. |
| `df1432f` | Update build command | Upstream documentation build only. |
| `bb455a0` | Add sphinx-build command and add logging to splitmd.awk | Upstream documentation build only. |
| `28b355d` | Fix order of build steps | Upstream documentation build only. |
| `6037ef7` | I read the docs | Upstream documentation build only. |
| `d471aec` | Fix issue causing minimizers to be undercounted | Ported repeated minimizer counts in reports. |
| `543891f` | Add option for verifying pair order. `classify` will terminate if pairs are not ordered. | Ported opt-in mate identifier validation through both CLI entry points. |
| `e4c23e7` | Fix break in HEAD | Covered by the slash-aware Rust mate identifier comparison. |
| `720f371` | Add support for report-minimizer-data when doing multi-database classification | Ported multi-database minimizer statistics and final combined counts. Compared two-, three-, and four-database reports with RC2. |
| `f88084b` | Fix inaccurate kmer counts report by merge process fix crashes when classify against more than two databases | Ported multi-database minimizer statistics and final combined counts. Compared two-, three-, and four-database reports with RC2. |
| `400b52d` | Fix additional bugs in merge.cc | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `75015b7` | Fix bugs in minimizer and classify code | Rust already advances the scanner per k-mer. Batched lookup and run handling retain that behavior. |
| `c6fc2bf` | Fix crash when classifying against sampled database | Covered by Rust lookup and sampling behavior, with repeat reporting updated. |
| `8f3a555` | Additional bug fixes | Covered by thread-safe Rust translation tables, opt-in mate validation, and ordered merge processing. |
| `8c190b1` | minor refactor of merge.cc | Covered by ordered, bounded Rust hit-run merging, buffered saved-file input, and per-read report accounting. Compared saved merges and live classifications with RC2. |
| `d2d59cf` | Fix an issue causing undefined behavior when using build_db with --fast-build option | C++ reader ownership fix. Rust fast builds already use a single input reader. |
| `01fb1d9` | Link merge against omp_hack.o | C++ build system only. Links an OpenMP compatibility object. |
| `4501721` | Initial fix for issue causing merge to ignore minimum-hit-groups parameter | Ported minimum-hit-group handling, retention of tags through unclassified intermediate merges, and counting of all tagged positions. |
| `791a350` | Keep the minimizer window in a vector rather than a deque | Ported a contiguous vector-backed minimizer queue. Large minimizer windows grow on demand. |
| `dbcd9cb` | Keep FASTA/FASTQ parsing out of the input critical section | The Rust reader parses ahead on a separate thread without holding a worker-pool input lock. Output preserves input order. |
| `5a8f60f` | Hand out views over the block buffer instead of copying each record | Rust moves parsed records into worker batches to avoid a whole-record clone. This is an ownership-based equivalent to upstream reader views. |
| `8d673df` | Skip work whose results are discarded | Ported skipping per-read hit-list formatting when output is suppressed and skipping sketch work for plain reports. |
| `4446447` | Translate from a span rather than a string | Rust translation already accepts a borrowed sequence slice. |
| `393ec38` | Cut FASTA input on whole records, and grow a block past a long record | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `5855112` | Settle the input layout and format before taking the input lock | The Rust reader parses ahead on a separate thread without holding a worker-pool input lock. Output preserves input order. |
| `fafcdb1` | Find record boundaries by kseq's rules rather than by counting lines | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `4cbba77` | Close input files, match upstream's -C and -U headers, and report read failures | Ported full original headers and trimmed hit lists. Rust closes input files by ownership, propagates I/O errors, and handles file and stream input through the same bounded reader. |
| `c7e9098` | Take a four-line FASTQ record in one step when cutting blocks | Ported the 64 KiB reader buffer, memchr line scanning and a complete four-line FASTQ fast path. |
| `e1a1bc4` | Remove the batch size and masking overload the block reader left unused | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `03c29bc` | Do not hand out a block of blank lines after the last record | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `ee48ce9` | Stop clearing input buffers before reading over them | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `d230694` | Name the earliest malformed record rather than the first one seen | The serialized Rust reader detects its first malformed record before the ordered writer accepts later results. Paired source errors and mate-count mismatches propagate. |
| `175950b` | Merge remote-tracking branch 'BenLangmead/upstream-perf' | Classifier conflict resolution covered by the final Rust reader and lookup pipeline. |
| `3050c88` | Convert merged HyperLogLog sketches at the insert threshold | Ported the sparse-to-dense threshold for borrowed and owned sketch merges. |
| `2731b35` | Merge remote-tracking branch 'BenLangmead/hll-merge-bound' | Merge reviewed with its component commits. No separate combined source changes. |
| `71a5e20` | Speed up classification and fix some bugs introduced in prior commits | Covered by batched lookups, compact hit runs, reusable scratch state and bounded ordered output. Rust streams final output directly. |
| `6747b05` | Add SSL context to HTTPSConnection object, address deprecaton warning to tarfile.extract | Rust uses the HTTP client TLS configuration and extracts only selected regular taxonomy entries. Downloads are staged before publication. |
| `2a0381c` | Extend minimum-hit-groups checks to more than two databases | Ported minimum-hit-group handling, retention of tags through unclassified intermediate merges, and counting of all tagged positions. |
| `c30aa32` | Include &lt;atomic&gt; in classify.cc | C++ build system only. Adds the atomic standard header. |
| `77553a7` | Merge pull request #1046 from BenLangmead/fix/include-atomic | Merge reviewed with its component commits. No separate combined source changes. |
| `c74ed1b` | Build fast_reader.cc into classify with CMake | C++ build system only. Links the C++ FASTA/FASTQ reader in CMake. |
| `c9f1290` | Merge pull request #1047 from BenLangmead/fix/cmake-fast-reader | Merge reviewed with its component commits. No separate combined source changes. |
| `e69fec5` | Keep hit-list markers intact when removing unique-minimizer tags | Ported distinct ambiguity, mate and frame markers. Removing a unique tag leaves each separator intact. |
| `62bea12` | Merge pull request #1048 from BenLangmead/fix/hitlist-sentinels | Classifier merge resolution preserves separator markers when clearing unique tags. |
| `161e691` | Restructure k2mask to use seq_reader and improve thread scaling | The Rust masker reuses its worker pool, moves records into bounded batches, and writes each result in input order. |
| `b25b7bc` | Keep every k2mask output block and fix the k2mask build | The Rust masker reuses its worker pool, moves records into bounded batches, and writes each result in input order. |
| `faab3c9` | Merge pull request #1049 from BenLangmead/fix/k2mask-output | Merge reviewed with its component commits. No separate combined source changes. |
| `007a8c9` | Pass LDFLAGS when linking merge | C++ build system only. Passes link flags to the upstream merge binary. |
| `2d757d8` | Add GitHub Actions CI with an offline end-to-end test suite | Upstream CI and test harness changes. Rust uses its Cargo suite with offline database, classification and malformed-input tests. |
| `60a3452` | Make CI tests portable across Linux runners and sanitizer builds | Upstream CI and test harness changes. Rust uses its Cargo suite with offline database, classification and malformed-input tests. |
| `fe34327` | Document the kraken2-inspect redirect bug in tests/README.md | Rust inspection writes directly to stdout or the selected file. Cross-language inspection was checked in both modes. |
| `7b0c027` | Update the end-to-end suite for current master | Upstream CI and test harness changes. Rust uses its Cargo suite with offline database, classification and malformed-input tests. |
| `f554c6a` | Keep golden files of expected-failure checks when updating golden files | Upstream golden-update policy for expected failures. Rust tests use explicit assertions and have no golden-rewrite command. |
| `aad476a` | Check multi-database output as ordinary tests | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `e7733dd` | Merge pull request #1050 from BenLangmead/ci/test-suite-upstream | Merge reviewed with its component commits. No separate combined source changes. |
| `868c9d5` | Check classification with three and four databases | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `d93bd30` | Merge pull request #1051 from BenLangmead/tests/three-db | Merge reviewed with its component commits. No separate combined source changes. |
| `587f7ef` | Fix compilating issue caused by missing header, fix an issue causing k2 to drop --memory-mapping flag | Rust passes memory mapping directly without parsing binary help. Single-database mapping is selectable and multi-database lookups map their partition tables. |
| `589ac5d` | Provide options for saving temp data to buffers or files | Rust uses a bounded ordered pipeline and writes final records directly. It does not expose the upstream temporary spill-file format. |
| `f256a03` | Fix an issue that causes the number of files in a directory to affect how quickly kraken2 binaries are found | Rust dispatches the classifier and merger directly; the executable-directory search does not apply. |
| `e1c1756` | Speed up processing when assigning taxids to sequences remove dead code | GTDB FASTA records are assigned tax IDs while streaming the archive. Rust uses in-process masking and HTTP libraries rather than the Python process helpers. |
| `2294009` | Upgrade to C++17 | C++ build system only. Moves upstream to C++17. |
| `5ac0499` | Comment WIP code | Upstream comments and disabled work-in-progress code. No runtime change. |
| `bf3637f` | Remove unused variable in HLL persisting code | C++ warning cleanup in the persisted counter implementation. Rust merges sketches in memory. |
| `128fb0c` | Replace seqreader with fast_reader | Rust shares one record reader between build, estimate, mask and classify. It supports bounded batches and reports parser and I/O errors. |
| `4872cc0` | Replace seqreader with fast_reader in CMakeLists | C++ build system only. Changes the CMake reader source list. |
| `320c547` | Keep unique-minimizer tags through intermediate merges | Ported minimum-hit-group handling, retention of tags through unclassified intermediate merges, and counting of all tagged positions. |
| `f1c21a3` | Count every tagged position as a hit group when merging | Ported minimum-hit-group handling, retention of tags through unclassified intermediate merges, and counting of all tagged positions. |
| `66e6a2d` | Check --minimum-hit-groups with three and four databases as ordinary tests | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `3850d74` | Merge branch 'fix/mhg-three-db' | Wrapper merge resolution covered by multi-database tagged-hit accounting. |
| `a955dd5` | Fix the format and naming of classify's output spill files | Rust uses a bounded ordered pipeline and writes final records directly. It does not expose the upstream temporary spill-file format. |
| `92667b8` | Check classify's output spill files in the end-to-end suite | Rust uses a bounded ordered pipeline and writes final records directly. It does not expose the upstream temporary spill-file format. |
| `e1a819d` | Merge branch 'fix/output-spill-reader' | Classifier conflict resolution concerns C++ temporary spill output. Rust writes bounded ordered results directly. |
| `c26348f` | Match classify's confidence denominator in merge | The merge confidence denominator includes ambiguity and misses and excludes frame and mate separators. |
| `102f892` | Apply --confidence in the final merge of multi-database classification | Ported final-merge confidence with a default of zero. Verified filtered output and reports against RC2. |
| `92dbdec` | Check --confidence with three databases as an ordinary test | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `1316896` | Merge pull request #1054 from BenLangmead/fix/merge-confidence | Merge reviewed with its component commits. No separate combined source changes. |
| `9330b20` | Run merge serially when OpenMP provides only one thread | Rust supports single-threaded merges and Rayon workers. No OpenMP dependency. |
| `b376480` | Merge pull request #1059 from BenLangmead/fix/merge-without-openmp | Merge reviewed with its component commits. No separate combined source changes. |
| `dddcfb0` | Fix multi-database --classified-out and --unclassified-out in k2 | Multi-database sequence outputs write both mates when applicable and preserve original headers and qualities. Verified against RC2. |
| `71e8f28` | Check multi-database --classified-out and --unclassified-out in the end-to-end suite | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `579cd2c` | Merge pull request #1057 from BenLangmead/fix/partitioned-seqout | Wrapper merge resolution covered by paired classified/unclassified outputs and header preservation. |
| `477d356` | Make k2 exit nonzero when classify or merge fails | Classify and merge commands propagate input, output and report errors and exit nonzero. |
| `29e3e26` | Check that k2 reports failing classify and merge runs in the end-to-end suite | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `2823f54` | Merge pull request #1056 from BenLangmead/fix/k2-exit-status | Wrapper merge resolution covered by nonzero exit status for classify and merge failures. |
| `370c66b` | Reject --quick when classifying against more than one database | Ported rejecting multi-database quick mode, names in merged output, and zero-count report rows. |
| `813f33b` | Fix --use-names formatting in multi-database merge output | Ported rejecting multi-database quick mode, names in merged output, and zero-count report rows. |
| `18548aa` | Pass --report-zero-counts to merge in multi-database mode | Ported rejecting multi-database quick mode, names in merged output, and zero-count report rows. |
| `72157eb` | Check multi-database --quick, --use-names and --report-zero-counts in the end-to-end suite | Upstream regression coverage. Rust has an offline multi-database integration test and was compared separately with RC2 on two, three and four partitions. |
| `12f5b87` | Merge pull request #1055 from BenLangmead/fix/multidb-options | Wrapper and merger integration covered by names, zero counts, and rejecting multi-database quick mode. |
| `85070e8` | Update documentation for 2.18.0-RC1 | Upstream release documentation. The Rust README documents the RC2 translation target and preserves the original benchmark revision. |
| `deb3811` | Fix k2 merge-classifications failing with AttributeError | Ported saved-result merging with the upstream minimum of two hit groups for records unclassified in every input. |
| `8e35df5` | Merge branch 'fix/merge-classifications' | Wrapper merge resolution covered by the saved-result merge entry point. |
| `e041700` | Reduce classify's memory usage | Covered by batched lookups, compact hit runs, reusable scratch state and bounded ordered output. Rust streams final output directly. |
| `9e1d5c3` | further reduce space usage by RLE taxa, fix quick mode and fix bugs | Ported run-length hit lists and quick-mode stopping. The public Rust single-read API retains its positional hit-list representation. |
| `2b94643` | Fix undefined behavior | Lookup and report state is local to each Rust read, with reusable worker buffers and no references to previous read state. |
| `afaa1ed` | Quick mode test changes | Upstream expected quick-mode and whitespace output updates. Rust tests pin the final RC2 behavior with the later threshold-hit fix. |
| `0903ffd` | Update quick mode outputs and reports | Upstream expected quick-mode and whitespace output updates. Rust tests pin the final RC2 behavior with the later threshold-hit fix. |
| `68773db` | handle authenticated proxy | Rust HTTP requests use ureq environment proxy configuration, which supports proxy credentials. |
| `2975582` | Merge pull request #1064 from EricDeveaud/master | Merge reviewed with its component commits. No separate combined source changes. |
| `e54d6cb` | Add fast_reader.h dependency to estimate_capacity.o and build_db.o | C++ build system only. Corrects Makefile header dependencies. |
| `84b10c0` | Fix issues 1,2,4,6 discovered in #1061 | Ported full original headers and trimmed hit lists. Rust closes input files by ownership, propagates I/O errors, and handles file and stream input through the same bounded reader. |
| `3e708eb` | Remove trailing whitespace from test results | Upstream expected quick-mode and whitespace output updates. Rust tests pin the final RC2 behavior with the later threshold-hit fix. |
| `010b96a` | Fix an issue causing k2 to not output entire sequence header when saving raw sequences during merge | Multi-database sequence outputs write both mates when applicable and preserve original headers and qualities. Verified against RC2. |
| `4a4e47a` | Remove output buffers and queue left unused by spill-file output | Rust uses a bounded ordered pipeline and writes final records directly. It does not expose the upstream temporary spill-file format. |
| `79efb24` | Merge pull request #1069 from tfenne/tf_remove_unused_output_buffers | Merge reviewed with its component commits. No separate combined source changes. |
| `8b15021` | Construct MinimizerLookups per read | Lookup and report state is local to each Rust read, with reusable worker buffers and no references to previous read state. |
| `2ab7bdd` | Stop quick mode at the hit that reaches --minimum-hit-groups | Ported the early exit and confidence accounting for the threshold hit. |
| `40a4f46` | Skip hit-list compaction for a read with no minimizers | Already covered by Rust hit-list formatting on an empty list. |
| `fd21740` | Create report counters once per read rather than per hit | Lookup and report state is local to each Rust read, with reusable worker buffers and no references to previous read state. |
| `e469278` | Merge pull request #1066 from tfenne/tf_classify_report_counters | Classifier integration covered by per-read reporting and local lookup state. |
| `198e5ee` | List fast_reader.o as a prerequisite of build_db | C++ build system only. Corrects Makefile object prerequisites. |
| `7e83ad0` | Hand out no block of blank lines from LoadRecords | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `26364d1` | List fast_reader.o as a prerequisite of build_db | C++ build system only. Corrects Makefile object prerequisites. |
| `55aabe2` | Merge pull request #1068 from tfenne/tf_fix_makefile_build_db | Merge reviewed with its component commits. No separate combined source changes. |
| `c76d327` | Hand out no block of blank lines from LoadRecords | Covered by record-based batches in the Rust reader. It grows for long records, reuses its buffer, and discards trailing blank lines. |
| `d4588c0` | Merge pull request #1067 from tfenne/tf_fix_fifo_trailing_blank | Merge reviewed with its component commits. No separate combined source changes. |
| `501dad0` | Optimize ResolveTree path scoring and confidence fallback | Ported ancestor-path scoring and confidence fallback. Compared with exhaustive scoring. |
| `ed78886` | Merge pull request #1063 from sleepinlava/perf/resolve-tree-linear | Classifier integration covered by ancestor-path and confidence fallback differential tests. |
| `8d0e7ad` | Update documentation for v2.18.0-RC2 | Upstream release documentation. The Rust README documents the RC2 translation target and preserves the original benchmark revision. |

## Follow-up review and intentional differences

- Live classification and saved merges validate parent assignments across all input taxonomy dumps before opening output files. Saved merges also reject mismatched read identifiers and lengths to prevent unrelated rows from being combined.
- Classification supports implicit stdin and append-mode `--log`. The two paired input layouts are mutually exclusive. A mismatched quality length preserves the record, applies masking only to measured bases, emits FASTA for that record, and returns status 65 after processing the input.
- Single-database inspection includes the RC2 header. Partitioned percentages use RC2's division-before-multiplication order. Partitioned MPA and metadata-only inspection preserve separate database sections because applying RC2's standard percentage rewrite to these formats loses data or fails.
- RC2 parses `--merge-policy` but does not apply the choice. Rust implements the documented first and last classified choices in database order and retains the combined hit list. The default continues to resolve merged hits.
- The Rust reader uses 64-bit unsigned operations for 40-bit cells, including keys wider than 32 bits. The builder retains a minimum of nine taxon-ID bits for RC2 compatibility. The RC2 key truncation was reproduced independently and reported upstream.
- Native Rust daemon operation remains independent. Interoperation with the upstream daemon is outside the translation scope.

## Second review

- The sequence reader replays the compression signature even when a pipe fragments it. Leading comments cannot introduce spurious reads. The reader reports invalid initial text through `finish()`.
- In-memory batches pair adjacent reads, use the index type to select translated search, and mask low-quality bases. `ClassifyDb::try_classify` validates pairing. The existing infallible API processes an unmatched final record singly. Multi-database sequence output continues to route each record according to its own call even when names repeat.
- Deterministic builds insert each sorted zone once and copy only the active subblock into the scanner. Prepared builds truncate fractional capacity estimates to match RC2.
- Missing options, incomplete taxonomies, report write failures and BLAST flush errors propagate to the caller. Options and taxonomy files use explicit little-endian fields. Both taxonomy read modes check section sizes before decoding. The Rust scanner uses bounds-checked indexing. Unused FIFO daemon helpers have been removed.
- Explicit mapping prefetch returns OS errors. Huge pages remain an optional hint, with normal pages as the fallback.

## Third review

- Read-only hash mappings use the same file handle for the header and cells. Snapshot writes replace regular files atomically, so saving over a mapped path leaves existing readers intact. Replacing a writable mapping checks for flush errors first.
- Builders retry only stale expected values. The fallible insertion API reports read-only tables, invalid values and capacity exhaustion.
- Prepared builds refresh stale taxon maps and follow redirects in `merged.dmp`. They report unresolved accessions and obsolete taxon IDs. An empty download cannot replace an existing library.
- Standalone `dump_table` writes to the existing stdout stream. RC2 can truncate prior redirected output when it reopens the descriptor. Rust keeps both the header and the report.
- The parser handles blank CRLF lines and ignores embedded markers between FASTQ records. The in-memory and file classifiers preserve every translated frame separator, including adjacent ones. Standalone `classify` accepts grouped flags, attached option values and `--` and rejects missing values. The top-level CLI reports the Cargo version.

## Fourth and fifth reviews

- These reviews introduced a full-window ambiguity rule. The later RC2 compatibility change below supersedes it.
- Subrange scans use the intended sequence offsets. Builders preserve UTF-8 headers and secondary identifiers. Reports retain 64-bit taxon IDs.
- The CLI and fallible library calls report invalid scanner lengths, incompatible taxonomy references and malformed BLAST blocks. Nucleotide FASTA headers exclude the C string terminator.
- Unix mappings use shared or exclusive advisory locks. External writers must respect those locks. Rebuilds and downloads restore previous files after ordinary publication failures. A crash during a series of renames can still interrupt publication.
- Classification opens its output streams on the first valid fragment. Saved merges stage their output through validation and support logs and summaries.

## Sixth review

- Shared locks cover buffered and mapped database reads on Unix. Writers lock regular files before truncation, including hard-linked aliases. Failed upgrades attempt to restore the previous read mapping.
- Inspection validates table taxon IDs and scanner options before writing reports, ignores internal staging directories, and accepts `--log`. Unknown taxon lookups return empty names and ranks. Child lookups respect the parent and output buffer bounds.
- Multi-database classification merges compatible taxonomy dumps. Shared taxa use the first supplied name and rank. Conflicting parents, invalid saved rows and overflowing report totals return errors. Mate validation recognizes terminal `/1` and `/2` suffixes in order.
- Sequence input accepts an initial UTF-8 byte order mark. DUST breaks runs at uracil and stages regular output files. DNA shorter than one codon yields six empty translation frames.
- Downloads reject partial assemblies and failed requests. Prepared builds check sequence and taxonomy modification times. GTDB publication rolls back installed partitions on ordinary rename failures.

## Seventh review

- Classification checks input and output aliases and opens all per-read streams before truncating regular files. An invalid paired output template now leaves existing output intact and returns status 65, verified against RC2.
- Fallible in-memory classification checks mate pairing, scanner compatibility and option ranges. Callers can use `MinimizerScanner::try_new` to handle invalid dimensions.
- Direct hash updates validate the key and probe position. Oversized mapping requests fail before changing the current mapping or file size.
- HyperLogLog counting checks overflow, histogram bounds and observation limits. Reports retain custom sketch precision and reject incompatible sketches before writing.
- Standalone builds stage regular files and support rollback on ordinary publication errors. Build and capacity checks cover invalid taxa, empty or unmatched inputs, incomplete GTDB records and arithmetic overflow.

## Eighth review and repeat checks

- Direct updates check probe reachability even when compact keys match. Binary taxonomy loading rejects invalid IDs and malformed string tables.
- `MMapFile` now keeps mappings and locks together in an opaque struct. Code matching the former enum variants must use the methods instead. Shared and exclusive locks also apply on Windows. External writers must leave live mappings unchanged.
- Classification and inspection check output and log paths against database files. Checks cover hard links, dangling symlinks, and redirected standard streams. A shell can still truncate files before starting Kraken.
- FASTQ parsing rejects missing separators and preserves empty records. Saved merges check mate boundaries and position counts. Five classification modes matched RC2 byte for byte on 500 unambiguous reads.
- Prepared builds refresh mappings after taxonomy redirects change. GTDB selection accepts release-tagged and normalized archive names. Invalid lineages, incomplete downloads and counter overflow return errors.
- Protein BLAST v5 conversion reads the LMDB field and ASN.1 headers, honors taxon prefixes and validates sequence terminators. Nucleotide buffers grow from checked record lengths. BLAST conversion and DUST stage regular files before replacement.
- The final parallel review found no further major issues in the reviewed paths. Windows test targets passed a compile check. Runtime tests ran on Linux.

## Ninth review and repeat checks

- Same-file writable mapping resizes retain the lock while remapping. Failure triggers an attempt to restore the view and undo file growth. A completed shrink cannot recover discarded bytes if remapping then fails.
- Report traversal uses an explicit stack for deep trees. Infallible counters saturate at the maximum representable count. Six dump modes matched RC2 byte for byte.
- Saved merges check the expected positions in each mate and reading frame. Fallible in-memory calls reject mismatched quality lengths and unexpected mates.
- Cleaned databases can merge using binary taxonomies. Tests verified live and saved results after cleaning one partition and both partitions, including databases with dumps at the root.
- Prepared builds check index settings, hash layout and input metadata before reuse. The new `.kraken-build-inputs` record tracks additions, removals, sizing settings and the effective taxon map. Changes that preserve file size and modification time may go undetected.
- Malformed lookup rows, selected GTDB metadata fields and taxonomy redirects now produce errors. Independent follow-up reviews found no further major issues in the reviewed paths.

## Tenth review and repeat checks

- Standalone help returns success. The library CLI dispatcher returns a status on parse errors without terminating its caller. Diagnostic write failures propagate through build, conversion and download paths.
- Classification checks report and counter dump destinations before truncating per-read files, including on empty input. Saved merges stage regular reports and calls together. Stream writes and process crashes remain outside the rollback guarantee.
- Either mate can come from standard input once. Readers reject invalid UTF-8 headers and non-ASCII sequence or quality bytes. Index parsing rejects partial numeric fields while accepting complete legacy layouts.
- DUST scores and coordinates use wider integers. Six masking comparisons matched RC2 byte for byte. The public estimate helper now returns an I/O result for invalid dimensions and missing buckets.
- Standalone builds protect redirected input and reset stale subsampling thresholds. In a small-subblock test RC2's deterministic path counted partial windows. Rust retained full-window behavior, matching the RC2 fast path.
- Classification output, reports and counter dumps matched RC2 byte for byte on 100 synthetic reads. Independent repeat checks found no further major issues in the reviewed paths.

## Eleventh review and repeat checks

- Saved merges check taxonomy parent relationships against the index. Fallible in-memory classification checks for non-ASCII sequence and quality bytes.
- BLAST conversion validates ASN.1 framing and integer ranges, preserves 64-bit GI values, and renders local, legacy, patent and name-only identifiers. GI-only records keep a FASTA identifier. Lookup reads the first mapping in headerless tables.
- GTDB import handles split gzip signatures, rejects conflicting assignments and missing required metadata, and selects FASTA members by sequence type. Prepared builds report broken library links, ambiguous partition numbers and incompatible downloaded libraries.
- Downloads validate library options before creating directories, reject empty required taxonomy files, and protect the shared preliminary map when switching sequence types. Plasmid downloads use a sorted RefSeq manifest and verify available catalog checksums. Nucleotide downloads use DUST by default with a `--no-masking` option. Protein downloads remain unmasked.
- A local fixture covered manifest ordering, accession mapping and checksum rejection. Live NCBI downloads and Windows runtime behavior were outside these checks.

## Twelfth review and repeat checks

- The sequence reader reports compression probe failures, dangling headers, embedded NULs and unexpected text between FASTQ records. Masking limits batches to 64 records or the first whole record reaching 8 MiB, with the record limit raised for larger worker pools. One very large record can exceed the byte budget.
- Prepared builds compare saved map inputs even when part of an index is missing. Library traversal follows directory links and reports cycles. Taxonomy redirects and conflicting per-sequence mappings are validated before publication.
- Downloads and builds share the same FASTA ID boundaries, including control-A aliases and nonbreaking spaces. Lookup preserves hash-prefixed targets. Estimation rejects non-ASCII sequences. Thread counts above Rayon's limit and oversized maximum capacities are rejected.
- Partition discovery reports incomplete child indexes. Inspection checks hash occupancy during counting and prints one unclassified row for the combined report. Nested relative database names work through the database search path.
- Masking and capacity estimation matched RC2 byte for byte on 90 synthetic records totaling nine million bases. Inspection with zero counts matched RC2 via a pipe. When stdout was redirected directly to a regular file, RC2 lost its seven metadata lines. Rust retained them and all taxon rows matched.
- Independent repeat reviews found no further major issues in the reviewed paths.

## Thirteenth review and repeat checks

- Saved merges validate calls and ordinary and tagged hits against the corresponding partition. Pair-order checks reject empty IDs and repeated explicit mate suffixes. Classification reads mates together and bounds batches at whole fragments.
- Paired Unix FIFO inputs open nonblocking and drain whichever pipe is ready. A backlog over 1 MiB spills to temporary storage. Tests on Linux exercised both writer orders with both writers open and with one complete record sent before opening the other pipe. A separate reverse-order run used two 1.2-million-base mates.
- GTDB installation checks for existing indexes at the destination and in its children. The download staging path stays separate even when the database is named `assets`. Release fallback uses the first version line. Malformed lineage components and missing scientific names for marked nodes return errors.
- Hash snapshots reject zero capacity and handle symlinks to new files. `CompactHashCell::populate` now returns an I/O result for invalid widths, keys or values without changing the prior cell.
- Cross-reviews found no further major issues in the reviewed paths. After the full suite, final Unix FIFO changes passed the targeted FIFO test and seven classification integration tests.

## Fourteenth review and repeat checks

- Deterministic builds collect subblock minimizers in parallel and insert them in a fixed order. Both build modes reuse one worker pool across input files. Inspection honors the requested worker count for large tables.
- Prepared builds track block size, detect dangling library links and include preliminary maps whose filenames contain non-UTF-8 bytes. The revised input record triggers one rebuild for an older prepared database with its library present.
- Taxonomy parsing rejects conflicting scientific names within a dump while retaining the first partition's name across dumps. Report writers check that counts fit the denominator before truncating a file.
- File classification honors the configured report path when no override is given. Fallible in-memory classification rejects zero-capacity tables and embedded NULs. The estimation helper also rejects NULs.
- On a two-record synthetic fixture with 150,000 cells, the 32-bit and 40-bit hash tables, binary taxonomies and inspection reports matched byte for byte between one-worker Rust, two-worker Rust and two-worker RC2. Independent cross-checks found no further major issues in the reviewed paths.

## Fifteenth review and repeat checks

- Saved merges validate read identifiers and require evidence in the called clade. They restore empty reading frames when RC2 combines adjacent frame separators, then check the position counts for each mate.
- Explicit stdout paths and links preserve append redirects. Classification checks for streams sharing stdout before opening outputs, including expanded paired filenames.
- Build and estimation bound batches by payload bytes and record count and release excess buffers between blocks. Masking rejects bytes that could break FASTA structure.
- BLAST conversion checks ambiguity lengths, protein offsets, sentinel bytes, protein codes and FASTA headers before publishing regular files. Both accession lookup paths validate malformed rows. Lookup and building preserve a literal `#` identifier in tab-delimited mappings.

## Sixteenth review and repeat checks

- Single-database classification discovers partitions in the directory chosen by the wrapper. An explicit path bypasses the database search path. Multi-database lists, inspection and merging retain the k2 search order.
- On Unix a paired reader can drain piped stdin while waiting for a named FIFO in either mate position. The file reader rejects missing sequence IDs. Strict in-memory classification also rejects missing IDs and ASCII whitespace in the ID field.
- Downloaded assembly, plasmid and GTDB FASTA records are checked before adding synthetic identifiers or publishing a library. Sequence lines reject non-ASCII bytes, whitespace and record markers.
- Taxonomy loading rejects scientific names containing report separators and verifies the sequential scientific name offsets written by RC2. The tests cover buffered and memory-mapped loading.
- Parallel cross-reviews found no further medium or higher issues in the changed paths.

## Seventeenth review and repeat checks

- Paired classification reports a hard first-mate read error without waiting for the second compression signature or an idle second FIFO. Clean EOF still checks for extra mates and propagates second-input errors.
- Output checks identify shared Unix FIFOs through hard links and redirected descriptors. Masking rejects stdout aliases of the input and invalid sequence bytes that wrapping could turn into new records. Regular in-place masking remains supported.
- Cleanup checks index links in the database and child directories before removing intermediate files, including links that pass through a directory scheduled for deletion.
- Saved merging validates read IDs consistently with strict in-memory classification and limits each batch to 128 reads or 3 MiB of input, finishing the current read across all partitions.
- Repeat cross-reviews found no further medium or higher issues in the changed paths. The original intermittent broken pipe from the previous review remains unexplained.

## Eighteenth review and repeat checks

- Prepared builds follow RC2's 16,384-byte block default, automatic subblock sizing and thread environment setting. They accept `--sub-block-size` and `--minimum-bits-for-taxid`. Changing the default block size triggers a rebuild for cached databases with their library present.
- Classification and inspection check that hash values can represent the local taxonomy before reading hits. Writing a rootless taxonomy fails before opening its destination.
- The reader waits for nonblocking Unix stdin without changing descriptor flags and rejects a FASTQ separator inside a FASTA record.
- Saved merging opens all named pipes before probing compression and rejects duplicate pipe identities. The shared reader reclaims consumed queue storage when a pipe stays ahead. Tests cover three pipes, spill to disk, and sustained backlog.
- Parallel cross-reviews found no further medium or higher issues in the changed paths.

## Nineteenth review and repeat checks

- Prepared builds accept RC2's inclusive partition ranges, including open ends and spaces. `--max-db-size` accepts bytes, decimal and binary units and converts to whole cells with overflow checks.
- Prepared and GTDB builds support append logs. Path checks protect local release assets, index files, source libraries, maps and taxonomy dumps, including sibling partitions and linked files.
- Single- and multi-database classification flush per-read and sequence writers between files or pairs. A write failure stops processing before the next input opens.
- BLAST conversion reads the v4 and v5 index layouts and their 64-bit little-endian volume lengths. Checks against the NCBI writer identified a truncating byte-order error in RC2. The converter checks decoded lengths and final offsets before publishing regular output.
- Repeat cross-reviews found no further medium or higher issues in the changed paths.

## Twentieth review and repeat checks

- Inspection honors the wrapper database and thread defaults. Database search stops on filesystem errors that could otherwise select another database of the same name.
- Classification, inspection and saved merges protect standard maps, taxonomy dumps, build metadata and shared partition files from output and log collisions. Checks include hard links and standalone commands using relative index names.
- The `kraken2 blast2fasta` command accepts both nucleotide and protein indexes. The standalone nucleotide converter retains its original interface.
- Downloads preserve symlinks, stage regular file writes, and report stream errors. FASTA map extraction accepts embedded taxon tags and rejects invalid or conflicting numbers within a single identifier.
- Repeat reviews found no further medium or higher issues in the changed paths. The Windows GNU test targets passed a compile check.

## Twenty-first review and repeat checks

- Staged writes check write access to existing regular files and preserve access modes across grouped replacements. Directory-only paths fail before publication. Newly created merge and library files follow the process umask. Grouped publication refuses to replace symlinks. Download staging reports invalid path encoding and checks for conflicting compressed and nested inputs, case variants and dangling links that would activate a second library mode.
- `clean --log` appends progress and logical byte totals. It checks log destinations against retained partition inputs and files scheduled for removal. Cleanup refuses to break links to shared maps and taxonomy dumps or expose an incomplete pair of flat dumps. It checks retained top-level links needed during partition discovery.
- An incomplete local index fails before discovery can select a backup directory. A partition parent can still supply a shared taxonomy. Classification, inspection and saved merges reject output and log paths that would introduce incomplete sibling indexes, including through directory links.
- Two consecutive rounds of parallel static review with three reviewers each found no remaining medium or higher issues in the reviewed paths.

## Release performance checks

- The updated lockfile keeps `ureq` at 3.3.0. The unused `noodles` dependency was removed.
- The classifier reuses input and result buffers, groups short reads for worker reuse and avoids division on each linear probe. A streaming path handles five-candidate DNA windows. Tests compare it against the general scanner, including ambiguous bases, seed masks, short sequences and legacy indexes.
- All existing input checks remain enabled. The [paired-read benchmark](BENCHMARKS.md) records the validation experiment and all timed runs. The optimization preserved the previous Rust output for all five million pairs.

## RC2 ambiguity compatibility

When `k > l`, RC2 resumes after `k - 1` consecutive clean bases. The first recovered window excludes the candidate spanning the ambiguous base. When `k == l`, the sole candidate must be clean. On NC_007375.1 the N at zero-based offset 1325 therefore produces `A:34` for `k=35`, `l=31`. The integration test compares the original reference directly.

To recover the previous rule, see [commit b3ee4e5](https://github.com/henriksson-lab/kraken2-pure-rs/commit/b3ee4e53984b6e4b7b115c13cee22461f9a0981b). Both `MinimizerScanner::is_ambiguous` and `classification_windows` in `src/minimizer.rs` required all `k` bases to be clean. That version reported `A:35` and adjusted the expected hit list in `tests/integration_test.rs`.

## Verification

- The Rust suite passed 266 unit tests, 30 integration tests, and three doctests with the reference checked out at the target revision.
- The library passed an i686 Linux compile check using Zig for native dependencies. Runtime tests ran on x86-64 Linux.
- Split-header stdin tests passed for gzip, bzip2 and xz. Standalone `-F` output, `-d` dumps and reports matched RC2 byte for byte with sparse and dense sketches. A deterministic build spanning multiple subblocks produced an identical 24,000-cell hash table.
- Differential checks against the RC2 C++ build matched 32-bit and 40-bit database classifications and reports with buffered and memory-mapped input. Checks also matched single-database inspection in four modes, standard partitioned inspection, plain and paired classification across two to four databases, and saved-result merging. RC2 aborted on one very short paired-read fixture that Rust processed successfully.
- GTDB builds and classification passed against a local release mirror with synthetic assemblies, including representative selection, partitioning, and top-level maps. The live GTDB service was outside this verification.
- An optimized synthetic run with 250,000 reads, 37.5 Mbp, a 24 MB buffered hash table, and four workers produced identical classification output. Across three timed runs with output suppressed, Rust took a median 0.56 s and 56.2 MiB peak RSS. RC2 C++ took a median 0.78 s and 72.4 MiB peak RSS.

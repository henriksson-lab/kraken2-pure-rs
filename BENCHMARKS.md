# Paired-read classification benchmarks

## Kraken 2.18.0-RC2 and Rust 0.3.0

Measured on 2026-12-21 using the standalone `classify` binaries from [upstream RC2](https://github.com/DerrickWood/kraken2/commit/8d0e7ad9429c08cb60840fc63b8f0c5c901af449) and this release with its updated lockfile. Each run processed five million read pairs against the same small reference database. The table shows medians of three trials per program and thread count. The percentage is the change in elapsed time relative to C++.

| Threads | C++ wall time | Rust wall time | Rust time vs. C++ | C++ peak RSS | Rust peak RSS |
|---:|---:|---:|---:|---:|---:|
| 1 | 116.57 s | 121.16 s | +3.9% | 25.00 MiB | 3.12 MiB |
| 4 | 30.46 s | 38.77 s | +27.3% | 90.29 MiB | 3.44 MiB |
| 8 | 16.26 s | 24.64 s | +51.5% | 176.00 MiB | 3.75 MiB |

C++ completed this workload faster at each thread count. Rust used less peak resident memory. At four threads Rust used 3.44 MiB versus 90.29 MiB for C++, while taking 8.31 seconds longer. Peak RSS covers the whole process, including the small index. Larger indexes may change the memory comparison substantially.

### Individual trials

| Threads | Program | Wall times (s) | Peak RSS (KiB) |
|---:|---|---|---|
| 1 | C++ | 116.31, 116.57, 116.62 | 25600, 25280, 25600 |
| 1 | Rust | 121.16, 126.43, 114.19 | 3200, 3200, 3200 |
| 4 | C++ | 30.46, 36.12, 28.41 | 92496, 92056, 92456 |
| 4 | Rust | 42.20, 38.77, 37.70 | 3520, 3520, 3520 |
| 8 | C++ | 16.26, 20.36, 15.02 | 180672, 179176, 180228 |
| 8 | Rust | 24.64, 82.52, 23.10 | 3840, 3840, 3840 |

The thread order rotated between trials. The two programs ran sequentially at each setting, alternating which ran first. All 18 timings are included. The second eight-thread Rust trial took 82.52 seconds, more than three times either of its other trials. It used 203.39 CPU seconds over 82.52 wall seconds, averaging about 2.5 CPUs. Host contention may have contributed. The measurements do not establish the cause.

## Output comparison

Separate four-thread runs wrote the complete per-read output to disk. All 5,000,000 rows matched in order for classification status, read ID, taxon ID and mate lengths. Both programs classified 444 pairs. The small reference database and low hit rate limit how well these timings generalize to larger databases.

Of the five million rows, 4,993,463 were byte-identical. The remaining 6,537 differed only in the hit list. In 6,027 pairs the first mate differed. In 510 pairs both mates differed. Every affected mate contained exactly one `N` at the second base. For 35-base windows, the first two windows contain that base. Rust reports `A:2 0:115` and RC2 reports `A:1 0:116`. This is the [documented ambiguity correction](UPSTREAM_UPDATE_LEDGER.md). The comparison used the original output from both programs.

| Four-thread output | SHA-256 |
|---|---|
| C++ RC2 | `226edc173dfa4d048b3992c7fe2344064d65765e01279d4175e1c2f43fc62f9b` |
| Rust 0.3.0 | `1801c6dc6a4702474ed047e725253812bc0f71b2c2c453248a0790a18bba327b` |

## Method

The input was the same local `fmock3` subset used in the earlier five-million-pair run. Each mate has 151 bases, for 1,510 Mbp total. The uncompressed FASTQ files are private and excluded from the repository. The index is the small [reference database](tests/reference) checked into this repository.

The shared Linux host had an Intel Xeon Gold 6138 with 20 physical cores and 40 hardware threads. Both programs ran with niceness 10 and the same 16-core affinity mask. Other workloads were active and the cores were not reserved. The file cache was left warm. Each timing includes process startup, database loading, input parsing and generation of per-read output. The timed commands sent that output to `/dev/null`.

The C++ build used GCC 11.4.0 with the upstream Makefile defaults, including `-O3` and OpenMP. Rust used rustc 1.98.1 and the locked release profile with LTO and one codegen unit. Both builds used generic x86-64 code generation.

To repeat the timing on Linux, supply the two local FASTQ paths and adjust the affinity mask for the host. Start from a clean checkout with the pinned submodule initialized.

```bash
git submodule update --init kraken2
make -C kraken2/src -j1 classify
cargo build --release --locked --bin classify

r1=.bench/fmock3_R1_5M.fastq
r2=.bench/fmock3_R2_5M.fastq
first=cpp
for order in '1 4 8' '4 8 1' '8 1 4'; do
  for threads in $order; do
    if [ "$first" = cpp ]; then
      set -- kraken2/src/classify target/release/classify
      first=rust
    else
      set -- target/release/classify kraken2/src/classify
      first=cpp
    fi
    for bin in "$@"; do
      printf '%s  %s threads\n' "$bin" "$threads"
      nice -n 10 taskset -c 0-12,16,18,19 /usr/bin/time -f '%e s %M KiB' \
        "$bin" -H tests/reference/hash.k2d -t tests/reference/taxo.k2d \
        -o tests/reference/opts.k2d -P -p "$threads" -O /dev/null "$r1" "$r2"
    done
  done
done
```

## Historical baseline

The previous README reported these results for upstream `e2dae1035468` (`v2.17.1-11-ge2dae10`) and an archived Rust release build. The run used five million read pairs, three interleaved trials per row, a 16-core affinity mask and the repository reference database. Both binaries wrote to `/dev/null`.

| Threads | C++ median | Rust median | Rust wall-time reduction |
|---|---:|---:|---:|
| `-p 1` | `82.58 s` | `62.09 s` | `25%` |
| `-p 4` | `21.53 s` | `18.21 s` | `15%` |
| `-p 8` | `11.69 s` | `17.19 s` | `-47%` |

The archived four-thread output matched byte for byte (SHA-256 `226edc173dfa4d048b3992c7fe2344064d65765e01279d4175e1c2f43fc62f9b`). An earlier four-thread run using 600,000 pairs recorded peak RSS of 187,568 KiB for C++ and 59,812 KiB for Rust. The 600,000-pair output hash was `2c8fa322800bf7c26784e913b655b7ac3a7a5a6684d0fd90962928c162bee658`.

These historical figures came from a separate session. Machine load and the upstream revision changed, so comparisons across sessions cannot isolate a change in the Rust code.

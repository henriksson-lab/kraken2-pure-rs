# Paired-read classification benchmarks

## Kraken 2.18.0-RC2 and Rust 0.3.0

Measured on 2026-12-21 using the standalone `classify` binaries from [upstream RC2](https://github.com/DerrickWood/kraken2/commit/8d0e7ad9429c08cb60840fc63b8f0c5c901af449) and Rust commit [b3ee4e5](https://github.com/henriksson-lab/kraken2-pure-rs/commit/b3ee4e53984b6e4b7b115c13cee22461f9a0981b), before the ambiguity compatibility change. Each run processed five million read pairs against the same small reference database. Each entry is the median of three trials. Speedup is C++ median wall time divided by Rust median wall time.

| Threads | C++ wall time | Rust wall time | Speedup | C++ peak RSS | Rust peak RSS |
|---:|---:|---:|---:|---:|---:|
| 1 | 134.23 s | 54.27 s | 2.47× | 24.69 MiB | 3.75 MiB |
| 4 | 29.49 s | 15.76 s | 1.87× | 90.14 MiB | 6.25 MiB |
| 8 | 15.16 s | 9.29 s | 1.63× | 176.00 MiB | 6.25 MiB |

Rust finished faster at all three thread counts on this workload. At eight threads it saved 5.87 seconds per five million pairs. The small index makes peak memory a secondary consideration here. Larger databases can change the relative costs of scanning, hash lookups and I/O.

### Individual trials

| Threads | Program | Wall times (s) | Peak RSS (KiB) |
|---:|---|---|---|
| 1 | C++ | 147.24, 134.23, 110.05 | 25280, 25280, 25600 |
| 1 | Rust | 61.46, 54.27, 50.35 | 3840, 3840, 3840 |
| 4 | C++ | 29.85, 29.09, 29.49 | 92308, 92732, 91980 |
| 4 | Rust | 18.12, 15.30, 15.76 | 6400, 6400, 6400 |
| 8 | C++ | 15.16, 14.40, 16.69 | 180452, 178764, 180228 |
| 8 | Rust | 8.82, 9.29, 10.07 | 6400, 6400, 7040 |

The thread order rotated between trials. The two programs ran sequentially at each setting, alternating which ran first. All 18 timings are included. The host was shared. For example, the C++ single-thread times ranged from 110.05 to 147.24 seconds. Treat the ratios as measurements of this session.

### What changed

The [initial dependency refresh](https://github.com/henriksson-lab/kraken2-pure-rs/blob/b1677ff3a202c378fdf6857e5e9744c2b5856dc8/BENCHMARKS.md) measured Rust medians of 121.16, 38.77 and 24.64 seconds at one, four and eight threads. After that run, the Rust classifier began reusing read buffers and worker storage, advancing linear probes without division, and using a rolling minimum for the common five-candidate DNA window. Other window sizes, legacy reverse complements and protein inputs use the general scanner. The table above compares the revised implementation with fresh RC2 runs.

As a separate check, three interleaved four-thread trials on 600,000 pairs gave a median of 5.54 seconds for the initial Rust build and 6.09 seconds for an experimental build omitting the extra ASCII and NUL checks. Removing those checks showed no speed benefit in that experiment. The release keeps validation enabled. The optimized Rust output matched the original Rust output byte for byte on all five million pairs.

## Output comparison

Separate four-thread runs wrote the complete per-read output to disk. After Rust adopted RC2’s ambiguity handling, all 5,000,000 rows matched byte for byte, including hit lists. Both programs classified 444 pairs. The small reference database and low hit rate limit how well these timings generalize to larger databases.

The timed Rust revision (`b3ee4e5`) agreed on every taxon assignment but differed in 6,537 hit lists. Every affected mate had a single `N` at the second base. That revision reported `A:2 0:115`. Rust and RC2 now both report `A:1 0:116`. The [update ledger](UPSTREAM_UPDATE_LEDGER.md#rc2-ambiguity-compatibility) describes the previous rule.

| Four-thread output | SHA-256 |
|---|---|
| C++ RC2 and Rust after the compatibility change | `226edc173dfa4d048b3992c7fe2344064d65765e01279d4175e1c2f43fc62f9b` |
| Rust at `b3ee4e5` | `1801c6dc6a4702474ed047e725253812bc0f71b2c2c453248a0790a18bba327b` |

## Method

The input was the same local `fmock3` subset used in the earlier five-million-pair run. Each mate has 151 bases, for 1,510 Mbp total. The uncompressed FASTQ files are private and excluded from the repository. The index is the small [reference database](tests/reference) checked into this repository.

The shared Linux host had an Intel Xeon Gold 6138 with 20 physical cores and 40 hardware threads. Both programs ran with niceness 10 and the same 16-core affinity mask. Other workloads were active and the cores were not reserved. The file cache was left warm. Each timing includes process startup, database loading, input parsing and generation of per-read output. The timed commands sent that output to `/dev/null`.

The C++ build used GCC 11.4.0 with the upstream Makefile defaults, including `-O3` and OpenMP. Rust used rustc 1.98.1 and the locked release profile with LTO and one codegen unit. Both builds used generic x86-64 code generation.

To repeat the timing on Linux, supply the two local FASTQ paths and adjust the affinity mask for the host. Use a clean checkout of `b3ee4e5` to reproduce the timed revision.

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

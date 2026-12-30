# Peak RSS of anchor subtraction

Run from the proof repository on Linux or macOS with Python 3.9+, Rscript
and Matrix. Supply a trusted local checkout of [the target Seurat source](https://github.com/hyein-cbio/seurat/blob/e8dfbdcc227b84994b8e98991c888e6b77087dfc/R/integration.R).
The worker parses R/integration.R and evaluates only the two named function
definitions. This tests the actual subtraction and join bodies in a minimal
Matrix session. It excludes the rest of Seurat, including upstream residual
generation. The width calculation models this revision. Recheck it and the
functions' dependencies before using another revision.

```sh
python3 verification/test_peak.py
python3 verification/peak.py /path/to/seurat --budget-mib 2048 --plan
python3 verification/peak.py /path/to/seurat --budget-mib 2048 --trials 3 > peak.csv
```

Review planned rows before running. The default grid crosses 10,000 anchor
pairs and 400 features with 5% and 95% storage, 0% and 75% repeats, and
widths 16 and 100. Use --density 1 for fully populated CSC inputs. Each side
has as many source rows as pairs. Each column has round(rows * density)
random stored positions (minimum one) with Gaussian values. Each anchor
vector independently selects round(rows * (1 - repeat_rate)) distinct names
(minimum one), fills the balance by resampling them, and shuffles. Repeats
refer to reused cells per side, not duplicate pairs. Matrix draws do not
depend on repeat rate. Anchor draws use a separate seed independent of
density. Trial seeds start at 42 and are paired across methods.

Each trial starts a fresh R process for the original indexed difference and
one per requested shard width. A triplet limit of 2 * rows * requested_width
forces splitting. Effective width also respects Seurat's 64M position cap.
Hold all other factors fixed when comparing rows. Compare medians across
trials on the same machine. The direct method always runs first, so cache
and system load can affect timings.

- peak_rss_bytes is the OS high-water mark for that child via wait4
  (Linux KiB converted to bytes, macOS bytes). It includes startup, input
  construction, subtraction, reassembly and uncompressed RDS export. A
  setup peak can hide differences. This is neither incremental RSS nor
  cumulative allocation as in [the assembly benchmark](benchmark.md).
- elapsed_s times just the direct expression or entire SubtractAnchorPairs
  call after gc(), including any lazy dispatch and in-call GC. Zero can
  reflect clock resolution.
- The controller compares complete version-2 RDS files byte for byte in
  1 MiB chunks, including CSC slots and dimnames. Allow temporary disk for
  two outputs. A mismatch or worker error gives nonzero exit. A skipped
  reference leaves equality unchecked. Check status and equality even on
  exit zero. Skips and plans carry no measurements.

## Admission estimates

The mandatory per-worker budget is in MiB. The estimate reserves 512 MiB
for runtime, four copies each of input payloads and a fully populated
output, 128 bytes per active shard position for scratch, 1 KiB per row
and feature for metadata, and 4 KiB per block. CSC payloads assume 8-byte
values and 4-byte indices. These margins are heuristics, not empirical
bounds. Rows over budget are skipped before spawning R. A measured overrun
stops subsequent work even if the worker fails or its report is malformed:
the error row retains the peak from wait4. On SIGINT or SIGTERM the controller
kills and reaps its active worker before removing temporary files. Use a machine
with headroom or an external memory limit for hard enforcement. No estimate
guarantees a particular RSS.

The controller conservatively skips possible 32-bit output or triplet
overflow even when sparse inputs might fit. For example, inspect the
large shape without allocation:

```sh
python3 verification/peak.py /path/to/seurat --rows 771501 --features 1988 \
  --density 0.95 --repeat-rate 0.75 --budget-mib 4096 --plan
```

The direct worst case exceeds the triplet limit. The sharded estimates
exceed this budget. No performance or equivalence result follows from
this plan. The Lean proofs do not establish any RSS bound.

## Interpreting the measurements

Both measured shapes below fit the original triplet limit. **Seurat would
use the direct path by default.** The sharded runs deliberately lower the
internal triplet limit to compare execution strategies on identical inputs.
They do not measure an automatic speedup, a full integration pipeline or a
dense 771,501 × 1,988 subtraction. The Linux and macOS measurements were
made separately; equality was checked within each environment, not across OSes.

## Linux smoke run

Linux x86_64, Debian 13, R 4.5.0 (local Rscript shim invoking R in
vanilla mode), Matrix 1.7-3, seed 42, one trial. The source blob was
898d3bf1f01dacdc12a0aceca06e770dbb2bba2f from the linked commit.
Equivalent command with a standard R installation:

```sh
python3 verification/peak.py /path/to/seurat --rows 5000 --features 201 \
  --width 32 100 --budget-mib 1024
```

Each entry gives process peak MiB / operation seconds. All eight sharded
outputs matched the paired references. Treat the run as a functional
check. Timings from a shared host and small synthetic inputs do not
establish throughput or memory savings for a real cohort.

| Density | Repeat rate | Direct | Width 32 | Width 100 |
|---:|---:|---:|---:|---:|
| 0.05 | 0 | 181.7 / 0.090 | 180.5 / 0.280 | 181.2 / 0.198 |
| 0.05 | 0.75 | 181.4 / 0.197 | 180.3 / 0.220 | 181.3 / 0.287 |
| 0.95 | 0 | 318.4 / 2.554 | 252.1 / 1.214 | 279.8 / 2.628 |
| 0.95 | 0.75 | 321.7 / 2.091 | 244.5 / 0.512 | 284.3 / 1.778 |

## macOS replication

macOS 27.3.1 arm64, R 4.6.2, Matrix 1.7-8, same source blob as above.
Each cell is median process peak RSS in MiB across seeds 42, 43 and 44.
All 48 sharded RDS files matched their paired direct outputs byte for byte
(24 direct processes). Run from the proof repository with `src` pointing
to the [pinned checkout](../README.md#optional-r-checks):

```sh
python3 verification/peak.py "$src" --rows 5000 --features 201 \
  --width 32 100 --budget-mib 1024 --trials 3 > smoke.csv
python3 verification/peak.py "$src" --budget-mib 4096 --trials 3 > peak.csv
```

**5,000 pairs × 201 features**

| Density | Repeat rate | Direct | Width 32 | Width 100 |
|---:|---:|---:|---:|---:|
| 0.05 | 0 | 200.9 | 204.0 | 199.0 |
| 0.05 | 0.75 | 197.8 | 198.6 | 199.9 |
| 0.95 | 0 | 351.5 | 265.2 | 306.8 |
| 0.95 | 0.75 | 351.6 | 265.1 | 309.6 |

**10,000 pairs × 400 features**

| Density | Repeat rate | Direct | Width 16 | Width 100 |
|---:|---:|---:|---:|---:|
| 0.05 | 0 | 231.3 | 235.5 | 230.6 |
| 0.05 | 0.75 | 230.1 | 233.7 | 229.9 |
| 0.95 | 0 | 800.9 | 411.4 | 546.1 |
| 0.95 | 0.75 | 791.3 | 406.0 | 551.5 |

Narrower blocks reduced peak RSS on dense-like inputs in these runs.
At 5% density the difference was small and sometimes reversed.

# Reassembly only

Local macOS arm64, R 4.6.2, Matrix 1.7-8. Fixed 10000 × 400 dgCMatrix
with 800000 stored values, seed 42. Each method must exactly reconstruct
the input. Rprofmem measures cumulative allocations (decimal MB), not
peak memory. Five timed calls per method, median milliseconds; times near
zero are limited by timer resolution. Shard production is outside the timing.

| Shards | cbind MB | CSC MB | cbind ms | CSC ms |
|---:|---:|---:|---:|---:|
| 2 | 9.61 | 9.68 | 0 | 2 |
| 10 | 51.79 | 9.62 | 1 | 2 |
| 25 | 124.30 | 9.61 | 4 | 2 |
| 50 | 244.38 | 9.61 | 10 | 2 |
| 100 | 484.25 | 9.61 | 20 | 3 |

These are two ways to assemble shards, not a comparison against upstream
Seurat (which does not shard). The cbind alternative is faster for few shards
in this sample. CSC avoids repeatedly copying the growing result. These are not end-to-end
integration numbers or measurements on a dense cohort.

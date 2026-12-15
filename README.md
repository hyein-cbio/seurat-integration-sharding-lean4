# Feature sharding for Seurat integration

Standalone Lean 4 specification of the proposed `SubtractAnchorPairs` path in
`R/integration.R` (Seurat base 2fee3a4e). No changes to Seurat's dependencies.
Lean 4.24.0; no external Lean dependencies.

## Proof map

![Sharded subtraction, triplet bounds and exact CSC reconstruction](asset/proof.svg)

[Mermaid source](asset/proof.mmd) · [Repository](https://github.com/hyein-cbio/seurat-integration-sharding-lean4)

The proof assumes the sparse backend supplies canonical columns representing
the specified values, with the same stored zeros regardless of partition.
It verifies the partition, index bounds and reassembly, not Matrix's arithmetic
implementation, R metadata, peak memory or downstream integration in Eigen.

## Reproduce

With Lean and Lake on PATH (or elan using the pinned toolchain), and Bash:

```sh
lake build
bash verification/audit.sh
```

The audit checks the
imported project constants (including private declarations) against Lean's ordinary axioms: propext,
Classical.choice and Quot.sound. It does not require every theorem to use them.

Optional empirical comparison, with the modified Seurat working tree, its
compiled native library, pkgload, devtools and package dependencies available:

```sh
Rscript verification/compare.R /absolute/path/to/seurat
Rscript verification/benchmark.R /absolute/path/to/seurat
```

This loads source, not an installed copy. The synthetic dimensions test uses
only two stored entries per operand. It exercises dispatch and reassembly, not
a genuine multi-billion-triplet allocation. No cohort data is included.
The assembly benchmark checks strict equality before profiling accumulated R
allocations via Rprofmem and median elapsed time over five runs. This is not
peak RSS. See [local results](docs/benchmark.md).

## What is proved

For any ordered list of anchor pairs, repeated IDs allowed, each output column
g and row i has value B[J(i),g] - A[I(i),g]. The order of the two arguments
matters. Shards need not be balanced. For any partition whose concatenation
is the input feature sequence, local subtraction followed by concatenation
agrees with direct subtraction. This does not use associativity or commutativity.

CSC.joinCorrect proves exact row, value and pointer reconstruction. Strictly
increasing in-range row indices imply the column capacity bound, including
explicit zeros. For a successful plan, each operand contributes at most n times the shard
width stored entries, so their sum fits L. The final result fits if n*p ≤ L;
a less dense result can also fit. Intermediate safety alone does not imply this.

Start with [integration](SeuratSharding.lean) and the
[implementation correspondence and proof inventory](docs/correspondence.md).

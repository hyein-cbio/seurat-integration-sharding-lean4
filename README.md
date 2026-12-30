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

### Optional R checks

Use [Seurat commit `e8dfbdcc`](https://github.com/hyein-cbio/seurat/commit/e8dfbdcc227b84994b8e98991c888e6b77087dfc),
not its upstream parent `2fee3a4e`. The pinned revision provides both
[`SubtractAnchorPairs` and `JoinIntegrationShards`](https://github.com/hyein-cbio/seurat/blob/e8dfbdcc227b84994b8e98991c888e6b77087dfc/R/integration.R#L4421-L4490).

From this repository's root, with Git, R, a working R package build toolchain,
Seurat's dependencies, pkgbuild, pkgload and devtools installed, fetch the
exact source and compile its native library before running the checks:

```sh
src=$(mktemp -d)
git -C "$src" init -q
git -C "$src" fetch --depth=1 https://github.com/hyein-cbio/seurat.git e8dfbdcc227b84994b8e98991c888e6b77087dfc
git -C "$src" checkout --detach FETCH_HEAD
Rscript -e 'pkgbuild::compile_dll(commandArgs(TRUE)[1], compile_attributes = FALSE)' "$src"
Rscript verification/compare.R "$src"
Rscript verification/benchmark.R "$src"
```

This loads source, not an installed copy. The synthetic dimensions test uses
only two stored entries per operand. It exercises dispatch and reassembly, not
a genuine multi-billion-triplet allocation. No cohort data is included.
The assembly benchmark checks strict equality before profiling accumulated R
allocations via Rprofmem and median elapsed time over five runs. This is not
peak RSS. See [assembly results](docs/benchmark.md).

For process-level memory use, see the [peak RSS benchmark](docs/peak.md).
It runs direct subtraction and forced sharding in separate R processes on
Linux or macOS, then compares serialized outputs. The optional Python driver
is independent of the Lean proofs and does not require a compiled Seurat build.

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

# Correspondence, scope and proof inventory

The model concerns two conformable canonical dgCMatrix operands with matching
feature positions and valid equally long anchor selectors. IDs resolve before
entering the model. Use a distinct position for each column (e.g. List.range p),
even if labels repeat. Use Fin for bounded cell IDs. Lists are in column order.

| R candidate | Lean model and theorems |
| --- | --- |
| anchors1, anchors2 | Pairs n A B = Fin n → A × B; multiplicity (propagate IDs through the actual two projections) |
| positional slicing | Valid is exact flattened-list equality. coverage and disjoint derive completeness and uniqueness given distinct original positions |
| seq.int(1, p, by=width), inclusive end clipped at p | splitCols, layout, shardCount, offset: zero-based slice i is drop(i*k).take(k); all but last full; count = (p+k-1)/k rounded down |
| query minus reference per slice | sharded separately maps both selectors, zips slice columns, then flattens. pointwise, subtraction, provenance, partitionInvariant |
| JoinIntegrationShards | reassemble, CSC.joinCorrect: take differences of each pointer vector and rebuild by one cumulative sum, concatenate row indices and values. CSC.recoverCounts, pointerAt, terminal, pointerOrder, pointerSafety and recoverColumn cover offsets, endpoints, order and the exact payload at each column. |
| 2*n*p ≤ L | plan uses one direct block, including zero rows or columns. planSpec and integration cover both successful branches; rejection and infeasible concern the conservative bound only |
| width = min(L/(2*n), max(1,M/n)) with floor divisions | positive, bounded, adaptive. L = 2147483647, M = 64000000 positions per operand; M is not a hard byte limit |
| Temporary and output slots | triplets, outputBound, storedBound, finalFits, prefixFits. guardExact connects each running prefix to the independently testable output cap, and checkedJoin bounds all emitted pointers under that check; both limits default to INT_MAX. |
| CSC storage | CSC.capacity and slotBound derive counts from strictly increasing, in-range row indices. Represents requires implicit-zero lookup to agree with the values of the input and output columns. |

## Trust boundary

* The Lean model uses exact natural numbers and a common deterministic binary
  operation. R uses doubles for the width arithmetic. No R interpreter, Matrix
  backend, allocator, floating point encoding, dimname matching or compiled code
  is verified. Non-dgCMatrix fallback is outside the index-safety claim.
* The backend must produce canonical columns with the stated lookup values
  and consistent explicit-zero storage across partitions. The unchanged C++
  correction step is outside the model. The triplet model counts
  both inputs before aggregation. A different backend may have other limits.
* Each output shard is bounded, but the complete matrix can exceed L. R checks
  accumulated stored entries before CSC assembly. The model does not bound memory for
  retaining all shards and assembling the result, or certify allocation success.
* The empty feature direct case uses one empty logical block. A generated
  splitCols on an empty list produces no blocks. Both flatten to the same list.
  Empty-input behavior of upstream Seurat is not assumed.
* This is a proof about the specified algorithm, not an extraction of R source.
  Recheck correspondence after any change in indexing, orientation or storage.

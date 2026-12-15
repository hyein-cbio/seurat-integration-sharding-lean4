# From this repository: Rscript verification/compare.R /path/to/seurat
args = commandArgs(trailingOnly=T)
stopifnot(length(args) == 1L)
pkgload::load_all(args[1], compile=F, quiet=T)
subtract = getFromNamespace("SubtractAnchorPairs", "Seurat")
set.seed(42)
checks = 0L
for (trial in seq_len(100)) {
  p = sample.int(40, 1)
  n = sample.int(31, 1)
  a = Matrix::rsparsematrix(9, p, density=runif(1))
  b = Matrix::rsparsematrix(11, p, density=runif(1))
  genes = paste0("g", sample.int(p))
  dimnames(a) = list(letters[1:9], genes)
  dimnames(b) = list(LETTERS[1:11], genes)
  i = sample(rownames(a), n, replace=T)
  j = sample(rownames(b), n, replace=T)
  expected = b[j, , drop=F] - a[i, , drop=F]
  for (k in unique(c(1L, 2L, 7L, max(1L, p-1L), p))) {
    actual = subtract(a, b, i, j, triplet.limit=2*n*k)
    stopifnot(identical(actual, expected, num.eq=F))
    checks = checks + 1L
  }
}
message(checks, " randomized strict comparisons passed")

# Same dimensions as the target workload; intentionally sparse, not a RAM stress test.
n = 771501L
p = 1988L
a = Matrix::sparseMatrix(i=c(1, n), j=c(1, p), x=c(1, 2), dims=c(n, p))
b = a * 3
rows = seq_len(n)
elapsed = system.time(result <- subtract(a, b, rows, rows))
stopifnot(identical(result, b - a, num.eq=F))
message("Sparse shape check passed: ", n, " x ", p, "; elapsed: ", elapsed[3], "s")
devtools::session_info(pkgs="attached")

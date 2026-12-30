# One fresh process per method. See docs/peak.md for measurement boundaries.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
stopifnot(length(args) == 8L)
source.path <- args[1]
n <- as.integer(args[2])
p <- as.integer(args[3])
per.col <- as.integer(args[4])
distinct <- as.integer(args[5])
width <- as.integer(args[6]) # zero selects the original expression
seed <- as.integer(args[7])

# Load only the two actual function definitions from the trusted checkout.
# Avoid loading unrelated Seurat dependencies or evaluating file-level code.
wanted <- c("SubtractAnchorPairs", "JoinIntegrationShards")
found <- character()
for (expr in parse(file = source.path, keep.source = FALSE)) {
  if (is.call(expr) && identical(expr[[1]], quote(`<-`)) &&
      is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% wanted) {
    stopifnot(is.call(expr[[3]]), identical(expr[[3]][[1]], quote(`function`)))
    eval(expr, envir = globalenv())
    found <- c(found, as.character(expr[[2]]))
  }
}
stopifnot(identical(sort(found), sort(wanted)))
rm(expr)
set.seed(seed)
genes <- paste0("g", seq_len(p))
make.input <- function(prefix) {
  # Fill CSC directly; avoid a full rectangular dense temporary or triplet.
  rows <- integer(as.double(per.col) * p)
  for (col in seq_len(p)) {
    pos <- (col - 1) * per.col + seq_len(per.col)
    rows[pos] <- if (per.col == n) seq_len(n) - 1L else
      sort.int(sample.int(n, per.col), method = "radix") - 1L
  }
  new("dgCMatrix", Dim = c(n, p), i = rows,
      p = as.integer((0:p) * as.double(per.col)), x = rnorm(length(rows)),
      Dimnames = list(paste0(prefix, seq_len(n)), genes))
}
a <- make.input("a")
b <- make.input("b")
anchors <- function(x) {
  ids <- sample.int(n, distinct)
  extra <- ids[sample.int(distinct, n - distinct, replace = TRUE)]
  rownames(x)[c(ids, extra)[sample.int(n)]]
}
# Keep anchor draws independent of matrix density.
set.seed(seed + 1L)
i <- anchors(a)
j <- anchors(b)
stopifnot(length(unique(i)) == distinct, length(unique(j)) == distinct)
limit <- 2 * n * width
invisible(gc())
start <- proc.time()[["elapsed"]]
result <- if (width == 0L) {
  b[j, , drop = FALSE] - a[i, , drop = FALSE]
} else {
  SubtractAnchorPairs(a, b, i, j, triplet.limit = limit)
}
elapsed <- proc.time()[["elapsed"]] - start
stopifnot(inherits(result, "dgCMatrix"), identical(dim(result), c(n, p)))
saveRDS(result, args[8], compress = FALSE, version = 2)
cat(elapsed, length(result@x), as.character(getRversion()),
    as.character(packageVersion("Matrix")), sep = "\t")

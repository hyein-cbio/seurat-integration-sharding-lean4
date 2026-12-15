# From this repository: Rscript verification/benchmark.R /path/to/seurat
# Compare assembly only, holding the matrix and hence total stored entries fixed.
args = commandArgs(trailingOnly=T)
stopifnot(length(args) == 1L, capabilities("profmem"))
pkgload::load_all(args[1], compile=F, quiet=T)
join = getFromNamespace("JoinIntegrationShards", "Seurat")
old = function(parts) do.call(cbind, parts)
set.seed(42)
x = Matrix::rsparsematrix(10000L, 400L, density=0.2)
measure = function(f, parts) {
  stopifnot(identical(f(parts), x, num.eq=F))
  path = tempfile()
  on.exit(unlink(path))
  Rprofmem(path)
  result = tryCatch(f(parts), finally=Rprofmem(NULL))
  bytes = sum(as.numeric(sub(" .*", "", grep("^[0-9]", readLines(path), value=T))))
  timing = replicate(5, {
    gc()
    system.time(f(parts), gcFirst=F)[["elapsed"]]
  })
  c(MB=bytes / 1e6, median_ms=1000 * median(timing))
}
for (k in c(2, 10, 25, 50, 100)) {
  parts = lapply(split(seq_len(NCOL(x)), rep(seq_len(k), each=NCOL(x)/k)),
                 function(j) x[, j, drop=F])
  parts = unname(parts)
  message("shards: ", k)
  print(rbind(cbind=measure(old, parts), CSC=measure(join, parts)))
}
devtools::session_info(pkgs="attached")

# Compare the p-values written by fet_cooccurrence with R's fisher.test().
# Usage (from the repository root, after `make run`):
#   Rscript tests/validate_fisher.R examples/example.vcf examples/example_results.tsv
args <- commandArgs(trailingOnly = TRUE)
vcf  <- if (length(args) >= 1) args[1] else "examples/example.vcf"
res  <- if (length(args) >= 2) args[2] else "examples/example_results.tsv"

v <- read.table(vcf, sep = "\t", comment.char = "#", stringsAsFactors = FALSE)
r <- read.table(res, header = TRUE, sep = "\t", comment.char = "", stringsAsFactors = FALSE)
ids <- v[[3]]
geno <- function(id) as.integer(substr(unlist(v[match(id, ids), 10:ncol(v)]), 1, 1) >= "1")

maxdiff <- 0
for (k in seq_len(nrow(r))) {
  tab <- table(factor(geno(r$V1_ID[k]), 0:1), factor(geno(r$V2_ID[k]), 0:1))
  p <- fisher.test(tab)$p.value
  maxdiff <- max(maxdiff, abs(log10(p) - log10(r[["p.val"]][k])))
}
cat(sprintf("%d pairs checked; max |log10(p) difference| = %.2e\n", nrow(r), maxdiff))
if (maxdiff > 1e-6) stop("p-values differ from fisher.test()") else cat("OK\n")

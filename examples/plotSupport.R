# Run from the package root after installing RNODE, or source the function.
source("R/plotSupport.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the path to a Newick tree file")
grDevices::pdf("examples/plotSupport.pdf", width = 24, height = 36)
result <- tryCatch(plotSupport(args[1]), finally = grDevices::dev.off())
print(result[c("tip.cex", "support.cex", "drawn", "unplaced")])

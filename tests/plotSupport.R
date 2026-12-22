library(RNODE)

# A rooted tree with internal labels and a polytomy.
tree <- ape::read.tree(text = "((a:1,b:1)95:1,(c:1,d:1,e:1)88:1)100;")
file <- tempfile(fileext = ".pdf")
grDevices::pdf(file, width = 8, height = 6)
result <- plotSupport(tree)
grDevices::dev.off()
stopifnot(result$tip.cex > 0, result$support.cex > 0,
          result$drawn + length(result$unplaced) == 3L,
          file.info(file)$size > 0)
unlink(file)

# No support labels and no branch lengths.
tree <- ape::read.tree(text = "((a,b),c);")
grDevices::pdf(file)
result <- plotSupport(tree)
grDevices::dev.off()
stopifnot(result$drawn == 0L, length(result$unplaced) == 0L)
unlink(file)

stopifnot(inherits(try(plotSupport(tree, tip.cex = -1), silent = TRUE), "try-error"))

# Sorting, synonym replacement, and both tip-label modes.
tree <- ape::read.tree(text = "(a:1,(b:1,(c:1,d:1)90:1)80:1);")
synonyms <- tempfile()
writeLines(c("New A\ta", "New D\td"), synonyms)
grDevices::pdf(file, width = 9, height = 7)
ascending <- plotSupport(tree, sort.nodes = "ascending", synonym.file = synonyms)
descending <- plotSupport(tree, sort.nodes = "descending", tip.names = "aligned",
                          synonym.file = synonyms)
grDevices::dev.off()
stopifnot(identical(ascending$tip.labels, c("New A", "b", "c", "New D")),
          identical(descending$tip.labels, c("c", "New D", "b", "New A")),
          identical(tree$tip.label, c("a", "b", "c", "d")))
writeLines("bad line", synonyms)
stopifnot(inherits(try(plotSupport(tree, synonym.file = synonyms), silent = TRUE),
                   "try-error"))
writeLines(c("New A\ta", "Another A\ta"), synonyms)
stopifnot(inherits(try(plotSupport(tree, synonym.file = synonyms), silent = TRUE),
                   "try-error"))
unlink(c(file, synonyms))

# Support formatting, thresholds, and scientific names.
tree <- ape::read.tree(text = paste0(
  "((Cycloramphus_boraceiensis_CFBH5757:1,",
  "Cycloramphus_dubius_MTR11688:1)100:1,",
  "(Thoropa_miliaris_Brazil:1,Thoropa_saxatilis:1)49:1)50;"))
grDevices::pdf(file, width = 9, height = 7)
formatted <- plotSupport(tree)
raw <- plotSupport(tree, replace.100 = FALSE, omit.below.50 = FALSE,
                   italic.species = FALSE, sort.nodes = "none")
grDevices::dev.off()
stopifnot("Cycloramphus boraceiensis CFBH5757" %in% formatted$tip.labels,
          "*" %in% formatted$support.labels,
          "50" %in% formatted$support.labels,
          !("49" %in% formatted$support.labels),
          "100" %in% raw$support.labels,
          "49" %in% raw$support.labels,
          "Cycloramphus_boraceiensis_CFBH5757" %in% raw$tip.labels)
unlink(file)

# Reroot using original names, tip indices, and internal node numbers.
tree <- ape::read.tree(text = "((a:1,b:1)90:1,(c:1,(d:1,e:1)80:1)70:1)100;")
synonyms <- tempfile()
writeLines("Renamed a\ta", synonyms)
grDevices::pdf(file, width = 9, height = 7)
by.name <- plotSupport(tree, root = "a", synonym.file = synonyms,
                       sort.nodes = "none", italic.species = FALSE)
by.index <- plotSupport(tree, root = 1, sort.nodes = "none",
                        italic.species = FALSE)
by.node <- plotSupport(tree, root = ape::Ntip(tree) + 1L,
                       sort.nodes = "none", italic.species = FALSE)
grDevices::dev.off()
expected <- ape::root(tree, outgroup = "a", resolve.root = TRUE, edgelabel = TRUE)
stopifnot(identical(by.name$tip.labels, sub("^a$", "Renamed a", by.index$tip.labels)),
          identical(sort(unname(by.index$support.labels)),
                    sort(expected$node.label[!is.na(expected$node.label) &
                                              nzchar(expected$node.label)])),
          length(by.node$tip.labels) == ape::Ntip(tree))
stopifnot(inherits(try(plotSupport(tree, root = "missing"), silent = TRUE), "try-error"),
          inherits(try(plotSupport(tree, root = c(1, 99)), silent = TRUE), "try-error"))
unlink(c(file, synonyms))

# All support styles, with and without a scale.
tree <- ape::read.tree(text = "((a:1,b:1)50:1,(c:1,d:1)100:1);")
grDevices::pdf(file, width = 8, height = 6)
for (style in c("values", "pie", "gradient")) {
  for (show.scale in c(TRUE, FALSE)) {
    result <- plotSupport(tree, support_style = style, scale = show.scale)
    stopifnot(result$drawn == 2L, length(result$unplaced) == 0L)
  }
}
# A single support value and nonnumeric labels in symbol modes.
single <- plotSupport(ape::read.tree(text = "((a:1,b:1)90:1,c:1);"),
                      support_style = "gradient")
stopifnot(single$drawn == 1L)
grDevices::dev.off()
unlink(file)

# Export formats and device cleanup.
tree <- ape::read.tree(text = "((a:1,b:1)90:1,c:2);")
formats <- c("pdf", if (capabilities("jpeg")) "jpg",
             if (capabilities("tiff")) "tiff")
for (format in formats) {
  destination <- tempfile(fileext = paste0(".", format))
  device <- grDevices::dev.cur()
  result <- plotSupport(tree, output_format = format, output_file = destination,
                        width = 8, height = 5, dpi = 100)
  stopifnot(file.exists(destination), file.info(destination)$size > 0,
            identical(result$output_file, destination), grDevices::dev.cur() == device)
  unlink(destination)
}
stopifnot(inherits(try(plotSupport(tree, output_format = "png"), silent = TRUE), "try-error"),
          inherits(try(plotSupport(tree, output_format = "pdf", width = -1),
                       silent = TRUE), "try-error"))

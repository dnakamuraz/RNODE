#' Plot a phylogeny with automatically sized tip and support labels
#'
#' Draws a rectangular phylogram on the current graphics device or exports it
#' to a file. Label sizes
#' are chosen using the device dimensions and text metrics. Support labels
#' are placed near their incoming edges without intersecting branches or other
#' labels. Very dense trees may require a larger device.
#'
#' @param tree A `phylo` object or a path to a Newick file. Internal node
#'   labels are treated as support values.
#' @param tip.cex Maximum relative font size for tip names.
#' @param support.cex Maximum relative font size for support values.
#' @param min.support.cex Smallest support font size to try.
#' @param use.edge.length Use branch lengths when available. Otherwise use
#'   topological depth.
#' @param show.support Draw internal node labels.
#' @param sort.nodes Order child clades by number of tips. `"increasing"`
#'   puts smaller clades first, `"decreasing"` puts larger clades first,
#'   and `"none"` preserves input order. `"ascending"` and `"descending"`
#'   are also accepted.
#' @param tip.names Place names `"near"` each tip or `"aligned"` at the
#'   right edge with dashed connectors.
#' @param synonym.file Optional path to a headerless tab-separated text file.
#'   Each line contains the new name, then the old name. Unmatched tips keep
#'   their original names.
#' @param replace.100 Replace numeric support values of 100 with an asterisk.
#' @param omit.below.50 Omit numeric support values below 50. Values are
#'   interpreted on the 0–100 scale. Nonnumeric labels are retained.
#' @param italic.species Replace underscores with spaces and italicize the
#'   genus and species components of names resembling scientific names.
#'   Common qualifiers such as `cf.` and `sp.`, vouchers, and remaining
#'   components are upright. Set to `FALSE` to display names unchanged.
#' @param root Optional outgroup tip name(s) or tip index(es), or a single
#'   internal node number at which to root. Names refer to the input tree
#'   before synonym replacement. Multiple outgroup tips must be monophyletic.
#'   With `NULL` the input rooting is preserved.
#' @param scale Show a branch-length scale bar. Topological plots use an
#'   edge-count scale instead.
#' @param support_style Display support as `"values"`, `"pie"`, or
#'   `"gradient"`. Pies and colors are scaled to the range of retained
#'   numeric support values and centered on internal nodes. Nonnumeric values
#'   are skipped for these styles.
#' @param output_format Optional file format, `"pdf"`, `"jpg"`, or `"tiff"`.
#'   With `NULL`, the current graphics device is used.
#' @param output_file Destination path when exporting. Defaults to
#'   `plotSupport.<format>` in the working directory. Existing files are
#'   overwritten.
#' @param width,height Width and height of the exported figure in inches.
#' @param dpi Resolution in dots per inch for JPG and TIFF exports.
#' @param ... Additional graphical parameters passed to `plot.window`.
#' @return Invisibly, a list containing the chosen font sizes, the node
#'   numbers of unplaced support labels, the number of labels drawn, and
#'   the displayed tip labels in plotting order, and the formatted support
#'   labels indexed by node number.
#' @export
plotSupport <- function(tree, tip.cex = 1.2, support.cex = 0.85,
                        min.support.cex = 0.15, use.edge.length = TRUE,
                        show.support = TRUE,
                        sort.nodes = c("increasing", "decreasing", "none",
                                       "ascending", "descending"),
                        tip.names = c("near", "aligned"),
                        synonym.file = NULL, replace.100 = TRUE,
                        omit.below.50 = TRUE, italic.species = TRUE,
                        root = NULL, scale = TRUE,
                        support_style = c("values", "pie", "gradient"),
                        output_format = NULL, output_file = NULL,
                        width = 10, height = 10, dpi = 300, ...) {
  support_style <- match.arg(support_style)
  if (!is.null(output_format)) {
    if (!is.character(output_format) || length(output_format) != 1L ||
        is.na(output_format)) stop("output_format must be pdf, jpg, or tiff")
    output_format <- match.arg(tolower(output_format), c("pdf", "jpg", "tiff"))
    if (is.null(output_file)) output_file <- paste0("plotSupport.", output_format)
    if (!is.character(output_file) || length(output_file) != 1L ||
        is.na(output_file) || !nzchar(output_file))
      stop("output_file must be a nonempty path")
    valid.size <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x > 0
    if (!valid.size(width) || !valid.size(height) || !valid.size(dpi))
      stop("width, height, and dpi must be positive finite numbers")
  } else if (!is.null(output_file)) {
    stop("Specify output_format when using output_file")
  }
  sort.nodes <- match.arg(sort.nodes)
  if (sort.nodes == "ascending") sort.nodes <- "increasing"
  if (sort.nodes == "descending") sort.nodes <- "decreasing"
  tip.names <- match.arg(tip.names)
  if (is.character(tree) && length(tree) == 1L) tree <- ape::read.tree(file = tree)
  if (!inherits(tree, "phylo")) stop("tree must be a phylo object or Newick file")
  if (!is.null(root)) {
    n <- ape::Ntip(tree)
    if (is.character(root)) {
      if (!length(root) || anyNA(root) || anyDuplicated(root) ||
          any(!root %in% tree$tip.label) || length(root) >= n)
        stop("root must contain distinct input tip names and leave at least one ingroup tip")
      tree <- ape::root(tree, outgroup = root, resolve.root = TRUE, edgelabel = TRUE)
    } else if (is.numeric(root)) {
      if (!length(root) || any(!is.finite(root)) || any(root != floor(root)) ||
          any(root < 1 | root > n + tree$Nnode) || anyDuplicated(root))
        stop("root must contain valid tip indices or one internal node number")
      if (length(root) == 1L && root > n) {
        tree <- ape::root(tree, node = root, edgelabel = TRUE)
      } else {
        if (any(root > n) || length(root) >= n)
          stop("Multiple root indices must be tips and leave at least one ingroup tip")
        tree <- ape::root(tree, outgroup = root, resolve.root = TRUE, edgelabel = TRUE)
      }
    } else {
      stop("root must be an outgroup name, tip index, or internal node number")
    }
  }
  if (!is.null(synonym.file)) {
    lines <- readLines(synonym.file, warn = FALSE, encoding = "UTF-8")
    lines <- lines[nzchar(trimws(lines))]
    fields <- strsplit(lines, "\t", fixed = TRUE)
    if (any(lengths(fields) != 2L) ||
        any(!nzchar(trimws(unlist(fields, use.names = FALSE)))))
      stop("Each synonym line must contain a new name and an old name separated by a tab")
    if (length(fields)) {
      new <- trimws(vapply(fields, `[`, character(1), 1L))
      old <- trimws(vapply(fields, `[`, character(1), 2L))
      if (anyDuplicated(old)) stop("Old names in synonym.file must be unique")
      idx <- match(tree$tip.label, old)
      matched <- !is.na(idx)
      tree$tip.label[matched] <- new[idx[matched]]
    }
  }
  if (sort.nodes != "none")
    tree <- ape::ladderize(tree, right = sort.nodes == "decreasing")
  if (!is.finite(tip.cex) || tip.cex <= 0 ||
      !is.finite(support.cex) || support.cex <= 0 ||
      !is.finite(min.support.cex) || min.support.cex <= 0 ||
      min.support.cex > support.cex) stop("Invalid font size limits")

  n <- ape::Ntip(tree)
  total <- n + tree$Nnode
  edge <- tree$edge
  root <- setdiff(edge[, 1], edge[, 2])
  if (n < 2L || length(root) != 1L) stop("A connected tree with at least two tips is required")
  children <- split(edge[, 2], edge[, 1])
  parent <- rep(NA_integer_, total)
  parent[edge[, 2]] <- edge[, 1]
  lengths <- tree$edge.length
  length.scale <- use.edge.length && !is.null(lengths)
  if (!use.edge.length || is.null(lengths)) lengths <- rep(1, nrow(edge))
  if (any(!is.finite(lengths)) || any(lengths < 0))
    stop("Branch lengths must be finite and nonnegative")

  # Traverse from the root, preserving the order of the supplied edges.
  order <- integer(total)
  stack <- integer(total)
  stack[1] <- root
  k <- 1L
  m <- 0L
  while (k > 0L) {
    node <- stack[k]
    k <- k - 1L
    m <- m + 1L
    order[m] <- node
    ch <- children[[as.character(node)]]
    if (length(ch)) {
      stack[k + seq_along(ch)] <- rev(ch)
      k <- k + length(ch)
    }
  }
  if (m != total) stop("Invalid tree structure")
  tips <- order[order <= n]
  x <- y <- numeric(total)
  y[tips] <- rev(seq_len(n))
  edge.length <- numeric(total)
  edge.length[edge[, 2]] <- lengths
  for (node in order[-1]) x[node] <- x[parent[node]] + edge.length[node]
  for (node in rev(order[order > n])) {
    ch <- children[[as.character(node)]]
    y[node] <- mean(range(y[ch]))
  }
  max.depth <- max(x)

  output.device <- NULL
  if (!is.null(output_format)) {
    if (output_format == "pdf") {
      grDevices::pdf(file = output_file, width = width, height = height)
    } else {
      args <- list(filename = output_file, width = width, height = height,
                   units = "in", res = dpi)
      if (capabilities("cairo")) args$type <- "cairo"
      if (output_format == "jpg") {
        args$quality <- 95
        do.call(grDevices::jpeg, args)
      } else {
        args$compression <- "lzw"
        do.call(grDevices::tiff, args)
      }
    }
    output.device <- grDevices::dev.cur()
  }
  old <- graphics::par(c("mar", "xaxs", "yaxs", "xpd"))
  on.exit({
    graphics::par(old)
    if (!is.null(output.device)) grDevices::dev.off(output.device)
  }, add = TRUE)
  graphics::par(mar = rep(0, 4), xaxs = "i", yaxs = "i", xpd = FALSE)
  graphics::plot.new()
  size <- graphics::par("pin")
  w <- size[1]
  h <- size[2]
  if (w <= 0 || h <= 0) stop("Plotting device is too small")
  graphics::plot.window(xlim = c(0, w), ylim = c(0, h), ...)
  # Reserve separate strips below the tree for the scale and color key.
  band <- min(0.65, h * 0.2)
  scale.band <- if (scale && max.depth > 0) band else 0
  key.band <- if (show.support && support_style == "gradient") band else 0
  bottom <- scale.band + key.band
  tree.h <- h - bottom

  labels <- as.character(tree$tip.label)
  labels[is.na(labels)] <- ""
  display.labels <- if (italic.species) gsub("_", " ", labels, fixed = TRUE) else labels
  # Draw each font run separately. Plotmath can lose upright runs at small
  # sizes on some graphics devices.
  runs <- lapply(seq_len(n), function(i) {
    p <- strsplit(trimws(display.labels[i]), "[[:space:]]+")[[1]]
    plain <- function() list(text = display.labels[i], font = 1L)
    if (!italic.species || length(p) < 2L || !grepl("^[A-Z][A-Za-z.-]*$", p[1]))
      return(plain())
    qualifier <- sub("[.]$", "", tolower(p[2]))
    if (qualifier %in% c("cf", "aff", "gr", "nr", "sp", "spp")) {
      text <- c(p[1], paste0(" ", p[2]))
      font <- c(3L, 1L)
      used <- 2L
      if (qualifier %in% c("cf", "aff", "gr", "nr") && length(p) >= 3L &&
          grepl("^[a-z][a-z.-]*$", p[3])) {
        text <- c(text, paste0(" ", p[3]))
        font <- c(font, 3L)
        used <- 3L
      }
    } else if (grepl("^[a-z][a-z.-]*$", p[2])) {
      text <- paste(p[1:2], collapse = " ")
      font <- 3L
      used <- 2L
    } else {
      return(plain())
    }
    if (length(p) > used) {
      text <- c(text, paste0(" ", paste(p[-seq_len(used)], collapse = " ")))
      font <- c(font, 1L)
    }
    list(text = text, font = font)
  })
  run.id <- rep(seq_len(n), vapply(runs, function(z) length(z$text), integer(1)))
  run.text <- unlist(lapply(runs, `[[`, "text"), use.names = FALSE)
  run.font <- unlist(lapply(runs, `[[`, "font"), use.names = FALSE)
  measure <- function(cex) {
    widths <- heights <- numeric(length(run.text))
    for (font in unique(run.font)) {
      idx <- which(run.font == font)
      widths[idx] <- graphics::strwidth(run.text[idx], units = "inches", cex = cex, font = font)
      heights[idx] <- graphics::strheight(run.text[idx], units = "inches", cex = cex, font = font)
    }
    list(runs = widths, widths = as.numeric(rowsum(widths, run.id, reorder = FALSE)),
         heights = as.numeric(tapply(heights, run.id, max)))
  }
  pad <- min(0.08, tree.h / (4 * n))
  metrics <- measure(1)
  tip.cex <- min(tip.cex, (tree.h - 2 * pad) / n / max(metrics$heights, 1e-8) / 1.15,
                 w * 0.42 / max(metrics$widths, 1e-8))
  metrics <- measure(tip.cex)
  label.width <- max(metrics$widths)
  gap <- min(0.08, w * 0.01)
  left <- min(0.12, w * 0.02)
  right <- w - label.width - gap - left
  if (right <= left) stop("Device is too narrow for the tip labels")
  if (max(x) == 0) x <- numeric(total) else x <- left + x / max(x) * (right - left)
  if (max(x) == 0) x[] <- left
  y <- bottom + pad + (y - 0.5) / n * (tree.h - 2 * pad)
  label.x <- if (tip.names == "aligned") rep(right + gap, n) else x[seq_len(n)] + gap
  label.widths <- metrics$widths
  label.heights <- metrics$heights

  # All branch segments are horizontal or vertical. Their bounding boxes
  # also serve as collision regions for the label placement search.
  p <- edge[, 1]
  q <- edge[, 2]
  internal <- unique(p)
  sx1 <- c(x[p], x[internal])
  sx2 <- c(x[q], x[internal])
  sy1 <- c(y[q], vapply(children[as.character(internal)], function(z) min(y[z]), numeric(1)))
  sy2 <- c(y[q], vapply(children[as.character(internal)], function(z) max(y[z]), numeric(1)))
  bx1 <- pmin(sx1, sx2)
  bx2 <- pmax(sx1, sx2)
  by1 <- pmin(sy1, sy2)
  by2 <- pmax(sy1, sy2)
  if (tip.names == "aligned") {
    # Include dashed connectors in the collision regions for support labels.
    bx1 <- c(bx1, x[seq_len(n)])
    bx2 <- c(bx2, rep(right + gap / 2, n))
    by1 <- c(by1, y[seq_len(n)])
    by2 <- c(by2, y[seq_len(n)])
  }
  visible <- which(nzchar(display.labels))
  tx1 <- label.x[visible]
  tx2 <- tx1 + label.widths[visible]
  ty1 <- y[visible] - label.heights[visible] / 2
  ty2 <- y[visible] + label.heights[visible] / 2

  labs <- as.character(tree$node.label)
  numeric.labs <- suppressWarnings(as.numeric(sub("%$", "", trimws(labs))))
  if (length(labs)) {
    if (omit.below.50)
      labs[!is.na(numeric.labs) & numeric.labs < 50] <- ""
    if (replace.100 && support_style == "values")
      labs[!is.na(numeric.labs) & numeric.labs == 100] <- "*"
  }
  nodes <- integer()
  if (show.support && length(labs)) {
    nodes <- seq_len(min(length(labs), tree$Nnode)) + n
    nodes <- nodes[!is.na(labs[nodes - n]) & nzchar(labs[nodes - n])]
    if (support_style != "values") {
      if (any(!is.finite(numeric.labs[nodes - n])))
        warning("Nonnumeric support labels are skipped for this style", call. = FALSE)
      nodes <- nodes[is.finite(numeric.labs[nodes - n])]
    }
    # Short edges have fewer possible positions, so place them first.
    nodes <- nodes[order(edge.length[nodes])]
  }
  values <- if (support_style == "values") numeric() else numeric.labs[nodes - n]
  fractions <- if (!length(values)) numeric() else if (diff(range(values)) == 0) {
    rep(1, length(values))
  } else {
    (values - min(values)) / diff(range(values))
  }
  palette <- grDevices::hcl.colors(101, "Viridis")
  colors <- if (support_style == "gradient") palette[1L + round(100 * fractions)] else NULL
  place <- function(cex) {
    if (!length(nodes)) return(list(nodes = integer(), x = numeric(), y = numeric()))
    if (support_style == "values") {
      widths <- graphics::strwidth(labs[nodes - n], units = "inches", cex = cex) / 2
      heights <- graphics::strheight(labs[nodes - n], units = "inches", cex = cex) / 2
    } else {
      heights <- widths <- rep(graphics::strheight("M", units = "inches", cex = cex) / 2,
                                length(nodes))
    }
    margin <- max(0.001, min(0.012, heights[1] * 0.18))
    rx <- ry <- numeric(length(nodes))
    placed <- logical(length(nodes))
    for (i in seq_along(nodes)) {
      node <- nodes[i]
      parnode <- parent[node]
      hw <- widths[i]
      hh <- heights[i]
      # Prefer the middle of the incoming branch, above the line.
      cx <- if (is.na(parnode)) {
        x[node] + hw + 2 * margin
      } else {
        x[parnode] + (x[node] - x[parnode]) * c(0.5, 0.25, 0.75)
      }
      cy <- y[node] + c(hh + 2 * margin, -hh - 2 * margin)
      candidates <- expand.grid(x = cx, y = cy)
      # Short branches may not fit a label directly above them. Try positions
      # immediately to either side of the node, then slightly farther away.
      dx <- c(-1, 1) * (hw + 2 * margin)
      dy <- c(0, hh + 2 * margin, -hh - 2 * margin,
              (tree.h - 2 * pad) / n * c(0.35, -0.35, 0.7, -0.7))
      extra <- expand.grid(x = x[node] + dx, y = y[node] + dy)
      candidates <- rbind(candidates, extra)
      if (support_style != "values") {
        # Symbols belong at the junction itself, including the root.
        candidates <- data.frame(x = x[node], y = y[node])
      }
      for (j in seq_len(nrow(candidates))) {
        xx <- candidates$x[j]
        yy <- candidates$y[j]
        a <- xx - hw - margin
        b <- xx + hw + margin
        c <- yy - hh - margin
        d <- yy + hh + margin
        if (a < 0 || b > (if (support_style == "values") right else w) ||
            c < bottom || d > h) next
        if (support_style == "values" &&
            any(bx1 <= b & bx2 >= a & by1 <= d & by2 >= c)) next
        if (any(tx1 <= b & tx2 >= a & ty1 <= d & ty2 >= c)) next
        prev <- which(placed)
        if (length(prev) && any(abs(rx[prev] - xx) <= widths[prev] + hw + margin &
                                abs(ry[prev] - yy) <= heights[prev] + hh + margin)) next
        rx[i] <- xx
        ry[i] <- yy
        placed[i] <- TRUE
        break
      }
    }
    list(nodes = nodes[placed], x = rx[placed], y = ry[placed])
  }

  best <- list(nodes = integer(), x = numeric(), y = numeric())
  chosen <- support.cex
  if (length(nodes)) {
    sizes <- unique(c(seq(support.cex, min.support.cex, length.out = 9), min.support.cex))
    for (s in sizes) {
      result <- place(s)
      if (length(result$nodes) > length(best$nodes) || s == support.cex) {
        best <- result
        chosen <- s
      }
      if (length(best$nodes) == length(nodes)) break
    }
  }
  graphics::segments(sx1, sy1, sx2, sy2)
  if (tip.names == "aligned")
    graphics::segments(x[seq_len(n)], y[seq_len(n)], right + gap / 2,
                       y[seq_len(n)], lty = 2)
  offsets <- cumsum(metrics$runs) - metrics$runs
  offsets <- offsets - offsets[match(run.id, run.id)]
  for (font in unique(run.font)) {
    idx <- which(run.font == font)
    graphics::text(label.x[run.id[idx]] + offsets[idx], y[run.id[idx]],
                   labels = run.text[idx], font = font, adj = c(0, 0.5), cex = tip.cex)
  }
  if (length(best$nodes)) {
    if (support_style == "values") {
      graphics::text(best$x, best$y, labels = labs[best$nodes - n], cex = chosen)
    } else {
      indices <- match(best$nodes, nodes)
      radius <- graphics::strheight("M", units = "inches", cex = chosen) / 2
      theta <- seq(0, 2 * pi, length.out = 101)
      for (i in seq_along(indices)) {
        xx <- best$x[i]
        yy <- best$y[i]
        f <- fractions[indices[i]]
        circle.x <- xx + radius * cos(theta)
        circle.y <- yy + radius * sin(theta)
        if (support_style == "gradient") {
          graphics::polygon(circle.x, circle.y, col = colors[indices[i]], border = "black")
        } else {
          graphics::polygon(circle.x, circle.y, col = "white", border = NA)
          if (f > 0) {
            arc <- seq(pi / 2, pi / 2 - 2 * pi * f, length.out = 101)
            graphics::polygon(c(xx, xx + radius * cos(arc)),
                              c(yy, yy + radius * sin(arc)), col = "black", border = NA)
          }
          graphics::lines(circle.x, circle.y, col = "black")
        }
      }
    }
  }
  legend.cex <- min(0.75, band / graphics::strheight("M", units = "inches", cex = 1) / 5)
  if (scale.band > 0) {
    target <- max.depth / 4
    power <- 10 ^ floor(log10(target))
    candidates <- c(1, 2, 5) * power
    value <- max(candidates[candidates <= target])
    if (!length.scale) value <- max(1, floor(value))
    bar.length <- value / max.depth * (right - left)
    bar.y <- scale.band * 0.58
    graphics::segments(left, bar.y, left + bar.length, bar.y)
    graphics::segments(c(left, left + bar.length), bar.y - scale.band * 0.09,
                       c(left, left + bar.length), bar.y + scale.band * 0.09)
    caption <- format(value, trim = TRUE, digits = 4)
    if (!length.scale) caption <- paste(caption, "edges")
    graphics::text(left + bar.length / 2, scale.band * 0.23, caption, cex = legend.cex)
  }
  if (key.band > 0 && length(values)) {
    key.x <- left
    key.width <- min(w * 0.45, 3.5)
    key.y <- scale.band
    key.colors <- if (diff(range(values)) == 0) palette[length(palette)] else palette
    breaks <- seq(key.x, key.x + key.width, length.out = length(key.colors) + 1L)
    graphics::rect(breaks[-length(breaks)], key.y + key.band * 0.43,
                   breaks[-1], key.y + key.band * 0.64,
                   col = key.colors, border = NA)
    graphics::text(key.x + key.width / 2, key.y + key.band * 0.83,
                   "Support", cex = legend.cex)
    limits <- format(range(values), trim = TRUE, digits = 4)
    graphics::text(key.x, key.y + key.band * 0.19, limits[1], adj = c(0, 0.5), cex = legend.cex)
    graphics::text(key.x + key.width, key.y + key.band * 0.19, limits[2],
                   adj = c(1, 0.5), cex = legend.cex)
  }
  missing <- setdiff(nodes, best$nodes)
  if (length(missing))
    warning(length(missing), " support labels could not be placed; enlarge the device",
            call. = FALSE)
  invisible(list(tip.cex = tip.cex, support.cex = chosen,
                 unplaced = missing, drawn = length(best$nodes),
                 tip.labels = display.labels[tips],
                 output_file = output_file,
                 support.labels = structure(labs[nodes - n],
                                            names = as.character(nodes))))
}

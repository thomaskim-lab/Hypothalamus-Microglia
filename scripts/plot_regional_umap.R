# Adapted from the lab's adult regional UMAP display workflow (Figure 1B).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !grepl("\\.pdf$", args[2], ignore.case = TRUE)) {
  stop("Usage: Rscript scripts/plot_regional_umap.R <coordinates.csv[.gz]> <output.pdf>",
       call. = FALSE)
}

coordinates <- read.csv(args[1], check.names = FALSE)
required_columns <- c("region", "UMAP_1", "UMAP_2")
if (!all(required_columns %in% names(coordinates)) || anyDuplicated(names(coordinates))) {
  stop("Input must have unique column names and include region, UMAP_1, and UMAP_2.",
       call. = FALSE)
}

region_colors <- c(Cortex = "#42749C", Hypothalamus = "#B55B3D")
if (anyNA(coordinates$region) || !setequal(coordinates$region, names(region_colors))) {
  stop("Input must contain both regions, Cortex and Hypothalamus, with no other labels.",
       call. = FALSE)
}

x <- coordinates$UMAP_1
y <- coordinates$UMAP_2
if (!is.numeric(x) || !is.numeric(y) || any(!is.finite(x)) || any(!is.finite(y))) {
  stop("UMAP_1 and UMAP_2 must contain finite numeric coordinates.", call. = FALSE)
}

plot_regions <- function(output_path) {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  pdf(output_path, width = 7.2, height = 3.6)
  on.exit(dev.off())
  par(mfrow = c(1, 2), mar = c(4.0, 3.8, 2.8, 0.8))

  x_limits <- range(x) + c(-0.6, 0.6)
  y_limits <- range(y) + c(-0.5, 0.5)
  for (region in names(region_colors)) {
    highlight <- coordinates$region == region
    plot(x, y, type = "n", xlim = x_limits, ylim = y_limits, asp = 1,
         xlab = "UMAP 1", ylab = "UMAP 2", main = region, bty = "l")
    points(x, y, pch = 16, cex = 0.35, col = adjustcolor("#C7CBCE", alpha.f = 0.70))
    points(x[highlight], y[highlight], pch = 16, cex = 0.58,
           col = adjustcolor(region_colors[[region]], alpha.f = 0.82))
  }
}

plot_regions(args[2])

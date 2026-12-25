#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("usage: plot_permutation_validation.R SUMMARY_DIR OUTPUT_PREFIX")
}
summary_dir <- args[[1]]
output_prefix <- args[[2]]
dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)

summary <- read.table(file.path(summary_dir, "permutation_growth_summary.tsv"),
                      sep = "\t", header = TRUE, check.names = FALSE,
                      comment.char = "", quote = "")
curves <- read.table(file.path(summary_dir, "permutation_curves.tsv"),
                     sep = "\t", header = TRUE, check.names = FALSE,
                     comment.char = "", quote = "")

metric_names <- c("pan_q0", "common_q0.1", "core_q0.95")
metric_labels <- c("Pan (q=0)", "Common (q=0.10)", "Core (q=0.95)")
colors <- c("#1B6CA8", "#E76F51", "#2A9D8F")

draw_figure <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  par(mfrow = c(1, 2), mar = c(4.4, 4.6, 2.4, 1.0),
      mgp = c(2.8, 0.8, 0), las = 1)

  plot(NA, xlim = c(1, 26), ylim = c(2.48, 3.03),
       xlab = "Number of haplotypes", ylab = "Sequence length (Gb)",
       main = "A  Exact quorum curves; q=0 validation")
  for (i in seq_along(metric_names)) {
    dat <- summary[summary$metric == metric_names[[i]], ]
    lines(dat$k, dat$exact_bp / 1e9, col = colors[[i]], lwd = 2.5)
  }
  pan <- summary[summary$metric == "pan_q0", ]
  polygon(c(pan$k, rev(pan$k)),
          c(pan$q2.5_bp, rev(pan$q97.5_bp)) / 1e9,
          col = adjustcolor(colors[[1]], alpha.f = 0.17), border = NA)
  lines(pan$k, pan$permutation_mean_bp / 1e9,
        col = colors[[1]], lwd = 1.6, lty = 2)
  legend("bottomright", metric_labels, col = colors, lwd = 2.5,
         lty = 1, bty = "n", cex = 0.83)
  legend("topright", c("Exact", "q=0 permutation mean", "q=0 95% range"),
         col = c("black", colors[[1]], adjustcolor(colors[[1]], alpha.f = 0.2)),
         lwd = c(2.5, 1.6, 8), lty = c(1, 2, 1), bty = "n", cex = 0.78)

  plot(NA, xlim = c(1, 26), ylim = c(2.77, 3.025),
       xlab = "Number of haplotypes", ylab = "Pan sequence length (Gb)",
       main = "B  Pan curves across random orders")
  for (permutation in unique(curves$permutation)) {
    dat <- curves[curves$permutation == permutation, ]
    lines(dat$k, dat$pan_q0 / 1e9,
          col = adjustcolor("#777777", alpha.f = 0.15), lwd = 0.7)
  }
  polygon(c(pan$k, rev(pan$k)),
          c(pan$q2.5_bp, rev(pan$q97.5_bp)) / 1e9,
          col = adjustcolor("#1B6CA8", alpha.f = 0.22), border = NA)
  lines(pan$k, pan$exact_bp / 1e9, col = "#D1495B", lwd = 2.7)
  lines(pan$k, pan$permutation_mean_bp / 1e9,
        col = "#1B6CA8", lwd = 2.0, lty = 2)
  legend("bottomright", c("100 random orders", "95% range", "Exact", "Permutation mean"),
         col = c("#999999", adjustcolor("#1B6CA8", alpha.f = 0.35),
                 "#D1495B", "#1B6CA8"),
         lwd = c(1, 8, 2.7, 2.0), lty = c(1, 1, 1, 2), bty = "n", cex = 0.80)
}

pdf(paste0(output_prefix, ".pdf"), width = 10.5, height = 4.9,
    useDingbats = FALSE)
draw_figure()
dev.off()

png(paste0(output_prefix, ".png"), width = 1890, height = 880, res = 180)
draw_figure()
dev.off()

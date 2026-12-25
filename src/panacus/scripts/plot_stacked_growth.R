#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("usage: plot_stacked_growth.R GROWTH_TSV OUTPUT_PREFIX")
}

growth_file <- args[[1]]
output_prefix <- args[[2]]
dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)
lines <- readLines(growth_file)
lines <- lines[grepl("^[0-9]+\\t", lines)]
growth <- read.table(
  text = lines,
  sep = "\t",
  header = FALSE,
  col.names = c("k", "pan", "common_or_higher", "core")
)
growth <- growth[growth$k > 0, ]
if (nrow(growth) != 26) {
  stop(sprintf("expected 26 exact growth points, observed %d", nrow(growth)))
}

# The quorum curves are nested. Convert them to non-overlapping strata so
# each bar height equals the expected non-reference pangenome size.
growth$common <- growth$common_or_higher - growth$core
growth$rare <- growth$pan - growth$common_or_higher
tol <- 1e-6
if (any(growth$common < -tol) || any(growth$rare < -tol)) {
  stop("growth curves are not nested; cannot construct stacked categories")
}
growth$common <- pmax(growth$common, 0)
growth$rare <- pmax(growth$rare, 0)

plot_data <- rbind(growth$core, growth$common, growth$rare) / 1e6
rownames(plot_data) <- c("Core (>=95%)", "Common (10-<95%)", "Rare (<10%)")
colors <- c("#F2544B", "#42B8C5", "#36A875")

summary <- data.frame(
  haplotypes = growth$k,
  pan_bp = round(growth$pan),
  core_ge95_bp = round(growth$core),
  common_10_to_lt95_bp = round(growth$common),
  rare_lt10_bp = round(growth$rare),
  common_or_higher_ge10_bp = round(growth$common_or_higher)
)
write.table(
  summary,
  paste0(output_prefix, ".summary.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

draw_growth <- function() {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  par(mar = c(4.7, 5.0, 1.0, 0.8), mgp = c(3.0, 0.8, 0), las = 1)

  ymax <- max(colSums(plot_data)) * 1.08
  mids <- barplot(
    plot_data,
    beside = FALSE,
    col = colors,
    border = NA,
    space = 0.18,
    ylim = c(0, ymax),
    axes = FALSE,
    xlab = "",
    ylab = "CHM13-non-reference sequence (Mb)"
  )
  axis(2, las = 1)
  selected <- c(1, 5, 10, 15, 20, 26)
  axis(1, at = mids[selected], labels = selected)
  mtext("Number of haplotypes", side = 1, line = 2.8)
  box(bty = "l")
  legend(
    "topleft",
    legend = rownames(plot_data),
    fill = colors,
    border = NA,
    bty = "n",
    cex = 0.88,
    inset = c(0.015, 0.015)
  )
  mtext(
    "Exact expected growth; 13 individuals (trio offspring excluded)",
    side = 3,
    line = -0.8,
    adj = 1,
    cex = 0.72,
    col = "#555555"
  )
}

pdf(paste0(output_prefix, ".pdf"), width = 7.2, height = 5.1,
    useDingbats = FALSE)
draw_growth()
dev.off()

png(paste0(output_prefix, ".png"), width = 1440, height = 1020, res = 200)
draw_growth()
dev.off()

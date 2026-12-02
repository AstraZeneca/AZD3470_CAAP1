#!/usr/bin/env Rscript
# ------------------------------------------------------------------
# Promoter methylation heatmap (probe-based EM-seq methylome panel)
# Genes with a probe spanning the TSS; probes within TSS +/- 2 kb are shown.
#
# Input : tab-separated table of average methylation (0-1) per panel probe
#         (column "panel_region" = chr:start-end; remaining columns = samples
#         named <cell line>_rep<1-3>).
# Output: PNG (600 dpi) and PDF heatmap with red triangles marking each TSS.
# Requires: pheatmap (installed automatically if missing); gtable and grid are installed with it
# ------------------------------------------------------------------
# Install pheatmap automatically if it is not already installed, then load it
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap", repos = "https://cloud.r-project.org")
}
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  stop("pheatmap could not be installed. Try running install.packages('pheatmap') manually, ",
       "or check your CRAN mirror / proxy settings.")
}
library(pheatmap)

## ---- 1. Paths (EDIT THESE) --------------------------------------
# Directory containing the methylation table, and where outputs will be written.
data_dir  <- "path/to/data"                                   # <-- set to your data directory
meth_file <- file.path(data_dir, "meth_by_panel.ave_meth.tsv") # tab-separated: panel_region + sample columns
out_dir   <- data_dir                                          # <-- set to an output directory if different
out_png   <- file.path(out_dir, "methylation_heatmap_TSS_spanning.png")
out_pdf   <- file.path(out_dir, "methylation_heatmap_TSS_spanning.pdf")

## ---- 2. TSS +/- 2 kb table (chr9) -------------------------------
tss <- data.frame(
  gene = c("FOCAD (NM_001375570.1)", "MTAP", "CDKN2A (NM_000077.5)",
           "CDKN2A (NM_058195.4)", "IFNA8", "IFNA2", "KLHL9", "IFNA5",
           "IFNA14", "IFNA7", "HACD4"),
  strand = c("plus", "plus", "minus", "minus", "plus", "minus", "minus",
             "minus", "minus", "minus", "minus"),
  tss    = c(20684259, 21802636, 21974857, 21994392, 21409117, 21385398,
             21335404, 21305313, 21240005, 21202205, 21031640),
  minus2kb = c(20682259, 21800636, 21972857, 21992392, 21407117, 21383398,
               21333404, 21303313, 21238005, 21200205, 21029640),
  plus2kb  = c(20686259, 21804636, 21976857, 21996392, 21411117, 21387398,
               21337404, 21307313, 21242005, 21204205, 21033640),
  stringsAsFactors = FALSE
)
chrom <- "chr9"

## ---- 3. Read methylation data (tab-separated) --------------------
meth <- read.delim(meth_file, header = TRUE, sep = "\t",
                   check.names = FALSE, stringsAsFactors = FALSE)
meth <- meth[grepl(paste0("^", chrom, ":"), meth$panel_region), ]

coords <- do.call(rbind, strsplit(sub(paste0("^", chrom, ":"), "", meth$panel_region), "-"))
meth$start <- as.numeric(coords[, 1])
meth$end   <- as.numeric(coords[, 2])
meth <- meth[order(meth$start), ]

## ---- 4. Select probes in each TSS +/- 2 kb window ----------------
keep_idx <- integer(0)
tss_label <- character(nrow(meth))           # gene name(s) for the probe spanning each TSS
for (i in seq_len(nrow(tss))) {
  in_win <- which(meth$end >= tss$minus2kb[i] & meth$start <= tss$plus2kb[i])
  keep_idx <- union(keep_idx, in_win)
  spans <- which(meth$start <= tss$tss[i] & meth$end >= tss$tss[i])
  if (length(spans) == 0) {
    warning("No probe spans the TSS of ", tss$gene[i])
  } else {
    sp <- spans[1]
    tss_label[sp] <- ifelse(tss_label[sp] == "", tss$gene[i],
                            paste(tss_label[sp], tss$gene[i], sep = " / "))
  }
}
keep_idx <- sort(keep_idx)
probes   <- meth[keep_idx, ]
tss_label <- tss_label[keep_idx]

## ---- 5. Build matrix: rows = samples, columns = probes -----------
sample_cols <- c(paste0("HDLM2_rep", 1:3), paste0("KMH2_rep", 1:3),
                 paste0("L1236_rep", 1:3), paste0("L428_rep", 1:3),
                 paste0("L540_rep", 1:3))
mat <- t(as.matrix(probes[, sample_cols]))
mode(mat) <- "numeric"

probe_names <- sub(paste0("^", chrom, ":"), "", probes$panel_region)
colnames(mat) <- probe_names       # x-axis labels = probe coordinates only

# Probes that span a TSS (these get a red triangle + gene label under the x axis)
tss_idx <- which(tss_label != "")

## ---- 6. Row labels ------------------------------------------------
# No annotation strips/legends: the row labels on the right (cell line + replicate) are enough.

## ---- 7. Heatmap -------------------------------------------------
cols   <- colorRampPalette(c("white", "#00008B"))(100)   # 0 = white, 1 = dark blue
breaks <- seq(0, 1, length.out = 101)

ph <- pheatmap::pheatmap(mat,
         color = cols, breaks = breaks,
         cluster_rows = FALSE, cluster_cols = FALSE,
         gaps_row = seq(3, 12, by = 3),               # separate cell lines (triplicates)
         border_color = NA,
         fontsize = 9, fontsize_col = 6,
         angle_col = 90,
         main = "Promoter methylation: probes within TSS +/- 2 kb (genes with a probe spanning the TSS)",
         legend_breaks = c(0, 0.25, 0.5, 0.75, 1),
         legend_labels = c("0", "0.25", "0.5", "0.75", "1 (methylated)"),
         silent = TRUE)

## ---- 8. Add red TSS triangles + gene labels under the x axis -------
gt  <- ph$gtable
lay <- gt$layout
mrow <- lay[lay$name == "matrix", ]
crow <- lay[lay$name == "col_names", ]
if (nrow(crow) == 0) stop("Could not find the x-axis labels in the pheatmap layout.")

n_col   <- ncol(mat)
x_pos   <- grid::unit((tss_idx - 0.5) / n_col, "npc")          # centre of each TSS probe column
lab_txt <- tss_label[tss_idx]
lab_h   <- grid::unit(min(max(nchar(lab_txt)) * 0.19 + 0.8, 8), "cm")
extra_h <- grid::unit(0.45, "cm") + lab_h

gt <- gtable::gtable_add_rows(gt, extra_h, pos = crow$b)
# shrink the heatmap body by the same amount so everything still fits on the page
gt$heights[mrow$t] <- gt$heights[mrow$t] - extra_h
new_row <- crow$b + 1

tri <- grid::pointsGrob(x = x_pos, y = rep(grid::unit(1, "npc") - grid::unit(0.25, "cm"), length(tss_idx)),
                        pch = 17, size = grid::unit(7, "pt"),
                        gp = grid::gpar(col = "red", fill = "red"))
txt <- grid::textGrob(lab_txt, x = x_pos, y = grid::unit(1, "npc") - grid::unit(0.55, "cm"),
                      rot = 90, hjust = 1, vjust = 0.5,
                      gp = grid::gpar(col = "red", fontsize = 7))
gt <- gtable::gtable_add_grob(gt, list(tri, txt), t = new_row, b = new_row,
                              l = mrow$l, r = mrow$r, clip = "off",
                              name = c("tss_triangles", "tss_labels"))

## ---- 9. Export (PNG + PDF, high resolution) ------------------------
w <- max(14, ncol(mat) * 0.28)
h <- 10

png(out_png, width = w, height = h, units = "in", res = 600)
grid::grid.newpage(); grid::grid.draw(gt); invisible(dev.off())

pdf(out_pdf, width = w, height = h)
grid::grid.newpage(); grid::grid.draw(gt); invisible(dev.off())

message("Saved:\n  ", out_png, "\n  ", out_pdf)

# Figure S13A: MTAP copy number vs MTAP mRNA in HL cell lines.
# Figure S13D: MTAP mRNA vs MTAP promoter methylation in HL cell lines.
# HDMYZ is excluded (misannotated; CDKN2A homozygous deletion).
# Also writes the HL table used by figure_S13F_code.py.

source("ccle_data.R")

theme_set(theme_minimal())

hl_scatter <- function(x, y, xlab, ylab) {
  ggplot(HL_mtap_copy_number_exp_methyl, aes(.data[[x]], .data[[y]])) +
    geom_point(show.legend = FALSE, color = "black", size = 2) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.05) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.05) +
    theme(axis.line.x = element_line(color = "black"),
          axis.line.y = element_line(color = "black"),
          axis.text.x = element_text(size = 10),
          axis.text.y = element_text(size = 10),
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12)) +
    labs(x = xlab, y = ylab) +
    geom_text_repel(aes(label = stripped_cell_line_name), size = 7)
}

p <- hl_scatter("Copy Number: MTAP", "mRNA expression (RNAseq): MTAP",
                "log2 Copy Number: MTAP", "log2 mRNA expression (RNAseq): MTAP")
ggsave("output/figure_S13A_HL_MTAP_copy_number_vs_expression.png", p, units = "in", width = 8 * .6, height = 6 * .6,
       dpi = 300)

p <- hl_scatter("mRNA expression (RNAseq): MTAP", "MTAP_methyl",
                "mRNA expression (RNAseq): MTAP", "DNA methylation: MTAP")
ggsave("output/figure_S13D_HL_MTAP_expression_vs_methylation.png", p, units = "in", width = 8 * .6, height = 6 * .6,
       dpi = 300)

HL_mtap_copy_number_exp_methyl %>%
  dplyr::select(stripped_cell_line_name, MTAP_cn, `Copy Number: MTAP`, `mRNA expression (RNAseq): MTAP`, MTAP_methyl,
                `mRNA expression (RNAseq): CDKN2A`, CDKN2A_methyl) %>%
  write_tsv("output/figure_S13_HL_values.tsv")

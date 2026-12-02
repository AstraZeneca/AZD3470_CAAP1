# Figure 7A: MTAP copy number vs MTAP mRNA across CCLE cell lines with MTAP promoter RRBS data.
# Both axes are log2(x + 0.1) of values that are already log-scaled: CCLE_gene_cn is log2(relative CN + 1) and
# CCLE_expression_v2 is log2(TPM + 1), the values shown on the DepMap portal. The plotted values are therefore not
# DepMap portal values. The boxed region (x > 0, y < 0) corresponds to relative CN > 0.87 and MTAP < 0.87 TPM.

source("ccle_data.R")

theme_set(theme_minimal())

disease_colors <- c("Bladder Cancer" = "#000000", "Breast Cancer" = "#004949",
                    "Diffuse Large B-cell Lymphoma (DLBCL)" = "#009292", "Esophageal Cancer" = "#ff6db6",
                    "Hodgkins" = "red", "Kidney Cancer" = "#490092", "Leukemia" = "#006ddb", "Lung Cancer" = "#b66dff",
                    "Non-Hodgkins" = "#6db6ff", "Ovarian Cancer" = "#00AFBB", "Pancreatic Cancer" = "#920000",
                    "Sarcoma" = "#924900", "Skin Cancer" = "#db6d00")

p <- ggplot(mtap_copy_number_exp_methyl, aes(`Copy Number: MTAP`, `mRNA expression (RNAseq): MTAP`, color = Disease)) +
  geom_point(show.legend = TRUE) +
  scale_color_manual(values = disease_colors, breaks = names(disease_colors)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.05) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.05) +
  labs(x = "Log2 Copy Number: MTAP") +
  theme(legend.text = element_text(size = 10), legend.spacing.y = unit(0.001, "cm"))
ggsave("output/figure_7A_MTAP_copy_number_vs_expression.png", p, units = "in", width = 7 * 1.3, height = 3 * 1.3,
       dpi = 300)

mtap_copy_number_exp_methyl %>%
  dplyr::filter(`Copy Number: MTAP` > 0, `mRNA expression (RNAseq): MTAP` < 0) %>%
  dplyr::select(stripped_cell_line_name, Disease, `Copy Number: MTAP`, `mRNA expression (RNAseq): MTAP`) %>%
  arrange(`mRNA expression (RNAseq): MTAP`) %>%
  write_tsv("output/figure_7A_lines_in_box.tsv")

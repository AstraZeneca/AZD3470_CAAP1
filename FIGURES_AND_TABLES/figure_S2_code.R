# Figure S2D: AZD3470 log10 GI50 in MTAP-null lines of the 10-day Horizon panel, coloured by cancer type.
# Figure S2E: GSK3326595 10-day Horizon waterfall, MTAP status by copy number.

source("horizon_data.R")
library(ggpubr)

color_map <- c("Lung Cancer" = "red", "Gastric cancer" = "blue", "Pancreatic cancer" = "skyblue",
               "Esophagus squamous" = "#4cbb17", "Bladder cancer" = "#BBBE70", "Head and neck cancer" = "#FF69B4",
               "Prostate Cancer" = "purple", "Melanoma" = "brown", "Ovarian cancer" = "orange",
               "Endometrial Cancers" = "darkgreen", "Breast Cancer" = "#f1c0b9", "Kidney cancer" = "green3",
               "Liver cancer" = "darkgrey", "Colorectal cancer" = "darkred", "Rhabdoid tumor" = "darkblue",
               "Liver Cancer" = "grey", "Cholangiocarcinoma" = "darkgrey", "Mesothelioma" = "green",
               "Sarcoma" = "#2b547e", "Gallbladder adenocarcinoma" = "#98AFC7")

create_waterfall <- function(data_in, fill_var, palette, legend_title, intitle) {
  toplot <- data_in[order(data_in$log10_GI50, decreasing = TRUE), ]
  toplot$xlab_group <- factor(toplot$Cell_Line_Name, levels = unique(toplot$Cell_Line_Name))
  ggbarplot(toplot, x = "xlab_group", y = "log10_GI50", fill = fill_var, color = fill_var,
            legend.title = legend_title, xlab = "", ylab = "log10 GI50 (µM)") +
    scale_fill_manual(values = palette) +
    scale_color_manual(values = palette) +
    rremove("x.text") + rremove("x.ticks") +
    theme(panel.border = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.line.x = element_blank()) +
    ylim(-2.3, 2.3) +
    ggtitle(intitle) +
    labs(caption = paste("n =", nrow(toplot)))
}

p <- create_waterfall(dplyr::filter(azd3470, MTAP_status == "MTAP DEL"), "CancerType", color_map, "Lineage",
                      "10days-assay Waterfall Lineage vs AZD3470 log10 GI50 for MTAP DEL")
ggsave("output/figure_S2D_AZD3470_MTAPnull_by_cancer_type.pdf", p, width = 8 * 1.4, height = 5 * 1.4)

gsk <- gsk3326595 %>%
  mutate(MTAP_status = factor(MTAP_status, levels = c("MTAP WT", "MTAP DEL"), labels = c("MTAP WT", "MTAP null")))
p <- create_waterfall(gsk, "MTAP_status", c("MTAP WT" = "#0000FF", "MTAP null" = "#ff8000"), "MTAP status:",
                      "10days-assay Waterfall MTAP del vs GSK log10 GI50")
ggsave("output/figure_S2E_GSK3326595_waterfall.pdf", p, width = 8, height = 3)

write_tsv(gsk, "output/figure_S2E_GSK3326595_table.tsv")

azd3470 %>%
  dplyr::filter(MTAP_status == "MTAP DEL") %>%
  count(CancerType, name = "n_MTAP_null_lines") %>%
  write_tsv("output/figure_S2D_counts.tsv")

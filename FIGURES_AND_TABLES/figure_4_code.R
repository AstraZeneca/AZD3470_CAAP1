# Figure 4D: Pearson correlation of gene expression with AZD3470 response across MTAP-null NSCLC PDX models.
# Response is the inverted TGI (tumour volume relative to vehicle, %), so a positive correlation means that low
# expression goes with stronger response. CAAP1 shows the strongest correlation.

library(tidyverse)
library(readxl)
library(ggrepel)
options(readr.show_col_types = FALSE)

screen_hits <- c("CAAP1", "CNOT4", "KCTD5", "LATS2", "NF2", "PDCD10", "PTEN", "TSC1", "TSC2", "UBE2F", "ZC3H14")

rna_df <- read_excel("data/PDX_RNAseq_TPM_n103.xlsx") %>%
  dplyr::select(-"Ensembl ID (Human)") %>%
  dplyr::rename(Gene = "Gene Symbol (Human)")
tgi_df <- read_excel("data/PDX_PRMT5_refresh_JU.xlsx", .name_repair = "unique_quiet") %>% rename_with(str_trim)
new_tgi <- read_excel("data/Revised TGI PDX screen_Oct_204.xlsx")

new_tgi$Model <- gsub("[-#]", "_", new_tgi$Model)
new_tgi$Model[grepl("^LD[12]|^BLCU", new_tgi$Model)] <- gsub("_", "-", new_tgi$Model[grepl("^LD[12]|^BLCU", new_tgi$Model)])
new_tgi <- new_tgi %>% dplyr::filter(!Model %in% c("LU11713", "LU2551"))  # SCLC

tgi_df <- right_join(tgi_df %>% dplyr::rename(Model = `Model name`), new_tgi, by = "Model") %>%
  dplyr::select(Model_name = Model, `Tumor type`, inverted_TGI = `Inverted TGI`)

cancer_genes <- data.table::fread("data/CRISPRGeneList_cancerGene_Merged.tsv")$Gene

merged_data <- rna_df %>%
  pivot_longer(cols = -Gene, names_to = "Model_name", values_to = "Expression") %>%
  inner_join(tgi_df, by = "Model_name") %>%
  dplyr::filter(Gene %in% cancer_genes) %>%
  mutate(Expression = log2(as.numeric(Expression) + 0.001))

high_MTAP_models <- merged_data %>%
  dplyr::filter(Gene == "MTAP", Expression > log2(5 + 0.001)) %>%
  pull(Model_name)

merged_data <- merged_data %>%
  dplyr::filter(!Model_name %in% high_MTAP_models,
                `Tumor type` %in% c("Lung", "Lung Cancer", "Lung cancer", "NSCLC"))

correlation_results <- merged_data %>%
  group_by(Gene) %>%
  dplyr::filter(n() >= 3) %>%
  summarise(n_obs = n(),
            correlation = cor(Expression, inverted_TGI, use = "pairwise.complete.obs"),
            p_value = cor.test(Expression, inverted_TGI, use = "pairwise.complete.obs")$p.value,
            .groups = "drop") %>%
  mutate(FDR = p.adjust(p_value, method = "BH"),
         log10_pvalue = -log10(p_value),
         label = ifelse(Gene %in% screen_hits, Gene, "")) %>%
  arrange(desc(abs(correlation)))
write_tsv(correlation_results, "output/figure_4D_correlation_results.tsv")
cat("NSCLC PDX models:", n_distinct(merged_data$Model_name), "\n")

p <- ggplot(correlation_results, aes(x = correlation, y = log10_pvalue)) +
  geom_point(alpha = 0.6, color = "#4A90E2", size = 2.25) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_text_repel(aes(label = label), size = 3.25, box.padding = 0.35, point.padding = 0.5, segment.color = "grey50",
                  max.overlaps = Inf) +
  labs(title = "Volcano Plot of Gene Correlations - Lung Cancer", x = "Correlation with TGI", y = "-log10(p-value)") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 15.6, face = "bold"), axis.title = element_text(size = 13),
        axis.text = element_text(size = 10.4))
ggsave("output/figure_4D_PDX_expression_vs_response_volcano.png", p, width = 8, height = 5, dpi = 192)

# CCLE MTAP / CDKN2A copy number (21Q3), expression (20Q2) and RRBS TSS methylation.
# Sourced by figure_7_code.R and figure_S13_code.R.

library(tidyverse)
library(ggrepel)
options(readr.show_col_types = FALSE)

ccle_sample_info <- read_csv("data/sample_info_v2.csv")
indication_information <- dplyr::select(ccle_sample_info, CCLE_Name, DepMap_ID)

read_rrbs <- function(file, gene) {
  rrbs <- read_tsv(file)
  rrbs <- rrbs[-1:-2, ]
  rrbs[rrbs == "NaN"] <- NA
  rrbs %>%
    dplyr::mutate(across(starts_with(gene), as.numeric)) %>%
    dplyr::mutate(methyl = rowMeans(dplyr::select(., starts_with(gene)), na.rm = TRUE)) %>%
    dplyr::rename(CCLE_Name = cluster_id) %>%
    inner_join(indication_information, by = "CCLE_Name") %>%
    dplyr::select(DepMap_ID, methyl)
}

mtap_methyl <- read_rrbs("data/transposed_MTAP_RRBS_tss_CpG_clusters_20181022.txt", "MTAP") %>%
  dplyr::rename(MTAP_methyl = methyl)
cdkn2a_methyl <- read_rrbs("data/transposed_CDKN2A_RRBS_tss_CpG_clusters_20181022.txt", "CDKN2A") %>%
  dplyr::rename(CDKN2A_methyl = methyl)

copy_number <- read_csv("data/CCLE_gene_cn.csv", col_select = c(1, `MTAP (4507)`))
colnames(copy_number) <- c("DepMap_ID", "MTAP_cn")

expression <- read_csv("data/CCLE_expression_v2.csv", col_select = c(1, `MTAP (4507)`, `CDKN2A (1029)`))
colnames(expression) <- c("DepMap_ID", "MTAP_exp", "CDKN2A_exp")
expression$`mRNA expression (RNAseq): MTAP` <- log2(expression$MTAP_exp + 0.1)
expression$`mRNA expression (RNAseq): CDKN2A` <- log2(expression$CDKN2A_exp + 0.1)

mtap_copy_number_exp_methyl <- full_join(copy_number, ccle_sample_info, by = "DepMap_ID") %>%
  inner_join(expression, by = "DepMap_ID") %>%
  inner_join(mtap_methyl, by = "DepMap_ID") %>%
  left_join(cdkn2a_methyl, by = "DepMap_ID") %>%
  mutate(`Copy Number: MTAP` = log2(MTAP_cn + 0.1),
         Disease = if_else(grepl("Rhabdoid", primary_disease), "Sarcoma",
                   if_else(grepl("Bone", primary_disease), "Sarcoma",
                   if_else(primary_disease != "Lymphoma", primary_disease,
                   if_else(grepl("Non-Hodgkins", Subtype), "Non-Hodgkins",
                   if_else(grepl("T-cell", Subtype), "T-cell",
                   if_else(grepl("Hodgkins", Subtype), "Hodgkins", Subtype))))))) %>%
  drop_na(Disease)

HL_mtap_copy_number_exp_methyl <- mtap_copy_number_exp_methyl %>%
  dplyr::filter(Disease == "Hodgkins", stripped_cell_line_name != "HDMYZ")

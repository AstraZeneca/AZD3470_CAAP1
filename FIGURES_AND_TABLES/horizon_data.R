# Horizon 10-day cell panel (AZD3470 / GSK3326595) with DepMap MTAP copy-number status.
# Sourced by figure_1_code.R and figure_S2_code.R.

library(tidyverse)
library(readxl)
options(readr.show_col_types = FALSE)

ccle_model <- read_csv("data/Model.csv") %>% dplyr::rename(DepMap_ID = ModelID)
ccle_cn <- read_csv("data/OmicsCNGene.csv", col_select = c(1, starts_with("MTAP ("))) %>%
  dplyr::rename(DepMap_ID = `...1`)
colnames(ccle_cn) <- c("DepMap_ID", "MTAP_CN")

MTAP_cn_with_model_info <- left_join(ccle_cn, ccle_model, by = "DepMap_ID") %>%
  dplyr::select(StrippedCellLineName, DepMap_ID, MTAP_CN) %>%
  mutate(MTAP_status = if_else(MTAP_CN < 0.3, "MTAP DEL", "MTAP WT"))

azsc_cell_table <- read_csv("data/CellTable.csv") %>%
  dplyr::select(StrippedCellLineName = CELL_LINE_NAME, CancerType = PharmCor_Classification)

clean_cancer_type <- function(x) {
  x <- paste(toupper(substring(x, 1, 1)), substring(x, 2), sep = "")
  x <- gsub("_", " ", x)
  x[x %in% c("Breast cancer", "Breast ductal carcinoma")] <- "Breast Cancer"
  x[x %in% c("Prostate cancer")] <- "Prostate Cancer"
  x[x %in% c("Liver cancer")] <- "Liver Cancer"
  x[x %in% c("Melanoma", "Metastasis, melanoma", "Metastasis,melanoma")] <- "Melanoma"
  x[x %in% c("Endometrial adenocarcinoma", "Endometrial cancer")] <- "Endometrial Cancers"
  x[x %in% c("NSCLC", "SCLC")] <- "Lung Cancer"
  x[x %in% c("NANA")] <- NA
  x
}

annotate_horizon <- function(horizon) {
  horizon %>%
    left_join(azsc_cell_table, by = "StrippedCellLineName") %>%
    mutate(CancerType = case_when(StrippedCellLineName == "HEP3B217" ~ "Liver Cancer",
                                  StrippedCellLineName == "PECAPJ41CLONED2" ~ "Head and neck cancer",
                                  TRUE ~ CancerType),
           CancerType = clean_cancer_type(CancerType)) %>%
    left_join(MTAP_cn_with_model_info, by = "StrippedCellLineName") %>%
    dplyr::rename(Cell_Line_Name = StrippedCellLineName) %>%
    dplyr::filter(!is.na(MTAP_status), !is.na(log10_GI50)) %>%
    distinct(Cell_Line_Name, .keep_all = TRUE)
}

azd3470 <- read_excel("data/AZD3470 Horizon LTA data.xlsx") %>%
  left_join(read_csv("data/Horizon_LTA_Cell_Name_Table.csv"), by = "Horizon_Cell_Line_Name") %>%
  dplyr::select(StrippedCellLineName = stripped_cell_line_name, GI50 = `LTA GI50 (µM)`) %>%
  mutate(log10_GI50 = log10(GI50)) %>%
  annotate_horizon()

gsk3326595 <- read_csv("data/GSK_LTA_pharmacology_final_2024.csv") %>%
  dplyr::select(StrippedCellLineName, GI50, log10_GI50) %>%
  annotate_horizon()

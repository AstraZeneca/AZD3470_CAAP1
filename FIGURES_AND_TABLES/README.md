# AZD3470 primary pharmacology paper: bioinformatics code

Code for the cell-panel, TCGA, PDX expression and CCLE/DepMap panels of
"CAAP1 loss enhances the activity of AZD3470, an MTA-cooperative PRMT5 inhibitor with efficacy in MTAP-deleted and
MTAP-silenced tumors".

| Script | Panels | Output (`output/`) |
|---|---|---|
| `figure_1G_code.R` | Fig. 1G | geometric-mean GI50 table; per-line table for Fig. 1F |
| `figure_1F_code.py` | Fig. 1F | waterfall |
| `figure_S2_code.R` | Fig. S2D, S2E | MTAP-null waterfall by cancer type, GSK3326595 waterfall |
| `figure_S2E_pptx_code.py` | Fig. S2E | editable PowerPoint version of the GSK3326595 waterfall (native shapes, all 129 lines) |
| `figure_4_code.R` | Fig. 4D | expression vs response volcano, correlation table |
| `figure_4_S8_cbioportal_code.py` | Fig. 4B, 4C, S8A | HOMDEL frequencies and overlaps with MTAP / CDKN2A |
| `figure_7_code.R` | Fig. 7A | MTAP copy number vs mRNA, lines in the boxed region |
| `figure_S13_code.R` | Fig. S13A, S13D | HL scatter plots; HL values for Fig. S13F |
| `figure_S13F_code.py` | Fig. S13F | HL CDKN2A scatter plot |
| `S_Table_4_code.py` | Supplementary Table S4a | MTAP HOMDEL x truncating-mutation co-occurrence |

`horizon_data.R` and `ccle_data.R` hold the shared data preparation and are sourced by the figure scripts.
Figures 4B, 4C and S8A are cBioPortal OncoPrints of the same query; the script reproduces their numbers.

## Data

Place the input files in `data/` (not tracked).

| File | Source |
|---|---|
| `AZD3470 Horizon LTA data.xlsx`, `GSK_LTA_pharmacology_final_2024.csv` | Horizon (Revvity) 10-day cell panel |
| `Horizon_LTA_Cell_Name_Table.csv`, `CellTable.csv` | cell-line name map and cancer-type annotation |
| `Model.csv`, `OmicsCNGene.csv` | DepMap Public (downloaded 2024-03-12; release not recorded) |
| `DepMap_for_PRMT5.csv` | DepMap portal custom download, 2023-05 (MTAP CN, MTAP RNA) |
| `sample_info_v2.csv`, `CCLE_expression_v2.csv` | DepMap Public 20Q2 |
| `CCLE_gene_cn.csv` | DepMap Public 21Q3 |
| `transposed_MTAP_RRBS_tss_CpG_clusters_20181022.txt`, `transposed_CDKN2A_RRBS_tss_CpG_clusters_20181022.txt` | CCLE 2019 RRBS (`CCLE_RRBS_tss_CpG_clusters_20181022`), MTAP / CDKN2A rows |
| `PDX_RNAseq_TPM_n103.xlsx`, `PDX_PRMT5_refresh_JU.xlsx`, `Revised TGI PDX screen_Oct_204.xlsx` | PDX RNA-seq (TPM) and AZD3470 response |
| `CRISPRGeneList_cancerGene_Merged.tsv` | cancer gene list used to filter the PDX expression data |
| `cbioportal/` | written by `python download_cbioportal_data.py` |

## Run

```
python download_cbioportal_data.py
Rscript figure_1G_code.R
python figure_1F_code.py
Rscript figure_S2_code.R
Rscript figure_4_code.R
Rscript figure_7_code.R
Rscript figure_S13_code.R
python figure_S13F_code.py
python figure_S2E_pptx_code.py
python figure_4_S8_cbioportal_code.py
python S_Table_4_code.py
```

Tested with R 4.4.3 (tidyverse 2.0.0, readxl 1.6.0, ggpubr 1.0.0, ggrepel 0.9.8, data.table 1.18.6) and
Python 3.14 (pandas 3.1, numpy 2.5, scipy 1.18).

## Definitions

* MTAP status (cell lines): MTAP DEL if DepMap relative copy number (OmicsCNGene) < 0.3, otherwise MTAP WT.
* Fig. 1F asterisk: MTAP WT by copy number with MTAP mRNA < 1 TPM.
* Fig. 1G: geometric mean of GI50 with 95% CI from the t distribution of log10 GI50; unpaired t test on log10 GI50.
* Fig. 4D: Pearson correlation of log2(TPM + 0.001) with inverted TGI (tumour volume relative to vehicle, %) across
  MTAP-null NSCLC PDX models (SCLC excluded); a positive correlation means that low expression goes with stronger response.
  The axis label "TGI" refers to this inverted TGI.
* Fig. 7A / S13: copy number log2(CN + 0.1) and expression log2(x + 0.1) of the CCLE values; promoter methylation =
  mean of the RRBS TSS CpG clusters; HDMYZ is excluded from the HL plots.
* TCGA: HOMDEL = GISTIC -2. Table S4a uses the samples with mutation and CNA data (cBioPortal `_cnaseq` lists).

![Maturity level-0](https://img.shields.io/badge/Maturity%20Level-ML--0-red) 

# AZD3470_CAAP1

## Project Description
This repository supports the publication: **CAAP1 loss enhances the activity of AZD3470, an MTA-cooperative PRMT5 inhibitor with efficacy in MTAP-deleted and MTAP-silenced tumors**.

It contains analysis scripts for the following:
- RNA-seq data of CAAP1 KO and CAAP1 WT lung cancer cell lines treated with AZD3470
- RNA-seq data of Hodgkin Lymphoma cell lines treated with AZD3470
- Twist methylome data of Hodgkin Lymphoma cell lines
- Tumor growth data of PDX treated with AZD3470
- Cell-panel (Horizon, DepMap/CCLE), TCGA (cBioPortal) and PDX expression analyses for Figures 1, 4, 7, S2, S8, S13 and Supplementary Table S4a (`FIGURES_AND_TABLES`)

> For research details, biological context, and experimental protocols, please see the publication and the abstract.


## Software Requirements

- Tested platforms: Linux, macOS
- R version: 4.4.3
- Python version: 3.14
- R packages: tidyverse 2.0.0, readxl 1.6.0, ggpubr 1.0.0, ggrepel 0.9.8, data.table 1.18.6
- Python packages: pandas 3.1, numpy 2.5, scipy 1.18
- Other requirements (specific data processing tools) are explained in script headers or subfolder READMEs.


## How to Run / Use the Code

1. Clone the repository.
2. Set up your software environments.
3. Access analysis files.
    - Review and update relevant parameters or datasets as needed for the workflow.
4. Run scripts.
    - Refer to the method section of the publication.

## Maintainer & Authors

- Active maintainer: Hyung Joo Lee
- Contact: hyungjoo.lee@astrazeneca.com
- Authors are listed in [AUTHORS.md](./AUTHORS.md).


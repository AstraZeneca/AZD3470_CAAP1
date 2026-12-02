# Author: Hyung Joo Lee
# Format count and TPM matrices for the KMH2, L428, and L540 RNA-seq analyses.

library(here)
library(tidyverse)
library(EnsDb.Hsapiens.v86)
library(edgeR)

##### 1. Set up and load the input data #####
file.design.table <- here("data/design_table.txt")
file.gene.counts <- here("data/gene.count.csv")
file.gene.tpm <- here("data/gene.TPM.csv")

cell_line_list <- c("KMH2", "L428", "L540")

# meta data
design_table <- read_tsv(file.design.table)

unf.counts <- read.csv(file.gene.counts, row.names = 1)
unf.tpm <- read.csv(file.gene.tpm, row.names = 1)

# subset with the selected cell lines
unf.counts <- unf.counts[, grep(paste(cell_line_list, collapse = "|"), colnames(unf.counts))]
unf.tpm <- unf.tpm[, grep(paste(cell_line_list, collapse = "|"), colnames(unf.tpm))]


##### 2. Filter and reformat the data  #####
rounded_counts <- round(unf.counts, digits = 0)

y <- DGEList(rounded_counts)
keep <- rowSums(cpm(y) > 0.25) >= 2
unf.counts <- unf.counts[keep, ]
rounded_counts <- rounded_counts[keep, ]

unf.tpm <- unf.tpm[keep, ]




##### 3. Change row names from gene ID to gene symbol #####
geneids <- ensembldb::select(EnsDb.Hsapiens.v86, 
                             keys = row.names(unf.counts),
                             keytype = "GENEID",
                             columns = c("SYMBOL","GENEID"))


counts <- unf.counts %>%
  rownames_to_column(var = "GENEID") %>%
  left_join(geneids, join_by(GENEID)) %>%
  mutate(SYMBOL = if_else(is.na(SYMBOL), GENEID, SYMBOL)) %>%
  dplyr::select(-GENEID)
row.names(counts) <- make.names(counts$SYMBOL, unique = T)
counts <- counts[,colnames(counts)!="SYMBOL"]

tpm <- unf.tpm %>%
  rownames_to_column(var = "GENEID") %>%
  left_join(geneids, join_by(GENEID)) %>%
  mutate(SYMBOL = if_else(is.na(SYMBOL), GENEID, SYMBOL)) %>%
  dplyr::select(-GENEID)
row.names(tpm) <- make.names(tpm$SYMBOL, unique = T)
tpm <- tpm[,colnames(tpm)!="SYMBOL"]

log2tpm <- log2(tpm + 0.001)


##### 4. Check the sample names #####
sample.list <- colnames(counts)
design_table <- design_table %>%
  mutate( sample_name = gsub("-", ".", sample_name)) %>%
  dplyr::filter( sample_name %in% sample.list) %>%
  mutate( sample_name = factor(sample_name, levels = sample.list)) %>%
  arrange( sample_name ) 

stopifnot(
  identical(as.character(design_table$sample_name), colnames(counts)),
  identical(as.character(design_table$sample_name), colnames(log2tpm)),
  identical(as.character(design_table$sample_name), colnames(rounded_counts))
)



##### 5. Save the formatted data for the analysis #####
file.round.counts <- here("data/formatted_data/PRMT5_HL_integer_counts.csv")
file.counts <- here("data/formatted_data/PRMT5_HL_counts.csv")
file.log2tpm <- here("data/formatted_data/PRMT5_HL_log2TPM.csv")

write.csv(rounded_counts, file.round.counts, row.names = T, quote = F)
write.csv(counts, file.counts, row.names = T, quote = F)
write.csv(log2tpm, file.log2tpm, row.names = T, quote = F)



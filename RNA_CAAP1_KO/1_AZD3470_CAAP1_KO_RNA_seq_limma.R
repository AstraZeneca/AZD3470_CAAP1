# Author: Hyung Joo Lee
# Run limma differential-expression analyses for CAAP1 knockout and AZD3470 treatment.

library(here)
library(tidyverse)
library(rtracklayer)

library(edgeR)
library(ggpubr)

library(patchwork)

source(here("rna.epi.tools/R/analysis_functions.R"))
source(here("rna.epi.tools/R/plotting_functions.R"))


##### 1. Set up the input data and parameters #####
file.gene.counts <- here("data/gene.count.csv")
file.design.table <- here("data/design_table_caap1_only.csv")
file.gene.tpm <- here("data/gene.TPM.csv")

design_table <- read.csv(file = file.design.table) 
unf.counts <- read.csv(file = file.gene.counts, row.names = 1)
unf.tpm <- read.csv(file = file.gene.tpm, row.names = 1)

list.sample <- as.character(design_table$sample_name)
stopifnot(
  length(list.sample) > 0,
  !anyNA(list.sample),
  !anyDuplicated(list.sample),
  all(list.sample %in% colnames(unf.counts)),
  all(list.sample %in% colnames(unf.tpm))
)

unf.counts <- unf.counts[, list.sample, drop = FALSE]
unf.tpm <- unf.tpm[, list.sample, drop = FALSE]

rounded_counts <- round(unf.counts, digits = 0)

y <- DGEList(rounded_counts)
keep <- rowSums(cpm(y) > 0.25) >= 2
rounded_counts <- rounded_counts[keep, ]
unf.counts <- unf.counts[keep, ]
unf.tpm <- unf.tpm[keep, ]
log2TPM <- log2(unf.tpm + 1)

gene_counts <- rounded_counts


##### 2. Get gene / transcript length information per gene #####
gtf_file <- here("data/gencode.v47.basic.annotation.gtf.gz")
gtf_data <- import(gtf_file)

gene_data <- gtf_data %>%
  as.data.frame() %>%
  filter(type == "gene") %>%
  select(gene_id, gene_type, gene_name, tag) %>%
  mutate(gene_id = sub("\\.[0-9]*$", "", gene_id))


#IMPORTANT!
#IMPORTANT Verify the design table sample order matches the column names of gene counts and log2TPM matrix
verify_design_table(design_table,"sample_name",gene_counts)
verify_design_table(design_table,"sample_name",log2TPM)

##### 3. Perform differential expression across contrasts separately for each group #####
lfc.th <- log2(1.5)
fdr.th <- 0.05

# Set comparisons to make for conditions
design_table_all <- design_table
gene_counts_all <- gene_counts

genotypes.selection <- c("CAAP1 KO", "control")


##### 3-1. KO vs control in DMSO condition ####
#set group and condition variable
design_table <- design_table_all %>%
  filter(treatment == "DMSO" & genotype %in% genotypes.selection) %>%
  mutate(group = paste0(cell_line_origin, "_", time),
         genotype = gsub(" ", "_", genotype))

list.sample <- design_table %>% pull(sample_name) %>% as.vector()
gene_counts <- gene_counts_all[, list.sample]

group <- design_table$group
condition <- design_table$genotype

contrasts_to_examine <- design_table %>%
  filter(genotype != "control") %>%
  mutate(contrast = paste0(genotype, "-", "control" )) %>%
  arrange(contrast) %>%
  pull(contrast) %>% unique()

results <- diff_rnaseq_limma(counts_table = gene_counts,
                             group_var = group,
                             condition_var = condition,
                             input_contrasts = contrasts_to_examine)


data.results.annot <- results %>%
  mutate(gene_id = row.names(.), .before = 1) %>%
  pivot_longer( cols = -gene_id,
                names_pattern = "(AveExpr|adj\\.P\\.Val|logFC)_(.+)",
                names_to = c(".value", "Comp") ) %>%
  mutate(cell_line = sub("_.+$", "", Comp)) %>%
  mutate(cell_line = gsub("HCC-15", "HCC15", cell_line)) %>%
  mutate(treatment = sub("^.+_(.+uM)-control", "\\1", Comp)) %>%
  mutate(Significance = case_when(
    logFC >  lfc.th & adj.P.Val < fdr.th ~ "Higher in KO",
    logFC < -lfc.th & adj.P.Val < fdr.th ~ "Lower in KO",
    .default = "Not significant"
  ),
    Significance = factor(Significance, 
                          levels = c("Lower in KO",
                                     "Not significant",
                                     "Higher in KO"
                                     ))
  ) %>%
  left_join(gene_data %>% select(gene_name, gene_id, gene_type, tag), join_by(gene_id)) %>%
  relocate( gene_id, gene_name, gene_type, tag, .before = 1) %>%
  mutate(gene_name = if_else(is.na(gene_name), gene_id, gene_name)) 

file.out <- here("results", paste0(Sys.Date(), "_AZD3470_CAAP1KO_RNA-seq_DEG_KO_v_control_in_DMSO_wide.csv"))
write.csv(results, file = file.out)
file.out <- here("results", paste0(Sys.Date(), "_AZD3470_CAAP1KO_RNA-seq_DEG_KO_v_control_in_DMSO_long.csv"))
write_tsv(data.results.annot, file = file.out)



##### Volcano plots #####
##### SUPPLEMENTARY FIG. S11A

lfc_top <- 10
fdr_top <- -log10(3.516652e-14) #14.5


data.tile <- data.results.annot %>% 
  dplyr::count(Comp, Significance) %>%
  complete(Comp, Significance, fill = list(n=0)) %>%
  group_by(Comp) %>%
  mutate(Percent = round(100 * n / sum(n),1)) %>%
  mutate(Sum = sum(n)) %>%
  mutate(condition = sub("-control$", "", Comp)) %>%
  mutate(cell_line = sub("_.*$", "", condition)) %>%
  mutate(cell_line = gsub("HCC-15", "HCC15", cell_line)) %>%
  mutate(treatment = sub("^.*[85]_", "", condition)) %>%
  mutate(time = sub("hr_.*$", " hr", treatment)) %>%
  mutate(genotype = sub("^[0-9]+hr_", "", treatment)) %>%
  filter(Significance != "Not significant") 



p.tile <- data.tile %>%
  ggplot(aes(x=Significance, y=time)) + 
  geom_tile( aes(fill = Percent ), color = "black") +
  geom_text(aes(label = paste0(n, "\n(", sprintf("%.1f", Percent), "%)"),
                color=Significance),  size = 4) +
  scale_color_manual(values = c("Higher in KO" = "darkred", "Lower in KO" = "darkblue",
                                "Not significant" = "grey")) +
  scale_fill_gradient(low = "white", high = "pink", limits = c(0, 25),
                      oob = scales::squish) +
  scale_x_discrete(name = "", expand = c(0,0)) +
  scale_y_discrete(name = "", expand = c(0,0)) +
  facet_grid(cols = vars(cell_line))+
  labs(fill = "Affected genes (%)", color = "") +
  theme_bw() +
  border()+
  theme(text = element_text(size=12, color = "black"),
        plot.background = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.line=element_line(color="black"),
        axis.text=element_text(color="black"),
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "lightgrey"),
        legend.background = element_blank(),
        legend.position = "top"
  ) 

data.volcano <- data.results.annot %>%
  mutate(log.p.val = -log10(adj.P.Val)) %>%
  mutate(condition = sub("-control$", "", Comp)) %>%
  mutate(treatment = sub("^.*[85]_", "", condition)) %>%
  mutate(time = factor(sub("hr_.*$", " hr", treatment), levels = c("96 hr", "144 hr")))


p.volcano <- data.volcano %>% 
  ggscatter(x="logFC", y="log.p.val", color= "Significance", 
            palette = c("Higher in KO" = "darkred", "Lower in KO" = "darkblue",
                        "Not significant" = "grey"), size = 1, alpha = 0.5,
            xlab = "Log2 Fold Change", ylab = "-log10 adj. P-value",
            xlim = c(-lfc_top, lfc_top), ylim = c(0, fdr_top))+
  geom_vline(xintercept = c(-lfc.th, lfc.th), color="darkgrey", linetype =2) +
  geom_hline(yintercept = -log10(fdr.th), color="darkgrey", linetype =2) +
  facet_grid(rows=vars(time), cols=vars(cell_line)) +
  border() +
  theme(text = element_text(size=12, color = "black"), 
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "lightgrey"),
        legend.title = element_blank(),
        legend.position = "top"
  ) 


p.tile
p.volcano

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_tile.pdf"))
pdf(file.out, width = 6, height = 5)
print(p.tile)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_tile.png"))
png(file.out, width = 6, height = 5, units = "in", res = 300)
print(p.tile)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_volcano.pdf"))
pdf(file.out, width = 5, height = 5)
print(p.volcano)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_volcano.png"))
png(file.out, width = 5, height = 5, units = "in", res = 300)
print(p.volcano)
dev.off()

p.combined <- patchwork::wrap_plots(p.tile, p.volcano, nrow = 1, widths = c(6, 4))

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_tile_volcano.pdf"))
pdf(file.out, width = 9.7, height = 4)
print(p.combined)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_vs_control_DMSO_tile_volcano.png"))
png(file.out, width = 9.7, height = 4, units = "in", res = 300)
print(p.combined)
dev.off()



##### 3-2. AZD3470 vs DMSO  ####
#set group and condition variable
design_table <- design_table_all %>%
  mutate(
    cell_line = gsub("[- ]", "_", cell_line),
    group = paste0(cell_line, "_", time),
    treatment = sub(" uM AZD3470", "uM", treatment),
    treatment = if_else(treatment != "DMSO", paste0("AZD3470_", treatment), treatment)
    )

list.sample <- design_table %>% pull(sample_name) %>% as.vector()
gene_counts <- gene_counts_all[, list.sample]

group <- design_table$group
condition <- design_table$treatment

contrasts_to_examine <- design_table %>%
  filter(treatment != "DMSO") %>%
  mutate(
    contrast = paste0(treatment, "-", "DMSO" )) %>%
  arrange(contrast) %>%
  pull(contrast) %>% unique()

results <- diff_rnaseq_limma(counts_table = gene_counts,
                             group_var = group,
                             condition_var = condition,
                             input_contrasts = contrasts_to_examine)


data.results.annot <- results %>%
  mutate(gene_id = row.names(.), .before = 1) %>%
  pivot_longer( cols = -gene_id,
                names_pattern = "(AveExpr|adj\\.P\\.Val|logFC)_(.+)",
                names_to = c(".value", "Comp") ) %>%
  mutate(cell_line = sub("(NCI_H838|HCC_15)_.+$", "\\1", Comp),
         cell_line = sub("_", "-", cell_line)) %>%
  mutate(cell_line = gsub("HCC-15", "HCC15", cell_line)) %>%
  mutate(treatment = sub("^.+_(.+uM)-DMSO", "\\1", Comp)) %>%
  mutate(Significance = case_when(
    logFC >  lfc.th & adj.P.Val < fdr.th ~ "Upregulated",
    logFC < -lfc.th & adj.P.Val < fdr.th ~ "Downregulated",
    .default = "Not significant"
  ),
  Significance = factor(Significance, levels = c("Downregulated", "Not significant", "Upregulated"))) %>%
  left_join(gene_data %>% select(gene_name, gene_id, gene_type, tag), join_by(gene_id)) %>%
  relocate( gene_id, gene_name, gene_type, tag, .before = 1) %>%
  mutate(gene_name = if_else(is.na(gene_name), gene_id, gene_name)) 

file.out <- here("results", paste0(Sys.Date(), "_AZD3470_CAAP1KO_RNA-seq_DEG_AZD3470_vs_DMSO_wide.csv"))
write.csv(results, file = file.out)
file.out <- here("results", paste0(Sys.Date(), "_AZD3470_CAAP1KO_RNA-seq_DEG_AZD3470_vs_DMSO_long.csv"))
write_tsv(data.results.annot, file = file.out)



##### Volcano plots #####
##### SUPPLEMENTARY FIG. S11B
lfc_top <- 10
#fdr_top <- 14.5


data.tile <- data.results.annot %>% 
  dplyr::count(Comp, Significance) %>%
  complete(Comp, Significance, fill = list(n=0)) %>%
  group_by(Comp) %>%
  mutate(Percent = round(100 * n / sum(n),1)) %>%
  mutate(Sum = sum(n)) %>%
  mutate(condition = sub("-DMSO$", "", Comp)) %>%
  mutate(
    cell_line = sub("(NCI_H838|HCC_15)_(.*)_[0-9]+hr_.*$", "\\1\n\\2", Comp),
    cell_line = sub("([IC])_", "\\1-", cell_line),
    cell_line = gsub("HCC-15", "HCC15", cell_line),
    cell_line = gsub("CAAP1_KO", "CAAP1 KO", cell_line),
    cell_line = gsub("control", "CAAP1 WT", cell_line),
    #cell_line = gsub("control", "Control", cell_line),
    treatment = sub("^.*hr_AZD3470_", "", condition),
    time = sub("^.*_([0-9]+)hr_.*$", "\\1 hr", condition),
    genotype = sub("^.*[58]_(.*)_[0-9]+hr.*$", "\\1", condition)
    ) %>%
  filter(Significance != "Not significant") 


p.tile.azd3470 <- data.tile %>%
  ggplot(aes(x=Significance, y=time)) + 
  geom_tile( aes(fill = Percent ), color = "black") +
  geom_text(aes(label = paste0(n, "\n(", sprintf("%.1f", Percent), "%)"),
                color=Significance),  size = 4) +
  scale_fill_gradient(low = "white", high = "pink", limits = c(0, 25),
                      oob = scales::squish) +
  scale_color_manual( values=c("Upregulated"  = "darkred", "Downregulated" = "darkblue", "Not significant" = "grey") ) +
  scale_x_discrete(name = "", expand = c(0,0)) +
  scale_y_discrete(name = "", expand = c(0,0)) +
  facet_grid(cols = vars(cell_line))+
  labs(fill = "Affected genes (%)", color = "") +
  theme_bw() +
  border()+
  theme(text = element_text(size=12, color = "black"),
        plot.background = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.line=element_line(color="black"),
        axis.text=element_text(color="black"),
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "lightgrey"),
        legend.background = element_blank(),
        legend.position = "top"
  ) 

data.volcano <- data.results.annot %>%
  mutate(log.p.val = -log10(adj.P.Val)) %>%
  mutate(condition = sub("-DMSO$", "", Comp)) %>%
  mutate(
    cell_line = sub("(NCI_H838|HCC_15)_(.*)_[0-9]+hr_.*$", "\\1\n\\2", Comp),
    cell_line = sub("([IC])_", "\\1-", cell_line),
    cell_line = gsub("HCC-15", "HCC15", cell_line),
    cell_line = gsub("CAAP1_KO", "CAAP1 KO", cell_line),
    cell_line = gsub("control", "CAAP1 WT", cell_line),
    #cell_line = gsub("control", "Control", cell_line),
    treatment = sub("^.*hr_AZD3470_", "", condition),
    time = factor(sub("^.*_([0-9]+)hr_.*$", "\\1 hr", condition), levels = c("96 hr", "144 hr")),
    genotype = sub("^.*[58]_(.*)_[0-9]+hr.*$", "\\1", condition)
  ) 

p.volcano.azd3470 <- data.volcano %>% 
  ggscatter(x="logFC", y="log.p.val", color= "Significance", 
            palette = c("Upregulated"  = "darkred", "Downregulated" = "darkblue", 
                        "Not significant" = "grey"),
            size = 1, alpha = 0.5,
            xlab = "Log2 Fold Change", ylab = "-log10 adj. P-value", 
            xlim = c(-lfc_top, lfc_top), ylim = c(0, fdr_top))+
  geom_vline(xintercept = c(-lfc.th, lfc.th), color="darkgrey", linetype =2) +
  geom_hline(yintercept = -log10(fdr.th), color="darkgrey", linetype =2) +
  facet_grid(rows=vars(time), cols=vars(cell_line)) +
  border() +
  theme(text = element_text(size=12, color = "black"), 
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "lightgrey"),
        legend.title = element_blank(),
        legend.position = "top"
  ) 

p.combined.azd3470 <- patchwork::wrap_plots(p.tile.azd3470, p.volcano.azd3470, 
nrow = 1, widths = c(6, 5))

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_AZD3470_vs_DMSO_tile_volcano.pdf"))
pdf(file.out, width = 15, height = 4)
print(p.combined.azd3470)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_CAAP1_KO_AZD3470_vs_DMSO_tile_volcano.png"))
png(file.out, width = 15, height = 4, units = "in", res = 300)
print(p.combined.azd3470)
dev.off()



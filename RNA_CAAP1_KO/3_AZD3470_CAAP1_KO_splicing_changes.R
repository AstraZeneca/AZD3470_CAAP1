# Author: Hyung Joo Lee
# Compare rMATS splicing changes between CAAP1 knockout and control, then test pathway enrichment.

library(here)
library(tidyverse)
library(fs)
library(purrr)


##### 1. Set up and load the input data #####
path.rmats.output <- here("data/rmats/")


# Define event types
event_types <- c("RI", "MXE", "A3SS", "A5SS", "SE")


make_event_key <- function(df, event_type) {
  
  coordinate_cols <- switch(
    event_type,
    
    SE = c(
      "chr", "strand",
      "upstreamES", "upstreamEE",
      "exonStart_0base", "exonEnd",
      "downstreamES", "downstreamEE"
    ),
    
    RI = c(
      "chr", "strand",
      "upstreamES", "upstreamEE",
      "riExonStart_0base", "riExonEnd",
      "downstreamES", "downstreamEE"
    ),
    
    MXE = c(
      "chr", "strand",
      "upstreamES", "upstreamEE",
      "1stExonStart_0base", "1stExonEnd",
      "2ndExonStart_0base", "2ndExonEnd",
      "downstreamES", "downstreamEE"
    ),
    
    A3SS = c(
      "chr", "strand",
      "longExonStart_0base", "longExonEnd",
      "shortES", "shortEE",
      "flankingES", "flankingEE"
    ),
    
    A5SS = c(
      "chr", "strand",
      "longExonStart_0base", "longExonEnd",
      "shortES", "shortEE",
      "flankingES", "flankingEE"
    ),
    
    stop("Unknown event type: ", event_type)
  )
  
  missing_cols <- setdiff(coordinate_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      "Missing columns for ", event_type, ": ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  df$EventType <- event_type
  
  df$event_key <- pmap_chr(
    df[coordinate_cols],
    ~ paste(event_type, ..., sep = ":")
  )
  
  df
}

# Function to read and process individual event files
read_event_file <- function(file_path, event_type) {
  # Get the parent directory name (condition)
  parent_dir <- basename(dirname(file_path))
  
  df <- read_tsv(
    file_path,
    show_col_types = FALSE
  ) %>%
    mutate(
      FDR = as.numeric(FDR),
      IncLevelDifference = as.numeric(IncLevelDifference),
      comparison = parent_dir
    )
  
  df <- make_event_key(df, event_type)
  df
}



# Find all event files and combine them
data_list <- list()

for (event_type in event_types) {
  # Pattern to match files for this event type
  pattern <- paste0(
    "/[^/]*_(CAAP1_KO|ctrl)_1uM_[^/]+/",
    event_type, "\\.MATS\\.JCEC\\.txt$"
  )
  # Find all files with this pattern
  file_paths <- fs::dir_ls(
      path = path.rmats.output, 
                       recurse = TRUE, 
      type = "file",
                       regexp = pattern)
  
  # Read and process each file
  for (file_path in file_paths) {
    data_list[[length(data_list) + 1]] <- read_event_file(file_path, event_type)
  }
}

# Combine all data
list.eventType <- c("RI", "MXE", "A3SS", "A5SS", 
                    "SE")

data.rmats.events <- bind_rows(data_list) %>%
  mutate(
    EventType = factor(EventType, levels = list.eventType),
    comparison = gsub("HCC_15", "HCC15", comparison),
         comparison = gsub("NCI_H838", "NCIH838", comparison),
         comparison = gsub("CAAP1_KO", "CAAP1", comparison),
         comparison = gsub("1uM", "1.0µM", comparison)
  ) %>%
  tidyr::separate_wider_delim(
    comparison,
    delim = "_",
    names = c("cell_line", "genotype", "concentration", "timepoint"),
    cols_remove = FALSE,
    too_many = "merge",
    too_few = "align_start"
  ) %>%
  select(EventType, event_key, 
         comparison, cell_line, genotype, concentration, timepoint, 
         GeneID, geneSymbol, FDR, IncLevelDifference)


##### 2. Summarize significant events per comparison and event type #####
fdr_cutoff <- 0.05
inclevel_cutoff <- 0.1


# Create a summary of significant events with direction information
data.rmats.summary <- data.rmats.events %>%
  # Apply significance criteria: FDR < 0.05 and |IncLevelDifference| > 0.1
  filter(FDR < fdr_cutoff, abs(IncLevelDifference) > inclevel_cutoff) %>%
  # Group by comparison, event type and direction
  mutate(
    # Direction based on IncLevelDifference
    direction = case_when(
      IncLevelDifference > 0 ~ "SigEventsJCECSample1HigherInclusion", # AZD3470 > DMSO
      IncLevelDifference < 0 ~ "SigEventsJCECSample2HigherInclusion", # AZD3470 < DMSO
      TRUE ~ "Unchanged"
    )
  ) %>%
  # Count events by comparison, event type, and direction
  group_by(comparison, EventType, direction) %>%
  summarize(count = n(), .groups = "drop") %>%
  # Pivot to wide format for easier use
  pivot_wider(
    names_from = direction,
    values_from = count,
    values_fill = 0  # Fill missing values with 0
  )

# Create a comprehensive summary with all event types for each comparison
# This ensures we have rows for all event types in each comparison, even if count is 0
comparisons <- unique(data.rmats.events$comparison)
event_types <- levels(data.rmats.events$EventType)

# Create a complete grid of all comparison-event type combinations
complete_grid <- expand.grid(
  comparison = comparisons,
  EventType = event_types,
  stringsAsFactors = FALSE
)

# Join with the counts and fill in missing values
data.rmats.summary <- left_join(
  complete_grid,
  data.rmats.summary,
  by = c("comparison", "EventType")
) %>%
  # Replace NA with 0 for count columns
  mutate(
    SigEventsJCECSample1HigherInclusion = replace_na(SigEventsJCECSample1HigherInclusion, 0),
    SigEventsJCECSample2HigherInclusion = replace_na(SigEventsJCECSample2HigherInclusion, 0)
  ) %>%
  # Add total count column
  mutate(
    TotalSigEvents = SigEventsJCECSample1HigherInclusion + SigEventsJCECSample2HigherInclusion
  ) %>%
  # Order by comparison and event type
  arrange(comparison, EventType)

# Print a summary table
knitr::kable(
  data.rmats.summary %>%
    group_by(comparison) %>%
    summarize(
      `Total Significant Events` = sum(TotalSigEvents),
      `PRMT5i > DMSO Events` = sum(SigEventsJCECSample1HigherInclusion),
      `PRMT5i < DMSO Events` = sum(SigEventsJCECSample2HigherInclusion),
      .groups = "drop"
    ),
  caption = "Summary of significant splicing events (FDR < 0.05, |IncLevelDifference| > 0.1)"
)

# Print a detailed summary by event type
print("Detailed summary by event type:")
print(data.rmats.summary)

# Save the summary data for future reference
write_csv(data.rmats.summary, 
          here("results", paste0(format(Sys.Date(), "%Y-%m-%d"), "_rmats_summary.csv")))


##### 3. Prepare and visualize the data (JCEC) #####
# Reshape the data for plotting
data.rmats.plot.drug <- data.rmats.summary %>%
  # Keep only the columns we need
  select(EventType, SigEventsJCECSample1HigherInclusion, SigEventsJCECSample2HigherInclusion, comparison) %>%
  # Split the comparison into cell line and concentration
  tidyr::separate_wider_delim(
    comparison,
    delim = "_",
    names = c("cell_line", "genotype", "concentration", "timepoint"),
    cols_remove = FALSE,
    too_many = "merge",
    too_few = "align_start"
  ) %>%
  # Reshape from wide to long format for ggplot
  pivot_longer(
    cols = c(SigEventsJCECSample1HigherInclusion, SigEventsJCECSample2HigherInclusion),
    names_to = "direction",
    values_to = "count"
  ) %>%
  # Create better labels for the direction
  mutate(
    direction = case_when(
      direction == "SigEventsJCECSample1HigherInclusion" ~ "AZD3470 > DMSO",
      direction == "SigEventsJCECSample2HigherInclusion" ~ "AZD3470 < DMSO",
      TRUE ~ direction
    )
  )

# Create the horizontal bar plot 
#### Fig. 6A
list.eventType <- c("Retained intron",
                    "Mutually exclusive exons",
                    "Alternative 3\' splice sites",
                    "Alternative 5\' splice sites",
                    "Skipped exon")

p.bar.ase.drug <- data.rmats.plot.drug %>%
  mutate(
    EventType = factor(case_when(
      EventType == "RI" ~ "Retained intron",
      EventType == "MXE" ~ "Mutually exclusive exons",
      EventType == "A3SS" ~ "Alternative 3\' splice sites",
      EventType == "A5SS" ~ "Alternative 5\' splice sites",
      EventType == "SE" ~ "Skipped exon" 
      ), levels = list.eventType),
    cell_line = gsub("NCI", "NCI-", cell_line),
    genotype = gsub("CAAP1", "CAAP1 KO", genotype),
    genotype = gsub("ctrl", "CAAP1 WT", genotype),
    cell = paste(cell_line, genotype, sep = "\n"),
    timepoint = factor(gsub("hr", " hr", timepoint), levels = c("96 hr", "144 hr")),
    direction = factor(direction, levels = c("AZD3470 > DMSO", "AZD3470 < DMSO")),
    #EventType = factor(EventType, list.eventType)
    ) %>%
  ggplot( aes(x = count, y = EventType, fill = direction)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("AZD3470 > DMSO" = "darkgreen", "AZD3470 < DMSO" = "grey70")) +
  scale_x_continuous(limits = c(0, 40500),
                      #breaks = c(0, 20000, 40000)
                     ) +
  facet_grid(timepoint ~ cell) +
  labs(
    title = "",
    x = "Number of events",
    y = "",
    fill = "Sample of higher inclusion"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", color = "black", size = 12),
    strip.background = element_rect(fill = "grey90", color = "black" ),
    #panel.grid.major = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    text = element_text(color = "black"),
    axis.text.y = element_text(size = 10, color = "black"),
    axis.text.x = element_text(size = 9, color = "black")
  )

file.out <- here("figures", paste0(Sys.Date(), "_barplot_ASE_CAAP1_KO_AZD3470.pdf"))
pdf(file.out, width = 9, height = 4)
print(p.bar.ase.drug)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_barplot_ASE_CAAP1_KO_AZD3470.png"))
png(file.out, width = 9, height = 4, units = "in", res = 300)
print(p.bar.ase.drug)
dev.off()




##### 4. Set up comparison KO vs control #####
#### Fig. 6B
list.comparisons <- c(
  "HCC15_CAAP1_1.0µM_96hr",
  "HCC15_CAAP1_1.0µM_144hr",
  
  "NCIH838_CAAP1_1.0µM_96hr",
  "NCIH838_CAAP1_1.0µM_144hr"
)


perform_comp_simple <- function(
    ko_comparison,
    data,
    fdr_cutoff = 0.05,
    delta_psi_cutoff = 0.1
) {
  
  ctrl_comparison <- stringr::str_replace(
    ko_comparison,
    "CAAP1",
    "ctrl"
  )
  
  ko <- data %>%
    filter(comparison == ko_comparison) %>%
    mutate(
      significant_KO =
        FDR < fdr_cutoff &
        abs(IncLevelDifference) > delta_psi_cutoff
    ) %>%
    select(
      EventType,
      event_key,
      geneSymbol,
      FDR_KO = FDR,
      IncLevelDifference_KO = IncLevelDifference,
      significant_KO
    )
  
  ctrl <- data %>%
    filter(comparison == ctrl_comparison) %>%
    mutate(
      significant_ctrl =
        FDR < fdr_cutoff &
        abs(IncLevelDifference) > delta_psi_cutoff
    ) %>%
    select(
      EventType,
      event_key,
      geneSymbol,
      FDR_ctrl = FDR,
      IncLevelDifference_ctrl = IncLevelDifference,
      significant_ctrl
    )
  
  full_join(
    ko,
    ctrl,
    by = c("EventType", "event_key", "geneSymbol")
  ) %>%
    mutate(
      comparison_KO = ko_comparison,
      comparison_ctrl = ctrl_comparison,
      present_KO = !is.na(FDR_KO),
      present_ctrl = !is.na(FDR_ctrl),
      significant_KO = coalesce(significant_KO, FALSE),
      significant_ctrl = coalesce(significant_ctrl, FALSE),
      detection_class = case_when(
        significant_KO & significant_ctrl ~   "Both",
        significant_KO & !significant_ctrl ~  "KO only",
        !significant_KO & significant_ctrl ~  "Control only",
        TRUE ~ "Neither"
      ),
      
      direction_class = case_when(
        significant_KO & significant_ctrl &
          IncLevelDifference_KO > 0 & IncLevelDifference_ctrl > 0 ~ "KO+/WT+",
        significant_KO & significant_ctrl &
          IncLevelDifference_KO > 0 & IncLevelDifference_ctrl < 0 ~ "KO+/WT-",
        significant_KO & significant_ctrl &
          IncLevelDifference_KO < 0 & IncLevelDifference_ctrl > 0 ~ "KO-/WT+",
        significant_KO & significant_ctrl &
          IncLevelDifference_KO < 0 & IncLevelDifference_ctrl < 0 ~ "KO-/WT-",
        
        significant_KO & IncLevelDifference_KO > 0 ~ "KO+",
        significant_KO & IncLevelDifference_KO < 0 ~ "KO-",
        significant_ctrl & IncLevelDifference_ctrl > 0 ~ "WT+",
        significant_ctrl & IncLevelDifference_ctrl < 0 ~ "WT-",
        
        TRUE ~ "Not applicable"
      )
    )
}


all_comparisons <- map_dfr(
  list.comparisons,
  perform_comp_simple,
  data = data.rmats.events
)

ko_new_counts <- all_comparisons %>%
  filter(
      detection_class == "Both" & direction_class == "KO+/WT-" |
      detection_class == "Both" & direction_class == "KO-/WT+" |
      detection_class == "KO only"
  ) %>%
  mutate(
    direction = case_when(
      IncLevelDifference_KO > 0 ~ "AZD3470 > DMSO",
      IncLevelDifference_KO < 0 ~ "AZD3470 < DMSO",
      TRUE ~ "Unchanged"
  ) ) %>%
  count(
    comparison_KO,
    EventType, direction,
    name = "n_events"
  ) %>%
  tidyr::separate_wider_delim(
    comparison_KO,
    delim = "_",
    names = c("cell_line", "genotype", "concentration", "timepoint"),
    cols_remove = FALSE,
    too_many = "merge",
    too_few = "align_start"
  ) 
  

p.bar.ase.drug.ko.new <- ko_new_counts %>%
  mutate(
    EventType = factor(case_when(
      EventType == "RI" ~ "Retained intron",
      EventType == "MXE" ~ "Mutually exclusive exons",
      EventType == "A3SS" ~ "Alternative 3\' splice sites",
      EventType == "A5SS" ~ "Alternative 5\' splice sites",
      EventType == "SE" ~ "Skipped exon" 
    ), levels = list.eventType),
    cell_line = gsub("NCI", "NCI-", cell_line),
    timepoint = factor(gsub("hr", " hr", timepoint), levels = c("96 hr", "144 hr")),
    direction = factor(direction,
                           levels = c("AZD3470 > DMSO", "AZD3470 < DMSO"))
  ) %>%
  mutate(EventType = factor(EventType, list.eventType)) %>%
  ggplot( aes(x = n_events, y = EventType, fill = direction)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("AZD3470 > DMSO" = "darkblue", "AZD3470 < DMSO" = "grey70")) +
  scale_x_continuous(limits = c(0, 29000),
                     #breaks = c(0, 5000, 10000, 15000, 20000, 25000)
  ) +
  facet_grid(timepoint ~ cell_line) +
  labs(
    title = "",
    x = "Number of new events in CAAP1 KO",
    y = "",
    fill = "Sample of higher exon inclusion"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", color = "black", size = 12),
    strip.background = element_rect(fill = "grey90", color = "black" ),
    #panel.grid.major = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(color = "black"),
  )


file.out <- here("figures", paste0(Sys.Date(), "_barplot_new_ASE_CAAP1_KO_AZD3470.pdf"))
pdf(file.out, width = 7.5, height = 4)
print(p.bar.ase.drug.ko.new)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_barplot_new_ASE_CAAP1_KO_AZD3470.png"))
png(file.out, width = 7.5, height = 4, units = "in", res = 300)
print(p.bar.ase.drug.ko.new)
dev.off()






##### 5. Pathway enrichment of genes with significant splicing changes #####
#### Fig. 6C
source(here("rna.epi.tools/R/analysis_functions.R"))
source(here("rna.epi.tools/R/plotting_functions.R"))

library(clusterProfiler)
pathway_annotation_file <- Sys.getenv(
  "RNA_EPI_PATHWAY_ANNOTATION",
  unset = here("data/pathway_annotation_v.2025-04-25.RData")
)
if (!file.exists(pathway_annotation_file)) {
  stop("Pathway annotation file not found. Set RNA_EPI_PATHWAY_ANNOTATION or place the file at ",
       here("data/pathway_annotation_v.2025-04-25.RData"))
}
load(pathway_annotation_file)

output_prefix <- "CAAP1_KO_AZD3470_splicing"

inpathway <- format_pathways(MSigDB)

# Background: all genes tested in the rMATS output
genes.background <- unique(data.rmats.events$geneSymbol)
#genes.background <- 


# Significant events, split into 4 categories per comparison (RI/SE x direction)
data.rmats.ko.new.events <- all_comparisons %>%
  filter(
    detection_class == "Both" & direction_class == "KO+/WT-" |
    detection_class == "Both" & direction_class == "KO-/WT+" |
    detection_class == "KO only"
) %>%
  mutate(
    direction = case_when(
      IncLevelDifference_KO > 0 ~ "AZD3470 > DMSO",
      IncLevelDifference_KO < 0 ~ "AZD3470 < DMSO",
      TRUE ~ "Unchanged"
    ) )

# Hypergeometric enrichment for one gene set
# Cutoffs are set to 1 so that non-significant terms are also returned
enrich_genes <- function(data.in) {
  genes <- unique(data.in$geneSymbol)
  if (length(genes) <= 10) return(tibble())
  
  em <- clusterProfiler::enricher(gene = genes,
                                  TERM2GENE = inpathway,
                                  universe = genes.background,
                                  pvalueCutoff = 1,
                                  qvalueCutoff = 1)
  if (is.null(em) || nrow(em@result) == 0) return(tibble())
  
  as_tibble(em@result) %>%
    mutate(n_genes_input = length(genes),
           neg_log10_padj = -log10(p.adjust))
}

data.enrich <- data.rmats.ko.new.events %>%
  group_by(comparison_KO, #cell_line, genotype, concentration, timepoint,
           EventType, direction
           ) %>%
  group_modify(~ enrich_genes(.x)) %>%
  ungroup() %>%
  separate_wider_delim(
    comparison_KO, delim = "_", 
    names = c("cell_line", "genotype", "concentration", "timepoint"), 
    cols_remove = FALSE) %>%
  #separate(category, into = c("EventType", "direction"), sep = "_", remove = FALSE) %>%
  mutate(
    timepoint = factor(timepoint, levels = c("96hr", "144hr")),
    category_label = paste(EventType, direction)
  )

write_tsv(data.enrich,
          here("results", paste0(Sys.Date(), "_", output_prefix,
                                 "_pathway_hypergeom_all_terms.tsv")))

data.enrich.sig <- filter(data.enrich, p.adjust < 0.05)
write_tsv(data.enrich.sig,
          here("results", paste0(Sys.Date(), "_", output_prefix,
                                 "_pathway_hypergeom_significant_terms.tsv")))


# Gene x condition membership table (Yes/No), one Excel tab per cell line
# Note: enrichment was only run for conditions with > 10 genes
data.input.genes <- data.rmats.ko.new.events %>%
  filter(!is.na(geneSymbol)) %>%
  distinct(comparison_KO, EventType, direction, geneSymbol) %>%
  separate(comparison_KO,
           into = c("cell_line", "genotype", "concentration", "timepoint"),
           sep = "_", remove = FALSE) %>%
  mutate(
    timepoint = factor(timepoint, levels = c("96hr", "144hr")),
    condition = paste(genotype, concentration, timepoint, EventType, direction, sep = "_")
  ) %>%
  arrange(genotype, concentration, timepoint, EventType, direction)

list.gene.membership <- data.input.genes %>%
  split(.$cell_line) %>%
  map(~ .x %>%
        mutate(selected = "Yes", condition = factor(condition, unique(condition))) %>%
        select(geneSymbol, condition, selected) %>%
        pivot_wider(names_from = condition, values_from = selected,
                    values_fill = "No", names_sort = TRUE) %>%
        arrange(geneSymbol))

openxlsx::write.xlsx(list.gene.membership,
                     file = here("results", paste0(Sys.Date(), "_", output_prefix,
                                                   "_pathway_hypergeom_input_genes.xlsx")),
                     firstRow = TRUE, colWidths = "auto")



##### 6. Dot heatmap of the enriched pathways #####
# Exon skipping lost upon AZD3470
#### MAIN FIG. 6C ####
list.category <- c("SE AZD3470 < DMSO")
#padj.cap <- 10
padj.cap <- 4

data.dotplot <- data.enrich %>%
  filter(category_label %in% list.category) %>%
  mutate(
    gene_ratio = as.numeric(sub("/.*$", "", GeneRatio)) / as.numeric(sub("^.*/", "", GeneRatio)),
    # Non-significant terms are plotted in grey via na.value
    neg_log10_padj_sig = if_else(p.adjust < 0.05, neg_log10_padj, NA_real_),
    pathway_name = gsub("_", " ", sub("^(GO|HALLMARK|KEGG|REACTOME|BIOCARTA)_", "", ID)),
    category_label = factor(category_label, list.category)
  )

plot_pathway_dotmap <- function(n_terms = 10) {
  terms.top <- data.dotplot %>%
    #filter(p.adjust < 0.05, timepoint == "96hr") %>%
    filter(p.adjust < 0.05, timepoint == "144hr") %>%
    arrange(cell_line, p.adjust, desc(gene_ratio), ID) %>%
    distinct(cell_line, ID, .keep_all = TRUE) %>%
    group_by(cell_line) %>%
    slice_head(n = n_terms) %>%
    ungroup() %>%
    mutate(pathway_panel = paste(cell_line, ID, sep = "::"))
  
  if (nrow(terms.top) == 0) return(invisible(NULL))
  
  data.dotplot %>%
    inner_join(terms.top %>% select(cell_line, ID, pathway_panel),
               by = c("cell_line", "ID")) %>%
    mutate(
      cell_line = if_else(cell_line == "NCIH838", "NCI-H838", cell_line),
      timepoint = factor(gsub("hr", " hr", timepoint), levels = c("96 hr", "144 hr")),
      pathway_panel = factor(pathway_panel, levels = rev(terms.top$pathway_panel))
    ) %>%
    ggplot(aes(x = timepoint, y = pathway_panel)) +
    geom_point(aes(size = gene_ratio, color = neg_log10_padj)) +
    scale_size_continuous(name = "Gene ratio", range = c(2, 8)) +
    scale_color_gradient(
      name = expression(-log[10]~adj.~italic(P)),
      low = "white", high = "darkred",
      limits = c(0, padj.cap), oob = scales::squish
    ) +
    facet_wrap(vars(cell_line), nrow = 1, scales = "free_y") +
    scale_y_discrete(labels = setNames(terms.top$pathway_name, terms.top$pathway_panel)) +
    labs(title = "", x = "", y = "") +
    guides(size = guide_legend(order = 2), color = guide_colorbar(order = 1)) +
    theme_bw() +
    theme(
      strip.text = element_text(face = "bold", color = "black", size = 12),
      strip.background = element_rect(fill = "lightgrey", color = "black"),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 12, color = "black"),
      axis.text.x = element_text(size = 12, color = "black"),
      legend.position = "right"
    )
}

p.pathway.by.cell <- plot_pathway_dotmap(n_terms = 10)
p.pathway.by.cell

if (!is.null(p.pathway.by.cell)) {
  for (fmt in c("pdf", "png")) {
    ggsave(plot = p.pathway.by.cell,
           filename = here("figures", paste0(Sys.Date(), "_dotmap_top10_144hr_by_cell_line.", fmt)),
           #filename = here("figures", paste0(Sys.Date(), "_dotmap_top20_96hr_by_cell_line.", fmt)),
           width = 12, height = 4, dpi = 300)
  }
}



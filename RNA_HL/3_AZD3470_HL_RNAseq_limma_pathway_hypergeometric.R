# Author: Hyung Joo Lee
# Perform pathway enrichment on limma results and plot common and top pathways.

library(here)
library(tidyverse)

library(ggpubr)

source(here("rna.epi.tools/R/analysis_functions.R"))
source(here("rna.epi.tools/R/plotting_functions.R"))

##### 1. Set up the input data and parameters #####
today_date <- Sys.Date()
file.design.table <- here("data/design_table.txt")
file.log2tpm <- here("data/formatted_data/PRMT5_HL_log2TPM.csv")

log2TPM <- read.csv(file = file.log2tpm, row.names = 1)

sample.list <- colnames(log2TPM)

design_table <- read_tsv(file.design.table) %>%
  mutate( sample_name = gsub("-", ".", sample_name)) %>%
  dplyr::filter( sample_name %in% sample.list) %>%
  mutate( sample_name = factor(sample_name, levels = sample.list)) %>%
  arrange( sample_name ) %>%
  mutate( condition = paste(cell_line, treatment, sep="_")) %>%
  mutate( treatment = sub("^([10])", "AZD3470_\\1", treatment)) %>%
  mutate( cell_line = sub("\\.", "-", cell_line))



file.results.all <- here("results/PRMT5_HL_RNAseq_limma_results_long.csv")
data.results.all <- read.csv(file.results.all, row.names = 1)

fdr.th <- 0.05


##### 2. Pathway analysis (hypergeometric test) #####
pathway_annotation_file <- Sys.getenv(
  "RNA_EPI_PATHWAY_ANNOTATION",
  unset = here("data/pathway_annotation.RData")
)
if (!file.exists(pathway_annotation_file)) {
  stop("Pathway annotation file not found. Set RNA_EPI_PATHWAY_ANNOTATION or place the file at ",
       here("data/pathway_annotation.RData"))
}
load(pathway_annotation_file)

#inpathway <- format_pathways(input_pathways = AZsigDB_and_MSigDB)
inpathway <- format_pathways(MSigDB)


# Filter and split data by comparison
split_data <- data.results.all %>%
  split(.$Comp)

# Function to extract up and downregulated gene lists
extract_gene_lists <- function(data) {
  list(
    up = data %>% dplyr::filter(logFC > 0 & adj.P.Val < fdr.th) %>% pull(Symbol) %>% unique(),
    down = data %>% dplyr::filter(logFC < 0 & adj.P.Val < fdr.th) %>% pull(Symbol) %>% unique()
  )
}

# Extract gene lists for each comparison
gene_lists <- lapply(split_data, extract_gene_lists)

# Perform enrichment analysis for up and downregulated genes
perform_enrichment <- function(gene_list, pathway_set) {
  if (length(gene_list) > 10) {
    clusterProfiler::enricher(gene_list, TERM2GENE = pathway_set)
  } else {
    NULL
  }
}

enrichment_results <- lapply(names(gene_lists), function(comp) {
  list(
    up = perform_enrichment(gene_lists[[comp]]$up, inpathway),
    down = perform_enrichment(gene_lists[[comp]]$down, inpathway)
  )
})
names(enrichment_results) <- names(gene_lists)

# Save enrichment results in different formats
save_enrichment_results <- function(enrichment_results) {
  message("Saving enrichment results...")
  
  # 1. Save as Excel file with multiple tabs
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    install.packages("openxlsx")
  }
  library(openxlsx)
  
  # Create a new workbook
  wb <- createWorkbook()
  
  # Process each condition and direction
  for (comp_name in names(enrichment_results)) {
    # Get condition parts
    comp_parts <- strsplit(comp_name, "_")[[1]]
    cell_line <- comp_parts[1]
    treatment <- comp_parts[3]
    
    # Process upregulated results
    if (!is.null(enrichment_results[[comp_name]]$up)) {
      # Get results
      up_results <- as.data.frame(enrichment_results[[comp_name]]$up@result)
      
      # Add to workbook
      sheet_name <- paste0(cell_line, "_", treatment, "_UP")
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet_name, up_results, rowNames = FALSE)
      
      # Style the header
      headerStyle <- createStyle(textDecoration = "bold", fgFill = "#E6E6E6")
      addStyle(wb, sheet_name, headerStyle, rows = 1, cols = 1:ncol(up_results))
    }
    
    # Process downregulated results
    if (!is.null(enrichment_results[[comp_name]]$down)) {
      # Get results
      down_results <- as.data.frame(enrichment_results[[comp_name]]$down@result)
      
      # Add to workbook
      sheet_name <- paste0(cell_line, "_", treatment, "_DOWN")
      addWorksheet(wb, sheet_name)
      writeData(wb, sheet_name, down_results, rowNames = FALSE)
      
      # Style the header
      headerStyle <- createStyle(textDecoration = "bold", fgFill = "#E6E6E6")
      addStyle(wb, sheet_name, headerStyle, rows = 1, cols = 1:ncol(down_results))
    }
  }
  
  # Save the Excel file
  excel_file <- here("results", paste0(today_date, "_enrichment_results_by_condition.xlsx"))
  saveWorkbook(wb, excel_file, overwrite = TRUE)
  message(paste0("Saved Excel file: ", excel_file))
  
  # 2. Save as long-format CSV
  # Create a list to hold all results
  all_results <- list()
  
  # Process each condition and direction
  for (comp_name in names(enrichment_results)) {
    # Get condition parts
    comp_parts <- strsplit(comp_name, "_")[[1]]
    cell_line <- comp_parts[1]
    treatment <- comp_parts[3]
    
    # Process upregulated results
    if (!is.null(enrichment_results[[comp_name]]$up)) {
      up_results <- enrichment_results[[comp_name]]$up@result %>%
        as_tibble() %>%
        mutate(
          cell_line = cell_line,
          treatment = treatment, 
          direction = "up"
        )
      all_results[[paste0(comp_name, "_up")]] <- up_results
    }
    
    # Process downregulated results
    if (!is.null(enrichment_results[[comp_name]]$down)) {
      down_results <- enrichment_results[[comp_name]]$down@result %>%
        as_tibble() %>%
        mutate(
          cell_line = cell_line,
          treatment = treatment, 
          direction = "down"
        )
      all_results[[paste0(comp_name, "_down")]] <- down_results
    }
  }
  
  # Combine all results
  long_format_results <- bind_rows(all_results)
  
  # Save as CSV
  csv_file <- here("results", paste0(today_date, "_enrichment_results_long_format.csv"))
  write_csv(long_format_results, csv_file)
  message(paste0("Saved long-format CSV file: ", csv_file))
  
  # 3. Save as RDS for future use
  rds_file <- here("results", paste0(today_date, "_enrichment_results.rds"))
  saveRDS(enrichment_results, rds_file)
  message(paste0("Saved RDS file: ", rds_file))
  
  return(list(
    excel_file = excel_file,
    csv_file = csv_file,
    rds_file = rds_file
  ))
}

# Save the enrichment results to files
save_enrichment_results(enrichment_results)


##### 3. Extract commonly enriched pathways across cell lines #####
# First, let's extract all enrichment results into a tidy format
extract_enrichment_data <- function(enrichment_results) {
  # List to store processed enrichment data
  all_data <- list()
  
  # Process each comparison
  for (comp_name in names(enrichment_results)) {
    # Extract cell line and concentration from comparison name
    comp_parts <- strsplit(comp_name, "_")[[1]]
    cell_line <- comp_parts[1]
    concentration <- comp_parts[3]
    
    # Process upregulated genes enrichment
    if (!is.null(enrichment_results[[comp_name]]$up)) {
      up_data <- enrichment_results[[comp_name]]$up@result %>%
        as_tibble() %>%
        mutate(
          cell_line = cell_line,
          concentration = concentration,
          direction = "up"
        )
      all_data[[paste0(comp_name, "_up")]] <- up_data
    }
    
    # Process downregulated genes enrichment
    if (!is.null(enrichment_results[[comp_name]]$down)) {
      down_data <- enrichment_results[[comp_name]]$down@result %>%
        as_tibble() %>%
        mutate(
          cell_line = cell_line,
          concentration = concentration,
          direction = "down"
        )
      all_data[[paste0(comp_name, "_down")]] <- down_data
    }
  }
  
  # Combine all data
  if (length(all_data) > 0) {
    bind_rows(all_data)
  } else {
    tibble()
  }
}

# Extract all enrichment data
all_enrichment_data <- extract_enrichment_data(enrichment_results)

# Get unique cell lines
cell_lines <- unique(all_enrichment_data$cell_line)

# Function to get significant pathways per cell line (union of concentrations)
get_cell_line_pathways <- function(data, cell_line, direction, p_cutoff = 0.05) {
  data %>%
    filter(cell_line == !!cell_line, 
           direction == !!direction,
           p.adjust < p_cutoff) %>%
    pull(ID) %>%
    unique()
}

# Get union of significant pathways per cell line
cell_line_pathways <- list()
for (direction in c("up", "down")) {
  cell_line_pathways[[direction]] <- list()
  
  for (cl in cell_lines) {
    cell_line_pathways[[direction]][[cl]] <- get_cell_line_pathways(
      all_enrichment_data, cl, direction
    )
    message(paste0("Found ", length(cell_line_pathways[[direction]][[cl]]), 
                  " significant ", direction, "-regulated pathways in ", cl))
  }
}

# Function to find common pathways across all cell lines
find_common_pathways <- function(pathway_lists) {
  if (length(pathway_lists) == 0) return(character(0))
  
  # Start with the first cell line's pathways
  common <- pathway_lists[[1]]
  
  # Intersect with each additional cell line
  for (i in 2:length(pathway_lists)) {
    common <- intersect(common, pathway_lists[[i]])
  }
  
  return(common)
}

# Find common pathways across all cell lines
common_pathways <- list()
for (direction in c("up", "down")) {
  common_pathways[[direction]] <- find_common_pathways(cell_line_pathways[[direction]])
  message(paste0("Found ", length(common_pathways[[direction]]), 
                " common ", direction, "-regulated pathways across all cell lines"))
}

# Print common pathways
message("Common upregulated pathways:")
for (pathway in common_pathways[["up"]]) {
  pathway_desc <- all_enrichment_data %>% 
    filter(ID == pathway) %>% 
    pull(Description) %>% 
    first()
  message(paste0("- ", pathway, ": ", pathway_desc))
}

message("Common downregulated pathways:")
for (pathway in common_pathways[["down"]]) {
  pathway_desc <- all_enrichment_data %>% 
    filter(ID == pathway) %>% 
    pull(Description) %>% 
    first()
  message(paste0("- ", pathway, ": ", pathway_desc))
}

# Save common pathways to file
common_pathways_df <- bind_rows(
  tibble(ID = common_pathways[["up"]], direction = "up"),
  tibble(ID = common_pathways[["down"]], direction = "down")
) %>%
  left_join(
    all_enrichment_data %>% 
      select(ID, Description) %>% 
      distinct(),
    by = "ID"
  )

write_csv(common_pathways_df, 
          here("results", paste0(today_date, "_common_enriched_pathways.csv")))


##### 4. Create modified dotplots with selected pathways #####
### Fig. 7I
# Manually select pathways to display.
selected_pathways <- list(
  up = c( "HALLMARK_P53_PATHWAY", 
          "GO_RNA_SPLICING",
          "GO_MRNA_PROCESSING"
          ),
  down = c("HALLMARK_TNFA_SIGNALING_VIA_NFKB",
           "HALLMARK_INTERFERON_GAMMA_RESPONSE", 
           "HALLMARK_INTERFERON_ALPHA_RESPONSE" )
)



# Check if all selected pathways exist in the data
all_pathway_ids <- unique(all_enrichment_data$ID)
for (direction in c("up", "down")) {
  missing_pathways <- setdiff(selected_pathways[[direction]], all_pathway_ids)
  if (length(missing_pathways) > 0) {
    warning(paste("Some selected", direction, "pathways not found in data:", 
                 paste(missing_pathways, collapse=", ")))
    
    # Try to find similar pathways
    for (missing in missing_pathways) {
      possible_matches <- all_pathway_ids[grepl(gsub("_", ".*", missing), all_pathway_ids, ignore.case = TRUE)]
      if (length(possible_matches) > 0) {
        message(paste("Possible matches for", missing, ":", paste(possible_matches, collapse=", ")))
      }
    }
  }
}

# Filter enrichment data for selected pathways
dotplot_data_selected <- all_enrichment_data %>%
  filter(ID %in% c(selected_pathways[["up"]], selected_pathways[["down"]])) %>%
  # Create a ratio column from the GeneRatio
  mutate(
    # Extract numerator and denominator from GeneRatio (format: "a/b")
    numerator = as.numeric(sub("/.*$", "", GeneRatio)),
    denominator = as.numeric(sub("^.*/", "", GeneRatio)),
    # Calculate actual ratio
    ratio = numerator / denominator,
    # Calculate -log10(p.adjust) for color
    neg_log10_padj = -log10(p.adjust),
    # Create significance flag
    significant = p.adjust < 0.05,
    # Clean concentration format
    concentration = sub("uM-DMSO$", " µM", concentration)
  ) %>%
  # Order data for plotting
  mutate(
    concentration = factor(concentration, levels = c("0.3 µM", "1.0 µM")),
    cell_line = factor(cell_line, levels = cell_lines),
    # Create nicer pathway display names by removing prefixes
    pathway_name = case_when(
      startsWith(ID, "GO_") ~ gsub("GO_", "", ID),
      startsWith(ID, "HALLMARK_") ~ gsub("HALLMARK_", "", ID),
      startsWith(ID, "KEGG_") ~ gsub("KEGG_", "", ID),
      TRUE ~ ID
    ),
    # Format pathway names with spaces instead of underscores
    pathway_name = gsub("_", " ", pathway_name)
  )

# Split the data by direction
up_data <- dotplot_data_selected %>% filter(direction == "up")
down_data <- dotplot_data_selected %>% filter(direction == "down") 



data.to.plot <- up_data %>%
  filter(ID %in% selected_pathways$up) %>%
  mutate(category = "Upregulated") %>%
  bind_rows( down_data %>%
               filter(ID %in% selected_pathways$down) %>%
               mutate(category = "Downregulated") ) %>%
  mutate(ID = factor(ID, levels = c(selected_pathways$up, selected_pathways$down)),
         neg_log10_padj = if_else(category == "Downregulated", -neg_log10_padj, neg_log10_padj)) %>%
  arrange(ID)
  


data.to.plot %>% 
  ggplot(aes(x = concentration, y = pathway_name)) +
  geom_point(aes(size = ratio, color = neg_log10_padj )) +
  scale_size_continuous(name = "Gene Ratio", range = c(2, 8)) +
  scale_color_gradient2(
    name = "-log10 adj. P-value",
    low = "darkblue",
    mid = "white",
    high = "darkred",
    midpoint = 0,
    limits = c(-top.pval, top.pval), oob = scales::squish
  ) +
  facet_grid( category ~ cell_line, scale="free") +
  labs(    x = "",  y = "") +
  scale_y_discrete(limits= rev) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12, hjust = 0.5),
    strip.background = element_rect(fill = "lightgrey"),
    strip.text = element_text(face = "bold", size = 11),
    panel.grid.minor = element_blank(),
    legend.position = "right",
    strip.background.x = element_rect(fill = "grey90", linewidth = 1),
    strip.background.y =  element_rect(fill = "grey90", linewidth = 1)
  ) 



##### 5. Create separate dotplots for each cell line with top 5 pathways #####
### Supplemental Fig. S14D
# Get top 5 pathways per cell line and direction for 1.0 µM concentration only
get_top_pathways <- function(data, cell_line_filter, direction_filter, n = 5) {
  data %>%
    filter(cell_line == cell_line_filter, 
           direction == direction_filter,
           grepl("1.0.*uM", concentration)) %>%  # Filter for 1.0 µM (handles different formatting)
    arrange(p.adjust) %>%
    slice_head(n = n) %>%
    pull(ID)
}

# Select specific cell lines
selected_cell_lines <- c("KMH2", "L540")

# Create mapping for official cell line names (for display)
cell_line_names_official <- c("KMH2" = "KM-H2", "L540" = "L-540")

# Create plots for each cell line
plots_by_cell_line <- list()

top.pval <- 20

for (cl in selected_cell_lines) {
  # Get top 5 up and down pathways for this cell line
  top_up_pathways <- get_top_pathways(all_enrichment_data, cl, "up", n = 5)
  top_down_pathways <- get_top_pathways(all_enrichment_data, cl, "down", n = 5)
  
  message(paste0("\nCell line: ", cl))
  message(paste0("Top 5 upregulated pathways: ", paste(top_up_pathways, collapse=", ")))
  message(paste0("Top 5 downregulated pathways: ", paste(top_down_pathways, collapse=", ")))
  
  # Prepare data for this cell line
  # Important: filter direction-specific pathways to avoid showing upregulated pathways in downregulated facet and vice versa
  plot_data <- all_enrichment_data %>%
    filter(cell_line == cl) %>%
    filter(
      (direction == "up" & ID %in% top_up_pathways) |
      (direction == "down" & ID %in% top_down_pathways)
    ) %>%
    mutate(
      # Create a ratio column from the GeneRatio
      numerator = as.numeric(sub("/.*$", "", GeneRatio)),
      denominator = as.numeric(sub("^.*/", "", GeneRatio)),
      ratio = numerator / denominator,
      # Calculate -log10(p.adjust) for color
      neg_log10_padj = -log10(p.adjust),
      # Clean concentration format
      concentration = sub("uM-DMSO$", " µM", concentration),
      # Create category for direction
      category = if_else(direction == "up", "Upregulated", "Downregulated")
    ) %>%
    # Order data for plotting
    mutate(
      concentration = factor(concentration, levels = c("0.3 µM", "1.0 µM")),
      # Create nicer pathway display names by removing prefixes
      pathway_name = case_when(
        startsWith(ID, "GO_") ~ gsub("GO_", "", ID),
        startsWith(ID, "HALLMARK_") ~ gsub("HALLMARK_", "", ID),
        startsWith(ID, "KEGG_") ~ gsub("KEGG_", "", ID),
        TRUE ~ ID
      ),
      # Format pathway names with spaces instead of underscores
      pathway_name = gsub("_", " ", pathway_name),
      # Order by rank for up and down separately
      pathway_rank = if_else(category == "Upregulated",
                              match(ID, top_up_pathways),
                              match(ID, top_down_pathways))
    ) %>%
    mutate(
      # Adjust p-value for visualization (invert for down-regulated)
      neg_log10_padj_viz = if_else(category == "Downregulated", 
                                    -neg_log10_padj, 
                                    neg_log10_padj)
    )
  
  # Set conditional margins for each cell line
  if (cl == "L540") {
    plot_margin <- unit(c(0.1, 0.1, 0.1, 2), "cm")
  } else {
    plot_margin <- unit(c(0.1, 0.1, 0.1, 0.1), "cm")
  }
  
  # Create the dotplot for this cell line
  p <- plot_data %>%
    ggplot(aes(x = concentration, y = reorder(pathway_name, pathway_rank))) +
    geom_point(aes(size = ratio, color = neg_log10_padj_viz)) +
    scale_size_continuous(name = "Gene Ratio", range = c(2, 8)) +
    scale_color_gradient2(
      name = "-log10 adj. P-value",
      low = "darkblue",
      mid = "white",
      high = "darkred",
      midpoint = 0,
      limits = c(-top.pval, top.pval), 
      oob = scales::squish,
      labels = function(x) abs(x)  # Show absolute values in legend
    ) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y") +
    labs(title = paste0(cell_line_names_official[cl]), x = "", y = "") +
    scale_y_discrete(limits = rev) +
    theme_bw() +
    theme(
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 11, hjust = 0.5),
      strip.background = element_rect(fill = "lightgrey"),
      strip.text = element_text(face = "bold", size = 11),
      panel.grid.minor = element_blank(),
      legend.position = "right",
      plot.title = element_text(face = "bold", size = 12, hjust = 0.5),
      strip.background.x = element_rect(fill = "grey90", linewidth = 1),
      strip.background.y = element_rect(fill = "grey90", linewidth = 1),
      plot.margin = plot_margin
    )
  
  plots_by_cell_line[[cl]] <- p
}

# Combine plots side by side with shared legend
combined_plot <- ggarrange(
  plots_by_cell_line[["KMH2"]], 
  plots_by_cell_line[["L540"]],
  ncol = 2,
  nrow = 1,
  common.legend = TRUE,
  legend = "right"
)

print(combined_plot)

# Save the combined plot (both PNG and PDF)
file_prefix <- paste0(today_date, "_5_PRMT5_RNAseq_top5pathways_dotplot_", 
                      cell_line_names_official["KMH2"], "_", cell_line_names_official["L540"])

# Save as PNG
ggsave(
  here("figures", paste0(file_prefix, ".png")),
  combined_plot,
  width = 14,
  height = 4,
  dpi = 300,
  bg = "white"
)

# Save as PDF
ggsave(
  here("figures", paste0(file_prefix, ".pdf")),
  combined_plot,
  width = 14,
  height = 4,
  bg = "white"
)



# Author: Hyung Joo Lee
# Run limma differential-expression analysis and generate QC, volcano, and DEG-overlap plots.

library(here)
library(tidyverse)

library(ggpubr)

source(here("rna.epi.tools/R/analysis_functions.R"))
source(here("rna.epi.tools/R/plotting_functions.R"))


##### 1. Set up the input data and parameters #####
today_date <- Sys.Date()
file.design.table <- here("data/design_table.txt")
file.gene.counts <- here("data/formatted_data/PRMT5_HL_counts.csv")
file.log2tpm <- here("data/formatted_data/PRMT5_HL_log2TPM.csv")

gene_counts <- read.csv(file = file.gene.counts, row.names = 1)
log2TPM <- read.csv(file = file.log2tpm, row.names = 1)

sample.list <- colnames(gene_counts)

design_table <- read_tsv(file.design.table) %>%
  mutate( sample_name = gsub("-", ".", sample_name)) %>%
  dplyr::filter( sample_name %in% sample.list) %>%
  mutate( sample_name = factor(sample_name, levels = sample.list)) %>%
  arrange( sample_name ) %>%
  mutate( condition = paste(cell_line, treatment, sep="_")) %>%
  mutate( treatment = sub("^([10])", "AZD3470_\\1", treatment)) %>%
  mutate( cell_line = sub("\\.", "-", cell_line))



#IMPORTANT!
#IMPORTANT Verify the design table sample order matches the column names of gene counts and log2TPM matrix
verify_design_table(design_table, "sample_name", gene_counts)
verify_design_table(design_table, "sample_name", log2TPM)


#Output prefix for writing files
output_prefix <- "PRMT5_HL_RNAseq"

#set group and condition variable
group <- design_table$cell_line
treatment <- design_table$treatment



##### 2. Sample similarity #####
# PCA plot with group as shape
p1 <- create_PCA(abundance_table = log2TPM,
                 condition_var = treatment,
                 group_var = group,
                 group_shape = T)
p1

# PCA plot with separate PCA for each group
p2 <- create_PCA_by_group(abundance_table = log2TPM,
                          condition_var = treatment,
                          group_var = group)
gridExtra::grid.arrange(p2)


# Plot of the hierarchical clustering euclidean distance
p <- create_dendrogram(abundance_table = log2TPM,
                       condition_var = treatment,
                       group_var = group,
                       variance_filter=0.25)
p



##### 3. Differential expression analysis #####
# Set comparisons to make for conditions
design_table_all <- design_table
gene_counts_all <- gene_counts
sample_to_exclude <- c("L540_DMSO_r2")

list.cell_line <- design_table_all %>%
  pull(cell_line) %>% unique()

results <- data.frame( row.names = rownames(gene_counts_all))

for (cell_line_index in seq_along(list.cell_line)) {
  cur_cell_line <- list.cell_line[cell_line_index]
  design_table <- design_table_all %>%
    dplyr::filter(cell_line == cur_cell_line & !sample_name %in% sample_to_exclude )
  list.sample <- design_table %>% pull(sample_name) %>% as.vector()
  gene_counts <- gene_counts_all[, list.sample]
  
  y <- DGEList(round(gene_counts, digits = 0))
  keep <- rowSums(cpm(y) > 0.25) >= 2
  gene_counts <- gene_counts[keep, ]

  # Set grouping and treatment variables.
  group <- design_table$cell_line
  treatment <- design_table$treatment
  
  contrasts_to_examine <- design_table %>%
    dplyr::filter(treatment != "DMSO") %>%
    mutate(contrast = paste0(treatment, "-", "DMSO" )) %>%
    arrange(contrast) %>%
    pull(contrast) %>% unique()
  
  cur.results <- diff_rnaseq_limma(counts_table = gene_counts,
                                   group_var = group,
                                   condition_var = treatment,
                                   input_contrasts = contrasts_to_examine)
  
  cur.results <- cur.results[match(rownames(results), rownames(cur.results)), , drop = F]
  results <- cbind(results, cur.results)
}


lfc.th <- log2(1.5)
fdr.th <- 0.05

data.results.all <- results %>%
  rownames_to_column(var = "Symbol") %>%
  pivot_longer( cols = -Symbol,
                names_pattern = "(AveExpr|adj\\.P\\.Val|logFC)_(.+)",
                names_to = c(".value", "Comp") ) %>%
  mutate(cell_line = sub("_.+$", "", Comp)) %>%
  mutate(treatment = sub("^.+_(.+)-DMSO", "\\1", Comp)) %>%
  mutate(Significance = case_when(
    logFC >  lfc.th & adj.P.Val < fdr.th ~ "Upregulated",
    logFC < -lfc.th & adj.P.Val < fdr.th ~ "Downregulated",
    .default = "Not significant"
  )) 

#Write results table
file.out.wide <- here(paste0("results/", today_date, "_", output_prefix, "_limma_results_wide.csv"))
file.out.long <- here(paste0("results/", today_date, "_", output_prefix, "_limma_results_long.csv"))

write.csv(results, file.out.wide, row.names = T, quote = F)
write.csv(data.results.all, file.out.long, row.names = T, quote = F)


##### 4. Visualization of the differential expression analysis #####
##### 4-1. Table of # of DEGs #####

data.tile <- data.results.all %>% 
  dplyr::count(Comp, Significance) %>%
  complete(Comp, Significance, fill = list(n=0)) %>%
  mutate(Percent = round(100 * n / sum(n),1)) %>%
  mutate(Sum = sum(n)) %>%
  mutate(condition = sub("-DMSO$", "", Comp)) %>%
  mutate(cell_line = sub("_.*$", "", condition)) %>%
  mutate(treatment = sub("^.*_", "", condition)) %>%
  dplyr::filter(Significance != "Not significant") #%>%
  #mutate(treatment = factor(treatment, levels = ls.treatment))
ls.treatment <- data.tile %>% arrange(treatment) %>%
  pull(treatment) %>% unique()

data.tile %>%
  ggplot(aes(x=Significance, y=treatment)) + 
  geom_tile( aes(fill = Percent ), color = "black") +
  geom_text(aes(label = paste0(n, "\n(", sprintf("%.1f", Percent), "%)"),
                color = Significance),  size = 4) +
  scale_fill_gradient(low = "white", high = "pink") +
  scale_color_manual( values=c("darkblue", "darkred") ) +
  scale_x_discrete(name = "", expand = c(0,0)) +
  scale_y_discrete(name = "", expand = c(0,0)) +
  facet_wrap(~cell_line, nrow =1)+
  border()+
  theme_bw() +
  theme(text = element_text(size=12, color = "black"),
        plot.background = element_blank(),
        panel.border=element_blank(),
        panel.background = element_blank(),
        panel.grid = element_blank(),
        axis.line=element_line(color="black"),
        axis.text=element_text(color="black"),
        legend.background = element_blank(),
        legend.position = "top"
  ) 


##### 4-2. Volcano plots #####
label_top <- 20
lfc_top <- 7
fdr_top <- 3

data.volcano <- data.results.all %>%
  mutate(log.p.val = -log10(adj.P.Val)) %>%
  mutate(condition = sub("-DMSO$", "", Comp)) %>%
  mutate(cell_line = sub("_.*$", "", condition)) %>%
  mutate(treatment = sub("^.*_", "", condition)) 

### 1) Fig. 7H (1.0 µM only)
data.volcano %>% 
  dplyr::filter(treatment == "1.0uM") %>%
  ggscatter(x="logFC", y="log.p.val", color= "Significance", 
            palette = c("darkblue", "grey",  "darkred"), size = 1, alpha = 0.5,
            xlab = "Log2 Fold Change", ylab = "-log10 adj. P-value", 
            xlim = c(-lfc_top, lfc_top)
  )+
  geom_vline(xintercept = c(-lfc.th, lfc.th), color="darkgrey", linetype =2) +
  geom_hline(yintercept = -log10(fdr.th), color="darkgrey", linetype =2) +
  border()+
  facet_grid(cols=vars(cell_line)) +
  theme(
    strip.text = element_text(face = "bold", size = 12)  
  )


### 2) Supplemental Fig. S14C (all conditions)
data.volcano %>% 
  mutate(
    treatment = factor(treatment, levels = rev(ls.treatment)),
    treatment = gsub("uM", " µM", treatment)) %>%
  ggscatter(x="logFC", y="log.p.val", color= "Significance", 
            palette = c("darkblue", "grey",  "darkred"), size = 1, alpha = 0.5,
            xlab = "Log2 Fold Change", ylab = "-log10 adj. P-value", 
            xlim = c(-lfc_top, lfc_top)
            )+
  geom_vline(xintercept = c(-lfc.th, lfc.th), color="darkgrey", linetype =2) +
  geom_hline(yintercept = -log10(fdr.th), color="darkgrey", linetype =2) +
  border()+
  facet_grid(rows=vars(treatment), cols=vars(cell_line)) +
  theme(
    strip.text = element_text(face = "bold", size = 12)  
  )




##### 5. Venn diagram of DEGs within cell lines #####
### Supplemental Fig. S14C (all conditions)
# Installing required packages if not already installed
library(ggVennDiagram)
library(gridExtra)
library(grid)

# Focus on KMH2 and L540 cell lines
cell_lines_to_compare <- c("KMH2", "L540")
treatments_to_compare <- c("0.3uM", "1.0uM")

# Create a function to generate Venn diagrams for a cell line
create_venn_diagrams <- function(data_volcano, cell_line) {
  # Create plots list to hold results
  plots <- list()
  
  # Process data for this cell line
  cell_data <- data_volcano %>%
    dplyr::filter(cell_line == !!cell_line) %>%
    dplyr::filter(treatment %in% treatments_to_compare)
  
  # Process for upregulated genes
  up_data <- cell_data %>%
    dplyr::filter(Significance == "Upregulated") %>%
    dplyr::select(Symbol, treatment) %>%
    unique()
  
  # Process for downregulated genes
  down_data <- cell_data %>%
    dplyr::filter(Significance == "Downregulated") %>%
    dplyr::select(Symbol, treatment) %>%
    unique()
  
  # Create gene lists for each treatment
  up_lists <- lapply(treatments_to_compare, function(t) {
    up_data %>%
      dplyr::filter(treatment == t) %>%
      pull(Symbol)
  })
  names(up_lists) <- treatments_to_compare
  
  down_lists <- lapply(treatments_to_compare, function(t) {
    down_data %>%
      dplyr::filter(treatment == t) %>%
      pull(Symbol)
  })
  names(down_lists) <- treatments_to_compare
  
  # Create a prettier display name for treatments
  treatment_labels <- c("0.3 µM", "1.0 µM")
  names(treatment_labels) <- treatments_to_compare
  
  # Generate upregulated genes Venn diagram - with horizontal layout
  p_up <- ggVennDiagram(
    up_lists,
    category.names = treatment_labels,
    set_size = 4,
    label_size = 4,
    label_alpha = 0,  # Make default labels transparent
    edge_size = 1,    # Thinner edge lines
  ) +
    scale_fill_gradient(low = "#FFEEEE", high = "#FF5555") 
  
  # Generate downregulated genes Venn diagram - with horizontal layout
  p_down <- ggVennDiagram(
    down_lists,
    category.names = treatment_labels,
    set_size = 4,
    label_size = 4,
    label_alpha = 0,  # Make default labels transparent
    edge_size = 1,    # Thinner edge lines
  ) +
    scale_fill_gradient(low = "#EEEEFF", high = "#5555FF") 
    
  # Store the plots
  plots[["up"]] <- p_up
  plots[["down"]] <- p_down
  
  # Return the plots
  return(plots)
}

# Create Venn diagrams for each cell line
venn_plots <- list()

# Generate all the Venn diagrams
for (cl in cell_lines_to_compare) {
  venn_plots[[cl]] <- create_venn_diagrams(data.volcano, cl)
}


# Alternative layout using gtable for more precise control
create_facet_style_venn_grid <- function() {
  # Create the base plots
  plots <- list(
    venn_plots[["KMH2"]][["down"]], venn_plots[["KMH2"]][["up"]],
    venn_plots[["L540"]][["down"]], venn_plots[["L540"]][["up"]]
  )
  
  # Convert plots to grobs
  grobs <- lapply(plots, ggplotGrob)
  
  # Create column headers
  col_headers <- lapply(c("Downregulated", "Upregulated"), function(label) {
    textGrob(label, gp = gpar(fontface = "bold", fontsize = 12))
  })
  
  # Create row headers
  row_headers <- lapply(cell_lines_to_compare, function(label) {
    textGrob(label, gp = gpar(fontface = "bold", fontsize = 12), rot = 90)
  })
  
  # Calculate heights and widths
  plot_height <- unit(5, "in")
  plot_width <- unit(5, "in")
  header_height <- unit(0.3, "in")
  header_width <- unit(0.3, "in")
  
  # Create gtable
  gt <- gtable::gtable(
    widths = unit.c(header_width, plot_width, plot_width),
    heights = unit.c(header_height, plot_height, plot_height)
  )
  
  # Add column headers
  gt <- gtable::gtable_add_grob(gt, col_headers[[1]], t = 1, l = 2, b = 1, r = 2)
  gt <- gtable::gtable_add_grob(gt, col_headers[[2]], t = 1, l = 3, b = 1, r = 3)
  
  # Add row headers
  gt <- gtable::gtable_add_grob(gt, row_headers[[1]], t = 2, l = 1, b = 2, r = 1)
  gt <- gtable::gtable_add_grob(gt, row_headers[[2]], t = 3, l = 1, b = 3, r = 1)
  
  # Add plots
  gt <- gtable::gtable_add_grob(gt, grobs[[1]], t = 2, l = 2, b = 2, r = 2)
  gt <- gtable::gtable_add_grob(gt, grobs[[2]], t = 2, l = 3, b = 2, r = 3)
  gt <- gtable::gtable_add_grob(gt, grobs[[3]], t = 3, l = 2, b = 3, r = 2)
  gt <- gtable::gtable_add_grob(gt, grobs[[4]], t = 3, l = 3, b = 3, r = 3)
  
  return(gt)
}

# Create and save the facet-style grid
facet_grid_plot <- create_facet_style_venn_grid()
ggsave(
  filename = here(paste0("figures/", today_date, "_venn_diagram_facet_style.png")),
  plot = facet_grid_plot,
  width = 12,
  height = 10,
  dpi = 300
)

# Write the intersecting genes to files (same as before)
write_intersection_genes <- function() {
  for (cl in cell_lines_to_compare) {
    # Get the gene lists
    cell_data <- data.volcano %>% dplyr::filter(cell_line == cl)
    
    # Up genes
    up_0.3 <- cell_data %>% dplyr::filter(treatment == "0.3uM", Significance == "Upregulated") %>% pull(Symbol) %>% unique()
    up_1.0 <- cell_data %>% dplyr::filter(treatment == "1.0uM", Significance == "Upregulated") %>% pull(Symbol) %>% unique()
    up_intersection <- intersect(up_0.3, up_1.0)
    
    # Down genes
    down_0.3 <- cell_data %>% dplyr::filter(treatment == "0.3uM", Significance == "Downregulated") %>% pull(Symbol) %>% unique()
    down_1.0 <- cell_data %>% dplyr::filter(treatment == "1.0uM", Significance == "Downregulated") %>% pull(Symbol) %>% unique()
    down_intersection <- intersect(down_0.3, down_1.0)
    
    # Write to files
    write.table(up_intersection, 
                file = here(paste0("results/", today_date, "_", cl, "_upregulated_intersection.txt")),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
    
    write.table(down_intersection,
                file = here(paste0("results/", today_date, "_", cl, "_downregulated_intersection.txt")),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
}

# Call the function to write intersection genes to files
write_intersection_genes()

##### 5b. Alternative Venn diagram using VennDiagram package #####
if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram")
}
library(VennDiagram)
# Suppress messages from VennDiagram package to keep console clean
futile.logger::flog.threshold(futile.logger::ERROR)

# Create directory for Venn diagrams
venn_dir <- here("figures", "venn_diagrams")
dir.create(venn_dir, showWarnings = FALSE, recursive = TRUE)

# Fix the create_venn_alternative function to handle empty sets

create_venn_alternative <- function(data_volcano, cell_lines = c("KMH2", "L540"), 
                                   treatments = c("0.3uM", "1.0uM")) {
  
  # Process each cell line
  for (cl in cell_lines) {
    message(paste0("Creating alternative Venn diagrams for cell line: ", cl))
    
    # Filter data for this cell line
    cell_data <- data_volcano %>%
      dplyr::filter(cell_line == cl) %>%
      dplyr::filter(treatment %in% treatments)
    
    # Create gene lists for upregulated genes
    up_sets <- lapply(treatments, function(t) {
      cell_data %>%
        dplyr::filter(treatment == t, Significance == "Upregulated") %>%
        pull(Symbol) %>%
        unique()
    })
    names(up_sets) <- treatments
    
    # Create gene lists for downregulated genes
    down_sets <- lapply(treatments, function(t) {
      cell_data %>%
        dplyr::filter(treatment == t, Significance == "Downregulated") %>%
        pull(Symbol) %>%
        unique()
    })
    names(down_sets) <- treatments
    
    # Print info about the sets
    message(paste0("  Upregulated genes in 0.3 µM: ", length(up_sets[[1]])))
    message(paste0("  Upregulated genes in 1.0 µM: ", length(up_sets[[2]])))
    message(paste0("  Intersection of upregulated genes: ", length(intersect(up_sets[[1]], up_sets[[2]]))))
    message(paste0("  Downregulated genes in 0.3 µM: ", length(down_sets[[1]])))
    message(paste0("  Downregulated genes in 1.0 µM: ", length(down_sets[[2]])))
    message(paste0("  Intersection of downregulated genes: ", length(intersect(down_sets[[1]], down_sets[[2]]))))
    
    # Pretty labels for treatments
    treatment_labels <- c("0.3 µM", "1.0 µM")
    names(treatment_labels) <- treatments
    
    # Set up colors
    up_colors <- c("#FFCCCC", "#FF6666")
    down_colors <- c("#CCCCFF", "#6666FF")
    
    # Check if we have genes in both sets for upregulated
    if (length(up_sets[[1]]) > 0 && length(up_sets[[2]]) > 0) {
      # Upregulated genes Venn diagram
      up_venn <- VennDiagram::venn.diagram(
        x = up_sets,
        filename = NULL,
        output = TRUE,
        # Circle and label settings
        lwd = 2,
        lty = 'solid',
        fill = up_colors,
        alpha = 0.5,
        # Title settings
        main = paste0(cl, " Upregulated Genes"),
        main.cex = 1.5,
        main.fontface = "bold",
        # Text settings
        cex = 1.2,
        fontface = "bold",
        cat.cex = 1.2,
        cat.fontface = "bold",
        cat.pos = c(0, 0),
        cat.dist = c(0.05, 0.05),
        category.names = treatment_labels,
        # Layout settings
        euler.d = TRUE,
        scaled = TRUE,
        rotation.degree = 0,
        # Other settings
        margin = 0.05,
        direct.area = TRUE,
        # Diagram scaling to set size proportional to counts
        height = 3000,
        width = 3000,
        resolution = 300
      )
      
      # Save upregulated Venn diagram
      up_filename <- here(paste0(venn_dir, "/", today_date, "_venn_", cl, "_upregulated_alt.png"))
      png(up_filename, width = 3000, height = 3000, res = 300)
      grid.draw(up_venn)
      dev.off()
      message(paste0("  Created upregulated Venn diagram: ", up_filename))
    } else {
      message("  Skipping upregulated Venn diagram - not enough data in sets")
      # Create a placeholder or simple graphic showing the non-empty set
      up_venn <- NULL
    }
    
    # Check if we have genes in both sets for downregulated
    if (length(down_sets[[1]]) > 0 && length(down_sets[[2]]) > 0) {
      # Downregulated genes Venn diagram
      down_venn <- VennDiagram::venn.diagram(
        x = down_sets,
        filename = NULL,
        output = TRUE,
        # Circle and label settings
        lwd = 2,
        lty = 'solid',
        fill = down_colors,
        alpha = 0.5,
        # Title settings
        main = paste0(cl, " Downregulated Genes"),
        main.cex = 1.5,
        main.fontface = "bold",
        # Text settings
        cex = 1.2,
        fontface = "bold",
        cat.cex = 1.2,
        cat.fontface = "bold",
        cat.pos = c(0, 0),
        cat.dist = c(0.05, 0.05),
        category.names = treatment_labels,
        # Layout settings
        euler.d = TRUE,
        scaled = TRUE,
        rotation.degree = 0,
        # Other settings
        margin = 0.05,
        direct.area = TRUE,
        # Diagram scaling to set size proportional to counts
        height = 3000,
        width = 3000,
        resolution = 300
      )
      
      # Save downregulated Venn diagram
      down_filename <- here(paste0(venn_dir, "/", today_date, "_venn_", cl, "_downregulated_alt.png"))
      png(down_filename, width = 3000, height = 3000, res = 300)
      grid.draw(down_venn)
      dev.off()
      message(paste0("  Created downregulated Venn diagram: ", down_filename))
    } else {
      message("  Skipping downregulated Venn diagram - not enough data in sets")
      # Create a placeholder or simple graphic
      down_venn <- NULL
    }
    
    # Create a combined image with both Venn diagrams if both exist
    if (!is.null(up_venn) && !is.null(down_venn)) {
      combined_filename <- here(paste0(venn_dir, "/", today_date, "_venn_", cl, "_combined_alt.png"))
      png(combined_filename, width = 6000, height = 3000, res = 300)
      grid.newpage()
      grid.arrange(
        down_venn, up_venn,
        ncol = 2,
        top = textGrob(paste0(cl, " DEGs: 0.3 µM vs 1.0 µM"), 
                       gp = gpar(fontsize = 36, fontface = "bold"))
      )
      dev.off()
      message(paste0("  Created combined Venn diagram: ", combined_filename))
    } else {
      message("  Skipping combined Venn diagram - missing one or both diagrams")
    }
  }
  
  # Create a 2x2 grid of all Venn diagrams, if all exist
  create_combined_grid <- function() {
    # Check if all files exist
    all_files_exist <- TRUE
    venn_files <- list()
    for (cl in cell_lines) {
      down_file <- here(paste0(venn_dir, "/", today_date, "_venn_", cl, "_downregulated_alt.png"))
      up_file <- here(paste0(venn_dir, "/", today_date, "_venn_", cl, "_upregulated_alt.png"))
      
      if (!file.exists(down_file) || !file.exists(up_file)) {
        all_files_exist <- FALSE
        message(paste0("Missing diagram file for ", cl, ". Cannot create combined grid."))
        break
      }
      
      venn_files[[paste0(cl, "_down")]] <- down_file
      venn_files[[paste0(cl, "_up")]] <- up_file
    }
    
    if (all_files_exist) {
      # Read in the images
      venn_images <- lapply(venn_files, function(file) {
        tryCatch({
          png::readPNG(file)
        }, error = function(e) {
          message(paste0("Error reading file: ", file, " - ", e$message))
          return(NULL)
        })
      })
      
      # Check if all images were read successfully
      if (any(sapply(venn_images, is.null))) {
        message("Could not read all image files. Skipping combined grid.")
        return(NULL)
      }
      
      venn_grobs <- lapply(venn_images, grid::rasterGrob)
      
      # Create the combined grid
      all_grid_filename <- here(paste0(venn_dir, "/", today_date, "_venn_all_cell_lines_alt.png"))
      png(all_grid_filename, width = 6000, height = 6000, res = 300)
      grid.newpage()
      
      # Push the viewport with the layout
      pushViewport(viewport(layout = grid.layout(4, 4, 
                                                widths = unit(c(0.1, 1, 1, 0.1), "null"),
                                                heights = unit(c(0.1, 1, 1, 0.1), "null"))))
      
      # Add column headers
      grid.text("Downregulated", vp = viewport(layout.pos.row = 1, layout.pos.col = 2), 
                gp = gpar(fontsize = 36, fontface = "bold"))
      grid.text("Upregulated", vp = viewport(layout.pos.row = 1, layout.pos.col = 3), 
                gp = gpar(fontsize = 36, fontface = "bold"))
      
      # Add row headers
      grid.text("KMH2", vp = viewport(layout.pos.row = 2, layout.pos.col = 1), 
                gp = gpar(fontsize = 36, fontface = "bold"), rot = 90)
      grid.text("L540", vp = viewport(layout.pos.row = 3, layout.pos.col = 1), 
                gp = gpar(fontsize = 36, fontface = "bold"), rot = 90)
      
      # Add the Venn diagrams
      grid.draw(venn_grobs[["KMH2_down"]], vp = viewport(layout.pos.row = 2, layout.pos.col = 2))
      grid.draw(venn_grobs[["KMH2_up"]], vp = viewport(layout.pos.row = 2, layout.pos.col = 3))
      grid.draw(venn_grobs[["L540_down"]], vp = viewport(layout.pos.row = 3, layout.pos.col = 2))
      grid.draw(venn_grobs[["L540_up"]], vp = viewport(layout.pos.row = 3, layout.pos.col = 3))
      
      dev.off()
      message(paste0("Created combined grid of all Venn diagrams: ", all_grid_filename))
    }
  }
  
  # Try to create the combined grid
  tryCatch({
    create_combined_grid()
  }, error = function(e) {
    message(paste0("Error creating combined grid: ", e$message))
  })
}

# Run the alternative Venn diagram function
create_venn_alternative(data.volcano)





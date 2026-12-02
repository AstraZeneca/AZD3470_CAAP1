# Author: Hyung Joo Lee
# Summarize and plot rMATS splicing events for CAAP1 knockout versus wild type.

library(here)
library(tidyverse)
library(fs)


##### 1. Set up and load the input data #####
path.rmats.output <- here("data/rmats_vs_ctrl/")
fdr_cutoff <- 0.05
incl_diff_cutoff <- 0.1


# Define event types
event_types <- c("RI", "MXE", "A3SS", "A5SS", "SE")

# Function to read and process individual event files
read_event_file <- function(file_path, event_type) {
  # Get the parent directory name (condition)
  parent_dir <- basename(dirname(file_path))
  
  # Read the file and select required columns
  data <- read_tsv(file_path) %>%
    select(FDR, IncLevelDifference) %>%
    filter(FDR < fdr_cutoff) %>%
    mutate(
      IncLevelDifference = as.numeric(IncLevelDifference),
      EventType = event_type,
      comparison = parent_dir
      )
  
  return(data)
}

# Find all event files and combine them
data_list <- list()

for (event_type in event_types) {
  # Pattern to match files for this event type
  pattern <- paste0("**CAAP1_KO_DMSO_*_vs_ctrl/", event_type, ".MATS.JCEC.txt")
  
  # Find all files with this pattern
  file_paths <- dir_ls(path = path.rmats.output, 
                       recurse = TRUE, 
                       glob = pattern)
  
  # Read and process each file
  for (file_path in file_paths) {
    data_list[[length(data_list) + 1]] <- read_event_file(file_path, event_type)
  }
}

# Combine all data
list.eventType <- c("RI", "MXE", "A3SS", "A5SS", "SE")
list.significance <- c("Not Significant", list.eventType)

data.rmats.events <- bind_rows(data_list) %>%
  mutate(
    significance = if_else(FDR < fdr_cutoff & abs(IncLevelDifference) > incl_diff_cutoff, 
                           EventType, "Not Significant"),
    significance = factor(significance, levels = list.significance),
    EventType = factor(EventType, levels = list.eventType)
  ) %>% 
  mutate(comparison = gsub("_vs_ctrl$", "", comparison),
    comparison = gsub("HCC_15", "HCC15", comparison),
         comparison = gsub("NCI_H838", "NCIH838", comparison),
         comparison = gsub("AKAP_KO", "AKAPKO", comparison),
         comparison = gsub("CAAP1_KO", "CAAP1KO", comparison),
  ) %>%
  tidyr::separate_wider_delim(
    comparison,
    delim = "_",
    names = c("cell_line", "genotype", "concentration", "timepoint"),
    cols_remove = FALSE,
    too_many = "merge",
    too_few = "align_start"
  ) %>%
  mutate(
    cell_line = gsub("NCIH838", "NCI-H838", cell_line),
    timepoint = gsub("hr", " hr", timepoint)
  ) %>%
  arrange(significance)


##### 2. Summarize significant events per comparison and event type #####
# Create a summary of significant events with direction information
data.rmats.summary <- data.rmats.events %>%
  # Apply significance criteria: FDR < 0.05 and |IncLevelDifference| > 0.1
  filter(FDR < fdr_cutoff, abs(IncLevelDifference) > incl_diff_cutoff) %>%
  # Group by comparison, event type and direction
  mutate(
    # Direction based on IncLevelDifference
    direction = case_when(
      IncLevelDifference > 0 ~ "SigEventsJCECSample1HigherInclusion", # Sample 1 has higher inclusion
      IncLevelDifference < 0 ~ "SigEventsJCECSample2HigherInclusion", # Sample 2 has higher inclusion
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
data.rmats.plot.ko_wt <- data.rmats.summary %>%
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
  mutate(
    #cell_line = gsub("HCC15", "HCC-15", cell_line),
    cell_line = gsub("NCIH838", "NCI-H838", cell_line),
    timepoint = factor(gsub("hr", " hr", timepoint), levels = c("96 hr", "144 hr"))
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
      direction == "SigEventsJCECSample1HigherInclusion" ~ "CAAP1 KO > CAAP1 WT",
      direction == "SigEventsJCECSample2HigherInclusion" ~ "CAAP1 KO < CAAP1 WT",
#      direction == "SigEventsJCECSample1HigherInclusion" ~ "CAAP1 KO > Control (WT)",
#      direction == "SigEventsJCECSample2HigherInclusion" ~ "CAAP1 KO < Control (WT)",
      TRUE ~ direction
    )
  )

#### Create the horizontal bar plot  ####
### SUPPLEMENTARY FIG. S11C
p.bar.ase.ko_wt <- data.rmats.plot.ko_wt %>%
  mutate(
    #treatment = paste(concentration, timepoint, sep = " "),
    #treatment = factor(treatment, list.treatment),
    cell_line = gsub("HCC-15", "HCC15", cell_line),
    direction = factor(direction, levels = c("CAAP1 KO > CAAP1 WT", 
                                             "CAAP1 KO < CAAP1 WT")),
    EventType = factor(EventType, list.eventType)) %>%
  ggplot( aes(x = count, y = EventType, fill = direction)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("CAAP1 KO > CAAP1 WT" = "purple", 
                               "CAAP1 KO < CAAP1 WT" = "grey70")) +
#  scale_fill_manual(values = c("CAAP1 KO > Control (WT)" = "purple", 
#                               "CAAP1 KO < Control (WT)" = "grey70")) +
  scale_x_continuous(limits = c(0,5000)) +
  facet_grid(timepoint ~ cell_line) +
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
    strip.background = element_rect(fill = "lightgrey", color = "black"),
    #panel.grid.major = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.x = element_text(size = 9, color = "black"),
    axis.text.y = element_text(size = 10, color = "black")
  )

file.out <- here("figures", paste0(Sys.Date(), "_barplot_ASE_CAAP1_KO_vs_WT.pdf"))
pdf(file.out, width = 6, height = 4)
print(p.bar.ase.ko_wt)
dev.off()

file.out <- here("figures", paste0(Sys.Date(), "_barplot_ASE_CAAP1_KO_vs_WT.png"))
png(file.out, width = 6, height = 4, units = "in", res = 300)
print(p.bar.ase.ko_wt)
dev.off()




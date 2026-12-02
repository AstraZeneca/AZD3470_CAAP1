# Author: Hyung Joo Lee
# Summarize significant rMATS JCEC events and plot splicing changes by cell line and treatment.

library(here)
library(tidyverse)
library(fs)


##### 1. Set up and load the input data #####
path.rmats.output <- here("data/rmats/")


# Define event types
event_types <- c("RI", "MXE", "A3SS", "A5SS", "SE")

# Function to read and process individual event files
read_event_file <- function(file_path, event_type) {
  # Get the parent directory name (condition)
  parent_dir <- basename(dirname(file_path))
  
  # Read the file and select required columns
  data <- read_tsv(file_path) %>%
    select(FDR, IncLevelDifference) %>%
    filter(FDR < 0.05) %>%
    mutate(
      IncLevelDifference = as.numeric(IncLevelDifference),
      EventType = event_type,
      comparison = parent_dir,
      significance = ifelse(FDR < 0.05 & abs(IncLevelDifference) > 0.1, "Significant", "Not Significant")
    ) %>% separate(comparison, into = c("cell_line", "concentration"), sep = "_", remove = FALSE)
  
  return(data)
}

# Find all event files and combine them
data_list <- list()

for (event_type in event_types) {
  # Pattern to match files for this event type
  pattern <- paste0("**/", event_type, ".MATS.JCEC.txt")
  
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
list.cell_line <- c("L540", "L428", "KMH2")
list.significance <- c("Not Significant", list.eventType)

data.rmats.events <- bind_rows(data_list) %>%
  mutate(
    significance = if_else(significance == "Significant", EventType, significance),
    significance = factor(significance, levels = list.significance),
    EventType = factor(EventType, levels = list.eventType),
    cell_line = factor(cell_line, levels = list.cell_line)
  ) %>% arrange(significance)


##### 2. Summarize significant events per comparison and event type #####
# Create a summary of significant events with direction information
data.rmats.summary <- data.rmats.events %>%
  # Apply significance criteria: FDR < 0.05 and |IncLevelDifference| > 0.1
  filter(FDR < 0.05, abs(IncLevelDifference) > 0.1) %>%
  # Group by comparison, event type and direction
  mutate(
    # Direction based on IncLevelDifference
    direction = case_when(
      IncLevelDifference > 0 ~ "SigEventsJCECSample1HigherInclusion", # PRMT5i > DMSO
      IncLevelDifference < 0 ~ "SigEventsJCECSample2HigherInclusion", # PRMT5i < DMSO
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
data.rmats.plot <- data.rmats.summary %>%
  # Keep only the columns we need
  select(EventType, SigEventsJCECSample1HigherInclusion, SigEventsJCECSample2HigherInclusion, comparison) %>%
  # Split the comparison into cell line and concentration
  separate(comparison, into = c("cell_line", "concentration"), sep = "_", remove = FALSE) %>%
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

# Create the horizontal bar plot.
### Fig. 7J

data.rmats.plot %>%
  mutate(
    concentration = factor(concentration, levels = c("0.3uM", "1.0uM")),
    concentration = gsub("uM", " µM", concentration),
    EventType = factor(EventType, list.eventType)) %>%
  ggplot( aes(x = count, y = EventType, fill = direction)) +
  geom_col(position = "dodge") +
  scale_fill_manual(values = c("AZD3470 > DMSO" = "darkgreen", "AZD3470 < DMSO" = "grey70")) +
  facet_grid(concentration~ cell_line) +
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
    axis.text.y = element_text(size = 10)
  )

# Create the horizontal bar plot
### Supplementary Fig. S14E
list.eventType <- c("Retained intron",
                    "Mutually exclusive exons",
                    "Alternative 3\' splice sites",
                    "Alternative 5\' splice sites",
                    "Skipped exon")

data.rmats.summary.main <- data.rmats.events %>%
  # Apply significance criteria: FDR < 0.05 and |IncLevelDifference| > 0.1
  filter(FDR < 0.05, abs(IncLevelDifference) > 0.1) %>%
  # Group by comparison, event type and direction
  group_by(comparison, EventType) %>%
  summarize(count = n(), .groups = "drop") 

data.rmats.plot.main <- data.rmats.summary.main %>%
  # Keep only the columns we need
  select(EventType, count, comparison) %>%
  # Split the comparison into cell line and concentration
  separate(comparison, into = c("cell_line", "concentration"), sep = "_", remove = FALSE) %>%
  # Reshape from wide to long format for ggplot
  pivot_longer(
    cols = count,
    names_to = "direction",
    values_to = "count"
  )  
  
# Define attractive color palette for the different splicing types
colours = c("#A54657", "#582630", "#F7EE7F", "#4DAA57", "#F1A66A")


data.rmats.plot.main %>%
  filter(concentration == "1.0uM") %>%
  mutate(EventType = case_when(
    EventType == "RI" ~ "Retained intron",
    EventType == "MXE" ~ "Mutually exclusive exons",
    EventType == "A3SS" ~ "Alternative 3\' splice sites",
    EventType == "A5SS" ~ "Alternative 5\' splice sites",
    EventType == "SE" ~ "Skipped exon"
  )) %>%
  mutate(EventType = factor(EventType, list.eventType)) %>%
  ggplot( aes(x = count, y = EventType, fill = EventType)) +
  geom_col(position = "dodge") +
  facet_grid(~ cell_line) +
  scale_fill_manual(values = colours) +
  labs(
    title = "",
    x = "Number of events",
    y = "",
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", color = "black", size = 12),
    strip.background = element_rect(fill = "grey90", color = "black" ),
    #panel.grid.major = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(color = "black")
  )




# =============================================================================
# CpG methylation heatmap for a genomic region
#
# Purpose : Heatmap of per-CpG methylation across samples.
#             Rows    = samples, ordered by ROW_ORDER_VAR
#             Columns = CpG positions in genomic order
#             Fill    = methylation proportion (0-1)
#
# Inputs  : - One bedGraph file per sample in INPUT_DIR. File name (without
#             extension) must equal Sample_ID in the grouping file.
#             Expected columns (tab-delimited, one header line):
#             chr, start, end, methylation %, methylated count, unmethylated count
#           - Excel grouping file with columns Sample_ID and ROW_ORDER_VAR.
#
# Outputs : PDF and PNG heatmaps written to OUTPUT_DIR.
#
# Requires: R >= 4.0; data.table, dplyr, readxl, tidyr, pheatmap, grid
#           (install once with install.packages()).
#
# Method notes:
#   - CpG sites with total coverage <= MIN_COVERAGE are set to missing.
#   - CpG sites with missing values in any sample are removed (REMOVE_NA_COLS).
#   - X-axis shows at most MAX_X_AXIS_LABELS evenly spaced position labels,
#     always including the first and last CpG.
# =============================================================================

library(data.table)
library(dplyr)
library(readxl)
library(tidyr)
library(pheatmap)
library(grid)

# =============================================================================
# 1. USER PARAMETERS
# =============================================================================

# --- Paths -------------------------------------------------------------------
INPUT_DIR     <- "."                          # folder containing .bedGraph files
GROUPING_FILE <- "Sample_grouping.xlsx"       # Sample_ID | <ROW_ORDER_VAR>
OUTPUT_DIR    <- "."
OUTPUT_BASENAME <- "CpG_methylation_heatmap"

# --- Genomic region ----------------------------------------------------------
REGION_CHR   <- "chr9"
REGION_START <- 20600000L
REGION_END   <- 21998000L
MIN_COVERAGE <- 10L              # minimum total reads per CpG

# --- Samples -----------------------------------------------------------------
ROW_ORDER_VAR   <- "MTAP_methyation"   # grouping column used to order samples
EXCLUDE_SAMPLES <- c()                 # Sample_ID values to drop
REMOVE_NA_COLS  <- TRUE                # drop CpGs with any missing value

# --- Axis labels -------------------------------------------------------------
MAX_X_AXIS_LABELS <- 20L         # maximum number of CpG position labels
FONTSIZE_ROW      <- 6
FONTSIZE_COL      <- 4

# --- Colours and legend ------------------------------------------------------
HEAT_LOW  <- "#F7FBFF"
HEAT_MID  <- "#6BAED6"
HEAT_HIGH <- "#08306B"
LEGEND_HEIGHT_CM <- 2
LEGEND_WIDTH_CM  <- 0.3
LEGEND_FONTSIZE  <- 4

# --- Cell size (points) and output ------------------------------------------
CELL_WIDTH  <- 0.5               # per CpG
CELL_HEIGHT <- 8                 # per sample
PNG_DPI     <- 600
MAX_DIM_IN  <- 200               # cap on figure width/height (inches)

# =============================================================================
# 2. READ SAMPLE METADATA
# =============================================================================

if (!file.exists(GROUPING_FILE))
  stop("Grouping file not found: ", GROUPING_FILE)
if (!dir.exists(OUTPUT_DIR)) dir.create(OUTPUT_DIR, recursive = TRUE)

meta <- readxl::read_excel(GROUPING_FILE, sheet = 1)
names(meta) <- trimws(names(meta))

for (col in c("Sample_ID", ROW_ORDER_VAR)) {
  if (!col %in% names(meta))
    stop("Column '", col, "' not found. Available: ",
         paste(names(meta), collapse = ", "))
}

sample_meta <- as.data.frame(meta[, unique(c("Sample_ID", ROW_ORDER_VAR))])
sample_meta$Sample_ID <- trimws(as.character(sample_meta$Sample_ID))
sample_meta[[ROW_ORDER_VAR]] <- as.character(sample_meta[[ROW_ORDER_VAR]])

if (length(EXCLUDE_SAMPLES) > 0) {
  sample_meta <- sample_meta[!sample_meta$Sample_ID %in% EXCLUDE_SAMPLES, ]
  message("Excluded samples: ", paste(EXCLUDE_SAMPLES, collapse = ", "))
}
message("Samples in grouping file after exclusion: ", nrow(sample_meta))

# =============================================================================
# 3. READ bedGraph FILES AND APPLY COVERAGE FILTER
# =============================================================================

files <- list.files(INPUT_DIR, pattern = "\\.bedGraph$", ignore.case = TRUE,
                    full.names = TRUE)
if (length(files) == 0) stop("No .bedGraph files found in: ", INPUT_DIR)
file_ids <- tools::file_path_sans_ext(basename(files))
message("Reading ", length(files), " bedGraph files")

read_one <- function(i) {
  dt <- tryCatch(
    fread(files[i], sep = "\t", header = FALSE, skip = 1,
          col.names  = c("chr", "Start", "Stop", "Meth_Perc",
                         "Meth_Count", "Unmeth_Count"),
          colClasses = list(character = "chr",
                            integer   = c("Start", "Stop", "Meth_Count",
                                          "Unmeth_Count"),
                            numeric   = "Meth_Perc"),
          showProgress = FALSE),
    error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)
  dt <- dt[chr == REGION_CHR & Start >= REGION_START & Stop <= REGION_END]
  if (nrow(dt) == 0) return(NULL)
  dt[, Total_Count := Meth_Count + Unmeth_Count]
  dt[, Sample_ID   := file_ids[i]]
  as.data.frame(dt)
}

all_data <- do.call(rbind, Filter(Negate(is.null), lapply(seq_along(files), read_one)))
if (is.null(all_data)) stop("No CpG records found in the requested region.")
message("CpG records in region: ", nrow(all_data))

all_data$Meth_Prop <- ifelse(all_data$Total_Count > MIN_COVERAGE,
                             all_data$Meth_Perc / 100, NA_real_)
all_data$CpG_pos   <- all_data$Start

# Keep only samples present in the grouping file with a non-missing ordering value
all_data <- all_data[all_data$Sample_ID %in% sample_meta$Sample_ID, ]
if (nrow(all_data) == 0)
  stop("No bedGraph file names match Sample_ID values in the grouping file.")
valid_ids <- sample_meta$Sample_ID[!is.na(sample_meta[[ROW_ORDER_VAR]])]
all_data  <- all_data[all_data$Sample_ID %in% valid_ids, ]

# =============================================================================
# 4. BUILD METHYLATION MATRIX (samples x CpGs)
# =============================================================================

mat_long <- all_data[!is.na(all_data$Meth_Prop), c("CpG_pos", "Sample_ID", "Meth_Prop")]
mat_long <- mat_long[!duplicated(mat_long[, c("CpG_pos", "Sample_ID")]), ]
if (nrow(mat_long) == 0) stop("No valid (CpG, sample) pairs after coverage filter.")

mat_wide <- tidyr::pivot_wider(mat_long, id_cols = "Sample_ID",
                               names_from = "CpG_pos", values_from = "Meth_Prop")

cpg_pos <- as.integer(colnames(mat_wide)[-1])
o       <- order(cpg_pos)
mat_wide <- mat_wide[, c(1, o + 1)]
cpg_pos  <- cpg_pos[o]

mat <- as.matrix(mat_wide[, -1, drop = FALSE])
rownames(mat) <- mat_wide$Sample_ID
colnames(mat) <- formatC(cpg_pos, format = "d", big.mark = ",")
message("Matrix before NA filter: ", nrow(mat), " samples x ", ncol(mat), " CpGs")

if (REMOVE_NA_COLS) {
  keep <- colSums(is.na(mat)) == 0
  message(sprintf("Removed %d CpGs with missing values; %d retained",
                  sum(!keep), sum(keep)))
  mat     <- mat[, keep, drop = FALSE]
  cpg_pos <- cpg_pos[keep]
}

if (nrow(mat) < 3 || ncol(mat) < 3)
  stop(sprintf("Matrix too small for pheatmap (%d x %d); need at least 3 x 3.",
               nrow(mat), ncol(mat)))

# Order samples by ROW_ORDER_VAR
row_order_vals <- sample_meta[[ROW_ORDER_VAR]][match(rownames(mat), sample_meta$Sample_ID)]
mat <- mat[order(row_order_vals, na.last = TRUE), , drop = FALSE]
message("Final matrix: ", nrow(mat), " samples x ", ncol(mat), " CpGs")

# =============================================================================
# 5. LABELS AND COLOURS
# =============================================================================

heat_cols <- colorRampPalette(c(HEAT_LOW, HEAT_MID, HEAT_HIGH))(100)

# Select at most max_labels evenly spaced CpG positions to label,
# always including the first and last CpG.
make_position_labels <- function(pos, max_labels) {
  n      <- length(pos)
  labels <- rep("", n)
  if (n == 0 || max_labels <= 0) return(labels)
  idx <- seq_len(n)
  if (is.finite(max_labels) && n > max_labels)
    idx <- unique(round(seq(1, n, length.out = max_labels)))
  idx <- sort(unique(c(idx, 1L, n)))
  labels[idx] <- formatC(pos[idx], format = "d", big.mark = ",")
  labels
}

col_labels <- make_position_labels(cpg_pos, MAX_X_AXIS_LABELS)
row_labels <- rownames(mat)

# =============================================================================
# 6. FIGURE DIMENSIONS AND DRAWING FUNCTIONS
# =============================================================================

pt_to_in <- 1 / 72
fig_w <- min(max(8, ncol(mat) * CELL_WIDTH  * pt_to_in + 3.0 + 3.5), MAX_DIM_IN)
fig_h <- min(max(6, nrow(mat) * CELL_HEIGHT * pt_to_in + 2.4 + 4.0), MAX_DIM_IN)

draw_legend <- function() {
  pushViewport(viewport(
    x = unit(1, "npc") - unit(0.5, "cm"),
    y = unit(1, "npc") - unit(1.5, "cm"),
    width = unit(LEGEND_WIDTH_CM, "cm"), height = unit(LEGEND_HEIGHT_CM, "cm"),
    just = c("right", "top")))
  grid.raster(matrix(rev(heat_cols), ncol = 1), interpolate = TRUE,
              width = unit(1, "npc"), height = unit(1, "npc"))
  grid.rect(gp = gpar(fill = NA, col = "grey40", lwd = 0.5))
  tick_vals <- seq(0, 1, by = 0.25)
  for (v in tick_vals) {
    grid.text(sprintf("%.2f", v), x = unit(1, "npc") + unit(1, "mm"),
              y = unit(v, "npc"), just = c("left", "centre"),
              gp = gpar(fontsize = LEGEND_FONTSIZE))
  }
  grid.text("Methylation", x = unit(0.5, "npc"), y = unit(1, "npc") + unit(3, "mm"),
            just = c("centre", "bottom"),
            gp = gpar(fontsize = LEGEND_FONTSIZE, fontface = "bold"))
  popViewport()
}

draw_heatmap <- function() {
  pheatmap::pheatmap(
    mat, color = heat_cols, breaks = seq(0, 1, length.out = 101),
    na_col = "#D3D3D3", cluster_rows = FALSE, cluster_cols = FALSE,
    cellwidth = CELL_WIDTH, cellheight = CELL_HEIGHT,
    labels_row = row_labels, labels_col = col_labels,
    fontsize = 6, fontsize_row = FONTSIZE_ROW, fontsize_col = FONTSIZE_COL,
    angle_col = 90, border_color = NA, legend = FALSE,
    main = paste0("CpG methylation  |  ", REGION_CHR, ":",
                  format(REGION_START, big.mark = ","), "-",
                  format(REGION_END, big.mark = ","),
                  "\nOrdered by ", ROW_ORDER_VAR))
  draw_legend()
}

# =============================================================================
# 7. EXPORT
# =============================================================================

region_tag <- sprintf("%s_%d_%d", REGION_CHR, REGION_START, REGION_END)
out_stem   <- file.path(OUTPUT_DIR, paste0(OUTPUT_BASENAME, "_", region_tag))

export_figure <- function(path, open_device) {
  open_device()
  on.exit(dev.off(), add = TRUE)
  draw_heatmap()
  message("Saved: ", path)
}

export_figure(paste0(out_stem, ".pdf"),
              function() pdf(paste0(out_stem, ".pdf"), width = fig_w,
                             height = fig_h, onefile = FALSE))
export_figure(paste0(out_stem, ".png"),
              function() png(paste0(out_stem, ".png"), width = fig_w,
                             height = fig_h, units = "in", res = PNG_DPI))

message(sprintf("Figure size: %.1f x %.1f in; matrix: %d samples x %d CpGs; %d x-axis labels",
                fig_w, fig_h, nrow(mat), ncol(mat), sum(col_labels != "")))

# Record software versions for reproducibility
print(sessionInfo())

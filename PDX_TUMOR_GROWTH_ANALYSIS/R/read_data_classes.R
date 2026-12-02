# =============================================================================
# READ DATA SCRIPT
# =============================================================================
# Script Name: read_data.R
# Project: NLRP3 IRI at Bari (Veenit)
# Author: Statistical Programmer
# Date Created: 2025-10-17
# Description: Functions to read and load CSV data files for statistical analysis
# =============================================================================

# =============================================================================
# LIBRARY IMPORTS
# =============================================================================
# Load required libraries
suppressPackageStartupMessages({
  library(readr)      # For efficient CSV reading
  library(here)       # For robust file path handling
  library(janitor)    # For data cleaning utilities
  library(dplyr)      # For data manipulation
  library(tidyr)      # For data tidying
  library(readxl)     # For reading Excel files
  library(R6)         # For object-oriented programming
  library(purrr)      # For functional programming
})



# =============================================================================
# BASE FILE HANDLER CLASS
# =============================================================================

#' Base class for file operations
#' 
#' @description
#' Base R6 class providing core file handling functionality
FileHandler <- R6Class(
  "FileHandler",
  public = list(
    #' @description
    #' Check if files exist in a directory
    #' @param data_dir Character string specifying the data directory path
    #' @param file_names Character vector of file names to check
    #' @return Logical vector indicating which files exist
    check_files_exist = function(data_dir, file_names) {
      file_paths <- file.path(data_dir, file_names)
      file_exists <- file.exists(file_paths)
      
      # Report missing files
      if (any(!file_exists)) {
        missing_files <- file_names[!file_exists]
        warning("Missing data files: ", paste(missing_files, collapse = ", "))
      }
      
      # Report found files
      found_files <- file_names[file_exists]
      if (length(found_files) > 0) {
        message("Found data files: ", paste(found_files, collapse = ", "))
      }
      
      return(file_exists)
    },
    
    #' @description
    #' Create clean variable names from file names
    #' @param file_names Character vector of file names
    #' @return Character vector of cleaned variable names
    create_clean_names = function(file_names) {
      clean_names <- file_names %>%
        tools::file_path_sans_ext() %>%        # Remove .csv extension
        tolower() %>%                          # Convert to lowercase
        gsub("[^a-z0-9]", "_", .) %>%         # Replace non-alphanumeric with underscore
        gsub("_{2,}", "_", .) %>%             # Replace multiple underscores with single
        gsub("^_|_$", "", .)                  # Remove leading/trailing underscores
      
      return(clean_names)
    },
    
    #' @description
    #' Validate that a directory exists
    #' @param dir_path Character string directory path
    #' @return Logical indicating if directory exists
    validate_directory = function(dir_path) {
      if (!dir.exists(dir_path)) {
        stop("Directory does not exist: ", dir_path)
      }
      return(TRUE)
    }
  )
)

# =============================================================================
# File READER CLASS
# =============================================================================

#' XLSX file reader class
#' 
#' @description
#' R6 class for reading and processing XLSX files
XlsxReader <- R6Class(
  "XlsxReader",
  inherit = FileHandler,
  
  public = list(
    
    #' @description
    #' Read a single Xlsx file with error handling and data validation
    #' @param file_path Character string specifying the file path
    #' @param col_types Optional column specification (default: NULL for auto-detection)
    #' @param locale Locale specification for parsing (default: default_locale())
    #' @return tibble containing the data, or NULL if reading fails
    read_single_file = function(file_path, col_types = NULL, locale = default_locale()) {
      
      tryCatch({
        # Check if file exists
        if (!file.exists(file_path)) {
          stop("File does not exist: ", file_path)
        }
        
        # Read the CSV file
        message("Detecting sheets in: ", basename(file_path))
        sheets <- readxl::excel_sheets(file_path)
        message("Found sheets: ", paste(sheets, collapse = ", "))

        data <- list()
        data <- lapply(
          X = sheets,
          FUN = function(sheet_name) {
            message("Reading sheet: ", sheet_name)
            suppressMessages(
              readxl::read_excel(file_path, sheet = sheet_name)
            ) %>% 
              mutate(
                study = sheet_name
              )
          }
        )
        names(data) <- sheets
        return(data)
      }, error = function(e) {
        warning("Failed to read file ", basename(file_path), ": ", e$message)
        return(NULL)
      })
    },
    
    #' @description
    #' Validate loaded data
    #' @param data The loaded data tibble
    #' @param file_path The file path for reporting
    #' @return NULL (called for side effects)
    validate_data = function(data, file_path) {
      if (nrow(data) == 0) {
        warning("File contains no data rows: ", basename(file_path))
      } else {
        message("Successfully loaded ", nrow(data), " rows and ", 
                ncol(data), " columns from ", basename(file_path))
      }
    }
  )
)

# =============================================================================
# DATA BASIS CLASS
# =============================================================================

#' Main data management class
#' 
#' @description
#' R6 class for managing and loading CSV data files for statistical analysis.
#' This is the main class that coordinates data loading operations.
DataBasis <- R6Class(
  "DataBasis",
  inherit = XlsxReader,
  
  public = list(
    #' @field data_dir Character string specifying the data directory path
    data_dir = NULL,
    #' @field expected_files Character vector of expected file names
    expected_files = NULL,
    #' @field data_list Named list containing loaded datasets
    data_list = NULL,
    
    #' @description
    #' Initialize the DataBasis object
    #' @param data_dir Character string specifying data directory (default: "data")
    #' @param expected_files Character vector of expected files (default: predefined list)
    #' @return A new DataBasis object
    initialize = function(data_dir = DEFAULT_DATA_DIR, 
                         expected_files = NULL) {
      self$data_dir <- data_dir
      self$expected_files <- expected_files
      self$data_list <- list()
      
      # Validate directory
      self$validate_directory(self$data_dir)
      
      message("DataBasis initialized with directory: ", self$data_dir)
      message("Expected files: ", paste(self$expected_files, collapse = ", "))
      return(invisible(self))
    },
    
    #' @description
    #' Discover CSV files in the data directory
    #' @param use_expected_files Logical, whether to use predefined expected files
    #' @param file_pattern Regular expression pattern for file selection
    #' @return Character vector of file names to process
    discover_files = function(use_expected_files = !is.null(self$expected_files), file_pattern = "\\.xlsx$") {
      if (use_expected_files) {
        # Use predefined expected files
        xlsx_files <- self$expected_files
        file_exists <- self$check_files_exist(self$data_dir, xlsx_files)
        xlsx_files <- xlsx_files[file_exists]
      } else {
        # Find all XLSX files in directory
        xlsx_files <- list.files(self$data_dir, pattern = file_pattern, full.names = FALSE)
        message("Found XLSX files in directory: ", paste(xlsx_files, collapse = ", "))
      }

      return(xlsx_files)
    },
    
    #' @description
    #' Load all discovered XLSX files
    #' @param use_expected_files Logical, whether to use predefined expected files
    #' @param clean_names Logical, whether to create clean list names
    #' @param file_pattern Regular expression pattern for file selection
    #' @return Self (for method chaining)
    load_data = function(use_expected_files = !is.null(self$expected_files), 
                        clean_names = TRUE,
                        file_pattern = "\\.xlsx$") {

      # Discover files to read
      xlsx_files <- self$discover_files(use_expected_files, file_pattern)

      # Check if any files were found
      if (length(xlsx_files) == 0) {
        warning("No XLSX files found in directory: ", self$data_dir)
        return(invisible(self))
      }
      
      # Reset data list
      self$data_list <- list()
      
      # Read each xlsx file
      for (file_name in xlsx_files) {
        file_path <- file.path(self$data_dir, file_name)
        data <- self$read_single_file(file_path)
        
        # Add to list if successfully read
        if (!is.null(data)) {
          list_name <- self$create_dataset_name(file_name, clean_names)
          self$data_list[[list_name]] <- data
        }
      }
      return(invisible(self))
    },
    
    #' @description
    #' Create dataset name from file name
    #' @param file_name Character string file name
    #' @param clean_names Logical, whether to create clean names
    #' @return Character string dataset name
    create_dataset_name = function(file_name, clean_names = TRUE) {
      if (clean_names) {
        return(self$create_clean_names(file_name))
      } else {
        return(tools::file_path_sans_ext(file_name))
      }
    }
  )
)


# =============================================================================
# USAGE EXAMPLES AND DOCUMENTATION
# =============================================================================

if (FALSE) {
  data_basis <- DataBasis$new(data_dir = here::here("data"))
  data_basis$load_data()
  data_basis$data_list

  file_path <- here::here("data", "data_non_lung.xlsx")
  reader <- XlsxReader$new()
  data <- reader$read_single_file(file_path)
  reader$validate_data(data[[5]], file_path)
  data
}

#' @examples
#' # Object-oriented approach (recommended)
#' 
#' # Create a DataBasis instance
#' data_basis <- DataBasis$new(data_dir = "data")
#' 
#' # Load all expected CSV files
#' data_basis$load_data()
#' 
#' # Get all data as a list
#' all_data <- data_basis$get_data()
#' 
#' # Get a specific dataset
#' histology <- data_basis$get_dataset("histology")
#' 
#' # Check available datasets
#' dataset_names <- data_basis$get_dataset_names()
#' 
#' # Generate summary statistics
#' summary_generator <- DataSummary$new()
#' summary_info <- summary_generator$generate_summary(all_data)
#' 
#' # Print formatted summary
#' summary_generator$print_summary(all_data)
#' 
#' # Legacy approach (for backward compatibility)
#' # data_list <- read_all_csv_files()
#' # summary_info <- get_data_summary(data_list)

# =============================================================================
# END OF SCRIPT
# =============================================================================

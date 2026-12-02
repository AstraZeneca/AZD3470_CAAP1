DataProcessor <- R6::R6Class(
  "DataProcessor",
  inherit = DataBasis,
  public = list(
    data = NULL,

    #' @description
    #' Initialize DataProcessor class
    #' 
    #' @param data_dir Directory containing the data files
    initialize = function(data_dir) {
      super$initialize(data_dir = data_dir)
      self$load_data()
      self$extract_metadata()
      self$concatenate()
      self$include_meta_data()
      self$final_data()
      return(invisible(NULL))
    },
    
    #' @description
    #' Extract metadata from dataset
    #' @param data Dataset list to extract metadata from
    #' @return An attribute containing metadata information
    extract_metadata = function() {
      # Implement metadata extraction logic here
      message("Extracting metadata...")
      self$data_list <- lapply(
        X = self$data_list,
        FUN = function(data) {
          if (any(grepl("\\.\\.\\.\\d+",names(data[[1]])))) {
            meta_data <- data[[1]] %>%
              clean_names()
            meta_data <- meta_data[,colSums(!is.na(meta_data)) > 0]
            meta <- list(
              meta_data[,c(1,2)],
              meta_data[,3:6],
              meta_data[,7:10]
            )
            meta <- lapply(
              X = meta, 
              FUN = function(x) {
                names(x) <- x[1,]
                out <- x %>% 
                  clean_names() %>%
                  slice(-1) %>%
                  mutate(
                    model = factor(model)
                  ) %>%
                  filter(
                    !is.na(model)
                  )
                return(out)
              }
            )
            meta_data <- meta[[1]] %>% 
              right_join(
                x = ., 
                y = meta[[2]],
                by = "model") %>% 
              right_join(
                x = .,
                y = meta[[3]],
                by = "model"
              ) %>%
              mutate(
                pdx = model
              )
          } else {
            meta_data <- data[[1]] %>%
              clean_names() %>%
              rename(pdx = model)
          }
          attr(data, "meta_data") <- meta_data
          data[[1]] <- NULL
          return(data)
        }
      )
      return(invisible(NULL))
    },

    #' @description
    #' Transform an individual dataset to long format
    long_format_lung = function(data) {
      # Implement data cleaning logic here
      data <- data %>%
        mutate(
          PDX = as.character(study),
          Days = as.numeric(Days)
        ) %>%
        rename(Day = Days) %>%
        select(-study)
      for (k in 2:length(names(data))) {
        if (substring(names(data)[k], 1, 3) != "...") {
          NULL
        } else {
          names(data)[k] <- names(data)[k - 1]
        }
      }
      data <- data %>%
        suppressMessages(tibble(.name_repair = "unique")) %>%
        clean_names() %>%
        pivot_longer(
          cols = contains("vehicle") | contains("internal_cpd_name"),
          names_pattern = "(vehicle|internal_cpd_name_100mpk_bid)_*(\\d*)",
          names_to = c("treatment", "animal")
        ) %>%
        mutate(
          animal = ifelse(animal == "", "1", animal),
          treatment = case_when(
            grepl("^vehicle", treatment) ~ "Vehicle",
            grepl("^internal_cpd_name", treatment) ~ "AZD3470",
            TRUE ~ treatment
          ),
          animal = paste(pdx, treatment, animal, sep = "_"),
          value = as.numeric(value)
        )
      return(invisible(data))
    },

    long_format_non_lung = function(data) {
      for (k in 2:length(names(data))) {
        if (substring(names(data)[k], 1, 3) != "...") {
          NULL
        } else {
          names(data)[k] <- names(data)[k - 1]
        }
      }
      names(data) <- sapply(
        X = 1:length(names(data)),
        FUN = function(i) {
          out <- paste(names(data)[i], as.character(data[1,i]), sep = "_")
          return(out)
        }
      )
      data <- data %>%
        clean_names() %>%
        mutate_if(is.logical, as.character) %>%
        slice(-c(1,2)) %>%
        pivot_longer(
          cols = !ends_with("day") & !starts_with("study"),
          names_pattern = "^(.*)_group_(na|mouse_\\d*)$",
          names_to = c("treatment", "animal")
        ) %>% 
        mutate(
          value = as.numeric(value),
          animal = paste(treatment, animal, sep = "_"),
          treatment = case_when(
            grepl("^vehicle", treatment) ~ "Vehicle",
            grepl("^az", treatment) ~ "AZD3470",
            TRUE ~ treatment
          )
        ) %>%
        filter(
          !is.na(value)
        ) 
      index <- which(grepl("^study_", names(data)))
      names(data)[index] <- c("pdx")
      index <- which(grepl("_day$", names(data)))
      names(data)[index] <- c("day")
      data <- data[,-1] %>%
        mutate(
          animal = paste(pdx, animal, sep = "_")
        ) 
      return(invisible(data))
    },

    concatenate = function() {
      non_lung_long <- lapply(
        X = self$data_list[[1]],
        FUN = function(data) {
          out <- self$long_format_non_lung(data)
          return(invisible(out))
        }
      ) %>% bind_rows()
      attr(non_lung_long, "meta_data") <- attr(self$data_list[[1]], "meta_data")
      lung_long <- lapply(
        X = self$data_list[[2]],
        FUN = function(data) {
          out <- self$long_format_lung(data)
          return(invisible(out))
        }
      ) %>% bind_rows()
      attr(lung_long, "meta_data") <- attr(self$data_list[[2]], "meta_data")
      self$data_list <- list(
        non_lung = non_lung_long,
        lung = lung_long
      )
      return(invisible(NULL))
    },
    include_meta_data = function() {
      if (any(!names(self$data_list) == c("non_lung", "lung"))) {
        stop("Data list has not been properly processed.")
      }
      self$data_list$non_lung <- self$data_list$non_lung %>%
        left_join(
          x = .,
          y = attr(self$data_list$non_lung, "meta_data"),
          by = "pdx"
        )
      names(self$data_list$non_lung)[grepl("duration_of_dosing", names(self$data_list$non_lung))] <- "duration_of_dosing"
      self$data_list$non_lung <- self$data_list$non_lung %>%
        select(
          "day", 
          "pdx", 
          "treatment",
          "animal",
          "value",
          "pdx",
          "duration_of_dosing",
          "cancer_type",
          "mtap",
          "caap1",
          "histology"
        )
      self$data_list$lung <- self$data_list$lung %>%
        left_join(
          x = .,
          y = attr(self$data_list$lung, "meta_data"),
          by = "pdx"
        ) %>%
        rename(
          cancer_type = disease,
          caap1 = caap1_status,
          mtap = mtap_status,
          duration_of_dosing = end_of_treatment
        ) %>%
        filter(grepl("^NSCL", disease_type)) %>%
        select(
          "day", 
          "pdx", 
          "treatment",
          "animal",
          "value",
          "pdx",
          "duration_of_dosing",
          "cancer_type",
          "mtap",
          "caap1",
          "histology"
        )
      return(invisible(NULL))
    },
    final_data = function() {
      self$data <- rbind(
        self$data_list$lung,
        self$data_list$non_lung
      ) %>%
        filter(
          !(pdx %in% c("LU16057")),
          mtap == "NULL"
        ) %>% 
        mutate(
          histology = factor(
            x = histology,
            levels = c("n/a", "N/A", "unknown", "ADC", "EAC", "ESCC", "SCC"),
            labels = c("other", "other", "other", "adeno", "adeno", "squamous", "squamous")
          ),
          value = as.numeric(value),
          day = as.numeric(day),
          treatment = as.factor(treatment),
          caap1 = as.factor(caap1),
          mtap = as.factor(mtap),
          pdx = as.factor(pdx),
          animal = as.factor(animal),
          duration_of_dosing = as.numeric(duration_of_dosing) 
        ) %>%
        filter(!is.na(value))
      types <- c(
        "Bladder",
        "Esophageal",
        "Gastric",
        "Head",
        "Lung",
        "Pancreatic"
      )
      for (type in types) {
        self$data$cancer_type <- ifelse(
          grepl(type, self$data$cancer_type), 
          type, 
          self$data$cancer_type
        )
      }
      self$data$cancer_type <- as.factor(self$data$cancer_type)  
      self$data_list <- NULL
      gc()
      return(invisible(NULL))
    }
  )
)


if(FALSE) {
  test <- DataProcessor$new(data_dir = here::here("data")) 
  test$data
}

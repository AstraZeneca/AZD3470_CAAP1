# use this script to generate "spline_brms_all.rds" and "spline_brms_lung_only.rds"

set.seed(1234)

library(readxl)
library(janitor)
library(tidyverse)
library(lme4)
library(brms)
library(cmdstanr)
library(mgcv)
library(gamm4)

cmdstanr::cmdstan_version()
cmdstanr::cmdstan_path()

my_round <- function(x) {
  x_sc <- format(x, scientific = TRUE)
  x_char <- as.character(x_sc)
  n = stringr::str_extract(x_char, "e[+,-](\\d*)", group = 1) %>% as.numeric()
  out <- round(x, 2)
  return(out)
}

change_per_day <- function(growth_rate) {
  out <- 100 * (exp(growth_rate) - 1)
  return(out)
}

source(here::here("code", "read_data_classes.R"))
source(here::here("code", "data_processing_classes.R"))

data_generator <- DataProcessor$new(data_dir = here::here("data"))

data_generator$data <- data_generator$data %>%
  mutate(
    cens = ifelse(
      value < min(data_generator$data$value[data_generator$data$value > 0]),
      -1,
      0
    ),
    value = ifelse(
      value < min(data_generator$data$value[data_generator$data$value > 0]), 
      min(data_generator$data$value[data_generator$data$value > 0]),
      value
    )
  )

gr_experimental <- brm(
  formula = bf(
    value | cens(cens) ~ treatment + caap1 + cancer_type + treatment:cancer_type + treatment:caap1 + 
                          s(day, by = interaction(treatment, cancer_type, caap1), k = 15) +  
                          (1 + day | pdx / animal)
  ),
  family = "gamma",
  data = data_generator$data %>%
    filter(
      day < 40
    ),
  backend = "cmdstanr",
  chains = 16,
  iter = 3000,
  cores = 16
)
saveRDS(gr_experimental, file = here::here("R_objects", "spline_brms_all.rds"))


gr_experimental <- brm(
  formula = bf(
    value | cens(cens) ~ treatment + histology + treatment:caap1 + treatment:histology +
    s(day, by = interaction(treatment, histology, caap1), k = 15) +
    (1 + day | pdx/animal) 
  ),
  family = "gamma",
  data = data_generator$data %>%
    filter(
      day < 40,
      cancer_type %in% c("Lung")
    ),
  backend = "cmdstanr",
  chains = 16,
  iter = 3000,
  cores = 16
)
saveRDS(gr_experimental, file = here::here("R_objects", "spline_brms_lung_only.rds"))

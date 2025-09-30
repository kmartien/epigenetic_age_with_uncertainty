library(dplyr)
library(tidyverse)
library(e1071)
#source('R/misc_funcs.R')
load("data/age_and_methylation_data.rdata")
#load("data/model.params.rda")

FKWAC_res <- left_join(
  readRDS("/Users/Shared/KKMDocuments/Documents/Github.Repos/Pcra/FKW_epigenetic_age/R/svm/svm_best_minCR4_glmnet_cr4_none_none.rds"),
  age.df |>  
    filter(swfsc.id %in% ids.to.keep),
  by = 'swfsc.id'
)


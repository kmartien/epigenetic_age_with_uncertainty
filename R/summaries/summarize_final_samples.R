library(dplyr)
library(tidyverse)
#source('R/misc_funcs.R')
#source('R/tuning_funcs.R')
load("data/age_and_methylation_data.rdata")

age.df <- age.df |>  
  filter(swfsc.id %in% ids.to.keep)

samp_summary <- bind_rows(
  age.df |> group_by(age.confidence) |> 
    summarise(n = n(),
              under.10 = sum(age.best < 10),
              under.25 = sum(age.best >9 & age.best < 25),
              over.25 = sum(age.best >= 25),
              median.age = median(age.best),
              min.age = min(age.best),
              max.age = max(age.best)),
  age.df |> 
    summarise(n = n(),
              under.10 = sum(age.best < 10),
              under.25 = sum(age.best >9 & age.best < 25),
              over.25 = sum(age.best >= 25),
              median.age = median(age.best),
              min.age = min(age.best),
              max.age = max(age.best)),
)
write.csv(samp_summary, file = 'results_raw/Table.1_sample_summary.csv')

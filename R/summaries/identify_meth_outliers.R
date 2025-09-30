library(dplyr)
library(tidyverse)
library(ggplot2)
source('R/misc_funcs.R')
load("data/age_and_methylation_data.rdata")
load("data/model.params.rda")

best.res <- readRDS('results/all_models_predictions.rds') |> 
  filter(model == 21 & method == 'svm')

params <- model.params[21,]
sites <- selectCpGsites(params$site.select.regr.meth, params$site.select.cr, params$weight, params$age.transform)

df <- right_join(
  select(age.df, c(swfsc.id, age.confidence)),
  rownames_to_column(
    select(logit.meth, all_of(sites))
    , var = 'swfsc.id') |> 
    filter(swfsc.id %in% ids.to.keep),
  by = 'swfsc.id'
) |> 
  filter(age.confidence > 3)

rank_transform_df <- function(df) {
  # Identify the non-numeric columns
  id_col <- names(df)[1]  # Assuming first column is swfsc.id
  numeric_cols <- names(df)[sapply(df, is.numeric)]
  
  # Create a new dataframe with the ID column
  ranked_df <- df %>% 
    select(all_of(id_col))
  
  # For each numeric column, add a column with ranks
  for (col in numeric_cols) {
    ranked_df[[col]] <- rank(df[[col]], ties.method = "average")
  }
  df_long <- ranked_df %>%
    pivot_longer(cols = -swfsc.id, 
                 names_to = "site", 
                 values_to = "rank")
  return(df_long)
}

meth.rank <- rank_transform_df(df) 
mean.meth.rank <- meth.rank |> 
  mutate(normalized = abs(rank - 44)) |> 
  group_by(swfsc.id) |> 
  summarise(mean.abs.rank = mean(normalized)) |> 
  left_join(best.res, by = 'swfsc.id')

HIPc164.rank <- 
  pivot_wider(meth.rank, id_cols = swfsc.id, names_from = site, values_from = rank) |> 
  filter(swfsc.id %in% c('z0033908', 'z0198474'))

ggplot(mean.meth.rank) +
  geom_point(aes(x = mean.abs.rank, y = dev))

# Get the values for z0033908
z0033908_values <- df %>% 
  filter(swfsc.id == "z0033908") %>%
  select(-swfsc.id)

# Reshape the data to long format for easier plotting
df_long <- df %>%
  pivot_longer(cols = -swfsc.id, 
               names_to = "site", 
               values_to = "value")

plot.list <- lapply(sites, function(s){
  filter(df_long, site == s) |> 
  ggplot(aes(x = value)) +
  geom_histogram(fill = "steelblue", alpha = 0.7, bins = 15) +
  geom_vline(data = select(z0033908_values, s) %>%
               pivot_longer(cols = everything(),
                            names_to = "site",
                            values_to = "reference_value"),
             aes(xintercept = reference_value),
             color = "red", linewidth = 1, linetype = "dashed") +
#  facet_wrap(~ column, scales = "free") +
  labs(title = s,
       x = "Value",
       y = "Count") +
  theme_minimal()
})

pdf('results_raw/methylation_histograms.pdf', width = 10, height = 7)
for (i in 1:length(plot.list)){
  print(plot.list[[i]])
}
dev.off()


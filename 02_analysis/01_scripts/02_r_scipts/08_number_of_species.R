## ---------------------------
##
## Script name: number_of_species.R
##
## Purpose of script: To investigate the number of species studied per article.
##
## Author: Izabel Eriksson Reuterborg
##
## Date Created: 2026-04-17
##
## Copyright (c) Izabel Eriksson Reuterborg, 2026
## Email: erikssonizabel@gmail.com
##
## ---------------------------
##
## Notes:
##   
##
## ---------------------------

options(scipen = 6, digits = 4) # I prefer to view outputs in non-scientific notation

## ---------------------------

## libaries and packages: 

require(tidyverse)
require(ggplot2)

## ---------------------------

article_data <- read.csv("01_data/02_clean/03_article_data/combined_data.csv") |> 
  mutate(nr_species = as.integer(nr_species))

ggplot(data = article_data, aes(x = nr_species)) +
  geom_histogram(fill = "palevioletred") +
  xlab("Number of Species Studied") + ylab("Number of articles") +
  theme_minimal()

table(article_data$nr_species)

length(which(article_data$nr_species > 20))

mean(article_data$nr_species, na.rm = T)

length(which(article_data$nr_species < 2))/length(which(!is.na(article_data$nr_species)))






## ---------------------------
##
## Script name: number_of_species.R
##
## Purpose of script: To investigate the number of species studied per article.
##
## Notes:
##   
##
## ---------------------------

options(scipen = 6, digits = 4) # non-scientific notation

## ---------------------------

## libaries and packages: 

require(tidyverse)
require(ggplot2)

## ---------------------------

article_data <- read.csv("01_data/02_clean/03_article_data/articles.csv") |>
  mutate(species_recorded = !is.na(nr_species),
         nr_species = as.integer(nr_species))

ggplot(data = article_data, aes(x = nr_species)) +
  geom_histogram(fill = "palevioletred") +
  xlab("Number of Species Studied") + ylab("Number of articles") +
  theme_minimal()

table(article_data$nr_species)

length(which(article_data$nr_species > 20))

mean(article_data$nr_species, na.rm = T)

# Articles giving only a species group (e.g. "More than 1 (waterfowl)") become NA above.
# They studied more than one species, so they stay in the denominator.
sum(article_data$species_recorded & is.na(article_data$nr_species))
sum(article_data$species_recorded)

length(which(article_data$nr_species < 2))/sum(article_data$species_recorded)








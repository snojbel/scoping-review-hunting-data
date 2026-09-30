## ---------------------------
##
## Script name: domain_analysis.R
##
## Purpose of script:
##
## Author: Izabel Eriksson Reuterborg and Doortje Theunissen
##
## Date Created: 2026-01-27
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
require(packcircles)
require(ggplot2)
require(viridis)

## ---------------------------

article_data <- read_csv("01_data/02_clean/01_article_data/combined_data.csv")

article_data <- separate_longer_delim(article_data, cols = domain, delim = ", ")
unique(article_data$domain)

article_data <- article_data |>
  mutate(domain = case_match(domain,
                             "Population Dynamics" ~ "Population dynamics",
                             "Effects if harvest" ~ "Effects of harvest",
                             "Effects of Harvest" ~ "Effects of harvest",
                             "Infectious diseases" ~ "Infectious disease",
                             "Environmental toxins" ~ "Environmental studies",
                             "Environmental Studies" ~ "Environmental studies",
                             "Species Distribution" ~ "Species distribution",
                             "Harvest distribution" ~ "Effects of harvest",
                             .default = domain
  ))



data <- data.frame(domain = unique(article_data$domain))

data$value <- sapply(unique(data$domain), function(i){
  sum(article_data$domain == i)
})

data$hunt_topic <- c(0, 0, 0, 0, 1, NA, 0, 1, 1, 1, 1, 0)
hunt_papers <- sum(data$value[data$hunt_topic=="1"], na.rm = T)
non_hunt_papers <- sum(data$value[data$hunt_topic=="0"], na.rm = T)

non_hunt_papers/(hunt_papers+non_hunt_papers)

hunt_papers/(hunt_papers+non_hunt_papers)


packing <- circleProgressiveLayout(data$value, sizetype = "area")
packing$radius <- 0.90*packing$radius
data <- cbind(data, packing)
dat.circles <- circleLayoutVertices(packing, npoints = 50)

data$domain_name <- gsub(pattern = " ", replacement = " \n ", x = data$domain, perl = T)
data$text_size <- data$value/10
 
pdf("02_analysis/02_figures/domain_prevalence.pdf")

ggplot() +
  geom_polygon(data = dat.circles, aes(x, y, group = id, fill = id), colour = "black", alpha = 0.6) +
  scale_fill_viridis() +
  geom_text(data = data, aes(x, y, size = text_size, label = domain_name), color="black") +
  scale_size(range = c(2,6))+
  theme_void() + 
  theme(legend.position="none")+ 
  coord_equal()

dev.off()






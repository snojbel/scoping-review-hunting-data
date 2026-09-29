## ---------------------------
##
## Script name: spatial_analysis_heatmap.R
##
## Purpose of script: Create heat maps of the spatial data in the dataset. One for the 
## number of articles scaled by the population size and another for the length of the data
## sets. 
##
## Author: Izabel Eriksson Reuterborg
##
## Date Created: 2026-01-26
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
require(ggthemes)
require(sf)               # Spatial data processing
require(rnaturalearth)    # Map data
require(readxl)
require(ggpattern)
require(extrafont)

# remotes::install_github("ropensci/rnaturalearthhires")  # Not available through CRAN
require(rnaturalearthhires)

## ---------------------------

# World data set up

#state_data <- ne_states(returnclass = "sf") |> 
#  filter(admin == "Canada" | admin == "United States of America" 
#         | admin == "Russia" | admin == "Australia" | admin == "New Zealand")

world_data <- ne_countries(returnclass = "sf") |> 
  filter(continent != "Antarctica")

world_data$region <- world_data$admin
#state_data$region <- state_data$name

#world_data <- world_data[,colnames(world_data) %in% colnames(state_data)]
#state_data <- state_data[,colnames(state_data) %in% colnames(world_data)]

#hybrid_data <- rbind(world_data, state_data) |> 
#  select(geometry, region)

hybrid_data <- st_transform(world_data, "ESRI:54009" )  # For an equal area projection (Mollweide)
#hybrid_data$region[147] <- "Georgia Country" # Duplicate name


# Article data

article_data <- read_csv("01_data/02_clean/03_article_data/combined_data_territory_corrected_and_separated.csv") 
article_data <- article_data |> 
  mutate(id = 1:nrow(article_data))  # Remember one article will have several entries here, but it does not matter for the sake of this analysis

hybrid_data <- hybrid_data |> 
  select(region, pop_est, geometry)




# Creating map for number of articles --------------------------------------------------------------

hybrid_data$articles <- sapply(unique(hybrid_data$region), function(i) {
  length(unique(article_data$id[article_data$location_territory == i]))
})

hybrid_data$articles_stan <- log(hybrid_data$articles/hybrid_data$pop_est, 10) 


hybrid_data <- hybrid_data |> 
  mutate(data_presence = ifelse(articles_stan == -Inf, "No", "Yes"))

hybrid_data$articles_stan <- hybrid_data$articles/hybrid_data$pop_est



pdf("02_analysis/03_figures/heat_map_number_of_articles.pdf", width=10, height=4)

hybrid_data |> 
  ggplot(aes(fill = articles_stan)) +
  scale_fill_viridis_c(name = "Per capita number \nof articles",
                       option = "mako",
                       trans = "log10",
                       direction = -1,
                       breaks = c(1e-05, 1e-07, 1e-09),
                       labels = c("1e-05", "1e-07", "1e-09"),
                       na.value = "white") +
  scale_pattern_manual(guide = "none",
                       values = c(Yes = "none", No = "stripe"))+
  geom_sf_pattern(aes(pattern = data_presence)) +
  theme_map() +
  #ggtitle("Per capita number of articles")+
  theme(legend.position = "right",   #"none" to remove it
        #legend.title = element_text(face = "bold")#,
        #legend.position = "top"
        text = element_text(family = "serif")
        )

dev.off()
 
geom_sf_pattern(data = na_map, pattern = "stripe") +

# Creating map for length of data sets -----------------------------------------

article_data_period <- read.csv("01_data/02_clean/03_article_data/combined_data_length_long.csv")

hybrid_data$mean_period <- sapply(unique(hybrid_data$region), function(i) {
  mean(article_data_period$data_length[article_data_period$location_territory == i])
})

pdf("02_analysis/03_figures/heat_map_length_of_time_series.pdf")

hybrid_data |> 
  ggplot(aes(fill = mean_period)) +
  geom_sf() +#color = "grey30"
  scale_fill_viridis_c(name = "Mean Data Period",
                       direction = -1, 
                       option = "mako") +
  theme_map() +
  theme(legend.title = element_text(face = "bold"),
        legend.position = "right")

dev.off()


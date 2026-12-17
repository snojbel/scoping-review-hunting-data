## ---------------------------
##
## Script name: spatial_analysis_heatmap
##
## Purpose of script: Create a heat map of the number of articles per territory.
## Territories without articles are striped.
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

world_data <- ne_countries(returnclass = "sf") |> 
  filter(continent != "Antarctica")

world_data$region <- world_data$admin


hybrid_data <- st_transform(world_data, "ESRI:54009" )  # For an equal area projection (Mollweide)


# Article data

article_data <- read_csv("01_data/02_clean/03_article_data/article_territory.csv") |>
  rename(location_territory = territory)  # One row per article-territory pair
article_data <- article_data |>
  mutate(id = 1:nrow(article_data))  # Remember one article will have several entries here, but it does not matter for the sake of this analysis

hybrid_data <- hybrid_data |> 
  select(region, pop_est, geometry)




# Creating map for number of articles --------------------------------------------------------------

hybrid_data$articles <- sapply(unique(hybrid_data$region), function(i) {
  length(unique(article_data$id[article_data$location_territory == i]))
})

hybrid_data$articles_stan <- hybrid_data$articles/hybrid_data$pop_est


hybrid_data <- hybrid_data |> 
  mutate(data_presence = ifelse(articles_stan == -Inf, "No", "Yes"))

hybrid_data$articles_stan <- hybrid_data$articles/hybrid_data$pop_est



pdf("02_analysis/03_figures/descriptive_analysis/heat_map_number_of_articles.pdf", width=10, height=4)

hybrid_data |>
  ggplot(aes(fill = articles_stan)) +
  scale_fill_viridis_c(name = "Number \nof articles",
                       option = "mako",
                       trans = "log10",
                       direction = -1,
                       breaks = c(1, 10, 50, 100),
                       labels = c("1", "10", "50", "100"),
                       na.value = "white") +
  scale_pattern_manual(guide = "none",
                       values = c(Yes = "none", No = "stripe"))+
  geom_sf_pattern(aes(pattern = data_presence),
                  pattern_spacing = 0.008, pattern_density = 0.3,  # Fine stripes so small territories are hatched too
                  pattern_fill = "grey50", pattern_colour = NA,
                  pattern_angle = 45) +
  theme_map() +
  #ggtitle("Per capita number of articles")+
  theme(legend.position = "right",   #"none" to remove it
        #legend.title = element_text(face = "bold")#,
        #legend.position = "top"
        text = element_text(family = "serif")
  )

dev.off()





p <- hybrid_data |>
  ggplot(aes(fill = articles)) +
  scale_fill_gradientn(name = "Number \nof articles",
                       colours = c("#92D09A", "#252F2E"),
                       trans = "log10",
                       breaks = c(1, 10, 50, 100),
                       labels = c("1", "10", "50", "100"),
                       na.value = "white") +
  scale_pattern_manual(guide = "none",
                       values = c(Yes = "none", No = "stripe"))+
  geom_sf_pattern(aes(pattern = data_presence),
                  pattern_spacing = 0.008, pattern_density = 0.3,  # Fine stripes so small territories are hatched too
                  pattern_fill = "grey50", pattern_colour = NA,
                  pattern_angle = 45) +
  theme_map() +
  theme(legend.position = c(.1, .1),   #"none" to remove it
        legend.background = element_rect(fill='transparent', color=NA),
        legend.key.size = unit(2, 'cm'), #change legend key size
        legend.key.height = unit(2, 'cm'), #change legend key height
        legend.key.width = unit(2, 'cm'), #change legend key width
        text = element_text(family = "serif", size = 28),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA)
        )

p

ggsave("99_misc/heat_map_number_of_articles.png", p, bg='transparent',
       unit = "cm", width = 80, height = 30)


p <- hybrid_data |>
  ggplot(aes(fill = articles_stan)) +
  scale_fill_gradientn(name = "Number \nof articles per capita",
                       colours = c("#92D09A", "#252F2E"),
                       trans = "log10",
                       breaks = c(1e-09, 1e-07, 1e-06, 1e-05),
                       labels = c("1e-09", "1e-07", "1e-06", "1e-05"),
                       na.value = "white") +
  scale_pattern_manual(guide = "none",
                       values = c(Yes = "none", No = "stripe"))+
  geom_sf_pattern(aes(pattern = data_presence),
                  pattern_spacing = 0.008, pattern_density = 0.3,  # Fine stripes so small territories are hatched too
                  pattern_fill = "grey50", pattern_colour = NA,
                  pattern_angle = 45) +
  theme_map() +
  theme(legend.position = c(.1, .1),   #"none" to remove it
        legend.background = element_rect(fill='transparent', color=NA),
        legend.key.size = unit(2, 'cm'), #change legend key size
        legend.key.height = unit(2, 'cm'), #change legend key height
        legend.key.width = unit(2, 'cm'), #change legend key width
        text = element_text(family = "serif", size = 28),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA)
  )

p

ggsave("99_misc/heat_map_number_of_articles_per_capita.png", p, bg='transparent',
       unit = "cm", width = 80, height = 30)



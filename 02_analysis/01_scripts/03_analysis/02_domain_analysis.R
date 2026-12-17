## ---------------------------
##
## Script name: domain_analysis
##
## Purpose of script: Count the articles per domain (main purpose or topic),
## calculate the share of domains directly related to hunting management, and
## plot the counts as a bar chart.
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
require(extrafont)

## ---------------------------

article_data <- read_csv("01_data/02_clean/03_article_data/articles.csv")

article_data <- separate_longer_delim(article_data, cols = domain, delim = ", ")
unique(article_data$domain)

# Domains directly related to hunting management
hunting_domains <- c("Effects of harvest", "Effects on harvest",
                     "Estimate harvest", "Harvest composition",
                     "Validity of hunting data")
other_domains   <- c("Environmental studies", "Infectious disease",
                     "Population dynamics", "Population parameters",
                     "Social studies", "Species distribution")



data <- data.frame(domain = unique(article_data$domain))

data$value <- sapply(unique(data$domain), function(i){
  sum(article_data$domain == i)
})

data$hunt_topic <- case_when(data$domain %in% hunting_domains ~ 1,
                             data$domain %in% other_domains ~ 0,
                             .default = NA)  # "Other"
hunt_papers <- sum(data$value[data$hunt_topic=="1"], na.rm = T)
non_hunt_papers <- sum(data$value[data$hunt_topic=="0"], na.rm = T)
total <- sum(data$value)

non_hunt_papers/total

hunt_papers/total



# bar plot ----------------------------------------------------------------

# Palette
text_color  <- "#1F1F1F"
hunting_col <- "#B0D7C3"
other_col   <- "#1F3E2E"
gray        <- "#D9D9D9"

domain_counts <- article_data |>
  count(domain, sort = TRUE) |>
  mutate(
    side = case_when(
      domain %in% hunting_domains ~ "hunting",
      domain %in% other_domains   ~ "other",
      TRUE                         ~ "neutral"
    ),
    domain = fct_reorder(domain, n, .desc = TRUE)
  )

p <- ggplot(domain_counts, aes(x = domain, y = n, fill = side)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n),
            vjust = -0.5, size = 4,
            family = "Georgia", color = text_color) +
  scale_fill_manual(values = c(hunting = hunting_col, other = other_col, neutral = gray),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = "Calibri", base_size = 13) +
  theme(
    panel.grid       = element_blank(),
    axis.text.x      = element_text(color = text_color, size = 12,
                                    angle = 45, hjust = 1,
                                    family = "serif"),
    axis.text.y      = element_blank(),
    axis.ticks       = element_blank(),
    plot.margin      = margin(10, 20, 30, 40)
  )

p

ggsave("02_analysis/03_figures/descriptive_analysis/domains_bar.png", plot = p,
       width = 23, height = 13, units = "cm", dpi = 300)
ggsave("02_analysis/03_figures/descriptive_analysis/domains_bar.pdf", plot = p,
       width = 23, height = 13, units = "cm", device = cairo_pdf)






# bar plot for poster -------------------------------------------------------------

# Palette
text_color  <- "#1F1F1F"
hunting_col <- "#7E9CD1"
other_col   <- "#314B4D"
gray        <- "#5B6A6D"

domain_counts <- article_data |>
  count(domain, sort = TRUE) |>
  mutate(
    side = case_when(
      domain %in% hunting_domains ~ "hunting",
      domain %in% other_domains   ~ "other",
      TRUE                         ~ "neutral"
    ),
    domain = fct_reorder(domain, n, .desc = TRUE)
  )

p <- ggplot(domain_counts, aes(x = domain, y = n, fill = side)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n),
            vjust = -0.5, size = 4,
            family = "Georgia", color = text_color) +
  scale_fill_manual(values = c(hunting = hunting_col, other = other_col, neutral = gray),
                    guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_family = "Calibri", base_size = 13) +
  theme(
    panel.grid       = element_blank(),
    panel.background = element_rect(fill='transparent'), #transparent panel bg
    plot.background = element_rect(fill='transparent', color=NA),
    axis.text.x      = element_text(color = text_color, size = 20,
                                    angle = 45, hjust = 1,
                                    family = "serif"),
    axis.text.y      = element_blank(),
    axis.ticks       = element_blank(),
    plot.margin      = margin(10, 20, 30, 53)
  )

p

ggsave("99_misc/domains_bar.png", plot = p,
       width = 38, height = 21, units = "cm", dpi = 300)



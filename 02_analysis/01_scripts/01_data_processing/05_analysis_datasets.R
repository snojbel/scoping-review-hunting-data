## ---------------------------
##
## Script name: analysis_datasets
##
## Purpose of script:
##   Combine the cleaned article data with the territory information into the
##   three datasets that the analysis scripts read, one per level:
##   - articles.csv: one row per article
##   - article_territory.csv: one row per article and territory
##   - territories.csv: one row per territory, including territories without
##     articles
##
## Notes:
##   Inputs: clean_article_data.csv (02_data_cleanup.R), territory_covariates.csv
##   and territory_year_covariates.csv (03_auxiliary_data.R) and
##   wildlife_papers_per_territory.csv (04_wildlife_papers_scopus.R).
##
##   GDP and income group are matched to the publication year. When a
##   territory has no value for that year, the closest earlier year is used,
##   and for years before a territory's first value (GDP starts in 1990,
##   income groups in 1987) its first value. gdp_year and income_year show
##   which year was used.
##
##   Article averages (avg_gdp, avg_bio) are only calculated when all of an
##   article's territories have a value, so that `countries` lists exactly the
##   territories in the average.
##
## ---------------------------


# setup -------------------------------------------------------------------

options(scipen = 6, digits = 4) # non-scientific notation

library(tidyverse)

article_dir <- "01_data/02_clean/03_article_data"
aux_dir <- "01_data/02_clean/04_auxiliary_data"

articles <- read_csv(file.path(article_dir, "clean_article_data.csv"), show_col_types = FALSE) |>
  mutate(article_id = row_number(), .before = 1)

territory_covariates <- read_csv(file.path(aux_dir, "territory_covariates.csv"), show_col_types = FALSE)
territory_year_covariates <- read_csv(file.path(aux_dir, "territory_year_covariates.csv"), show_col_types = FALSE)
wildlife_papers <- read_csv(file.path(aux_dir, "wildlife_papers_per_territory.csv"), show_col_types = FALSE)

income_levels <- c("Low income", "Lower middle income", "Upper middle income", "High income")



# scope and complexity ----------------------------------------------------

articles <- articles |>
  mutate(scope = (data_collection == "Y") + (bag_estimation == "Y") + (bag_usage == "Y"),
         complexity = rowSums(across(c(bayesian_est, element_space, element_time, element_population,
                                       regression, model_selection, model_missing_data, model_validation),
                                     \(x) x == "Y"),
                              na.rm = TRUE))



# GDP and income group per territory and year -----------------------------

# all years from the first to the last publication year, with the closest
# earlier value filled in (and the first value for earlier years)
covariates_by_year <- territory_year_covariates |>
  mutate(gdp_year = if_else(is.na(gdp), NA, year),
         income_year = if_else(is.na(income_group), NA, year)) |>
  select(-territory) |>
  complete(iso3, year = seq(min(articles$year), max(articles$year))) |>
  group_by(iso3) |>
  arrange(year, .by_group = TRUE) |>
  fill(gdp, gdp_year, income_group, income_year, .direction = "downup") |>
  ungroup()



# article x territory -----------------------------------------------------

# Dataset lengths are matched to territories by position when an article has
# as many lengths as territories. One length for several territories is
# repeated for each territory. Several lengths for one territory (several
# datasets) stay together, e.g. "22, 38".
pair_lengths <- function(territories, lengths) {
  if (all(is.na(lengths))) return(rep(NA_character_, length(territories)))
  if (length(lengths) == length(territories)) return(lengths)
  if (length(lengths) == 1) return(rep(lengths, length(territories)))
  if (length(territories) == 1) return(paste(lengths, collapse = ", "))
  stop("Lengths and territories don't match: ", paste(territories, collapse = ", "),
       " / ", paste(lengths, collapse = ", "))
}

# articles without a territory are left out
article_territory <- articles |>
  filter(!is.na(location_territory)) |>
  mutate(territory = str_split(location_territory, ", "),
         data_length = map2(territory, str_split(data_length, ", "), pair_lengths)) |>
  select(article_id, year, territory, data_length) |>
  unnest(c(territory, data_length)) |>
  left_join(select(territory_covariates, territory, iso3, nbi), by = "territory") |>
  left_join(covariates_by_year, by = c("iso3", "year")) |>
  select(article_id, year, territory, iso3, data_length, gdp, gdp_year, income_group, income_year, nbi)

# territory names without a Natural Earth match (expected: Europe)
article_territory |>
  filter(is.na(iso3)) |>
  count(territory)



# articles ----------------------------------------------------------------

# income group of an article: the lowest, and the most common (ties go to the lowest)
get_lowest <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  min(x)
}

get_mode_or_lowest <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  tab <- table(x)
  tab <- tab[tab > 0]  # drop zero counts
  modes <- names(tab[tab == max(tab)])
  min(factor(modes, levels = levels(x), ordered = TRUE))
}

article_covariates <- article_territory |>
  mutate(income_group = factor(income_group, levels = income_levels, ordered = TRUE)) |>
  group_by(article_id) |>
  summarise(countries = paste(territory, collapse = ", "),
            n_countries = n(),
            avg_gdp = mean(gdp),
            avg_bio = mean(nbi),
            lowest_income = as.character(get_lowest(income_group)),
            modal_income = as.character(get_mode_or_lowest(income_group)))

articles <- articles |>
  left_join(article_covariates, by = "article_id")



# territories -------------------------------------------------------------

territories <- territory_covariates |>
  left_join(count(article_territory, territory, name = "nr_articles"), by = "territory") |>
  mutate(nr_articles = coalesce(nr_articles, 0L)) |>
  left_join(select(wildlife_papers, iso3, n_wildlife_country, n_wildlife_subnational), by = "iso3") |>
  relocate(nr_articles, .after = iso3)

# all article-territory pairs with a Natural Earth match are counted
stopifnot(sum(territories$nr_articles) == sum(!is.na(article_territory$iso3)))



# save --------------------------------------------------------------------

write_csv(articles, file.path(article_dir, "articles.csv"))
write_csv(article_territory, file.path(article_dir, "article_territory.csv"))
write_csv(territories, file.path(article_dir, "territories.csv"))

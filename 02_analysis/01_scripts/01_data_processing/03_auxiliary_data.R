## ---------------------------
##
## Script name: auxiliary_data
##
## Purpose of script:
##   Collect the territory information that the article data are combined
##   with: Natural Earth territories (scale 50), GDP per capita (PPP), World
##   Bank income groups, biodiversity (NBI), land area and population.
##
## Notes:
##   Downloads are saved in 01_data/01_raw/04_auxiliary_data/ and only made
##   when the file does not exist yet.
##   To update a source, delete its file and run the script again.
##
##   Territories are linked by ISO3 code. Natural Earth names (admin) are the
##   territory names used in the article data.
##
##   Outputs (01_data/02_clean/04_auxiliary_data/):
##   - territory_covariates.csv: one row per Natural Earth territory, with
##     population, area, NBI and GDP for the territory model (2024, 2005 and
##     the 1990-2024 mean).
##   - territory_year_covariates.csv: one row per territory and year, with GDP
##     (from 1990) and income group (from 1987), to match articles by
##     publication year.
##
## ---------------------------


# setup -------------------------------------------------------------------

options(scipen = 6, digits = 4) # non-scientific notation

library(readxl)
library(tidyverse)
library(WDI)
library(rnaturalearth)

raw_dir <- "01_data/01_raw/04_auxiliary_data"
clean_dir <- "01_data/02_clean/04_auxiliary_data"
dir.create(raw_dir, showWarnings = FALSE)

wdi_file <- file.path(raw_dir, "wdi_gdp_ppp.csv")
natural_earth_file <- file.path(raw_dir, "natural_earth_scale50.csv")
income_file <- file.path(raw_dir, "OGHIST_2026_10_08.xlsx")
income_url <- "https://datacatalogfiles.worldbank.org/ddh-published/0037712/DR0095334/OGHIST_2026_10_08.xlsx"



# downloads ---------------------------------------------------------------

#### GDP per capita, PPP (constant international $), available from 1990
if (!file.exists(wdi_file)) {
  # territories only, no regions or income-group aggregates
  wdi_territories <- WDI_data$country |> as_tibble() |> filter(region != "Aggregates") |> pull(iso3c)
  
  gdp_download <- WDI(indicator = c(gdp = "NY.GDP.PCAP.PP.KD"), start = 1990, end = 2025) |>
    filter(iso3c %in% wdi_territories)
  
  # the World Bank server sometimes times out during the download. A timeout
  # warning is fine if the download retried; this checks that no territories
  # are missing.
  missing_territories <- setdiff(wdi_territories, gdp_download$iso3c)
  if (length(missing_territories) > 0) {
    stop("WDI download is incomplete (", length(missing_territories), " territories missing). Run again.")
  }
  
  gdp_download |>
    select(iso3 = iso3c, country, year, gdp) |>
    mutate(download_date = Sys.Date()) |>
    write_csv(wdi_file)
}

#### Natural Earth territories (scale 50), without the map shapes
if (!file.exists(natural_earth_file)) {
  ne_countries(scale = 50, returnclass = "sf") |>
    sf::st_drop_geometry() |>
    select(admin, adm0_a3, pop_est, pop_year) |>
    write_csv(natural_earth_file)
}

#### World Bank income groups per year (historical classification, OGHIST)
if (!file.exists(income_file)) {
  download.file(income_url, income_file, mode = "wb")
}



# Natural Earth territories -----------------------------------------------

# adm0_a3 is the World Bank ISO3 code, except for these three territories
natural_earth <- read_csv(natural_earth_file, show_col_types = FALSE) |>
  mutate(iso3 = replace_values(adm0_a3,
                               "KOS" ~ "XKX",   # Kosovo
                               "SDS" ~ "SSD",   # South Sudan
                               "PSX" ~ "PSE"))  # Palestine

stopifnot(!anyDuplicated(natural_earth$admin), !anyDuplicated(natural_earth$iso3))



# GDP ---------------------------------------------------------------------

gdp <- read_csv(wdi_file, show_col_types = FALSE) |>
  filter(!is.na(gdp))

# one value per territory for the territory model: 2024, 2005 (sensitivity
# check) and the geometric mean over 1990-2024 (the mean of log GDP, back on
# the dollar scale). gdp_mean_years is the number of years in that mean.
gdp_territory <- gdp |>
  filter(between(year, 1990, 2024)) |>
  group_by(iso3) |>
  summarise(gdp_2024 = gdp[year == 2024][1],
            gdp_2005 = gdp[year == 2005][1],
            gdp_mean_1990_2024 = exp(mean(log(gdp))),
            gdp_mean_years = n())



# income groups -----------------------------------------------------------

# Sheet layout: rows 1-11 are titles and thresholds (row 6 holds the calendar
# year of the income data), then one row per territory with codes L, LM, UM,
# H and ".." (not classified). Former states (USSR, Czechoslovakia,
# Yugoslavia, ...) are listed at the bottom and left out: their successors
# get their first own classification for earlier years, like all other
# articles from before a territory's first classification.
income_sheet <- read_excel(income_file, sheet = "Country Analytical History", col_names = FALSE,
                           .name_repair = "unique_quiet")
income_years <- as.integer(unlist(income_sheet[6, -(1:2)]))

income_groups <- income_sheet[-(1:11), ] |>
  setNames(c("iso3", "name", income_years)) |>
  filter(!is.na(iso3), !iso3 %in% c("CSK", "MYT", "ANT", "YUG", "SUN", "YUGf")) |>
  pivot_longer(-c(iso3, name), names_to = "year", names_transform = as.integer,
               values_to = "income_group") |>
  mutate(income_group = recode_values(income_group,
                                      "L" ~ "Low income",
                                      c("LM", "LM*") ~ "Lower middle income",   # LM*: Yemen 1987-1988, see note in the sheet
                                      "UM" ~ "Upper middle income",
                                      "H" ~ "High income",
                                      default = NA_character_)) |>
  filter(!is.na(income_group)) |>
  select(iso3, year, income_group)



# biodiversity (NBI) ------------------------------------------------------

# NBI names changed to Natural Earth names. Serbia gets the Yugoslavia score.
nbi <- read_csv(file.path(clean_dir, "nbi_by_country.csv"), show_col_types = FALSE) |>
  mutate(country = recode_values(country,
                                 "Bahamas" ~ "The Bahamas",
                                 "Brunei Darussalam" ~ "Brunei",
                                 "Congo Dem. Rep." ~ "Democratic Republic of the Congo",
                                 "Congo Republic" ~ "Republic of the Congo",
                                 "Cote d'Ivoire" ~ "Ivory Coast",
                                 "Czech Republic" ~ "Czechia",
                                 "FYR Macedonia" ~ "North Macedonia",
                                 "Guinea Bissau" ~ "Guinea-Bissau",
                                 "Korea DPR" ~ "North Korea",
                                 "Korea Republic" ~ "South Korea",
                                 "Lao PDR" ~ "Laos",
                                 "Russian Federation" ~ "Russia",
                                 "Swaziland" ~ "eSwatini",
                                 "Tanzania" ~ "United Republic of Tanzania",
                                 "United States" ~ "United States of America",
                                 "Viet Nam" ~ "Vietnam",
                                 "Yugoslavia" ~ "Republic of Serbia",
                                 default = country)) |>
  # Greenland is an anchor point for nbi, Luxembourg gets the mean of Belgium, France and Germany
  bind_rows(tibble(country = c("Greenland", "Luxembourg"), nbi = c(0, 0.411))) |>
  rename(territory = country)

stopifnot(all(nbi$territory %in% natural_earth$admin), !anyDuplicated(nbi$territory))



# land area ---------------------------------------------------------------

area <- read_csv(file.path(clean_dir, "country_size_data_2022.csv"), show_col_types = FALSE) |>
  select(iso3 = `Country Code`, area_km2 = `2022`)



# combine and save --------------------------------------------------------

territory_covariates <- natural_earth |>
  select(territory = admin, iso3, pop_est, pop_year) |>
  left_join(area, by = "iso3") |>
  left_join(nbi, by = "territory") |>
  left_join(gdp_territory, by = "iso3")

territory_year_covariates <- full_join(select(gdp, iso3, year, gdp), income_groups, by = c("iso3", "year")) |>
  inner_join(select(natural_earth, territory = admin, iso3), by = "iso3") |>
  select(territory, iso3, year, gdp, income_group) |>
  arrange(territory, year)

# territories with complete data for the territory model
territory_covariates |>
  summarise(territories = n(),
            with_gdp_2024 = sum(!is.na(gdp_2024)),
            with_nbi = sum(!is.na(nbi)),
            with_both = sum(!is.na(gdp_2024) & !is.na(nbi)),
            with_both_2005 = sum(!is.na(gdp_2005) & !is.na(nbi)))

write_csv(territory_covariates, file.path(clean_dir, "territory_covariates.csv"))
write_csv(territory_year_covariates, file.path(clean_dir, "territory_year_covariates.csv"))

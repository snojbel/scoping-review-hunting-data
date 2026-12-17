## ---------------------------
##
## Script name: data_cleanup
##
## Purpose of script:
##   Data was entered by hand into Microsoft Excel. It needs to be cleaned up
##   and organised in such a way that it is usable by R (or other programming
##   languages).
##
## Notes:
##   
##
## ---------------------------


# setup -------------------------------------------------------------------

options(scipen = 6, digits = 4) # non-scientific notation

library(readxl)
library(tidyverse)



# import files ------------------------------------------------------------
clean_colnames <- c("article", "author", "year", "journal",
                    "data_collection", "bag_estimation", "bag_usage", "domain",
                    "data_length", "continuous_collection", "location_detailed", "location_territory",
                    "mandatory_data", "bag", "mass", "sex", "age", "physical", "accurate_location", "catch_effort", "researcher_involvement",
                    "bayesian_est", "models_uncertainty", "element_space", "element_time", "element_population",
                    "regression", "estimate_type", "model_selection", "model_missing_data", "model_validation",
                    "bayesian_usage", "abundancy", "trends", "index_input", "bag_as_validation",
                    "machine_learning", "nr_species", "exclude")

# Doortje's data
set_251112 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "251112")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)
set_251202 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "251202")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)
set_260107 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "20260107")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)
set_260115_1 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "20260115_1")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)
set_260115_2 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "20260115_2")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)
set_260115_3 <- read_excel("01_data/01_raw/03_article_data/data_extraction_doortje.xlsx", sheet = "20260115_3")[,c(1:8, 18:21, 9:17, 22:39)] |> setNames(clean_colnames)

# Izabel's data
izabel_data <- read_xlsx("01_data/01_raw/03_article_data/data_extraction_izabel.xlsx")[,c(-9,-10,-24,-42)] |>
  mutate(exclude = NA) |>
  setNames(clean_colnames)

# combine
article_data <- rbind(set_251112, set_251202, set_260107, set_260115_1, set_260115_2, set_260115_3, izabel_data)


# clean Y/N ---------------------------------------------------------------
article_data <- article_data |>
  mutate(across(
    c(data_collection, bag_estimation, bag_usage,
      continuous_collection, 
      mandatory_data, bag, mass, sex, age, physical, accurate_location, catch_effort, researcher_involvement,
      bayesian_est, models_uncertainty, element_space, element_time, element_population, regression, 
      model_selection, model_missing_data, model_validation,
      bayesian_usage, abundancy, trends, bag_as_validation, machine_learning),
    \(x) replace_values(
      x,
      c("Yes", "Yes(new)", "Yes (new)", "y", "Y, Y, Y") ~ "Y",
      c("No", "no", "NO", "Ni", ".", ",", "..") ~ "N",
      "NA" ~ NA
    )
  ))


# Remove articles not fulfilling criteria ---------------------------------

included_articles <- article_data |>
  filter(is.na(exclude)) |>
  filter(data_collection == "Y" | bag_estimation == "Y" | bag_usage == "Y") |>
  select(-exclude)


# data cleaning -----------------------------------------------------------

# go through all columns one by one

#### article
# A find-and-replace of the domain labels in the extraction sheet also changed
# these titles ("harvest estimates" -> "Estimate harvests", "effect(s) of
# hunting" -> "Effects of harvest"). Restored to the titles in the database export.
included_articles <- included_articles |>
  mutate(article = recode_values(
    article,
    "Updating Swedish hunting Estimate harvests of open season game based on new methods and documented data" ~
      "Updating Swedish hunting harvest estimates of open season game based on new methods and documented data",
    "Effects of harvest season structure, weather and body condition on overwintering mallard Anas platyrhynchos survival" ~
      "Effects of hunting season structure, weather and body condition on overwintering mallard Anas platyrhynchos survival",
    "Causes and Effects of Biases on Waterfowl Estimate harvests" ~
      "Causes and Effects of Biases on Waterfowl Harvest Estimates",
    "Effects of harvest regulations on bull elk survival and age structure" ~
      "Effects of hunting regulations on bull elk survival and age structure",
    "ESTIMATING THE Effects of harvest ON ANNUAL SURVIVAL RATES OF ADULT MALLARDS" ~
      "ESTIMATING THE EFFECT OF HUNTING ON ANNUAL SURVIVAL RATES OF ADULT MALLARDS",
    default = article
  ))

#### year
sort(unique(included_articles$year))
hist(included_articles$year)

#### journal
included_articles$journal <- str_to_title(included_articles$journal)
sort(unique(included_articles$journal))

included_articles <- included_articles |>
  mutate(journal = recode_values(
    journal,
    "Hystric-Italian Journal Of Mammalogy" ~ "Hystrix, The Italian Journal Of Mammalogy",
    "Occasional Paper / Canadian Wildlife Service" ~ "Occasional Paper Of The Canadian Wildlife Service",
    "Wildfolw Journal" ~ "Wildfowl",
    "Wildlife Society Bulletin (1973-2006)" ~ "Wildlife Society Bulletin",
    "Condor" ~ "The Condor",
    "Journal Of Applied Ecology" ~ "The Journal Of Applied Ecology",
    "Journal Of Wildlife Management" ~ "The Journal Of Wildlife Management",
    default = journal
  ))


#### data_collection
unique(included_articles$data_collection)


#### bag_estimation
unique(included_articles$bag_estimation)


#### bag_usage
unique(included_articles$bag_usage)


#### domain
sort(unique(included_articles$domain))
table(str_to_sentence(trimws(unlist(strsplit(included_articles$domain, ",", fixed = TRUE)))))


clean_domain <- function(x) {
  x <- str_to_sentence(str_trim(x))
  x <- recode_values(x,
                     c("Effecs of harvest", "Effecst of hunting", "Effect of harvest",
                       "Effects if harvest", "Harvest distribution") ~ "Effects of harvest",
                     c("Effecst on harvest", "Effect on harvest") ~ "Effects on harvest",
                     "Infectious diseases" ~ "Infectious disease",
                     "Environmental toxins" ~ "Environmental studies",
                     "Validitity of hunting data" ~ "Validity of hunting data",
                     default = x
  )
}

included_articles <- included_articles |>
  mutate(domain = map_chr(str_split(domain, ","), \(d) {
    if (all(is.na(d))) return(NA_character_)
    d |> clean_domain() |> unique() |> paste(collapse = ", ")
  }))


#### data_length
sort(unique(included_articles$data_length))

included_articles <- included_articles |>
  mutate(data_length = ifelse(data_length %in% c(".", "NA"), NA, data_length),
         data_length = replace_values(data_length, "2,2" ~ "2, 2"))


#### continuous_collection
unique(included_articles$continuous_collection)


#### location_detailed
sort(unique(included_articles$location_detailed))

included_articles <- included_articles |>
  mutate(location_detailed = ifelse(location_detailed == ".", location_territory, location_detailed))

# more cleanup later if needed


#### location_territory
sort(unique(included_articles$location_territory))
table(trimws(unlist(strsplit(included_articles$location_territory, ",", fixed = TRUE))))

clean_territory <- function(x) {
  x <- str_trim(x)
  x <- recode_values(x,
                     c("Australië", "Austrialia") ~ "Australia",
                     "Camaroon" ~ "Cameroon",
                     "Czech Republic" ~ "Czechia",
                     "Democratic Republic of Congo" ~ "Democratic Republic of the Congo",
                     c("Far eastern district Russia", "Rusland") ~ "Russia",
                     "Germnay" ~"Germany",
                     c("USA", "Illinois", "New Mexico", "South Dakota", "Nebraska") ~ "United States of America",
                     "Luxemburg" ~ "Luxembourg",
                     "Québec" ~ "Canada",
                     "Republic of Congo" ~ "Republic of the Congo",
                     "São Tomé and Príncipe" ~ "São Tomé and Principe",
                     "Serbia" ~ "Republic of Serbia",
                     "Switserland" ~ "Switzerland",
                     c("the Netherlands", "The Netherlands") ~ "Netherlands",
                     "Macedonia" ~ "North Macedonia",
                     "Republic of Guinea" ~ "Guinea",
                     "Tanzania" ~ "United Republic of Tanzania",
                     c("UK", "Scotland") ~ "United Kingdom",
                     default = x
  )
}

included_articles <- included_articles |>
  mutate(location_territory = map_chr(str_split(location_territory, ","), \(d) {
    d <- clean_territory(d)
    d <- unique(d[!is.na(d)])
    if (length(d) == 0) NA_character_ else paste(d, collapse = ", ")
  }))



# more cleanup later


#### set data_collection details to NA if data_collection is "N"

included_articles <- included_articles |>
  mutate(across(c(mandatory_data, bag, mass, sex, age, physical,
                  accurate_location, catch_effort, researcher_involvement),
                ~ ifelse(data_collection == "N", NA, .x)))

#### mandatory_data
unique(included_articles$mandatory_data)


#### bag
unique(included_articles$bag)


#### mass
unique(included_articles$mass)


#### sex
unique(included_articles$sex)


#### age
unique(included_articles$age)


#### physical
unique(included_articles$physical)


#### accurate_location
unique(included_articles$accurate_location)


#### catch_effort
unique(included_articles$catch_effort)


#### researcher_involvement
unique(included_articles$researcher_involvement)


#### set bag_estimation details to NA if bag_estimation is "N"
included_articles <- included_articles |>
  mutate(across(c(bayesian_est, models_uncertainty, 
                  element_space, element_time, element_population,
                  regression, estimate_type, 
                  model_selection, model_missing_data, model_validation), 
                ~ ifelse(bag_estimation == "N", NA, .x)))


#### bayesian_est
unique(included_articles$bayesian_est)


#### models_uncertainty
unique(included_articles$models_uncertainty)


#### element_space
unique(included_articles$element_space)


#### element_time
unique(included_articles$element_time)


#### element_population
unique(included_articles$element_population)


#### regression
unique(included_articles$regression)


#### correct estimate_type
unique(included_articles$estimate_type)

included_articles <- included_articles |>
  mutate(estimate_type = replace_when(estimate_type,
                                      article == "Assessing the sustainability of Waiwai subsistence hunting in Guyana by comparison of static indices and spatially explicit, biodemographic models" ~ "Number",
                                      article == "THE EFFECTS OF HUNTING EFFORT AND WEATHER ON HUNTING SUCCESS AND POPULATION-DYNAMICS OF NAMAQUA SANDGROUSE" ~ "Rate"
  ))

#### model_selection
unique(included_articles$model_selection)


#### model_missing_data
unique(included_articles$model_missing_data)


#### model_validation
unique(included_articles$model_validation)


#### set bag_usage details to NA if bag_usage is "N"
included_articles <- included_articles |>
  mutate(across(c(bayesian_usage,
                  abundancy, trends,
                  index_input, bag_as_validation), 
                ~ ifelse(bag_usage == "N", NA, .x)))


#### bayesian_usage
unique(included_articles$bayesian_usage)


#### abundancy
unique(included_articles$abundancy)

included_articles <- included_articles |>
  mutate(abundancy = replace_values(abundancy, "Abundance" ~ "Y"))


#### trends
unique(included_articles$trends)


#### index_input
unique(included_articles$index_input)

included_articles <- included_articles |>
  mutate(index_input = replace_values(index_input,
                                      c("Index/Input", "Index, Input") ~ "Both",
                                      "index" ~ "Index",
                                      c("Rate", "input", "Inout", "Indput") ~ "Input",
                                      c("NA", "No") ~ NA))


#### bag_as_validation
unique(included_articles$bag_as_validation)


#### machine_learning
unique(included_articles$machine_learning)

#### nr_species
unique(included_articles$nr_species)

# Indiana deer check-in data: the paper names no species, but the only deer hunted in Indiana is white-tailed deer
included_articles <- included_articles |>
  mutate(nr_species = replace_when(nr_species,
                                   article == "Measuring the economic value of deer hunting: comparing estimates from survey and harvest check-in data" ~ "1"
  ))


write_csv(included_articles, "01_data/02_clean/03_article_data/clean_article_data.csv")


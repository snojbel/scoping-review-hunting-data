## ---------------------------
##
## Script name: wildlife_papers_scopus
##
## Purpose of script:
##   Count wildlife papers per territory in Scopus, to use as an offset
##   (total research output) in the number-of-articles model.
##
## Notes:
##   The Scopus calls only run with run_api_calls <- TRUE. With FALSE, the
##   counts table is rebuilt from the saved replies in json_dir.
##
##   API key: needs an Elsevier API key (dev.elsevier.com) saved in
##   ~/.elsevier_key, containing only the key. (Doortje's workLinux)
##   Never put the key in the repo.
##   Elsevier checks the Scopus subscription by IP address. It worked from
##   outside the LiU network on 2026-10-20; if calls fail with an
##   authorization error, try from the LiU network (on campus or VPN).
##
##   API rules: one key may make 20,000 calls per week (shown in the
##   x-ratelimit headers of each reply), and there is also a limit on calls
##   per second. We wait 1 s between calls to stay well below it. A full run
##   is about 180 calls and takes a few minutes. Calls that already have a
##   saved reply for the same query are skipped, so an interrupted run can
##   simply be restarted.
##
##   Output: one JSON file per call in json_dir. We only use
##   "opensearch:totalResults" (the number of hits). With count = 1, each reply
##   also contains one Scopus record. Elsevier's terms restrict sharing Scopus
##   records, so json_dir must stay out of the repo (.gitignore). Only the
##   counts table (counts_file) is shared.
##
##   Territories: all territories with an NBI score, since only those can be
##   in the number-of-articles model. Names are Natural Earth names and the
##   JSON files are named by ISO3 code.
##
##   Calls: every territory gets one "country" call that searches its name(s).
##   Territories whose papers often name only a state or province
##   (`subnational` below) get a second call that searches the country
##   name(s) OR the state/province names. Papers that mention both are
##   counted once.
##
##   Known problems with territory names. We keep these territories in and
##   can leave them out of the comparison afterwards if needed:
##   - "Turkey" is also an animal (wild turkey), so Turkey gets extra hits.
##   - "Georgia" is also a US state.
##   - "Chad" is also a first name, and Lake Chad is shared with Cameroon,
##     Niger and Nigeria.
##   - "Guinea" also matches guinea fowl, guinea pig, Papua New Guinea,
##     Equatorial Guinea and Guinea-Bissau.
##   Smaller overlaps: "Mexico" also matches New Mexico and the Gulf of
##   Mexico; "Ireland" matches Northern Ireland; "Niger" matches the Niger
##   River and Niger Delta (Nigeria); "Republic of the Congo" matches
##   Democratic Republic of the Congo; "Sudan" matches South Sudan;
##   "Mongolia" matches Inner Mongolia (China); "Korea" matches North Korea;
##   "Macedonia" matches the Greek region; "Jordan" is also a river and a
##   name; "Gambia" is also a river in Senegal.
##   More generally, papers that only name a national park, region or biome
##   (e.g. Serengeti, Borneo, Amazon, Scandinavia) are missed, and naming a
##   territory does not always mean the study was done there.
##
## ---------------------------


# setup -------------------------------------------------------------------

options(scipen = 6, digits = 4) # non-scientific notation

library(tidyverse)
library(httr2)
library(jsonlite)

run_api_calls <- FALSE   # TRUE makes the Scopus calls
overwrite <- FALSE       # TRUE redoes calls that already have a saved reply
run_only <- NULL         # e.g. c("Sweden", "United States of America") to test a few territories

territory_file <- "01_data/02_clean/04_auxiliary_data/territory_covariates.csv"
json_dir <- "01_data/01_raw/05_scopus_json"   # in .gitignore, see notes
counts_file <- "01_data/02_clean/04_auxiliary_data/wildlife_papers_per_territory.csv"



# query parts -------------------------------------------------------------

# Animal groups in the review: land mammals, birds, reptiles and seals
animal_terms <- paste('wildlife OR "wild animal*" OR "game species" OR mammal* OR bird*',
                      'OR avian OR waterfowl OR ungulate* OR deer OR carnivore* OR rodent*',
                      'OR primate* OR reptile* OR lizard* OR snake* OR turtle* OR tortoise*',
                      'OR crocodil* OR seal OR seals OR pinniped*')

# Same filters as our own search where possible: English articles published
# up to 2025 (our search was run on 29 Sep 2025). The subject areas
# (AGRI = Agricultural and Biological Sciences, ENVI = Environmental Science,
# VETE = Veterinary) drop e.g. engineering papers about seals.
filters <- "AND SUBJAREA(AGRI OR ENVI OR VETE) AND DOCTYPE(ar) AND LANGUAGE(english) AND PUBYEAR < 2026"

build_query <- function(names) {
  territory_terms <- paste0('"', names, '"', collapse = " OR ")
  paste0("TITLE-ABS-KEY((", animal_terms, ") AND (", territory_terms, ")) ", filters)
}



# territories -------------------------------------------------------------

territories <- read_csv(territory_file, show_col_types = FALSE) |>
  filter(!is.na(nbi)) |>
  select(territory, iso3)

# Names to search for, separated by ";". Natural Earth names are changed to
# the names used in papers.
territories <- territories |>
  mutate(search_names = recode_values(territory,
                                      "The Bahamas" ~ "Bahamas",
                                      "Bosnia and Herzegovina" ~ "Bosnia",
                                      "Democratic Republic of the Congo" ~ "Democratic Republic of the Congo;Democratic Republic of Congo;DR Congo;Zaire",
                                      "Republic of the Congo" ~ "Republic of the Congo;Republic of Congo;Congo-Brazzaville",
                                      "Ivory Coast" ~ "Cote d'Ivoire;Côte d'Ivoire;Ivory Coast",
                                      "Czechia" ~ "Czechia;Czech Republic",
                                      "eSwatini" ~ "Eswatini;Swaziland",
                                      "Guinea-Bissau" ~ "Guinea-Bissau;Guinea Bissau",
                                      "South Korea" ~ "Korea",
                                      "Kyrgyzstan" ~ "Kyrgyzstan;Kyrgyz Republic",
                                      "Laos" ~ "Laos;Lao PDR;Lao People's Democratic Republic",
                                      "Myanmar" ~ "Myanmar;Burma",
                                      "North Macedonia" ~ "Macedonia",
                                      "Russia" ~ "Russia;Russian Federation",
                                      "Republic of Serbia" ~ "Serbia",
                                      "Slovakia" ~ "Slovakia;Slovak Republic",
                                      "United Republic of Tanzania" ~ "Tanzania",
                                      "Trinidad and Tobago" ~ "Trinidad;Tobago",
                                      "Turkey" ~ "Turkey;Türkiye;Turkiye",
                                      "United Arab Emirates" ~ "United Arab Emirates;UAE",
                                      "United Kingdom" ~ "United Kingdom;UK;Britain",
                                      "United States of America" ~ "United States;USA",
                                      "Vietnam" ~ "Vietnam;Viet Nam",
                                      default = territory))



# states and provinces ----------------------------------------------------

# Territories where papers often name only a state, province, region or
# island. Names that clash with another territory or a common word are left
# out: Georgia (country), Victoria (Lake Victoria), Wales (New South Wales),
# Amazonas (also in Colombia, Peru, Venezuela), Acre (unit of area), Pará
# ("para" in Spanish/Portuguese abstracts), Paraná (also Argentina), Goa
# (also a gazelle), Punjab and Kashmir (also Pakistan), Hidalgo (also a
# Texas county), Karelia (also Finland), Altai and Patagonia (shared),
# Borneo and Papua (shared).
subnational <- list(
  "United States of America" = c("Alabama", "Alaska", "Arizona", "Arkansas", "California", "Colorado",
                                 "Connecticut", "Delaware", "Florida", "Hawaii", "Idaho", "Illinois",
                                 "Indiana", "Iowa", "Kansas", "Kentucky", "Louisiana", "Maine", "Maryland",
                                 "Massachusetts", "Michigan", "Minnesota", "Mississippi", "Missouri",
                                 "Montana", "Nebraska", "Nevada", "New Hampshire", "New Jersey",
                                 "New Mexico", "New York", "North Carolina", "North Dakota", "Ohio",
                                 "Oklahoma", "Oregon", "Pennsylvania", "Rhode Island", "South Carolina",
                                 "South Dakota", "Tennessee", "Texas", "Utah", "Vermont", "Virginia",
                                 "Washington", "Wisconsin", "Wyoming"),
  "Canada" = c("Alberta", "British Columbia", "Manitoba", "New Brunswick", "Newfoundland",
               "Nova Scotia", "Ontario", "Prince Edward Island", "Quebec", "Québec",
               "Saskatchewan", "Yukon", "Northwest Territories", "Nunavut"),
  "Australia" = c("New South Wales", "Queensland", "Tasmania", "Northern Territory",
                  "Australian Capital Territory"),
  "United Kingdom" = c("England", "Scotland", "Northern Ireland"),
  "Brazil" = c("Amapá", "Roraima", "Rondônia", "Tocantins", "Maranhão", "Piauí", "Ceará",
               "Rio Grande do Norte", "Paraíba", "Pernambuco", "Alagoas", "Sergipe", "Bahia",
               "Minas Gerais", "Espírito Santo", "Rio de Janeiro", "São Paulo",
               "Santa Catarina", "Rio Grande do Sul", "Mato Grosso", "Goiás"),
  "Russia" = c("Siberia", "Russian Far East", "Kamchatka", "Chukotka", "Yakutia",
               "Sakha", "Sakhalin", "Kola Peninsula", "Murmansk", "Arkhangelsk",
               "Yamal", "Taimyr", "Taymyr", "Primorye", "Primorsky", "Khabarovsk",
               "Magadan", "Krasnoyarsk", "Tuva", "Buryatia", "Baikal", "Komi",
               "Nenets", "Volga", "Moscow"),
  "China" = c("Anhui", "Beijing", "Chongqing", "Fujian", "Gansu", "Guangdong", "Guangxi",
              "Guizhou", "Hainan", "Hebei", "Heilongjiang", "Henan", "Hubei", "Hunan",
              "Inner Mongolia", "Jiangsu", "Jiangxi", "Jilin", "Liaoning", "Ningxia", "Qinghai",
              "Shaanxi", "Shandong", "Shanghai", "Shanxi", "Sichuan", "Tianjin", "Tibet",
              "Xizang", "Xinjiang", "Yunnan", "Zhejiang"),
  "India" = c("Andhra Pradesh", "Arunachal Pradesh", "Assam", "Bihar", "Chhattisgarh",
              "Gujarat", "Haryana", "Himachal Pradesh", "Jharkhand", "Karnataka", "Kerala",
              "Madhya Pradesh", "Maharashtra", "Manipur", "Meghalaya", "Mizoram", "Nagaland",
              "Odisha", "Orissa", "Rajasthan", "Sikkim", "Tamil Nadu", "Telangana", "Tripura",
              "Uttar Pradesh", "Uttarakhand", "West Bengal", "Delhi", "Ladakh"),
  "Mexico" = c("Aguascalientes", "Baja California", "Campeche", "Chiapas", "Chihuahua",
               "Coahuila", "Colima", "Durango", "Guanajuato", "Guerrero", "Jalisco",
               "Michoacán", "Morelos", "Nayarit", "Nuevo León", "Oaxaca", "Puebla",
               "Querétaro", "Quintana Roo", "San Luis Potosí", "Sinaloa", "Sonora", "Tabasco",
               "Tamaulipas", "Tlaxcala", "Veracruz", "Yucatán", "Yucatan", "Zacatecas"),
  "Argentina" = c("Buenos Aires", "Catamarca", "Chubut", "Corrientes", "Entre Ríos", "Jujuy",
                  "La Pampa", "Mendoza", "Neuquén", "Salta", "Santiago del Estero", "Tucumán"),
  "South Africa" = c("KwaZulu-Natal", "Limpopo", "Mpumalanga", "Gauteng", "Free State",
                     "Northern Cape", "Eastern Cape", "Western Cape"),
  "Indonesia" = c("Sumatra", "Java", "Kalimantan", "Sulawesi", "Bali", "Lombok", "Sumbawa",
                  "Halmahera", "Maluku", "Moluccas", "West Papua"),
  "Malaysia" = c("Sabah", "Sarawak")
)

stopifnot(all(names(subnational) %in% territories$territory))



# calls -------------------------------------------------------------------

country_calls <- territories |>
  mutate(call_type = "country",
         names = str_split(search_names, ";"))

subnational_calls <- territories |>
  filter(territory %in% names(subnational)) |>
  mutate(call_type = "subnational",
         names = map2(str_split(search_names, ";"), subnational[territory], c))

calls <- bind_rows(country_calls, subnational_calls) |>
  mutate(query = map_chr(names, build_query),
         file = file.path(json_dir, paste0(iso3, "_", call_type, ".json")))

# the query saved in a reply, to check that it is still the current query
saved_query <- function(file) {
  if (!file.exists(file)) return(NA_character_)
  fromJSON(file)$`search-results`$`opensearch:Query`$`@searchTerms`
}

scopus_search <- function(query, api_key) {
  request("https://api.elsevier.com/content/search/scopus") |>
    req_headers(`X-ELS-APIKey` = api_key, Accept = "application/json") |>
    req_url_query(query = query, count = 1) |>
    req_retry(max_tries = 3) |>          # retries after "too many calls" (429) or 503
    req_perform()
}

if (run_api_calls) {
  api_key <- trimws(readLines("~/.elsevier_key", warn = FALSE)[1])
  dir.create(json_dir, showWarnings = FALSE)
  
  calls_to_run <- calls
  if (!is.null(run_only)) calls_to_run <- filter(calls, territory %in% run_only)
  
  for (i in seq_len(nrow(calls_to_run))) {
    call <- calls_to_run[i, ]
    if (!overwrite && identical(saved_query(call$file), call$query)) next
    
    resp <- tryCatch(scopus_search(call$query, api_key), error = function(e) e)
    
    if (inherits(resp, c("httr2_http_401", "httr2_http_403"))) {
      stop("No access to Scopus. Check ~/.elsevier_key, or run from the LiU network (campus or VPN).")
    }
    if (inherits(resp, "error")) {
      message("Failed: ", call$territory, " (", call$call_type, "): ", conditionMessage(resp))
      next
    }
    
    writeLines(resp_body_string(resp), call$file)
    message(i, "/", nrow(calls_to_run), " ", call$territory, " (", call$call_type, "): ",
            resp_body_json(resp)$`search-results`$`opensearch:totalResults`)
    Sys.sleep(1)
  }
}



# counts table ------------------------------------------------------------

# Built from the saved replies, so it can be remade without new calls. It is
# only written when every call has a saved reply for the current query.
# search_date is the date of a territory's first call, for the Methods.
calls <- calls |>
  mutate(query_saved = map_chr(file, saved_query))

not_current <- calls |> filter(is.na(query_saved) | query_saved != query)
if (nrow(not_current) > 0) {
  stop(nrow(not_current), " calls have no saved reply for the current query (",
       paste(head(paste(not_current$territory, not_current$call_type), 5), collapse = ", "),
       ", ...). Run with run_api_calls <- TRUE. The counts table was not changed.")
}

wildlife_papers <- calls |>
  mutate(n_wildlife = map_dbl(file, \(f) as.numeric(fromJSON(f)$`search-results`$`opensearch:totalResults`)),
         search_date = as.Date(file.mtime(file))) |>
  group_by(territory) |>
  mutate(search_date = min(search_date)) |>
  ungroup() |>
  select(territory, iso3, search_date, call_type, n_wildlife) |>
  pivot_wider(names_from = call_type, values_from = n_wildlife, names_prefix = "n_wildlife_") |>
  arrange(territory)

write_csv(wildlife_papers, counts_file)

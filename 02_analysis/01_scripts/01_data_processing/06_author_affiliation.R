## ---------------------------
##
## Script name: author_affiliation
##
## Purpose of script:
##   Get the countries of the authors' affiliations for each included article
##   from the database export, so they can be compared with the territories
##   the articles studied.
##   - article_affiliation.csv: one row per article and affiliation address
##
## Notes:
##   Inputs: import_to_Rayyan_250929.bib (01_Rayyan_data_prep.R), articles.csv
##   (05_analysis_datasets.R), territory_covariates.csv (03_auxiliary_data.R)
##   and the World Bank country names in wdi_gdp_ppp.csv.
##
##   Articles are matched to the export by title: exact after removing case and
##   punctuation, otherwise the closest title if it is at least 90% similar.
##   When an article is in both databases, the Web of Science record is used.
##
##   Country = the last comma-separated part of the address, linked to ISO3
##   codes through the Natural Earth and World Bank names, plus the Web of
##   Science abbreviations below.
##
##   first_author marks the first author's (first) address. Scopus lists the
##   first author's affiliation first. Web of Science puts the author names
##   in front of each address, so the first author's address is the first one
##   that names them. Older Web of Science records give no names; their
##   addresses are in author order, so the first one (after the corresponding
##   author's) is used. When only the corresponding author's address is given,
##   it counts as the first author's only when that is the first author.
##
##   Articles that are not in the export, or whose record there has no
##   affiliations, were coded by hand from the full text (see "articles not in
##   the export" below).
##
##   Affiliations show where the authors were based, not who funded the study.
##
## ---------------------------


# setup -------------------------------------------------------------------

options(scipen = 6, digits = 4) # non-scientific notation

library(tidyverse)

article_dir <- "01_data/02_clean/03_article_data"
aux_dir <- "01_data/02_clean/04_auxiliary_data"
bib_file <- "01_data/02_clean/02_databases_and_rayyan/import_to_Rayyan_250929.bib"

articles <- read_csv(file.path(article_dir, "articles.csv"), show_col_types = FALSE)
territory_covariates <- read_csv(file.path(aux_dir, "territory_covariates.csv"), show_col_types = FALSE)
wdi_names <- read_csv("01_data/01_raw/04_auxiliary_data/wdi_gdp_ppp.csv", show_col_types = FALSE) |>
  distinct(iso3, country)


# read the bib export -------------------------------------------------------

get_field <- function(entries, field) {
  pattern <- paste0("\\n\\s*", field, "\\s*=\\s*\\{(.*?)\\},?\\s*\\n\\s*(?:[A-Za-z-]+\\s*=|\\})")
  str_match(entries, regex(pattern, dotall = TRUE, ignore_case = TRUE))[, 2]
}

normalise_title <- function(x) {
  x |> str_remove_all("[{}]") |> str_to_lower() |>
    str_replace_all("[^a-z0-9]+", " ") |> str_squish()
}

entries <- str_split(read_file(bib_file), "\\n@")[[1]][-1]

bib <- tibble(title = get_field(entries, "title"),
              author = get_field(entries, "author"),
              wos_affiliation = get_field(entries, "affiliation"),
              scopus_affiliation = get_field(entries, "affiliations")) |>
  mutate(entry = row_number(),
         source = case_when(!is.na(wos_affiliation) ~ "Web of Science",
                            !is.na(scopus_affiliation) ~ "Scopus"),
         title_norm = normalise_title(title)) |>
  filter(!is.na(source), !is.na(title_norm))


# match articles to the export ----------------------------------------------

articles <- articles |>
  select(article_id, article) |>
  mutate(title_norm = normalise_title(article))

exact <- articles |>
  filter(title_norm %in% bib$title_norm) |>
  mutate(title_match = "exact")

bib_titles <- unique(bib$title_norm)
fuzzy <- articles |>
  filter(!article_id %in% exact$article_id) |>
  mutate(closest = map(title_norm, \(t) {
    d <- adist(t, bib_titles)[1, ] / pmax(nchar(t), nchar(bib_titles))
    tibble(bib_title = bib_titles[which.min(d)], similarity = 1 - min(d))
  })) |>
  unnest(closest) |>
  filter(similarity >= 0.9)

# fuzzy matches, to check by eye
fuzzy |> select(article_id, similarity, article, bib_title) |> print(n = Inf)

matched <- bind_rows(exact,
                     fuzzy |> transmute(article_id, article, title_norm = bib_title, title_match = "fuzzy")) |>
  inner_join(bib, by = "title_norm", relationship = "many-to-many") |>
  # one record per article, Web of Science first
  arrange(article_id, source != "Web of Science", entry) |>
  distinct(article_id, .keep_all = TRUE)

cat("Articles matched:", nrow(matched), "of", nrow(articles), "\n")
articles |> filter(!article_id %in% matched$article_id) |> select(article_id, article) |> print(n = Inf)


# addresses -------------------------------------------------------------------

# surname of the first author, as written in the author field
first_surname <- function(author) {
  if (is.na(author)) return(NA_character_)
  first <- str_split_1(author, "\\s+and\\s+")[1]
  braced <- str_match(first, "\\{([^}]*)\\}\\s*$")[, 2]
  if (!is.na(braced)) return(str_remove(str_squish(braced), "\\s+(Jr\\.?|Sr\\.?|II|III)$"))
  if (str_detect(first, ",")) return(str_squish(str_extract(first, "^[^,]+")))
  first <- str_remove(str_squish(str_remove_all(first, "[{}]")), ",?\\s+(Jr\\.?|Sr\\.?|II|III)$")
  word(first, -1)
}

# number of the first author's address (NA when not found)
first_author_nr <- function(source, names_first, corresponding) {
  if (source[1] == "Scopus") return(1L)
  nr <- which(names_first & !corresponding)[1]
  # the corresponding author's address, if that is the first author
  if (is.na(nr)) nr <- which(names_first)[1]
  # older records give no names; their addresses are in author order, as in Scopus
  if (is.na(nr)) nr <- which(!corresponding)[1]
  nr
}

split_addresses <- function(affiliation, source) {
  pattern <- if (source == "Web of Science") "\\.\\s*\\n" else ";\\s*"
  a <- str_squish(str_remove(str_split_1(affiliation, pattern), "\\.$"))
  a[a != ""]
}

addresses <- matched |>
  mutate(surname = map_chr(author, first_surname),
         address = map2(coalesce(wos_affiliation, scopus_affiliation), source, split_addresses)) |>
  select(article_id, title_match, source, surname, address) |>
  unnest(address) |>
  group_by(article_id) |>
  mutate(address_nr = row_number(),
         corresponding = str_detect(address, "\\(Corresponding Author\\)"),
         # Web of Science: is the first author among the names in front of this address?
         names_first = coalesce(str_detect(address, regex(paste0("(^|;\\s)[^;,]*\\b", str_escape(surname), ","),
                                                          ignore_case = TRUE)), FALSE),
         first_author = address_nr %in% first_author_nr(source, names_first, corresponding)) |>
  ungroup()


# countries -------------------------------------------------------------------

country_lookup <- c(
  setNames(territory_covariates$iso3, territory_covariates$territory),
  setNames(wdi_names$iso3, wdi_names$country),
  # Web of Science abbreviations and other spellings
  "USA" = "USA", "United States" = "USA", "Peoples R China" = "CHN", "China" = "CHN",
  "England" = "GBR", "Scotland" = "GBR", "Wales" = "GBR", "North Ireland" = "GBR",
  "Northern Ireland" = "GBR", "UK" = "GBR", "U Arab Emirates" = "ARE",
  "South Korea" = "KOR", "Czech Republic" = "CZE", "Cote Ivoire" = "CIV",
  "Dem Rep Congo" = "COD", "Rep Congo" = "COG", "Bosnia & Herceg" = "BIH",
  "Papua N Guinea" = "PNG", "Trinidad Tobago" = "TTO", "Viet Nam" = "VNM",
  "Vietnam" = "VNM", "Turkiye" = "TUR", "Turkey" = "TUR", "Iran" = "IRN",
  "Tanzania" = "TZA", "Serbia" = "SRB", "Russian Federation" = "RUS", "Russia" = "RUS",
  "Guinea Bissau" = "GNB", "Cent Afr Republ" = "CAF", "Equat Guinea" = "GNQ",
  "Laos" = "LAO", "Brunei" = "BRN", "Syria" = "SYR", "Bolivia" = "BOL",
  "Venezuela" = "VEN", "Macedonia" = "MKD", "North Macedonia" = "MKD",
  "Moldova" = "MDA", "Slovak Republic" = "SVK", "Taiwan" = "TWN",
  "French Guiana" = "FRA",
  "USSR" = "RUS"   # the only USSR address is in Moscow (Krupnik 1988)
)
# older Web of Science records are in capitals
names(country_lookup) <- str_to_lower(names(country_lookup))

article_affiliation <- addresses |>
  mutate(country = str_squish(str_remove(str_extract(address, "[^,]+$"), "\\.$")),
         country = case_when(str_detect(country, "\\bUSA$") ~ "USA",               # "NY 14853 USA"
                             str_detect(country, "^[A-Z]{2} \\d{5}$") ~ "USA",      # "AK 99775"
                             .default = country),
         iso3 = unname(country_lookup[str_to_lower(country)])) |>
  select(article_id, source, title_match, address_nr, first_author, corresponding,
         country, iso3, address)


# articles not in the export ---------------------------------------------------

# Coded by hand from the full text. One row per address, as above; authors at
# the same address share a row.
manual_affiliation <- tribble(
  ~article_id, ~address_nr, ~first_author, ~country, ~iso3, ~address,
  # EFSA et al. 2023: the report names the authors but gives no affiliations.
  # The first author is EFSA itself, which is based in Parma, Italy.
  16,  1, TRUE,  "Italy",  "ITA", "European Food Safety Authority (EFSA)",
  # Hines et al. 1999, CWS Occasional Paper 98, Contributors (p. 116)
  86,  1, TRUE,  "Canada", "CAN", "Hines, Wiebe: Canadian Wildlife Service, Yellowknife, NT",
  86,  2, FALSE, "Canada", "CAN", "Barry: Canadian Wildlife Service, Edmonton, AB",
  86,  3, FALSE, "Russia", "RUS", "Baranyuk: Wrangel Island Nature Preserve, Ushakovskoye, Magadan Region",
  86,  4, FALSE, "USA",    "USA", "Taylor: U.S. Fish and Wildlife Service, Bosque del Apache NWR, Socorro, NM",
  86,  5, FALSE, "Canada", "CAN", "McKelvey: Canadian Wildlife Service, Delta, BC",
  86,  6, FALSE, "Canada", "CAN", "Johnson: LGL Ltd., Sidney, BC",
  86,  7, FALSE, "Canada", "CAN", "Kerbes: Canadian Wildlife Service, Saskatoon, SK",
  # Smith 2000, CWS Occasional Paper 103, Contributors
  89,  1, TRUE,  "Canada", "CAN", "Smith: Canadian Wildlife Service, Pacific Wildlife Research Centre, Delta, BC",
  # Hunter & Yeager 1949, title page
  99,  1, TRUE,  "USA",    "USA", "Hunter: Colorado Game and Fish Department, Denver, CO",
  99,  2, FALSE, "USA",    "USA", "Yeager: Colorado Cooperative Wildlife Research Unit, Fort Collins, CO",
  # Fabijan et al. 1997 (chapter in Dickson 1997, CWS Occasional Paper 94), Contributors
  115, 1, TRUE,  "Canada", "CAN", "Fabijan: Inuvialuit Joint Secretariat, Inuvik, NT",
  115, 2, FALSE, "Canada", "CAN", "Brook, Hines: Canadian Wildlife Service, Yellowknife, NT",
  115, 3, FALSE, "Canada", "CAN", "Kuptana: Olokhaktomiut Hunters' and Trappers' Committee, Holman, NT",
  # Wheelersburg 1991, footnote on p. 337
  128, 1, TRUE,  "USA",    "USA", "Wheelersburg: Department of Sociology and Anthropology, Elizabethtown College, Elizabethtown, PA",
  # Allen 1947, title page (footnote: present address Patuxent Research Refuge, Bowie, MD)
  197, 1, TRUE,  "USA",    "USA", "Allen: Department of Conservation, Lansing, MI",
  # Alvard et al. 1997, title page
  214, 1, TRUE,  "USA",    "USA", "Alvard: Department of Anthropology, State University of New York at Buffalo, Buffalo, NY",
  214, 2, FALSE, "USA",    "USA", "Robinson: Wildlife Conservation Society, Bronx, NY",
  214, 3, FALSE, "USA",    "USA", "Redford: The Nature Conservancy, Arlington, VA",
  214, 4, FALSE, "USA",    "USA", "Kaplan: Department of Anthropology, University of New Mexico, Albuquerque, NM",
  # Ciuffardi & Spano 2018, title page
  229, 1, TRUE,  "Italy",  "ITA", "Ciuffardi: Hunting Territorial Zone Genoa 2 East, Lavagna (GE)",
  229, 2, FALSE, "Italy",  "ITA", "Spano: former professor of Zoology, Genoa University, Genova",
  # McNamara et al. 2015, title page
  234, 1, TRUE,  "United Kingdom", "GBR", "McNamara, Milner-Gulland: Imperial College London, Division of Biology, Ascot",
  234, 2, FALSE, "United Kingdom", "GBR", "McNamara, Rowcliffe, Cowlishaw: Institute of Zoology, Zoological Society of London, London",
  234, 3, FALSE, "Ghana",  "GHA", "Kusimi: University of Ghana, Legon, Accra",
  234, 4, FALSE, "Ghana",  "GHA", "Brenyah: Ghana Wildlife Division, Forestry Commission, Accra",
  # Boertmann et al. 2004, authors' addresses on the last page
  258, 1, TRUE,  "Denmark", "DNK", "Boertmann, Mosbech: National Environmental Research Institute, Department of the Arctic Environment, Roskilde",
  258, 2, FALSE, "Denmark", "DNK", "Lyngs: Copenhagen",
  258, 3, FALSE, "Greenland", "GRL", "Merkel: Greenland Institute of Natural Resources, Nuuk",
  # Martinson 1966, byline on p. 264
  262, 1, TRUE,  "USA",    "USA", "Martinson: Migratory Bird Populations Station, Laurel, MD",
  # Bellrose 1947, byline on p. 105
  383, 1, TRUE,  "USA",    "USA", "Bellrose: Illinois Natural History Survey, Urbana, IL",
  # Fraser 1996, Science for Conservation 31, imprint page (work done under a
  # Department of Conservation contract)
  452, 1, TRUE,  "New Zealand", "NZL", "Fraser: Manaaki Whenua - Landcare Research, Christchurch"
) |>
  mutate(source = "Full text", title_match = NA_character_, corresponding = NA)

stopifnot(!any(manual_affiliation$article_id %in% article_affiliation$article_id),
          all(manual_affiliation$iso3 %in% country_lookup))

article_affiliation <- bind_rows(article_affiliation, manual_affiliation) |>
  select(article_id, source, title_match, address_nr, first_author, corresponding,
         country, iso3, address) |>
  arrange(article_id, address_nr)

cat("Articles with affiliations:", n_distinct(article_affiliation$article_id), "of", nrow(articles), "\n")


# checks
article_affiliation |> filter(is.na(iso3)) |> count(country, sort = TRUE) |> print()
stopifnot(!anyNA(article_affiliation$iso3))

first_author_found <- article_affiliation |>
  group_by(article_id, source) |>
  summarise(found = any(first_author), .groups = "drop")
cat("First author's address found:\n")
first_author_found |> count(source, found) |> print()


# write -------------------------------------------------------------------------

write_csv(article_affiliation, file.path(article_dir, "article_affiliation.csv"))

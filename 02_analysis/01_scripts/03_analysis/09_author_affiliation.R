## ---------------------------
##
## Purpose of script:
##   Compare the territory an article studied with the countries its authors
##   were based in, by the World Bank income group of the studied territory in
##   the publication year:
##     - share of articles with at least one author based in the studied territory
##     - share of articles whose first author was based there
##   with counts and 90% intervals.
##
## Notes:
##   * Inputs: article_territory.csv (05_analysis_datasets.R) and
##     article_affiliation.csv (06_author_affiliations.R).
##   * Main table: articles that studied a single territory. The second table
##     has all articles, one row per article and studied territory.
##   * 90% intervals: the 5% and 95% quantiles of Beta(x + 0.5, n - x + 0.5),
##     the posterior of a proportion (x of n) under a Beta(0.5, 0.5) (Jeffreys)
##     prior.
##   * Affiliations show where the authors were based, not who funded the study.
##
## ---------------------------

options(scipen = 999)

## libraries ---------------------------------------------------------------

require(tidyverse)

## paths -------------------------------------------------------------------

data_dir <- "01_data/02_clean/03_article_data"
out_dir  <- "02_analysis/02_results"

income_levels <- c("High income", "Upper middle income", "Lower middle income", "Low income")

# 90% interval for a proportion of x out of n
ci_lo <- function(x, n) qbeta(0.05, x + 0.5, n - x + 0.5)
ci_hi <- function(x, n) qbeta(0.95, x + 0.5, n - x + 0.5)


## =========================================================================
## STEP 1 — Load and combine
## =========================================================================
# One row per article and studied territory, with the countries of all
# authors and of the first author.

pairs <- read_csv(file.path(data_dir, "article_territory.csv"), show_col_types = FALSE) |>
  add_count(article_id, name = "n_territories")
affiliations <- read_csv(file.path(data_dir, "article_affiliation.csv"), show_col_types = FALSE)

author_countries <- affiliations |>
  group_by(article_id) |>
  summarise(any_iso3   = list(unique(iso3)),
            first_iso3 = list(unique(iso3[first_author])))

pair_check <- pairs |>
  filter(!is.na(income_group)) |>
  inner_join(author_countries, by = "article_id") |>
  mutate(local_any    = map2_lgl(iso3, any_iso3, `%in%`),
         local_first  = map2_lgl(iso3, first_iso3, `%in%`),
         income_group = factor(income_group, levels = income_levels))

cat("Article-territory pairs:", nrow(pairs), "\n")
cat("  without an income group:", sum(is.na(pairs$income_group)), "\n")
cat("  article not found in the database export:",
    sum(!pairs$article_id %in% author_countries$article_id & !is.na(pairs$income_group)), "\n")
cat("  used:", nrow(pair_check), "pairs from", n_distinct(pair_check$article_id), "articles\n")


## =========================================================================
## STEP 2 — Shares with a local author, by income group
## =========================================================================

summarise_local <- function(d) {
  d |>
    group_by(income_group) |>
    summarise(n           = n(),
              territories = n_distinct(territory),
              any_x       = sum(local_any),
              first_x     = sum(local_first),
              .groups     = "drop") |>
    mutate(any_pct   = 100 * any_x / n,
           any_lo    = 100 * ci_lo(any_x, n),
           any_hi    = 100 * ci_hi(any_x, n),
           first_pct = 100 * first_x / n,
           first_lo  = 100 * ci_lo(first_x, n),
           first_hi  = 100 * ci_hi(first_x, n))
}

# readable version: "x/n (pct%, 90% interval)"
format_local <- function(tbl) {
  tbl |>
    transmute(income_group, n, territories,
              any_local   = sprintf("%d/%d (%.0f%%, %.0f-%.0f)", any_x, n, any_pct, any_lo, any_hi),
              first_local = sprintf("%d/%d (%.0f%%, %.0f-%.0f)", first_x, n, first_pct, first_lo, first_hi))
}

table_single <- pair_check |> filter(n_territories == 1) |> summarise_local()
table_all    <- pair_check |> summarise_local()

cat("\n=== Articles that studied a single territory ===\n")
print(format_local(table_single), width = 200)
cat("\n=== All articles (one row per article and studied territory) ===\n")
print(format_local(table_all), width = 200)


## =========================================================================
## STEP 3 — Where the authors were based when none was local
## =========================================================================
# Articles on non-high-income territories without an author based in the
# studied territory: number of articles per affiliation country.

foreign_base <- pair_check |>
  filter(income_group != "High income", !local_any) |>
  distinct(article_id, any_iso3) |>
  unnest(any_iso3) |>
  count(iso3 = any_iso3, sort = TRUE, name = "articles")

cat("\n=== Affiliation countries, non-high-income territories without a local author ===\n")
print(foreign_base, n = 15)


## =========================================================================
## STEP 4 — Save
## =========================================================================

write_csv(table_single, file.path(out_dir, "author_affiliation_single_territory.csv"))
write_csv(table_all, file.path(out_dir, "author_affiliation_all_articles.csv"))
write_csv(foreign_base, file.path(out_dir, "author_affiliation_foreign_base.csv"))

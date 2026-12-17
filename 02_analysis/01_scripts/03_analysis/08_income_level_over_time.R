## ---------------------------
##
## Purpose of script:
##   Fit the income-level-over-time model (Bernoulli logistic: does an article
##   cover any non-high-income territory? ~ year) and check / summarise it:
##     - one model, year as the sole predictor
##     - posterior-predictive p-values checked PER OBSERVATION using a
##       RANDOMISED PIT (for the binary response)
##     - conditional-effects figure: predicted probability over time
##
## Notes:
##   * Uses the Stan model 08_income_level_over_time.stan.
##   * CHANGE (Oct 2026): income groups are now the World Bank classification
##     in the publication year (World Bank historical classification, OGHIST,
##     via articles.csv). Earlier versions used the CURRENT classification for
##     every article (countries_over_time.csv, from WDI(extra = TRUE)), so an
##     article from 1995 on a territory that is high income today counted as
##     high income. The historical classification starts in 1987; earlier
##     articles get the 1987 classification.
##     Effect, checked on the same 503 articles: 16 articles covered a
##     territory that was not high income at publication but is high income
##     now (1 the other way round). Year odds ratio per SD with current
##     classes 0.94 [0.76, 1.15]; with publication-year classes 0.84
##     [0.70, 1.00].
##   * Year is z-scored, so the coefficient is PER STANDARD DEVIATION.
##     Under the logit link exp(b) is an ODDS RATIO.
##   * No territory random effect: the outcome is determined by which
##     territories appear in the article, so a territory-level intercept
##     would be tautological.
##   * prior_set selects the prior block in the Stan file: set 1 is the main
##     model, sets 2 and 3 have narrower and wider slope priors for the
##     sensitivity analysis (STEP 11).
##
## ---------------------------

options(scipen = 999)
set.seed(1234)

## libraries ---------------------------------------------------------------

require(tidyverse)
require(cmdstanr)
require(posterior)
require(bayesplot)
require(loo)

## paths -------------------------------------------------------------------

data_path <- "01_data/02_clean/03_article_data/articles.csv"
stan_path <- "02_analysis/01_scripts/02_stan_models/08_income_level_over_time.stan"
fig_dir <- "02_analysis/03_figures/income_level_over_time"
out_dir <- "01_data/03_output"

PRIOR_SET <- 1L

ci_lo <- function(x) quantile(x, 0.05, names = FALSE)
ci_hi <- function(x) quantile(x, 0.95, names = FALSE)


## =========================================================================
## STEP 1 — Load and prepare the data
## =========================================================================
# Collapse the four-level income variable to binary (any non-high-income
# territory present, yes/no). Z-score year; stash its mean + sd (`ctr`) so
# we can put the conditional-effects x-axis back on the original scale.

df <- read_csv(data_path, show_col_types = FALSE) |>
  filter(!is.na(lowest_income))

df$low_income_present <- as.integer(df$lowest_income != "High income")

z <- function(x) (x - mean(x)) / sd(x)
ctr <- list(
  year = c(mean = mean(df$year), sd = sd(df$year))
)

df$z_year <- z(df$year)


## =========================================================================
## STEP 2 — Assemble the Stan data list
## =========================================================================
# Design matrix has a single column (z_year); the intercept column is
# dropped because the Stan model centers X and carries its own intercept.

Y <- df$low_income_present
X <- model.matrix(~ z_year, data = df)[, -1, drop = FALSE]

stan_data <- list(
  N          = nrow(df),
  Y          = Y,
  K          = ncol(X),
  X          = X,
  Kc         = ncol(X),
  prior_set  = PRIOR_SET,
  prior_only = 0
)


## =========================================================================
## STEP 3 — Compile and sample
## =========================================================================

mod <- cmdstan_model(stan_path)

fit <- mod$sample(
  data            = stan_data,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 2000,
  iter_sampling   = 2000,
  seed            = 1234,
  refresh         = 500
)


## =========================================================================
## STEP 4 — Convergence and parameter summary
## =========================================================================

diag_summary <- fit$diagnostic_summary()

param_summary <- fit$summary(
  variables = c("b", "Intercept", "b_Intercept"),
  mean, median, sd,
  ~ quantile(.x, probs = c(0.05, 0.95)),
  posterior::default_convergence_measures()
)

cat("\n=== Sample ===\n")
cat("N articles:", nrow(df), "\n")
cat("low_income_present (0 / 1):", sum(Y == 0), "/", sum(Y == 1), "\n")
cat("Year range:", paste(range(df$year), collapse = "–"), "\n")
cat("\nIncome breakdown:\n")
print(table(df$lowest_income))
cat("\n=== Convergence diagnostics ===\n"); print(diag_summary)
cat("\n=== Parameter summary (90% CI) ===\n"); print(param_summary)


## =========================================================================
## STEP 5 — Effect sizes: per-SD odds ratio and P(effect < 0)
## =========================================================================
# Under the logit link exp(b) is an odds ratio; because year is z-scored,
# it is the OR per one standard deviation of publication year. prob_neg is
# the posterior probability the effect is negative (i.e. non-high-income
# territories become LESS likely over time).

b_draws <- fit$draws("b", format = "draws_matrix")
colnames(b_draws) <- colnames(X)

or_perSD <- posterior::summarise_draws(exp(b_draws), mean, median, ci_lo, ci_hi)
prob_neg <- colMeans(b_draws < 0)

cat("\n=== Per-SD odds ratio (90% CI) ===\n"); print(or_perSD)
cat("Pr(b < 0):\n"); print(round(prob_neg, 3))


## =========================================================================
## STEP 6 — Prior vs posterior
## =========================================================================

prior_draws <- tibble(value = rnorm(nrow(b_draws), 0, 1))
post_long   <- as_tibble(b_draws) |>
  pivot_longer(everything(), names_to = "predictor", values_to = "value")

p_prior_post <- ggplot(post_long, aes(x = value)) +
  geom_density(data = prior_draws, aes(x = value), colour = "grey40",
               linetype = "dashed") +
  geom_density(colour = "palevioletred", linewidth = 0.7) +
  facet_wrap(~ predictor, scales = "free_y") +
  labs(x = expression(beta ~ "(log-odds per SD)"), y = "Density",
       title = "Prior (dashed) vs posterior (solid) — year coefficient") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "prior_posterior_income.pdf"), p_prior_post,
       width = 12, height = 7, units = "cm")

mcmc_areas(fit$draws("b"))
ggsave(file.path(fig_dir, "mcmc_areas_income.pdf"), width = 10, height = 6, units = "cm")


## =========================================================================
## STEP 7 — LOO (single-model; kept for Pareto-k diagnostics)
## =========================================================================

loo_income <- fit$loo()
cat("\n=== LOO (single model — read the Pareto-k diagnostics, not elpd) ===\n")
print(loo_income)
cat("Observations with Pareto k > 0.7:",
    sum(loo_income$diagnostics$pareto_k > 0.7), "\n")


## =========================================================================
## STEP 8 — Posterior-predictive check: per-observation randomised PIT
## =========================================================================
# For a binary response the naive P(y_rep < y_obs) can only be 0 or 1-mu,
# so ties dominate. The randomised PIT still applies:
#   p_i = P(y_rep < y_i) + U_i * P(y_rep == y_i),   U_i ~ Uniform(0,1)
# and is exactly uniform under a well-calibrated model.

yrep <- fit$draws("y_rep", format = "draws_matrix")
yrep <- matrix(as.integer(yrep), nrow = nrow(yrep), ncol = ncol(yrep))

pit_lower <- colMeans(sweep(yrep, 2, Y, FUN = "<"))
pit_eq    <- colMeans(sweep(yrep, 2, Y, FUN = "=="))
pit       <- pit_lower + runif(nrow(df)) * pit_eq

cat("\n=== Posterior-predictive calibration (randomised PIT) ===\n")
cat("mean(PIT) =", round(mean(pit), 3), " (≈ 0.5 if well calibrated)\n")

p_pit <- ggplot(tibble(pit = pit), aes(x = pit)) +
  geom_histogram(colour = "black", fill = "grey", breaks = seq(0, 1, by = 0.1)) +
  geom_hline(yintercept = nrow(df) / 10, linetype = "dashed", colour = "palevioletred") +
  labs(x = "Randomised PIT p-value", y = "Frequency",
       title = "Posterior-predictive calibration",
       subtitle = "flat = well calibrated; dashed line = uniform expectation") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "pit_histogram_income.pdf"), p_pit,
       width = 14, height = 10, units = "cm")

p_bars <- ppc_bars(Y, yrep) + ggtitle("Observed vs replicated 0/1 counts")
ggsave(file.path(fig_dir, "ppc_bars_income.pdf"), p_bars,
       width = 12, height = 8, units = "cm")


## =========================================================================
## STEP 9 — Conditional effect: predicted probability over time
## =========================================================================
# P(non-high-income territory covered) as a function of year, plotted on
# the original year scale.

int_draws <- fit$draws("Intercept", format = "draws_matrix")
means_z   <- colMeans(X)

pred_prob <- function(z_year) {
  x_new <- z_year - means_z
  eta   <- as.numeric(int_draws[, 1]) + as.numeric(b_draws %*% x_new)
  p     <- plogis(eta)
  tibble(mean = mean(p), lo = ci_lo(p), hi = ci_hi(p))
}

ce_year <- tibble(year = seq(min(df$year), max(df$year), length.out = 80)) |>
  rowwise() |>
  mutate(out = list(pred_prob((year - ctr$year["mean"]) / ctr$year["sd"]))) |>
  unnest(out)

p_ce_year <- ggplot(ce_year, aes(x = year, y = mean)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, fill = "steelblue") +
  geom_line(linewidth = 0.7, colour = "steelblue") +
  geom_rug(data = df, aes(x = year), inherit.aes = FALSE,
           sides = "b", alpha = 0.3, length = unit(0.02, "npc")) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Publication year",
       y = "P(non-high-income territory covered)",
       title = "Predicted probability over time",
       subtitle = "90% credible interval") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "income_year_conditional.pdf"), p_ce_year,
       width = 12, height = 10, units = "cm")
ggsave(file.path(fig_dir, "income_year_conditional.png"), p_ce_year,
       width = 12, height = 10, units = "cm", dpi = 200)


## =========================================================================
## STEP 10 — Save a compact summary object
## =========================================================================

saveRDS(
  list(
    N = nrow(df),
    prior_set = PRIOR_SET,
    Y_table = as.numeric(table(factor(Y, levels = 0:1))),
    income_table = as.numeric(table(df$lowest_income)),
    year_range = range(df$year),
    standardisation = ctr,
    diag_summary = diag_summary,
    param_summary = param_summary,
    or_perSD = or_perSD, prob_neg = prob_neg,
    loo_income = loo_income,
    pit = pit, pit_mean = mean(pit),
    ce_year = ce_year
  ),
  file.path(out_dir, "countries_over_time_summary.rds")
)

cat("\nSaved outputs to:", out_dir, "\n")
cat("Figures:\n"); print(list.files(fig_dir))


## =========================================================================
## STEP 11 — Prior sensitivity analysis
## =========================================================================
# Re-fit with prior sets 2 (narrower slopes) and 3 (wider slopes), then
# overlay the slope posteriors to check that conclusions don't depend on
# prior specification. The model is already compiled from STEP 3.

prior_labels <- c("1: Normal(0,1)", "2: Normal(0,0.5)", "3: Normal(0,2.5)")

sensitivity_draws <- list()
sensitivity_draws[["1: Normal(0,1)"]] <- b_draws

for (ps in 2:3) {
  cat("\n=== Sensitivity: fitting with prior_set =", ps, "===\n")
  stan_data_sens <- stan_data
  stan_data_sens$prior_set <- ps
  
  fit_sens <- mod$sample(
    data            = stan_data_sens,
    chains          = 4,
    parallel_chains = 4,
    iter_warmup     = 2000,
    iter_sampling   = 2000,
    seed            = 1234,
    refresh         = 500
  )
  
  cat("Divergences:", sum(fit_sens$diagnostic_summary()$num_divergent), "\n")
  
  b_sens <- fit_sens$draws("b", format = "draws_matrix")
  colnames(b_sens) <- colnames(X)
  sensitivity_draws[[prior_labels[ps]]] <- b_sens
  
  or_sens <- posterior::summarise_draws(exp(b_sens), mean, median, ci_lo, ci_hi)
  cat("Per-SD odds ratios (prior set", ps, "):\n"); print(or_sens)
}

sens_long <- imap_dfr(sensitivity_draws, function(draws, name) {
  as_tibble(draws) |>
    pivot_longer(everything(), names_to = "predictor", values_to = "value") |>
    mutate(prior_set = name)
}) |>
  mutate(prior_set = factor(prior_set, levels = prior_labels))

main_means <- colMeans(b_draws) |>
  enframe(name = "predictor", value = "main_mean")

p_sensitivity <- ggplot(sens_long, aes(x = value, fill = prior_set)) +
  geom_density(alpha = 0.3) +
  geom_vline(data = main_means, aes(xintercept = main_mean),
             linetype = "dashed", colour = "grey30") +
  facet_wrap(~ predictor, scales = "free") +
  scale_fill_brewer(palette = "Set2", name = "Prior on slopes") +
  labs(x = expression(beta ~ "(log-odds per SD)"), y = "Density",
       title = "Prior sensitivity analysis — year coefficient (income model)",
       subtitle = "Dashed line = prior set 1 posterior mean") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "prior_sensitivity_income.pdf"), p_sensitivity,
       width = 14, height = 10, units = "cm")
ggsave(file.path(fig_dir, "prior_sensitivity_income.png"), p_sensitivity,
       width = 14, height = 10, units = "cm", dpi = 200)

saveRDS(sensitivity_draws, file.path(out_dir, "countries_over_time_sensitivity_draws.rds"))

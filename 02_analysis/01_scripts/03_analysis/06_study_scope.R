## ---------------------------
##
## Purpose of script:
##   Fit the full study-scope model (ordinal 1/2/3 ~ GDP + year + biodiversity,
##   with a country random effect) and check / summarise it:
##     - one model, all three predictors included (no model-vs-model comparison)
##     - posterior-predictive p-values checked per observation, then looked at as
##       a distribution (should be ~Uniform) -- the ordinal analogue of
##       pointwise `mean(y_rep < y_obs)` check, using a randomised pit to deal
##       with the ties that a 3-category response creates.
##     - conditional-effects figures
##
## Notes:
##   * Uses the Stan model 06_study_scope.stan, which selects priors via the
##     `prior_set` data variable: set 1 is the main model, sets 2 and 3 have
##     narrower and wider slope priors for the sensitivity analysis (STEP 12).
##   * Predictors are z-scored, so coefficients come out per standard deviation.
##   * GDP is matched to the publication year. The GDP series starts in 1990, so
##     articles published before 1990 get the 1990 value (21 articles here);
##     earlier versions left them out. These articles drive the year effect:
##     without them the year odds ratio is 0.88 [0.74, 1.05] instead of 0.82
##     [0.68, 0.96] (checked 2026-10-22).
##
## ---------------------------

options(scipen = 999)   # non-scientific notation
set.seed(1234)

## libraries ---------------------------------------------------------------

require(tidyverse)
require(cmdstanr)
require(posterior)
require(bayesplot)
require(loo)
require(extrafont)

## paths -------------------------------------------------------------------

data_path <- "01_data/02_clean/03_article_data/articles.csv"
stan_path <- "02_analysis/01_scripts/02_stan_models/06_study_scope.stan"
fig_dir <- "02_analysis/03_figures/study_scope"
out_dir <- "01_data/03_output"

# which prior block in the Stan file to use (see Notes above)
PRIOR_SET <- 1L

# small helpers for 90% credible intervals (project convention)
ci_lo <- function(x) quantile(x, 0.05, names = FALSE)
ci_hi <- function(x) quantile(x, 0.95, names = FALSE)


## =========================================================================
## STEP 1 — Load and prepare the data
## =========================================================================
# Keep articles with the covariates we need, make scope an ordered factor, and
# z-score the three predictors. We stash each predictor's mean + sd (`ctr`) so we
# can put the conditional-effects x-axes back on their original scales later.

df <- read_csv(data_path, show_col_types = FALSE) |>
  filter(!is.na(avg_gdp), !is.na(avg_bio), n_countries >= 1)

df$scope <- factor(df$scope, levels = c(1, 2, 3), ordered = TRUE)

z <- function(x) (x - mean(x)) / sd(x)
ctr <- list(
  gdp  = c(mean = mean(df$avg_gdp), sd = sd(df$avg_gdp)),
  year = c(mean = mean(df$year),    sd = sd(df$year)),
  bio  = c(mean = mean(df$avg_bio), sd = sd(df$avg_bio))
)

df$z_gdp  <- z(df$avg_gdp)
df$z_year <- z(df$year)
df$z_bio  <- z(df$avg_bio)


## =========================================================================
## STEP 2 — Build the ragged country index
## =========================================================================
# An article can cover several territories, so the country random effect is
# averaged across an article's territories. Stan needs this as flattened arrays:
# for article n, its territories live in country_idx[country_start[n]:country_end[n]].

country_lists    <- lapply(strsplit(df$countries, ",", fixed = TRUE), trimws)
all_countries    <- sort(unique(unlist(country_lists)))
N_countries      <- length(all_countries)

country_idx_list <- lapply(country_lists, \(x) match(x, all_countries))
country_idx      <- unlist(country_idx_list)
lengths_n        <- lengths(country_idx_list)
country_end      <- cumsum(lengths_n)
country_start    <- country_end - lengths_n + 1L

stopifnot(all(lengths_n >= 1),
          length(country_idx) == sum(lengths_n),
          all(!is.na(country_idx)))


## =========================================================================
## STEP 3 — Assemble the Stan data list
## =========================================================================
# Design matrix columns are z_gdp, z_year, z_bio (drop the intercept column; the
# Stan model centers X and carries its own thresholds). prior_set selects the
# prior block inside the Stan file.

Y <- as.integer(df$scope)
X <- model.matrix(~ z_gdp + z_year + z_bio, data = df)[, -1, drop = FALSE]

stan_data <- list(
  N                 = nrow(df),
  Y                 = Y,
  nthres            = length(levels(df$scope)) - 1L,
  K                 = ncol(X),
  X                 = X,
  Kc                = ncol(X),
  N_countries       = N_countries,
  N_country_entries = length(country_idx),
  country_idx       = country_idx,
  country_start     = country_start,
  country_end       = country_end,
  prior_set         = PRIOR_SET,
  prior_only        = 0
)


## =========================================================================
## STEP 4 — Compile and sample
## =========================================================================

mod <- cmdstan_model(stan_path)

fit <- mod$sample(
  data            = stan_data,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 2000,
  iter_sampling   = 2000,
  seed            = 1233,
  adapt_delta     = 0.95,
  refresh         = 500
)


## =========================================================================
## STEP 5 — Convergence and parameter summary
## =========================================================================

diag_summary <- fit$diagnostic_summary()

param_summary <- fit$summary(
  variables = c("b", "Intercept", "b_Intercept", "sd_country"),
  mean, median, sd,
  ~ quantile(.x, probs = c(0.05, 0.95)),
  posterior::default_convergence_measures()
)

cat("\n=== Sample ===\n")
cat("N articles:", nrow(df), " N territories:", N_countries, "\n")
cat("Scope counts (1/2/3):", paste(as.numeric(table(df$scope)), collapse = " / "), "\n")
cat("\n=== Convergence diagnostics ===\n"); print(diag_summary)
cat("\n=== Parameter summary (90% CI) ===\n"); print(param_summary)


## =========================================================================
## STEP 6 — Effect sizes: per-SD odds ratios and P(effect > 0)
## =========================================================================
# Under the logit link exp(b) is an odds ratio; because predictors are z-scored,
# it is the OR per one standard deviation of that predictor. prob_pos is the
# posterior probability the effect is positive (raises the odds of higher scope).

b_draws <- fit$draws("b", format = "draws_matrix")
colnames(b_draws) <- colnames(X)                    # z_gdp, z_year, z_bio

or_perSD <- posterior::summarise_draws(exp(b_draws), mean, median, ci_lo, ci_hi)
prob_pos <- colMeans(b_draws > 0)

cat("\n=== Per-SD odds ratios (90% CI) ===\n"); print(or_perSD)
cat("Pr(b > 0):\n"); print(round(prob_pos, 3))


## =========================================================================
## STEP 6b — Collinearity: variance inflation factors
## =========================================================================
# VIF from the predictor columns (data) and from the correlation of the slope
# draws (posterior); the posterior version also includes what the country
# random effect does to the slopes. diag(solve(cor(.))) is the formula
# car::vif() uses.

data_vif <- diag(solve(cor(X)))
post_vif <- diag(solve(cor(b_draws)))

cat("\n=== Collinearity ===\n")
cat("Correlation of predictors:\n"); print(round(cor(X), 2))
cat("Correlation of slope draws:\n"); print(round(cor(b_draws), 2))
cat("VIF:\n"); print(round(rbind(data = data_vif, posterior = post_vif), 2))


## =========================================================================
## STEP 7 — Prior vs posterior (one panel per coefficient)
## =========================================================================
# Under prior_set 1 the coefficient prior is normal(0, 1). Overlay it against
# each posterior to see how much the data moved each effect.

prior_draws <- tibble(value = rnorm(nrow(b_draws), 0, 1))
post_long   <- as_tibble(b_draws) |>
  pivot_longer(everything(), names_to = "predictor", values_to = "value")

p_prior_post <- ggplot(post_long, aes(x = value)) +
  geom_density(data = prior_draws, aes(x = value), colour = "grey40",
               linetype = "dashed") +
  geom_density(colour = "palevioletred", linewidth = 0.7) +
  facet_wrap(~ predictor, scales = "free_y") +
  labs(x = expression(beta ~ "(log-odds per SD)"), y = "Density",
       title = "Prior (dashed) vs posterior (solid) — scope coefficients") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "prior_posterior_scope.pdf"), p_prior_post,
       width = 16, height = 7, units = "cm")

# a couple of standard MCMC diagnostics-as-plots
mcmc_areas(fit$draws(c("b", "sd_country")))
ggsave(file.path(fig_dir, "mcmc_areas_scope.pdf"), width = 14, height = 10, units = "cm")


## =========================================================================
## STEP 8 — LOO (single-model; kept for Pareto-k diagnostics)
## =========================================================================
# We are not comparing models here, so the elpd number is not interpretable on
# its own. We keep the loo object for its Pareto-k values, which flag influential
# / hard-to-predict observations and unreliable PSIS approximations.

loo_scope <- fit$loo()
cat("\n=== LOO (single model — read the Pareto-k diagnostics, not elpd) ===\n")
print(loo_scope)
cat("Observations with Pareto k > 0.7:",
    sum(loo_scope$diagnostics$pareto_k > 0.7), "\n")


## =========================================================================
## STEP 9 — Posterior-predictive check: per-observation randomised PIT
## =========================================================================
# For each observation, locate the observed value inside its own
# posterior-predictive distribution (a p-value), then check that these p-values
# are ~Uniform(0,1) across observations. For continuous length response
# mean(y_rep < y_obs) is used. Scope is ordinal with only 3 categories, so that
# statistic is dominated by ties and cannot be uniform. The fix is a RANDOMISED
# PIT:  p_i = P(y_rep < y_i) + U_i * P(y_rep = y_i),  U_i ~ Uniform(0,1),
# which IS uniform under a well-calibrated model. (See Czado paper)
#
# The Stan model now returns posterior-predictive replicates directly (y_rep in
# generated quantities), so we just pull them as a draws x observations matrix.
# Columns are y_rep[1..N], in the same order as the data / Y.

yrep <- fit$draws("y_rep", format = "draws_matrix")
yrep <- matrix(as.integer(yrep), nrow = nrow(yrep), ncol = ncol(yrep))

# randomised PIT p-value per observation
pit_lower <- colMeans(sweep(yrep, 2, Y, FUN = "<"))     # P(y_rep < y_obs)
pit_eq    <- colMeans(sweep(yrep, 2, Y, FUN = "=="))    # P(y_rep = y_obs)
pit       <- pit_lower + runif(nrow(df)) * pit_eq

cat("\n=== Posterior-predictive calibration (randomised PIT) ===\n")
cat("mean(PIT) =", round(mean(pit), 3), " (≈ 0.5 if well calibrated)\n")

# calibration histogram — should look flat/uniform
p_pit <- ggplot(tibble(pit = pit), aes(x = pit)) +
  geom_histogram(colour = "black", fill = "grey", breaks = seq(0, 1, by = 0.1)) +
  geom_hline(yintercept = nrow(df) / 10, linetype = "dashed", colour = "palevioletred") +
  labs(x = "Randomised PIT p-value", y = "Frequency",
       title = "Posterior-predictive calibration",
       subtitle = "flat = well calibrated; dashed line = uniform expectation") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "pit_histogram_scope.pdf"), p_pit,
       width = 14, height = 10, units = "cm")

# a visual overall check too: observed vs replicated category counts
p_bars <- ppc_bars(Y, yrep) + ggtitle("Observed vs replicated scope counts")
ggsave(file.path(fig_dir, "ppc_bars_scope.pdf"), p_bars,
       width = 12, height = 8, units = "cm")


## =========================================================================
## STEP 10 — Conditional effects
## =========================================================================
# P(scope = k) as a function of one predictor, with the other two held at their
# means and the country random effect marginalised to zero (an "average
# territory"). Predictors enter the model as z-scores, so we build each grid on
# the ORIGINAL scale, convert to z for prediction, and label the x-axis in
# original units.

int_draws <- fit$draws("Intercept", format = "draws_matrix")   # 8000 x 2
means_z   <- colMeans(X)                                        # ~0 (z-scored)

# category probabilities at a given (z_gdp, z_year, z_bio), across all draws
pred_scope <- function(z_gdp, z_year, z_bio) {
  x_new <- c(z_gdp, z_year, z_bio) - means_z
  mu <- as.numeric(b_draws %*% x_new)                          # country effect = 0
  p1 <- plogis(as.numeric(int_draws[, 1]) - mu)
  p3 <- 1 - plogis(as.numeric(int_draws[, 2]) - mu)
  p2 <- 1 - p1 - p3
  tibble(
    p1_mean = mean(p1), p1_lo = ci_lo(p1), p1_hi = ci_hi(p1),
    p2_mean = mean(p2), p2_lo = ci_lo(p2), p2_hi = ci_hi(p2),
    p3_mean = mean(p3), p3_lo = ci_lo(p3), p3_hi = ci_hi(p3)
  )
}

to_long <- function(tbl, xname) {
  tbl |>
    unnest(out) |>
    pivot_longer(cols = -all_of(xname),
                 names_to = c("category", ".value"),
                 names_pattern = "p(\\d)_(.+)")
}

# --- biodiversity (GDP, year at means) ---
ce_bio <- tibble(avg_bio = seq(min(df$avg_bio), max(df$avg_bio), length.out = 80)) |>
  rowwise() |>
  mutate(out = list(pred_scope(0, 0, (avg_bio - ctr$bio["mean"]) / ctr$bio["sd"]))) |>
  to_long("avg_bio")

# --- GDP, plotted in 10k PPP$ (biodiversity, year at means) ---
ce_gdp <- tibble(gdp_10k = seq(min(df$avg_gdp), max(df$avg_gdp), length.out = 80) / 1e4) |>
  rowwise() |>
  mutate(out = list(pred_scope((gdp_10k * 1e4 - ctr$gdp["mean"]) / ctr$gdp["sd"], 0, 0))) |>
  to_long("gdp_10k")

# --- year (GDP, biodiversity at means) ---
ce_year <- tibble(year = seq(min(df$year), max(df$year), length.out = 80)) |>
  rowwise() |>
  mutate(out = list(pred_scope(0, (year - ctr$year["mean"]) / ctr$year["sd"], 0))) |>
  to_long("year")

# plot helper: three category curves with 90% ribbons + raw data rug
ce_plot <- function(dat, xvar, xlab, title, subtitle, rawx) {
  ggplot(dat, aes(x = .data[[xvar]], y = mean, colour = category, fill = category)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, colour = NA) +
    geom_line(linewidth = 0.7) +
    geom_rug(data = df, aes(x = {{ rawx }}), inherit.aes = FALSE,
             sides = "b", alpha = 0.3, length = unit(0.02, "npc")) +
    scale_colour_brewer(palette = "Dark2", name = "Scope") +
    scale_fill_brewer(palette  = "Dark2", name = "Scope") +
    labs(x = xlab, y = "P(scope = k)", title = title, subtitle = subtitle) +
    theme_minimal(base_size = 10)
}

p_scope_bio  <- ce_plot(ce_bio,  "avg_bio", "Biodiversity (avg_bio)",
                        "Scope ~ biodiversity", "GDP & year at sample means", avg_bio)
p_scope_gdp  <- ce_plot(ce_gdp,  "gdp_10k", "GDP per capita (10k PPP $)",
                        "Scope ~ GDP", "biodiversity & year at sample means", avg_gdp / 1e4)
p_scope_year <- ce_plot(ce_year, "year",    "Publication year",
                        "Scope ~ year", "GDP & biodiversity at sample means", year)

for (nm in c("bio", "gdp", "year")) {
  p <- get(paste0("p_scope_", nm))
  ggsave(file.path(fig_dir, paste0("scope_", nm, "_conditional.pdf")), p,
         width = 12, height = 10, units = "cm")
  ggsave(file.path(fig_dir, paste0("scope_", nm, "_conditional.png")), p,
         width = 12, height = 10, units = "cm", dpi = 200)
}

# p_scope_bio article version
article_scope_bio <- ggplot(ce_bio, aes(x = .data[["avg_bio"]], y = mean, colour = category, fill = category)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, colour = NA) +
  geom_line(linewidth = 0.7) +
  geom_rug(data = df, aes(x = avg_bio), inherit.aes = FALSE,
           sides = "b", alpha = 0.3, length = unit(0.02, "npc")) +
  scale_colour_brewer(palette = "Dark2", name = "Scope") +
  scale_fill_brewer(palette  = "Dark2", name = "Scope") +
  labs(x = "Biodiversity score", y = "P(scope = k)") +
  theme_minimal(base_size = 10) +
  theme(text = element_text(family = "serif"))

ggsave(file.path(fig_dir, "article_scope_bio.pdf"), article_scope_bio,
       width = 12, height = 10, units = "cm")


article_scope_bio <- ggplot(ce_bio, aes(x = .data[["avg_bio"]], y = mean, colour = category, fill = category)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.50, colour = NA) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(values = c("#92D09A", "#252F2E", "#7E9CD1"),
                      aesthetics = c("colour", "fill"), 
                      name = "Scope") +
  #scale_fill_brewer(palette  = "Dark2", name = "Scope") +
  labs(x = "Biodiversity score", y = "Probability of scope (1, 2, or 3)") +
  theme_minimal(base_size = 10) +
  theme(text = element_text(size = 28, family = "serif"),
        panel.background = element_rect(fill='transparent'), #transparent panel bg
        plot.background = element_rect(fill='transparent', color=NA))

article_scope_bio 

ggsave(file.path("99_misc/article_scope_bio.png"), article_scope_bio,
       width = 50, height = 25, units = "cm", dpi = 500)


## =========================================================================
## STEP 11 — Save a compact summary object
## =========================================================================

saveRDS(
  list(
    N = nrow(df), N_countries = N_countries,
    prior_set = PRIOR_SET,
    scope_table = as.numeric(table(df$scope)),
    standardisation = ctr,
    diag_summary = diag_summary,
    param_summary = param_summary,
    or_perSD = or_perSD, prob_pos = prob_pos,
    data_vif = data_vif, post_vif = post_vif,
    loo_scope = loo_scope,
    pit = pit, pit_mean = mean(pit),
    ce_bio = ce_bio, ce_gdp = ce_gdp, ce_year = ce_year
  ),
  file.path(out_dir, "study_scope_summary.rds")
)

cat("\nSaved outputs to:", out_dir, "\n")
cat("Figures:\n"); print(list.files(fig_dir))



## =========================================================================
## STEP 12 — Prior sensitivity analysis
## =========================================================================
# Re-fit with prior sets 2 (narrower slopes) and 3 (wider slopes), then
# overlay the slope posteriors to check that conclusions don't depend on
# prior specification. The model is already compiled from STEP 4.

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
    adapt_delta     = 0.95,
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
       title = "Prior sensitivity analysis — scope coefficients",
       subtitle = "Dashed line = prior set 1 posterior mean") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "prior_sensitivity_scope.pdf"), p_sensitivity,
       width = 18, height = 10, units = "cm")
ggsave(file.path(fig_dir, "prior_sensitivity_scope.png"), p_sensitivity,
       width = 18, height = 10, units = "cm", dpi = 200)

saveRDS(sensitivity_draws, file.path(out_dir, "scope_sensitivity_draws.rds"))


## ---------------------------
##
## Purpose of script:
##   Fit the FULL study-complexity model (beta-binomial k of 8 ~ GDP + year +
##   biodiversity, with a country random effect) and check / summary:
##     - one model, all three predictors included (no model-vs-model comparison)
##     - posterior-predictive p-values checked PER OBSERVATION, then looked at as
##       a distribution (should be ~Uniform) -- the count analogue of her
##       pointwise `mean(y_rep < y_obs)` check, using a RANDOMISED PIT to deal
##       with the ties that a discrete (0..8) response creates.
##     - conditional-effects figures like the earlier scope script, here on the
##       expected complexity score E[k] = K_max * inv_logit(eta).
##
## Notes:
##   * Uses the Stan model 07_model_complexity.stan, which selects priors via
##     the `prior_set` data variable: set 1 is the main model, sets 2 and 3 have
##     narrower and wider slope priors for the sensitivity analysis (STEP 12).
##   * Predictors are z-scored, so coefficients come out PER STANDARD DEVIATION.
##     Under the logit link exp(b) is an ODDS RATIO (per-component), not a rate
##     ratio.
##   * GDP is matched to the publication year. The GDP series starts in 1990, so
##     articles published before 1990 get the 1990 value (8 articles here);
##     earlier versions left them out.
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
stan_path <- "02_analysis/01_scripts/02_stan_models/07_model_complexity.stan"
fig_dir <- "02_analysis/03_figures/model_complexity"
out_dir <- "01_data/03_output"

# which prior block in the Stan file to use (see Notes above)
PRIOR_SET <- 1L

# number of analytical components (beta-binomial trials), NOT max(Y)
K_max <- 8L

# small helpers for 90% credible intervals (project convention)
ci_lo <- function(x) quantile(x, 0.05, names = FALSE)
ci_hi <- function(x) quantile(x, 0.95, names = FALSE)


## =========================================================================
## STEP 1 — Load and prepare the data
## =========================================================================
# Keep articles that report a bag estimate and have the covariates we need, then
# z-score the three predictors. We stash each predictor's mean + sd (`ctr`) so we
# can put the conditional-effects x-axes back on their original scales later.

df <- read_csv(data_path, show_col_types = FALSE) |>
  filter(bag_estimation == "Y", !is.na(avg_gdp), !is.na(avg_bio), n_countries >= 1)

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
# Stan model centers X and carries its own intercept). prior_set selects the
# prior block inside the Stan file.

Y <- as.integer(df$complexity)
X <- model.matrix(~ z_gdp + z_year + z_bio, data = df)[, -1, drop = FALSE]

stan_data <- list(
  N                 = nrow(df),
  K_max             = K_max,
  Y                 = Y,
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
  seed            = 1234,
  refresh         = 500,
  adapt_delta     = 0.99
)


## =========================================================================
## STEP 5 — Convergence and parameter summary
## =========================================================================

diag_summary <- fit$diagnostic_summary()

param_summary <- fit$summary(
  variables = c("b", "Intercept", "b_Intercept", "phi", "sd_country"),
  mean, median, sd,
  ~ quantile(.x, probs = c(0.05, 0.95)),
  posterior::default_convergence_measures()
)

cat("\n=== Sample ===\n")
cat("N articles:", nrow(df), " N territories:", N_countries, " K_max:", K_max, "\n")
cat("Complexity counts (0..8):",
    paste(as.numeric(table(factor(Y, levels = 0:K_max))), collapse = " / "), "\n")
cat("\n=== Convergence diagnostics ===\n"); print(diag_summary)
cat("\n=== Parameter summary (90% CI) ===\n"); print(param_summary)

# b[1] = z_gdp, b[2] = z_year, b[3] = z_bio logit scale
# phi = beta-binomial precision parameter, above ~20 would mean plain binomial and no overdispersion




## =========================================================================
## STEP 6 — Effect sizes: per-SD odds ratios and P(effect > 0)
## =========================================================================
# Under the logit link exp(b) is a (per-component) odds ratio; because predictors
# are z-scored, it is the OR per one standard deviation of that predictor.
# prob_pos is the posterior probability the effect is positive (raises the odds a
# component is present, i.e. a higher expected complexity score).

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
       title = "Prior (dashed) vs posterior (solid) — complexity coefficients") +
  theme_minimal(base_size = 10)

ggsave(file.path(fig_dir, "prior_posterior_complexity.pdf"), p_prior_post,
       width = 16, height = 7, units = "cm")

# a couple of standard MCMC diagnostics-as-plots
mcmc_areas(fit$draws(c("b", "phi", "sd_country")))
ggsave(file.path(fig_dir, "mcmc_areas_complexity.pdf"), width = 14, height = 10, units = "cm")


## =========================================================================
## STEP 8 — LOO (single-model; kept for Pareto-k diagnostics)
## =========================================================================
# We are not comparing models here, so the elpd number is not interpretable on
# its own. We keep the loo object for its Pareto-k values, which flag influential
# / hard-to-predict observations and unreliable PSIS approximations.

loo_complexity <- fit$loo()
cat("\n=== LOO (single model — read the Pareto-k diagnostics, not elpd) ===\n")
print(loo_complexity)
cat("Observations with Pareto k > 0.7:",
    sum(loo_complexity$diagnostics$pareto_k > 0.7), "\n")


## =========================================================================
## STEP 9 — Posterior-predictive check: per-observation randomised PIT
## =========================================================================
# For each observation, locate the observed value inside its own
# posterior-predictive distribution (a p-value), then check that these p-values
# are ~Uniform(0,1) across observations. For continuous length response
# mean(y_rep < y_obs) is used. Complexity is a bounded count (0..8), so that
# statistic is dominated by ties and cannot be uniform. The fix is a RANDOMISED
# PIT:  p_i = P(y_rep < y_i) + U_i * P(y_rep = y_i),  U_i ~ Uniform(0,1),
# which IS uniform under a well-calibrated model.
#
# The Stan model returns posterior-predictive replicates directly (y_rep in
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

ggsave(file.path(fig_dir, "pit_histogram_complexity.pdf"), p_pit,
       width = 14, height = 10, units = "cm")

# a visual overall check too: observed vs replicated complexity counts
p_bars <- ppc_bars(Y, yrep) + ggtitle("Observed vs replicated complexity counts")
ggsave(file.path(fig_dir, "ppc_bars_complexity.pdf"), p_bars,
       width = 12, height = 8, units = "cm")


## =========================================================================
## STEP 10 — Conditional effects
## =========================================================================
# Expected complexity score E[k] = K_max * inv_logit(eta) as a function of one
# predictor, with the other two held at their means and the country random effect
# marginalised to zero (an "average territory"). Predictors enter the model as
# z-scores, so we build each grid on the ORIGINAL scale, convert to z for
# prediction, and label the x-axis in original units.

int_draws <- fit$draws("Intercept", format = "draws_matrix")   # 8000 x 1
means_z   <- colMeans(X)                                        # ~0 (z-scored)

# expected complexity at a given (z_gdp, z_year, z_bio), across all draws
pred_complexity <- function(z_gdp, z_year, z_bio) {
  x_new <- c(z_gdp, z_year, z_bio) - means_z
  eta   <- as.numeric(int_draws[, 1]) + as.numeric(b_draws %*% x_new)  # country effect = 0
  ek    <- K_max * plogis(eta)
  tibble(mean = mean(ek), lo = ci_lo(ek), hi = ci_hi(ek))
}

# --- biodiversity (GDP, year at means) ---
ce_bio <- tibble(avg_bio = seq(min(df$avg_bio), max(df$avg_bio), length.out = 80)) |>
  rowwise() |>
  mutate(out = list(pred_complexity(0, 0, (avg_bio - ctr$bio["mean"]) / ctr$bio["sd"]))) |>
  unnest(out)

# --- GDP, plotted in 10k PPP$ (biodiversity, year at means) ---
ce_gdp <- tibble(gdp_10k = seq(min(df$avg_gdp), max(df$avg_gdp), length.out = 80) / 1e4) |>
  rowwise() |>
  mutate(out = list(pred_complexity((gdp_10k * 1e4 - ctr$gdp["mean"]) / ctr$gdp["sd"], 0, 0))) |>
  unnest(out)

# --- year (GDP, biodiversity at means) ---
ce_year <- tibble(year = seq(min(df$year), max(df$year), length.out = 80)) |>
  rowwise() |>
  mutate(out = list(pred_complexity(0, (year - ctr$year["mean"]) / ctr$year["sd"], 0))) |>
  unnest(out)

# plot helper: expected-complexity curve with 90% ribbon + raw data rug
ce_plot <- function(dat, xvar, xlab, title, subtitle, rawx) {
  ggplot(dat, aes(x = .data[[xvar]], y = mean)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, fill = "steelblue") +
    geom_line(linewidth = 0.7, colour = "steelblue") +
    geom_rug(data = df, aes(x = {{ rawx }}), inherit.aes = FALSE,
             sides = "b", alpha = 0.3, length = unit(0.02, "npc")) +
    coord_cartesian(ylim = c(0, K_max)) +
    labs(x = xlab, y = "Expected complexity (k of 8)", title = title, subtitle = subtitle) +
    theme_minimal(base_size = 10)
}

p_cx_bio  <- ce_plot(ce_bio,  "avg_bio", "Biodiversity (avg_bio)",
                     "Complexity ~ biodiversity", "GDP & year at sample means", avg_bio)
p_cx_gdp  <- ce_plot(ce_gdp,  "gdp_10k", "GDP per capita (10k PPP $)",
                     "Complexity ~ GDP", "biodiversity & year at sample means", avg_gdp / 1e4)
p_cx_year <- ce_plot(ce_year, "year",    "Publication year",
                     "Complexity ~ year", "GDP & biodiversity at sample means", year)

for (nm in c("bio", "gdp", "year")) {
  p <- get(paste0("p_cx_", nm))
  ggsave(file.path(fig_dir, paste0("complexity_", nm, "_conditional.pdf")), p,
         width = 12, height = 10, units = "cm")
  ggsave(file.path(fig_dir, paste0("complexity_", nm, "_conditional.png")), p,
         width = 12, height = 10, units = "cm", dpi = 200)
}

# p_complexity_gdp article version
article_complexity_gdp <- ggplot(ce_gdp, aes(x = .data[["gdp_10k"]], y = mean)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.20, fill = "steelblue") +
  geom_line(linewidth = 0.7, colour = "steelblue") +
  geom_rug(data = df, aes(x = avg_gdp / 1e4), inherit.aes = FALSE,
           sides = "b", alpha = 0.3, length = unit(0.02, "npc")) +
  coord_cartesian(ylim = c(0, K_max)) +
  labs(x = "GDP per capita (10k PPP $)", y = "Expected complexity score") +
  theme_minimal(base_size = 10) +
  theme(text = element_text(family = "serif"))

ggsave(file.path(fig_dir, "article_complexity_gdp.pdf"), article_complexity_gdp,
       width = 12, height = 10, units = "cm")


## =========================================================================
## STEP 11 — Save a compact summary object
## =========================================================================

saveRDS(
  list(
    N = nrow(df), N_countries = N_countries, K_max = K_max,
    prior_set = PRIOR_SET,
    complexity_table = as.numeric(table(factor(Y, levels = 0:K_max))),
    standardisation = ctr,
    diag_summary = diag_summary,
    param_summary = param_summary,
    or_perSD = or_perSD, prob_pos = prob_pos,
    data_vif = data_vif, post_vif = post_vif,
    loo_complexity = loo_complexity,
    pit = pit, pit_mean = mean(pit),
    ce_bio = ce_bio, ce_gdp = ce_gdp, ce_year = ce_year
  ),
  file.path(out_dir, "model_complexity_summary.rds")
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
    adapt_delta     = 0.99,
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
       title = "Prior sensitivity analysis — complexity coefficients",
       subtitle = "Dashed line = prior set 1 posterior mean") +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")

ggsave(file.path(fig_dir, "prior_sensitivity_complexity.pdf"), p_sensitivity,
       width = 18, height = 10, units = "cm")
ggsave(file.path(fig_dir, "prior_sensitivity_complexity.png"), p_sensitivity,
       width = 18, height = 10, units = "cm", dpi = 200)

saveRDS(sensitivity_draws, file.path(out_dir, "model_complexity_sensitivity_draws.rds"))


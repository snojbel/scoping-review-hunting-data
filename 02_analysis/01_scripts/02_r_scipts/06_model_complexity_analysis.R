# Negative binomial model: complexity ~ GDP + year + (1 | country, averaged per paper)
# Fitted with cmdstanr directly, using a custom Stan file with a country
# random effect that averages effects across multiple countries per observation.

library(cmdstanr)
library(posterior)
library(bayesplot)
library(tidyverse)

options(scipen = 999)


# data prep ---------------------------------------------------------------

df <- read_csv("01_data/02_clean/03_article_data/scope_complexity_gdp.csv") |>
  filter(bag_estimation == "Y", !is.na(avg_gdp), n_countries >= 1)

table(df$complexity)

df$gdp_10k <- df$avg_gdp / 10000
df$year_0 <- df$year - min(df$year)



# plots -------------------------------------------------------------------

# complexity vs gdp
ggplot(df, aes(x = factor(complexity), y = gdp_10k)) +
  geom_violin(fill = "darkgreen", colour = "black") +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  labs(
    x = "Complexity score",
    y = "GDP per capita (PPP, constant int. $)"
  ) +
  theme_minimal()


# complexity over time
ggplot(df, aes(x = year, fill = factor(complexity))) +
  geom_histogram(position = "fill", bins = 35) +
  labs(
    x = "Year",
    y = "Proportion",
    fill = "Complexity score",
    title = "Complexity score distribution over time"
  ) +
  theme_minimal()

# gdp over time
ggplot(df, aes(x = year, y = gdp_10k)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", colour = "steelblue", se = TRUE) +
  labs(
    x = "Year",
    y = "GDP per capita (PPP, constant int. $)"
  ) +
  theme_minimal()


# build ragged country index ----------------------------------------------

# parse the comma-separated country strings into lists of countries
country_lists <- strsplit(df$countries, ",", fixed = TRUE)
country_lists <- lapply(country_lists, trimws)  # safety: strip any whitespace

# unique country dictionary
all_countries <- sort(unique(unlist(country_lists)))
N_countries   <- length(all_countries)

# map each country name to its integer id, then flatten
country_idx_list <- lapply(country_lists, \(x) match(x, all_countries))
country_idx      <- unlist(country_idx_list)

# per-observation start/end positions into the flat country_idx vector
lengths_n     <- lengths(country_idx_list)
country_end   <- cumsum(lengths_n)
country_start <- country_end - lengths_n + 1L

# sanity checks
stopifnot(
  all(lengths_n >= 1),                        # every paper has at least one country
  length(country_idx) == sum(lengths_n),      # flat vector length matches
  all(!is.na(country_idx))                    # no unmatched country names
)


# assemble Stan data ------------------------------------------------------

# design matrix (drop intercept — the Stan model has its own Intercept parameter)
X_full <- model.matrix(~ gdp_10k + year_0, data = df)
X      <- X_full[, -1, drop = FALSE]

stan_data <- list(
  N                 = nrow(df),
  Y                 = as.integer(df$complexity),  # integer 0-7, not a factor
  K                 = ncol(X),
  X                 = X,
  Kc                = ncol(X),
  N_countries       = N_countries,
  N_country_entries = length(country_idx),
  country_idx       = country_idx,
  country_start     = country_start,
  country_end       = country_end,
  prior_only        = 0
)


# compile and fit ---------------------------------------------------------

mod <- cmdstan_model("02_analysis/01_scripts/02_stan_models/06_study_complexity.stan")

fit <- mod$sample(
  data            = stan_data,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 2000,
  iter_sampling   = 2000,
  seed            = 1234
  # adapt_delta = 0.95, max_treedepth = 15  # raise if you get divergences
)



# output ------------------------------------------------------------------

# summary of main parameters
fit$summary(variables = c("b", "Intercept", "b_Intercept", "shape", "sd_country"))

# trace plots
mcmc_trace(fit$draws(c("b", "Intercept", "shape", "sd_country")))

# convergence diagnostics
fit$diagnostic_summary()

# rate ratios for the population-level coefficients
# exp(b) = multiplicative change in expected complexity per unit change in predictor
b_draws <- fit$draws("b", format = "draws_matrix")
colnames(b_draws) <- colnames(X)
rr_summary <- posterior::summarise_draws(
  exp(b_draws),
  mean, median, ~quantile(.x, probs = c(0.025, 0.975))
)
print(rr_summary)

# country effects — caterpillar plot
r_country_draws <- fit$draws("r_country", format = "draws_matrix")
colnames(r_country_draws) <- all_countries
country_summary <- posterior::summarise_draws(
  r_country_draws,
  mean, ~quantile(.x, probs = c(0.025, 0.975))
)
country_summary |>
  mutate(variable = fct_reorder(variable, mean)) |>
  ggplot(aes(x = mean, y = variable)) +
  geom_point() +
  geom_errorbarh(aes(xmin = `2.5%`, xmax = `97.5%`), height = 0) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Country random effect (log scale)", y = NULL) +
  theme_minimal()


# posterior-predictive check -----------------------------------------------

b_mat         <- fit$draws("b",         format = "draws_matrix")
int_draws     <- fit$draws("Intercept", format = "draws_matrix")
shape_draws   <- fit$draws("shape",     format = "draws_matrix")
r_country_mat <- fit$draws("r_country", format = "draws_matrix")

# centre X the same way Stan does internally
Xc <- scale(X, center = TRUE, scale = FALSE)

# thin to 100 replicate datasets
n_rep <- 100
idx   <- sample.int(nrow(b_mat), n_rep)

Y <- as.integer(df$complexity)

yrep <- matrix(NA_integer_, nrow = n_rep, ncol = nrow(df))
for (r in seq_len(n_rep)) {
  i <- idx[r]
  # country offset per observation
  country_offset <- vapply(seq_len(nrow(df)), \(n) {
    mean(as.numeric(r_country_mat[i, country_idx_list[[n]]]))
  }, numeric(1))
  # linear predictor on the log scale
  log_mu <- as.numeric(int_draws[i, 1]) +
    as.numeric(Xc %*% as.numeric(b_mat[i, ])) +
    country_offset
  mu_vec <- exp(log_mu)
  sh     <- as.numeric(shape_draws[i, 1])
  # draw from negative binomial
  yrep[r, ] <- rnbinom(nrow(df), mu = mu_vec, size = sh)
}

ppc_bars(Y, yrep) + ggtitle("observed vs predicted complexity counts")


# conditional effect: GDP ------------------------------------------------

# predict expected complexity over a grid of gdp_10k, holding year_0 at its mean,
# marginalising over the country random effect by setting it to zero
gdp_grid  <- seq(min(df$gdp_10k), max(df$gdp_10k), length.out = 100)
year_mean <- mean(df$year_0)

means_X_vec <- colMeans(X)

pred_complexity <- function(gdp_val, year_val) {
  x_new  <- c(gdp_val, year_val) - means_X_vec  # centre like Stan does
  log_mu <- as.numeric(int_draws[, 1]) + as.numeric(b_mat %*% x_new)
  mu_vec <- exp(log_mu)
  tibble(
    mean = mean(mu_vec),
    lo   = quantile(mu_vec, 0.05),
    hi   = quantile(mu_vec, 0.95)
  )
}

ce_gdp <- tibble(gdp_10k = gdp_grid) |>
  rowwise() |>
  mutate(out = list(pred_complexity(gdp_10k, year_mean))) |>
  unnest(out)

ggplot(ce_gdp, aes(x = gdp_10k, y = mean)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2) +
  geom_line() +
  geom_point(data = df, aes(x = gdp_10k, y = complexity), alpha = 0.3, inherit.aes = FALSE) +
  labs(
    x = "GDP per capita (10k units)",
    y = "Expected complexity score",
    title = "Predicted complexity (averaged over year)"
  ) +
  theme_minimal()

ggsave("02_analysis/03_figures/complexity_gdp_conditional.pdf",
       width = 14, height = 10, units = "cm")


# conditional effect: year ------------------------------------------------

year_grid <- seq(min(df$year_0), max(df$year_0), length.out = 100)
gdp_mean  <- mean(df$gdp_10k)

ce_year <- tibble(year_0 = year_grid) |>
  rowwise() |>
  mutate(out = list(pred_complexity(gdp_mean, year_0))) |>
  unnest(out)

ggplot(ce_year, aes(x = year_0, y = mean)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2) +
  geom_line() +
  geom_point(data = df, aes(x = year_0, y = complexity), alpha = 0.3, inherit.aes = FALSE) +
  labs(
    x = "Year (centered)",
    y = "Expected complexity score",
    title = "Predicted complexity over time"
  ) +
  theme_minimal()

ggsave("02_analysis/03_figures/complexity_year_conditional.pdf",
       width = 14, height = 10, units = "cm")


# Ordinal model: model income ~ year
# Bayesian cumulative logit model fitted with brms (cmdstanr backend)

library(tidyverse)
library(brms)

options(brms.backend = "cmdstanr")
options(scipen = 999)


# data prep ---------------------------------------------------------------

df <- read_csv("01_data/02_clean/03_article_data/countries_over_time.csv") |>
  filter(!is.na(lowest_income))

df$lowest_income <- factor(df$lowest_income, levels = c("Low income", "Lower middle income", "Upper middle income", "High income"), ordered = TRUE)

table(df$lowest_income)

df$low_income_present <- as.factor(ifelse(df$lowest_income == "High income", 0L, 1L))
table(df$low_income_present)

df$year_0 <- df$year - min(df$year)

# plots -------------------------------------------------------------------

# income over time
ggplot(df, aes(x = year_0, fill = low_income_present)) +
  geom_histogram(position = "fill", bins = 35) +
  labs(
    x = "Year",
    y = "Proportion",
    fill = "Lower income"
  ) +
  theme_minimal()


# model -------------------------------------------------------------------

fit <- brm(
  low_income_present ~ year_0,
  family = bernoulli("logit"),
  data = df,
  cores = 4,
  chains = 4,
  iter = 4000,
  warmup = 2000
)


# Check default priors to see what brms will use
if (FALSE){
  default_priors <- get_prior(
    low_income_present ~ year_0,
    family = bernoulli("logit"),
    data = df
  )
  print(default_priors)
}


# output ------------------------------------------------------------------

summary(fit)
summary(fit, prob = 0.90)

mcmc_plot(fit, type = "trace")

pp_check(fit, type = "bars", ndraws = 100) +
  ggtitle("observed vs predicted category counts")

# Odds ratios
exp(fixef(fit))


# Predicted probabilities for GDP (averaged over year)
ce_gdp <- conditional_effects(fit, effects = "year_0")
plot(ce_gdp)[[1]] +
  labs(
    x = "GDP per capita",
    y = "Probability",
    title = "Predicted probabilites (averaged over year)"
  )


# Predicted probabilities for year (averaged over GDP)
ce_year <- conditional_effects(fit, effects = "year_0", categorical = TRUE)
plot(ce_year)[[1]] +
  labs(
    x = "Year (centered)",
    y = "Probability",
    title = "Predicted complexity probabilities over time"
  )


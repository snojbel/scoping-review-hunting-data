## ---------------------------
##
## Script name: initial_exploratory_analysis.
##
## Purpose of script: 
## To test and explore the ideas for a systematic review looking into the use 
## of harvest data in published scientific literature.
##
## Author: Izabel R. Eriksson 
##
## Date Created: 2025-09-01
##
## Email: erikssonizabel@gmail.com
##
## ---------------------------
##
## Notes:
##   
##
## ---------------------------

options(scipen = 6, digits = 4) # Outputs in non-scientific notation
options(mc.cores = parallel::detectCores())

## ---------------------------

## Loading packages

library(ggplot2)
library(tidyverse)
library(maps)
library(viridisLite)
library(cmdstanr)

## ---------------------------

d <- read.csv("01_data/02_clean/mini_review_data.csv", sep = ";") # Data gathered from review articles

#Trends over time --------------------------------------------------------------

# Bayesian

# Changing data format:

d1 <- data.frame(matrix(data = NA, nrow = length(unique(d$Publish_year)),
                        ncol = 2))
colnames(d1) <- c("Year", "Stan_Bayesian")

for(i in 1:length(unique(d$Publish_year))){
  Year <- unique(d$Publish_year)[i]
  d1[i, 1] <- Year
  d.temp <- d[d$Publish_year==Year, ]
  d1[i, 2] <- sum(d.temp$Bayesian=="Bayesian")/nrow(d.temp)
}

Max <- max(sapply(1:length(unique(d$Publish_year)), function(i) length(d[d$Publish_year==unique(d$Publish_year)[i], 1])))
d1$Stan_Bayesian <- d1$Stan_Bayesian*Max        # Standardising data

d1$Year_num <- d1$Year-min(d1$Year) + 1         # Making year a variable from 1 to max year

#write_stan_file(
#  "code",
#  dir = getwd(),
#  basename = "02_analysis/01_scripts/02_stan_models/bayesian_trend.stan",
#  force_overwrite = FALSE,
#  hash_salt = ""
#)


# Prior predictive analysis ----------------------------------------------------

a <- rnorm(1, 0, 1) 
beta <- rnorm(1, 0, 0.5)
plot(1:10, exp(a+beta*1:10), type = "l", ylim = c(0, 15), xlab = "Year", ylab = "Mean number of articles Published")
lines(1:10, 1:10, col = "blue", lwd = 3)

sapply(1:100, function(i) {
  a <- rnorm(1, 0, 1)
  beta <- rnorm(1, 0, 0.5)
  lines(x = 1:10, exp(a+beta*1:10), col = rgb(0.1, 0.1, 0.1, alpha = 0.5))
  print(exp(a+beta*1:10))
})


# Artificial data check --------------------------------------------------
# Generating data
a_bar <- abs(rnorm(1, 0, 1))
beta <- rnorm(1, 0, 0.5)
Year <- 1:20

lambda <- a_bar + beta*Year;
lambda <- exp(lambda)

bayes_art <- rpois(20, lambda)

bayesian_trend_model <- cmdstan_model(stan_file = 
                                      "02_analysis/01_scripts/02_stan_models/bayesian_trend.stan")
d.list <- list(N_a = 20, 
               Number_art = bayes_art,
               Year = Year)
fit <- bayesian_trend_model$sample(data = d.list, 
                                    chains = 4, 
                                    parallel_chains = getOption("mc.cores", 1))
fit$summary()
post <- fit$draws(format = "df")

hist(post$a_bar)
abline(v = a_bar, col = "blue")
hist(post$beta)
abline(v = beta, col = "blue")


# Real data modeling -------------------------------------------------------

m <- cmdstan_model(stan_file = "bayesian_trend.stan")
m$print()
d.list <- list(Number_art = d1$Stan_Bayesian,
           Year = d1$Year - min(d1$Year) + 1,
           N_a = nrow(d1))

fit <- m$sample(data = d.list, 
                chains = 4, 
                parallel_chains = getOption("mc.cores", 1))



fit$summary()

post <- fit$draws(format = "df")
P <- sapply(1:25, function(i) with(post, exp(a_bar+beta*i)))
mu <- apply(P, 2, mean)
mu_ci <- apply(P, 2, PI)

dP <- data.frame(mu = mu,
                 mu_low = mu_ci[1,],
                 mu_high = mu_ci[2,],
                 year = 1:25)


png(file="Bay-trend.png",
    width=1000, height=500)
max(d1$Year)

ggplot(data = d1, aes(x = Year-min(d1$Year)+1, y = Stan_Bayesian)) +
  geom_point(pch = 16, col = "palevioletred1") +
  geom_line(data = dP, aes(y = mu, x = year)) +
  geom_ribbon(data = dP, aes(y = mu, ymin = mu_low, ymax = mu_high, x = year), 
              fill = "palevioletred1", alpha = 0.4) +
  scale_x_continuous(breaks = c(1:25), labels = min(d1$Year):(max(d1$Year)+1)) +
  #scale_color_manual(name = "Model Type", values = c("palevioletred1", "royalblue"),
       #              labels = c("Bayesian", "Frequentist")) +
  xlab("Year") + ylab("Articles using Bayesian methods") +
  theme_light()

dev.off()
length(min(d1$Year):(max(d1$Year)+1))



# Spatial "analysis" -----------------------------------------------------------


d <- read.csv("data/Mini-review-data.csv", sep = ";")

d2 <- data.frame(Location = unique(d$Location),
                 Number = NA)
d2$Number <- sapply(d2$Location, function(i) sum((d$Location == i)))

world_map <- map_data("world")
world_map <- subset(world_map, region != "Antarctica")

ggplot(d2) +
  geom_map(
    dat = world_map, map = world_map, aes(map_id = region),
    fill = "white", color = "#7f7f7f", linewidth = 0.25) +
  geom_map(map = world_map, aes(map_id = Location, fill = Number), size = 0.25) +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "Total number of articles") +
  expand_limits(x = world_map$long, y = world_map$lat) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.background = element_rect(fill = "#e6eaeb", colour = 'white'),
    text = element_text(family ="serif")
  )


d2$Series <- sapply(d2$Location, function(i) sum((d$Length_time[d$Location == i])))
d2$Series <- d2$Series/d2$Number


ggplot(d2) +
  geom_map(
    dat = world_map, map = world_map, aes(map_id = region),
    fill = "white", color = "#7f7f7f", linewidth = 0.25) +
  geom_map(map = world_map, aes(map_id = Location, fill = Series), linewidth = 0.25) +
  scale_fill_viridis_c(option = "plasma", direction = -1, name = "Average time Series Length") +
  expand_limits(x = world_map$long, y = world_map$lat) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.background = element_rect(fill = "#e6eaeb", colour = 'white'),
    text = element_text(family ="serif")
  )



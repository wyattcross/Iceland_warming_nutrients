# ============================================================
# 1. MODELS AND TABLES
#
# Fits all six Bayesian models in the paper with one function:
#   biomass, production and trophic transfer efficiency (TTE),
#   each with and without the snail Ampullaceana balthica.
#
# Model (the same for all three responses):
#   y ~ temperature * treatment + date (or interval) + stream + (1 | stream-year),  lognormal
#
# Reads:  data/invertebrates_by_taxon.csv, data/metabolism_daily.csv, data/sample_dates.csv
# Writes: output/Table_1.csv, output/Table_2.csv, output/numbers_in_text.txt,
#         output/analysis_data.csv, output/model_results.rds (used by 2_figures.R)
#
# Open Iceland_production.Rproj first so that the file paths work.
# ============================================================
library(tidyverse)
library(brms)

TREATMENTS <- c("Ambient", "+P", "+N")
C_PER_DM   <- 0.5                     # g C per g dry mass
dir.create("output", showWarnings = FALSE)

# ------------------------------------------------------------
# 1) Data
# ------------------------------------------------------------
# Streams, with mean summer temperature, and years, with nutrient treatment
design <- crossing(
  tibble(stream = c(6, 9, 11, 18), temp = c(15.1, 12.7, 9.7, 10.3)),
  tibble(year = 2015:2017, treatment = factor(TREATMENTS, levels = TREATMENTS))
) %>%
  mutate(temp_centered = temp - mean(temp),
         stream_year   = paste(stream, treatment, sep = "_"))

# Community totals: sum of all taxa, with and without snails (GAST = A. balthica)
community <- read.csv("data/invertebrates_by_taxon.csv") %>%
  pivot_longer(-c(stream, year, taxon), names_to = c("response", "time"), names_sep = "_",
               values_to = "value") %>%
  group_by(response, stream, year, time) %>%
  summarise(all = sum(value), no_snails = sum(value[taxon != "GAST"]), .groups = "drop") %>%
  pivot_longer(c(all, no_snails), names_to = "community", values_to = "y")

# Mean daily GPP for each sampling interval
# Interval k runs from the day after sampling date k through sampling date k + 1
sample_dates <- read.csv("data/sample_dates.csv") %>% mutate(calendar_date = as.Date(calendar_date))
find_interval <- function(day, s, y) {
  d <- sort(sample_dates$calendar_date[sample_dates$stream == s & sample_dates$year == y])
  if (day < d[1] || day > d[6]) NA else max(1, sum(day > d))
}
gpp <- read.csv("data/metabolism_daily.csv") %>%
  mutate(date = as.Date(date), time = pmap_dbl(list(date, stream, year), find_interval)) %>%
  filter(!is.na(time)) %>%
  group_by(stream, year, time = as.character(time)) %>%
  summarise(GPP = mean(GPP_gC), .groups = "drop")                      # g C m-2 d-1

# TTE (%) = production / GPP x 100, both in g C m-2 d-1
tte <- community %>%
  filter(response == "production") %>%
  inner_join(gpp, by = c("stream", "year", "time")) %>%
  mutate(response = "TTE", y = 100 * (y * C_PER_DM / 1000) / GPP) %>%
  select(-GPP)

dat <- bind_rows(community, tte) %>%
  left_join(design, by = c("stream", "year")) %>%
  left_join(gpp, by = c("stream", "year", "time")) %>%
  mutate(GPP = if_else(response == "biomass", NA, GPP), time = factor(time))
stopifnot(sum(dat$response == "biomass") == 2 * 72, sum(dat$response == "production") == 2 * 60,
          sum(dat$response == "TTE") == 2 * 60, !anyNA(dat$y), all(dat$y > 0))
write.csv(dat, "output/analysis_data.csv", row.names = FALSE)

# ------------------------------------------------------------
# 2) Models
# ------------------------------------------------------------
# Priors are the same for every model, except the center (and spread) of the intercept,
# which is on the log scale of each response.
intercept_prior <- list(
  biomass    = prior(student_t(3, 6.75, 0.6), class = "Intercept"),       # exp(6.75)  = 854 mg m-2
  production = prior(student_t(3, 2.875188, 0.6), class = "Intercept"),   # exp(2.875) = 17.7 mg m-2 d-1
  TTE        = prior(student_t(3, -0.4, 0.6), class = "Intercept")        # exp(-0.4)  = 0.7 %
)
fit_model <- function(resp, comm) {
  brm(y ~ temp_centered * treatment + time + factor(stream) + (1 | stream_year),
      data   = droplevels(filter(dat, response == resp, community == comm)),
      family = lognormal(),
      prior  = c(prior(normal(0, 0.5), class = "b"),
                 intercept_prior[[resp]],
                 prior(normal(0, 0.25), class = "sigma", lb = 0),
                 prior(exponential(2), class = "sd")),          # SD among stream-years
      chains = 4, cores = 4, iter = 4000, seed = 123,
      control = list(adapt_delta = 0.99))
}
models <- crossing(response = c("biomass", "production", "TTE"), community = c("all", "no_snails"))
fits   <- map2(models$response, models$community, fit_model)
names(fits) <- paste(models$response, models$community, sep = ".")

# Convergence: Rhat should be below 1.01 and there should be no divergent transitions
convergence <- tibble(
  model = names(fits),
  max_Rhat = map_dbl(fits, ~ max(rhat(.x), na.rm = TRUE)),
  divergent = map_dbl(fits, ~ sum(subset(nuts_params(.x), Parameter == "divergent__")$Value))
)
print(convergence)

# Posterior predictive checks
pdf("output/posterior_predictive_checks.pdf", width = 5, height = 3.5)
iwalk(fits, ~ print(pp_check(.x, type = "dens_overlay", ndraws = 100) + scale_x_log10() + ggtitle(.y)))
invisible(dev.off())

# ------------------------------------------------------------
# 3) Posterior means for each stream x treatment (boxes in Figures 2 and 3)
# ------------------------------------------------------------
# Expected values, averaged over dates or intervals within each posterior draw
group_means <- function(fit) {
  expected <- posterior_epred(fit)                               # draws x observations
  map_dfr(split(seq_len(nrow(fit$data)), fit$data$stream_year), function(i)
    tibble(stream_year = fit$data$stream_year[i[1]], draw = seq_len(nrow(expected)),
           y = rowMeans(expected[, i])))
}
posterior_means <- map_dfr(fits, group_means, .id = "model") %>%
  separate(model, c("response", "community"), sep = "\\.") %>%
  left_join(select(design, stream_year, stream, temp, treatment), by = "stream_year")

saveRDS(list(data = dat, posterior_means = posterior_means), "output/model_results.rds")

# ------------------------------------------------------------
# 4) Tables 1 and 2
# ------------------------------------------------------------
PARAMETERS <- c("Intercept"            = "b_Intercept",
                "Temperature"          = "b_temp_centered",
                "+P"                   = "b_treatmentPP",
                "+N"                   = "b_treatmentPN",
                "Temperature x P"      = "b_temp_centered:treatmentPP",
                "Temperature x N"      = "b_temp_centered:treatmentPN",
                "sigma (stream-year)"  = "sd_stream_year__Intercept",
                "sigma (residual)"     = "sigma")
table_rows <- function(fit) {
  draws <- as.data.frame(fit)
  map_dfr(names(PARAMETERS), function(p) {
    x  <- draws[[PARAMETERS[[p]]]]
    ci <- quantile(x, c(0.025, 0.975), names = FALSE)
    pct <- function(v) if (p %in% c("Temperature", "+P", "+N")) round(100 * (exp(v) - 1)) else NA
    tibble(parameter = p, mean = round(mean(x), 2), l95 = round(ci[1], 2), u95 = round(ci[2], 2),
           pct_change = pct(mean(x)), pct_l95 = pct(ci[1]), pct_u95 = pct(ci[2]),
           P_above_0 = if (grepl("sigma|Intercept", p)) NA else round(mean(x > 0), 2))
  })
}
all_rows <- map_dfr(fits, table_rows, .id = "model") %>%
  separate(model, c("response", "community"), sep = "\\.")

# Mean TTE for each treatment, averaged across the four streams (posterior medians)
mean_tte <- posterior_means %>%
  filter(response == "TTE") %>%
  group_by(response, community, treatment, draw) %>%
  summarise(y = mean(y), .groups = "drop_last") %>%
  summarise(median = round(median(y), 2), l95 = round(quantile(y, 0.025), 2),
            u95 = round(quantile(y, 0.975), 2), .groups = "drop") %>%
  mutate(parameter = paste("Mean TTE (%),", treatment)) %>%
  select(response, community, parameter, median, l95, u95)

table_1 <- filter(all_rows, response != "TTE")
table_2 <- bind_rows(filter(all_rows, response == "TTE"), mean_tte) %>% arrange(community)
write.csv(table_1, "output/Table_1.csv", row.names = FALSE, na = "")
write.csv(table_2, "output/Table_2.csv", row.names = FALSE, na = "")

# ------------------------------------------------------------
# 5) Other numbers given in the text
# ------------------------------------------------------------
snails <- read.csv("data/invertebrates_by_taxon.csv") %>%
  pivot_longer(-c(stream, year, taxon), names_to = c("response", "time"), names_sep = "_",
               values_to = "value") %>%
  group_by(response, stream, year) %>%
  summarise(mean_value = sum(value[taxon == "GAST"]) / n_distinct(time),
            pct_of_community = 100 * sum(value[taxon == "GAST"]) / sum(value), .groups = "drop") %>%
  left_join(select(design, stream, year, temp, treatment), by = c("stream", "year")) %>%
  arrange(response, temp, treatment) %>%
  select(response, temp, treatment, mean_value, pct_of_community)

no_snail_N <- posterior_means %>%
  filter(response == "production", community == "no_snails") %>%
  group_by(temp, treatment) %>% summarise(y = median(y), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = y) %>%
  mutate(pct_increase_with_N = 100 * (`+N` / Ambient - 1))

tte_range <- dat %>% filter(response == "TTE") %>% group_by(community) %>%
  summarise(lowest = min(y), highest = max(y))
tte_streams <- posterior_means %>% filter(response == "TTE", community == "all") %>%
  group_by(treatment, temp) %>% summarise(median_TTE = median(y), .groups = "drop")

temp_gpp <- dat %>% filter(response == "production", community == "all") %>%
  group_by(stream_year, temp) %>% summarise(GPP = mean(GPP), .groups = "drop") %>%
  summarise(r = cor(temp, GPP)) %>% pull(r)

sink("output/numbers_in_text.txt")
cat("Snail (A. balthica) biomass (mg DM m-2) and production (mg DM m-2 d-1), and % of the community\n")
print(as.data.frame(mutate(snails, across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
cat("\nProduction without snails (mg DM m-2 d-1): posterior medians, and % increase with N\n")
print(as.data.frame(mutate(no_snail_N, across(where(is.numeric), ~ signif(.x, 3)))), row.names = FALSE)
cat("\nRange of individual TTE estimates (%)\n")
print(as.data.frame(mutate(tte_range, across(where(is.numeric), ~ round(.x, 2)))), row.names = FALSE)
cat("\nWhole-community TTE (%) by stream: posterior medians\n")
print(as.data.frame(mutate(tte_streams, median_TTE = round(median_TTE, 2))), row.names = FALSE)
cat("\nCorrelation of temperature and mean GPP across the 12 stream-years:", round(temp_gpp, 2), "\n")
cat("\nModel convergence\n"); print(as.data.frame(convergence), row.names = FALSE)
cat("\n"); print(sessionInfo())
sink()

## DETECTION FUNCTION MODEL SELECTION
#
# Fits candidate detection functions for each species and refits the model
# selected for inference. Adapted from L. Thomas, CALCOFI line transect analysis.
#
# Inputs (data/, read with the same filters as 01_load_data.R):
#   CalCOFI_cetacean_effort_segments_2004-2025.csv
#   CalCOFI_cetacean_sightings_on_effort_2004-2025.csv
#
# Outputs (prep/model_selection_output/):
#   det_func_tables_all_species.rds  candidate models for each species, ranked by AIC
#   fits_all_species.rds             selected model for each species, fitted to all data
#   distance_summary.csv             truncation, sample size, selected model, average p
#   distance_percentiles.csv         upper percentiles of perpendicular distance by species
#   perp_distance_histograms_<max>m.png  perpendicular distance histograms by species
#   detection_function_<species>.png     fitted detection function for each species
#
# To run: from the repository root,  Rscript prep/distance_model_selection.R

source("00_settings.R")
library(ggplot2)
set.seed(71246)

# Outputs go to their own folder so running this never changes the detection
# functions in data/ that the bootstrap reads
out_dir <- file.path("prep", "model_selection_output")
dir.create(out_dir, showWarnings = FALSE)

# Effort and sightings: the data section of 01_load_data.R, so model selection
# uses the same on-effort, on-transect sightings as the bootstrap
# (f_obs_height groups observer height into A: <= 9 m, B: 9-12 m, C: > 12 m)
load_lines <- readLines("01_load_data.R")
eval(parse(text = load_lines[seq_len(grep("Detection functions", load_lines) - 1)]))

# Truncation distances (m), chosen by L. Thomas from histograms of perpendicular
# distance and the upper percentiles of distance for each species (table below):
# 2400 m for large whales and unidentified large whales/cetaceans (as in
# Campbell et al. 2015), 900 m for common dolphins, Pacific white-sided dolphin
# and Dall's porpoise, 1200 m for Risso's, bottlenose and unidentified dolphins.
# Species grouped under one unidentified category share a truncation distance,
# which simplifies pro-rating. Unidentified groups are less likely to be
# identified far from the line, so their percentiles overstate the distance needed.
model_sp <- c("BM", "BP", "DC", "DD", "DSP", "ER", "GG", "LO", "MN", "PD", "TT", "UC", "UD", "ULW")
sp_sightings <- sightings %>% filter(Species1 %in% model_sp)

percentiles <- sp_sightings %>%
  group_by(species = Species1) %>%
  summarise(q80 = quantile(perp_dist_m, 0.8), q90 = quantile(perp_dist_m, 0.9),
            q95 = quantile(perp_dist_m, 0.95), n = n())
print(percentiles)
write.csv(percentiles, file.path(out_dir, "distance_percentiles.csv"), row.names = FALSE)

# Perpendicular distance histograms by species, at three scales: to 5000 m
# (200 m bins), 2500 m (100 m bins) and 500 m (25 m bins, shows the spike at
# small distances in the dolphins and porpoises)
for (b in list(seq(0, 5000, by = 200), seq(0, 2500, by = 100), seq(0, 500, by = 25))) {
  p <- ggplot(sp_sightings, aes(perp_dist_m)) +
    geom_histogram(breaks = b) +
    facet_wrap(~Species1, scales = "free") +
    labs(x = "Perpendicular distance (m)", y = "Sightings",
         title = paste("Perpendicular distances to", max(b), "m"))
  ggsave(file.path(out_dir, paste0("perp_distance_histograms_", max(b), "m.png")),
         p, width = 11, height = 8.5, dpi = 150)
}

trunc_w <- c(BM = 2400, BP = 2400, DC = 900, DD = 900, DSP = 900, ER = 2400, GG = 1200,
             LO = 900, MN = 2400, PD = 900, TT = 1200, UC = 2400, UD = 1200, ULW = 2400)

obs_table <- sightings %>%
  filter(Species1 %in% names(trunc_w)) %>%
  transmute(Cruise, Date, species = Species1, distance = perp_dist_m, ss = Bft,
            swell = Swell_ft_, size = Best, obs_height = ObsHeight_m_, f_obs_height) %>%
  mutate(object = seq_len(n()))

# Sample size before and after truncation
truncation <- obs_table %>%
  group_by(species) %>%
  summarise(w = trunc_w[first(species)], n = n(), n_after = sum(distance <= w),
            perc_trunc = round((n - n_after) / n * 100))
print(truncation)

# Fits a set of key functions and adjustments, with forward selection of
# covariates, to dat with truncation distance w. Returns one row per fitted
# model, ordered by AIC. Covariates are only fitted for the hn and hr keys.
fit_det_func <- function(dat, w,
  keys = c("unif", "hn", "hr"),
  adjustments = c("cos", "cos", "poly"),
  max_adjustments = c(3, 2, 1),
  covariates = c("ss", "swell", "size", "f_obs_height"),
  covariates_and_adjustments = FALSE) {

  n_covariates <- length(covariates)
  model <- 0
  for (key_series in seq_along(keys)) {
    key <- keys[key_series]
    adjustment <- adjustments[key_series]
    for (nadj in 0:max_adjustments[key_series]) {

      # Model with no covariates
      res <- ds(dat, w, key = key, adjustment = adjustment, nadj = nadj, quiet = TRUE)
      model <- model + 1
      min_AIC_within_keyfct <- AIC(res)$AIC
      row <- data.frame(model = model, key = key, adjustment = adjustment,
                        nadj = nadj, covar = "", AIC = min_AIC_within_keyfct)
      res_table <- if (model == 1) row else rbind(res_table, row)

      if ((key %in% c("hn", "hr")) & ((nadj == 0) | covariates_and_adjustments)) {
        # Forward selection of covariates
        round <- 1
        covar_selected <- rep(FALSE, n_covariates)
        while (round <= n_covariates) {
          res_AIC <- rep(Inf, n_covariates)
          for (cov in 1:n_covariates) {
            if (covar_selected[cov]) next
            covar_text <- if (any(covar_selected)) {
              paste(paste(covariates[covar_selected], collapse = " + "), covariates[cov], sep = " + ")
            } else {
              covariates[cov]
            }
            res <- try(ds(dat, w, key = key, adjustment = adjustment, nadj = nadj,
                          formula = eval(parse(text = paste("~", covar_text))), quiet = TRUE))
            if (inherits(res, "try-error")) next  # skip models that fail to fit
            model <- model + 1
            res_AIC[cov] <- AIC(res)$AIC
            res_table <- rbind(res_table,
                               data.frame(model = model, key = key, adjustment = adjustment,
                                          nadj = nadj, covar = covar_text, AIC = res_AIC[cov]))
          }
          # Keep the best covariate of this round if it lowers AIC
          best_model <- which.min(res_AIC)
          if (res_AIC[best_model] < min_AIC_within_keyfct) {
            min_AIC_within_keyfct <- res_AIC[best_model]
            covar_selected[best_model] <- TRUE
            round <- round + 1
          } else {
            break
          }
        }
      }

      # Add another adjustment term only if this one lowered AIC
      if (nadj == 0) {
        min_AIC <- min_AIC_within_keyfct
      } else if (min_AIC_within_keyfct < min_AIC) {
        min_AIC <- min_AIC_within_keyfct
      } else {
        break
      }
    }
  }

  res_table <- res_table[order(res_table$AIC), ]
  res_table$Delta_AIC <- res_table$AIC - res_table$AIC[1]
  res_table
}

# Fit candidate models for each species. Covariates: ss = Beaufort sea state,
# swell = swell height (ft), size = group size, f_obs_height = platform height class
species <- truncation$species
det_func_tables <- list()
for (sp in species) {
  message("Fitting ", sp)
  dat <- as.data.frame(obs_table[obs_table$species == sp, ])
  det_func_tables[[sp]] <- fit_det_func(dat, trunc_w[[sp]])
  print(det_func_tables[[sp]], row.names = FALSE)
}

# Models selected for inference: the AIC-best model, except for LO, PD, TT, DD
# and DSP, where the hazard-rate fits had an unrealistic spike at small
# distances (vessel attraction) and a half-normal model was used instead
selected <- data.frame(
  species    = c("BM", "BP", "DC", "DD", "DSP", "ER", "GG", "LO", "MN", "PD", "TT", "UC", "UD", "ULW"),
  key        = c("unif", "hn", "hn", "hn", "hn", "hn", "hr", "hn", "hn", "hn", "hn", "hr", "hr", "hr"),
  adjustment = c("cos", "cos", "cos", "cos", "cos", "cos", "poly", "cos", "cos", "cos", "cos", "poly", "poly", "poly"),
  nadj       = c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0),
  covar      = c("", "ss + size + f_obs_height", "size", "ss + size", "ss + size", "", "size + ss", "ss",
                 "swell + f_obs_height + ss", "ss", "", "swell", "ss + f_obs_height", "swell + ss"))

# Refit the selected models to all data within truncation and record their rank
# in the model selection table (AIC_ranking = 1 means the AIC-best model).
# p is the average detection probability within the truncation distance.
fits <- list()
results_table <- truncation[, c("species", "w", "n_after")]
for (i in seq_len(nrow(results_table))) {
  sp <- results_table$species[i]
  m  <- selected[selected$species == sp, ]
  t  <- det_func_tables[[sp]]
  rank <- which(t$key == m$key & t$adjustment == m$adjustment & t$nadj == m$nadj & t$covar == m$covar)[1]
  results_table[i, c("AIC_ranking", "Delta_AIC")] <- list(rank, t$Delta_AIC[rank])
  results_table[i, c("key", "adjustment", "nadj", "covar")] <- m[, c("key", "adjustment", "nadj", "covar")]

  dat  <- as.data.frame(obs_table[obs_table$species == sp, ])
  args <- list(data = dat, truncation = trunc_w[[sp]], key = m$key, adjustment = m$adjustment,
               nadj = m$nadj, quiet = TRUE)
  if (m$covar != "") args$formula <- eval(parse(text = paste("~", m$covar)))
  fits[[sp]] <- do.call(ds, args)

  fit_summary <- summary(fits[[sp]]$ddf)
  results_table[i, "p"]    <- fit_summary$average.p
  results_table[i, "cv_p"] <- as.numeric(fit_summary$average.p.se / fit_summary$average.p)

  # Model summary, fitted detection function and Cramer-von Mises goodness of fit
  print(fit_summary)
  png(file.path(out_dir, paste0("detection_function_", sp, ".png")), width = 7, height = 5, units = "in", res = 150)
  plot(fits[[sp]], main = sp)
  dev.off()
  print(gof_ds(fits[[sp]]))
}
print(results_table)

write.csv(results_table, file.path(out_dir, "distance_summary.csv"), row.names = FALSE)
saveRDS(fits, file.path(out_dir, "fits_all_species.rds"))
saveRDS(det_func_tables, file.path(out_dir, "det_func_tables_all_species.rds"))
message("Saved model selection outputs to ", out_dir)

sessionInfo()

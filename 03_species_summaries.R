# =============================================================================
# 03_species_summaries.R
# Per-species density, trends and seasonal means, summarised across replicates
# (mean and 95% percentile interval).
# =============================================================================

ci <- function(x) c(mean = mean(x), lo95 = quantile(x, 0.025, names = FALSE),
                    hi95 = quantile(x, 0.975, names = FALSE))
season_means <- function(gam_mat) sapply(SEASON_LEVELS, function(s)
  rowMeans(gam_mat[, pred_grid$Season == s, drop = FALSE]))

for (sp in sp_codes) {
  boot_mat <- get_mat("dens", sp)      # replicates x cruises
  gam_mat  <- get_mat("gam_pred", sp)  # replicates x (year, season)

  # Per-cruise density in every replicate
  write.csv(setNames(as.data.frame(boot_mat), all_cruises),
            file.path(out_path, paste0(sp, "_boot_density_by_cruise.csv")), row.names = FALSE)

  # GAM prediction for every year and season
  s <- apply(gam_mat, 2, ci)
  write.csv(cbind(pred_grid, mean_density = s["mean", ], lo95 = s["lo95", ], hi95 = s["hi95", ]),
            file.path(gam_path, paste0(sp, "_gam_estimates.csv")), row.names = FALSE)

  # Mean density over all years and seasons, and abundance
  o <- ci(rowMeans(gam_mat))
  write.csv(data.frame(mean_density = o[["mean"]], lo95 = o[["lo95"]], hi95 = o[["hi95"]],
                       mean_N = o[["mean"]] * SURVEY_AREA_KM2 / 1000,
                       lo95_N = o[["lo95"]] * SURVEY_AREA_KM2 / 1000,
                       hi95_N = o[["hi95"]] * SURVEY_AREA_KM2 / 1000),
            file.path(gam_path, paste0(sp, "_overall_density.csv")), row.names = FALSE)

  # Seasonal means over all years
  seas <- season_means(gam_mat)
  s    <- apply(seas, 2, ci)
  write.csv(data.frame(Season = SEASON_LEVELS, mean_density = s["mean", ],
                       lo95 = s["lo95", ], hi95 = s["hi95", ]),
            file.path(gam_path, paste0(sp, "_seasonal_means.csv")), row.names = FALSE)
  write.csv(as.data.frame(seas),  # used for the pairwise season differences
            file.path(gam_path, paste0(sp, "_seasonal_boot_matrix.csv")), row.names = FALSE)

  # Annualised % change 2005-2025
  chg <- sapply(results, function(r) r$pct_change[[sp]])
  o   <- ci(chg)
  write.csv(data.frame(mean_pct_change = o[["mean"]], lo95 = o[["lo95"]], hi95 = o[["hi95"]],
                       prop_pos = mean(chg > 0), prop_neg = mean(chg < 0)),
            file.path(gam_path, paste0(sp, "_annual_pct_change.csv")), row.names = FALSE)

  # Annual density: mean of the four seasons; unsurveyed seasons use the GAM.
  # CIs only for years with all four seasons surveyed.
  ann <- do.call(rbind, lapply(as.character(years_vec), function(y) {
    seas_y <- sapply(SEASON_LEVELS, function(s) {
      cols <- ys_boot_cols[[y]][[s]]
      if (length(cols) > 0) rowMeans(boot_mat[, cols, drop = FALSE])
      else gam_mat[, ys_pred_cols[[y]][[s]][1]]
    })
    a <- rowMeans(seas_y)
    full <- n_obs_seas[[y]] == 4
    data.frame(Year = as.integer(y), mean_density = mean(a),
               lo95 = if (full) quantile(a, 0.025, names = FALSE) else NA,
               hi95 = if (full) quantile(a, 0.975, names = FALSE) else NA,
               n_seasons_sampled = n_obs_seas[[y]])
  }))
  write.csv(ann, file.path(gam_path, paste0(sp, "_annual_density.csv")), row.names = FALSE)
}

# ── Identified sightings only (no pro-rating), for Tables 2, S7 and S8 ────────
overall <- seasonal <- NULL
for (sp in PRORATED_SP) {
  gam_mat <- get_mat("gam_raw", sp)
  o <- ci(rowMeans(gam_mat))
  overall <- rbind(overall, data.frame(species = sp, mean_density_unprorated = o[["mean"]],
                                       lo95 = o[["lo95"]], hi95 = o[["hi95"]]))
  s <- apply(season_means(gam_mat), 2, ci)
  seasonal <- rbind(seasonal, data.frame(species = sp, Season = SEASON_LEVELS,
                                         mean_density_unprorated = s["mean", ],
                                         lo95 = s["lo95", ], hi95 = s["hi95", ]))
}
write.csv(overall,  file.path(gam_path, "prorating_comparison.csv"),          row.names = FALSE)
write.csv(seasonal, file.path(gam_path, "prorating_comparison_seasonal.csv"), row.names = FALSE)

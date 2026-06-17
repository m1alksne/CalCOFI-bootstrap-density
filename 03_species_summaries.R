# =============================================================================
# 03_species_summaries.R
#
# Summarises bootstrap results per species and fits a single-dataset GAM.
# Run after 02_bootstrap.R.
#
# Writes to out_path  (data/bootstrap_estimates/):
#   {sp}_boot_density_by_cruise.csv     — per-cruise bootstrap density (N_BOOT × n_cruises)
#
# Writes to gam_path (data/gam_estimates/):
#   {sp}_gam_estimates.csv              — annual trend predictions (mean + 95% CI)
#   {sp}_seasonal_means.csv             — seasonal mean density (mean + 95% CI)
#   {sp}_seasonal_boot_matrix.csv       — seasonal boot matrix (N_BOOT × n_seasons)
#   {sp}_annual_pct_change.csv          — annualised % change: estimate + CI
#   {sp}_annual_density.csv             — annual density (mean + 95% CI, n seasons)
#   {sp}_seasonal_density.csv           — seasonal density collapsed over years
#   {sp}_partial_smooth.csv             — year partial smooth (mean + 95% CI)
# =============================================================================

for (sp in sp_codes) {

  message("Summarising: ", sp,
          "  (df fits: ", n_df_ok[sp], "/", N_BOOT,
          "  |  GAM fits: ", n_gam_ok[sp], "/", N_BOOT, ")")

  # ── Per-cruise bootstrap density (bootstrap_estimates/) ─────────────────────
  df_boot <- as.data.frame(boot_mats[[sp]])
  colnames(df_boot) <- all_cruises
  write.csv(df_boot,
            file.path(out_path, paste0(sp, "_boot_density_by_cruise.csv")),
            row.names = FALSE)

  # ── GAM trend predictions (gam_estimates/) ──────────────────────────────────
  # Each replicate's prediction from gam_preds; summarise columns across replicates.
  # Rows with all-NA (failed GAM for that replicate) are excluded automatically by na.rm.
  gam_mat <- gam_preds[[sp]]  # N_BOOT × n_pred
  gam_summary <- pred_grid %>%
    mutate(
      mean_density = apply(gam_mat, 2, mean,            na.rm = TRUE),
      lo95         = apply(gam_mat, 2, quantile, 0.025, na.rm = TRUE),
      hi95         = apply(gam_mat, 2, quantile, 0.975, na.rm = TRUE)
    )
  write.csv(gam_summary,
            file.path(gam_path, paste0(sp, "_gam_estimates.csv")),
            row.names = FALSE)

  # ── Seasonal means (mean across all years, by season) ───────────────────────
  seas_means <- lapply(SEASON_LEVELS, function(s) {
    cols <- which(pred_grid$Season == s)
    row_means <- rowMeans(gam_mat[, cols, drop = FALSE], na.rm = TRUE)
    data.frame(
      Season       = s,
      mean_density = mean(row_means,            na.rm = TRUE),
      lo95         = quantile(row_means, 0.025, na.rm = TRUE),
      hi95         = quantile(row_means, 0.975, na.rm = TRUE)
    )
  })
  write.csv(do.call(rbind, seas_means),
            file.path(gam_path, paste0(sp, "_seasonal_means.csv")),
            row.names = FALSE)

  # ── Seasonal boot matrix (N_BOOT × 4 seasons) ───────────────────────────────
  seas_mat <- matrix(NA_real_, N_BOOT, length(SEASON_LEVELS),
                     dimnames = list(NULL, SEASON_LEVELS))
  for (s in SEASON_LEVELS) {
    cols <- which(pred_grid$Season == s)
    seas_mat[, s] <- rowMeans(gam_mat[, cols, drop = FALSE], na.rm = TRUE)
  }
  write.csv(as.data.frame(seas_mat),
            file.path(gam_path, paste0(sp, "_seasonal_boot_matrix.csv")),
            row.names = FALSE)

  # ── Annualised % change ──────────────────────────────────────────────────────
  chg_vec <- gam_change[[sp]]
  write.csv(
    data.frame(
      mean_pct_change = mean(chg_vec,            na.rm = TRUE),
      lo95            = quantile(chg_vec, 0.025, na.rm = TRUE),
      hi95            = quantile(chg_vec, 0.975, na.rm = TRUE),
      n_ok            = sum(!is.na(chg_vec))
    ),
    file.path(gam_path, paste0(sp, "_annual_pct_change.csv")),
    row.names = FALSE
  )

  # ── Annual density (hybrid: observed cruises + GAM fill) ────────────────────
  # CIs are computed only when every season was observed (pure bootstrap).
  # If any season used GAM fill, lo95/hi95 are NA.
  ann_rows <- lapply(as.character(years_vec), function(y) {
    all_sampled <- all(vapply(SEASON_LEVELS, function(s)
      length(ys_boot_cols[[y]][[s]]) > 0L, logical(1)))

    if (all_sampled) {
      # All seasons observed: N_BOOT × n_seasons matrix, then per-replicate annual mean
      seas_mat <- vapply(SEASON_LEVELS, function(s) {
        boot_cols <- ys_boot_cols[[y]][[s]]
        rowMeans(boot_mats[[sp]][, boot_cols, drop = FALSE], na.rm = TRUE)
      }, numeric(N_BOOT))
      ann_rep <- rowMeans(seas_mat, na.rm = TRUE)
      data.frame(
        Year              = as.integer(y),
        mean_density      = mean(ann_rep,            na.rm = TRUE),
        lo95              = quantile(ann_rep, 0.025, na.rm = TRUE),
        hi95              = quantile(ann_rep, 0.975, na.rm = TRUE),
        n_seasons_sampled = n_obs_seas[[y]]
      )
    } else {
      # Some seasons used GAM fill: scalar mean per season, CIs not produced
      seas_vals <- vapply(SEASON_LEVELS, function(s) {
        boot_cols <- ys_boot_cols[[y]][[s]]
        if (length(boot_cols) > 0L) {
          mean(rowMeans(boot_mats[[sp]][, boot_cols, drop = FALSE], na.rm = TRUE), na.rm = TRUE)
        } else {
          pred_cols <- ys_pred_cols[[y]][[s]]
          mean(gam_mat[, pred_cols[1L]], na.rm = TRUE)
        }
      }, numeric(1))
      data.frame(
        Year              = as.integer(y),
        mean_density      = mean(seas_vals, na.rm = TRUE),
        lo95              = NA_real_,
        hi95              = NA_real_,
        n_seasons_sampled = n_obs_seas[[y]]
      )
    }
  })
  write.csv(do.call(rbind, ann_rows),
            file.path(gam_path, paste0(sp, "_annual_density.csv")),
            row.names = FALSE)

  # ── Seasonal density collapsed across years ─────────────────────────────────
  # For each season, aggregate cruise-level bootstrap medians across all years.
  seas_density_rows <- lapply(SEASON_LEVELS, function(s) {
    cols <- ys_boot_cols[as.character(years_vec)]
    all_cruise_cols <- unlist(lapply(cols, `[[`, s), use.names = FALSE)
    if (length(all_cruise_cols) == 0) {
      return(data.frame(Season = s, mean_density = NA, lo95 = NA, hi95 = NA))
    }
    row_means <- rowMeans(boot_mats[[sp]][, all_cruise_cols, drop = FALSE], na.rm = TRUE)
    data.frame(
      Season       = s,
      mean_density = mean(row_means,            na.rm = TRUE),
      lo95         = quantile(row_means, 0.025, na.rm = TRUE),
      hi95         = quantile(row_means, 0.975, na.rm = TRUE)
    )
  })
  write.csv(do.call(rbind, seas_density_rows),
            file.path(gam_path, paste0(sp, "_seasonal_density.csv")),
            row.names = FALSE)

  # ── Year partial smooth ──────────────────────────────────────────────────────
  part <- partial_mat[[sp]]  # N_BOOT × n_years
  part_summary <- data.frame(
    Year         = years_vec,
    mean_partial = apply(part, 2, mean,            na.rm = TRUE),
    lo95         = apply(part, 2, quantile, 0.025, na.rm = TRUE),
    hi95         = apply(part, 2, quantile, 0.975, na.rm = TRUE)
  )
  write.csv(part_summary,
            file.path(gam_path, paste0(sp, "_partial_smooth.csv")),
            row.names = FALSE)
}

message("Species summaries written to:\n  ", out_path, "\n  ", gam_path)

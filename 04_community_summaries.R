# =============================================================================
# 04_community_summaries.R
#
# Community biodiversity analyses from the bootstrap result arrays.
# Run after 02_bootstrap.R.
#
# All outputs go to div_path (data/diversity_estimates/).
#
# Writes:
#   shannon_diversity.csv          — annual Shannon H (abund- and biomass-weighted)
#   shannon_abund_contrib.csv      — per-species per-year contribution to abundance H
#   shannon_biomass_contrib.csv    — per-species per-year contribution to biomass H
#   bc_heatwave.csv                — Bray-Curtis dissimilarity pre/post heatwave
#   permanova_heatwave.csv         — PERMANOVA (pseudo-F, p) pre/post heatwave
#   permanova_seasonal.csv         — PERMANOVA across seasons
#   pairwise_bc_seasonal.csv       — Bray-Curtis between all 6 season pairs
#   pairwise_permanova_seasonal.csv — pairwise PERMANOVA for all 6 season pairs
#   sst_regression.csv             — per-species SST anomaly regression coefficients
#   sst_prediction_envelope.csv    — annual SST-predicted density envelope per species
#   annual_abund_boot.rds          — N_BOOT × n_years × n_bio abundance array (for NMDS)
#   annual_biomass_boot.rds        — N_BOOT × n_years × n_bio biomass array (for NMDS)
#   nmds_abund_coords.csv          — NMDS coordinates (abundance, mean community matrix)
#   nmds_biomass_coords.csv        — NMDS coordinates (biomass, mean community matrix)
# =============================================================================

# ── Shannon H ──────────────────────────────────────────────────────────────────
shannon_summary <- data.frame(
  Year           = years_vec,
  mean_H_abund   = apply(shannon_abund_mat,   2, mean,            na.rm = TRUE),
  lo95_H_abund   = apply(shannon_abund_mat,   2, quantile, 0.025, na.rm = TRUE),
  hi95_H_abund   = apply(shannon_abund_mat,   2, quantile, 0.975, na.rm = TRUE),
  mean_H_biomass = apply(shannon_biomass_mat, 2, mean,            na.rm = TRUE),
  lo95_H_biomass = apply(shannon_biomass_mat, 2, quantile, 0.025, na.rm = TRUE),
  hi95_H_biomass = apply(shannon_biomass_mat, 2, quantile, 0.975, na.rm = TRUE)
)
write.csv(shannon_summary, file.path(div_path, "shannon_diversity.csv"), row.names = FALSE)

# ── Per-species Shannon H contributions ─────────────────────────────────────────
# Mean across replicates for each year × species cell.
# Used for stacked bar plots showing which species drive H in each year.
contrib_abund_mean   <- apply(shannon_abund_contrib_arr,   c(2, 3), mean, na.rm = TRUE)
contrib_biomass_mean <- apply(shannon_biomass_contrib_arr, c(2, 3), mean, na.rm = TRUE)

contrib_abund_df <- data.frame(Year = years_vec, as.data.frame(contrib_abund_mean))
contrib_biomass_df <- data.frame(Year = years_vec, as.data.frame(contrib_biomass_mean))
write.csv(contrib_abund_df,   file.path(div_path, "shannon_abund_contrib.csv"),   row.names = FALSE)
write.csv(contrib_biomass_df, file.path(div_path, "shannon_biomass_contrib.csv"), row.names = FALSE)

message("Shannon H written.")

# ── Bray-Curtis pre/post heatwave ─────────────────────────────────────────────
bc_summary <- data.frame(
  mean_bc_abund   = mean(bc_abund_vals,            na.rm = TRUE),
  lo95_bc_abund   = quantile(bc_abund_vals, 0.025, na.rm = TRUE),
  hi95_bc_abund   = quantile(bc_abund_vals, 0.975, na.rm = TRUE),
  mean_bc_biomass = mean(bc_biomass_vals,            na.rm = TRUE),
  lo95_bc_biomass = quantile(bc_biomass_vals, 0.025, na.rm = TRUE),
  hi95_bc_biomass = quantile(bc_biomass_vals, 0.975, na.rm = TRUE)
)
write.csv(bc_summary, file.path(div_path, "bc_heatwave.csv"), row.names = FALSE)

# ── PERMANOVA pre/post heatwave ───────────────────────────────────────────────
# Bootstrap distribution of pseudo-F and p-value: report median pseudo-F and
# proportion of replicates with p < 0.05 (a more stable summary than mean p
# because individual permutation tests have discrete, low-resolution p-values)
perm_summary <- data.frame(
  median_F_abund    = median(pseudo_F_abund_vals,              na.rm = TRUE),
  lo95_F_abund      = quantile(pseudo_F_abund_vals,  0.025,   na.rm = TRUE),
  hi95_F_abund      = quantile(pseudo_F_abund_vals,  0.975,   na.rm = TRUE),
  prop_sig_abund    = mean(perm_p_abund_vals < 0.05,          na.rm = TRUE),
  median_F_biomass  = median(pseudo_F_biomass_vals,            na.rm = TRUE),
  lo95_F_biomass    = quantile(pseudo_F_biomass_vals, 0.025,  na.rm = TRUE),
  hi95_F_biomass    = quantile(pseudo_F_biomass_vals, 0.975,  na.rm = TRUE),
  prop_sig_biomass  = mean(perm_p_biomass_vals < 0.05,        na.rm = TRUE)
)
write.csv(perm_summary, file.path(div_path, "permanova_heatwave.csv"), row.names = FALSE)

message("BC/PERMANOVA (heatwave) written.")

# ── Seasonal PERMANOVA ────────────────────────────────────────────────────────
seas_perm_summary <- data.frame(
  median_F_abund   = median(seas_pseudo_F_abund_vals,            na.rm = TRUE),
  lo95_F_abund     = quantile(seas_pseudo_F_abund_vals,  0.025,  na.rm = TRUE),
  hi95_F_abund     = quantile(seas_pseudo_F_abund_vals,  0.975,  na.rm = TRUE),
  prop_sig_abund   = mean(seas_perm_p_abund_vals < 0.05,         na.rm = TRUE),
  median_F_biomass = median(seas_pseudo_F_biomass_vals,           na.rm = TRUE),
  lo95_F_biomass   = quantile(seas_pseudo_F_biomass_vals, 0.025, na.rm = TRUE),
  hi95_F_biomass   = quantile(seas_pseudo_F_biomass_vals, 0.975, na.rm = TRUE),
  prop_sig_biomass = mean(seas_perm_p_biomass_vals < 0.05,       na.rm = TRUE)
)
write.csv(seas_perm_summary, file.path(div_path, "permanova_seasonal.csv"), row.names = FALSE)

# ── Pairwise BC between seasons ───────────────────────────────────────────────
pw_bc_abund_summary <- data.frame(
  pair         = seas_bc_pairs,
  mean_bc      = apply(seas_bc_abund_mat,   2, mean,            na.rm = TRUE),
  lo95_bc      = apply(seas_bc_abund_mat,   2, quantile, 0.025, na.rm = TRUE),
  hi95_bc      = apply(seas_bc_abund_mat,   2, quantile, 0.975, na.rm = TRUE),
  mean_bc_bio  = apply(seas_bc_biomass_mat, 2, mean,            na.rm = TRUE),
  lo95_bc_bio  = apply(seas_bc_biomass_mat, 2, quantile, 0.025, na.rm = TRUE),
  hi95_bc_bio  = apply(seas_bc_biomass_mat, 2, quantile, 0.975, na.rm = TRUE)
)
write.csv(pw_bc_abund_summary, file.path(div_path, "pairwise_bc_seasonal.csv"), row.names = FALSE)

# ── Pairwise PERMANOVA between seasons ────────────────────────────────────────
pw_perm_summary <- data.frame(
  pair             = seas_bc_pairs,
  median_F_abund   = apply(pw_F_abund_mat,   2, median, na.rm = TRUE),
  prop_sig_abund   = apply(pw_p_abund_mat,   2, function(x) mean(x < 0.05, na.rm = TRUE)),
  median_F_biomass = apply(pw_F_biomass_mat, 2, median, na.rm = TRUE),
  prop_sig_biomass = apply(pw_p_biomass_mat, 2, function(x) mean(x < 0.05, na.rm = TRUE))
)
write.csv(pw_perm_summary, file.path(div_path, "pairwise_permanova_seasonal.csv"), row.names = FALSE)

message("Seasonal PERMANOVA + pairwise BC written.")

# ── SST anomaly regression ────────────────────────────────────────────────────
sst_reg_summary <- data.frame(
  species         = BIO_SP,
  mean_slope      = apply(sst_slope_mat,     2, mean,            na.rm = TRUE),
  lo95_slope      = apply(sst_slope_mat,     2, quantile, 0.025, na.rm = TRUE),
  hi95_slope      = apply(sst_slope_mat,     2, quantile, 0.975, na.rm = TRUE),
  mean_intercept  = apply(sst_intercept_mat, 2, mean,            na.rm = TRUE),
  mean_r2         = apply(sst_r2_mat,        2, mean,            na.rm = TRUE),
  lo95_r2         = apply(sst_r2_mat,        2, quantile, 0.025, na.rm = TRUE),
  hi95_r2         = apply(sst_r2_mat,        2, quantile, 0.975, na.rm = TRUE)
)
write.csv(sst_reg_summary, file.path(div_path, "sst_regression.csv"), row.names = FALSE)

# ── SST prediction envelope ───────────────────────────────────────────────────
# For each species, predict density from a sequence of SST values using the
# bootstrap regression coefficients. Gives a smooth prediction band for plotting.
sst_seq <- seq(min(sst_vals, na.rm = TRUE) - 0.2,
               max(sst_vals, na.rm = TRUE) + 0.2, length.out = 100)
sst_env_rows <- lapply(BIO_SP, function(sp) {
  si  <- which(BIO_SP == sp)
  sl  <- sst_slope_mat[, si];  int <- sst_intercept_mat[, si]
  ok  <- !is.na(sl) & !is.na(int)
  if (sum(ok) == 0) return(NULL)
  sl_ok <- sl[ok]; int_ok <- int[ok]
  pred_mat <- outer(int_ok, rep(1, 100)) + outer(sl_ok, sst_seq)  # n_ok × 100
  data.frame(
    species      = sp,
    sst_anomaly  = sst_seq,
    mean_density = colMeans(pred_mat,            na.rm = TRUE),
    lo95_density = apply(pred_mat, 2, quantile, 0.025, na.rm = TRUE),
    hi95_density = apply(pred_mat, 2, quantile, 0.975, na.rm = TRUE)
  )
})
write.csv(do.call(rbind, Filter(Negate(is.null), sst_env_rows)),
          file.path(div_path, "sst_prediction_envelope.csv"),
          row.names = FALSE)

message("SST regression written.")

# ── Save raw bootstrap community arrays (for NMDS bootstrap in plotting) ──────
saveRDS(ann_abund_boot_arr,   file.path(div_path, "annual_abund_boot.rds"))
saveRDS(ann_biomass_boot_arr, file.path(div_path, "annual_biomass_boot.rds"))

# ── NMDS on mean annual community matrix ──────────────────────────────────────
# Collapses N_BOOT replicates to a single mean matrix, then runs NMDS once.
# For NMDS uncertainty bands use the saved boot arrays above.
mean_abund_mat   <- apply(ann_abund_boot_arr,   c(2, 3), mean, na.rm = TRUE)
mean_biomass_mat <- apply(ann_biomass_boot_arr, c(2, 3), mean, na.rm = TRUE)

# zero rows cause undefined BC distances — filter before ordination
nmds_abund_fun <- function(comm_z) {
  row_ok <- rowSums(comm_z, na.rm = TRUE) > 0
  comm_ok <- comm_z[row_ok, , drop = FALSE]
  if (nrow(comm_ok) < 3) return(NULL)
  fit <- tryCatch(metaMDS(comm_ok, distance = "bray", k = 2,
                          try = 20, trymax = 100, autotransform = FALSE, trace = 0),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  data.frame(Year = years_vec[row_ok], scores(fit, display = "sites"))
}

nmds_abund_coords   <- nmds_abund_fun(mean_abund_mat)
nmds_biomass_coords <- nmds_abund_fun(mean_biomass_mat)

if (!is.null(nmds_abund_coords))
  write.csv(nmds_abund_coords,   file.path(div_path, "nmds_abund_coords.csv"),   row.names = FALSE)
if (!is.null(nmds_biomass_coords))
  write.csv(nmds_biomass_coords, file.path(div_path, "nmds_biomass_coords.csv"), row.names = FALSE)

message("NMDS written.")
message("\nAll diversity outputs written to:\n  ", div_path)

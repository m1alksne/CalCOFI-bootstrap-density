# =============================================================================
# 04_community_summaries.R
# Shannon diversity, PERMANOVA, PERMDISP and SST regressions, summarised
# across replicates.
# =============================================================================

q <- function(x, p) quantile(x, p, na.rm = TRUE, names = FALSE)

# ── Shannon H ─────────────────────────────────────────────────────────────────
H_a <- get_mat("sh_abund"); H_b <- get_mat("sh_biomass")  # replicates x years
write.csv(data.frame(Year = years_vec,
                     mean_H_abund   = colMeans(H_a), lo95_H_abund   = apply(H_a, 2, q, 0.025),
                     hi95_H_abund   = apply(H_a, 2, q, 0.975),
                     mean_H_biomass = colMeans(H_b), lo95_H_biomass = apply(H_b, 2, q, 0.025),
                     hi95_H_biomass = apply(H_b, 2, q, 0.975)),
          file.path(div_path, "shannon_diversity.csv"), row.names = FALSE)

# Mean contribution of each species to H in each year (Fig. 6)
for (w in c("abund", "biomass")) {
  contrib <- apply(get_arr(paste0("sh_", w, "_contrib")), c(2, 3), mean)
  write.csv(data.frame(Year = years_vec, contrib),
            file.path(div_path, paste0("shannon_", w, "_contrib.csv")), row.names = FALSE)
}

# Post- minus pre-heatwave difference in mean H
dH_a <- rowMeans(H_a[, post_yi]) - rowMeans(H_a[, pre_yi])
dH_b <- rowMeans(H_b[, post_yi]) - rowMeans(H_b[, pre_yi])
write.csv(data.frame(weighting = c("abundance", "biomass"),
                     mean_dH = c(mean(dH_a), mean(dH_b)),
                     lo95_dH = c(q(dH_a, 0.025), q(dH_b, 0.025)),
                     hi95_dH = c(q(dH_a, 0.975), q(dH_b, 0.975))),
          file.path(div_path, "shannon_period_difference.csv"), row.names = FALSE)

# ── PERMANOVA: median pseudo-F, 95% CI, median p, proportion with p < 0.05 ───
perm_row <- function(m) {  # m: replicates x (F, p)
  data.frame(median_F = median(m[, 1], na.rm = TRUE), lo95_F = q(m[, 1], 0.025),
             hi95_F = q(m[, 1], 0.975), median_p = median(m[, 2], na.rm = TRUE),
             prop_sig = mean(m[, 2] < 0.05, na.rm = TRUE))
}
perm_table <- function(a, b) {
  pa <- perm_row(a); pb <- perm_row(b)
  cbind(setNames(pa, paste0(names(pa), "_abund")), setNames(pb, paste0(names(pb), "_biomass")))
}
write.csv(perm_table(get_mat("perm_abund"), get_mat("perm_biomass")),
          file.path(div_path, "permanova_heatwave.csv"), row.names = FALSE)
write.csv(perm_table(get_mat("seas_abund"), get_mat("seas_biomass")),
          file.path(div_path, "permanova_seasonal.csv"), row.names = FALSE)

pairs <- c("Win-Spr", "Win-Sum", "Win-Fal", "Spr-Sum", "Spr-Fal", "Sum-Fal")
pw <- simplify2array(lapply(results, `[[`, "pw"))  # pairs x 4 x replicates
write.csv(do.call(rbind, lapply(seq_along(pairs), function(i)
  cbind(pair = pairs[i], perm_table(t(pw[i, 1:2, ]), t(pw[i, 3:4, ]))))),
  file.path(div_path, "pairwise_permanova_seasonal.csv"), row.names = FALSE)

# ── SST regression: slope, intercept and deviance explained per species ──────
sst <- simplify2array(lapply(results, `[[`, "sst"))  # 3 x species x replicates
slope <- t(sst[2, , ]); intercept <- t(sst[1, , ]); r2 <- t(sst[3, , ])
write.csv(data.frame(species = BIO_SP,
                     mean_slope = colMeans(slope, na.rm = TRUE),
                     lo95_slope = apply(slope, 2, q, 0.025), hi95_slope = apply(slope, 2, q, 0.975),
                     mean_intercept = colMeans(intercept, na.rm = TRUE),
                     median_r2 = apply(r2, 2, median, na.rm = TRUE),
                     lo95_r2 = apply(r2, 2, q, 0.025), hi95_r2 = apply(r2, 2, q, 0.975)),
          file.path(div_path, "sst_regression.csv"), row.names = FALSE)

# Predicted density across the SST range (Fig. 8)
sst_seq <- seq(min(sst_vals) - 0.2, max(sst_vals) + 0.2, length.out = 100)
write.csv(do.call(rbind, lapply(BIO_SP, function(sp) {
  ok   <- !is.na(slope[, sp])
  pred <- exp(outer(intercept[ok, sp], rep(1, 100)) + outer(slope[ok, sp], sst_seq))
  data.frame(species = sp, sst_anomaly = sst_seq, mean_density = colMeans(pred),
             lo95_density = apply(pred, 2, q, 0.025), hi95_density = apply(pred, 2, q, 0.975))
})), file.path(div_path, "sst_prediction_envelope.csv"), row.names = FALSE)

# ── Annual community matrices in every replicate (Fig. 7) ─────────────────────
ann_abund_boot   <- get_arr("ann_abund")
ann_biomass_boot <- get_arr("ann_biomass")
saveRDS(ann_abund_boot,   file.path(div_path, "annual_abund_boot.rds"))
saveRDS(ann_biomass_boot, file.path(div_path, "annual_biomass_boot.rds"))

# ── PERMDISP on the replicate-mean community matrices (Table S9) ─────────────
permdisp <- function(comm, grp) {
  keep <- rowSums(comm) > 0
  fit  <- anova(betadisper(vegdist(comm[keep, ], method = "bray"), droplevels(grp[keep])))
  data.frame(F = fit$`F value`[1], p = fit$`Pr(>F)`[1], df1 = fit$Df[1], df2 = fit$Df[2])
}
period       <- factor(ifelse(years_vec %in% POST_YEARS, "post", "pre"))
mean_abund   <- apply(ann_abund_boot,   c(2, 3), mean)
mean_biomass <- apply(ann_biomass_boot, c(2, 3), mean)
cruise_abund   <- sapply(BIO_SP, function(sp) colMeans(get_mat("dens", sp))) * SURVEY_AREA_KM2 / 1000
cruise_biomass <- sweep(cruise_abund, 2, BODY_MASS[BIO_SP], `*`)
write.csv(rbind(
  data.frame(comparison = "Pre vs post-heatwave", weighting = "Abundance", permdisp(mean_abund, period)),
  data.frame(comparison = "Pre vs post-heatwave", weighting = "Biomass",   permdisp(mean_biomass, period)),
  data.frame(comparison = "All seasons", weighting = "Abundance", permdisp(cruise_abund,   cruise_meta$Season)),
  data.frame(comparison = "All seasons", weighting = "Biomass",   permdisp(cruise_biomass, cruise_meta$Season))),
  file.path(div_path, "permdisp_checks.csv"), row.names = FALSE)

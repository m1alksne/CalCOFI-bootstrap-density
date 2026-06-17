# =============================================================================
# 02_bootstrap.R
#
# Runs N_BOOT bootstrap replicates in parallel, then assembles results into
# pre-allocated arrays. Run after 01_load_data.R.
#
# Each replicate (run_one_replicate):
#   Phase 1 — resample cruise-days; refit detection function; compute density
#   Phase 2 — pro-rate unidentified groups (ULW, DSP) to identified species
#   Phase 3 — fit GAM per species; extract trend, partial smooth, % change
#   Phase 4 — Shannon H, Bray-Curtis, PERMANOVA, SST regression per replicate
#
# Produces (in global environment):
#   boot_mats, gam_preds, partial_mat, gam_change, n_df_ok, n_gam_ok,
#   shannon_abund_mat, shannon_biomass_mat, shannon_abund_contrib_arr,
#   shannon_biomass_contrib_arr, ann_abund_boot_arr, ann_biomass_boot_arr,
#   bc_abund_vals, bc_biomass_vals, pseudo_F_abund_vals, pseudo_F_biomass_vals,
#   perm_p_abund_vals, perm_p_biomass_vals, seas_* arrays, pw_* arrays,
#   sst_slope_mat, sst_intercept_mat, sst_r2_mat
# =============================================================================

# ── Pre-allocate result arrays ─────────────────────────────────────────────────
n_years <- length(years_vec)
n_bio   <- length(BIO_SP)

boot_mats   <- setNames(lapply(sp_codes, function(s)
                  matrix(NA_real_, N_BOOT, n_cruises)), sp_codes)
gam_preds   <- setNames(lapply(sp_codes, function(s)
                  matrix(NA_real_, N_BOOT, n_pred)),    sp_codes)
partial_mat <- setNames(lapply(sp_codes, function(s)
                  matrix(NA_real_, N_BOOT, n_years)),   sp_codes)
gam_change  <- setNames(lapply(sp_codes, function(s)
                  rep(NA_real_, N_BOOT)), sp_codes)
n_gam_ok    <- setNames(rep(0L, length(sp_codes)), sp_codes)
n_df_ok     <- setNames(rep(0L, length(sp_codes)), sp_codes)

shannon_abund_mat   <- matrix(NA_real_, N_BOOT, n_years)
shannon_biomass_mat <- matrix(NA_real_, N_BOOT, n_years)
shannon_abund_contrib_arr   <- array(NA_real_, c(N_BOOT, n_years, n_bio),
                                     dimnames = list(NULL, years_vec, BIO_SP))
shannon_biomass_contrib_arr <- array(NA_real_, c(N_BOOT, n_years, n_bio),
                                     dimnames = list(NULL, years_vec, BIO_SP))
# Per-replicate annual community matrices — saved as RDS for NMDS bootstrap
ann_abund_boot_arr   <- array(NA_real_, c(N_BOOT, n_years, n_bio),
                               dimnames = list(NULL, years_vec, BIO_SP))
ann_biomass_boot_arr <- array(NA_real_, c(N_BOOT, n_years, n_bio),
                               dimnames = list(NULL, years_vec, BIO_SP))
bc_abund_vals        <- rep(NA_real_, N_BOOT)
bc_biomass_vals      <- rep(NA_real_, N_BOOT)
pseudo_F_abund_vals  <- rep(NA_real_, N_BOOT)
pseudo_F_biomass_vals <- rep(NA_real_, N_BOOT)
perm_p_abund_vals    <- rep(NA_real_, N_BOOT)
perm_p_biomass_vals  <- rep(NA_real_, N_BOOT)
sst_slope_mat        <- matrix(NA_real_, N_BOOT, n_bio, dimnames = list(NULL, BIO_SP))
sst_intercept_mat    <- matrix(NA_real_, N_BOOT, n_bio, dimnames = list(NULL, BIO_SP))
sst_r2_mat           <- matrix(NA_real_, N_BOOT, n_bio, dimnames = list(NULL, BIO_SP))

seas_bc_pairs <- c("Win-Spr", "Win-Sum", "Win-Fal", "Spr-Sum", "Spr-Fal", "Sum-Fal")
n_seas_pairs  <- length(seas_bc_pairs)
seas_pseudo_F_abund_vals   <- rep(NA_real_, N_BOOT)
seas_pseudo_F_biomass_vals <- rep(NA_real_, N_BOOT)
seas_perm_p_abund_vals     <- rep(NA_real_, N_BOOT)
seas_perm_p_biomass_vals   <- rep(NA_real_, N_BOOT)
seas_bc_abund_mat   <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))
seas_bc_biomass_mat <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))
pw_F_abund_mat   <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))
pw_p_abund_mat   <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))
pw_F_biomass_mat <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))
pw_p_biomass_mat <- matrix(NA_real_, N_BOOT, n_seas_pairs, dimnames = list(NULL, seas_bc_pairs))

# ── Single-replicate function (called in parallel) ────────────────────────────
run_one_replicate <- function(b) {

  # local cruise-density storage (returned instead of written to shared arrays)
  loc_boot  <- setNames(lapply(sp_codes, function(s) rep(NA_real_, n_cruises)), sp_codes)
  loc_gam   <- setNames(lapply(sp_codes, function(s) rep(NA_real_, n_pred)),    sp_codes)
  loc_part  <- setNames(lapply(sp_codes, function(s) rep(NA_real_, n_years)),   sp_codes)
  loc_chg   <- setNames(rep(NA_real_, length(sp_codes)), sp_codes)
  loc_ndf   <- setNames(rep(0L, length(sp_codes)), sp_codes)
  loc_ngam  <- setNames(rep(0L, length(sp_codes)), sp_codes)

  # ── Resample days ───────────────────────────────────────────────────────────
  boot_day_idx <- lapply(all_cruises, function(cr) {
    rows <- cruise_day_rows[[cr]]
    rows[sample(length(rows), length(rows), replace = TRUE)]
  })
  names(boot_day_idx) <- all_cruises
  all_boot_idx <- unlist(boot_day_idx, use.names = FALSE)

  # ── Phase 1: per-cruise density ─────────────────────────────────────────────
  for (sp in sp_codes) {
    w <- fits[[sp]]$ddf$meta.data$width

    boot_sp_sight <- bind_rows(sight_day_index[[sp]][all_boot_idx])
    if (nrow(boot_sp_sight) < 30) next  # ds() needs ~30 obs minimum to fit reliably
    boot_sp_sight$object <- seq_len(nrow(boot_sp_sight))  # resampled rows have duplicate IDs; ds() requires unique

    rank_i    <- selected_rank[sp]
    key_val   <- as.character(det_func_tables[[sp]]$key[rank_i])
    adj_raw   <- trimws(as.character(det_func_tables[[sp]]$adjustment[rank_i]))
    nadj_val  <- as.integer(det_func_tables[[sp]]$nadj[rank_i])
    covar_str <- trimws(as.character(det_func_tables[[sp]]$covar[rank_i]))

    ds_args <- list(data = as.data.frame(boot_sp_sight), truncation = w,
                    key = key_val, quiet = TRUE)
    if (!is.na(adj_raw) && nchar(adj_raw) > 0) {
      ds_args$adjustment <- adj_raw
      ds_args$nadj       <- nadj_val
    }
    if (!is.na(covar_str) && nchar(covar_str) > 0)
      ds_args$formula <- eval(parse(text = paste("~", covar_str)))

    converge_ok <- TRUE
    fit_b <- tryCatch({
      withCallingHandlers({
        sink(nullfile())  # ds() prints progress even with quiet=TRUE
        result <- do.call(ds, ds_args)
        sink()
        result
      }, warning = function(w) {
        # convergence issues surface as warnings, not errors — catch them explicitly
        # because a "converged" fit with these warnings produces unreliable ESW
        if (grepl("converge|close to 0|spike", conditionMessage(w),
                  ignore.case = TRUE)) {
          converge_ok <<- FALSE
          while (sink.number() > 0) sink()
          invokeRestart("muffleWarning")
        }
      })
    }, error = function(e) { while (sink.number() > 0) sink(); NULL })
    if (is.null(fit_b) || !converge_ok) next

    # cap at w: covariate extrapolation in resampled data can push ESW above the truncation distance
    boot_sp_sight$ESW_m <- pmin(
      as.numeric(predict(fit_b$ddf, newdata = as.data.frame(boot_sp_sight), esw = TRUE)$fitted),
      w
    )

    # Apply the line-transect estimator per cruise. L_boot is the bootstrapped
    # effort (resampled days), so it varies across replicates — this is what
    # propagates encounter rate uncertainty into the density estimate.
    loc_ndf[sp] <- loc_ndf[sp] + 1L
    boot_sight_by_cruise <- split(boot_sp_sight, boot_sp_sight$Cruise)

    for (ci in seq_along(all_cruises)) {
      L_boot   <- sum(effort_by_day$L_km[boot_day_idx[[ci]]])
      cr       <- all_cruises[ci]
      cr_sight <- boot_sight_by_cruise[[cr]]
      sum_s_esw <- if (!is.null(cr_sight)) sum(cr_sight$size / cr_sight$ESW_m) else 0
      loc_boot[[sp]][ci] <- sum_s_esw / (2 * L_boot * G0_SP[sp] * CONVERT_UNITS)
    }
  }

  # ── Phase 2: pro-rate UID groups ────────────────────────────────────────────
  # Distribute unidentified density (ULW, DSP) to identified targets in proportion
  # to their identified densities in that cruise. If no identified target was seen,
  # the UID density is left unassigned.
  for (ci in seq_along(all_cruises)) {
    for (grp in UID_GROUPS) {
      d_uid <- loc_boot[[grp$uid]][ci]
      if (is.na(d_uid) || d_uid == 0) next
      d_targets <- sapply(grp$targets, function(s) {
        v <- loc_boot[[s]][ci]; if (is.na(v)) 0 else v
      })
      total <- sum(d_targets)
      if (total == 0) next
      for (s in grp$targets)
        if (!is.na(loc_boot[[s]][ci]))
          loc_boot[[s]][ci] <- loc_boot[[s]][ci] + d_uid * d_targets[s] / total
    }
  }

  # ── Phase 3: GAM per species ─────────────────────────────────────────────────
  for (sp in sp_codes) {
    gam_data <- cruise_meta %>%
      mutate(Density = loc_boot[[sp]]) %>%
      filter(!is.na(Density))

    if (nrow(gam_data) < 8 || length(unique(gam_data$Year)) < 4) next

    fit_gam <- tryCatch(
      mgcv::gam(Density ~ Season + s(Year, bs = "ts", k = 5),
                family = quasipoisson(link = "log"), data = gam_data),
      error = function(e) NULL
    )
    if (is.null(fit_gam)) next

    preds <- predict(fit_gam, newdata = pred_grid, type = "response")
    if (any(!is.finite(preds))) next

    loc_gam[[sp]]  <- preds
    loc_ngam[sp]   <- loc_ngam[sp] + 1L

    terms_pred <- predict(fit_gam, newdata = partial_newdata, type = "terms")
    loc_part[[sp]] <- terms_pred[, grep("Year", colnames(terms_pred), value = TRUE)[1]]

    yr_preds <- tapply(preds, pred_grid$Year, mean, na.rm = TRUE)
    d_start  <- yr_preds["2005"]; d_end <- yr_preds["2025"]  # 2005 baseline: 2004 is partial coverage
    if (!is.na(d_start) && !is.na(d_end) && d_start > 0)
      loc_chg[sp] <- ((d_end / d_start)^(1 / (2025 - 2005)) - 1) * 100
  }

  # ── Phase 4: annual community matrices ──────────────────────────────────────
  ann_density <- matrix(NA_real_, n_years, n_bio, dimnames = list(years_vec, BIO_SP))
  ann_abund   <- matrix(NA_real_, n_years, n_bio, dimnames = list(years_vec, BIO_SP))
  ann_biomass <- matrix(NA_real_, n_years, n_bio, dimnames = list(years_vec, BIO_SP))

  # Build annual density for each identified species using a hybrid approach:
  # use bootstrap cruise densities for seasons that were actually surveyed,
  # and GAM predictions to fill seasons with no survey effort. Annual density
  # is then the mean across all four seasons.
  n_bio_ok <- 0L
  for (sp in BIO_SP) {
    preds_b <- loc_gam[[sp]]
    if (all(is.na(preds_b))) next  # GAM failed for this species this replicate
    n_bio_ok <- n_bio_ok + 1L
    yr_means <- vapply(as.character(years_vec), function(y) {
      seas_vals <- vapply(SEASON_LEVELS, function(s) {
        cols <- ys_boot_cols[[y]][[s]]
        if (length(cols) > 0L) {
          v <- loc_boot[[sp]][cols]
          mean(v[is.finite(v)], na.rm = TRUE)  # mean across cruises within season
        } else {
          preds_b[ys_pred_cols[[y]][[s]][1L]]  # GAM fill for unsampled season
        }
      }, numeric(1))
      mean(seas_vals[is.finite(seas_vals)], na.rm = TRUE)
    }, numeric(1))
    ann_density[, sp] <- yr_means
    ann_abund[, sp]   <- yr_means * (SURVEY_AREA_KM2 / 1000)   # density (/1000 km²) × area → abundance
    ann_biomass[, sp] <- yr_means * (SURVEY_AREA_KM2 / 1000) * BODY_MASS[sp]
  }
  if (n_bio_ok == 0) return(NULL)  # no species converged — replicate unusable for community analyses

  # zero-fill NAs: species absent from a year contribute 0 to BC distance
  ann_abund_z   <- ann_abund;   ann_abund_z[is.na(ann_abund_z)]     <- 0
  ann_biomass_z <- ann_biomass; ann_biomass_z[is.na(ann_biomass_z)] <- 0

  # ── Shannon H ────────────────────────────────────────────────────────────────
  sh_abund  <- rep(NA_real_, n_years)
  sh_bio    <- rep(NA_real_, n_years)
  sh_abund_contrib <- matrix(NA_real_, n_years, n_bio)
  sh_bio_contrib   <- matrix(NA_real_, n_years, n_bio)

  # H = -Σ p_i * log(p_i), computed separately for abundance- and biomass-weighted
  # proportions. ifelse guards the 0*log(0) term (absent species contribute 0 to H,
  # not NaN). If total abundance or biomass is 0 for a year, H stays NA rather than 0.
  for (yi in seq_len(n_years)) {
    da <- ann_abund_z[yi, ]; ta <- sum(da)
    db <- ann_biomass_z[yi, ]; tb <- sum(db)
    if (ta > 0) {
      pa <- da / ta; ca <- ifelse(pa > 0, -pa * log(pa), 0)
      sh_abund[yi] <- sum(ca); sh_abund_contrib[yi, ] <- ca  # per-species contributions saved for breakdown plots
    }
    if (tb > 0) {
      pb <- db / tb; cb <- ifelse(pb > 0, -pb * log(pb), 0)
      sh_bio[yi] <- sum(cb); sh_bio_contrib[yi, ] <- cb
    }
  }

  # ── Bray-Curtis ──────────────────────────────────────────────────────────────
  bc_fun <- function(comm_z) {
    x <- colMeans(comm_z[pre_yi,  , drop = FALSE])
    y <- colMeans(comm_z[post_yi, , drop = FALSE])
    den <- sum(x + y)
    if (den > 0) sum(abs(x - y)) / den else NA_real_
  }

  # ── PERMANOVA ────────────────────────────────────────────────────────────────
  period  <- factor(ifelse(years_vec %in% POST_YEARS, "post", "pre"))
  perm_fun <- function(comm_z) {
    row_ok <- rowSums(comm_z) > 0
    if (sum(row_ok) < 4) return(c(NA_real_, NA_real_))  # adonis2 needs df > 0 in both groups
    cm <- comm_z[row_ok, , drop = FALSE]; grp <- period[row_ok]
    if (length(unique(as.character(grp))) < 2) return(c(NA_real_, NA_real_))
    fit <- tryCatch(adonis2(cm ~ grp, method = "bray",
                            permutations = N_PERM_INNER), error = function(e) NULL)
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    c(fit$F[1], fit$`Pr(>F)`[1])
  }
  res_a <- perm_fun(ann_abund_z)
  res_b <- perm_fun(ann_biomass_z)

  # ── Seasonal PERMANOVA ────────────────────────────────────────────────────────
  seas_abund_mat  <- matrix(0, n_cruises, n_bio, dimnames = list(NULL, BIO_SP))
  seas_biomass_mat <- matrix(0, n_cruises, n_bio, dimnames = list(NULL, BIO_SP))
  for (si in seq_len(n_bio)) {
    sp <- BIO_SP[si]; d <- loc_boot[[sp]]; d[is.na(d)] <- 0
    seas_abund_mat[, si]  <- d * (SURVEY_AREA_KM2 / 1000)
    seas_biomass_mat[, si] <- d * (SURVEY_AREA_KM2 / 1000) * BODY_MASS[sp]
  }
  seas_factor <- factor(cruise_meta$Season, levels = SEASON_LEVELS)

  seas_perm_fun <- function(comm_z, grp) {
    row_ok <- rowSums(comm_z) > 0
    if (sum(row_ok) < length(SEASON_LEVELS)) return(c(NA_real_, NA_real_))
    cm <- comm_z[row_ok, , drop = FALSE]; g <- droplevels(grp[row_ok])
    if (length(unique(as.character(g))) < 2) return(c(NA_real_, NA_real_))
    fit <- tryCatch(adonis2(cm ~ g, method = "bray",
                            permutations = N_PERM_INNER), error = function(e) NULL)
    if (is.null(fit)) return(c(NA_real_, NA_real_))
    c(fit$F[1], fit$`Pr(>F)`[1])
  }

  bc_between_seasons <- function(comm_z, grp) {
    lvls <- levels(grp)
    centroids <- matrix(0, length(lvls), ncol(comm_z), dimnames = list(lvls, NULL))
    for (s in lvls) {
      rows <- which(as.character(grp) == s)
      if (length(rows) > 0) centroids[s, ] <- colMeans(comm_z[rows, , drop = FALSE])
    }
    as.numeric(as.dist(vegdist(centroids, method = "bray")))
  }

  seas_res_a <- seas_perm_fun(seas_abund_mat,  seas_factor)
  seas_res_b <- seas_perm_fun(seas_biomass_mat, seas_factor)
  seas_bc_a  <- tryCatch(bc_between_seasons(seas_abund_mat,  seas_factor), error = function(e) rep(NA_real_, 6))
  seas_bc_b  <- tryCatch(bc_between_seasons(seas_biomass_mat, seas_factor), error = function(e) rep(NA_real_, 6))

  # ── Pairwise season PERMANOVA ─────────────────────────────────────────────────
  pair_levels <- list(
    c("Winter","Spring"), c("Winter","Summer"), c("Winter","Fall"),
    c("Spring","Summer"), c("Spring","Fall"),   c("Summer","Fall")
  )
  pw_F_a <- pw_p_a <- pw_F_b <- pw_p_b <- rep(NA_real_, n_seas_pairs)
  for (pi in seq_along(pair_levels)) {
    pair <- pair_levels[[pi]]
    keep <- as.character(seas_factor) %in% pair
    if (sum(keep) < 4) next
    sa2 <- seas_abund_mat[keep,  , drop = FALSE]
    sb2 <- seas_biomass_mat[keep, , drop = FALSE]
    g2  <- droplevels(seas_factor[keep])
    # filter rows where all species are zero to avoid undefined (0/0) BC distances
    row_ok <- rowSums(sa2) > 0
    if (sum(row_ok) < 4) next
    sa2 <- sa2[row_ok, , drop = FALSE]
    sb2 <- sb2[row_ok, , drop = FALSE]
    g2  <- g2[row_ok]
    if (length(unique(as.character(g2))) < 2) next
    fit_a <- tryCatch(adonis2(sa2 ~ g2, method = "bray",
                              permutations = N_PERM_INNER),
                      error = function(e) NULL)
    fit_b <- tryCatch(adonis2(sb2 ~ g2, method = "bray",
                              permutations = N_PERM_INNER),
                      error = function(e) NULL)
    if (!is.null(fit_a)) { pw_F_a[pi] <- fit_a$F[1]; pw_p_a[pi] <- fit_a$`Pr(>F)`[1] }
    if (!is.null(fit_b)) { pw_F_b[pi] <- fit_b$F[1]; pw_p_b[pi] <- fit_b$`Pr(>F)`[1] }
  }

  # ── SST regression ───────────────────────────────────────────────────────────
  sst_int <- rep(NA_real_, n_bio)
  sst_sl  <- rep(NA_real_, n_bio)
  sst_r2  <- rep(NA_real_, n_bio)
  for (si in seq_len(n_bio)) {
    d    <- ann_density[, BIO_SP[si]]
    keep <- !is.na(d) & !is.na(sst_vals)
    if (sum(keep) < 4) next
    fit <- lm(d[keep] ~ sst_vals[keep]); s <- summary(fit)
    sst_int[si] <- coef(fit)[1]
    sst_sl[si]  <- coef(fit)[2]
    sst_r2[si]  <- s$r.squared
  }

  message("  Replicate ", b, " complete")

  list(
    boot_densities   = loc_boot,
    gam_preds        = loc_gam,
    partial          = loc_part,
    gam_change       = loc_chg,
    n_df_ok          = loc_ndf,
    n_gam_ok         = loc_ngam,
    ann_abund_boot   = ann_abund_z,
    ann_biomass_boot = ann_biomass_z,
    sh_abund         = sh_abund,
    sh_bio           = sh_bio,
    sh_abund_contrib = sh_abund_contrib,
    sh_bio_contrib   = sh_bio_contrib,
    bc_abund         = bc_fun(ann_abund_z),
    bc_biomass       = bc_fun(ann_biomass_z),
    pF_abund         = res_a[1], pp_abund   = res_a[2],
    pF_biomass       = res_b[1], pp_biomass = res_b[2],
    seas_pF_abund    = seas_res_a[1], seas_pp_abund   = seas_res_a[2],
    seas_pF_biomass  = seas_res_b[1], seas_pp_biomass = seas_res_b[2],
    seas_bc_a        = seas_bc_a,
    seas_bc_b        = seas_bc_b,
    pw_F_abund       = pw_F_a,  pw_p_abund   = pw_p_a,
    pw_F_biomass     = pw_F_b,  pw_p_biomass = pw_p_b,
    sst_int          = sst_int,
    sst_sl           = sst_sl,
    sst_r2           = sst_r2
  )
}

# ── Parallel execution ────────────────────────────────────────────────────────
n_cores <- max(1L, detectCores() - 1L)
message("\nRunning ", N_BOOT, " bootstrap replicates on ", n_cores, " cores...\n")

cl <- makeCluster(n_cores, outfile = NULL)
clusterSetRNGStream(cl, iseed = 42)
clusterExport(cl, varlist = ls(), envir = environment())
clusterEvalQ(cl, {
  library(Distance); library(mrds); library(dplyr)
  library(lubridate); library(mgcv); library(vegan)
})

results <- pblapply(seq_len(N_BOOT), run_one_replicate, cl = cl)
stopCluster(cl)
message("Parallel run complete. Assembling results...\n")

# ── Reassemble results into pre-allocated arrays ──────────────────────────────
for (b in seq_len(N_BOOT)) {
  r <- results[[b]]
  if (is.null(r)) next

  for (sp in sp_codes) {
    boot_mats[[sp]][b, ]   <- r$boot_densities[[sp]]
    gam_preds[[sp]][b, ]   <- r$gam_preds[[sp]]
    partial_mat[[sp]][b, ] <- r$partial[[sp]]
    gam_change[[sp]][b]    <- r$gam_change[sp]
    n_df_ok[sp]  <- n_df_ok[sp]  + r$n_df_ok[sp]
    n_gam_ok[sp] <- n_gam_ok[sp] + r$n_gam_ok[sp]
  }

  ann_abund_boot_arr[b, , ]   <- r$ann_abund_boot
  ann_biomass_boot_arr[b, , ] <- r$ann_biomass_boot

  shannon_abund_mat[b, ]             <- r$sh_abund
  shannon_biomass_mat[b, ]           <- r$sh_bio
  shannon_abund_contrib_arr[b, , ]   <- r$sh_abund_contrib
  shannon_biomass_contrib_arr[b, , ] <- r$sh_bio_contrib

  bc_abund_vals[b]         <- r$bc_abund
  bc_biomass_vals[b]       <- r$bc_biomass
  pseudo_F_abund_vals[b]   <- r$pF_abund
  pseudo_F_biomass_vals[b] <- r$pF_biomass
  perm_p_abund_vals[b]     <- r$pp_abund
  perm_p_biomass_vals[b]   <- r$pp_biomass

  seas_pseudo_F_abund_vals[b]   <- r$seas_pF_abund
  seas_pseudo_F_biomass_vals[b] <- r$seas_pF_biomass
  seas_perm_p_abund_vals[b]     <- r$seas_pp_abund
  seas_perm_p_biomass_vals[b]   <- r$seas_pp_biomass
  seas_bc_abund_mat[b, ]        <- r$seas_bc_a
  seas_bc_biomass_mat[b, ]      <- r$seas_bc_b

  pw_F_abund_mat[b, ]   <- r$pw_F_abund
  pw_p_abund_mat[b, ]   <- r$pw_p_abund
  pw_F_biomass_mat[b, ] <- r$pw_F_biomass
  pw_p_biomass_mat[b, ] <- r$pw_p_biomass

  sst_intercept_mat[b, ] <- r$sst_int
  sst_slope_mat[b, ]     <- r$sst_sl
  sst_r2_mat[b, ]        <- r$sst_r2
}
rm(results)  # free memory before summaries

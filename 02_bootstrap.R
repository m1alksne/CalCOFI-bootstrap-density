# =============================================================================
# 02_bootstrap.R
# Bootstrap replicates, resampling survey days within each cruise.
#
# Each replicate:
#   1. resamples days, refits each species' detection function and estimates
#      density per cruise
#   2. pro-rates unidentified large whales and common dolphins
#   3. fits the trend GAM for each species
#   4. builds annual abundance and biomass and runs the community analyses
#      (Shannon H, PERMANOVA) and the SST regressions
#
# A replicate in which any detection function or GAM cannot be fitted is
# discarded and a new one is drawn, until N_BOOT replicates are complete.
# Each replicate has its own seed, so results do not depend on the number of
# cores.
# =============================================================================

# ── Fit one species' detection function to resampled sightings ───────────────
refit_detection_function <- function(sp, dat) {
  r   <- selected_rank[sp]
  tab <- det_func_tables[[sp]]
  args <- list(data = as.data.frame(dat), truncation = fits[[sp]]$ddf$meta.data$width,
               key = as.character(tab$key[r]), quiet = TRUE)
  adj <- trimws(as.character(tab$adjustment[r]))
  cov <- trimws(as.character(tab$covar[r]))
  if (!is.na(adj) && nchar(adj) > 0) { args$adjustment <- adj; args$nadj <- as.integer(tab$nadj[r]) }
  if (!is.na(cov) && nchar(cov) > 0) args$formula <- eval(parse(text = paste("~", cov)))

  # Convergence problems are reported as warnings; treat them as failures
  ok  <- TRUE
  fit <- tryCatch(withCallingHandlers({
    sink(nullfile()); f <- do.call(ds, args); sink(); f
  }, warning = function(w) {
    if (grepl("converge|close to 0|spike", conditionMessage(w), ignore.case = TRUE)) {
      ok <<- FALSE; invokeRestart("muffleWarning")
    }
  }), error = function(e) NULL)
  while (sink.number() > 0) sink()
  if (ok) fit else NULL
}

# ── Trend GAM: quasi-Poisson, Density ~ Season + s(Year, k = 5) ───────────────
fit_trend_gam <- function(density) {
  d   <- cruise_meta %>% mutate(Density = density) %>% filter(!is.na(Density))
  fit <- tryCatch(gam(Density ~ Season + s(Year, bs = "tp", k = 5),
                      family = quasipoisson(link = "log"), data = d),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  preds <- predict(fit, newdata = pred_grid, type = "response")
  if (any(!is.finite(preds))) NULL else preds
}

# ── PERMANOVA on Bray-Curtis dissimilarity; returns pseudo-F and p ────────────
permanova <- function(comm, grp, blocks = NULL) {
  keep <- rowSums(comm) > 0
  comm <- comm[keep, , drop = FALSE]; grp <- droplevels(grp[keep])
  if (nrow(comm) < 4 || nlevels(grp) < 2) return(c(NA, NA))
  perms <- if (is.null(blocks)) N_PERM_INNER else
    permute::how(within = permute::Within(type = "free"),
                 blocks = droplevels(factor(blocks[keep])), nperm = N_PERM_INNER)
  fit <- tryCatch(adonis2(comm ~ grp, method = "bray", permutations = perms),
                  error = function(e) NULL)
  if (is.null(fit)) c(NA, NA) else c(fit$F[1], fit$`Pr(>F)`[1])
}

# ── One bootstrap replicate; returns NULL if any fit fails ────────────────────
run_one_replicate <- function(b) {
  set.seed(b)

  # 1. Resample days within each cruise and estimate density per cruise
  boot_days <- lapply(cruise_day_rows, function(rows) rows[sample(length(rows), replace = TRUE)])
  all_days  <- unlist(boot_days, use.names = FALSE)
  L_boot    <- sapply(boot_days[all_cruises], function(rows) sum(effort_by_day$L_km[rows]))

  dens <- list()
  for (sp in sp_codes) {
    w   <- fits[[sp]]$ddf$meta.data$width
    dat <- bind_rows(sight_day_index[[sp]][all_days])
    if (nrow(dat) < 30) return(NULL)
    dat$object <- seq_len(nrow(dat))

    fit <- refit_detection_function(sp, dat)
    if (is.null(fit)) return(NULL)
    esw <- pmin(as.numeric(predict(fit$ddf, newdata = as.data.frame(dat), esw = TRUE)$fitted), w)
    if (any(!is.finite(esw)) || min(esw) < ESW_MIN_FRAC * w) return(NULL)

    # D_c = sum(s / (ESW * g0)) / (2 L_c)
    contrib    <- dat$size / (esw * g0_for_sightings(sp, dat$size))
    sum_c      <- tapply(contrib, factor(dat$Cruise, levels = all_cruises), sum)
    sum_c[is.na(sum_c)] <- 0
    dens[[sp]] <- as.numeric(sum_c) / (2 * L_boot * CONVERT_UNITS)
  }

  # 2. Pro-rate unidentified density to identified species in proportion to
  #    their density in that cruise
  dens_raw <- dens
  for (grp in UID_GROUPS) {
    d_targets <- sapply(grp$targets, function(s) dens_raw[[s]])  # cruises x targets
    total     <- rowSums(d_targets)
    share     <- ifelse(total > 0, dens_raw[[grp$uid]] / total, 0)
    for (s in grp$targets) dens[[s]] <- dens_raw[[s]] + dens_raw[[s]] * share
  }

  # 3. Trend GAM per species, and annualised % change 2005-2025
  gam_pred <- list(); gam_raw <- list(); pct_change <- c()
  for (sp in sp_codes) {
    preds <- fit_trend_gam(dens[[sp]])
    if (is.null(preds)) return(NULL)
    gam_pred[[sp]] <- preds
    yr <- tapply(preds, pred_grid$Year, mean)
    pct_change[sp] <- ((yr[["2025"]] / yr[["2005"]])^(1 / 20) - 1) * 100
  }
  for (sp in PRORATED_SP) {  # identified sightings only, for comparison
    preds <- fit_trend_gam(dens_raw[[sp]])
    if (is.null(preds)) return(NULL)
    gam_raw[[sp]] <- preds
  }

  # 4. Annual density: surveyed seasons use the cruise estimates, unsurveyed
  #    seasons use the GAM prediction; annual = mean of the four seasons
  ann_density <- sapply(BIO_SP, function(sp) sapply(as.character(years_vec), function(y)
    mean(sapply(SEASON_LEVELS, function(s) {
      cols <- ys_boot_cols[[y]][[s]]
      if (length(cols) > 0) mean(dens[[sp]][cols]) else gam_pred[[sp]][ys_pred_cols[[y]][[s]][1]]
    }))))
  ann_abund   <- ann_density * SURVEY_AREA_KM2 / 1000
  ann_biomass <- sweep(ann_abund, 2, BODY_MASS[BIO_SP], `*`)

  # Shannon H and per-species contributions
  shannon <- function(m) {
    p <- m / rowSums(m)
    contrib <- ifelse(p > 0, -p * log(p), 0)
    list(H = rowSums(contrib), contrib = contrib)
  }
  sh_a <- shannon(ann_abund); sh_b <- shannon(ann_biomass)

  # PERMANOVA: pre vs post heatwave (annual), and among seasons (cruises,
  # permutations restricted within years)
  period <- factor(ifelse(years_vec %in% POST_YEARS, "post", "pre"))
  seas_abund   <- sapply(BIO_SP, function(sp) dens[[sp]]) * SURVEY_AREA_KM2 / 1000
  seas_biomass <- sweep(seas_abund, 2, BODY_MASS[BIO_SP], `*`)
  pairs <- list(c("Winter", "Spring"), c("Winter", "Summer"), c("Winter", "Fall"),
                c("Spring", "Summer"), c("Spring", "Fall"),   c("Summer", "Fall"))
  pw <- t(sapply(pairs, function(pr) {
    k <- cruise_meta$Season %in% pr & rowSums(seas_abund) > 0
    c(permanova(seas_abund[k, ],   droplevels(cruise_meta$Season[k]), cruise_meta$Year[k]),
      permanova(seas_biomass[k, ], droplevels(cruise_meta$Season[k]), cruise_meta$Year[k]))
  }))

  # SST regression: quasi-Poisson GLM of annual density on SST anomaly
  sst_fit <- sapply(BIO_SP, function(sp) tryCatch({
    fit <- glm(ann_density[, sp] ~ sst_vals, family = quasipoisson(link = "log"))
    c(coef(fit), 1 - fit$deviance / fit$null.deviance)
  }, error = function(e) c(NA, NA, NA)))

  list(dens = dens, dens_raw = dens_raw, gam_pred = gam_pred, gam_raw = gam_raw,
       pct_change = pct_change,
       ann_abund = ann_abund, ann_biomass = ann_biomass,
       sh_abund = sh_a$H, sh_biomass = sh_b$H,
       sh_abund_contrib = sh_a$contrib, sh_biomass_contrib = sh_b$contrib,
       perm_abund   = permanova(ann_abund,   period),
       perm_biomass = permanova(ann_biomass, period),
       seas_abund   = permanova(seas_abund,   cruise_meta$Season, cruise_meta$Year),
       seas_biomass = permanova(seas_biomass, cruise_meta$Season, cruise_meta$Year),
       pw = pw, sst = sst_fit)
}

# ── Run replicates in parallel until N_BOOT are complete ─────────────────────
n_cores <- max(1, detectCores() - 1)
cl <- makeCluster(n_cores)
clusterExport(cl, ls())
invisible(clusterEvalQ(cl, { library(Distance); library(dplyr); library(mgcv); library(vegan) }))

results <- list(); next_id <- 1
while (length(results) < N_BOOT) {
  ids   <- next_id:(next_id + ceiling(1.3 * (N_BOOT - length(results))) + 10)
  batch <- setNames(pblapply(ids, run_one_replicate, cl = cl), ids)
  results <- c(results, Filter(Negate(is.null), batch))
  next_id <- max(ids) + 1
}
stopCluster(cl)

# Keep the first N_BOOT complete replicates, in order
results <- results[seq_len(N_BOOT)]
n_drawn <- as.integer(names(results)[N_BOOT])
message(N_BOOT, " complete replicates from ", n_drawn, " drawn")
write.csv(data.frame(replicates = N_BOOT, drawn = n_drawn),
          file.path(gam_path, "bootstrap_replicates.csv"), row.names = FALSE)

# ── Collect results into replicate x value matrices ──────────────────────────
get_mat <- function(field, sp = NULL) do.call(rbind, lapply(results, function(r)
  if (is.null(sp)) r[[field]] else r[[field]][[sp]]))
get_arr <- function(field) aperm(simplify2array(lapply(results, `[[`, field)), c(3, 1, 2))

# =============================================================================
# plot_density_trends.R
#
# Reads saved bootstrap + GAM estimate CSVs and generates publication figures.
#
# Figures saved to figures/:
#   {sp}_density_trend.png        — individual species density trends
#   baleen_density_trends.png     — 4-row × 1-col long-form trend panel
#   toothed_density_trends.png    — 6-row × 1-col long-form trend panel
#   baleen_seasonal_means.png     — 4-row × 1-col seasonal means (all seasons on x-axis)
#   toothed_seasonal_means.png    — 6-row × 1-col seasonal means (all seasons on x-axis)
#
# M. N. Alksne
# =============================================================================

library(dplyr)
library(png)

# ── Paths ──────────────────────────────────────────────────────────────────────
proj_path <- "I:/Ch_2.5_CalCOFI_visual_density/CalCOFI_bootstrap_density"
gam_path  <- file.path(proj_path, "gam_estimates")
fig_path  <- file.path(proj_path, "figures")
img_path  <- "I:/Ch_2.5_CalCOFI_visual_density/manuscript/cetacean_png"
dir.create(fig_path, recursive = TRUE, showWarnings = FALSE)

# ── Per-species image dimensions (inches) ─────────────────────────────────────
IMG_W_IN <- c(
  BM = 1.8, BP = 1.8, ER = 1.8, MN = 1.8,
  DC = 1.8, DD = 1.8, GG = 1.8, LO = 1.8, PD = 1.8, TT = 1.8
)
IMG_H_IN <- c(
  BM = 0.6, BP = 0.6, ER = 0.6, MN = 0.6,
  DC = 1,  DD = 0.6, GG = 0.6, LO = 0.6, PD = 0.6, TT = 0.6
)

# ── Pre-load species images (once) ────────────────────────────────────────────
SP_IMGS <- setNames(
  lapply(c("BM","BP","DC","DD","ER","GG","LO","MN","PD","TT"), function(sp) {
    f <- file.path(img_path, paste0(sp, ".png"))
    if (file.exists(f)) readPNG(f) else NULL
  }),
  c("BM","BP","DC","DD","ER","GG","LO","MN","PD","TT")
)

# ── Constants ──────────────────────────────────────────────────────────────────
SEASON_LEVELS  <- c("Winter", "Spring", "Summer", "Fall")
SEASON_COLOURS <- c(Winter = "#4575b4", Spring = "#74c476",
                    Summer = "#fd8d3c", Fall   = "#8c510a")

SP_CODES <- c("BM","BP","DC","DD","DSP","ER","GG","LO","MN","PD","TT","UC","UD","ULW")

BALEEN  <- c("BM", "BP", "MN", "ER")
TOOTHED <- c("DD", "DC", "GG", "TT", "LO", "PD")

SP_NAMES <- c(
  BM  = "Blue whale",
  BP  = "Fin whale",
  ER  = "Gray whale",
  MN  = "Humpback whale",
  DC  = "Long-beaked common dolphin",
  DD  = "Short-beaked common dolphin",
  DSP = "Delphinid sp.",
  GG  = "Risso's dolphin",
  LO  = "Pacific white-sided dolphin",
  PD  = "Dall's porpoise",
  TT  = "Bottlenose dolphin",
  UC  = "Unid. cetacean",
  UD  = "Unid. dolphin",
  ULW = "Unid. large whale"
)

# ── Data loaders ───────────────────────────────────────────────────────────────
load_annual <- function(sp) {
  f <- file.path(gam_path, paste0(sp, "_annual_density.csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, na.strings = "NA") %>%
    rename(Estimate = mean_density, lcl = lo95, ucl = hi95,
           n_seasons_obs = n_seasons_sampled)
}

load_gam_marginal <- function(sp) {
  f <- file.path(gam_path, paste0(sp, "_gam_estimates.csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, na.strings = "NA") %>%
    group_by(Year) %>%
    summarise(Estimate = mean(mean_density, na.rm = TRUE),
              lcl      = mean(lo95,         na.rm = TRUE),
              ucl      = mean(hi95,         na.rm = TRUE),
              .groups  = "drop")
}

load_seasonal <- function(sp) {
  f <- file.path(gam_path, paste0(sp, "_seasonal_means.csv"))
  if (!file.exists(f)) return(NULL)
  d <- read.csv(f, na.strings = "NA") %>%
    rename(Estimate = mean_density, lcl = lo95, ucl = hi95)
  d$Season <- factor(d$Season, levels = SEASON_LEVELS)
  d[order(d$Season), ]
}

load_seasonal_boot <- function(sp) {
  f <- file.path(gam_path, paste0(sp, "_seasonal_boot_matrix.csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, na.strings = "NA")
}

# ── Panel drawing helpers ──────────────────────────────────────────────────────

# Density trend panel (Campbell et al. 2015 Fig. 10 style)
draw_density_panel <- function(sp, add_xlab = TRUE, add_img = TRUE,
                               cex_main = 2.0, cex_axis = 1.6, cex_lab = 1.8) {
  annual       <- load_annual(sp)
  gam_marginal <- load_gam_marginal(sp)
  if (is.null(annual) || is.null(gam_marginal)) { plot.new(); return() }

  obs4    <- annual[!is.na(annual$Estimate) & annual$n_seasons_obs == 4, ]
  obs_lt4 <- annual[!is.na(annual$Estimate) & annual$n_seasons_obs < 4, ]

  ylim <- c(0, max(c(obs4$ucl, gam_marginal$ucl), na.rm = TRUE) * 1.05)
  if (!is.finite(ylim[2]) || ylim[2] == 0) ylim[2] <- 1

  plot(NA, xlim = c(2003.75, 2025.25), ylim = ylim,
       xlab = if (add_xlab) "Year" else "",
       ylab = expression("Density (/1000 km"^2*")"),
       main = SP_NAMES[sp], las = 1,
       cex.main = cex_main, cex.axis = cex_axis, cex.lab = cex_lab)

  # ── Species image behind data (top-right, sized in physical inches) ───────
  if (add_img) {
    img <- SP_IMGS[[sp]]
    if (!is.null(img)) {
      usr <- par("usr"); pin <- par("pin")
      xw  <- diff(usr[1:2]); yw <- diff(usr[3:4])
      iw  <- IMG_W_IN[sp] / pin[1] * xw
      ih  <- IMG_H_IN[sp] / pin[2] * yw
      rasterImage(img,
                  xleft   = usr[2] - iw  - 0.01 * xw,
                  xright  = usr[2]       - 0.01 * xw,
                  ybottom = usr[4] - ih  - 0.01 * yw,
                  ytop    = usr[4]       - 0.01 * yw)
    }
  }

  lines(gam_marginal$Year, gam_marginal$ucl, lty = 2)
  lines(gam_marginal$Year, gam_marginal$lcl, lty = 2)
  lines(gam_marginal$Year, gam_marginal$Estimate, lwd = 2)

  if (nrow(obs4) > 0) {
    arrows(obs4$Year, pmax(0, obs4$lcl), obs4$Year, obs4$ucl,
           angle = 90, code = 3, length = 0.03)
    points(obs4$Year, obs4$Estimate, pch = 19, cex = 2.0)
  }
  if (nrow(obs_lt4) > 0)
    points(obs_lt4$Year, obs_lt4$Estimate, pch = 1, cex = 2.0)
}

# Seasonal means panel (Campbell et al. 2015 Fig. 11 style).
# Connecting line segment between adjacent seasons drawn only when the 95% CI
# of the paired bootstrap difference excludes zero (Campbell et al. 2015).
draw_seasonal_panel <- function(sp, add_xlab = TRUE, add_img = TRUE,
                                cex_main = 2.0, cex_axis = 1.6, cex_lab = 1.8) {
  seas      <- load_seasonal(sp)
  seas_boot <- load_seasonal_boot(sp)
  if (is.null(seas) || nrow(seas) == 0) { plot.new(); return() }

  x    <- seq_along(SEASON_LEVELS)
  ylim <- c(0, max(seas$ucl, na.rm = TRUE) * 1.1)
  if (!is.finite(ylim[2]) || ylim[2] == 0) ylim[2] <- 1

  plot(NA, xlim = c(0.5, 4.5), ylim = ylim,
       xlab = "", ylab = expression("Density (/1000 km"^2*")"),
       main = SP_NAMES[sp], xaxt = "n", las = 1,
       cex.main = cex_main, cex.axis = cex_axis, cex.lab = cex_lab)

  if (add_xlab)
    axis(1, at = x, labels = SEASON_LEVELS, cex.axis = cex_axis)
  else
    axis(1, at = x, labels = FALSE)

  # ── Species image behind data (top-right, sized in physical inches) ───────
  if (add_img) {
    img <- SP_IMGS[[sp]]
    if (!is.null(img)) {
      usr <- par("usr"); pin <- par("pin")
      xw  <- diff(usr[1:2]); yw <- diff(usr[3:4])
      iw  <- IMG_W_IN[sp] / pin[1] * xw
      ih  <- IMG_H_IN[sp] / pin[2] * yw
      rasterImage(img,
                  xleft   = usr[2] - iw  - 0.01 * xw,
                  xright  = usr[2]       - 0.01 * xw,
                  ybottom = usr[4] - ih  - 0.01 * yw,
                  ytop    = usr[4]       - 0.01 * yw)
    }
  }

  # Draw connecting lines for all 6 pairwise comparisons when 95% CI of
  # the paired bootstrap difference includes zero (seasons not significantly
  # different). Adjacent pairs (solid); non-adjacent pairs (dashed).
  all_pairs <- list(
    list(s1 = "Winter", s2 = "Spring", adj = TRUE),
    list(s1 = "Spring", s2 = "Summer", adj = TRUE),
    list(s1 = "Summer", s2 = "Fall",   adj = TRUE),
    list(s1 = "Winter", s2 = "Summer", adj = FALSE),
    list(s1 = "Winter", s2 = "Fall",   adj = FALSE),
    list(s1 = "Spring", s2 = "Fall",   adj = FALSE)
  )
  for (pr in all_pairs) {
    s1 <- pr$s1; s2 <- pr$s2
    draw_seg <- FALSE
    if (!is.null(seas_boot) && all(c(s1, s2) %in% names(seas_boot))) {
      diffs <- seas_boot[[s1]] - seas_boot[[s2]]
      diffs <- diffs[is.finite(diffs)]
      if (length(diffs) > 10) {
        ci <- quantile(diffs, c(0.025, 0.975))
        draw_seg <- (ci[1] <= 0 && ci[2] >= 0)
      }
    }
    if (draw_seg) {
      x1 <- which(SEASON_LEVELS == s1)
      x2 <- which(SEASON_LEVELS == s2)
      y1 <- seas$Estimate[seas$Season == s1]
      y2 <- seas$Estimate[seas$Season == s2]
      if (length(y1) == 1 && length(y2) == 1)
        segments(x1, y1, x2, y2, lwd = 1.5, lty = if (pr$adj) 1 else 2)
    }
  }

  arrows(x, pmax(0, seas$lcl), x, seas$ucl,
         angle = 90, code = 3, length = 0.04)
  points(x, seas$Estimate, pch = 19, cex = 2.0)
}

# ── 1. Individual species plots ────────────────────────────────────────────────
for (sp in SP_CODES) {

  # Density trend
  annual       <- load_annual(sp)
  gam_marginal <- load_gam_marginal(sp)
  if (!is.null(annual) && !is.null(gam_marginal)) {
    obs4    <- annual[!is.na(annual$Estimate) & annual$n_seasons_obs == 4, ]
    obs_lt4 <- annual[!is.na(annual$Estimate) & annual$n_seasons_obs < 4, ]
    ylim <- c(0, max(c(obs4$ucl, gam_marginal$ucl), na.rm = TRUE) * 1.05)
    if (!is.finite(ylim[2]) || ylim[2] == 0) ylim[2] <- 1

    png(file.path(fig_path, paste0(sp, "_density_trend.png")),
        width = 7, height = 5, units = "in", res = 300)
    par(mar = c(4.5, 6, 2.5, 1))
    plot(NA, xlim = c(2003.5, 2025.5), ylim = ylim,
         xlab = "Year", ylab = expression("Density (/1000 km"^2*")"),
         main = SP_NAMES[sp], las = 1,
         cex.main = 1.6, cex.axis = 1.3, cex.lab = 1.4)
    lines(gam_marginal$Year, gam_marginal$ucl, lty = 2)
    lines(gam_marginal$Year, gam_marginal$lcl, lty = 2)
    lines(gam_marginal$Year, gam_marginal$Estimate, lwd = 2)
    if (nrow(obs4) > 0) {
      arrows(obs4$Year, pmax(0, obs4$lcl), obs4$Year, obs4$ucl,
             angle = 90, code = 3, length = 0.04)
      points(obs4$Year, obs4$Estimate, pch = 19, cex = 1.5)
    }
    if (nrow(obs_lt4) > 0)
      points(obs_lt4$Year, obs_lt4$Estimate, pch = 1, cex = 1.5)
    dev.off()
    message(sp, ": density trend saved")
  }

}

# ── 2. Multi-panel density trends: single column, tall narrow panels ───────────
# Each row = one species; 

draw_density_column_panels <- function(species, n, fig_w, fig_h) {
  par(mfrow = c(n, 1),
      mar   = c(2, 8, 1.5, 1),
      oma   = c(3, 0, 0, 0),
      mgp   = c(4, 1, 0))
  for (i in seq_along(species)) {
    sp      <- species[i]
    is_last <- i == n
    draw_density_panel(sp, add_xlab = FALSE, add_img = TRUE,
                       cex_main = 1.8, cex_axis = 1.5, cex_lab = 1.6)
    if (is_last) title(xlab = "Year", outer = TRUE, line = 1.5, cex.lab = 1.6)
  }
}

make_density_column <- function(species, filename,
                                fig_w = 10, panel_h = 1.8) {
  n     <- length(species)
  fig_h <- panel_h * n + 0.4
  png(file.path(fig_path, filename),
      width = fig_w, height = fig_h, units = "in", res = 300)
  draw_density_column_panels(species, n, fig_w, fig_h)
  dev.off()
  tiff_name <- sub("\\.png$", ".tiff", filename)
  tiff(file.path(fig_path, tiff_name),
       width = fig_w, height = fig_h, units = "in", res = 600,
       compression = "lzw")
  draw_density_column_panels(species, n, fig_w, fig_h)
  dev.off()
  message("Saved: ", filename, " and ", tiff_name)
}

make_density_column(BALEEN,  "baleen_density_trends.png",  fig_w = 12, panel_h = 2.5)
make_density_column(TOOTHED, "toothed_density_trends.png", fig_w = 12, panel_h = 2.5)

# ── 3. Multi-panel seasonal means: single column, all 4 seasons on x-axis ──────
# Each row = one species; x-axis = Winter / Spring / Summer / Fall.

draw_seasonal_column_panels <- function(species, n) {
  par(mfrow = c(n, 1),
      mar   = c(2, 8, 1.5, 1),
      oma   = c(3.5, 0, 0, 0),
      mgp   = c(4, 1, 0))
  for (i in seq_along(species)) {
    sp      <- species[i]
    is_last <- i == n
    draw_seasonal_panel(sp, add_xlab = is_last,
                        cex_main = 1.8, cex_axis = 1.5, cex_lab = 1.6)
  }
}

make_seasonal_column <- function(species, filename,
                                 fig_w = 7, panel_h = 1.8) {
  n     <- length(species)
  fig_h <- panel_h * n + 0.4
  png(file.path(fig_path, filename),
      width = fig_w, height = fig_h, units = "in", res = 300)
  draw_seasonal_column_panels(species, n)
  dev.off()
  tiff_name <- sub("\\.png$", ".tiff", filename)
  tiff(file.path(fig_path, tiff_name),
       width = fig_w, height = fig_h, units = "in", res = 600,
       compression = "lzw")
  draw_seasonal_column_panels(species, n)
  dev.off()
  message("Saved: ", filename, " and ", tiff_name)
}

make_seasonal_column(BALEEN,  "baleen_seasonal_means.png",  fig_w = 9, panel_h = 2.5)
make_seasonal_column(TOOTHED, "toothed_seasonal_means.png", fig_w = 9, panel_h = 2.5)

message("\nAll plots done. Saved to: ", fig_path)

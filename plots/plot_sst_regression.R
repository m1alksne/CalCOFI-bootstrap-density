# =============================================================================
# plot_sst_regression.R
#
# 10-panel scatter: annual density vs. SST anomaly for each BIO_SP.
# Regression line from bootstrap mean slope/intercept; dashed lines show
# 95% bootstrap confidence band for the fitted relationship (2.5th and
# 97.5th percentiles of the fitted curves across bootstrap replicates).
# Filled points: years with all 4 seasons surveyed (error bars = 95% CI).
# Open points: years with GAM-filled seasons (no CI).
# Points coloured by year (purple 2004 → orange 2025).
#
# Inputs:
#   data/sst_anomaly_annual.csv
#   data/gam_estimates/{sp}_annual_gam_bootstrap_density_2004_2025.csv
#   data/gam_estimates/sst_density_regression_2004_2025.csv
#
# M. N. Alksne
# =============================================================================

library(ggplot2)
library(dplyr)
library(gridExtra)
library(cowplot)
library(png)
library(grid)

proj_path <- "."  # run from the repository root
gam_path  <- file.path(proj_path, "gam_estimates")
div_path  <- file.path(proj_path, "diversity_estimates")
fig_path  <- file.path(proj_path, "figures")

dir.create(fig_path, showWarnings = FALSE, recursive = TRUE)

BIO_SP <- c("BM","BP","MN","ER","DD","DC","GG","TT","LO","PD")

SP_NAMES <- c(
  BM = "Blue whale",                    BP = "Fin whale",
  DC = "Long-beaked common dolphin",    DD = "Short-beaked common dolphin",
  ER = "Gray whale",                    GG = "Risso's dolphin",
  LO = "Pacific white-sided dolphin",   MN = "Humpback whale",
  PD = "Dall's porpoise",               TT = "Bottlenose dolphin"
)

# ── Load data ──────────────────────────────────────────────────────────────────
sst <- read.csv(file.path(proj_path, "data/sst_anomaly_annual.csv"))

dens_all <- bind_rows(lapply(BIO_SP, function(sp) {
  d         <- read.csv(file.path(gam_path, paste0(sp, "_annual_density.csv")))
  d$species <- sp
  d
})) %>%
  rename(Estimate = mean_density, lcl = lo95, ucl = hi95,
         n_seasons_obs = n_seasons_sampled) %>%
  left_join(sst, by = "Year") %>%
  filter(!is.na(sst_anomaly_C), !is.na(Estimate))

reg <- read.csv(file.path(div_path, "sst_regression.csv")) %>%
  rename(slope_mean = mean_slope, slope_lcl = lo95_slope, slope_ucl = hi95_slope,
         intercept_mean = mean_intercept)
env_file <- file.path(div_path, "sst_prediction_envelope.csv")
pred_env <- read.csv(env_file)

# ── Species icons (same images as the density figures) ────────────────────────
img_path <- "silhouettes"  # species silhouette PNGs
SP_IMGS  <- setNames(lapply(BIO_SP, function(sp) {
  f <- file.path(img_path, paste0(sp, ".png"))
  if (!file.exists(f)) return(NULL)
  img <- readPNG(f)
  # trim transparent borders so every icon is sized by the animal itself
  if (dim(img)[3] == 4) {
    keep_r <- which(apply(img[, , 4], 1, max) > 0.05)
    keep_c <- which(apply(img[, , 4], 2, max) > 0.05)
    img <- img[min(keep_r):max(keep_r), min(keep_c):max(keep_c), , drop = FALSE]
  }
  img
}), BIO_SP)

# ── Year colour scale ──────────────────────────────────────────────────────────
year_pal <- colorRampPalette(c("#401A80", "#F28C1A"))(22)

# ── Build one panel per species ───────────────────────────────────────────────
make_panel <- function(sp, clip_y = TRUE, show_ylab = TRUE) {
  df     <- dens_all %>% filter(species == sp)
  reg_sp <- reg      %>% filter(species == sp)

  # Bootstrap mean regression line. Coefficients are on the log scale (quasi-
  # Poisson GLM, log link -- see 02_bootstrap.R), so the predicted density
  # line is exp(intercept + slope * SST), not a direct linear combination.
  b0   <- if (!is.null(reg_sp$intercept_mean) && !is.na(reg_sp$intercept_mean))
            reg_sp$intercept_mean
          else
            mean(log(df$Estimate[df$Estimate > 0]), na.rm = TRUE) -
              reg_sp$slope_mean * mean(df$sst_anomaly_C, na.rm = TRUE)
  xrng    <- range(df$sst_anomaly_C, na.rm = TRUE)
  xl      <- seq(xrng[1], xrng[2], length.out = 100)
  line_df <- data.frame(x = xl, y = exp(b0 + reg_sp$slope_mean * xl))

  # 95% confidence band: percentiles of the fitted curves across bootstrap
  # replicates (04_community_summaries.R), over the same SST range as the line
  env_sp <- pred_env %>%
    filter(species == sp, sst_anomaly >= xrng[1], sst_anomaly <= xrng[2])
  ci_lines_df <- data.frame(
    x     = rep(env_sp$sst_anomaly, 2),
    y     = c(env_sp$lo95_density, env_sp$hi95_density),
    bound = rep(c("lcl", "ucl"), each = nrow(env_sp))
  )

  df_full    <- df %>% filter(n_seasons_obs == 4)
  df_partial <- df %>% filter(n_seasons_obs < 4)

  y_max <- if (clip_y)
             max(df$Estimate, na.rm = TRUE) * 1.3
           else
             max(df_full$ucl, na.rm = TRUE) * 1.05

  p <- ggplot(df, aes(sst_anomaly_C, Estimate)) +
    geom_line(data = ci_lines_df, aes(x = x, y = y, group = bound),
              inherit.aes = FALSE, color = "grey50", linewidth = 0.8,
              linetype = "dashed")

  p <- p +
    geom_line(data = line_df, aes(x = x, y = y),
              inherit.aes = FALSE, color = "grey25", linewidth = 1.4) +
    geom_errorbar(data = df_full, aes(ymin = lcl, ymax = ucl),
                  color = "black", width = 0.03, linewidth = 0.6,
                  na.rm = TRUE) +
    geom_point(data = df_full,    aes(color = Year), size = 3.6, shape = 19) +
    geom_point(data = df_partial, aes(color = Year), size = 3.6, shape = 1,
               stroke = 1.1) +
    scale_color_gradientn(colors = year_pal, limits = c(2004, 2025), guide = "none") +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5, 1, 1.5),
                       labels = c("-0.5", "0", "0.5", "1", "1.5")) +
    # long names wrapped; one-line names get a blank first line so every panel
    # has a two-line title and the plotting areas line up across a row
    labs(title = {
           ttl <- sub(" common dolphin$", "\ncommon dolphin",
                      sub("white-sided dolphin$", "white-sided\ndolphin", SP_NAMES[sp]))
           if (grepl("\n", ttl)) ttl else paste0(" \n", ttl)
         },
         x     = "SST anomaly (°C)",
         y     = if (show_ylab) expression("Density (/1000 km"^2*")") else NULL) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_classic(base_size = 20) +
    theme(
      aspect.ratio     = 1,
      plot.title       = element_text(size = 20, face = "bold", hjust = 0),
      axis.text        = element_text(size = 16),
      panel.grid.major = element_line(color = "grey93"),
      axis.title       = element_text(size = 18),
      legend.position  = "none",
      plot.margin      = margin(t = 6, r = 6, b = 6, l = 6)
    )

  # species icon inside the panel, below the title, in the empty top corner:
  # top-left when density increases with SST, top-right when it decreases
  if (is.null(SP_IMGS[[sp]])) return(p)
  left <- reg_sp$slope_mean > 0
  p + annotation_custom(rasterGrob(SP_IMGS[[sp]],
                                   x = unit(if (left) 0.03 else 0.97, "npc"),
                                   y = unit(0.97, "npc"),
                                   hjust = if (left) 0 else 1, vjust = 1,
                                   height = unit(0.17, "npc")))
}

# y-axis title only on the leftmost column of the 4-column grid
panel_list <- lapply(seq_along(BIO_SP), function(i)
  make_panel(BIO_SP[i], clip_y = FALSE, show_ylab = (i - 1) %% 4 == 0))

# ── Shared year colour legend ─────────────────────────────────────────────────
# Use a dummy point layer to extract the colorbar legend
legend_df  <- data.frame(Year = c(2004, 2025), x = 0, y = 0)
legend_plot <- ggplot(legend_df, aes(x, y, color = Year)) +
  geom_point(size = 3) +
  scale_color_gradientn(
    colors = year_pal, limits = c(2004, 2025),
    breaks = c(2004, 2008, 2012, 2016, 2020, 2025),
    name   = "Year",
    guide  = guide_colorbar(barheight = 14, barwidth = 1.4,
                             title.position = "top")
  ) +
  theme_void() +
  theme(legend.position = "right",
        legend.title    = element_text(size = 19, face = "bold", margin = margin(b = 12)),
        legend.text     = element_text(size = 17))

# ── Assemble grid ─────────────────────────────────────────────────────────────
shared_legend <- get_legend(legend_plot)

panels_no_leg <- panel_list

# legend fills the empty cell after the last panel; patchwork aligns the panel
# areas so the y-axis title on the left column doesn't shrink those panels
p_grid <- patchwork::wrap_plots(c(panels_no_leg, list(shared_legend)), ncol = 4)

ggsave(file.path(fig_path, "sst_density_regression_2004_2025.png"),
       p_grid, width = 15, height = 13.2, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "sst_density_regression_2004_2025.tiff"),
       p_grid, width = 15, height = 13.2, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: sst_density_regression_2004_2025.png and .tiff\n")

# ── Significant species only (bootstrap CI excludes zero) ─────────────────────
sig_sp <- BIO_SP[BIO_SP %in% reg$species[reg$slope_lcl > 0 | reg$slope_ucl < 0]]
cat("Significant species:", paste(sig_sp, collapse = ", "), "\n")

sig_panels <- lapply(seq_along(sig_sp), function(i)
  make_panel(sig_sp[i], clip_y = FALSE, show_ylab = i == 1))
sig_no_leg <- sig_panels

n_sig  <- length(sig_sp)
p_sig  <- patchwork::wrap_plots(c(sig_no_leg, list(shared_legend)), nrow = 1,
                                widths = c(rep(1, n_sig), 0.3))

ggsave(file.path(fig_path, "sst_density_regression_significant_2004_2025.png"),
       p_sig, width = n_sig * 4.6 + 1.6, height = 5.9, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "sst_density_regression_significant_2004_2025.tiff"),
       p_sig, width = n_sig * 4.6 + 1.6, height = 5.9, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: sst_density_regression_significant_2004_2025.png and .tiff\n")

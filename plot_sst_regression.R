# =============================================================================
# plot_sst_regression.R
#
# 10-panel scatter: annual density vs. SST anomaly for each BIO_SP.
# Regression line from bootstrap mean slope/intercept; dashed lines show
# 95% bootstrap prediction envelope (when available).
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

proj_path <- "I:/Ch_2.5_CalCOFI_visual_density/CalCOFI_bootstrap_density"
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
pred_env <- if (file.exists(env_file)) read.csv(env_file) else NULL

# ── Year colour scale ──────────────────────────────────────────────────────────
year_pal <- colorRampPalette(c("#401A80", "#F28C1A"))(22)

# ── Build one panel per species ───────────────────────────────────────────────
make_panel <- function(sp, clip_y = TRUE) {
  df     <- dens_all %>% filter(species == sp)
  reg_sp <- reg      %>% filter(species == sp)

  # Bootstrap mean regression line
  b0   <- if (!is.null(reg_sp$intercept_mean) && !is.na(reg_sp$intercept_mean))
            reg_sp$intercept_mean
          else
            mean(df$Estimate, na.rm = TRUE) - reg_sp$slope_mean * mean(df$sst_anomaly_C, na.rm = TRUE)
  xrng    <- range(df$sst_anomaly_C, na.rm = TRUE)
  xl      <- seq(xrng[1], xrng[2], length.out = 100)
  line_df <- data.frame(x = xl, y = b0 + reg_sp$slope_mean * xl)

  # 95% CI lines: same intercept as main line, slope_lcl / slope_ucl
  ci_lines_df <- data.frame(
    x   = rep(xl, 2),
    y   = c(b0 + reg_sp$slope_lcl * xl,
            b0 + reg_sp$slope_ucl * xl),
    bound = rep(c("lcl", "ucl"), each = length(xl))
  )

  df_full    <- df %>% filter(n_seasons_obs == 4)
  df_partial <- df %>% filter(n_seasons_obs < 4)

  y_max <- if (clip_y)
             max(df$Estimate, na.rm = TRUE) * 1.3
           else
             max(df_full$ucl, na.rm = TRUE) * 1.05

  p <- ggplot(df, aes(sst_anomaly_C, Estimate)) +
    geom_line(data = ci_lines_df, aes(x = x, y = y, group = bound),
              inherit.aes = FALSE, color = "grey50", linewidth = 0.45,
              linetype = "dashed")

  p +
    geom_line(data = line_df, aes(x = x, y = y),
              inherit.aes = FALSE, color = "grey25", linewidth = 0.9) +
    geom_errorbar(data = df_full, aes(ymin = lcl, ymax = ucl),
                  color = "black", width = 0.03, linewidth = 0.35,
                  na.rm = TRUE) +
    geom_point(data = df_full,    aes(color = Year), size = 2.5, shape = 19) +
    geom_point(data = df_partial, aes(color = Year), size = 2.5, shape = 1,
               stroke = 0.7) +
    scale_color_gradientn(colors = year_pal, limits = c(2004, 2025), guide = "none") +
    labs(title = SP_NAMES[sp],
         x     = "SST anomaly (°C)",
         y     = expression("Density (/1000 km"^2*")")) +
    coord_cartesian(ylim = c(0, y_max)) +
    theme_classic(base_size = 11) +
    theme(
      aspect.ratio     = 1,
      plot.title       = element_text(size = 10, face = "bold"),
      panel.grid.major = element_line(color = "grey93"),
      axis.title       = element_text(size = 9)
    )
}

panel_list <- lapply(BIO_SP, make_panel, clip_y = FALSE)

# ── Shared year colour legend ─────────────────────────────────────────────────
# Use a dummy point layer to extract the colorbar legend
legend_df  <- data.frame(Year = c(2004, 2025), x = 0, y = 0)
legend_plot <- ggplot(legend_df, aes(x, y, color = Year)) +
  geom_point(size = 3) +
  scale_color_gradientn(
    colors = year_pal, limits = c(2004, 2025),
    breaks = c(2004, 2008, 2012, 2016, 2020, 2025),
    name   = "Year",
    guide  = guide_colorbar(barheight = 8, barwidth = 0.9,
                             title.position = "top")
  ) +
  theme_void() +
  theme(legend.position = "right",
        legend.title    = element_text(size = 11, face = "bold"),
        legend.text     = element_text(size = 10))

# ── Assemble grid ─────────────────────────────────────────────────────────────
shared_legend <- get_legend(legend_plot)

panels_no_leg <- lapply(panel_list, function(p) p + theme(legend.position = "none"))

p_grid <- grid.arrange(
  arrangeGrob(grobs = panels_no_leg, ncol = 5),
  shared_legend,
  ncol      = 2,
  widths    = c(1, 0.08)
)

ggsave(file.path(fig_path, "sst_density_regression_2004_2025.png"),
       p_grid, width = 17, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "sst_density_regression_2004_2025.tiff"),
       p_grid, width = 17, height = 7.5, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: sst_density_regression_2004_2025.png and .tiff\n")

# ── Significant species only (bootstrap CI excludes zero) ─────────────────────
sig_sp <- BIO_SP[BIO_SP %in% reg$species[reg$slope_lcl > 0 | reg$slope_ucl < 0]]
cat("Significant species:", paste(sig_sp, collapse = ", "), "\n")

sig_panels <- lapply(sig_sp, make_panel, clip_y = FALSE)
sig_no_leg <- lapply(sig_panels, function(p) p + theme(legend.position = "none"))

n_sig  <- length(sig_sp)
p_sig  <- grid.arrange(
  arrangeGrob(grobs = sig_no_leg, ncol = n_sig),
  shared_legend,
  ncol   = 2,
  widths = c(1, 0.06)
)

ggsave(file.path(fig_path, "sst_density_regression_significant_2004_2025.png"),
       p_sig, width = n_sig * 4 + 1, height = 5, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "sst_density_regression_significant_2004_2025.tiff"),
       p_sig, width = n_sig * 4 + 1, height = 5, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: sst_density_regression_significant_2004_2025.png and .tiff\n")

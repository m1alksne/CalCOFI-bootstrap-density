# =============================================================================
# plot_nmds_bootstrap.R
#
# Four-panel NMDS figure for cetacean community composition (2004-2025).
#
# Top row:    Seasonal NMDS (abundance-weighted | biomass-weighted)
#             Points = one per Year×Season, colored by Season, 95% t-ellipses
#             by season.
# Bottom row: Annual NMDS (abundance-weighted | biomass-weighted)
#             Points = one per year, filled by year gradient, 95% t-ellipses
#             by Period (Pre/Post-heatwave).
#
# No PERMANOVA statistics on the plots; stress annotated on each panel.
#
# Inputs:
#   data/gam_estimates/annual_community_abundance_boot.rds
#   data/gam_estimates/annual_community_biomass_boot.rds
#   data/gam_estimates/{sp}_seasonal_gam_bootstrap_density_2004_2025.csv
#
# Outputs (300 dpi PNG + 600 dpi TIFF for publication):
#   figures/nmds_community_2004_2025.png
#   figures/nmds_community_2004_2025.tiff
#
# M. N. Alksne
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(vegan)
library(cowplot)

proj_path <- "I:/Ch_2.5_CalCOFI_visual_density/CalCOFI_bootstrap_density"
gam_path  <- file.path(proj_path, "gam_estimates")
div_path  <- file.path(proj_path, "diversity_estimates")
fig_path  <- file.path(proj_path, "figures")

dir.create(fig_path, showWarnings = FALSE, recursive = TRUE)

set.seed(42)

years_vec  <- 2004:2025
pre_years  <- 2004:2013
post_years <- 2014:2025

BIO_SP          <- c("BM","BP","DC","DD","ER","GG","LO","MN","PD","TT")
BODY_MASS       <- c(BM=57230, BP=42150, DC=80,    DD=80,    ER=40823,
                     GG=224,   LO=78,    MN=30408, PD=61,    TT=188)
SURVEY_AREA_KM2 <- 238494
SEASON_LEVELS   <- c("Winter","Spring","Summer","Fall")

# ── Colour scales ──────────────────────────────────────────────────────────────
year_pal      <- colorRampPalette(c("#401A80", "#F28C1A"))(22)
period_colors <- c("Pre-heatwave" = "#401A80", "Post-heatwave" = "#F28C1A")
season_colors <- c(
  "Winter" = "#4472C4",
  "Spring" = "#548135",
  "Summer" = "#C55A11",
  "Fall"   = "#7030A0"
)

# =============================================================================
# ANNUAL NMDS (bottom row)
# =============================================================================
cat("Loading annual community arrays...\n")
arr_a <- readRDS(file.path(div_path, "annual_abund_boot.rds"))
arr_b <- readRDS(file.path(div_path, "annual_biomass_boot.rds"))
cat(sprintf("  N_BOOT = %d\n", dim(arr_a)[1]))

mean_comm_a <- apply(arr_a, c(2, 3), median, na.rm = TRUE)
mean_comm_b <- apply(arr_b, c(2, 3), median, na.rm = TRUE)

cat("Running annual NMDS (abundance)...\n")
bc_a  <- vegdist(mean_comm_a, method = "bray")
ref_a <- metaMDS(bc_a, k = 2, trymax = 200, trace = FALSE)
cat(sprintf("  Stress: %.4f\n", ref_a$stress))

cat("Running annual NMDS (biomass)...\n")
bc_b  <- vegdist(mean_comm_b, method = "bray")
ref_b <- metaMDS(bc_b, k = 2, trymax = 200, trace = FALSE)
cat(sprintf("  Stress: %.4f\n", ref_b$stress))

make_annual_scores <- function(ref_nmds) {
  sc <- as.data.frame(scores(ref_nmds, "sites"))
  sc$Year   <- years_vec
  sc$Period <- factor(
    ifelse(years_vec %in% pre_years, "Pre-heatwave", "Post-heatwave"),
    levels = c("Pre-heatwave", "Post-heatwave")
  )
  sc
}

ann_scores_a <- make_annual_scores(ref_a)
ann_scores_b <- make_annual_scores(ref_b)

make_annual_panel <- function(ref_scores, stress_val, tag, subtitle) {
  key_years <- ref_scores %>% filter(Year %in% c(2004, 2014, 2025))

  ggplot(ref_scores, aes(NMDS1, NMDS2)) +
    stat_ellipse(
      aes(color = Period, group = Period),
      type = "t", level = 0.95,
      linetype = "dashed", linewidth = 1.2
    ) +
    geom_point(aes(fill = Year), shape = 21, size = 3.5,
               color = "grey25", stroke = 0.4) +
    geom_text(data = key_years, aes(label = Year),
              vjust = -1, size = 3.5, color = "grey20") +
    scale_color_manual(
      values = period_colors,
      name   = "Period",
      labels = c("Pre-heatwave (2004–2013)", "Post-heatwave (2014–2025)"),
      guide  = guide_legend(
        override.aes = list(linetype = "dashed", linewidth = 1.5, fill = NA),
        order = 1
      )
    ) +
    scale_fill_gradientn(
      colors = year_pal, limits = c(2004, 2025),
      breaks = c(2004, 2008, 2012, 2016, 2020, 2025),
      name   = "Year",
      guide  = guide_colorbar(barheight = 7, barwidth = 0.9,
                               title.position = "top", order = 2)
    ) +
    annotate("text", x = Inf, y = -Inf,
             label = sprintf("Stress = %.3f", stress_val),
             hjust = 1.08, vjust = -0.6, size = 3.8, color = "grey45") +
    scale_x_continuous(breaks = seq(-2, 2, by = 0.5)) +
    scale_y_continuous(breaks = seq(-2, 2, by = 0.5)) +
    labs(tag = tag, subtitle = subtitle, x = "NMDS1", y = "NMDS2") +
    theme_classic(base_size = 15) +
    theme(
      legend.position  = "right",
      legend.text      = element_text(size = 11),
      legend.title     = element_text(size = 12, face = "bold"),
      plot.subtitle    = element_text(size = 13, color = "grey30"),
      panel.grid.major = element_line(color = "grey93")
    )
}

p_a <- make_annual_panel(ann_scores_a, ref_a$stress, "C", "Abundance-weighted")
p_b <- make_annual_panel(ann_scores_b, ref_b$stress, "D", "Biomass-weighted")

# =============================================================================
# SEASONAL NMDS (top row)
# =============================================================================
cat("Loading seasonal community data...\n")

seas_all <- do.call(rbind, lapply(BIO_SP, function(sp) {
  f  <- file.path(gam_path, paste0(sp, "_gam_estimates.csv"))
  df <- read.csv(f)
  data.frame(Year = df$Year, Season = df$Season, Estimate = df$mean_density, species = sp)
}))

# Abundance: row = Year×Season, col = species
seas_wide_a <- pivot_wider(seas_all,
                            names_from  = species,
                            values_from = Estimate,
                            values_fill = 0)
seas_wide_a$Season <- factor(seas_wide_a$Season, levels = SEASON_LEVELS)
seas_wide_a$Period <- factor(
  ifelse(seas_wide_a$Year %in% pre_years, "Pre-heatwave", "Post-heatwave"),
  levels = c("Pre-heatwave", "Post-heatwave")
)
seas_wide_a <- seas_wide_a[order(as.integer(seas_wide_a$Season), seas_wide_a$Year), ]
seas_wide_a <- seas_wide_a[rowSums(seas_wide_a[, BIO_SP]) > 0, ]

# Biomass
seas_wide_b <- seas_wide_a
for (sp in BIO_SP) {
  seas_wide_b[[sp]] <- seas_wide_a[[sp]] * (SURVEY_AREA_KM2 / 1000) * BODY_MASS[sp]
}

cat("Running seasonal NMDS (abundance)...\n")
comm_sa <- as.matrix(seas_wide_a[, BIO_SP]); comm_sa[is.na(comm_sa)] <- 0
nmds_sa <- metaMDS(vegdist(comm_sa, method = "bray"), k = 2, trymax = 200, trace = FALSE)
cat(sprintf("  Stress: %.4f\n", nmds_sa$stress))

cat("Running seasonal NMDS (biomass)...\n")
comm_sb <- as.matrix(seas_wide_b[, BIO_SP]); comm_sb[is.na(comm_sb)] <- 0
nmds_sb <- metaMDS(vegdist(comm_sb, method = "bray"), k = 2, trymax = 200, trace = FALSE)
cat(sprintf("  Stress: %.4f\n", nmds_sb$stress))

make_seas_scores <- function(nmds, meta_df) {
  sc        <- as.data.frame(scores(nmds, "sites"))
  sc$Year   <- meta_df$Year
  sc$Season <- meta_df$Season
  sc
}
sc_sa <- make_seas_scores(nmds_sa, seas_wide_a)
sc_sb <- make_seas_scores(nmds_sb, seas_wide_b)

make_seasonal_panel <- function(scores, stress_val, tag, subtitle) {
  ggplot(scores, aes(NMDS1, NMDS2)) +
    stat_ellipse(
      aes(color = Season, group = Season),
      type = "t", level = 0.95,
      linetype = "dashed", linewidth = 1.2
    ) +
    geom_point(aes(color = Season), shape = 16, size = 2.8, alpha = 0.85) +
    scale_color_manual(
      values = season_colors,
      name   = "Season",
      guide  = guide_legend(
        override.aes = list(size = 4, linetype = "blank"),
        order = 1
      )
    ) +
    annotate("text", x = Inf, y = -Inf,
             label = sprintf("Stress = %.3f", stress_val),
             hjust = 1.08, vjust = -0.6, size = 3.8, color = "grey45") +
    scale_x_continuous(breaks = seq(-2, 2, by = 0.5)) +
    scale_y_continuous(breaks = seq(-2, 2, by = 0.5)) +
    labs(tag = tag, subtitle = subtitle, x = "NMDS1", y = "NMDS2") +
    theme_classic(base_size = 15) +
    theme(
      legend.position  = "right",
      legend.text      = element_text(size = 11),
      legend.title     = element_text(size = 12, face = "bold"),
      plot.subtitle    = element_text(size = 13, color = "grey30"),
      panel.grid.major = element_line(color = "grey93")
    )
}

p_sa <- make_seasonal_panel(sc_sa, nmds_sa$stress, "A", "Abundance-weighted")
p_sb <- make_seasonal_panel(sc_sb, nmds_sb$stress, "B", "Biomass-weighted")

# =============================================================================
# Assemble 4-panel figure
# =============================================================================
# Extract legends separately for the two row types
seas_legend   <- get_plot_component(p_sa, "guide-box-right")
annual_legend <- get_plot_component(p_a,  "guide-box-right")

# Top row: seasonal panels (A, B) + season legend
top_row <- plot_grid(
  p_sa + theme(legend.position = "none"),
  p_sb + theme(legend.position = "none"),
  seas_legend,
  ncol = 3, align = "h", axis = "tb",
  rel_widths = c(1, 1, 0.28)
)

# Bottom row: annual panels (C, D) + year/period legend
bot_row <- plot_grid(
  p_a + theme(legend.position = "none"),
  p_b + theme(legend.position = "none"),
  annual_legend,
  ncol = 3, align = "h", axis = "tb",
  rel_widths = c(1, 1, 0.28)
)

p_out <- plot_grid(top_row, bot_row, nrow = 2, align = "v")

# Save 300 dpi PNG and 600 dpi TIFF for publication
ggsave(file.path(fig_path, "nmds_community_2004_2025.png"),
       p_out, width = 16, height = 14, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "nmds_community_2004_2025.tiff"),
       p_out, width = 16, height = 14, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: nmds_community_2004_2025.png and .tiff\n")

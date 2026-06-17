# =============================================================================
# plot_shannon_diversity.R
#
# Stacked area plots of annual Shannon H (abundance- and biomass-weighted),
# coloured by per-species contribution (-p_i * ln(p_i)).
# Total H shown as a black line on top. No CI ribbon (uncertainty reported
# separately from the bootstrap summary CSVs).
#
# Inputs:
#   data/gam_estimates/shannon_H_abundance_species_contrib_2004_2025.csv
#   data/gam_estimates/shannon_H_biomass_species_contrib_2004_2025.csv
#   data/gam_estimates/shannon_H_abundance_annual_2004_2025.csv
#   data/gam_estimates/shannon_H_biomass_annual_2004_2025.csv
#
# M. N. Alksne
# =============================================================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(cowplot)

proj_path <- "I:/Ch_2.5_CalCOFI_visual_density/CalCOFI_bootstrap_density"
div_path  <- file.path(proj_path, "diversity_estimates")
fig_path  <- file.path(proj_path, "figures")

dir.create(fig_path, showWarnings = FALSE, recursive = TRUE)

# ── Species metadata ───────────────────────────────────────────────────────────
# Stack order: bottom → top (baleen whales first, then odontocetes)
STACK_ORDER <- c("BM","BP","MN","ER","PD","LO","GG","TT","DD","DC")

SP_COLOURS <- c(
  BM = "#35287F", BP = "#3256B6", MN = "#0DA7CA", ER = "#20BCDB",
  DD = "#DCB28C", DC = "#FD8C1E", GG = "#A1C646", TT = "#DEC02E",
  LO = "#59C47B", PD = "#21B9A4"
)

SP_NAMES <- c(
  BM = "Blue whale",                       BP = "Fin whale",
  DC = "Long-beaked common dolphin",       DD = "Short-beaked common dolphin",
  ER = "Gray whale",                       GG = "Risso's dolphin",
  LO = "Pacific white-sided dolphin",      MN = "Humpback whale",
  PD = "Dall's porpoise",                  TT = "Bottlenose dolphin"
)

# ── Load data ──────────────────────────────────────────────────────────────────
ha_contrib <- read.csv(file.path(div_path, "shannon_abund_contrib.csv"))
hb_contrib <- read.csv(file.path(div_path, "shannon_biomass_contrib.csv"))

# Pivot to long; STACK_ORDER levels put BM at bottom, DC at top
ha_long <- pivot_longer(ha_contrib, -Year, names_to = "species", values_to = "contribution") %>%
  mutate(species = factor(species, levels = STACK_ORDER))

hb_long <- pivot_longer(hb_contrib, -Year, names_to = "species", values_to = "contribution") %>%
  mutate(species = factor(species, levels = STACK_ORDER))

# ── Shared theme ───────────────────────────────────────────────────────────────
theme_sh <- theme_classic(base_size = 16) +
  theme(
    legend.position    = "right",
    legend.text        = element_text(size = 11),
    legend.title       = element_text(size = 12, face = "bold"),
    panel.grid.major.y = element_line(color = "grey93"),
    axis.title.x       = element_text(margin = margin(t = 8))
  )

sp_fill <- scale_fill_manual(
  values = SP_COLOURS,
  labels = SP_NAMES,
  name   = "Species",
  breaks = STACK_ORDER   # legend top→bottom matches stack top→bottom
)

# ── Panel A: abundance-weighted ───────────────────────────────────────────────
p_abund <- ggplot(ha_long, aes(Year, contribution, fill = species)) +
  geom_col(position = "stack", width = 0.8) +
  sp_fill +
  scale_x_continuous(breaks = seq(2004, 2024, by = 4)) +
  labs(tag = "A", x = NULL, y = "Shannon H (abundance-weighted)") +
  theme_sh

# ── Panel B: biomass-weighted ─────────────────────────────────────────────────
p_biomass <- ggplot(hb_long, aes(Year, contribution, fill = species)) +
  geom_col(position = "stack", width = 0.8) +
  sp_fill +
  scale_x_continuous(breaks = seq(2004, 2024, by = 4)) +
  labs(tag = "B", x = "Year", y = "Shannon H (biomass-weighted)") +
  theme_sh

# ── Combine and save ──────────────────────────────────────────────────────────
shared_legend <- get_plot_component(
  p_abund + theme(legend.position = "right"),
  "guide-box-right"
)

p_grid <- plot_grid(
  p_abund  + theme(legend.position = "none"),
  p_biomass + theme(legend.position = "none"),
  ncol = 1, align = "v", axis = "lr"
)

p_out <- plot_grid(p_grid, shared_legend, rel_widths = c(1, 0.28))

ggsave(file.path(fig_path, "shannon_diversity_2004_2025.png"),
       p_out, width = 13, height = 10, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "shannon_diversity_2004_2025.tiff"),
       p_out, width = 13, height = 10, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: shannon_diversity_2004_2025.png and .tiff\n")

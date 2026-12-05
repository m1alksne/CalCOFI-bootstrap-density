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

proj_path <- "."  # run from the repository root
div_path  <- file.path(proj_path, "diversity_estimates")
fig_path  <- file.path(proj_path, "figures")

dir.create(fig_path, showWarnings = FALSE, recursive = TRUE)

# ── Species metadata ───────────────────────────────────────────────────────────
# Stack order: bottom → top (baleen whales first, then odontocetes)
STACK_ORDER <- c("BM","BP","MN","ER","PD","LO","GG","TT","DD","DC")

SP_COLOURS <- c(
  BM = "#5D75CA", BP = "#343E4F", MN = "#52A1B3", ER = "#7E7E7E",
  DD = "#E9EC7C", DC = "#B57300", GG = "#7E6B4E", TT = "#FFBABE",
  LO = "#00530B", PD = "#6B2896"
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
theme_sh <- theme_classic(base_size = 19) +
  theme(
    legend.position    = "right",
    legend.text        = element_text(size = 21),
    axis.text          = element_text(size = 16),
    legend.title       = element_text(size = 17, face = "bold"),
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
  labs(tag = "A", subtitle = "Abundance-weighted", x = NULL, y = "Shannon H′") +
  theme_sh

# ── Panel B: biomass-weighted ─────────────────────────────────────────────────
p_biomass <- ggplot(hb_long, aes(Year, contribution, fill = species)) +
  geom_col(position = "stack", width = 0.8) +
  sp_fill +
  scale_x_continuous(breaks = seq(2004, 2024, by = 4)) +
  labs(tag = "B", subtitle = "Biomass-weighted", x = "Year", y = "Shannon H′") +
  theme_sh

# ── Combine and save ──────────────────────────────────────────────────────────
shared_legend <- get_plot_component(
  p_abund + theme(legend.position = "bottom") + guides(fill = guide_legend(ncol = 2, byrow = TRUE, title = NULL)),
  "guide-box-bottom"
)

p_grid <- plot_grid(
  p_abund  + theme(legend.position = "none"),
  p_biomass + theme(legend.position = "none"),
  ncol = 1, align = "v", axis = "lr"
)

p_out <- plot_grid(p_grid, shared_legend, ncol = 1, rel_heights = c(1, 0.3))

ggsave(file.path(fig_path, "shannon_diversity_2004_2025.png"),
       p_out, width = 10.5, height = 10.8, dpi = 300, bg = "white")
ggsave(file.path(fig_path, "shannon_diversity_2004_2025.tiff"),
       p_out, width = 10.5, height = 10.8, dpi = 600, bg = "white",
       compression = "lzw")

cat("Saved: shannon_diversity_2004_2025.png and .tiff\n")

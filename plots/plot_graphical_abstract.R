# =============================================================================
# plot_graphical_abstract.R
#
# Graphical abstract (Global Change Biology):
#   top    — annual SST anomaly as warming stripes, heatwave years marked
#   centre — bootstrap-mean GAM trend for species with significant trends,
#            log density rescaled 0–1 per species, icon at the 2025 end
#   right  — period-mean Shannon H' split into species contributions
#            (same height = alpha unchanged; different segments = composition shifted)
#
# M. N. Alksne
# =============================================================================

library(ggplot2)
library(dplyr)
library(cowplot)
library(png)
library(grid)

proj_path <- "."  # run from the repository root
run_path  <- proj_path  # point at an archive/run_* folder to plot an older run
gam_path  <- file.path(run_path, "gam_estimates")
div_path  <- file.path(run_path, "diversity_estimates")
fig_path  <- file.path(proj_path, "figures")
img_path  <- "silhouettes"  # species silhouette PNGs

# Species shown in the two trend panels
TREND_GROUPS <- list("Baleen whales"  = c("MN", "BM", "BP"),
                     "Toothed whales" = c("DC", "LO", "PD"))
TREND_SP <- unlist(TREND_GROUPS, use.names = FALSE)
# show GAM 95% CIs as dashed lines (Rscript plot_graphical_abstract.R noci for lines only)
SHOW_CI  <- !("noci" %in% commandArgs(trailingOnly = TRUE))
OUT_NAME <- if (SHOW_CI) "graphical_abstract_ci.png" else "graphical_abstract.png"
# diversity panel weighting: biomass (default) or abundance ("abund" argument)
DIV_ABUND <- "abund" %in% commandArgs(trailingOnly = TRUE)
if (DIV_ABUND) OUT_NAME <- sub("\\.png$", "_abund.png", OUT_NAME)
# colour-blind-safe palette (min CIEDE2000 >= 14.8 under deuteranopia/protanopia, >= 12 tritanopia)
SP_COL <- c(
  BM = "#5D75CA", BP = "#343E4F", MN = "#52A1B3", ER = "#7E7E7E",
  DD = "#E9EC7C", DC = "#B57300", GG = "#7E6B4E", TT = "#FFBABE",
  LO = "#00530B", PD = "#6B2896"
)
SP_LAB <- c(MN = "Humpback whale", BM = "Blue whale", BP = "Fin whale",
            DC = "Long-beaked\ncommon dolphin", LO = "Pacific white-\nsided dolphin",
            PD = "Dall's porpoise")
DIV_COL <- SP_COL
DIV_LAB <- c(MN = "Humpback", BM = "Blue", BP = "Fin", ER = "Gray",
             DC = "Long-beaked common", DD = "Short-beaked common",
             LO = "Pacific white-sided", PD = "Dall's porpoise",
             GG = "Risso's", TT = "Bottlenose")
HW <- data.frame(xmin = c(2013.5, 2024.5), xmax = c(2016.5, 2025.5))
X_LIM <- c(2004, 2025)

theme_ga <- theme_void(base_size = 16) +
  theme(plot.margin = margin(4, 6, 4, 40))

# ── SST stripes ────────────────────────────────────────────────────────────────
sst <- read.csv(file.path(proj_path, "data", "sst_anomaly_annual.csv"))
lim <- max(abs(sst$sst_anomaly_C))
p_sst <- ggplot(sst, aes(Year, 1, fill = sst_anomaly_C)) +
  geom_tile(width = 1, height = 1) +
  # dashed separators between years; heatwave boxes are drawn on top
  annotate("segment", x = 2004.5:2024.5, xend = 2004.5:2024.5, y = 0.5, yend = 1.5,
           colour = "grey50", linetype = 2, linewidth = 0.35) +
  annotate("rect", xmin = 2003.5, xmax = 2025.5, ymin = 0.5, ymax = 1.5, fill = NA,
           colour = "grey40", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#08306B", "#4292C6", "#FFFFFF", "#EF6548", "#99000D"),
                       limits = c(-lim, lim), guide = "none") +
  geom_rect(data = HW, aes(xmin = xmin, xmax = xmax, ymin = 0.5, ymax = 1.5),
            inherit.aes = FALSE, fill = NA, colour = "black", linewidth = 0.9) +
  annotate("text", x = c(2015, 2025), y = 1.6, vjust = 0, lineheight = 0.9,
           label = c("2014–2016\nmarine heatwave", "2025\nmarine heatwave"),
           size = 4.4, fontface = "bold") +
  # trailing spaces pad the label away from the strip (x must stay inside the scale limits)
  annotate("text", x = 2003.5, y = 1, label = "Sea surface   \ntemperature   \nanomalies   ",
           hjust = 1, size = 4.2, lineheight = 0.9) +
  scale_x_continuous(limits = X_LIM + c(-0.5, 6.9), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 2.45)) +
  coord_cartesian(clip = "off") + theme_ga

# ── GAM trend curves ──────────────────────────────────────────────────────────
trend <- bind_rows(lapply(TREND_SP, function(sp) {
  g <- read.csv(file.path(gam_path, paste0(sp, "_gam_estimates.csv")))
  # season-averaged GAM mean and 95% CI (same as the solid/dashed lines in Figs 5 & 7)
  a <- aggregate(cbind(mean_density, lo95, hi95) ~ Year, g, mean)
  # each species normalised to its own 0-1 range: curves show direction and
  # timing only; the size of the change is given by the rate in the label.
  # With SHOW_CI the 0-1 range spans the CI envelope (lowest lower limit = 0,
  # highest upper limit = 1), so the curve keeps its size relative to its
  # uncertainty, as in Figs 5 & 7.
  lo <- if (SHOW_CI) min(a$lo95) else min(a$mean_density)
  hi <- if (SHOW_CI) max(a$hi95) else max(a$mean_density)
  sc <- function(x) (x - lo) / (hi - lo)
  data.frame(sp = sp, Year = a$Year, y = sc(a$mean_density),
             ylo = sc(a$lo95), yhi = sc(a$hi95))
}))
# average annual rate of change (bootstrap mean r, Eq. 2) for each label
RATE <- sapply(TREND_SP, function(sp)
  read.csv(file.path(gam_path, paste0(sp, "_annual_pct_change.csv")))$mean_pct_change)
RATE_LAB <- sprintf("%s%.0f%% per year", ifelse(RATE > 0, "+", "−"), abs(RATE))
names(RATE_LAB) <- TREND_SP

load_icon <- function(sp) {
  f <- file.path(img_path, paste0(sp, ".png"))
  if (!file.exists(f)) return(array(0, c(1, 1, 4)))  # no silhouette: blank
  img <- readPNG(f)
  if (dim(img)[3] == 4) {
    r <- which(apply(img[, , 4], 1, max) > 0.05); c <- which(apply(img[, , 4], 2, max) > 0.05)
    img <- img[min(r):max(r), min(c):max(c), , drop = FALSE]
  }
  img
}

make_trend_panel <- function(group, show_x, icon_scale = 1) {
  d <- trend[trend$sp %in% TREND_GROUPS[[group]], ]
  ends <- d %>% filter(Year == max(Year)) %>% arrange(y)
  # label blocks evenly spaced in the order of their 2025 values
  ends$y_icon <- seq(0.04, 0.80, length.out = nrow(ends))
  p <- ggplot(d, aes(Year, y, colour = sp)) +
    { if (SHOW_CI) geom_ribbon(aes(ymin = ylo, ymax = yhi, fill = sp), colour = NA, alpha = 0.15) } +
    { if (SHOW_CI) geom_line(aes(y = ylo, group = sp), colour = "grey55", linetype = 2, linewidth = 0.5) } +
    { if (SHOW_CI) geom_line(aes(y = yhi, group = sp), colour = "grey55", linetype = 2, linewidth = 0.5) } +
    geom_line(linewidth = 2.2, lineend = "round") +
    annotate("text", x = 2004, y = 1.06, label = group, hjust = 0, vjust = 1,
             size = 5, fontface = "bold") +
    scale_colour_manual(values = SP_COL, guide = "none") +
    scale_fill_manual(values = SP_COL, guide = "none") +
    scale_x_continuous(limits = X_LIM + c(-0.5, 6.9), breaks = c(2004, 2014, 2025),
                       expand = c(0, 0)) +
    scale_y_continuous(breaks = c(0, 0.5, 1), limits = c(-0.04, 1.08), expand = c(0, 0)) +
    labs(x = NULL, y = "Normalized density trend") +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 16) +
    theme(axis.title.y = element_text(face = "bold"),
          axis.text.y = element_text(size = 14, colour = "black"),
          axis.text.x = if (show_x) element_text(size = 15, colour = "black") else element_blank(),
          axis.ticks.x = if (show_x) element_line() else element_blank(),
          plot.margin = margin(4, 6, 4, 40))
  for (i in seq_len(nrow(ends))) {
    # block: icon on top, then species name, then rate
    sp <- ends$sp[i]; yi <- ends$y_icon[i]
    n_lines <- lengths(regmatches(SP_LAB[sp], gregexpr("\n", SP_LAB[sp]))) + 1
    y_rate  <- yi
    y_name  <- y_rate + 0.055 * n_lines
    p <- p +
      annotation_custom(rasterGrob(load_icon(sp), interpolate = TRUE, x = 0, hjust = 0),
                        xmin = 2026.1, xmax = 2026.1 + 3.8 * icon_scale,
                        ymin = y_name + 0.01, ymax = y_name + 0.01 + 0.19 * icon_scale) +
      annotate("text", x = 2026.1, y = y_name, label = SP_LAB[sp], hjust = 0, vjust = 1,
               size = 3.9, colour = SP_COL[sp], fontface = "bold", lineheight = 0.85) +
      annotate("text", x = 2026.1, y = y_rate, label = RATE_LAB[sp],
               hjust = 0, vjust = 1, size = 3.9, colour = SP_COL[sp])
  }
  p
}
p_baleen  <- make_trend_panel("Baleen whales",  show_x = TRUE, icon_scale = 1.34)
p_toothed <- make_trend_panel("Toothed whales", show_x = FALSE)

# ── Diversity: period-mean H' split by species ──────────────────────────────
hc <- read.csv(file.path(div_path, if (DIV_ABUND) "shannon_abund_contrib.csv"
                                    else "shannon_biomass_contrib.csv"))
per <- factor(ifelse(hc$Year <= 2013, "2004–2013", "2014–2025"),
              levels = c("2004–2013", "2014–2025"))
m <- sapply(split(hc[, -1], per), colMeans)
DIV_ORDER <- c("DC", "DD", "TT", "GG", "LO", "PD", "MN", "BP", "BM", "ER")  # top to bottom
bars <- do.call(rbind, lapply(DIV_ORDER,
  function(s) data.frame(sp = s, period = colnames(m), h = m[s, ])))
bars$sp <- factor(bars$sp, levels = DIV_ORDER)
tot <- colSums(m)

p_div <- ggplot(bars, aes(period, h, fill = sp)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.4) +
  scale_fill_manual(values = DIV_COL, labels = DIV_LAB, name = NULL) +
  guides(fill = guide_legend(ncol = 2, keywidth = unit(0.45, "cm"),
                             keyheight = unit(0.45, "cm"))) +
  annotate("text", x = 1:2, y = tot + max(tot) * 0.05, label = sprintf("%.2f", tot), size = 4.6) +
  scale_y_continuous(limits = c(0, max(tot) * 1.09), expand = c(0, 0)) +
  labs(x = NULL, y = "Alpha diversity",
       title = "Alpha diversity: no change\nBeta diversity: shifted") +
  theme_classic(base_size = 16) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.y = element_text(face = "bold"),
        axis.text.x = element_text(size = 14, colour = "black"),
        plot.title = element_text(size = 15, face = "bold", hjust = 0.5, lineheight = 1.05),
        legend.position = "bottom", legend.text = element_text(size = 10.5),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(22, 10, 4, 14))

left <- plot_grid(p_sst, p_toothed, p_baleen, ncol = 1, rel_heights = c(0.32, 1, 1.07),
                  align = "v", axis = "lr")
out  <- plot_grid(left, p_div, nrow = 1, rel_widths = c(1, 0.42))

dir.create(fig_path, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(fig_path, OUT_NAME), out, width = 13, height = 8.6,
       dpi = 300, bg = "white")
cat("Saved:", OUT_NAME, "\n")

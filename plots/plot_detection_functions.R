# =============================================================================
# plot_detection_functions.R
#
# Supplemental figures of the selected detection functions
# (data/fits_all_species.rds):
#   figures/detection_functions_supp.png   fitted detection functions (Fig. S1)
#   figures/detection_function_qq.png      quantile-quantile plots (Fig. S2)
#
# M. N. Alksne
#
# To run: from the repository root,  Rscript plots/plot_detection_functions.R
# =============================================================================

library(Distance)
library(mrds)

fits_path <- "data/fits_all_species.rds"
supp_path <- "figures"
dir.create(supp_path, showWarnings = FALSE)

fits <- readRDS(fits_path)

# Ten species plus the two unidentified categories that are pro-rated (ULW, UCD)
sp_codes <- c("BM", "BP", "MN", "ER", "ULW",
              "DD", "DC", "DSP", "GG", "TT", "LO", "PD")

sp_names <- c(
  BM  = "Blue whale",
  BP  = "Fin whale",
  ER  = "Gray whale",
  MN  = "Humpback whale",
  ULW = "Unidentified large whale",
  DSP = "Unidentified common dolphin",
  PD  = "Dall's porpoise",
  LO = "Pacific white-sided dolphin",
  GG = "Risso's dolphin",
  TT = "Bottlenose dolphin",
  DC = "Long-beaked common dolphin",
  DD = "Short-beaked common dolphin"
)

# =============================================================================
# 1. Detection function plot (4 x 3 grid)
# =============================================================================
out_det <- file.path(supp_path, "detection_functions_supp.png")
png(out_det, width = 10, height = 12, units = "in", res = 300)
par(mfrow    = c(4, 3),
    mar      = c(5, 5.2, 3.2, 1),
    oma      = c(0.5, 0.5, 0.5, 0.5),
    mgp      = c(3.3, 1.0, 0),
    tcl      = -0.4,
    cex.axis = 1.6,
    cex.lab  = 1.7)

for (sp in sp_codes) {
  ddf <- fits[[sp]]$ddf
  w   <- ddf$meta.data$width
  plot(ddf,
       main       = "",
       xlab       = "Distance (m)",
       ylab       = "Detection probability",
       breaks     = seq(0, w, length.out = 16),
       showpoints = FALSE,
       lwd        = 2.5)
  title(main = sp_names[sp], font.main = 2, cex.main = 1.6, line = 1.2)
}
dev.off()
cat("Detection function plot saved.\n")

# =============================================================================
# 2. QQ plot panel (4 x 3 grid)
# =============================================================================
out_qq <- file.path(supp_path, "detection_function_qq.png")
png(out_qq, width = 10, height = 12, units = "in", res = 300)
par(mfrow    = c(4, 3),
    mar      = c(5, 5.2, 3.2, 1),
    oma      = c(0.5, 0.5, 0.5, 0.5),
    mgp      = c(3.3, 1.0, 0),
    tcl      = -0.4,
    cex.axis = 1.6,
    cex.lab  = 1.7)

for (sp in sp_codes) {
  # Same points as mrds::qqplot.ddf, drawn without asp = 1 so both axes stay 0-1
  qq <- qqplot.ddf(fits[[sp]]$ddf, plot = FALSE)
  plot(qq$edf[, 2], qq$cdf, cex = 1.2,
       xlab = "Empirical cdf", ylab = "Fitted cdf",
       xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i")
  abline(0, 1)
  title(main = sp_names[sp], font.main = 2, cex.main = 1.6, line = 1.2)
}
dev.off()
cat("QQ plot saved.\n")

cat("All supplemental outputs written to:", supp_path, "\n")

# =============================================================================
# 00_settings.R
# Libraries, paths and constants used by every stage.
# =============================================================================

library(Distance)
library(mrds)
library(dplyr)
library(mgcv)
library(vegan)
library(parallel)
library(pbapply)

# ── Paths (relative to the repository root) ───────────────────────────────────
data_path <- "data"
out_path  <- "bootstrap_estimates"
gam_path  <- "gam_estimates"
div_path  <- "diversity_estimates"

# ── Bootstrap ─────────────────────────────────────────────────────────────────
N_BOOT        <- 5000   # bootstrap replicates
CONVERT_UNITS <- 1e-6   # m to km; density is animals per 1,000 km^2
ESW_MIN_FRAC  <- 0.01   # a refit with any ESW below 1% of w counts as failed
N_PERM_INNER  <- 999    # PERMANOVA permutations per replicate

# ── Trackline detection probability g(0), Barlow & Forney (2007) ──────────────
G0_SP <- c(BM = 0.921, BP = 0.921, ER = 0.921, MN = 0.921, ULW = 0.921, UC = 0.921,
           DC = 0.856, DD = 0.856, DSP = 0.856, GG = 0.856, LO = 0.856, TT = 0.856,
           UD = 0.856, PD = 0.822)

# Common dolphins: 0.970 for groups of more than 20 animals
G0_LARGE_GROUP_SP    <- c("DC", "DD", "DSP")
G0_LARGE_GROUP       <- 0.970
LARGE_GROUP_MIN_SIZE <- 21

g0_for_sightings <- function(sp, size) {
  if (sp %in% G0_LARGE_GROUP_SP) {
    ifelse(size >= LARGE_GROUP_MIN_SIZE, G0_LARGE_GROUP, G0_SP[[sp]])
  } else {
    rep(G0_SP[[sp]], length(size))
  }
}

# ── Pro-rating of unidentified groups ─────────────────────────────────────────
UID_GROUPS <- list(
  list(uid = "DSP", targets = c("DC", "DD")),             # unidentified common dolphin
  list(uid = "ULW", targets = c("BM", "BP", "ER", "MN"))  # unidentified large whale
)
PRORATED_SP <- unlist(lapply(UID_GROUPS, `[[`, "targets"))

# ── Community analyses ────────────────────────────────────────────────────────
BIO_SP <- c("BM", "BP", "DC", "DD", "ER", "GG", "LO", "MN", "PD", "TT")

# Mean body mass (kg): Barlow et al. (2008); gray whale from Trites & Pauly (1998)
BODY_MASS <- c(BM = 57230, BP = 42150, DC = 80,  DD = 80,    ER = 15372,
               GG = 224,   LO = 78,    MN = 30408, PD = 61,  TT = 188)

SURVEY_AREA_KM2 <- 238494
PRE_YEARS       <- 2004:2013
POST_YEARS      <- 2014:2025
SEASON_LEVELS   <- c("Winter", "Spring", "Summer", "Fall")

# ── Cruise labels renamed to the labels used in all outputs ───────────────────
cruise_recode <- c(
  "CC2007-03" = "CC2007-04", "CC2007-06" = "CC2007-07",
  "CC2010-07" = "CC2010-08", "CC2010-10" = "CC2010-11",
  "CC2011-07" = "CC2011-08", "CC2012-01" = "CC2012-02",
  "CC2014-01" = "CC2014-02", "CC2014-03" = "CC2014-04",
  "CC2015-10" = "CC2015-11", "CC2017-03" = "CC2017-04"
)

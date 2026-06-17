# =============================================================================
# CalCOFI_cetacean_density_bootstrap.R
# Written by Michaela Alksne with assistance from Claude Code.
#
# Entry point for the CalCOFI cetacean bootstrap density analysis.
# Sets all libraries, paths, and constants, then runs each stage in order.
# All objects persist in the global environment across stages.
#
# Stages:
#   01_load_data.R            — effort, sightings, detection functions, lookup indices
#   02_bootstrap.R            — bootstrap replicates (parallel) + result arrays
#   03_species_summaries.R    — per-species density and GAM output CSVs
#   04_community_summaries.R  — Shannon H, Bray-Curtis, PERMANOVA, SST, NMDS
#
# Based on Campbell et al. (2015), Deep-Sea Research II 112:143-157
# =============================================================================

setwd("I:/Ch_2.5_CalCOFI_visual_density/CalCOFI_bootstrap_density")

library(Distance)
library(mrds)
library(readxl)
library(dplyr)
library(lubridate)
library(mgcv)
library(vegan)
library(parallel)
library(pbapply)

set.seed(1)

# ── Paths ──────────────────────────────────────────────────────────────────────
# All paths are relative to the repo root (set by setwd above).
# To run on a different machine, only the setwd path needs to change.
data_path <- "data"
out_path  <- "bootstrap_estimates"
gam_path  <- "gam_estimates"
div_path  <- "diversity_estimates"

dir.create(out_path, recursive = TRUE, showWarnings = FALSE)
dir.create(gam_path, recursive = TRUE, showWarnings = FALSE)
dir.create(div_path, recursive = TRUE, showWarnings = FALSE)

# ── Bootstrap settings ─────────────────────────────────────────────────────────
N_BOOT        <- 5000
CONVERT_UNITS <- 1e-6  # m to km unit conversion for density (/1000 km^2)

# ── Trackline detection probabilities g(0) per species ─────────────────────────
# Values from Barlow & Forney (2007) Table 4.
# Delphinids (DC, DD, DSP, GG, LO, TT, UD): 0.856
# Dall's porpoise (PD): 0.822
# Large whales / rorquals (BM, BP, ER, MN, UC, ULW): 0.921
G0_SP <- c(
  BM  = 0.921,  # blue whale
  BP  = 0.921,  # fin whale
  DC  = 0.856,  # long-beaked common dolphin
  DD  = 0.856,  # short-beaked common dolphin
  DSP = 0.856,  # unid. dolphin sp.
  ER  = 0.921,  # gray whale
  GG  = 0.856,  # Risso's dolphin
  LO  = 0.856,  # N. right whale dolphin
  MN  = 0.921,  # humpback whale
  PD  = 0.822,  # Dall's porpoise
  TT  = 0.856,  # bottlenose dolphin
  UC  = 0.921,  # unid. cetacean
  UD  = 0.856,  # unid. dolphin
  ULW = 0.921   # unid. large whale
)

SEASON_LEVELS <- c("Winter", "Spring", "Summer", "Fall")

# ── Biodiversity constants ─────────────────────────────────────────────────────
# 10 identified species only (excludes UC, UD, ULW, DSP)
BIO_SP <- c("BM","BP","DC","DD","ER","GG","LO","MN","PD","TT")

# Body masses (kg/individual) — Barlow et al. (2008) Table 2; ER from 90,000 lbs
BODY_MASS <- c(BM=57230, BP=42150, DC=80,    DD=80,    ER=40823,
               GG=224,   LO=78,    MN=30408, PD=61,    TT=188)

SURVEY_AREA_KM2 <- 238494  # southern CalCOFI study area (km²)
PRE_YEARS       <- 2004:2013  # pre-heatwave
POST_YEARS      <- 2014:2025  # heatwave onset + post
N_PERM_INNER    <- 999        # PERMANOVA permutations per bootstrap replicate

# ── Cruise name recode to match effort spreadsheet ─────────────────────────────
cruise_recode <- c(
  "CC2007-03" = "CC2007-04", "CC2007-06" = "CC2007-07",
  "CC2010-07" = "CC2010-08", "CC2010-10" = "CC2010-11",
  "CC2011-07" = "CC2011-08", "CC2012-01" = "CC2012-02",
  "CC2014-01" = "CC2014-02", "CC2014-03" = "CC2014-04",
  "CC2015-10" = "CC2015-11", "CC2017-03" = "CC2017-04"
)

# ── Run analysis stages ────────────────────────────────────────────────────────
source("01_load_data.R")
source("02_bootstrap.R")
source("03_species_summaries.R")
source("04_community_summaries.R")

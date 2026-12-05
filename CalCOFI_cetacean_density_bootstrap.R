# =============================================================================
# CalCOFI_cetacean_density_bootstrap.R
# Runs the full analysis. Run from the repository root:
#   Rscript CalCOFI_cetacean_density_bootstrap.R
#
# M. N. Alksne. Based on Campbell et al. (2015), Deep-Sea Research II 112:143-157.
# =============================================================================

source("00_settings.R")
for (p in c(out_path, gam_path, div_path)) dir.create(p, showWarnings = FALSE)

source("01_load_data.R")           # effort, sightings, detection functions, SST
source("02_bootstrap.R")           # bootstrap replicates
source("03_species_summaries.R")   # density, trends, seasonal means
source("04_community_summaries.R") # Shannon H, PERMANOVA, PERMDISP, SST

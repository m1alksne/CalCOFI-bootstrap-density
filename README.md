# CalCOFI Cetacean Bootstrap Density Analysis

Bootstrap-based density estimation for cetaceans surveyed during CalCOFI cruises (2004–2025) in the southern California Current Ecosystem. Produces annual and seasonal density trends for 10 species, community diversity metrics, and SST anomaly regressions.

Based on the methods of Campbell et al. (2015), *Deep-Sea Research II* 112:143–157.

---

## Species

| Code | Common name |
|------|-------------|
| BM | Blue whale |
| BP | Fin whale |
| MN | Humpback whale |
| ER | Gray whale |
| DC | Long-beaked common dolphin |
| DD | Short-beaked common dolphin |
| GG | Risso's dolphin |
| LO | Pacific white-sided dolphin |
| TT | Bottlenose dolphin |
| PD | Dall's porpoise |

Unidentified codes (DSP, UC, UD, ULW) are estimated but excluded from community analyses.

---

## Repository structure

```
CalCOFI_cetacean_density_bootstrap.R   # Entry point — sets paths, constants, runs all stages
01_load_data.R                          # Stage 1: effort, sightings, detection functions, lookup indices
02_bootstrap.R                          # Stage 2: bootstrap replicates (parallel) + result arrays
03_species_summaries.R                  # Stage 3: per-species density and GAM output CSVs
04_community_summaries.R                # Stage 4: Shannon H, Bray-Curtis, PERMANOVA, SST, NMDS

plot_density_trends.R                   # Per-species density trend + seasonal means figures
plot_nmds_bootstrap.R                   # Four-panel NMDS community composition figure
plot_sst_regression.R                   # 10-panel SST anomaly regression figure
plot_shannon_diversity.R                # Stacked Shannon H diversity figure

data/                                   # Input data (not tracked in git — see Data below)
gam_estimates/                          # Per-species GAM + density summary CSVs (generated)
diversity_estimates/                    # Community-level summary CSVs and RDS arrays (generated)
bootstrap_estimates/                    # Raw per-cruise bootstrap density matrices (generated)
figures/                                # All output figures (generated)
```

---

## Requirements

R packages (install via `install.packages()`):

**Analysis pipeline:**
`Distance`, `mrds`, `readxl`, `dplyr`, `lubridate`, `mgcv`, `vegan`, `parallel`, `pbapply`

**Plotting:**
`ggplot2`, `dplyr`, `tidyr`, `vegan`, `cowplot`, `gridExtra`, `png`

---

## How to run

### 1. Add input data

Place the following files in `data/`:

| File | Contents |
|------|----------|
| `CalCOFI_2004_2025_segments_on_effort.xlsx` | Trackline effort segments |
| `CalCOFI_2004-2025_sightings_on_effort.xlsx` | On-effort cetacean sightings |
| `det_func_tables_all_species.rds` | Pre-fitted detection function objects |
| `fits_all_species.rds` | Pre-fitted distance sampling model fits |
| `BM_standardised_2004_2025.csv` | Blue whale standardised sighting data |
| `CalCOFIStationOrder_Southern.csv` | Station order reference |
| `distance_summary.csv` | Distance sampling summary table |
| `sst_anomaly_annual.csv` | Annual SST anomaly (°C) time series |

### 2. Set bootstrap replicates

In `CalCOFI_cetacean_density_bootstrap.R`, set:

```r
N_BOOT <- 5000   # use 5–10 for testing, 5000 for production
```

### 3. Run the analysis

Open R, set your working directory, and source the entry point:

```r
setwd("I:/path/to/CalCOFI_bootstrap_density")
source("CalCOFI_cetacean_density_bootstrap.R")
```

This runs all four stages in order. Outputs are written to `gam_estimates/`, `diversity_estimates/`, and `bootstrap_estimates/`.

### 4. Generate figures

Run each plotting script independently after the analysis completes:

```r
source("plot_density_trends.R")
source("plot_nmds_bootstrap.R")
source("plot_sst_regression.R")
source("plot_shannon_diversity.R")
```

Figures are saved as 300 dpi PNG and 600 dpi TIFF to `figures/`.

---

## Key outputs

### Per-species (`gam_estimates/`)

| File | Contents |
|------|----------|
| `{sp}_annual_density.csv` | Annual mean density (± 95% CI where all seasons surveyed) |
| `{sp}_gam_estimates.csv` | GAM trend predictions by year × season (mean + 95% CI) |
| `{sp}_seasonal_means.csv` | Seasonal mean density collapsed over all years |
| `{sp}_seasonal_boot_matrix.csv` | Bootstrap seasonal means matrix (N_BOOT × 4 seasons) |
| `{sp}_partial_smooth.csv` | Year partial smooth from GAM (mean + 95% CI) |
| `{sp}_annual_pct_change.csv` | Annualised % change over study period (mean + 95% CI) |

### Community (`diversity_estimates/`)

All 95% CIs in these files are derived from the full bootstrap distribution — uncertainty is propagated from the detection function refit through to the community metric in every replicate.

| File | Contents |
|------|----------|
| `shannon_diversity.csv` | Annual Shannon H (abundance- and biomass-weighted; mean + 95% CI per year) |
| `shannon_abund_contrib.csv` | Per-species contribution to abundance-weighted H (mean across replicates, year × species) |
| `shannon_biomass_contrib.csv` | Per-species contribution to biomass-weighted H (mean across replicates, year × species) |
| `bc_heatwave.csv` | Bray-Curtis dissimilarity pre- vs. post-heatwave (mean + 95% CI, abundance- and biomass-weighted) |
| `permanova_heatwave.csv` | PERMANOVA pseudo-F (median + 95% CI) and proportion of replicates with p < 0.05, pre/post heatwave contrast |
| `permanova_seasonal.csv` | PERMANOVA across seasons (same structure as above) |
| `pairwise_bc_seasonal.csv` | Bray-Curtis dissimilarity for all 6 season pairs (mean + 95% CI) |
| `pairwise_permanova_seasonal.csv` | Pairwise PERMANOVA for all 6 season pairs (median pseudo-F + proportion significant) |
| `sst_regression.csv` | Per-species SST anomaly regression slope and intercept (mean + 95% CI) and R² |
| `sst_prediction_envelope.csv` | SST-predicted density envelope per species across the observed SST range (mean + 95% CI) |
| `annual_abund_boot.rds` | N_BOOT × years × species abundance array (full bootstrap distribution, used for NMDS) |
| `annual_biomass_boot.rds` | N_BOOT × years × species biomass array (full bootstrap distribution, used for NMDS) |
| `nmds_abund_coords.csv` | NMDS site scores from mean annual abundance community matrix |
| `nmds_biomass_coords.csv` | NMDS site scores from mean annual biomass community matrix |

---

## Study design notes

- **Study area:** Southern CalCOFI grid, 238,494 km²
- **Seasons:** Winter (Jan–Mar), Spring (Apr–Jun), Summer (Jul–Sep), Fall (Oct–Dec)
- **Annual density:** Mean of up to 4 seasonal estimates. Years missing one or more seasons use GAM-predicted values to fill; 95% CIs are only reported for years where all four seasons were surveyed.
- **Periods:** Pre-heatwave (2004–2013) and post-heatwave (2014–2025)
- **g(0) values:** From Barlow & Forney (2007) Table 4

---

## Reference

Campbell, G. S., Thomas, L., Whitaker, K., Curtis, E. A., Hildebrand, J. A., & Calambokidis, J. (2015). Inter-annual and seasonal trends in cetacean distribution, density and abundance off southern California. *Deep-Sea Research Part II: Topical Studies in Oceanography*, 112, 143–157.

Barlow, J., & Forney, K. A. (2007). Abundance and population density of cetaceans in the California Current ecosystem. *Fishery Bulletin*, 105(4), 509–526.

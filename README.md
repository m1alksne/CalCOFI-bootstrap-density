# CalCOFI cetacean bootstrap density

Code for Alksne et al., "Two decades of cetacean community change in a warming southern California Current".

## 1. Get the data

The survey data are made with CountCOFI_pipeline and stored in [CalCOFI_visual_survey_data_2004_2025](https://github.com/MarineBioAcousticsRC/CalCOFI_visual_survey_data_2004_2025). Copy these two files from the data repo into `data/`:

- `CalCOFI_cetacean_effort_segments_2004-2025.csv`
- `CalCOFI_cetacean_sightings_on_effort_2004-2025.csv`

The other inputs are already in `data/`.

## 2. Install R packages

```r
install.packages(c("Distance", "mrds", "dplyr", "tidyr", "mgcv", "vegan", "pbapply",
                   "ggplot2", "cowplot", "gridExtra", "patchwork", "png", "scales"))
```

## 3. Detection function model selection

The detection function for each species is selected before the bootstrap:

```
Rscript prep/distance_model_selection.R
```

For each species, this fits candidate detection functions (uniform, half-normal and hazard-rate keys, with forward selection of covariates by AIC) and refits the model selected for inference. It also saves perpendicular distance histograms and detection function plots. Outputs are saved in `prep/model_selection_output/`. The bootstrap reads the selected models from `data/` (`fits_all_species.rds`, `det_func_tables_all_species.rds`, `distance_summary.csv`). Adapted from code by Len Thomas.

## 4. Run the analysis

Run everything from this folder. The full run takes about 10 hours on 11 cores. For a quick test, set `N_BOOT` to 10 in `00_settings.R`.

```
Rscript CalCOFI_cetacean_density_bootstrap.R
```

Results are saved in `gam_estimates/` (density and trends) and `diversity_estimates/` (community results).

## 5. Make the tables and figures

Tables are saved in `tables/output/` and figures in `figures/`.

| Script | Makes |
|---|---|
| `tables/make_density_tables.R` | Tables 2, 4, S7, S8 |
| `tables/make_survey_effort_table.R` | Tables S1, S4 |
| `tables/make_sighting_counts_table.R` | Table S2 |
| `tables/make_body_mass_table.R` | Table S3 |
| `tables/make_detection_function_tables.R` | Tables S5, S6 |
| `tables/make_permdisp_table.R` | Table S9 |
| `plots/plot_density_trends.R` | Figs. 2–5 |
| `plots/plot_shannon_diversity.R` | Fig. 6 |
| `plots/plot_nmds_bootstrap.R` | Fig. 7 |
| `plots/plot_sst_regression.R` | Fig. 8 |
| `plots/plot_detection_functions.R` | Figs. S1, S2 |

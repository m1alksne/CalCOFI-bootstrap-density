# =============================================================================
# 01_load_data.R
#
# Loads and filters all input data, then builds lookup structures used inside
# the bootstrap loop. Run after 00_config.R.
#
# Reads:
#   data/rawData/CalCOFI_2004_2025_segments_on_effort.xlsx
#   data/rawData/CalCOFI_2004-2025_sightings_on_effort.xlsx
#   data/DistanceOutput/fits_all_species.rds
#   data/DistanceOutput/det_func_tables_all_species.rds
#   data/DistanceOutput/distance_summary.csv
#   data/DistanceOutput/For_analysis/2004_2025/BM_standardised_2004_2025.csv
#   data/sst_anomaly_annual.csv
#   CalCOFIStationOrder_Southern.csv
#
# Produces (in global environment):
#   effort_by_day, sightings, fits, det_func_tables, sp_codes, selected_rank,
#   master_labels, cruise_meta, pred_grid, years_vec, pre_yi, post_yi,
#   ys_boot_cols, ys_pred_cols, n_obs_seas, partial_newdata,
#   sight_day_index, cruise_day_rows, UID_GROUPS, sst_vals
# =============================================================================

# ── Spatial filter (bounding box) ──────────────────────────────────────────────
message("Building study area bounding box...")
stations <- read.csv(file.path(data_path, "CalCOFIStationOrder_Southern.csv"))
lon_min <- min(stations$Lon); lon_max <- max(stations$Lon)
lat_min <- min(stations$Lat); lat_max <- max(stations$Lat)
message("  Lat ", round(lat_min,3), "–", round(lat_max,3),
        " | Lon ", round(lon_min,3), "–", round(lon_max,3))

in_study_area <- function(lon, lat) {
  # as.numeric() because readxl sometimes returns coordinate columns as character
  as.numeric(lon) >= lon_min & as.numeric(lon) <= lon_max &
  as.numeric(lat) >= lat_min & as.numeric(lat) <= lat_max
}

# ── Effort ─────────────────────────────────────────────────────────────────────
message("Loading effort...")
effort_raw <- read_excel(
  file.path(data_path, "CalCOFI_2004_2025_segments_on_effort.xlsx"),
  guess_max = 7000, na = c("", "NA")
) %>% mutate(Cruise = ifelse(Cruise %in% names(cruise_recode),
                              cruise_recode[Cruise], Cruise))

effort <- effort_raw %>%
  filter(TransectFlag == "ON", SegmentLength_km > 0) %>%
  mutate(Date    = as.Date(StartDateTimeLocal),
         mid_lat = (StartLat + EndLat) / 2,
         mid_lon = (StartLon + EndLon) / 2) %>%
  filter(in_study_area(mid_lon, mid_lat))

effort_by_day <- effort %>%
  group_by(Cruise, Date) %>%
  summarise(L_km = sum(SegmentLength_km, na.rm = TRUE), .groups = "drop")

message("  ", nrow(effort_by_day), " cruise-days across ",
        length(unique(effort_by_day$Cruise)), " cruises")

# ── Sightings ──────────────────────────────────────────────────────────────────
message("Loading sightings...")
sightings_raw <- read_excel(
  file.path(data_path, "CalCOFI_2004-2025_sightings_on_effort.xlsx"),
  guess_max = 7000, na = c("", "NA")
) %>% mutate(Cruise = ifelse(Cruise %in% names(cruise_recode),
                              cruise_recode[Cruise], Cruise))

sightings <- sightings_raw %>%
  filter(OriginalEffortFlag_ON_OFF_ == "ON",
         OriginalTransect_ON_OFF_   == "ON") %>%
  filter(!is.na(perp_dist_m), !is.na(Best), !is.na(Bft)) %>%
  mutate(Species1     = toupper(Species1),
         Date         = as.Date(Date_Local_),
         f_obs_height = factor(
           ifelse(ObsHeight_m_ <= 9, "A", ifelse(ObsHeight_m_ <= 12, "B", "C")),
           levels = c("A","B","C"))) %>%
  filter(in_study_area(DecLong, DecLat))

message("  ", nrow(sightings), " sightings after filters")

# ── Detection functions and AIC-selected model specifications ──────────────────
message("Loading detection functions...")
fits            <- readRDS(file.path(data_path, "fits_all_species.rds"))
det_func_tables <- readRDS(file.path(data_path, "det_func_tables_all_species.rds"))
sp_codes        <- setdiff(names(fits), c("UC", "UD"))
message("  Species: ", paste(sp_codes, collapse = ", "))

dist_summary  <- read.csv(file.path(data_path, "distance_summary.csv"))
selected_rank <- setNames(dist_summary$AIC_ranking, dist_summary$species)
message("  Selected model ranks: ", paste(names(selected_rank), selected_rank, sep = "=", collapse = ", "))

# ── Master label list + metadata ───────────────────────────────────────────────
master_labels <- read.csv(
  file.path(data_path, "BM_standardised_2004_2025.csv"),
  na.strings = c("", "NA")
)$Label

parse_label_meta <- function(labels) {
  year  <- as.integer(regmatches(labels, regexpr("\\d{4}", labels)))
  month <- as.integer(sub(".*-(\\d+)$", "\\1", labels))
  season <- factor(
    ifelse(month %in% c(12, 1, 2), "Winter",
    ifelse(month %in% c(3, 4, 5), "Spring",
    ifelse(month %in% c(6, 7, 8), "Summer", "Fall"))),
    levels = SEASON_LEVELS
  )
  data.frame(Label = labels, Year = year, Month = month, Season = season,
             stringsAsFactors = FALSE)
}

label_meta <- parse_label_meta(master_labels)

# ── Cruise metadata and GAM prediction grid ────────────────────────────────────
all_cruises <- sort(unique(effort_by_day$Cruise))
n_cruises   <- length(all_cruises)

cruise_meta <- data.frame(Label = all_cruises, stringsAsFactors = FALSE) %>%
  left_join(label_meta, by = "Label")

pred_grid <- expand.grid(
  Year   = 2004:2025,
  Season = factor(SEASON_LEVELS, levels = SEASON_LEVELS)
)
n_pred <- nrow(pred_grid)

years_vec <- 2004:2025
pre_yi  <- which(years_vec %in% PRE_YEARS)
post_yi <- which(years_vec %in% POST_YEARS)

# Precompute year × season → boot_mat column indices and pred_grid row indices.
# Used in Phase 4 to build hybrid annual estimates without repeated which() calls.
ys_boot_cols <- setNames(
  lapply(years_vec, function(y)
    setNames(lapply(SEASON_LEVELS, function(s)
      which(cruise_meta$Year == y & as.character(cruise_meta$Season) == s)),
      SEASON_LEVELS)),
  as.character(years_vec))

ys_pred_cols <- setNames(
  lapply(years_vec, function(y)
    setNames(lapply(SEASON_LEVELS, function(s)
      which(pred_grid$Year == y & as.character(pred_grid$Season) == s)),
      SEASON_LEVELS)),
  as.character(years_vec))

# Number of seasons with effort per year (used in 03 for annual density CSV)
n_obs_seas <- vapply(as.character(years_vec), function(y)
  sum(vapply(SEASON_LEVELS, function(s) length(ys_boot_cols[[y]][[s]]) > 0L, logical(1))),
  integer(1))
## names preserved — used for keyed lookup in 03_species_summaries.R

# Season value is irrelevant for type="terms" — Summer used by convention only.
partial_newdata <- data.frame(
  Year   = years_vec,
  Season = factor("Summer", levels = SEASON_LEVELS)
)

# ── Per-day sighting index ─────────────────────────────────────────────────────
# sight_day_index[[sp]][[i]] = sightings data frame for effort_by_day row i.
# Pre-building this index avoids repeated filter operations inside the bootstrap
# loop. List subsetting with duplicated indices (days resampled >1x) automatically
# returns duplicate copies, which is the correct bootstrap-with-replacement behaviour.
message("Building per-day sighting index...")
sight_day_index <- setNames(vector("list", length(sp_codes)), sp_codes)

for (sp in sp_codes) {
  w <- fits[[sp]]$ddf$meta.data$width

  sp_sight <- sightings %>%
    filter(Species1 == sp, perp_dist_m <= w) %>%
    mutate(object = row_number()) %>%
    select(object, Cruise, Date,
           distance = perp_dist_m, ss = Bft, swell = Swell_ft_,
           size = Best, obs_height = ObsHeight_m_, f_obs_height)

  message("  ", sp, ": ", nrow(sp_sight), " sightings within w=", w, " m")

  sp_sight$day_idx <- match(
    paste(sp_sight$Cruise, sp_sight$Date),
    paste(effort_by_day$Cruise, effort_by_day$Date)
  )

  empty_df <- sp_sight[0, setdiff(names(sp_sight), "day_idx")]
  idx_list <- rep(list(empty_df), nrow(effort_by_day))
  sp_rows  <- split(sp_sight[, setdiff(names(sp_sight), "day_idx")], sp_sight$day_idx)
  for (key in names(sp_rows))
    idx_list[[as.integer(key)]] <- sp_rows[[key]]
  sight_day_index[[sp]] <- idx_list
}

# ── Cruise → effort_by_day row mapping ────────────────────────────────────────
cruise_day_rows <- split(seq_len(nrow(effort_by_day)), effort_by_day$Cruise)

# ── UID pro-rating groups ──────────────────────────────────────────────────────
# Only ULW and DSP are pro-rated. UC and UD are too taxonomically uncertain.
# ULW → large whales (BM, BP, ER, MN)
# DSP → common dolphins only (DC, DD)
UID_GROUPS <- list(
  list(uid = "DSP", targets = c("DC", "DD")),
  list(uid = "ULW", targets = c("BM", "BP", "ER", "MN"))
)

# ── SST anomaly ────────────────────────────────────────────────────────────────
message("Loading SST anomaly data...")
sst_raw    <- read.csv(file.path(data_path, "sst_anomaly_annual.csv"))
sst_lookup <- setNames(sst_raw$sst_anomaly_C, as.character(sst_raw$Year))
sst_vals   <- sst_lookup[as.character(years_vec)]  # aligned to years_vec order
message("  SST anomaly loaded for ", length(sst_vals), " years")

# =============================================================================
# 01_load_data.R
# Loads effort, sightings, detection functions and SST, and builds the per-day
# indices used by the bootstrap.
# =============================================================================

stations <- read.csv(file.path(data_path, "CalCOFIStationOrder_Southern.csv"))

in_study_area <- function(lon, lat) {
  lon >= min(stations$Lon) & lon <= max(stations$Lon) &
  lat >= min(stations$Lat) & lat <= max(stations$Lat)
}

# TRUE for points more than 10 km beyond line 76.7 (the northernmost of the six
# main lines), i.e. on the extra winter/spring lines that are not analysed
north_of_main_grid <- function(lat, lon) {
  main <- sort(as.numeric(names(which(table(stations$Line) >= 5))))
  ref  <- stations[stations$Line == main[1], ]; ref <- ref[order(ref$Sta), ]
  nxt  <- stations[stations$Line == main[2], ]
  lat0 <- mean(ref$Lat)
  xy   <- function(la, lo) cbind(lo * cos(lat0 * pi / 180) * 111.32, la * 110.57)
  a <- xy(ref$Lat[1], ref$Lon[1]); b <- xy(ref$Lat[nrow(ref)], ref$Lon[nrow(ref)])
  u <- (b - a) / sqrt(sum((b - a)^2))
  cross <- function(la, lo) { p <- xy(la, lo); (p[, 1] - a[1]) * u[2] - (p[, 2] - a[2]) * u[1] }
  -sign(mean(cross(nxt$Lat, nxt$Lon))) * cross(lat, lon) > 10
}

# ── Effort ────────────────────────────────────────────────────────────────────
effort <- read.csv(file.path(data_path, "CalCOFI_cetacean_effort_segments_2004-2025.csv"),
                   na.strings = c("", "NA"), stringsAsFactors = FALSE) %>%
  mutate(Cruise  = ifelse(Cruise %in% names(cruise_recode), cruise_recode[Cruise], Cruise),
         Date    = as.Date(StartDateTimeLocal),
         mid_lat = (StartLat + EndLat) / 2,
         mid_lon = (StartLon + EndLon) / 2) %>%
  filter(TransectFlag == "ON",
         in_study_area(mid_lon, mid_lat),
         !north_of_main_grid(mid_lat, mid_lon))

effort_by_day <- effort %>%
  group_by(Cruise, Date) %>%
  summarise(L_km = sum(SegmentLength_km), .groups = "drop")

# ── Sightings on the kept effort segments ─────────────────────────────────────
sightings_raw <- read.csv(file.path(data_path, "CalCOFI_cetacean_sightings_on_effort_2004-2025.csv"),
                          na.strings = c("", "NA"), stringsAsFactors = FALSE) %>%
  mutate(Cruise = ifelse(Cruise %in% names(cruise_recode), cruise_recode[Cruise], Cruise))

sightings <- sightings_raw %>%
  filter(OriginalEffortFlag_ON_OFF_ == "ON",
         OriginalTransect_ON_OFF_   == "ON",
         segID_ON_Effort %in% effort$SegmentID,
         !is.na(perp_dist_m), !is.na(Best), !is.na(Bft)) %>%
  mutate(Species1     = toupper(Species1),
         Date         = as.Date(Date_Time_Local_),
         f_obs_height = factor(ifelse(ObsHeight_m_ <= 9, "A", ifelse(ObsHeight_m_ <= 12, "B", "C")),
                               levels = c("A", "B", "C")))

# ── Detection functions ───────────────────────────────────────────────────────
# fits_all_species.rds: selected model for each species fitted to all data
# det_func_tables_all_species.rds / distance_summary.csv: candidate models and
# the rank of the selected one (Table S5)
fits            <- readRDS(file.path(data_path, "fits_all_species.rds"))
det_func_tables <- readRDS(file.path(data_path, "det_func_tables_all_species.rds"))
dist_summary    <- read.csv(file.path(data_path, "distance_summary.csv"))
selected_rank   <- setNames(dist_summary$AIC_ranking, dist_summary$species)
sp_codes        <- setdiff(names(fits), c("UC", "UD"))  # UC and UD are not used

# ── Cruises, years and the GAM prediction grid ────────────────────────────────
all_cruises <- sort(unique(effort_by_day$Cruise))
n_cruises   <- length(all_cruises)
month       <- as.integer(sub(".*-", "", all_cruises))
cruise_meta <- data.frame(
  Label  = all_cruises,
  Year   = as.integer(substr(all_cruises, 3, 6)),
  Season = factor(ifelse(month %in% c(12, 1, 2), "Winter",
                  ifelse(month %in% 3:5, "Spring",
                  ifelse(month %in% 6:8, "Summer", "Fall"))), levels = SEASON_LEVELS))

years_vec <- 2004:2025
n_years   <- length(years_vec)
pred_grid <- expand.grid(Year = years_vec, Season = factor(SEASON_LEVELS, levels = SEASON_LEVELS))
n_pred    <- nrow(pred_grid)
pre_yi    <- which(years_vec %in% PRE_YEARS)
post_yi   <- which(years_vec %in% POST_YEARS)

# Cruise columns and prediction-grid rows for each year and season
ys_boot_cols <- lapply(setNames(years_vec, years_vec), function(y)
  lapply(setNames(SEASON_LEVELS, SEASON_LEVELS), function(s)
    which(cruise_meta$Year == y & cruise_meta$Season == s)))
ys_pred_cols <- lapply(setNames(years_vec, years_vec), function(y)
  lapply(setNames(SEASON_LEVELS, SEASON_LEVELS), function(s)
    which(pred_grid$Year == y & pred_grid$Season == s)))
n_obs_seas <- sapply(ys_boot_cols, function(y) sum(lengths(y) > 0))

# ── Sightings of each species within truncation, indexed by survey day ────────
sight_day_index <- list()
for (sp in sp_codes) {
  w <- fits[[sp]]$ddf$meta.data$width
  sp_sight <- sightings %>%
    filter(Species1 == sp, perp_dist_m <= w) %>%
    transmute(Cruise, Date, distance = perp_dist_m, ss = Bft, swell = Swell_ft_,
              size = Best, obs_height = ObsHeight_m_, f_obs_height)
  day <- match(paste(sp_sight$Cruise, sp_sight$Date), paste(effort_by_day$Cruise, effort_by_day$Date))
  sight_day_index[[sp]] <- lapply(seq_len(nrow(effort_by_day)), function(i) sp_sight[which(day == i), ])
}
cruise_day_rows <- split(seq_len(nrow(effort_by_day)), effort_by_day$Cruise)

# ── Annual SST anomaly ────────────────────────────────────────────────────────
sst      <- read.csv(file.path(data_path, "sst_anomaly_annual.csv"))
sst_vals <- sst$sst_anomaly_C[match(years_vec, sst$Year)]

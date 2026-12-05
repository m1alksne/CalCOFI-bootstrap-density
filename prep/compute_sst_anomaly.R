# =============================================================================
# compute_sst_anomaly.R
#
# Extract annual mean SST anomaly for the CalCOFI study domain from HadISST.
#
# Method:
#   1. Read HadISST 1° monthly SST gridded product
#   2. Subset to CalCOFI bounding box (+ 0.5° buffer around station extremes)
#   3. Compute 1991–2020 monthly climatology
#   4. Compute monthly anomaly = SST - climatological monthly mean
#   5. Annual mean anomaly = mean of 12 monthly anomalies for each year
#
# Input: data/HadISST_sst.nc, from the Met Office Hadley Centre
#   (https://www.metoffice.gov.uk/hadobs/hadisst/data/download.html, HadISST_sst.nc.gz)
#
# Output:
#   data/sst_anomaly_annual.csv  (columns: Year, sst_anomaly_C)
#
# To run: from the repository root,  Rscript prep/compute_sst_anomaly.R
#
# M. N. Alksne
# =============================================================================

library(ncdf4)
library(dplyr)

hadisst_file <- "data/HadISST_sst.nc"
station_file <- "data/CalCOFIStationOrder_Southern.csv"

clim_years  <- c(1991, 2020)
study_years <- 2004:2025

# ── CalCOFI domain ──────────────────────────────────────────────────────────
stations <- read.csv(station_file)
buf <- 0.5
lat_min <- min(stations$Lat) - buf;  lat_max <- max(stations$Lat) + buf
lon_min <- min(stations$Lon) - buf;  lon_max <- max(stations$Lon) + buf
message("Domain: ", round(lat_min, 2), "–", round(lat_max, 2), "°N, ",
        round(lon_min, 2), "–", round(lon_max, 2), "°E")

# ── Read HadISST ─────────────────────────────────────────────────────────────
message("Reading HadISST...")
nc       <- nc_open(hadisst_file)
had_lon  <- ncvar_get(nc, "longitude")   # –179.5 to 179.5
had_lat  <- ncvar_get(nc, "latitude")
had_time <- ncvar_get(nc, "time")        # days since 1870-01-01

# HadISST time origin
had_dates  <- as.Date("1870-01-01") + had_time
had_years  <- as.integer(format(had_dates, "%Y"))
had_months <- as.integer(format(had_dates, "%m"))

# Grid indices within CalCOFI domain
lon_idx <- which(had_lon >= lon_min & had_lon <= lon_max)
lat_idx <- which(had_lat >= lat_min & had_lat <= lat_max)

if (length(lon_idx) == 0 || length(lat_idx) == 0)
  stop("No HadISST grid cells found in CalCOFI domain.")

message("  Grid: ", length(lon_idx), " lon × ", length(lat_idx), " lat cells")

# Read SST for domain only [lon, lat, time]
sst_raw <- ncvar_get(nc, "sst",
                     start = c(lon_idx[1], lat_idx[1], 1),
                     count = c(length(lon_idx), length(lat_idx), -1))
nc_close(nc)

# Missing-value mask (-1e30 fill)
sst_raw[sst_raw < -100] <- NA_real_

# Domain-mean monthly time series
n_months <- length(had_time)
sst_ts   <- vapply(seq_len(n_months), function(t) {
  slice <- sst_raw[, , t]
  mean(slice, na.rm = TRUE)
}, numeric(1))

# ── 1991–2020 climatology ────────────────────────────────────────────────────
clim_mask <- had_years >= clim_years[1] & had_years <= clim_years[2]
sst_clim  <- vapply(1:12, function(m)
  mean(sst_ts[clim_mask & had_months == m], na.rm = TRUE), numeric(1))

message("Monthly climatology (1991–2020): ",
        paste(round(sst_clim, 2), collapse = ", "))

# ── Monthly anomaly ──────────────────────────────────────────────────────────
sst_anom <- sst_ts - sst_clim[had_months]

# ── Annual mean anomaly 2004–2025 ────────────────────────────────────────────
annual_sst <- data.frame(
  Year          = study_years,
  sst_anomaly_C = vapply(study_years, function(yr)
    mean(sst_anom[had_years == yr], na.rm = TRUE), numeric(1))
)

message("Annual SST anomaly:")
print(annual_sst, row.names = FALSE)

# ── Save ─────────────────────────────────────────────────────────────────────
out_file <- "data/sst_anomaly_annual.csv"
write.csv(annual_sst, out_file, row.names = FALSE)
message("\nSaved: ", out_file)

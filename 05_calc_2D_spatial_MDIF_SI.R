# ==============================================================================
# 05_calc_2D_spatial_MDIF_SI.R
# Single-pass 2D spatial calculation of Multivariate Normalized Information Flow
# (Tau_21 + 95% Fisher CI) and Local Temperature System Impact (SI, Nats/yr)
# across Observed (HadCRUT5), CanESM5, EC-Earth3, and MIROC6 (1870-2019).
# Reads SSA-filtered Grand Matrix from ./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv
# ==============================================================================
library(ncdf4)
library(dplyr)

# ------------------------------------------------------------------------------
# 0. CONFIGURATION & DIRECTORY SETUP
# ------------------------------------------------------------------------------
START_YEAR   <- 1870
END_YEAR     <- 2019
MIN_VALID_N  <- 80     # Minimum valid consecutive year-pairs required per pixel
OBS_GRID_RES <- "1x1"  # "1x1" (smooth 360x180) or "5x5" (native 72x36 HadCRUT5)

GRID_DIR <- if (dir.exists("./input/gridded")) {
  "./input/gridded"
} else if (dir.exists("./gridded")) {
  "./gridded"
} else {
  stop("Cannot find gridded NetCDF directory ('./input/gridded' or './gridded')!")
}

OUT_MAP_DIR <- "./output/spatial_maps"
if (!dir.exists(OUT_MAP_DIR)) dir.create(OUT_MAP_DIR, recursive = TRUE)

obs_nc_file <- if (OBS_GRID_RES == "1x1") {
  "HadCRUT.5.1.0.0.analysis.anomalies.1x1.ensemble_ann_mean.nc"
} else {
  "HadCRUT.5.1.0.0.analysis.anomalies.ensemble_mean.nc"
}

dataset_specs <- list(
  Observed  = list(file = obs_nc_file,                                         varid = "tas_mean"),
  CanESM5   = list(file = "cmip6_tas_mon_CanESM5_ssp245.0_1_mean_50_1deg.nc",  varid = "tas"),
  EC_Earth3 = list(file = "cmip6_tas_mon_EC-Earth3_ssp245_1_mean_50_1deg.nc",  varid = "tas"),
  MIROC6    = list(file = "cmip6_tas_mon_MIROC6_ssp245_1_mean_50_000_1deg.nc", varid = "tas")
)

# ------------------------------------------------------------------------------
# 1. LOAD 1D FORCINGS & MODEL-SPECIFIC SSA INDICES FROM ./output/
# ------------------------------------------------------------------------------
ssa_gm_path <- "./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv"
if (!file.exists(ssa_gm_path)) {
  stop("Cannot find ", ssa_gm_path, " — please run 02_calc_SSA_all_indices.R first!")
}

grand_df <- read.csv(ssa_gm_path)
if (!("F_GHG" %in% colnames(grand_df))) {
  grand_df$F_GHG <- grand_df$F_CO2 + grand_df$F_NonCO2
}
grand_df <- grand_df %>% filter(Year >= START_YEAR, Year <= END_YEAR) %>% arrange(Year)

cat(sprintf("Loaded SSA-filtered Grand Matrix: %s (%d yrs: %d-%d)\n",
            ssa_gm_path, nrow(grand_df), min(grand_df$Year), max(grand_df$Year)))

# ------------------------------------------------------------------------------
# 2. HELPER: CALENDAR-SAFE NETCDF READER & [LON, LAT, TIME] STANDARDIZER
# ------------------------------------------------------------------------------
read_annual_nc_standardized <- function(filepath, varid) {
  if (!file.exists(filepath)) stop("Missing NetCDF file: ", filepath)
  ncf <- nc_open(filepath)
  on.exit(nc_close(ncf))
  
  # Detect coordinate names
  dim_names <- sapply(ncf$var[[varid]]$dim, function(d) d$name)
  lon_name  <- intersect(c("lon", "longitude", "x"), names(ncf$dim))[1]
  lat_name  <- intersect(c("lat", "latitude", "y"), names(ncf$dim))[1]
  time_name <- intersect(c("time", "t", "year"), names(ncf$dim))[1]
  
  lon <- as.numeric(ncvar_get(ncf, lon_name))
  lat <- as.numeric(ncvar_get(ncf, lat_name))
  t_raw <- as.numeric(ncvar_get(ncf, time_name))
  
  # Parse CF time units & calendar safely (handles 365_day, 360_day, gregorian, %Y%m%d)
  t_units <- ncatt_get(ncf, time_name, "units")$value
  cal_att <- ncatt_get(ncf, time_name, "calendar")
  t_cal   <- if (cal_att$hasatt) tolower(cal_att$value) else "standard"
  
  if (grepl("%Y%m%d", t_units)) {
    years <- floor(t_raw / 10000)
  } else if (grepl("^years since", tolower(t_units))) {
    orig_yr <- as.integer(sub(".*since\\s+([0-9]{4}).*", "\\1", t_units))
    years <- orig_yr + floor(t_raw + 1e-4)
  } else if (grepl("^(days|hours) since", tolower(t_units))) {
    orig_str <- sub(".*since\\s+([0-9]{4}-[0-9]{1,2}-[0-9]{1,2}).*", "\\1", t_units)
    orig_parts <- as.integer(strsplit(orig_str, "-")[[1]])
    days_vec <- if (grepl("^hours", tolower(t_units))) t_raw / 24.0 else t_raw
    
    if (t_cal %in% c("365_day", "noleap", "365day")) {
      doy_offset <- sum(c(0,31,28,31,30,31,30,31,31,30,31,30)[1:orig_parts[2]]) + (orig_parts[3] - 1)
      years <- orig_parts[1] + floor((days_vec + doy_offset + 1e-4) / 365.0)
    } else if (t_cal %in% c("360_day", "360day")) {
      doy_offset <- (orig_parts[2] - 1) * 30 + (orig_parts[3] - 1)
      years <- orig_parts[1] + floor((days_vec + doy_offset + 1e-4) / 360.0)
    } else {
      dates <- as.POSIXlt(days_vec * 86400, origin = paste0(orig_str, " 00:00:00"), tz = "UTC")
      years <- dates$year + 1900L
    }
  } else {
    # Fallback if time axis already stores integer years
    years <- as.integer(round(t_raw))
  }
  
  # Read array (collapsing any degenerate 2m height axis)
  arr <- ncvar_get(ncf, varid, collapse_degen = TRUE)
  active_dims <- dim_names[sapply(ncf$var[[varid]]$dim, function(d) d$len > 1)]
  if (length(dim(arr)) != 3) stop("Expected 3D array [lon, lat, time] in ", filepath)
  
  # Ensure strict [lon, lat, time] dimension order
  perm_idx <- match(c(lon_name, lat_name, time_name), active_dims)
  if (!any(is.na(perm_idx)) && !identical(perm_idx, 1:3)) {
    arr <- aperm(arr, perm_idx)
  }
  
  # Convert lon [0, 360] -> [-180, 180] and sort both lon and lat ascending
  lon <- ifelse(lon > 180, lon - 360, lon)
  lon_ord <- order(lon)
  lat_ord <- order(lat)
  lon <- lon[lon_ord]
  lat <- lat[lat_ord]
  arr <- arr[lon_ord, lat_ord, , drop = FALSE]
  
  # If monthly steps accidentally present, average to annual means automatically
  if (length(years) > length(unique(years)) * 6) {
    warning("Detected sub-annual steps in ", filepath, " — averaging to annual means.")
    u_yrs <- sort(unique(years))
    ann_arr <- array(NA_real_, dim = c(length(lon), length(lat), length(u_yrs)))
    for (k in seq_along(u_yrs)) {
      ann_arr[, , k] <- rowMeans(arr[, , years == u_yrs[k], drop = FALSE], dims = 2, na.rm = FALSE)
    }
    arr <- ann_arr
    years <- u_yrs
  }
  
  return(list(lon = lon, lat = lat, years = as.integer(years), arr = arr, calendar = t_cal))
}

# ------------------------------------------------------------------------------
# 3. SINGLE-PASS PIXEL ENGINE: ALL 7 NORMALIZED TAU + 95% CI + LOCAL SI
# ------------------------------------------------------------------------------
calc_pixel_mdif_and_si <- function(t_local, drivers_mat, min_n = 80) {
  # t_local: length-T vector; drivers_mat: T x (M-1) matrix
  # Build exact 1-year calendar forward transitions BEFORE removing NAs!
  nm <- length(t_local)
  valid_pair <- !is.na(t_local[1:(nm - 1)]) & !is.na(t_local[2:nm])
  N <- sum(valid_pair)
  if (N < min_n) return(NULL)
  
  # Extract valid consecutive transitions and Z-score standardize for conditioning
  full_raw <- cbind(t_local, drivers_mat)
  sd_check <- apply(full_raw[c(valid_pair, FALSE), , drop = FALSE], 2, sd, na.rm = TRUE)
  if (any(is.na(sd_check)) || any(sd_check < 1e-10)) return(NULL)
  
  # Standardize each series over its valid historical support
  mu_v <- colMeans(full_raw, na.rm = TRUE)
  sd_v <- apply(full_raw, 2, sd, na.rm = TRUE)
  full_std <- sweep(sweep(full_raw, 2, mu_v, "-"), 2, sd_v, "/")
  
  dx_all <- full_std[2:nm, , drop = FALSE] - full_std[1:(nm - 1), , drop = FALSE]
  x_val  <- full_std[1:(nm - 1), , drop = FALSE][valid_pair, , drop = FALSE]
  dx_val <- dx_all[valid_pair, , drop = FALSE]
  
  M  <- ncol(x_val)
  dt <- 1.0
  
  x_c  <- sweep(x_val,  2, colMeans(x_val),  "-")
  dx_c <- sweep(dx_val, 2, colMeans(dx_val), "-")
  
  C      <- crossprod(x_c) / (N - 1)
  invC   <- tryCatch(solve.default(C), error = function(e) NULL)
  if (is.null(invC)) return(NULL)
  
  dC_all <- crossprod(x_c, dx_c) / (N - 1)
  
  # --- Part A: Multivariate Normalized Tau & 95% Fisher CI (All 7 Drivers -> T_local) ---
  a1n   <- as.vector(invC %*% dC_all[, 1])
  T_vec <- (C[1, 2:M] / C[1, 1]) * a1n[2:M]
  
  f1 <- mean(dx_val[, 1]) - sum(a1n * colMeans(x_val))
  R1 <- as.vector(dx_val[, 1] - f1 - x_val %*% a1n)
  Q1 <- sum(R1 * R1)
  if (Q1 <= 1e-14) return(NULL)
  b1 <- sqrt(Q1 * dt / N)
  
  Z1      <- abs(a1n[1]) + sum(abs(T_vec)) + abs(0.5 * (b1^2) * invC[1, 1] / dt)
  tau_vec <- T_vec / Z1
  
  NI <- matrix(0.0, nrow = M + 2, ncol = M + 2)
  NI[1, 1]             <- N * dt / (b1^2)
  NI[M + 2, M + 2]     <- 3.0 * dt / (b1^4) * Q1 - N / (b1^2)
  NI[1, 2:(M + 1)]     <- (dt / (b1^2)) * colSums(x_val)
  NI[2:(M + 1), 1]     <- NI[1, 2:(M + 1)]
  NI[1, M + 2]         <- (2.0 * dt / (b1^3)) * sum(R1)
  NI[M + 2, 1]         <- NI[1, M + 2]
  NI[2:(M + 1), 2:(M + 1)] <- (dt / (b1^2)) * crossprod(x_val)
  NI[2:(M + 1), M + 2] <- (2.0 * dt / (b1^3)) * as.vector(crossprod(x_val, R1))
  NI[M + 2, 2:(M + 1)] <- NI[2:(M + 1), M + 2]
  
  invNI <- tryCatch(solve.default(NI), error = function(e) NULL)
  if (is.null(invNI)) return(NULL)
  
  var_a <- diag(invNI)[3:(M + 1)]
  if (any(var_a < 0)) var_a <- pmax(var_a, 0)
  err95_T_vec   <- 1.96 * sqrt(((C[1, 2:M] / C[1, 1])^2) * var_a)
  err95_tau_vec <- err95_T_vec / Z1
  
  # --- Part B: Local Temperature System Impact (SI: T_local -> Rest of System) ---
  invC_sub <- tryCatch(solve.default(C[2:M, 2:M, drop = FALSE]), error = function(e) NULL)
  SI_local <- if (!is.null(invC_sub)) {
    A      <- t(invC %*% dC_all)
    AC_sub <- A[2:M, , drop = FALSE] %*% C[, 2:M, drop = FALSE]
    sum(invC_sub * t(AC_sub)) - sum(diag(A[2:M, 2:M, drop = FALSE]))
  } else {
    NA_real_
  }
  
  return(list(
    T21       = T_vec,
    err95_T   = err95_T_vec,
    tau21     = tau_vec,
    err95_tau = err95_tau_vec,
    SI_local  = SI_local,
    N_valid   = N
  ))
}

# ------------------------------------------------------------------------------
# 4. MAIN EXECUTION LOOP OVER ALL 4 DATASETS
# ------------------------------------------------------------------------------
driver_clean_names <- c("GHG", "Aerosol", "Volcanic", "Solar", "AMO", "PDO", "SOI")
n_drv <- length(driver_clean_names)
spatial_summary <- data.frame()

for (dname in names(dataset_specs)) {
  t_start <- Sys.time()
  spec <- dataset_specs[[dname]]
  fpath <- file.path(GRID_DIR, spec$file)
  
  cat(sprintf("\n==============================================================\n"))
  cat(sprintf("Processing Dataset: %s (%s)\n", dname, spec$file))
  
  nc_obj <- read_annual_nc_standardized(fpath, spec$varid)
  
  # Align NetCDF years strictly with SSA Grand Matrix (1870-2019)
  common_yrs <- intersect(grand_df$Year, nc_obj$years)
  idx_gm <- match(common_yrs, grand_df$Year)
  idx_nc <- match(common_yrs, nc_obj$years)
  
  arr_aligned <- nc_obj$arr[, , idx_nc, drop = FALSE]
  nlon <- length(nc_obj$lon)
  nlat <- length(nc_obj$lat)
  
  cat(sprintf("  Grid: %d x %d (%d cells) | Calendar: %s | Aligned Years: %d (%d-%d)\n",
              nlon, nlat, nlon * nlat, nc_obj$calendar,
              length(common_yrs), min(common_yrs), max(common_yrs)))
  
  # Assemble the 7 spatially invariant drivers for this specific dataset
  drv_cols <- c("F_GHG", "F_Aerosol", "F_Volcanic", "F_Solar",
                paste0("AMO_", dname), paste0("PDO_", dname), paste0("SOI_", dname))
  drivers_mat <- as.matrix(grand_df[idx_gm, drv_cols])
  colnames(drivers_mat) <- driver_clean_names
  
  # Pre-allocate 3D arrays [lon, lat, driver] and 2D SI matrix [lon, lat]
  tau_arr     <- array(NA_real_, dim = c(nlon, nlat, n_drv), dimnames = list(NULL, NULL, driver_clean_names))
  err_tau_arr <- array(NA_real_, dim = c(nlon, nlat, n_drv), dimnames = list(NULL, NULL, driver_clean_names))
  T21_arr     <- array(NA_real_, dim = c(nlon, nlat, n_drv), dimnames = list(NULL, NULL, driver_clean_names))
  err_T_arr   <- array(NA_real_, dim = c(nlon, nlat, n_drv), dimnames = list(NULL, NULL, driver_clean_names))
  SI_map      <- matrix(NA_real_, nrow = nlon, ncol = nlat)
  N_map       <- matrix(0L,       nrow = nlon, ncol = nlat)
  
  # Loop across grid cells
  for (i in seq_len(nlon)) {
    if (i %% 60 == 0 || i == nlon) {
      cat(sprintf("  Progress: lon slice %3d / %3d (%.0f%%)\n", i, nlon, 100 * i / nlon))
    }
    for (j in seq_len(nlat)) {
      res <- calc_pixel_mdif_and_si(arr_aligned[i, j, ], drivers_mat, min_n = MIN_VALID_N)
      if (!is.null(res)) {
        tau_arr[i, j, ]     <- res$tau21
        err_tau_arr[i, j, ] <- res$err95_tau
        T21_arr[i, j, ]     <- res$T21
        err_T_arr[i, j, ]   <- res$err95_T
        SI_map[i, j]        <- res$SI_local
        N_map[i, j]         <- res$N_valid
      }
    }
  }
  
  # Save comprehensive .rds object per dataset
  out_rds <- file.path(OUT_MAP_DIR, sprintf("Spatial_MDIF_SI_%s_%d_%d.rds", dname, min(common_yrs), max(common_yrs)))
  saveRDS(list(
    dataset     = dname,
    lon         = nc_obj$lon,
    lat         = nc_obj$lat,
    years       = common_yrs,
    drivers     = driver_clean_names,
    tau21       = tau_arr,
    err95_tau   = err_tau_arr,
    T21         = T21_arr,
    err95_T     = err_T_arr,
    SI_local    = SI_map,
    N_valid     = N_map
  ), file = out_rds)
  
  # Cosine-latitude area weights for global spatial summary table
  cos_w <- outer(rep(1, nlon), cos(nc_obj$lat * pi / 180))
  for (drv in driver_clean_names) {
    t_slice <- tau_arr[, , drv]
    e_slice <- err_tau_arr[, , drv]
    valid_m <- !is.na(t_slice)
    sig_m   <- valid_m & (abs(t_slice) > e_slice)
    
    w_sig_pct <- 100 * sum(cos_w[sig_m]) / sum(cos_w[valid_m])
    w_mean_tau <- sum(t_slice[valid_m] * cos_w[valid_m]) / sum(cos_w[valid_m])
    
    spatial_summary <- rbind(spatial_summary, data.frame(
      Dataset           = dname,
      Driver            = drv,
      Area_Weighted_Tau = round(w_mean_tau, 4),
      Pct_Area_Sig95    = round(w_sig_pct, 1),
      Min_Sig_Tau       = if (any(sig_m)) round(min(t_slice[sig_m]), 4) else NA_real_,
      Max_Sig_Tau       = if (any(sig_m)) round(max(t_slice[sig_m]), 4) else NA_real_
    ))
  }
  
  elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)
  cat(sprintf("  Saved %s (Elapsed: %.1f s)\n", out_rds, elapsed))
}

write.csv(spatial_summary, "./output/Spatial_MDIF_Area_Summary_1870_2019.csv", row.names = FALSE)
cat("\n=== SPATIAL MD-IF AREA-WEIGHTED SUMMARY ===\n")
print(spatial_summary)


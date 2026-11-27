# ==============================================================================
# 02_calc_SSA_all_indices.R
# Unified Singular Spectrum Analysis (SSA) decomposition and mode isolation for
# AMO (Slow Mode >15 yr), PDO (Slow Mode >15 yr), and SOI (ENSO Band 2.0-7.5 yr)
# across Observed, CanESM5, EC-Earth3, MIROC6, and CESM2.
# ==============================================================================
if (!requireNamespace("Rssa", quietly = TRUE)) install.packages("Rssa")
library(Rssa)
library(dplyr)

# ------------------------------------------------------------------------------
# 0. DIRECTORY SETUP & SMART INPUT FILE LOCATOR
# ------------------------------------------------------------------------------
for (d in c("./input/indices_raw", "./output/ssa_modes", "./figures")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

locate_raw_index <- function(fname) {
  candidates <- c(
    file.path("./input/indices_raw", fname),
    file.path("./input", fname),
    fname
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0) return(hit[1]) else return(NA_character_)
}

# Master registry of all 15 raw annual index files
ssa_registry <- tribble(
  ~Index, ~Dataset_Key, ~Display_Name,              ~Filename,
  "AMO",  "Observed",   "Observed (NOAA ERSSTv5)",  "Observed_NOAA_AMO_annual_1856_2022.dat",
  "AMO",  "CanESM5",    "CanESM5 (High ECS)",       "CanESM5_AMO_annual_1850_2025.dat",
  "AMO",  "EC_Earth3",  "EC-Earth3 (Mid ECS)",      "EC_Earth3_AMO_annual_1850_2025.dat",
  "AMO",  "MIROC6",     "MIROC6 (Low ECS)",         "MIROC6_AMO_annual_1850_2025.dat",
  "AMO",  "CESM2",      "CESM2 (High ECS Ref)",     "CESM2_AMO_annual_1850_2025.dat",
  
  "PDO",  "Observed",   "Observed (NOAA ERSSTv5)",  "Observed_NOAA_PDO_annual_1870_2025.dat",
  "PDO",  "CanESM5",    "CanESM5 (High ECS)",       "CanESM5_PDO_annual_1850_2025.dat",
  "PDO",  "EC_Earth3",  "EC-Earth3 (Mid ECS)",      "EC_Earth3_PDO_annual_1850_2025.dat",
  "PDO",  "MIROC6",     "MIROC6 (Low ECS)",         "MIROC6_PDO_annual_1850_2025.dat",
  "PDO",  "CESM2",      "CESM2 (High ECS Ref)",     "CESM2_PDO_annual_1850_2025.dat",
  
  "SOI",  "Observed",   "Observed (CRU)",           "Observed_CRUDATA_SOI_annual_1866_2025.dat",
  "SOI",  "CanESM5",    "CanESM5 (High ECS)",       "CanESM5_SOI_annual_1850_2025.dat",
  "SOI",  "EC_Earth3",  "EC-Earth3 (Mid ECS)",      "EC_Earth3_SOI_annual_1850_2025.dat",
  "SOI",  "MIROC6",     "MIROC6 (Low ECS)",         "MIROC6_SOI_annual_1850_2025.dat",
  "SOI",  "CESM2",      "CESM2 (High ECS Ref)",     "CESM2_SOI_annual_1850_2025.dat"
)

# ------------------------------------------------------------------------------
# 1. UNIFIED 1D SSA DECOMPOSITION & DIAGNOSTIC EXTRACTOR
# ------------------------------------------------------------------------------
run_single_ssa <- function(filepath, index_type, dataset_key, display_name) {
  df <- read.table(filepath, header = TRUE)
  colnames(df)[1:2] <- c("Year", "Raw_Value")
  df <- df[order(df$Year), c("Year", "Raw_Value")]
  df <- df[complete.cases(df), ]
  
  N_yrs <- nrow(df)
  L_win <- (N_yrs + 1L) %/% 2L  # Standard Rssa maximum spectral resolution window
  
  # Run 1D SSA (identical settings to September scripts)
  ssta <- ssa(df$Raw_Value, L = L_win)
  
  # Define candidate eigen-pairs & mode classification bands per index
  if (index_type %in% c("AMO", "PDO")) {
    pairs_to_test <- list(c(1,2), c(2,3), c(3,4), c(4,5), c(5,6))
  } else {
    # SOI tests deeper pairs (up to 7-8) due to high-frequency atmospheric variance
    pairs_to_test <- list(c(1,2), c(2,3), c(3,4), c(4,5), c(5,6), c(6,7), c(7,8))
  }
  
  period_results <- sapply(pairs_to_test, function(pair) {
    tryCatch({
      pe <- parestimate(ssta, groups = list(pair))
      valid_p <- pe$periods[pe$periods > 0 & is.finite(pe$periods)]
      if (length(valid_p) > 0) valid_p[1] else NA_real_
    }, error = function(e) NA_real_)
  })
  
  # Classify Primary (Target for MD-IF) and Secondary Diagnostic Modes
  if (index_type %in% c("AMO", "PDO")) {
    # Primary = Multidecadal Slow Mode (> 15 yrs); Secondary = Interannual (2.5 - 8.5 yrs)
    prim_hits <- which(period_results > 15)
    sec_hits  <- which(period_results > 2.5 & period_results < 8.5)
    prim_type <- "SlowMode (>15 yr)"
    sec_type  <- ifelse(index_type == "AMO", "NAO Band (2.5-8.5 yr)", "ENSO Band (2.5-8.5 yr)")
    out_suffix <- "_SlowMode.dat"
    out_col    <- paste0(index_type, "_Slow")
  } else {
    # SOI: Primary = Interannual ENSO Mode (2.0 - 7.5 yrs); Secondary = IPO (> 15 yrs)
    prim_hits <- which(period_results >= 2.0 & period_results <= 7.5)
    sec_hits  <- which(period_results > 15)
    prim_type <- "ENSOMode (2.0-7.5 yr)"
    sec_type  <- "IPO Band (>15 yr)"
    out_suffix <- "_ENSOMode.dat"
    out_col    <- "SOI_ENSO_Band"
  }
  
  if (length(prim_hits) > 0) {
    target_pair     <- pairs_to_test[[prim_hits[1]]]
    target_period   <- round(period_results[prim_hits[1]], 1)
    fallback_flag   <- FALSE
  } else {
    target_pair     <- c(1, 2)
    fallback_period <- period_results[1]
    target_period   <- NA_real_
    fallback_flag   <- TRUE
  }
  
  sec_pair   <- if (length(sec_hits) > 0) paste(pairs_to_test[[sec_hits[1]]], collapse = "-") else "None"
  sec_period <- if (length(sec_hits) > 0) round(period_results[sec_hits[1]], 1) else NA_real_
  
  # Reconstruct Target Mode
  recon   <- reconstruct(ssta, groups = list(Target = target_pair))
  mode_ts <- as.numeric(recon$Target)
  
  # Compute Quantitative Spectral Quality Metrics:
  # 1. Variance Share (%) of raw series captured by reconstructed mode
  var_share_pct <- round(100 * var(mode_ts) / var(df$Raw_Value), 1)
  
  # 2. w-correlation between isolated mode and remaining residual noise components
  n_avail  <- nsigma(ssta)
  rest_idx <- setdiff(seq_len(min(30L, n_avail)), target_pair)
  w_corr   <- tryCatch({
    wc <- wcor(ssta, groups = list(Target = target_pair, Residual = rest_idx))
    round(abs(as.numeric(wc[1, 2])), 3)
  }, error = function(e) NA_real_)
  
  # Actual period of fallback pair (useful for MIROC6 PDO where EV 1-2 is 5.2 yr)
  actual_recon_period <- round(period_results[which(sapply(pairs_to_test, identical, target_pair))[1]], 1)
  
  # Export individual .dat file (exact format used by Grand Matrix assembly)
  df_ind_out <- data.frame(year = df$Year, val = round(mode_ts, 4))
  colnames(df_ind_out)[2] <- out_col
  out_dat_path <- file.path("./output/ssa_modes", sub("\\.dat$", out_suffix, basename(filepath)))
  write.table(df_ind_out, file = out_dat_path, row.names = FALSE, col.names = TRUE, quote = FALSE, sep = "\t")
  
  # Assemble tidy time series & summary rows
  ts_df <- data.frame(
    Index             = index_type,
    Dataset_Key       = dataset_key,
    Display_Name      = display_name,
    Year              = df$Year,
    Raw_Value         = df$Raw_Value,
    SSA_Reconstructed = mode_ts,
    SSA_Rounded       = round(mode_ts, 4),
    Fallback_Used     = fallback_flag
  )
  
  diag_row <- data.frame(
    Index               = index_type,
    Dataset_Key         = dataset_key,
    Display_Name        = display_name,
    Span_Years          = sprintf("%d-%d", min(df$Year), max(df$Year)),
    N_Years             = N_yrs,
    Window_L            = L_win,
    Primary_Mode_Type   = prim_type,
    Primary_EV_Pair     = paste(target_pair, collapse = "-"),
    Primary_Period_Yrs  = target_period,
    Actual_Recon_Period = actual_recon_period,
    Fallback_Used       = fallback_flag,
    Var_Explained_Pct   = var_share_pct,
    W_Corr_Residual     = w_corr,
    Secondary_Mode_Type = sec_type,
    Secondary_EV_Pair   = sec_pair,
    Secondary_Period_Yrs = sec_period
  )
  
  return(list(ts = ts_df, diag = diag_row))
}

# ------------------------------------------------------------------------------
# 2. EXECUTE ACROSS ALL 15 SERIES
# ------------------------------------------------------------------------------
cat("======================================================================\n")
cat("RUNNING UNIFIED SSA PIPELINE (AMO, PDO, SOI)\n")
cat("======================================================================\n")

all_ts_list   <- list()
all_diag_list <- list()

for (i in seq_len(nrow(ssa_registry))) {
  row_i <- ssa_registry[i, ]
  fpath <- locate_raw_index(row_i$Filename)
  
  if (is.na(fpath)) {
    warning(sprintf("[MISSING] %-6s | %-10s -> Place '%s' in ./input/indices_raw/",
                    row_i$Index, row_i$Dataset_Key, row_i$Filename))
    next
  }
  
  res <- run_single_ssa(fpath, row_i$Index, row_i$Dataset_Key, row_i$Display_Name)
  all_ts_list[[length(all_ts_list) + 1]]     <- res$ts
  all_diag_list[[length(all_diag_list) + 1]] <- res$diag
  
  cat(sprintf("  [OK] %-3s | %-10s | L=%2d | EV=%s | Period=%5s yr | Var=%4.1f%% | w-corr=%.3f%s\n",
              row_i$Index, row_i$Dataset_Key, res$diag$Window_L, res$diag$Primary_EV_Pair,
              ifelse(is.na(res$diag$Primary_Period_Yrs), "None", sprintf("%.1f", res$diag$Primary_Period_Yrs)),
              res$diag$Var_Explained_Pct, res$diag$W_Corr_Residual,
              ifelse(res$diag$Fallback_Used, sprintf(" [FALLBACK: %.1f yr]", res$diag$Actual_Recon_Period), "")))
}

ssa_ts_all   <- bind_rows(all_ts_list)
ssa_diag_all <- bind_rows(all_diag_list)

write.csv(ssa_ts_all,   "./output/SSA_All_Indices_Raw_and_Reconstructed.csv", row.names = FALSE)
write.csv(ssa_diag_all, "./output/SSA_Spectral_Diagnostics_Summary.csv",      row.names = FALSE)

# ------------------------------------------------------------------------------
# 3. CROSS-CHECK BIT-FOR-BIT CONSISTENCY WITH MD_IF_Grand_Matrix_1870_2019.csv
# ------------------------------------------------------------------------------
gm_path <- "./input/MD_IF_Grand_Matrix_1870_2019.csv"
if (file.exists(gm_path) && nrow(ssa_ts_all) > 0) {
  cat("\nVerifying exact match against ./input/MD_IF_Grand_Matrix_1870_2019.csv...\n")
  gm_df <- read.csv(gm_path)
  max_diffs <- c()
  
  for (idx_name in c("AMO", "PDO", "SOI")) {
    for (d_key in c("Observed", "CanESM5", "EC_Earth3", "MIROC6")) {
      col_nm <- paste0(idx_name, "_", d_key)
      if (col_nm %in% colnames(gm_df)) {
        sub_ssa <- ssa_ts_all %>%
          filter(Index == idx_name, Dataset_Key == d_key, Year >= 1870, Year <= 2019) %>%
          arrange(Year)
        if (nrow(sub_ssa) == nrow(gm_df)) {
          md <- max(abs(sub_ssa$SSA_Rounded - gm_df[[col_nm]]))
          max_diffs <- c(max_diffs, md)
        }
      }
    }
  }
  if (length(max_diffs) > 0) {
    cat(sprintf("  -> Max absolute difference across all 12 Grand Matrix index columns: %.6f\n", max(max_diffs)))
  }
}
cat("\nDone! Saved CSVs to ./output/ and purified .dat series to ./output/ssa_modes/.\n")


# ==============================================================================
# 02_calc_SSA_all_indices.R
# Unified Singular Spectrum Analysis (SSA) decomposition and mode isolation for
# AMO (Slow Mode >15 yr), PDO (Slow Mode >15 yr), and SOI (ENSO Band 2.0-7.5 yr)
# across Observed, CanESM5, EC-Earth3, MIROC6, and CESM2, followed by clean
# assembly of RAW and SSA-filtered Grand Matrices (1870-2019) in ./output/.
# ==============================================================================
if (!requireNamespace("Rssa", quietly = TRUE)) install.packages("Rssa")
library(Rssa)
library(dplyr)

# ------------------------------------------------------------------------------
# 0. DIRECTORY SETUP & SMART INPUT FILE LOCATORS (READ-ONLY ./input/)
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

locate_base_forcings_temp <- function() {
  # Priority 1: Read-only base Grand Matrix in ./input/ (or renamed *_old.csv)
  exact_hits <- c(
    "./input/MD_IF_Grand_Matrix_1870_2019.csv",
    "MD_IF_Grand_Matrix_1870_2019.csv"
  )
  for (p in exact_hits) {
    if (file.exists(p)) return(list(path = p, type = "grand_matrix"))
  }
  alt_gm <- c(
    list.files("./input", pattern = "Grand_Matrix.*\\.csv$", full.names = TRUE, ignore.case = TRUE),
    list.files(".",       pattern = "Grand_Matrix.*\\.csv$", full.names = TRUE, ignore.case = TRUE)
  )
  if (length(alt_gm) > 0) return(list(path = alt_gm[1], type = "grand_matrix"))
  
  # Priority 2: Fallback to Step 00 MD-IF Ready Matrix in ./output/
  step00_hits <- list.files("./output", pattern = "1850_2019.*\\.csv$|Ready.*\\.csv$",
                            full.names = TRUE, ignore.case = TRUE)
  step00_hits <- setdiff(step00_hits, c("./output/MD_IF_Grand_Matrix_RAW_1870_2019.csv",
                                        "./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv"))
  if (length(step00_hits) > 0) return(list(path = step00_hits[1], type = "step00"))
  
  return(NULL)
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
  
  # Run 1D SSA on unfiltered raw index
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
  
  # Export individual .dat file to ./output/ssa_modes/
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
    Index                = index_type,
    Dataset_Key          = dataset_key,
    Display_Name         = display_name,
    Span_Years           = sprintf("%d-%d", min(df$Year), max(df$Year)),
    N_Years              = N_yrs,
    Window_L             = L_win,
    Primary_Mode_Type    = prim_type,
    Primary_EV_Pair      = paste(target_pair, collapse = "-"),
    Primary_Period_Yrs   = target_period,
    Actual_Recon_Period  = actual_recon_period,
    Fallback_Used        = fallback_flag,
    Var_Explained_Pct    = var_share_pct,
    W_Corr_Residual      = w_corr,
    Secondary_Mode_Type  = sec_type,
    Secondary_EV_Pair    = sec_pair,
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
# 3. ASSEMBLE CLEAN RAW & SSA-FILTERED GRAND MATRICES (1870-2019) IN ./output/
# ------------------------------------------------------------------------------
base_src <- locate_base_forcings_temp()
if (is.null(base_src)) {
  stop("Cannot locate base forcings/GMST matrix in ./input/ or ./output/ to assemble 1870-2019 Grand Matrix!")
}

cat(sprintf("\nAssembling 1870-2019 RAW and SSA Grand Matrices in ./output/ (base forcings/GMST from %s)...\n",
            base_src$path))
gm_in <- read.csv(base_src$path)

if (base_src$type == "grand_matrix") {
  # Retain only non-index base columns (Year, Forcings F_*, and 1D GMST Temp_*)
  keep_base <- grep("^(AMO|PDO|SOI)_", colnames(gm_in), value = TRUE, invert = TRUE)
  base_df <- gm_in %>%
    filter(Year >= 1870, Year <= 2019) %>%
    arrange(Year) %>%
    select(all_of(keep_base))
  if (!("F_GHG" %in% colnames(base_df)) && all(c("F_CO2", "F_NonCO2") %in% colnames(base_df))) {
    base_df$F_GHG <- base_df$F_CO2 + base_df$F_NonCO2
  }
} else {
  # Map from Step 00 MD-IF Ready Matrix if base Grand Matrix is absent
  gm_sub <- gm_in %>% filter(Year >= 1870, Year <= 2019) %>% arrange(Year)
  pick_col <- function(df, cands) {
    h <- intersect(cands, colnames(df))
    if (length(h) == 0) stop("Missing expected column among: ", paste(cands, collapse = ", "))
    df[[h[1]]]
  }
  base_df <- data.frame(
    Year          = gm_sub$Year,
    F_GHG         = pick_col(gm_sub, c("F_GHG", "GHG")),
    F_Aerosol     = pick_col(gm_sub, c("F_Aerosol", "Aerosol")),
    F_Volcanic    = pick_col(gm_sub, c("F_Volcanic", "Volcanic")),
    F_Solar       = pick_col(gm_sub, c("F_Solar", "Solar")),
    Temp_Observed = pick_col(gm_sub, c("Temp_Observed", "Observed", "HadCRUT5")),
    Temp_CanESM5  = pick_col(gm_sub, c("Temp_CanESM5", "CanESM5")),
    Temp_EC_Earth3 = pick_col(gm_sub, c("Temp_EC_Earth3", "EC_Earth3")),
    Temp_MIROC6   = pick_col(gm_sub, c("Temp_MIROC6", "MIROC6"))
  )
}

gm_raw_out <- base_df
gm_ssa_out <- base_df

target_dsets <- c("Observed", "CanESM5", "EC_Earth3", "MIROC6", "CESM2")
for (d_key in target_dsets) {
  for (idx_name in c("AMO", "PDO", "SOI")) {
    sub_ssa <- ssa_ts_all %>%
      filter(Index == idx_name, Dataset_Key == d_key, Year >= 1870, Year <= 2019) %>%
      arrange(Year)
    if (nrow(sub_ssa) == nrow(base_df) && all(sub_ssa$Year == base_df$Year)) {
      col_nm <- paste0(idx_name, "_", d_key)
      gm_raw_out[[col_nm]] <- sub_ssa$Raw_Value
      gm_ssa_out[[col_nm]] <- sub_ssa$SSA_Rounded
    } else if (d_key != "CESM2") {
      stop(sprintf("Incomplete 1870-2019 series for %s_%s (found %d rows)!", idx_name, d_key, nrow(sub_ssa)))
    }
  }
}

# Validate required columns and completeness for Steps 04 & 05
req_cols <- c("Year", "F_GHG", "F_Aerosol", "F_Volcanic", "F_Solar",
              as.vector(outer(c("AMO_", "PDO_", "SOI_", "Temp_"),
                              c("Observed", "CanESM5", "EC_Earth3", "MIROC6"), paste0)))
missing_req <- setdiff(req_cols, colnames(gm_ssa_out))
if (length(missing_req) > 0) {
  stop("Missing required columns in assembled SSA Grand Matrix: ", paste(missing_req, collapse = ", "))
}
if (nrow(gm_ssa_out) != 150 || any(is.na(gm_ssa_out[, req_cols]))) {
  stop("Assembled SSA Grand Matrix contains NAs or != 150 rows over 1870-2019!")
}

out_raw_gm <- "./output/MD_IF_Grand_Matrix_RAW_1870_2019.csv"
out_ssa_gm <- "./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv"
write.csv(gm_raw_out, out_raw_gm, row.names = FALSE)
write.csv(gm_ssa_out, out_ssa_gm, row.names = FALSE)

cat(sprintf("  -> Saved unfiltered RAW Grand Matrix : %s (%d yrs x %d cols)\n",
            out_raw_gm, nrow(gm_raw_out), ncol(gm_raw_out)))
cat(sprintf("  -> Saved SSA-filtered Grand Matrix   : %s (%d yrs x %d cols)\n",
            out_ssa_gm, nrow(gm_ssa_out), ncol(gm_ssa_out)))

# Optional diagnostic comparison if legacy input matrix contained index columns
legacy_idx_cols <- intersect(
  as.vector(outer(c("AMO_", "PDO_", "SOI_"), c("Observed", "CanESM5", "EC_Earth3", "MIROC6"), paste0)),
  colnames(gm_in)
)
if (length(legacy_idx_cols) > 0) {
  gm_in_aligned <- gm_in %>% filter(Year >= 1870, Year <= 2019) %>% arrange(Year)
  if (nrow(gm_in_aligned) == 150) {
    cat("\nDiagnostic diff of new SSA Grand Matrix vs. legacy input columns (1870-2019):\n")
    for (cn in legacy_idx_cols) {
      md <- max(abs(gm_ssa_out[[cn]] - gm_in_aligned[[cn]]), na.rm = TRUE)
      if (md > 1e-6) {
        cat(sprintf("  [UPDATED]   %-16s : max |diff| = %.6f\n", cn, md))
      } else {
        cat(sprintf("  [IDENTICAL] %-16s : max |diff| = %.6f\n", cn, md))
      }
    }
  }
}

cat("\nDone! Saved SSA diagnostics, Grand Matrices in ./output/, and purified .dat series in ./output/ssa_modes/.\n")


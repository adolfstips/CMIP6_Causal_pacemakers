# ==============================================================================
# 00_prepare_ensemble_tas.R
# Curates independent CMIP6 models, compiles IPCC AR6 ECS metadata, and extracts
# annual global mean temperature anomalies (1961-1990 baseline) + AR6 Forcings.
# ==============================================================================
library(dplyr)
library(tidyr)

# ------------------------------------------------------------------------------
# 0. DIRECTORY CONFIGURATION
# ------------------------------------------------------------------------------
# Adjust RAW_ENS_DIR if your downloaded KNMI .dat files are in a subfolder
RAW_ENS_DIR <- "./input/Ensemble/"  
for (d in c("./input", "./output", "./figures")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ------------------------------------------------------------------------------
# 1. MASTER MODEL REGISTRY & IPCC AR6 / ZELINKA (2020) ECS TABLE (ALL 40 FILES)
# ------------------------------------------------------------------------------
model_registry <- tribble(
  ~Filename, ~Model_Name, ~ECS_K, ~Include_Ensemble, ~Selection_Note,
  "global_tas_mon_INM-CM4-8_ssp245_000.dat",          "INM_CM4_8",       1.83, TRUE,  "Kept (Lowest ECS anchor)",
  "global_tas_mon_INM-CM5-0_ssp245_000.dat",          "INM_CM5_0",       1.92, TRUE,  "Kept (Upgraded gen5 atmosphere/stratosphere)",
  "global_tas_mon_CAMS-CSM1-0_ssp245_000.dat",        "CAMS_CSM1_0",     2.29, TRUE,  "Kept",
  "global_tas_mon_NorESM2-MM_ssp245_000.dat",         "NorESM2_MM",      2.50, TRUE,  "Kept (1-deg atmosphere resolution)",
  "global_tas_mon_NorESM2-LM_ssp245_000.dat",         "NorESM2_LM",      2.54, TRUE,  "Kept (2-deg atmosphere resolution)",
  "global_tas_mon_GFDL-ESM4_ssp245_000.dat",          "GFDL_ESM4",       2.60, TRUE,  "Kept",
  "global_tas_mon_MIROC6_ssp245_000.dat",             "MIROC6",          2.61, TRUE,  "Kept (Core Low-ECS model in detailed study)",
  "global_tas_mon_MIROC-ES2L-f2_ssp245_000.dat",      "MIROC_ES2L",      2.68, FALSE, "Excluded (Low-res biogeochem sibling of MIROC6)",
  "global_tas_mon_GISS-E2-1-G_ssp245_000.dat",        "GISS_E2_1_G",     2.72, TRUE,  "Kept (Standard p1 physics)",
  "global_tas_mon_GISS-E2-1-G-p3_ssp245_000.dat",     "GISS_E2_1_G_p3",  2.64, FALSE, "Excluded (Duplicate model; p3 aerosol perturbation)",
  "global_tas_mon_FGOALS-g3_ssp245_000.dat",          "FGOALS_g3",       2.88, TRUE,  "Kept (GAMIL3 atmospheric core)",
  "global_tas_mon_MPI-ESM1-2-HR_ssp245_000.dat",      "MPI_ESM1_2_HR",   2.98, TRUE,  "Kept (High-res 0.4-deg ocean / 100km atmos)",
  "global_tas_mon_FGOALS-f3-L_ssp245_000.dat",        "FGOALS_f3_L",     3.00, TRUE,  "Kept (FAMIL cubed-sphere atmospheric core)",
  "global_tas_mon_MPI-ESM1-2-LR_ssp245_000.dat",      "MPI_ESM1_2_LR",   3.00, TRUE,  "Kept (Low-res 1.5-deg ocean / 250km atmos)",
  "global_tas_mon_BCC-CSM2-MR_ssp245_000.dat",        "BCC_CSM2_MR",     3.04, TRUE,  "Kept",
  "global_tas_mon_MRI-ESM2-0_ssp245_000.dat",         "MRI_ESM2_0",      3.15, TRUE,  "Kept",
  "global_tas_mon_AWI-CM-1-1-MR_ssp245_000.dat",      "AWI_CM_1_1_MR",   3.16, TRUE,  "Kept (FESOM unstructured ocean mesh)",
  "global_tas_mon_CMCC-CM2-SR5_ssp245_000.dat",       "CMCC_CM2_SR5",    3.52, TRUE,  "Kept",
  "global_tas_mon_MCM-UA-1-0_ssp245_000.dat",         "MCM_UA_1_0",      3.65, TRUE,  "Kept",
  "global_tas_mon_ACCESS-ESM1-5_ssp245_000.dat",      "ACCESS_ESM1_5",   3.87, TRUE,  "Kept (UM7.3 atmos + carbon cycle; lower ECS)",
  "global_tas_mon_EC-Earth3_ssp245_000.dat",          "EC_Earth3",       4.26, TRUE,  "Kept (Core Mid-ECS model in detailed study)",
  "global_tas_mon_EC-Earth3-Veg_ssp245_000.dat",      "EC_Earth3_Veg",   4.31, FALSE, "Excluded (Vegetation sibling of EC-Earth3)",
  "global_tas_mon_FIO-ESM-2-0_ssp245_000.dat",        "FIO_ESM_2_0",     NA,   FALSE, "Excluded (No official AR6 abrupt-4xCO2 ECS)",
  "global_tas_mon_IPSL-CM6A-LR_ssp245_000.dat",       "IPSL_CM6A_LR",    4.56, TRUE,  "Kept",
  "global_tas_mon_ACCESS-CM2_ssp245_000.dat",         "ACCESS_CM2",      4.72, TRUE,  "Kept (UM10.6-GA7.1 atmos; high ECS)",
  "global_tas_mon_NESM3_ssp245_000.dat",              "NESM3",           4.72, TRUE,  "Kept",
  "global_tas_mon_KACE-1-0-G_ssp245_000.dat",         "KACE_1_0_G",      4.75, TRUE,  "Kept",
  "global_tas_mon_CESM2-WACCM_ssp245_000.dat",        "CESM2_WACCM",     4.75, FALSE, "Excluded (High-top stratosphere sibling of CESM2)",
  "global_tas_mon_CNRM-ESM2-1_ssp245_000.dat",        "CNRM_ESM2_1_dup", 4.79, FALSE, "Excluded (Duplicate/ESM sibling of CNRM-CM6-1)",
  "global_tas_mon_CNRM-ESM2-1-f2_ssp245_000.dat",     "CNRM_ESM2_1",     4.79, FALSE, "Excluded (ESM sibling of CNRM-CM6-1)",
  "global_tas_mon_CNRM-CM6-1_ssp245_000.dat",         "CNRM_CM6_1",      4.83, TRUE,  "Kept",
  "global_tas_mon_CESM2_ssp245_000.dat",              "CESM2",           5.15, TRUE,  "Kept (Reference High-ECS model)",
  "global_tas_mon_UKESM1-0-LL_ssp245_000.dat",        "UKESM1_dup",      5.34, FALSE, "Excluded (Redundant alias; official run is f2)",
  "global_tas_mon_UKESM1-0-LL-f2_ssp245_000.dat",     "UKESM1_0_LL",     5.34, TRUE,  "Kept (Official f2 forcing variant)",
  "global_tas_mon_HadGEM3-GC31-LL_ssp245_000.dat",    "HadGEM3_dup",     5.55, FALSE, "Excluded (Redundant alias; official run is f3)",
  "global_tas_mon_HadGEM3-GC31-LL-f3_ssp245_000.dat", "HadGEM3_GC31_LL", 5.55, TRUE,  "Kept (Official f3 forcing variant)",
  "global_tas_mon_CanESM5_ssp245_000.dat",            "CanESM5",         5.62, TRUE,  "Kept (Core High-ECS model in detailed study)",
  "global_tas_mon_CanESM5-p1_ssp245_000.dat",         "CanESM5_p1",      5.62, FALSE, "Excluded (Duplicate of CanESM5 p1)",
  "global_tas_mon_CanESM5-p2_ssp245_000.dat",         "CanESM5_p2",      5.62, FALSE, "Excluded (Coupling perturbation of CanESM5)",
  "global_tas_mon_CIESM_ssp245_000.dat",              "CIESM",           5.63, TRUE,  "Kept (Highest ECS anchor)"
) %>%
  mutate(
    ECS_Tier = case_when(
      is.na(ECS_K) ~ "Unreported",
      ECS_K < 3.0  ~ "Low ECS (<3.0 K)",
      ECS_K <= 4.5 ~ "Mid ECS (3.0-4.5 K)",
      ECS_K > 4.5  ~ "High ECS (>4.5 K)"
    )
  )

write.csv(model_registry, "./input/CMIP6_Ensemble_ECS_Table.csv", row.names = FALSE)
cat(sprintf("Saved ECS Registry: %d models selected (ECS range: %.2f K to %.2f K)\n",
            sum(model_registry$Include_Ensemble),
            min(model_registry$ECS_K[model_registry$Include_Ensemble], na.rm = TRUE),
            max(model_registry$ECS_K[model_registry$Include_Ensemble], na.rm = TRUE)))

# ------------------------------------------------------------------------------
# 2. HELPER FUNCTION: PARSE KNMI MONTHLY .DAT & COMPUTE 1961-1990 ANOMALIES
# ------------------------------------------------------------------------------
read_knmi_monthly_to_annual <- function(filepath, col_name, ref_start = 1961, ref_end = 1990) {
  if (!file.exists(filepath)) {
    warning("Missing file: ", filepath)
    return(NULL)
  }
  
  # Read ignoring '#' header lines regardless of header length
  raw <- read.table(filepath, comment.char = "#", header = FALSE, fill = TRUE)
  
  # Keep Year (col 1) and Jan..Dec (cols 2..13)
  yr  <- as.integer(raw[, 1])
  mon <- as.matrix(raw[, 2:13])
  
  # Mask KNMI missing value flags (e.g., -999.9 or 3e33)
  # Valid global tas in Kelvin is ~[270, 310]; in Celsius/anomaly ~[-20, 40]
  mon[mon < -100 | mon > 400] <- NA
  
  # Require all 12 months present for an unbiased annual mean
  ann_val <- rowMeans(mon, na.rm = FALSE)
  
  df <- data.frame(Year = yr, val = ann_val) %>%
    filter(!is.na(val), Year >= 1850, Year <= 2025)
  
  # Subtract 1961-1990 climatological baseline to match HadCRUT5 anomalies
  ref_mean <- mean(df$val[df$Year >= ref_start & df$Year <= ref_end], na.rm = TRUE)
  df[[col_name]] <- round(df$val - ref_mean, 5)
  
  return(df[, c("Year", col_name)])
}

# ------------------------------------------------------------------------------
# 3. READ OBSERVED HADCRUT5 & EXTRACT ALL SELECTED MODELS
# ------------------------------------------------------------------------------
had_path <- file.path(RAW_ENS_DIR, "HADCRUT5_annual_1850_2023.txt")
obs_df <- read.table(had_path, header = TRUE)
colnames(obs_df) <- c("Year", "Observed")

selected_models <- model_registry %>% filter(Include_Ensemble)
series_list <- list(obs_df)

for (i in seq_len(nrow(selected_models))) {
  fpath <- file.path(RAW_ENS_DIR, selected_models$Filename[i])
  mname <- selected_models$Model_Name[i]
  
  df_m <- read_knmi_monthly_to_annual(fpath, mname)
  if (!is.null(df_m)) {
    series_list[[length(series_list) + 1]] <- df_m
    cat(sprintf("  [OK] Extracted %-18s (ECS = %.2f K)\n", mname, selected_models$ECS_K[i]))
  }
}

# Merge all series onto common historical/present window (1850-2023)
ensemble_annual_df <- Reduce(function(x, y) merge(x, y, by = "Year", all = FALSE), series_list)
write.csv(ensemble_annual_df, "./input/CMIP6_Ensemble_Annual_Anomalies_1850_2023.csv", row.names = FALSE)

cat(sprintf("\nSaved Annual Ensemble Matrix: %d Years (%d-%d) x %d Columns (Observed + %d Models)\n",
            nrow(ensemble_annual_df), min(ensemble_annual_df$Year), max(ensemble_annual_df$Year),
            ncol(ensemble_annual_df), ncol(ensemble_annual_df) - 2))

# ------------------------------------------------------------------------------
# 4. MERGE WITH ORTHOGONAL AR6 FORCINGS (1870-2019) FOR IMMEDIATE MD-IF ANALYSIS
# ------------------------------------------------------------------------------
ar6_path <- if (file.exists("./input/CMIP6_AR6_Forcings_1850_2019.csv")) {
  "./input/CMIP6_AR6_Forcings_1850_2019.csv"
} else {
  "CMIP6_AR6_Forcings_1850_2019.csv"
}

if (file.exists(ar6_path)) {
  forcings_df <- read.csv(ar6_path) %>%
    transmute(
      Year       = Year,
      F_GHG      = F_GHG, # Combined GHG avoiding r=0.98 collinearity
      F_Aerosol  = F_Aerosol,
      F_Volcanic = F_Volcanic,
      F_Solar    = F_Solar
    ) %>%
    filter(Year >= 1850, Year <= 2019)
  
  mdif_ens_ready <- merge(forcings_df, ensemble_annual_df, by = "Year", all = FALSE)
  write.csv(mdif_ens_ready, "./input/CMIP6_Ensemble_MDIF_Ready_1850_2019.csv", row.names = FALSE)
  
  cat(sprintf("Saved MD-IF Ready Matrix: %d Years (1850-2019) x %d Columns\n",
              nrow(mdif_ens_ready), ncol(mdif_ens_ready)))
}


# ==============================================================================
# 07_generate_all_word_tables.R
# Unified Word (.docx) table generator writing all 6 manuscript tables to ./tables/:
#   1. ./tables/Extended_Data_Table_1_CMIP6_Ensemble_Summary.docx
#   2. ./tables/Extended_Data_Table_2_SSA_Spectral_Diagnostics.docx
#   3. ./tables/Extended_Data_Table_3_System_Impacts_and_GMST_Flows.docx
#   4. ./tables/Table_S1_CMIP6_Models_ECS_and_Tau.docx
#   5. ./tables/Table_S2_All_Pairwise_Network_Links.docx
#   6. ./tables/Table_S3_Spatial_Area_Summary.docx
# ==============================================================================
if (!requireNamespace("gt", quietly = TRUE)) install.packages("gt")
library(dplyr)
library(tidyr)
library(gt)

if (!dir.exists("./tables")) dir.create("./tables", recursive = TRUE)

# ==============================================================================
# 1. EXTENDED DATA TABLE 1 & SUPPLEMENTARY TABLE S1 (29-MODEL ENSEMBLE, %.3f, GMST)
# ==============================================================================
all_res <- read.csv("./output/CMIP6_Ensemble_29Models_MDIF_All.csv")
sum_res <- read.csv("./output/CMIP6_Ensemble_29Models_MDIF_Summary.csv")

compact_tbl <- sum_res %>%
  mutate(
    Driver        = factor(Driver, levels = c("GHG", "Aerosol", "Volcanic", "Solar")),
    Ens_Mean_CI   = sprintf("%.3f ± %.3f", Ens_Mean_Tau, Ens_CI95_Tau),
    Ens_SD_Str    = sprintf("%.3f", Ens_SD_Tau),
    Ens_Spread    = sprintf("%.3f [%.3f, %.3f]", Ens_Median_Tau, Ens_Min_Tau, Ens_Max_Tau),
    Pct_Sig       = sprintf("%.1f%%", Pct_Sig_Models),
    Obs_Formatted = sprintf("%.3f ± %.3f%s", Obs_Tau, Obs_Err95, ifelse(Obs_Sig, "*", ""))
  ) %>%
  arrange(Driver) %>%
  select(Driver, Ens_Mean_CI, Ens_SD_Str, Ens_Spread, Pct_Sig, Obs_Formatted)

gt_ed1 <- compact_tbl %>%
  gt() %>%
  tab_header(
    title    = md("**Extended Data Table 1 | Summary of External Forcing Causality on GMST: CMIP6 Ensemble (n = 29) vs. Observations (1870–2019)**"),
    subtitle = "Multivariate normalized information flow (\u03c4 -> GMST); * indicates statistically significant flow at 95% confidence level"
  ) %>%
  cols_label(
    Driver        = "External Forcing",
    Ens_Mean_CI   = "Ensemble Mean ± 95% CI",
    Ens_SD_Str    = "Inter-Model SD",
    Ens_Spread    = "Median [Min, Max]",
    Pct_Sig       = "Models Sig. (%)",
    Obs_Formatted = "Observed (HadCRUT5 ± 95% CI)"
  ) %>%
  tab_options(table.font.size = px(10.5), data_row.padding = px(4))

gtsave(gt_ed1, "./tables/Extended_Data_Table_1_CMIP6_Ensemble_Summary.docx")

# Supplementary Table S1: Full 29-Model Registry
models_wide <- all_res %>%
  filter(Type == "CMIP6 Model") %>%
  mutate(Cell = sprintf("%.3f ± %.3f%s", Tau21_Norm, Err95_Tau, ifelse(Significant, "*", ""))) %>%
  select(Series, ECS_K, ECS_Tier, Driver, Cell) %>%
  pivot_wider(names_from = Driver, values_from = Cell) %>%
  arrange(ECS_K) %>%
  mutate(ECS_K = sprintf("%.2f", ECS_K))

obs_row <- all_res %>%
  filter(Series == "Observed") %>%
  mutate(Cell = sprintf("%.3f ± %.3f%s", Tau21_Norm, Err95_Tau, ifelse(Significant, "*", ""))) %>%
  select(Driver, Cell) %>%
  pivot_wider(names_from = Driver, values_from = Cell) %>%
  mutate(Series = "Observed (HadCRUT5)", ECS_K = "—", ECS_Tier = "Benchmark") %>%
  select(Series, ECS_K, ECS_Tier, GHG, Aerosol, Volcanic, Solar)

ens_mean_row <- sum_res %>%
  mutate(Cell = sprintf("%.3f ± %.3f (%.0f%% sig.)", Ens_Mean_Tau, Ens_CI95_Tau, Pct_Sig_Models)) %>%
  select(Driver, Cell) %>%
  pivot_wider(names_from = Driver, values_from = Cell) %>%
  mutate(Series = "CMIP6 Ensemble Mean (±95% CI)", ECS_K = "3.74", ECS_Tier = "n = 29 Models") %>%
  select(Series, ECS_K, ECS_Tier, GHG, Aerosol, Volcanic, Solar)

gt_s1 <- bind_rows(
  models_wide %>% select(Series, ECS_K, ECS_Tier, GHG, Aerosol, Volcanic, Solar),
  ens_mean_row,
  obs_row
) %>%
  gt() %>%
  tab_header(
    title    = md("**Supplementary Table S1 | CMIP6 Multi-Model Ensemble (n = 29): Equilibrium Climate Sensitivity (ECS) and Normalized Information Flow (\u03c4) into GMST (1870–2019)**"),
    subtitle = "Values show normalized causal transfer (\u03c4 ± 95% Fisher CI; * indicates p < 0.05)"
  ) %>%
  cols_label(
    Series   = "Model / Dataset",
    ECS_K    = "ECS [K]",
    ECS_Tier = "Sensitivity Tier",
    GHG      = "GHG -> GMST",
    Aerosol  = "Aerosol -> GMST",
    Volcanic = "Volcanic -> GMST",
    Solar    = "Solar -> GMST"
  ) %>%
  tab_options(table.font.size = px(9.5), data_row.padding = px(2.5))

gtsave(gt_s1, "./tables/Table_S1_CMIP6_Models_ECS_and_Tau.docx")

# ==============================================================================
# 2. EXTENDED DATA TABLE 2: SSA SPECTRAL DIAGNOSTICS
# ==============================================================================
diag_df <- read.csv("./output/SSA_Spectral_Diagnostics_Summary.csv")

ssa_word_df <- diag_df %>%
  mutate(
    Primary_Period_Str = ifelse(
      Fallback_Used,
      sprintf("None (EV %s = %.1f yr)", Primary_EV_Pair, Actual_Recon_Period),
      sprintf("%.1f", Primary_Period_Yrs)
    ),
    Sec_Period_Str = ifelse(is.na(Secondary_Period_Yrs), "None",
                            sprintf("%.1f (EV %s)", Secondary_Period_Yrs, Secondary_EV_Pair))
  ) %>%
  select(Index, Display_Name, Span_Years, Window_L, Primary_EV_Pair,
         Primary_Period_Str, Var_Explained_Pct, W_Corr_Residual, Sec_Period_Str)

gt_ed2 <- ssa_word_df %>%
  gt(groupname_col = "Index") %>%
  tab_header(
    title    = md("**Extended Data Table 2 | Singular Spectrum Analysis (SSA) Mode Isolation Across Observed and CMIP6 Climate Indices**"),
    subtitle = "Embedding window L = floor((N+1)/2); Primary mode isolated for MD-IF causal analysis"
  ) %>%
  cols_label(
    Display_Name       = "Dataset",
    Span_Years         = "Period (N)",
    Window_L           = "Window L",
    Primary_EV_Pair    = "Eigen-Pair",
    Primary_Period_Str = "Target Period [yr]",
    Var_Explained_Pct  = "Var. Share [%]",
    W_Corr_Residual    = "|w-corr|",
    Sec_Period_Str     = "Secondary Band [yr]"
  ) %>%
  tab_options(table.font.size = px(10), data_row.padding = px(3), row_group.font.weight = "bold")

gtsave(gt_ed2, "./tables/Extended_Data_Table_2_SSA_Spectral_Diagnostics.docx")

# ==============================================================================
# 3. EXTENDED DATA TABLE 3 & SUPPLEMENTARY TABLE S2 (1D NETWORKS, GMST)
# ==============================================================================
si_df <- read.csv("./output/MD_IF_System_Impacts_Table.csv") %>%
  mutate(Variable = ifelse(Variable == "Temp", "GMST", Variable))
if_df <- read.csv("./output/MD_IF_Normalized_Tau_Significance_Table.csv") %>%
  mutate(
    Driver   = ifelse(Driver == "Temp", "GMST", Driver),
    Receiver = ifelse(Receiver == "Temp", "GMST", Receiver)
  )

var_order <- c("GHG", "Aerosol", "Volcanic", "Solar", "AMO", "PDO", "SOI", "GMST")
drv_order <- c("GHG", "Aerosol", "Volcanic", "Solar", "AMO", "PDO", "SOI")
ds_order  <- c("Observed", "CanESM5", "EC_Earth3", "MIROC6")

part_a <- si_df %>%
  mutate(
    Formatted = sprintf("%.3f%s", SI_Nats, ifelse(Dominant, "*", "")),
    Variable  = factor(Variable, levels = var_order)
  ) %>%
  arrange(Variable) %>%
  select(Dataset, Metric_Row = Variable, Formatted) %>%
  pivot_wider(names_from = Dataset, values_from = Formatted) %>%
  mutate(
    Metric_Row = as.character(Metric_Row),
    Section    = "Part A: Network System Impact (SI, Nats/yr; * indicates |SI| >= 0.10)"
  )

part_b <- if_df %>%
  filter(Receiver == "GMST") %>%
  mutate(
    Formatted = sprintf("%.3f ± %.3f%s", Tau21_Norm, Error95_Tau, ifelse(Significant, "*", "")),
    Driver    = factor(Driver, levels = drv_order)
  ) %>%
  arrange(Driver) %>%
  mutate(Metric_Row = paste0(as.character(Driver), " -> GMST")) %>%
  select(Dataset, Metric_Row, Formatted) %>%
  pivot_wider(names_from = Dataset, values_from = Formatted) %>%
  mutate(
    Section = "Part B: Normalized Information Flow into GMST (\u03c4 ± 95% Fisher CI; * p < 0.05)"
  )

gt_ed3 <- bind_rows(part_a, part_b) %>%
  select(Section, Metric_Row, all_of(ds_order)) %>%
  gt(rowname_col = "Metric_Row", groupname_col = "Section") %>%
  tab_header(
    title    = md("**Extended Data Table 3 | Global Climate Network System Impacts and Normalized Information Flows into GMST (1870–2019)**"),
    subtitle = "Eight-variable exogenous-constrained causal networks across observations and representative CMIP6 models (N = 150 yr)"
  ) %>%
  cols_label(
    Observed  = "Observed (HadCRUT5/NOAA/CRU)",
    CanESM5   = "CanESM5 (High ECS)",
    EC_Earth3 = "EC-Earth3 (Mid ECS)",
    MIROC6    = "MIROC6 (Low ECS)"
  ) %>%
  tab_options(
    table.font.size            = px(10),
    data_row.padding           = px(3.5),
    row_group.font.weight      = "bold",
    row_group.background.color = "#F2F2F2"
  )

gtsave(gt_ed3, "./tables/Extended_Data_Table_3_System_Impacts_and_GMST_Flows.docx")

# Supplementary Table S2: All 28 exogenous-masked pairwise links into GMST, AMO, PDO, SOI
endog_receivers <- c("GMST", "AMO", "PDO", "SOI")

table_s2_wide <- if_df %>%
  filter(Receiver %in% endog_receivers) %>%
  mutate(
    Receiver_Idx = match(Receiver, endog_receivers),
    Driver_Idx   = match(Driver, var_order),
    Group_Label  = sprintf("Receiver Node: %s", Receiver),
    Causal_Link  = sprintf("%s -> %s", Driver, Receiver),
    Formatted    = sprintf("%.3f ± %.3f%s", Tau21_Norm, Error95_Tau, ifelse(Significant, "*", ""))
  ) %>%
  arrange(Receiver_Idx, Driver_Idx) %>%
  select(Group_Label, Causal_Link, Dataset, Formatted) %>%
  pivot_wider(names_from = Dataset, values_from = Formatted) %>%
  select(Group_Label, Causal_Link, all_of(ds_order))

gt_s2 <- table_s2_wide %>%
  gt(rowname_col = "Causal_Link", groupname_col = "Group_Label") %>%
  tab_header(
    title    = md("**Supplementary Table S2 | Complete Exogenous-Constrained Pairwise Normalized Information Flows (1870–2019)**"),
    subtitle = "Values show normalized causal transfer (\u03c4 ± 95% Fisher CI; * indicates statistically significant link at p < 0.05)"
  ) %>%
  cols_label(
    Observed  = "Observed (HadCRUT5/NOAA/CRU)",
    CanESM5   = "CanESM5 (High ECS)",
    EC_Earth3 = "EC-Earth3 (Mid ECS)",
    MIROC6    = "MIROC6 (Low ECS)"
  ) %>%
  tab_options(
    table.font.size            = px(9.5),
    data_row.padding           = px(3),
    row_group.font.weight      = "bold",
    row_group.background.color = "#F2F2F2"
  )

gtsave(gt_s2, "./tables/Table_S2_All_Pairwise_Network_Links.docx")

# ==============================================================================
# 4. SUPPLEMENTARY TABLE S3: 2D SPATIAL SUMMARY (Driver -> TEMP(x,y))
# ==============================================================================
sp_csv <- "./output/Spatial_MDIF_Area_Summary_1870_2019.csv"
if (file.exists(sp_csv)) {
  sp_wide <- read.csv(sp_csv) %>%
    mutate(
      Driver_Idx  = match(Driver, drv_order),
      Spatial_Row = sprintf("%s -> TEMP(x,y)", Driver),
      Cell        = sprintf("%.1f%% (%.3f [%.2f, %.2f])",
                            Pct_Area_Sig95, Area_Weighted_Tau, Min_Sig_Tau, Max_Sig_Tau)
    ) %>%
    arrange(Driver_Idx) %>%
    select(Spatial_Row, Dataset, Cell) %>%
    pivot_wider(names_from = Dataset, values_from = Cell) %>%
    select(Spatial_Row, all_of(ds_order))
  
  gt_s3 <- sp_wide %>%
    gt(rowname_col = "Spatial_Row") %>%
    tab_header(
      title    = md("**Supplementary Table S3 | Global Spatially Explicit Causality Summary into Local Surface Temperature TEMP(x,y) (1870–2019)**"),
      subtitle = "Cells show: % Global Area Significant (p < 0.05, cos(lat) weighted) and (Area-Weighted Mean \u03c4 [Min, Max Sig. \u03c4])"
    ) %>%
    cols_label(
      Observed  = "Observed (HadCRUT5)",
      CanESM5   = "CanESM5 (High ECS)",
      EC_Earth3 = "EC-Earth3 (Mid ECS)",
      MIROC6    = "MIROC6 (Low ECS)"
    ) %>%
    tab_options(table.font.size = px(10), data_row.padding = px(4))
  
  gtsave(gt_s3, "./tables/Table_S3_Spatial_Area_Summary.docx")
}

cat("All 6 Word tables successfully saved to ./tables/!\n")


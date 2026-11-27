# ==============================================================================
# 01_run_ensemble_MDIF.R
# Merges standalone AR6 Forcings + 29-Model Annual Anomalies in memory and runs
# Multivariate Normalized Information Flow (Tau) vs. Observed (HadCRUT5).
# Enlarged publication typography for crisp legibility at 100% Word / print width.
# ==============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)

# Choose analysis window: 1870 matches the 3-model section; 1850 uses full record
START_YEAR <- 1870
END_YEAR   <- 2019

# ------------------------------------------------------------------------------
# 0. ENSURE STANDALONE MASTER FORCINGS FILE EXISTS IN ./input
# ------------------------------------------------------------------------------
master_forc_path <- "./input/CMIP6_AR6_Forcings_1850_2019.csv"

if (!file.exists(master_forc_path)) {
  raw_ar6_path <- if (file.exists("./input/AR6_ERF_1750-2019.csv")) {
    "./input/AR6_ERF_1750-2019.csv"
  } else if (file.exists("AR6_ERF_1750-2019.csv")) {
    "AR6_ERF_1750-2019.csv"
  } else {
    stop("Cannot find 'AR6_ERF_1750-2019.csv' in '.' or './input/'!")
  }
  
  ar6_raw <- read.csv(raw_ar6_path)
  forcings_clean <- ar6_raw %>%
    filter(year >= 1850, year <= 2019) %>%
    transmute(
      Year       = year,
      F_GHG      = (co2 + nonco2_wmghg),
      F_CO2      = (co2),
      F_NonCO2   = (nonco2_wmghg),
      F_Aerosol  = (aerosol),
      F_Volcanic = (volcanic),
      F_Solar    = (solar)
    )
  write.csv(forcings_clean, master_forc_path, row.names = FALSE)
  cat("Created standalone master forcings file:", master_forc_path, "\n")
}

# ------------------------------------------------------------------------------
# 1. LOAD & MERGE FORCINGS + ENSEMBLE TEMPERATURES IN MEMORY
# ------------------------------------------------------------------------------
forcings <- c("F_GHG", "F_Aerosol", "F_Volcanic", "F_Solar")
clean_forc <- gsub("^F_", "", forcings)

forc_df <- read.csv(master_forc_path) %>%
  select(Year, all_of(forcings))

temp_df <- read.csv("./input/CMIP6_Ensemble_Annual_Anomalies_1850_2023.csv")

ens_df <- merge(forc_df, temp_df, by = "Year", all = FALSE) %>%
  filter(Year >= START_YEAR, Year <= END_YEAR)

ecs_tbl <- read.csv("./input/CMIP6_Ensemble_ECS_Table.csv") %>%
  filter(Include_Ensemble == TRUE) %>%
  select(Model_Name, ECS_K, ECS_Tier)

series_names <- setdiff(colnames(ens_df), c("Year", forcings))
cat(sprintf("Merged in memory: %d years (%d-%d) across Observed + %d CMIP6 models\n",
            nrow(ens_df), min(ens_df$Year), max(ens_df$Year), length(series_names) - 1))

# ------------------------------------------------------------------------------
# 2. LIANG (2021) NORMALIZED MD-IF FUNCTION
# ------------------------------------------------------------------------------
causal_error_multidim_95_norm <- function(xxx, np = 1) {
  dt <- 1; nm <- nrow(xxx); M <- ncol(xxx); N <- nm - np
  dx1 <- diff(xxx[, 1], lag = np) / (np * dt)
  x   <- xxx[1:N, , drop = FALSE]
  
  C    <- cov(x)
  invC <- solve(C)
  dC   <- numeric(M)
  for (k in 1:M) {
    dC[k] <- sum((x[, k] - mean(x[, k])) * (dx1 - mean(dx1))) / (N - 1)
  }
  
  a1n <- as.vector(invC %*% dC)
  T21 <- (C[1, 2] / C[1, 1]) * a1n[2]
  
  f1 <- mean(dx1) - sum(a1n * colMeans(x))
  R1 <- as.vector(dx1 - f1 - x %*% a1n)
  Q1 <- sum(R1 * R1)
  b1 <- sqrt(Q1 * dt / N)
  
  # Liang (2021) Normalizer Z1
  dH1_star   <- a1n[1]
  T_all_to_1 <- (C[1, 2:M] / C[1, 1]) * a1n[2:M]
  dH1_noise  <- 0.5 * (b1^2) * invC[1, 1] / dt
  Z1         <- abs(dH1_star) + sum(abs(T_all_to_1)) + abs(dH1_noise)
  tau21      <- T21 / Z1
  
  # Fisher Information Matrix for 95% CI
  NI <- matrix(0, ncol = M + 2, nrow = M + 2)
  NI[1, 1]         <- N * dt / (b1^2)
  NI[M + 2, M + 2] <- 3 * dt / (b1^4) * sum(R1 * R1) - N / (b1^2)
  for (k in 1:M) {
    NI[1, k + 1]     <- dt / (b1^2) * sum(x[, k])
    NI[k + 1, M + 2] <- 2 * dt / (b1^3) * sum(R1 * x[, k])
    for (j in 1:M) {
      NI[j + 1, k + 1] <- dt / (b1^2) * sum(x[, j] * x[, k])
    }
  }
  NI[1, M + 2] <- 2 * dt / (b1^3) * sum(R1)
  for (j in 1:(M + 2)) { for (k in 1:j) { NI[j, k] <- NI[k, j] } }
  
  invNI     <- solve(NI)
  var_T21   <- ((C[1, 2] / C[1, 1])^2) * invNI[3, 3]
  err95_T   <- 1.96 * sqrt(var_T21)
  err95_tau <- err95_T / Z1
  
  return(c(T21 = T21, err95_T = err95_T, tau21 = tau21, err95_tau = err95_tau, Z1 = Z1))
}

# ------------------------------------------------------------------------------
# 3. LOOP OVER OBSERVED + 29 CMIP6 MODELS (FORCINGS -> GMST)
# ------------------------------------------------------------------------------
ens_if_results <- data.frame()

for (s_name in series_names) {
  sub_mat <- scale(as.matrix(ens_df[, c(forcings, s_name)]))
  colnames(sub_mat) <- c(clean_forc, "Temp")
  M <- ncol(sub_mat)
  
  for (j in 1:(M - 1)) {
    other_idx <- setdiff(1:(M - 1), j)
    xxx <- cbind(sub_mat[, M], sub_mat[, j], sub_mat[, other_idx, drop = FALSE])
    res <- causal_error_multidim_95_norm(xxx, np = 1)
    
    ens_if_results <- rbind(ens_if_results, data.frame(
      Series      = s_name,
      Type        = ifelse(s_name == "Observed", "Observed (HadCRUT5)", "CMIP6 Model"),
      Driver      = clean_forc[j],
      IF_T21_Raw  = round(res["T21"], 4),
      Err95_Raw   = round(res["err95_T"], 4),
      Tau21_Norm  = round(res["tau21"], 4),
      Err95_Tau   = round(res["err95_tau"], 4),
      Significant = abs(res["tau21"]) > res["err95_tau"]
    ))
  }
}

ens_if_results <- ens_if_results %>%
  left_join(ecs_tbl, by = c("Series" = "Model_Name"))

ens_summary <- ens_if_results %>%
  filter(Type == "CMIP6 Model") %>%
  group_by(Driver) %>%
  summarise(
    N_Models       = n(),
    Ens_Mean_Tau   = round(mean(Tau21_Norm), 4),
    Ens_SD_Tau     = round(sd(Tau21_Norm), 4),
    Ens_CI95_Tau   = round(1.96 * sd(Tau21_Norm) / sqrt(n()), 4),
    Ens_Median_Tau = round(median(Tau21_Norm), 4),
    Ens_Min_Tau    = round(min(Tau21_Norm), 4),
    Ens_Max_Tau    = round(max(Tau21_Norm), 4),
    Pct_Sig_Models = round(100 * mean(Significant), 1),
    .groups = "drop"
  ) %>%
  left_join(
    ens_if_results %>% 
      filter(Series == "Observed") %>% 
      select(Driver, Obs_Tau = Tau21_Norm, Obs_Err95 = Err95_Tau, Obs_Sig = Significant),
    by = "Driver"
  )

cat("\n=== ENSEMBLE MD-IF SUMMARY (", START_YEAR, "-", END_YEAR, ") ===\n", sep = "")
print(as.data.frame(ens_summary))

write.csv(ens_if_results, "./output/CMIP6_Ensemble_29Models_MDIF_All.csv", row.names = FALSE)
write.csv(ens_summary,    "./output/CMIP6_Ensemble_29Models_MDIF_Summary.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 4. VISUALIZATION: CLEANED 2-PANEL ENSEMBLE SPREAD & ECS SENSITIVITY PLOT
# ------------------------------------------------------------------------------
core_models <- c("CanESM5", "EC_Earth3", "MIROC6", "CESM2")

models_only <- ens_if_results %>%
  filter(Type == "CMIP6 Model") %>%
  mutate(
    Clean_Label = gsub("_", "-", Series),
    Driver   = factor(Driver, levels = c("GHG", "Aerosol", "Volcanic", "Solar")),
    ECS_Tier = factor(ECS_Tier, levels = c("Low ECS (<3.0 K)", "Mid ECS (3.0-4.5 K)", "High ECS (>4.5 K)")),
    Sig_Flag = factor(ifelse(Significant, "Significant (p < 0.05)", "Not Significant"),
                      levels = c("Significant (p < 0.05)", "Not Significant"))
  )

obs_only <- ens_if_results %>%
  filter(Series == "Observed") %>%
  mutate(Driver = factor(Driver, levels = c("GHG", "Aerosol", "Volcanic", "Solar")))

# Panel A: Ensemble Distribution vs. HadCRUT5 Benchmark
p_dist <- ggplot(models_only, aes(x = Driver, y = Tau21_Norm)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.65) +
  geom_boxplot(width = 0.45, fill = "grey92", color = "grey40", outlier.shape = NA, alpha = 0.8) +
  geom_jitter(aes(color = ECS_Tier, shape = Sig_Flag), width = 0.14, size = 3.2, alpha = 0.85) +
  geom_point(data = obs_only, aes(x = Driver, y = Tau21_Norm),
             shape = 18, size = 6.0, color = "black", inherit.aes = FALSE) +
  geom_text_repel(
    data = filter(models_only, Series %in% c("CanESM5", "EC_Earth3", "MIROC6"),
                  Driver %in% c("GHG", "Aerosol")),
    aes(label = Clean_Label), size = 4.6, fontface = "bold",
    box.padding = 0.48, point.padding = 0.30, max.overlaps = 20, seed = 42
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.10))) +
  scale_color_manual(values = c(
    "Low ECS (<3.0 K)"    = "#009E73",
    "Mid ECS (3.0-4.5 K)" = "#0072B2",
    "High ECS (>4.5 K)"   = "#D55E00"
  )) +
  scale_shape_manual(values = c("Significant (p < 0.05)" = 16, "Not Significant" = 1), drop = FALSE) +
  labs(
    title = sprintf("External Forcing \u2192 GMST Causality (%d\u2013%d)", START_YEAR, END_YEAR),
    subtitle = "29 CMIP6 Models (boxplots & points) vs. HadCRUT5 (black diamonds)",
    x = "External Forcing Driver",
    y = "Normalized Information Flow (\u03c4)",
    color = "ECS Tier:",
    shape = ""
  ) +
  theme_pubr(base_size = 16) +
  theme(
    plot.title      = element_text(face = "bold", size = 17.5, margin = margin(b = 3)),
    plot.subtitle   = element_text(size = 13.5, color = "grey20", margin = margin(b = 6)),
    axis.title      = element_text(face = "bold", size = 16),
    axis.text       = element_text(size = 14.5, color = "black"),
    legend.title    = element_text(face = "bold", size = 14),
    legend.text     = element_text(size = 13.8),
    legend.position = "bottom",
    legend.box      = "vertical",
    legend.margin   = margin(t = 2, b = 2),
    plot.margin     = margin(t = 10, r = 14, b = 8, l = 12)
  ) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4.0, shape = 16)),
    shape = guide_legend(order = 2, override.aes = list(size = 3.8, color = "grey20"))
  )

# Panel B: GHG & Aerosol Information Flow vs. Model ECS
ghg_aer_df  <- models_only %>% filter(Driver %in% c("GHG", "Aerosol"))
obs_ghg_aer <- obs_only %>% filter(Driver %in% c("GHG", "Aerosol"))

p_ecs <- ggplot(ghg_aer_df, aes(x = ECS_K, y = Tau21_Norm, color = Driver)) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.55) +
  geom_hline(data = obs_ghg_aer, aes(yintercept = Tau21_Norm, color = Driver),
             linetype = "dashed", linewidth = 0.95) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, alpha = 0.15, linewidth = 0.95) +
  geom_point(aes(shape = Sig_Flag), size = 3.4) +
  geom_text_repel(
    data = filter(ghg_aer_df, Series %in% core_models),
    aes(label = Clean_Label), size = 4.6, fontface = "bold",
    box.padding = 0.44, point.padding = 0.28, show.legend = FALSE, seed = 42
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.10))) +
  scale_color_manual(values = c("GHG" = "#CC79A7", "Aerosol" = "#555555")) +
  scale_shape_manual(values = c("Significant (p < 0.05)" = 16, "Not Significant" = 1), drop = FALSE) +
  labs(
    title = "Forcing Causality vs. Climate Sensitivity (ECS)",
    subtitle = "Dashed lines = Observed (HadCRUT5) benchmark for GHG & Aerosol",
    x = "Model Equilibrium Climate Sensitivity [K]",
    y = "Normalized Information Flow (\u03c4)",
    color = "Forcing Driver:",
    shape = ""
  ) +
  theme_pubr(base_size = 16) +
  theme(
    plot.title      = element_text(face = "bold", size = 17.5, margin = margin(b = 3)),
    plot.subtitle   = element_text(size = 13.5, color = "grey20", margin = margin(b = 6)),
    axis.title      = element_text(face = "bold", size = 16),
    axis.text       = element_text(size = 14.5, color = "black"),
    legend.title    = element_text(face = "bold", size = 14),
    legend.text     = element_text(size = 13.8),
    legend.position = "bottom",
    legend.box      = "vertical",
    legend.margin   = margin(t = 2, b = 2),
    plot.margin     = margin(t = 10, r = 14, b = 8, l = 12)
  ) +
  guides(
    color = guide_legend(order = 1, override.aes = list(size = 4.0)),
    shape = guide_legend(order = 2, override.aes = list(size = 3.8, color = "grey20"))
  )

ens_panel <- ggarrange(p_dist, p_ecs, 
                       ncol = 2, nrow = 1,
                       labels = c("a", "b"),
                       font.label = list(size = 21, face = "bold", color = "black"),
                       align = "h")

ggsave("./figures/Figure_01_CMIP6_Ensemble_29Models_MDIF.png", plot = ens_panel,
       width = 16, height = 7.8, units = "in", dpi = 300, bg = "white")

ggsave("./figures/Figure_01_CMIP6_Ensemble_29Models_MDIF.jpg", plot = ens_panel,
       width = 16, height = 7.8, units = "in", dpi = 300, bg = "white")



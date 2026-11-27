# ==============================================================================
# 03_plot_SSA_panels.R
# Generates publication-ready Nature-style SSA figures (lowercase panels a, b, c...):
#   1. ./figures/Figure_02_SSA_Isolated_Modes_3x1.png (.jpg) [Main Text: a, b, c]
#   2. ./figures/Figure_S1_Raw_vs_SSA_3x2.png (.jpg)         [SM: a, b, c, d, e, f]
# Enlarged publication typography scaled separately for 1-col (Fig. 2) & 2-col (Fig. S1).
# ==============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(stringr)

if (!dir.exists("./figures")) dir.create("./figures", recursive = TRUE)

# Toggle: FALSE = clean 4-series comparison matching Figures 3-6; TRUE = also plot CESM2
INCLUDE_CESM2 <- FALSE
PLOT_START_YR <- 1860
PLOT_END_YR   <- 2025

ts_df   <- read.csv("./output/SSA_All_Indices_Raw_and_Reconstructed.csv")
diag_df <- read.csv("./output/SSA_Spectral_Diagnostics_Summary.csv")

if (!INCLUDE_CESM2) {
  ts_df <- ts_df %>% filter(Dataset_Key != "CESM2")
}

# Standardize unified legend labels across AMO (ERSSTv5), PDO (ERSSTv5), and SOI (CRU)
legend_map <- c(
  "Observed"  = "Observed (NOAA / CRU)",
  "CanESM5"   = "CanESM5 (High ECS)",
  "EC_Earth3" = "EC-Earth3 (Mid ECS)",
  "MIROC6"    = "MIROC6 (Low ECS)",
  "CESM2"     = "CESM2 (High ECS Ref)"
)

palette_ssa <- c(
  "Observed (NOAA / CRU)" = "#000000",
  "CanESM5 (High ECS)"    = "#D55E00",
  "EC-Earth3 (Mid ECS)"   = "#0072B2",
  "MIROC6 (Low ECS)"      = "#009E73",
  "CESM2 (High ECS Ref)"  = "grey60"
)

lw_ssa <- c(
  "Observed (NOAA / CRU)" = 1.25,
  "CanESM5 (High ECS)"    = 1.00,
  "EC-Earth3 (Mid ECS)"   = 1.00,
  "MIROC6 (Low ECS)"      = 0.95,
  "CESM2 (High ECS Ref)"  = 0.80
)

ts_df <- ts_df %>%
  filter(Year >= PLOT_START_YR, Year <= PLOT_END_YR) %>%
  mutate(
    Series_Label = factor(legend_map[Dataset_Key], levels = names(palette_ssa))
  )

# Helper to build dynamic spectral subtitle per index from diagnostics table
make_spectral_subtitle <- function(idx_name) {
  sub_d <- diag_df %>%
    filter(Index == idx_name, INCLUDE_CESM2 | Dataset_Key != "CESM2") %>%
    mutate(
      Order = match(Dataset_Key, c("Observed", "CanESM5", "EC_Earth3", "MIROC6", "CESM2")),
      Short_Name = gsub("_", "-", Dataset_Key),
      Info = ifelse(
        Fallback_Used,
        sprintf("%s: no >15 yr mode [EV %s = %.1f yr, %.0f%% var]",
                Short_Name, Primary_EV_Pair, Actual_Recon_Period, Var_Explained_Pct),
        sprintf("%s: %.1f yr (%.0f%% var)",
                Short_Name, Primary_Period_Yrs, Var_Explained_Pct)
      )
    ) %>%
    arrange(Order)
  paste(sub_d$Info, collapse = "  |  ")
}

# Helper for single SSA mode panel (configurable typography for 1-col Fig. 2 vs 2-col Fig. S1)
build_ssa_mode_plot <- function(idx_name, panel_title, y_label, show_x_title = FALSE,
                                title_sz = 14.8, sub_sz = 12.0, axis_title_sz = 13.0,
                                axis_text_sz = 12.0, leg_sz = 13.0, wrap_w = 84) {
  sub_ts <- ts_df %>% filter(Index == idx_name)
  
  ggplot(sub_ts, aes(x = Year, y = SSA_Reconstructed, color = Series_Label, linewidth = Series_Label)) +
    annotate("rect", xmin = 1870, xmax = 2019, ymin = -Inf, ymax = Inf,
             fill = "grey92", alpha = 0.45) +
    geom_vline(xintercept = c(1870, 2019), linetype = "dashed", color = "grey55", linewidth = 0.50) +
    geom_hline(yintercept = 0, color = "grey45", linewidth = 0.50) +
    geom_line(alpha = 0.92) +
    scale_color_manual(values = palette_ssa, drop = TRUE) +
    scale_linewidth_manual(values = lw_ssa, drop = TRUE) +
    scale_x_continuous(limits = c(PLOT_START_YR, PLOT_END_YR),
                       breaks = seq(1860, 2020, by = 20), expand = c(0.01, 0.01)) +
    labs(
      title     = panel_title,
      subtitle  = stringr::str_wrap(make_spectral_subtitle(idx_name), width = wrap_w),
      x         = if (show_x_title) "Year (shaded window = 1870\u20132019 MD-IF causal period)" else NULL,
      y         = y_label,
      color     = NULL,
      linewidth = NULL
    ) +
    theme_minimal(base_size = axis_text_sz) +
    theme(
      plot.title       = element_text(face = "bold", size = title_sz, margin = margin(b = 3)),
      plot.subtitle    = element_text(size = sub_sz, color = "grey20", margin = margin(b = 6)),
      axis.title.y     = element_text(face = "bold", size = axis_title_sz, margin = margin(r = 6)),
      axis.title.x     = element_text(face = "bold", size = axis_title_sz, margin = margin(t = 6)),
      axis.text        = element_text(size = axis_text_sz, color = "black"),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(color = "grey70", fill = NA, linewidth = 0.55),
      legend.position  = "bottom",
      legend.text      = element_text(size = leg_sz, face = "bold"),
      legend.key.width = unit(1.1, "cm"),
      plot.margin      = margin(t = 7, r = 12, b = 5, l = 10)
    )
}

# ==============================================================================
# 1. MAIN TEXT FIGURE 2: 3x1 ALIGNED SSA RECONSTRUCTED MODES (a, b, c)
# ==============================================================================
p_amo <- build_ssa_mode_plot("AMO", "AMO Multidecadal Core (SSA Slow Mode, >15 yr)", "AMO Slow Mode")
p_pdo <- build_ssa_mode_plot("PDO", "PDO Multidecadal Core (SSA Slow Mode, >15 yr)", "PDO Slow Mode")
p_soi <- build_ssa_mode_plot("SOI", "SOI Interannual Core (SSA ENSO Band, 2.0\u20137.5 yr)", "SOI ENSO Mode", show_x_title = TRUE)

fig_main_ssa <- ggarrange(
  p_amo, p_pdo, p_soi,
  ncol = 1, nrow = 3, align = "v",
  labels = c("a", "b", "c"),
  font.label = list(size = 17.5, face = "bold", color = "black"),
  common.legend = TRUE, legend = "bottom"
)

ggsave("./figures/Figure_02_SSA_Isolated_Modes_3x1.png", fig_main_ssa,
       width = 11.5, height = 11.8, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_02_SSA_Isolated_Modes_3x1.jpg", fig_main_ssa,
       width = 11.5, height = 11.8, units = "in", dpi = 300, bg = "white")

# ==============================================================================
# 2. SUPPLEMENTARY FIGURE S1: 3x2 RAW UNFILTERED VS. SSA-ISOLATED MODES (a-f)
# ==============================================================================
build_raw_plot <- function(idx_name, panel_title, y_label, show_x_title = FALSE) {
  sub_ts <- ts_df %>% filter(Index == idx_name)
  ggplot(sub_ts, aes(x = Year, y = Raw_Value, color = Series_Label, linewidth = Series_Label)) +
    geom_hline(yintercept = 0, color = "grey45", linewidth = 0.50) +
    geom_line(alpha = 0.78) +
    scale_color_manual(values = palette_ssa, drop = TRUE) +
    scale_linewidth_manual(values = lw_ssa * 0.78, drop = TRUE) +
    scale_x_continuous(limits = c(PLOT_START_YR, PLOT_END_YR),
                       breaks = seq(1860, 2020, by = 20), expand = c(0.01, 0.01)) +
    labs(
      title     = panel_title,
      subtitle  = "Unfiltered annual index (includes high-frequency atmospheric variability)",
      x         = if (show_x_title) "Year" else NULL,
      y         = y_label,
      color     = NULL,
      linewidth = NULL
    ) +
    theme_minimal(base_size = 13.5) +
    theme(
      plot.title       = element_text(face = "bold", size = 16.0, margin = margin(b = 3)),
      plot.subtitle    = element_text(size = 12.2, color = "grey20", margin = margin(b = 6)),
      axis.title.y     = element_text(face = "bold", size = 14.5, margin = margin(r = 6)),
      axis.title.x     = element_text(face = "bold", size = 14.5, margin = margin(t = 6)),
      axis.text        = element_text(size = 13.2, color = "black"),
      panel.grid.minor = element_blank(),
      panel.border     = element_rect(color = "grey70", fill = NA, linewidth = 0.55),
      legend.position  = "bottom",
      legend.text      = element_text(size = 15.0, face = "bold"),
      legend.key.width = unit(1.2, "cm"),
      plot.margin      = margin(t = 7, r = 10, b = 5, l = 10)
    )
}

r_amo <- build_raw_plot("AMO", "Raw Annual AMO Index", "Raw AMO")
r_pdo <- build_raw_plot("PDO", "Raw Annual PDO Index (EOF1 PC1)", "Raw PDO")
r_soi <- build_raw_plot("SOI", "Raw Annual SOI Index", "Raw SOI", show_x_title = TRUE)

sm_amo <- build_ssa_mode_plot("AMO", "AMO Multidecadal Core (SSA Slow Mode, >15 yr)", "AMO Slow Mode",
                              title_sz = 16.0, sub_sz = 12.2, axis_title_sz = 14.5,
                              axis_text_sz = 13.2, leg_sz = 15.0, wrap_w = 68)
sm_pdo <- build_ssa_mode_plot("PDO", "PDO Multidecadal Core (SSA Slow Mode, >15 yr)", "PDO Slow Mode",
                              title_sz = 16.0, sub_sz = 12.2, axis_title_sz = 14.5,
                              axis_text_sz = 13.2, leg_sz = 15.0, wrap_w = 68)
sm_soi <- build_ssa_mode_plot("SOI", "SOI Interannual Core (SSA ENSO Band, 2.0\u20137.5 yr)", "SOI ENSO Mode",
                              show_x_title = TRUE,
                              title_sz = 16.0, sub_sz = 12.2, axis_title_sz = 14.5,
                              axis_text_sz = 13.2, leg_sz = 15.0, wrap_w = 68)

fig_sm_ssa <- ggarrange(
  r_amo, sm_amo,
  r_pdo, sm_pdo,
  r_soi, sm_soi,
  ncol = 2, nrow = 3, align = "hv",
  labels = c("a", "b", "c", "d", "e", "f"),
  font.label = list(size = 20, face = "bold", color = "black"),
  common.legend = TRUE, legend = "bottom"
)

ggsave("./figures/Figure_S1_Raw_vs_SSA_3x2.png", fig_sm_ssa,
       width = 16.0, height = 12.8, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_S1_Raw_vs_SSA_3x2.jpg", fig_sm_ssa,
       width = 16.0, height = 12.8, units = "in", dpi = 300, bg = "white")

cat("Saved Figure_02 and Figure_S1 to ./figures/!\n")

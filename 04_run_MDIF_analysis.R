# ==============================================================================
# 04_run_MDIF_analysis.R
# Clean MD-IF (Normalized Tau) & System Impact (Baltic Paper Style with Thresholds)
# Reads SSA-filtered Grand Matrix from ./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv
# Enlarged publication typography for crisp legibility at 100% Word / print width.
# ==============================================================================
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
library(igraph)
library(ggnetwork)
library(ggrepel)
library(ggpubr)

# ------------------------------------------------------------------------------
# 0. DIRECTORY SETUP & CONFIGURATION TOGGLES
# ------------------------------------------------------------------------------
dirs <- c("./input", "./output", "./figures")
for (d in dirs) { if (!dir.exists(d)) dir.create(d, recursive = TRUE) }

express_in_percent <- FALSE # FALSE = fraction [-1, 1], TRUE = percent [-100%, 100%]
SI_THRESHOLD       <- 0.10  # Threshold for marking SI as dominant (*) and dashed lines
COMBINE_GHG        <- TRUE  # Set TRUE to merge collinear CO2 + NonCO2 into total GHG

# ------------------------------------------------------------------------------
# 1. ANALYTICAL FUNCTIONS (SYSTEM IMPACT & NORMALIZED TAU)
# ------------------------------------------------------------------------------
system_impact = function(xxx, np = 1) {
  dt = 1; nm = dim(xxx)[1]; M = dim(xxx)[2]; N = nm - np         
  dx1 = xxx[1:N,] * 0.0; x = dx1
  for (i in 1:M) { dx1[1:N,i] = diff(xxx[,i], lag=np) / (np*dt) }
  x[1:N,1:M] = xxx[1:N, 1:M, drop=FALSE]
  
  C = cov(x); C1 = C; C1[1:M,1] = 0; C1[1,1:M] = 0; C1[1,1] = 1
  dC <- matrix(0, nrow = M, ncol = M)
  for (i in 1:M ) {
    for (k in 1:M) { dC[k,i] = sum((x[,k] - mean(x[,k])) * (dx1[,i] - mean(dx1[,i]))) }
  }
  dC = dC / (N-1)
  invC = solve(C); invC1 = solve(C1)
  A <- matrix(0, nrow = M, ncol = M)
  for (i in 1:M) { A[,i] = invC %*% dC[,i, drop=FALSE] }
  A = t(A); AC = A %*% C 
  T1 = sum(diag(invC1[2:M, 2:M, drop=FALSE] %*% AC[2:M, 2:M, drop = FALSE])) - 
    sum(diag(A[2:M, 2:M, drop = FALSE]))
  return(T1)
}

causal_error_multidim_95_norm = function(xxx, np = 1) {
  dt = 1; nm = dim(xxx)[1]; M = dim(xxx)[2]; N = nm - np         
  dx1 = xxx[1:N,] * 0.0; x = dx1
  dx1[1:N,1] = diff(xxx[,1], lag=np) / (np*dt)
  x[,] = xxx[1:N,]
  
  C = cov(x); invC = solve(C); dC = C * 0  
  for (k in 1:M) { dC[k,1] = sum((x[,k] - mean(x[,k])) * (dx1[,1] - mean(dx1[,1]))) }
  dC = dC / (N-1)
  
  a1n = invC %*% dC; a12 = a1n[2,1]
  T21 = (C[1,2] / C[1,1]) * a12
  
  f1 = mean(dx1[,1])
  for (k in 1:M) { f1 = f1 - a1n[k,1] * mean(x[,k]) }
  R1 = dx1[,1] - f1
  for (k in 1:M) { R1 = R1 - a1n[k,1] * x[,k] }
  Q1 = sum(R1 * R1); b1 = sqrt(Q1 * dt / N)
  
  # Liang (2021) Multivariate Normalizer Z1
  dH1_star   = a1n[1,1]
  T_all_to_1 = (C[1, 2:M] / C[1,1]) * a1n[2:M, 1]
  dH1_noise  = 0.5 * (b1^2) * invC[1,1] / dt
  Z1 = abs(dH1_star) + sum(abs(T_all_to_1)) + abs(dH1_noise)
  
  tau21 = T21 / Z1
  
  # Fisher Information Matrix for 95% CI
  NI = matrix(0, ncol=(M+2), nrow=(M+2))
  NI[1,1] = N * dt / (b1 * b1)
  NI[M+2,M+2] = 3*dt / b1^4 * sum(R1 * R1) - N / (b1 * b1)
  for (k in 1:M) { NI[1,k+1] = dt / (b1*b1) * sum(x[,k]) }
  NI[1,M+2] = 2 * dt / b1^3 * sum(R1)
  for (k in 1:M) { for (j in 1:M) { NI[j+1,k+1] = dt / (b1*b1) * sum(x[,j] * x[,k]) } }
  for (k in 1:M) { NI[k+1,M+2] = 2 * dt / b1^3 * sum(R1 * x[,k]) }
  for (j in 1:(M+2)) { for (k in 1:j) { NI[j,k] = NI[k,j] } }
  
  invNI = solve(NI); var_a12 = invNI[3,3]
  var_T21 = (C[1,2] / C[1,1])^2 * var_a12
  
  err95_T = 1.96 * sqrt(var_T21)
  err95_tau = err95_T / Z1
  scale_fac = ifelse(express_in_percent, 100, 1)
  
  return(c(T21 = T21, err95_T = err95_T, tau21 = tau21 * scale_fac, err95_tau = err95_tau * scale_fac))
}

# ------------------------------------------------------------------------------
# 2. COLOR PALETTE & DATA PREP (LOAD SSA GRAND MATRIX FROM ./output/)
# ------------------------------------------------------------------------------
okabe_ito_net <- c(
  "GMST"     = "#D55E00", # Vermillion
  "AMO"      = "#0072B2", # Dark Blue
  "PDO"      = "#56B4E9", # Light Blue
  "SOI"      = "#009E73", # Green
  "CO2"      = "#CC79A7", # Pink/Purple
  "NonCO2"   = "#E69F00", # Orange
  "GHG"      = "#CC79A7", # Pink/Purple (if combined)
  "Aerosol"  = "#999999", # Grey
  "Volcanic" = "#000000", # Black
  "Solar"    = "#F0E442"  # Yellow
)

ssa_gm_path <- "./output/MD_IF_Grand_Matrix_SSA_1870_2019.csv"
if (!file.exists(ssa_gm_path)) {
  stop("Cannot find ", ssa_gm_path, " — please run 02_calc_SSA_all_indices.R first!")
}

grand_df <- read.csv(ssa_gm_path) %>%
  filter(Year >= 1870, Year <= 2019) %>%
  arrange(Year)

cat(sprintf("  Loaded SSA-filtered Grand Matrix: %s (%d yrs: %d-%d)\n",
            ssa_gm_path, nrow(grand_df), min(grand_df$Year), max(grand_df$Year)))

if (COMBINE_GHG) {
  if (!("F_GHG" %in% colnames(grand_df))) {
    grand_df$F_GHG <- grand_df$F_CO2 + grand_df$F_NonCO2
  }
  forcings <- c("F_GHG", "F_Aerosol", "F_Volcanic", "F_Solar")
} else {
  forcings <- c("F_CO2", "F_NonCO2", "F_Aerosol", "F_Volcanic", "F_Solar")
}

datasets <- c("Observed", "CanESM5", "EC_Earth3", "MIROC6")
all_if_results <- data.frame()
all_si_results <- data.frame()

# ------------------------------------------------------------------------------
# 3. GENERATION ENGINE (BALTIC-STYLE SI BARS & NORMALIZED TAU NETWORKS)
# ------------------------------------------------------------------------------
generate_dataset_plots <- function(dataset_name) {
  
  target_vars <- c(forcings, paste0(c("AMO_", "PDO_", "SOI_", "Temp_"), dataset_name))
  x <- scale(grand_df[, target_vars])
  M <- ncol(x)
  var_names <- gsub(paste0("_", dataset_name), "", target_vars)
  var_names <- gsub("F_", "", var_names)
  var_names <- gsub("^Temp$", "GMST", var_names)
  colnames(x) <- var_names
  
  # --- A. Calculate System Impact (SI) ---
  SI_val <- vector(mode='numeric', length=M)
  for (k in 1:M) {
    indi <- c(k, (1:M)[!(1:M %in% k)])
    xxx <- x[, indi]
    SI_val[k] <- system_impact(xxx, 1)
  }
  names(SI_val) <- var_names
  is_dom <- abs(SI_val) >= SI_THRESHOLD
  
  all_si_results <<- rbind(all_si_results, data.frame(
    Dataset  = dataset_name, 
    Variable = var_names, 
    SI_Nats  = round(SI_val, 4),
    Dominant = is_dom
  ))
  
  # --- B. Plot Clean System Impact Bar Chart (Enlarged Fonts & Padded Bounds) ---
  span <- max(SI_val) - min(SI_val)
  ymin <- min(c(SI_val, -SI_THRESHOLD)) - 0.24 * span
  ymax <- max(c(SI_val,  SI_THRESHOLD)) + 0.30 * span
  
  SI_df <- data.frame(
    Variable = factor(var_names, levels = var_names), 
    y        = SI_val,
    label    = ifelse(is_dom, sprintf("%.2f*", SI_val), sprintf("%.2f", SI_val)),
    dom      = is_dom
  )
  
  p_si <- ggplot(SI_df, aes(x = Variable, y = y, fill = y, alpha = dom)) +
    geom_hline(yintercept = 0, color = "black", linewidth = 0.75) +
    geom_hline(yintercept = c(-SI_THRESHOLD, SI_THRESHOLD), 
               linetype = "dashed", color = "grey45", linewidth = 0.75) +
    geom_col(width = 0.86, color = "black", linewidth = 0.30) +
    geom_label(
      aes(label = label, y = y + ifelse(y >= 0, 0.028 * span, -0.028 * span),
          hjust = ifelse(y >= 0, 0, 1)),
      fontface = ifelse(SI_df$dom, "bold", "plain"), size = 5.1,
      fill = "white", color = "black", alpha = 0.85,
      linewidth = 0, label.padding = unit(0.10, "lines")
    ) +
    coord_flip() +
    theme_pubr(base_size = 15.5) +
    scale_y_continuous(limits = c(ymin, ymax)) +
    scale_alpha_manual(values = c("TRUE" = 1.0, "FALSE" = 0.45)) +
    scale_fill_gradientn(
      colours = rev(c(scales::muted("red"), "white", scales::muted("blue"))),
      limits  = c(ymin, ymax),
      values  = scales::rescale(c(ymin, 0, ymax)),
      oob     = scales::squish
    ) +
    labs(title = paste("System Impact (SI):", gsub("_", "-", dataset_name)), 
         x = "", y = "System Impact [Nats/year] (* |SI| \u2265 0.10)") +
    theme(
      plot.title   = element_text(size = 18.0, face = "bold", margin = margin(b = 6)),
      axis.title.x = element_text(size = 15.8, face = "bold", margin = margin(t = 6)),
      axis.text.y  = element_text(size = 15.2, face = "bold", color = "black"),
      axis.text.x  = element_text(size = 14.8, color = "black"),
      plot.margin  = margin(t = 8, r = 14, b = 8, l = 8),
      legend.position = "none"
    )
  
  # --- C. Calculate Multidimensional Normalized Tau & Error ---
  TAU_sig <- matrix(0, ncol=M, nrow=M)
  for (i in 1:M) {
    for (j in 1:M) {
      if (i != j) {
        xxx <- cbind(x[,i], x[,j])
        for (k in 1:M) { if (k != i & k != j) { xxx <- cbind(xxx, x[,k]) } }
        
        res <- causal_error_multidim_95_norm(xxx, 1)
        is_sig <- abs(res["tau21"]) > res["err95_tau"]
        if (is_sig) { TAU_sig[j,i] <- res["tau21"] }
        
        all_if_results <<- rbind(all_if_results, data.frame(
          Dataset     = dataset_name, 
          Driver      = var_names[j], 
          Receiver    = var_names[i], 
          IF_T21_Raw  = round(res["T21"], 4), 
          Error95_Raw = round(res["err95_T"], 4),
          Tau21_Norm  = round(res["tau21"], 4),
          Error95_Tau = round(res["err95_tau"], 4),
          Significant = is_sig
        ))
      }
    }
  }
  
  colnames(TAU_sig) <- var_names; rownames(TAU_sig) <- var_names
  
  # Mask non-physical incoming arrows INTO exogenous forcings
  exog_vars <- intersect(c("GHG", "CO2", "NonCO2", "Aerosol", "Volcanic", "Solar"), var_names)
  TAU_sig[, exog_vars] <- 0
  
  # --- D. Build & Plot Normalized Tau Network (Fixed Layout + Enlarged Node Labels) ---
  adj_matrix <- as.matrix(TAU_sig)
  gr09 <- graph_from_adjacency_matrix(adj_matrix, mode = "directed", weighted = TRUE, diag = FALSE)
  
  E(gr09)$flow_sign     <- ifelse(E(gr09)$weight > 0, "Positive", "Negative")
  E(gr09)$flow_strength <- abs(E(gr09)$weight)
  
  node_names      <- V(gr09)$name
  matching_values <- SI_val[node_names]
  V(gr09)$si_abs  <- as.numeric(abs(matching_values))
  V(gr09)$si_sign <- ifelse(as.numeric(matching_values) < 0, "Negative", "Positive")
  
  fixed_coords <- rbind(
    "Volcanic" = c(0.08, 0.86),
    "Aerosol"  = c(0.35, 0.96),
    "GHG"      = c(0.63, 0.96),
    "CO2"      = c(0.54, 0.96),
    "NonCO2"   = c(0.72, 0.92),
    "Solar"    = c(0.92, 0.86),
    "AMO"      = c(0.22, 0.48),
    "PDO"      = c(0.61, 0.48),
    "SOI"      = c(0.92, 0.48),
    "GMST"     = c(0.46, 0.06)
  )
  layout_mat <- as.matrix(fixed_coords[node_names, , drop = FALSE])
  
  set.seed(42)
  gg_net <- ggnetwork(gr09, arrow.gap = 0.055, layout = layout_mat)
  
  nodes_only <- gg_net[!duplicated(gg_net$name), ]
  r_norm <- sqrt(scales::rescale(nodes_only$si_abs, to = c(0, 1)))
  r_dist <- 0.092 + 0.080 * r_norm
  
  dir_mat <- rbind(
    "Volcanic" = c( 0.00,  1.00),
    "Aerosol"  = c( 0.00,  1.00),
    "GHG"      = c( 0.00,  1.00),
    "CO2"      = c( 0.00,  1.00),
    "NonCO2"   = c( 0.00,  1.00),
    "Solar"    = c( 0.00,  1.00),
    "AMO"      = c(-0.85, -0.55),
    "PDO"      = c( 0.65, -0.85),
    "SOI"      = c( 0.00,  1.05),
    "GMST"     = c( 0.00, -1.00)
  )
  u_vec <- dir_mat[as.character(nodes_only$name), , drop = FALSE]
  nodes_only$lbl_x <- nodes_only$x + r_dist * u_vec[, 1]
  nodes_only$lbl_y <- nodes_only$y + r_dist * u_vec[, 2]
  
  p_net <- ggplot(gg_net, aes(x = x, y = y, xend = xend, yend = yend)) +
    coord_cartesian(xlim = c(-0.16, 1.13), ylim = c(-0.16, 1.20), clip = "off") +
    geom_edges(
      aes(color = name, linewidth = flow_strength, linetype = flow_sign, alpha = flow_strength),
      curvature = 0.14, arrow = arrow(length = unit(0.9, "lines"), type = "closed")
    ) +
    geom_nodes(aes(color = name, size = si_abs, shape = si_sign), alpha = 0.92) +  
    scale_size_continuous(range = c(7, 26)) + 
    scale_shape_manual(values = c("Positive" = 16, "Negative" = 15)) +
    geom_text(
      data = nodes_only,
      aes(x = lbl_x, y = lbl_y, label = name),
      inherit.aes = FALSE, color = "black", size = 6.2, fontface = "bold"
    ) +
    scale_linewidth_continuous(range = c(0.9, 4.2)) + 
    scale_alpha_continuous(range = c(0.45, 0.92)) + 
    scale_linetype_manual(values = c("Positive" = "solid", "Negative" = "41")) +
    scale_color_manual(values = okabe_ito_net) +
    theme_blank() +
    labs(title = paste("Normalized Causal Network (\u03c4):", gsub("_", "-", dataset_name))) +
    theme(
      plot.title      = element_text(size = 18.0, face = "bold", margin = margin(b = 6)),
      plot.margin     = margin(t = 8, r = 10, b = 8, l = 10),
      legend.position = "none"
    )
  
  return(list(net = p_net, si = p_si))
}

# ------------------------------------------------------------------------------
# 4. EXECUTE & EXPORT
# ------------------------------------------------------------------------------
cat("\nRunning Clean MD-IF & System Impact Analysis...\n")
plots_obs   <- generate_dataset_plots("Observed")
plots_can   <- generate_dataset_plots("CanESM5")
plots_ec    <- generate_dataset_plots("EC_Earth3")
plots_miroc <- generate_dataset_plots("MIROC6")

final_plot <- ggarrange(
  plots_obs$net,   plots_obs$si,
  plots_can$net,   plots_can$si,
  plots_ec$net,    plots_ec$si,
  plots_miroc$net, plots_miroc$si,
  ncol = 2, nrow = 4, align = "hv",
  labels = c("a", "b", "c", "d", "e", "f", "g", "h"),
  font.label = list(size = 22, face = "bold", color = "black")
)

ggsave("./figures/Figure_03_Climate_MDIF_Normalized_Tau_Panel.png", plot = final_plot, 
       width = 16, height = 22.4, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_03_Climate_MDIF_Normalized_Tau_Panel.jpg", plot = final_plot, 
       width = 16, height = 22.4, units = "in", dpi = 300, bg = "white")

write.csv(all_if_results, "./output/MD_IF_Normalized_Tau_Significance_Table.csv", row.names = FALSE)
write.csv(all_si_results, "./output/MD_IF_System_Impacts_Table.csv", row.names = FALSE)

cat("\n=== 8-VARIABLE SYSTEM IMPACT SUMMARY (Nats/yr) ===\n")
si_wide <- tidyr::pivot_wider(all_si_results[, c("Dataset", "Variable", "SI_Nats")],
                              names_from = Dataset, values_from = SI_Nats)
print(as.data.frame(si_wide), row.names = FALSE)

cat("\nSuccess! Figure_03 and CSVs saved to ./figures and ./output.\n")

# ==============================================================================
# 06_plot_2D_spatial_panels.R
# Unified Robinson-projection plotting engine for 2D Spatial Normalized Tau
# (95% Fisher CI masked) and Local Temperature System Impact (SI) maps.
# Enlarged publication typography for crisp legibility at 100% Word / print width.
# ==============================================================================
library(terra)
library(sf)
library(ggplot2)
library(dplyr)
library(RColorBrewer)
library(rnaturalearth)
library(rnaturalearthdata)
library(scales)
library(ggpubr)

sf::sf_use_s2(FALSE)
if (!dir.exists("./figures")) dir.create("./figures", recursive = TRUE)

# ------------------------------------------------------------------------------
# 1. PREPARE ROBINSON COASTLINES & GLOBE BOUNDARY POLYGON
# ------------------------------------------------------------------------------
robin_crs <- "+proj=robin +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"

countries_sf  <- ne_countries(scale = 50, returnclass = "sf")
countries_rob <- st_transform(countries_sf, crs = robin_crs)

lon_seq <- seq(-180, 180, by = 1)
lat_seq <- seq(-90, 90, by = 1)
globe_ring <- rbind(
  cbind(lon_seq, -90),
  cbind(180, lat_seq),
  cbind(rev(lon_seq), 90),
  cbind(-180, rev(lat_seq))
)
bb_sf  <- st_sfc(st_polygon(list(globe_ring)), crs = 4326)
bb_rob <- st_transform(bb_sf, crs = robin_crs)

# 9-class RdBu diverging palette (clean #B2182B crimson and #2166AC royal blue endpoints)
rdbu_cols <- rev(brewer.pal(9, "RdBu"))

# ------------------------------------------------------------------------------
# 2. LOAD COMPUTED SPATIAL .RDS OBJECTS & PRINT SI DIAGNOSTICS
# ------------------------------------------------------------------------------
datasets <- c("Observed", "CanESM5", "EC_Earth3", "MIROC6")
spatial_data <- lapply(datasets, function(d) {
  fpath <- sprintf("./output/spatial_maps/Spatial_MDIF_SI_%s_1870_2019.rds", d)
  if (!file.exists(fpath)) stop("Missing computed spatial file: ", fpath)
  readRDS(fpath)
})
names(spatial_data) <- datasets

cat("\n=== LOCAL SYSTEM IMPACT (SI_local) RANGE DIAGNOSTICS ===\n")
for (d in datasets) {
  si_v <- as.vector(spatial_data[[d]]$SI_local)
  si_v <- si_v[!is.na(si_v)]
  qs <- quantile(si_v, probs = c(0, 0.01, 0.05, 0.50, 0.95, 0.99, 1))
  cat(sprintf("%-10s: min=%+.4f | p01=%+.4f | p05=%+.4f | med=%+.4f | p95=%+.4f | p99=%+.4f | max=%+.4f\n",
              d, qs[1], qs[2], qs[3], qs[4], qs[5], qs[6], qs[7]))
}

# ------------------------------------------------------------------------------
# 3. HELPER: PROJECT MASKED LON/LAT MATRIX TO ROBINSON GGPLOT OBJECT
# ------------------------------------------------------------------------------
make_robinson_map <- function(lon, lat, val_mat, mask_keep, c_lim, panel_title,
                              legend_title, bar_width_cm = 6.8, bar_height_cm = 0.48,
                              title_sz = 14.0, leg_title_sz = 14.0, leg_text_sz = 13.0) {
  plot_mat <- val_mat
  plot_mat[!mask_keep] <- NA_real_
  
  lat_desc_idx <- order(lat, decreasing = TRUE)
  r_mat <- t(plot_mat[, lat_desc_idx, drop = FALSE])
  
  dx <- median(diff(sort(lon)))
  dy <- median(diff(sort(lat)))
  ext_ll <- ext(min(lon) - dx / 2, max(lon) + dx / 2,
                min(lat) - dy / 2, max(lat) + dy / 2)
  
  r_ll  <- rast(r_mat, extent = ext_ll, crs = "EPSG:4326")
  r_rob <- project(r_ll, robin_crs, res = 50000, method = "near")
  df_sig <- as.data.frame(r_rob, xy = TRUE, na.rm = TRUE)
  colnames(df_sig) <- c("x", "y", "value")
  
  tick_breaks <- seq(-c_lim, c_lim, length.out = 5)
  
  p <- ggplot() +
    geom_sf(data = bb_rob, fill = "#E4E4E4", color = NA) +
    geom_raster(data = df_sig, aes(x = x, y = y, fill = value)) +
    geom_sf(data = countries_rob, color = "grey25", fill = NA, linewidth = 0.24) +
    geom_sf(data = bb_rob, color = "grey50", fill = NA, linewidth = 0.38) +
    scale_fill_gradientn(
      colours = rdbu_cols,
      limits  = c(-c_lim, c_lim),
      breaks  = tick_breaks,
      labels  = sprintf("%.2f", tick_breaks),
      oob     = squish,
      name    = legend_title,
      guide   = guide_colorbar(
        title.position = "top",
        title.hjust    = 0.5,
        barwidth       = unit(bar_width_cm, "cm"),
        barheight      = unit(bar_height_cm, "cm"),
        ticks.colour   = "grey20",
        frame.colour   = "grey40"
      )
    ) +
    coord_sf(crs = robin_crs, expand = FALSE) +
    theme_void() +
    labs(title = panel_title) +
    theme(
      plot.title      = element_text(size = title_sz, hjust = 0.5, face = "bold",
                                     lineheight = 1.08, margin = margin(b = 4)),
      legend.position = "bottom",
      legend.title    = element_text(size = leg_title_sz, face = "bold", margin = margin(b = 4)),
      legend.text     = element_text(size = leg_text_sz, color = "black"),
      plot.margin     = margin(t = 5, r = 6, b = 5, l = 6)
    )
  
  return(p)
}

# Build a 4-row vertical column for a single driver with its own shared bottom colorbar
build_driver_column <- function(drv, c_lim, bar_width_cm = 6.8, col_labels = NULL,
                                title_sz = 14.0, leg_title_sz = 14.0, leg_text_sz = 13.0,
                                label_sz = 18.5, two_line_header = FALSE) {
  col_plots <- lapply(datasets, function(dname) {
    obj   <- spatial_data[[dname]]
    tau_m <- obj$tau21[, , drv]
    err_m <- obj$err95_tau[, , drv]
    keep  <- !is.na(tau_m) & !is.na(err_m) & (abs(tau_m) > err_m)
    
    cos_w   <- outer(rep(1, length(obj$lon)), cos(obj$lat * pi / 180))
    valid   <- !is.na(tau_m)
    pct_sig <- round(100 * sum(cos_w[keep]) / sum(cos_w[valid]), 0)
    
    lbl_dname <- ifelse(dname == "Observed", "Observed (HadCRUT5)", gsub("_", "-", dname))
    sep_str   <- if (two_line_header) ":\n" else ": "
    title_str <- sprintf("%s%s%s \u2192 TEMP(x,y) (%d%% area sig.)", lbl_dname, sep_str, drv, pct_sig)
    leg_str   <- sprintf("%s \u2192 TEMP(x,y): Normalized Info Flow (\u03c4)", drv)
    
    make_robinson_map(obj$lon, obj$lat, tau_m, keep, c_lim, title_str, leg_str,
                      bar_width_cm = bar_width_cm, title_sz = title_sz,
                      leg_title_sz = leg_title_sz, leg_text_sz = leg_text_sz)
  })
  
  ggarrange(
    plotlist = col_plots, ncol = 1, nrow = 4,
    common.legend = TRUE, legend = "bottom",
    labels = col_labels,
    font.label = list(size = label_sz, face = "bold", color = "black")
  )
}

# ------------------------------------------------------------------------------
# 4. RENDER FIGURES 04, 05, 06 AND SUPPLEMENTARY FIGURE S2
# ------------------------------------------------------------------------------
cat("\nRendering Figure 04: External Forcings (GHG [±0.40] & Aerosol [±0.20], 4x2)...\n")
col_ghg <- build_driver_column("GHG",     c_lim = 0.40, bar_width_cm = 6.8, col_labels = c("a", "c", "e", "g"))
col_aer <- build_driver_column("Aerosol", c_lim = 0.20, bar_width_cm = 6.8, col_labels = c("b", "d", "f", "h"))
fig_04  <- ggarrange(col_ghg, col_aer, ncol = 2, nrow = 1)
ggsave("./figures/Figure_04_Spatial_Forcings_4x2.png", fig_04,
       width = 13.5, height = 16.8, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_04_Spatial_Forcings_4x2.jpg", fig_04,
       width = 13.5, height = 16.8, units = "in", dpi = 300, bg = "white")

cat("Rendering Figure 05: Internal Climate Modes (AMO [±0.20] & PDO [±0.16], 4x2)...\n")
col_amo <- build_driver_column("AMO", c_lim = 0.20, bar_width_cm = 6.8, col_labels = c("a", "c", "e", "g"))
col_pdo <- build_driver_column("PDO", c_lim = 0.16, bar_width_cm = 6.8, col_labels = c("b", "d", "f", "h"))
fig_05  <- ggarrange(col_amo, col_pdo, ncol = 2, nrow = 1)
ggsave("./figures/Figure_05_Spatial_Pacemakers_4x2.png", fig_05,
       width = 13.5, height = 16.8, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_05_Spatial_Pacemakers_4x2.jpg", fig_05,
       width = 13.5, height = 16.8, units = "in", dpi = 300, bg = "white")

cat("Rendering Figure 06: Active Sources vs. Sinks (TEMP(x,y) -> System SI [±0.08, |SI|>=0.02], 2x2)...\n")
SI_SMALL_THRESH <- 0.02
s1_plots <- lapply(datasets, function(d) {
  obj  <- spatial_data[[d]]
  si_m <- obj$SI_local
  keep <- !is.na(si_m) & (abs(si_m) >= SI_SMALL_THRESH)
  
  cos_w   <- outer(rep(1, length(obj$lon)), cos(obj$lat * pi / 180))
  valid   <- !is.na(si_m)
  pct_act <- round(100 * sum(cos_w[keep]) / sum(cos_w[valid]), 0)
  
  lbl_dname <- ifelse(d == "Observed", "Observed (HadCRUT5)", gsub("_", "-", d))
  make_robinson_map(
    obj$lon, obj$lat, si_m, keep, c_lim = 0.08,
    panel_title  = sprintf("%s: TEMP(x,y) \u2192 System (%d%% area |SI| \u2265 0.02)", lbl_dname, pct_act),
    legend_title = "Local System Impact [Nats/year] (masked |SI| < 0.02)",
    bar_width_cm = 8.4, bar_height_cm = 0.50,
    title_sz     = 13.5, leg_title_sz = 14.5, leg_text_sz = 13.2
  )
})
fig_06 <- ggarrange(
  plotlist = s1_plots, ncol = 2, nrow = 2,
  common.legend = TRUE, legend = "bottom",
  labels = c("a", "b", "c", "d"),
  font.label = list(size = 18.5, face = "bold", color = "black")
)
ggsave("./figures/Figure_06_Spatial_LocalTemp_SI_2x2.png", fig_06,
       width = 13.5, height = 9.2, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_06_Spatial_LocalTemp_SI_2x2.jpg", fig_06,
       width = 13.5, height = 9.2, units = "in", dpi = 300, bg = "white")

cat("Rendering Figure S2: Fast & Episodic Drivers (SOI [±0.16], Volcanic [±0.08], Solar [±0.06], 4x3)...\n")
col_soi   <- build_driver_column("SOI",      c_lim = 0.16, bar_width_cm = 5.8, col_labels = c("a", "d", "g", "j"),
                                 title_sz = 16.0, leg_title_sz = 16.0, leg_text_sz = 14.5, label_sz = 22, two_line_header = TRUE)
col_volc  <- build_driver_column("Volcanic", c_lim = 0.08, bar_width_cm = 5.8, col_labels = c("b", "e", "h", "k"),
                                 title_sz = 16.0, leg_title_sz = 16.0, leg_text_sz = 14.5, label_sz = 22, two_line_header = TRUE)
col_solar <- build_driver_column("Solar",    c_lim = 0.06, bar_width_cm = 5.8, col_labels = c("c", "f", "i", "l"),
                                 title_sz = 16.0, leg_title_sz = 16.0, leg_text_sz = 14.5, label_sz = 22, two_line_header = TRUE)
fig_s2    <- ggarrange(col_soi, col_volc, col_solar, ncol = 3, nrow = 1)

ggsave("./figures/Figure_S2_Spatial_FastDrivers_4x3.png", fig_s2,
       width = 18.0, height = 16.8, units = "in", dpi = 300, bg = "white")
ggsave("./figures/Figure_S2_Spatial_FastDrivers_4x3.jpg", fig_s2,
       width = 18.0, height = 16.8, units = "in", dpi = 300, bg = "white")

cat("\nUpdated spatial figures (Figure_04, Figure_05, Figure_06, Figure_S2) saved to ./figures/!\n")

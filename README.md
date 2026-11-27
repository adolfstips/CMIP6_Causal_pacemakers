# CMIP6 Causal Fidelity & Internal Ocean Pacemakers (`CMIP6-Causal-Pacemakers`)

Reproducible R analysis, figure-generation, and table-generation codebase accompanying the manuscript:

> **CMIP6 models capture forced global warming but miss internal ocean pacemakers**  
> Adolf Stips, X. San Liang, and Diego Macias-Moy

---

## Overview

This repository integrates **Singular Spectrum Analysis (SSA)** mode isolation with *ab initio* **Multivariate Normalized Liang–Kleeman Information Flow ($\tau_{2 \to 1}$)** and cumulative **System Impact ($\mathrm{SI}$)** analysis over the common historical period **1870–2019** ($N = 150\ \mathrm{yr}$) across four progressively resolved scales:

1. **Macro-Scale External Forcing Benchmark (`GMST`):** Evaluates multivariate causal transfer from IPCC AR6 Effective Radiative Forcings (`GHG`, `Aerosol`, `Volcanic`, `Solar`) into Global Mean Surface Temperature (`GMST`) across $n = 29$ independent CMIP6 models (spanning $\mathrm{ECS} = 1.83\text{–}5.63\ \mathrm{K}$) against HadCRUT5 observations (**Fig. 1**, **Extended Data Table 1**, **Supplementary Table S1**).
2. **Spectral Mode Isolation (1D SSA):** Extracts the multidecadal oceanic slow modes ($>15\ \mathrm{yr}$) of the Atlantic Multidecadal Oscillation (`AMO`) and Pacific Decadal Oscillation (`PDO`), and the interannual ENSO band ($2.0\text{–}7.5\ \mathrm{yr}$) of the Southern Oscillation Index (`SOI`), quantifying explained variance shares and residual weighted correlations ($|w\text{-corr}|$) across observations (NOAA ERSSTv5, CRU) and representative high-, mid-, and low-ECS CMIP6 models (`CanESM5`, `EC-Earth3`, `MIROC6`, plus reference `CESM2`) (**Fig. 2**, **Extended Data Table 2**, **Supplementary Fig. S1**).
3. **Global 8-Variable Causal Networks & System Impact (`SI`):** Reconstructs exogenous-constrained 8-variable global causal graphs (`GHG`, `Aerosol`, `Volcanic`, `Solar`, `AMO`, `PDO`, `SOI`, `GMST`) and cumulative System Impact hierarchies ($\mathrm{Nats\ yr}^{-1}$) (**Fig. 3**, **Extended Data Table 3**, **Supplementary Table S2**).
4. **Spatially Explicit $1^\circ \times 1^\circ$ Teleconnections & Source–Sink Mapping (`TEMP(x,y)`):** Evaluates incoming normalized information flow ($\tau_{2 \to 1}$, masked at $95\%$ Fisher confidence, $p < 0.05$) and outgoing local surface temperature System Impact ($\mathrm{SI}_{\mathrm{local}}$, active threshold $|\mathrm{SI}_{\mathrm{local}}| \ge 0.02\ \mathrm{Nats\ yr}^{-1}$) across $64,800$ global grid cells (**Figs. 4–6**, **Supplementary Fig. S2**, **Supplementary Table S3**).

---

## Repository Directory Structure

```text
.
├── run_all.R                        # Master execution script (runs 00 -> 07 & logs timings)
├── 00_prepare_ensemble_tas.R        # Curates 29 independent CMIP6 GMST anomaly series
├── 01_run_ensemble_MDIF.R           # 29-model 5-var MD-IF analysis & Figure 01 (panels a, b)
├── 02_calc_SSA_all_indices.R        # Unified 1D SSA decomposition for AMO, PDO, SOI
├── 03_plot_SSA_panels.R             # Plots Figure 02 (3x1) & Supplementary Figure S1 (3x2)
├── 04_run_MDIF_analysis.R           # 8-var 1D causal networks, SI & Figure 03 (panels a-h)
├── 05_calc_2D_spatial_MDIF_SI.R     # Vectorized 2D 1x1 deg spatial MD-IF & Local SI engine
├── 06_plot_2D_spatial_panels.R      # Robinson projection maps: Figures 04, 05, 06 & Fig. S2
├── 07_generate_all_word_tables.R    # Generates Extended Data Tables 1-3 & Tables S1-S3 (.docx)
├── input/
│   ├── CMIP6_AR6_Forcings_1850_2019.csv
│   ├── CMIP6_Ensemble_Annual_Anomalies_1850_2023.csv
│   ├── CMIP6_Ensemble_ECS_Table.csv
│   ├── MD_IF_Grand_Matrix_1870_2019.csv
│   ├── indices_raw/                 # 15 annual unfiltered AMO, PDO, SOI .dat series
│   └── gridded/                     # 1x1 deg annual NetCDF files (hosted on Zenodo)
├── output/                          # Generated CSV tables, SSA .dat modes & spatial .rds arrays
├── figures/                         # Publication-ready PNG/JPG figures (300 dpi)
└── tables/                          # Publication-ready Word (.docx) tables
```

---

## Sequential Script Pipeline & Deliverable Map

| Script | Role | Generated Figures & Tables |
| :--- | :--- | :--- |
| `00_prepare_ensemble_tas.R` | Aggregates monthly CMIP6 `historical + SSP2-4.5` `tas` series to annual anomalies (1961–1990 baseline) across 29 independent models. | `./input/CMIP6_Ensemble_Annual_Anomalies_1850_2023.csv` |
| `01_run_ensemble_MDIF.R` | Computes 5-variable normalized $\tau_{2 \to 1}$ (`GHG`, `Aerosol`, `Volcanic`, `Solar` $\to$ `GMST`) across 29 models and HadCRUT5. | `./figures/Figure_01_CMIP6_Ensemble_29Models_MDIF.jpg`<br>`./output/CMIP6_Ensemble_29Models_MDIF_All.csv`<br>`./output/CMIP6_Ensemble_29Models_MDIF_Summary.csv` |
| `02_calc_SSA_all_indices.R` | Runs 1D SSA ($L = \lfloor(N+1)/2\rfloor$) on all 15 `AMO`, `PDO`, and `SOI` series and verifies bit-for-bit agreement with the Grand Matrix. | `./output/SSA_All_Indices_Raw_and_Reconstructed.csv`<br>`./output/SSA_Spectral_Diagnostics_Summary.csv`<br>`./output/ssa_modes/*.dat` |
| `03_plot_SSA_panels.R` | Plots SSA-isolated modes (`a–c`) and raw-vs-SSA comparisons (`a–f`). | `./figures/Figure_02_SSA_Isolated_Modes_3x1.jpg`<br>`./figures/Figure_S1_Raw_vs_SSA_3x2.jpg` |
| `04_run_MDIF_analysis.R` | Computes exogenous-masked 8-variable normalized $\tau_{2 \to 1}$ networks and System Impact ($\mathrm{SI}$) hierarchies. | `./figures/Figure_03_Climate_MDIF_Normalized_Tau_Panel.jpg`<br>`./output/MD_IF_System_Impacts_Table.csv`<br>`./output/MD_IF_Normalized_Tau_Significance_Table.csv` |
| `05_calc_2D_spatial_MDIF_SI.R` | Vectorized 8-variable spatial engine computing $\tau_{j \to \mathrm{TEMP}(x,y)}$, $95\%$ Fisher CI, and $\mathrm{SI}_{\mathrm{local}}(x,y)$ across 64,800 grid cells (~40 s). | `./output/spatial_maps/Spatial_MDIF_SI_*_1870_2019.rds`<br>`./output/Spatial_MDIF_Area_Summary_1870_2019.csv` |
| `06_plot_2D_spatial_panels.R` | Projects significance-masked $1^\circ \times 1^\circ$ fields onto the Robinson CRS (`+proj=robin`, 50 km resolution) using a 9-class `RdBu` palette. | `./figures/Figure_04_Spatial_Forcings_4x2.jpg`<br>`./figures/Figure_05_Spatial_Pacemakers_4x2.jpg`<br>`./figures/Figure_06_Spatial_LocalTemp_SI_2x2.jpg`<br>`./figures/Figure_S2_Spatial_FastDrivers_4x3.jpg` |
| `07_generate_all_word_tables.R` | Formats all CSV diagnostics into publication-ready Word (`.docx`) tables in `./tables/`. | `./tables/Extended_Data_Table_1_CMIP6_Ensemble_Summary.docx`<br>`./tables/Extended_Data_Table_2_SSA_Spectral_Diagnostics.docx`<br>`./tables/Extended_Data_Table_3_System_Impacts_and_GMST_Flows.docx`<br>`./tables/Table_S1_CMIP6_Models_ECS_and_Tau.docx`<br>`./tables/Table_S2_All_Pairwise_Network_Links.docx`<br>`./tables/Table_S3_Spatial_Area_Summary.docx` |

---

## Quick Start & Reproducibility

### 1. Required R Packages
Install all required CRAN packages in R ($\ge 4.2.0$):

```r
install.packages(c(
  "dplyr", "tidyr", "stringr", "ggplot2", "ggpubr", "ggrepel",
  "scales", "RColorBrewer", "Rssa", "igraph", "ggnetwork",
  "ncdf4", "terra", "sf", "rnaturalearth", "rnaturalearthdata", "gt"
))
```

### 2. Gridded NetCDF Input Files (Zenodo Archive)
Lightweight 1D time-series inputs (`./input/*.csv` and `./input/indices_raw/*.dat`) are included directly in this repository. To run the 2D spatial calculation script (`05_calc_2D_spatial_MDIF_SI.R`), place the four $1^\circ \times 1^\circ$ annual NetCDF files (available from the companion Zenodo archive) into `./input/gridded/`:
* `HadCRUT.5.1.0.0.analysis.anomalies.1x1.ensemble_ann_mean.nc` (variable: `tas_mean`)
* `cmip6_tas_mon_CanESM5_ssp245_r1i1p1f1_185001-210012_1deg.nc` (variable: `tas`)
* `cmip6_tas_mon_EC-Earth3_ssp245_r1i1p1f1_185001-210012_1deg.nc` (variable: `tas`)
* `cmip6_tas_mon_MIROC6_ssp245_r1i1p1f1_185001-210012_1deg.nc` (variable: `tas`)

*(Note: If the precomputed `.rds` files are already present in `./output/spatial_maps/`, you can set `RUN_CALCULATIONS <- FALSE` in `run_all.R` to regenerate all figures and Word tables in ~20 seconds without needing the NetCDF files).*

### 3. Run the Full Pipeline
From the root repository folder in R or RStudio:

```r
source("run_all.R")
```

Or from the terminal:

```bash
Rscript run_all.R
```

All console diagnostics, verification checks, and per-script execution times are automatically saved to `./output_collection.txt` (and mirrored in `./output/output_collection.txt`).



To regenerate only the figures and Word tables from pre-computed files in ./output/, set RUN_CALCULATIONS <- FALSE at the top of run_all.R.

Output Mapping to Manuscript Display Items
Main Text Figures (./figures/)
Figure_01_CMIP6_Ensemble_29Models_MDIF.png (.jpg): External radiative forcing causality on GMST across 29 CMIP6 models and HadCRUT5 (a) and dependence on Equilibrium Climate Sensitivity (b).

Figure_02_SSA_Isolated_Modes_3x1.png (.jpg): SSA-isolated multidecadal cores of AMO (a) and PDO (b), and interannual ENSO band of SOI (c).

Figure_03_Climate_MDIF_Normalized_Tau_Panel.png (.jpg): Exogenous-constrained 8-variable normalized causal networks and System Impact (
S
I
SI) hierarchies (a–h).

Figure_04_Spatial_Forcings_4x2.png (.jpg): Spatially explicit (1×1) causal footprints of GHG -> TEMP(x,y) and Aerosol -> TEMP(x,y) (a–h).

Figure_05_Spatial_Pacemakers_4x2.png (.jpg): Spatially explicit (1×1) causal teleconnections of AMO -> TEMP(x,y) and PDO -> TEMP(x,y) (a–h).

Figure_06_Spatial_LocalTemp_SI_2x2.png (.jpg): Active climate causal sources versus passive sinks mapped via outgoing local temperature System Impact (TEMP(x,y) -> System, a–d).

Extended Data & Supplementary Tables (./tables/)
Extended_Data_Table_1_CMIP6_Ensemble_Summary.docx: Summary of external forcing causality on GMST across 29 CMIP6 models vs. HadCRUT5.

Extended_Data_Table_2_SSA_Spectral_Diagnostics.docx: SSA spectral periods, variance shares, and residual 
∣𝑤-cor ∣∣w-corr∣ diagnostics.

Extended_Data_Table_3_System_Impacts_and_GMST_Flows.docx: Unified network System Impacts (Part A) and normalized information flows into GMST (Part B).

Table_S1_CMIP6_Models_ECS_and_Tau.docx: Individual 29-model ECS values and forcing 
𝜏2→1τ2→1​  registry.

Table_S2_All_Pairwise_Network_Links.docx: Complete 28 exogenous-constrained pairwise 
𝜏2→1τ2→1​  links per dataset.

Table_S3_Spatial_Area_Summary.docx: Global cosine-latitude area-weighted significant fractions and mean 
𝜏2→1τ2→1​ values into TEMP(x,y).
  
  
  



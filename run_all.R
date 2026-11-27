# ==============================================================================
# run_all.R
# Master execution script for the CMIP6 Causal Pacemakers repository
# Executes scripts 00 to 07 in sequence and logs output + timings to
# output_collection.txt
# ==============================================================================

# Toggle:
#   TRUE  = Run full pipeline (data preparation, SSA, 1D/2D MD-IF & SI, plots, tables)
#   FALSE = Skip heavy data/2D grid calculations (00, 02, 05) and only regenerate
#           figures and Word tables from existing ./output/ files
RUN_CALCULATIONS <- TRUE

log_file <- "output_collection.txt"

# Close any leftover open sinks before starting
while (sink.number() > 0) sink()

# Open log file while keeping console output visible (split = TRUE)
sink(log_file, split = TRUE)

cat("==============================================================================\n")
cat("CMIP6 CAUSAL PACEMAKERS - MASTER PIPELINE EXECUTION LOG\n")
cat("Started at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Mode:      ", ifelse(RUN_CALCULATIONS, "FULL COMPUTATION + PLOTS & TABLES",
                          "PLOTS & TABLES ONLY"), "\n")
cat("==============================================================================\n\n")

# Ensure output directories exist
for (d in c("./input", "./output", "./figures", "./tables")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# Clean old figures and tables before running
unlink(list.files("./figures", full.names = TRUE))
unlink(list.files("./tables",  full.names = TRUE))

# Define ordered pipeline steps
pipeline_df <- data.frame(
  Step = c("00", "01", "02", "03", "04", "05", "06", "07"),
  Script = c(
    "00_prepare_ensemble_tas.R",
    "01_run_ensemble_MDIF.R",
    "02_calc_SSA_all_indices.R",
    "03_plot_SSA_panels.R",
    "04_run_MDIF_analysis.R",
    "05_calc_2D_spatial_MDIF_SI.R",
    "06_plot_2D_spatial_panels.R",
    "07_generate_all_word_tables.R"
  ),
  Calc_Only = c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
  Description = c(
    "Curate 29-model CMIP6 + HadCRUT5 annual GMST anomalies",
    "Run 29-model ensemble MD-IF analysis & plot Figure 01",
    "Isolate AMO, PDO & SOI modes via Singular Spectrum Analysis (SSA)",
    "Plot SSA isolated modes (Figure 02) & raw vs. SSA comparison (Figure S1)",
    "Run 8-variable 1D causal networks & System Impact (Figure 03)",
    "Compute 2D (1x1 deg) spatial MD-IF & local System Impact grids",
    "Render Robinson 2D spatial causality maps (Figures 04, 05, 06 & S2)",
    "Generate all 6 publication Word (.docx) tables in ./tables/"
  ),
  stringsAsFactors = FALSE
)

timing_df <- data.frame(
  Step        = character(),
  Script      = character(),
  Status      = character(),
  Seconds     = numeric(),
  stringsAsFactors = FALSE
)

t_pipeline_start <- proc.time()["elapsed"]

for (i in seq_len(nrow(pipeline_df))) {
  step_id   <- pipeline_df$Step[i]
  scr_name  <- pipeline_df$Script[i]
  is_calc   <- pipeline_df$Calc_Only[i]
  desc_text <- pipeline_df$Description[i]
  
  cat("------------------------------------------------------------------------------\n")
  cat(sprintf("[Step %s] %s\n", step_id, scr_name))
  cat(sprintf("Task:     %s\n", desc_text))
  
  if (!RUN_CALCULATIONS && is_calc) {
    cat("Status:   SKIPPED (RUN_CALCULATIONS = FALSE)\n\n")
    timing_df <- rbind(timing_df, data.frame(
      Step = step_id, Script = scr_name, Status = "SKIPPED", Seconds = 0.0,
      stringsAsFactors = FALSE
    ))
    next
  }
  
  if (!file.exists(scr_name)) {
    cat(sprintf("ERROR:    Script '%s' not found in working directory!\n\n", scr_name))
    timing_df <- rbind(timing_df, data.frame(
      Step = step_id, Script = scr_name, Status = "MISSING", Seconds = NA_real_,
      stringsAsFactors = FALSE
    ))
    next
  }
  
  t0 <- proc.time()["elapsed"]
  status_str <- "OK"
  
  tryCatch(
    {
      source(scr_name, local = new.env(parent = globalenv()))
    },
    error = function(e) {
      status_str <<- paste0("ERROR: ", conditionMessage(e))
      cat(sprintf("\n*** ERROR in %s: %s ***\n", scr_name, conditionMessage(e)))
    }
  )
  
  dt_sec <- round(as.numeric(proc.time()["elapsed"] - t0), 2)
  cat(sprintf("[Step %s] Finished in %.2f seconds (%s)\n\n", step_id, dt_sec, status_str))
  
  timing_df <- rbind(timing_df, data.frame(
    Step = step_id, Script = scr_name, Status = status_str, Seconds = dt_sec,
    stringsAsFactors = FALSE
  ))
}

# Force Windows NTFS CreationTime and LastWriteTime to match the current run time
if (.Platform$OS.type == "windows") {
  all_out_files <- c(
    list.files("./figures", full.names = TRUE),
    list.files("./tables",  full.names = TRUE),
    list.files("./output",  full.names = TRUE, recursive = TRUE)
  )
  Sys.setFileTime(all_out_files, Sys.time())
  
  ps_script <- "Get-ChildItem -Path './figures/*','./tables/*','./output/*' -File | ForEach-Object { $_.CreationTime = $_.LastWriteTime }"
  shell(sprintf('powershell -NoProfile -Command "%s"', ps_script), intern = TRUE)
}

t_total <- round(as.numeric(proc.time()["elapsed"] - t_pipeline_start), 2)

cat("==============================================================================\n")
cat("PIPELINE EXECUTION SUMMARY\n")
cat("==============================================================================\n")
for (r in seq_len(nrow(timing_df))) {
  cat(sprintf("  Step %s | %-32s | %7.2f s | %s\n",
              timing_df$Step[r], timing_df$Script[r],
              timing_df$Seconds[r], timing_df$Status[r]))
}
cat("------------------------------------------------------------------------------\n")
cat(sprintf("Total elapsed time: %.2f seconds (%.2f minutes)\n", t_total, t_total / 60))
cat("Finished at:       ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Log saved to:      ", log_file, "\n")
cat("==============================================================================\n")

# Close sink cleanly
while (sink.number() > 0) sink()


# ==============================================================================
# run_all.R
# Runs the whole trial pipeline end to end from the repository root.
# ==============================================================================

message("Step 1/4: Generating the synthetic trial dataset...")
source(file.path("R", "00_generate_synthetic_data.R"))

message("Step 2/4: Efficacy and safety analysis (Tables 1-5)...")
source(file.path("R", "01_efficacy_safety_analysis.R"))

message("Step 3/4: Repeated-measures mixed models (Tables 6-7)...")
source(file.path("R", "02_repeated_measures_lmm.R"))

message("Step 4/4: Generating 300-dpi figures (Figures 1-3)...")
source(file.path("R", "03_generate_figures.R"))

message("Pipeline finished successfully.")

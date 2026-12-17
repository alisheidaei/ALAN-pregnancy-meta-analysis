# Reproduce every analysis, table and figure in results/.
# Run from the repository root:  Rscript run_all.R
# (or open ALAN_pregnancy_meta_analysis.Rproj in RStudio and source this file)
for (pkg in c("metafor", "readxl"))
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Please install the R package '", pkg, "'")

scripts <- c("R/convert_HR_to_OR.R",       # documents the HR -> OR conversion for Mu 2026
             "R/run_meta.R",               # GDM and preterm birth meta-analyses
             "R/run_maternal_composite.R", # exploratory composite maternal outcome
             "R/forest_by_outcome.R",      # forest plots grouped by outcome (Figures 2 and 3)
             "R/forest_supplementary.R",   # one forest plot per pooled analysis (supplementary)
             "R/run_rob_sensitivity.R")    # risk-of-bias (OHAT tier) sensitivity analyses
for (s in scripts) {
  message("\n==== ", s)
  source(s, local = new.env(), echo = FALSE)
}
message("\nDone. Outputs are in results/.")

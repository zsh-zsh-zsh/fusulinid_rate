# Run the whole pipeline: factor analysis, rates, bootstrap, summaries and Figures 1-6
# Usage (from the folder that contains data/ and R codes/):
#   "C:/Program Files/R/R-4.5.3/bin/x64/Rscript.exe" "R codes/run_all.R"

t0 <- Sys.time()

steps <- c(
  "R codes/2_factor_analysis.R",
  "R codes/3_setup.R",
  "R codes/4_bootstrap.R",
  "R codes/5_summaries.R",
  "R codes/6_resolution_contrasts.R",
  "R codes/7_fig6b_regression.R",
  "R codes/8_fig1.R",
  "R codes/9_fig2.R",
  "R codes/10_fig3.R",
  "R codes/11_fig4.R",
  "R codes/12_fig5.R",
  "R codes/13_fig6.R"
)

for (s in steps) {
  cat("\n=== ", s, " ===\n", sep = "")
  t1 <- Sys.time()
  source(s)
  cat("--- done in", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 2), "min\n")
}

cat("\nAll steps completed in",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "min\n")

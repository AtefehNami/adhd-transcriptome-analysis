# Namipashaki et al. | Figure 5E | Neuronal maturation in dopaminergic cultures
# From the extracted folder: Rscript code/run_analysis.R
# For numerical analyses without Arial/Cairo: Rscript code/run_analysis.R --scores-only
# Tested with R 4.4.3, Bioconductor 3.20 and singscore 1.26.0.
# To restore in R from the extracted folder:
#   install.packages("renv", repos = "https://cloud.r-project.org")
#   renv::restore(project = ".", lockfile = "renv.lock", prompt = FALSE)
#   renv::load(".")
#   source("code/run_analysis.R")
# Table S2 downloads from PMC on first use. For offline use, save the workbook
# from ref_url in 01_prepare_expression.R as reference/Shan_2024_Table_S2.xlsx.
# The nine libraries represent one donor per group, with two ADHD clones.
# Welch's test compares differentiation cultures. Inference is limited to these lines.
# Singscore method: Foroutan et al. (2018), https://doi.org/10.1186/s12859-018-2435-4
scripts <- c("01_prepare_expression.R", "02_calculate_singscore.R")
if (!"--scores-only" %in% commandArgs(trailingOnly = TRUE)) {
  scripts <- c(scripts, "03_generate_figure.R")
}
for (script in scripts) {
  message("Running ", script)
  sys.source(file.path("code", script), envir = new.env(parent = globalenv()))
}
# Keep numerical-library names and versions while omitting machine-specific paths.
session <- capture.output(sessionInfo())
session <- gsub("(?<=: )/[^; ]+/([^/; ]+)", "\\1", session, perl = TRUE)
writeLines(session, "metadata/sessionInfo.txt")

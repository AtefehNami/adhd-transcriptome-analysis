# Neuronal maturation analysis using singscore

Code and inputs for the neuronal maturation analysis and Figure 5E in the accompanying ADHD transcriptome manuscript.

## Analysis

The supplied TPM table contains 23,045 genes across nine differentiation cultures: six ADHD libraries from two clones of one donor and three HDFn control libraries from one donor.

The scripts obtain the MS-117 signature from Shan et al. (2024), Table S2, https://doi.org/10.1016/j.crmeth.2024.100858. Signature direction is determined from the published coefficient sign: 82 upregulated and 35 downregulated genes. Coefficient magnitudes are not used as weights.

Bidirectional singscore values are compared using a two-sided, unpaired Welch t-test. The comparison is between differentiation cultures from these two donor lines.

## Files

- `code/01_prepare_expression.R`: prepares the expression matrix and signature.
- `code/02_calculate_singscore.R`: calculates scores and the statistical comparison.
- `code/03_generate_figure.R`: generates Figure 5E.
- `code/run_analysis.R`: executes the workflow.
- `config/sample_metadata.csv`: sample, group, donor, clone and replicate labels.
- `input/Figure5E_TPM.tsv`: supplied expression input.
- `renv.lock`: records the R package environment.

## Setup and execution

Use R 4.4.3. The lockfile records Bioconductor 3.20 and singscore 1.26.0.

Set R’s working directory to this folder. Restore and load the environment, then run:

```r
install.packages("renv", repos = "https://cloud.r-project.org")
renv::restore(project = ".", lockfile = "renv.lock", prompt = FALSE)
renv::load(".")
source("code/run_analysis.R")
```

The signature workbook downloads on first execution and is checked against the checksum recorded in the script. Internet access is required unless that workbook is supplied locally as described in `code/run_analysis.R`.

Figure generation requires Arial and graphics support for Cairo and SVG.

To execute the numerical analysis without plotting, after loading the environment:

```r
source("code/01_prepare_expression.R")
source("code/02_calculate_singscore.R")
```

## Outputs

Execution creates `reference/`, `metadata/`, `results/` and, when plotting, `figures/`. Generated results and figures are not included in this source package.

The scripts and input structure were inspected during release preparation. The analysis was not rerun during that inspection.
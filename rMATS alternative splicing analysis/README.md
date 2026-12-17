# Junction-count analysis of alternative splicing in ADHD and HDFn neurons

The manuscript reports rMATS junction counts (JC) for all five event classes. Figure 5A uses the JC event tables. The gene sets for the primary GO analysis and the DEG comparison in Figure 5B–C come from the same JC events. The original rMATS workflow also generates junction plus exon-body counts (JCEC) and a JC/JCEC concordance table. Those additional results do not determine which events or genes enter the reported JC analysis.

This module covers rMATS, read QC, event summaries, JC gene lists and the volcano plot. The GO and DEG overlap analyses have separate scripts. No generated results, figures, logs, raw reads or alignments are distributed here.

## Design and statistical criteria

The nine libraries represent two donors. Group 1 comprises three differentiation replicates for each of two ADHD clones from one donor. Group 2 comprises three HDFn control replicates from one donor. The unpaired model compares libraries. Inference about differences across independent donors is limited by this design.

The analysis used rMATS-turbo 4.4.0, paired-end 150 bp reads and the reverse-stranded setting `fr-firststrand`. A positive ΔPSI means higher inclusion of the rMATS-defined form in ADHD. ΔPSI is the original `IncLevelDifference`, calculated as mean ADHD PSI minus mean HDFn PSI. The workflow preserves missing PSI values. It checks group order, replicate counts, PSI bounds and consistency with the rounded group means.

An event qualifies when its JC FDR is at most 0.05 and its absolute ΔPSI is at least 0.10. The workflow uses each event class's original JC FDR. It identifies events by event class and ID. A differentially spliced gene (DSG) has at least one qualifying JC event. Genes are counted once across all classes by stable Ensembl gene ID. The testable background includes genes with at least one JC event with finite FDR and ΔPSI. The GO workflow subsequently restricts the foreground and background to genes annotated for Biological Process.

## Input data

Use the study's RNA-seq reads described in the accompanying article's data availability statement. Match each library to `config/sample_metadata.tsv`. The table provides study identifiers, group, clone and required BAM filename. Reference file names and SHA256 checksums appear in `config/reference_sha256.tsv`. Use the GRCh38 primary assembly and Ensembl release 109 annotation. The scripts expect nine coordinate-sorted BAMs and adjacent BAI files. The analysis reads these files without altering them.

For readers starting from paired FASTQs, [alignment instructions](ALIGNMENT.md) give the commands and lane order used to prepare the inputs. Readers with the original BAMs can start below.

## Run in Linux or WSL2 Ubuntu

Use a fresh working copy of this directory with Bash, Conda, `flock` and GNU coreutils. Set the three input paths for your system. The environment file records the Linux packages used for the original run.

```bash
conda env create -f environment.yml
conda activate rmats_analysis
rmats.py --version
export CONDA_BASE="$(conda info --base)"
export BAM_DIR=/path/to/bams
export GTF=/path/to/Homo_sapiens.GRCh38.109.gtf
bash code/run_rmats_ADHD_vs_HDFn.sh
```

The runner validates sample names and ordering, BAM uniqueness, index presence and `samtools quickcheck`. It builds the group lists from sample metadata. The recorded parameters in `config/rmats_parameters.tsv` document the settings implemented in the scripts. Editing that table alone does not change the analysis.

The runner writes local files to `rmats_output/`, `rmats_tmp/`, `results_summary/`, `metadata/` and `logs/`. It also creates local BAM lists under `config/`. The supplied ignore rules exclude these paths from Git. The runner refuses to overwrite an existing run. Use a fresh directory for an independent reproduction.

The original summary script reads all ten rMATS result tables. The manuscript event set is `results_summary/all_significant_JC.tsv`. The five event classes are SE, A5SS, A3SS, MXE and RI. The default rMATS summary uses an FDR criterion alone. Use the JC columns in `results_summary/rmats_event_summary.tsv` for the combined thresholds.

Read QC uses each BAM's alignment record count as the denominator. A sample triggers review if it has no used reads, or if a category falls more than five percentage points outside the other samples' range and differs from their median by more than both ten percentage points and six scaled median absolute deviations. The script flags group mean differences above ten percentage points. These are workflow QC rules. They do not change the FDR or ΔPSI criteria.

## Recreate the manuscript gene lists

Run this separate step after rMATS. It needs only the five complete `*.MATS.JC.txt` files. Starting from significant events alone would lose the testable background.

```bash
python code/build_JC_gene_sets.py --rmats-dir rmats_output --output-dir results_summary
```

The command creates `rmats_JC_testable_genes.tsv` and `rmats_JC_differentially_spliced_genes.tsv`. The script isolates the original JC grouping code from the broader gene-set workflow. Together with the locally generated concordance file, these tables provide the three inputs expected by the separate GO script, which also runs a sensitivity analysis. The DEG comparison uses the two JC lists and Supplementary Table S3.

## Recreate Figure 5A

Use a separate plotting environment based on the activated rMATS environment. The first command after package installation prepares the original JC plotting data. The second colours significant events by type. The final command produces a panel without labels for figure assembly.

```bash
python -m venv --system-site-packages plotting_env
source plotting_env/bin/activate
python -m pip install -r figure_5A/requirements.txt
python figure_5A/plot_rmats_JC_volcano.py --input-dir rmats_output --output-dir figures/JC --confirm-group1-adhd
python figure_5A/plot_rmats_JC_volcano_by_eventtype.py --table figures/JC/tables/rMATS_JC_volcano_data.tsv --output-dir figures/JC
python figure_5A/plot_rmats_JC_volcano_by_eventtype_panel.py --table figures/JC/tables/rMATS_JC_volcano_data_by_eventtype.tsv --pdf figures/JC/figures/panel.pdf
```

The plotting scripts check the study-specific event counts before exporting. They use the original FDR and ΔPSI values. This distribution omits the original plotting scripts' self-packaging steps and renders the log base using mathematical typesetting.

## Verify the package

Run `sha256sum -c SHA256SUMS.txt` from the package root to verify the distributed files. In the rMATS environment, `python test_analysis_scripts.py` checks the summary and QC scripts with synthetic data. The [rMATS-turbo 4.4.0 documentation](https://github.com/Xinglab/rmats-turbo/tree/v4.4.0) describes the native file formats.

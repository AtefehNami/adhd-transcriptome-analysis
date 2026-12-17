**ADHD transcriptome gene-overlap analyses**

MATLAB code and input tables supporting the gene-overlap component of:

“Transcriptome profiling of iPSC–derived dopaminergic neurons from an individual with ADHD reveals differences associated with neuronal development and maturation”

**Scope**

The workflow uses the supplied differential-expression results for AN_002 versus HDFn to evaluate overlap with:

- GWAS-associated genes for ADHD, autism spectrum disorder, bipolar disorder, major depressive disorder and schizophrenia.
- The combined ASD rare-variant gene list.
- ADHD GWAS-associated genes in an additional analysis matched for gene length and expression detectability.

The runner specifies 100,000 permutations per analysis. Simple permutations sample gene sets matched in size. The additional ADHD analysis matches detectability bins and selects among the 100 closest candidate genes by log10 exonic-union length.

Diabetes is excluded. The runner does not perform length-only analyses or matched analyses for other disorders or ASD rare variants.

This is a focused overlap-analysis package. It does not contain the complete RNA-seq processing or differential-expression workflow, MAGMA execution, singscore maturation analysis, rMATS analysis, or manuscript figure-generation code.

**Requirements**

MATLAB with Statistics and Machine Learning Toolbox is required. The supplied archive does not identify the original MATLAB release or historical random-number seed. The release preparation involved static inspection only; the revised workflow has not been rerun or numerically validated.

**Files**

- `startup.m`: creates the output directory and adds project folders to the MATLAB path.
- `code/run_overlap_permutations.m`: runs the analyses described above.
- `code/DEGanalyses_GWASoverlap.m`: evaluates GWAS overlap and generates gene-score export tables.
- `code/DEGanalysis_ASDrare.m`: evaluates ASD rare-variant overlap.
- `code/precompute_candidate_pool.m`: constructs candidate pools for matched GWAS permutations.
- `code/import_*.m`: imports the supplied input tables.

The required inputs in `data/` are:

- `AN_002vsHDFn.csv`: precomputed differential-expression results. The source export also contains sibling-labelled columns; this workflow uses the existing AN_002-versus-HDFn contrast.
- `gene_length_detectability.csv`: gene-length and detectability annotations.
- `BIOMART_geneIDs.txt`: gene-identifier mappings used for gene-score exports.
- `pgcADHD3_MAGMAdefault_genes_entrezID.txt`: ADHD MAGMA gene results.
- `pgcASD_MAGMAdefault_genes_entrezID.txt`: ASD MAGMA gene results.
- `pgcBIP3_MAGMAdefault_genes_entrezID.txt`: bipolar-disorder MAGMA gene results.
- `pgcMDD4_MAGMAdefault_genes_entrezID.txt`: major-depression MAGMA gene results.
- `pgcSCZ3_MAGMAdefault_genes_entrezID.txt`: schizophrenia MAGMA gene results.
- `ASD_rare_variant_gene_list.xlsx`: rare-variant source tables and the combined list. The default analysis reads column A of the `combined FDR 0.05` worksheet.

Preserve the supplied filenames, worksheet names and column layout. The MAGMA tables are inputs; the scripts do not rerun MAGMA. The ASD combined list is supplied as an input rather than reconstructed by the runner.

**Running the analyses**

Set MATLAB’s Current Folder to the repository root, containing `startup.m`, `code/` and `data/`. Then execute:

```matlab
startup
run_overlap_permutations
```

These commands execute the analyses and generate files. They are not required merely to inspect or archive the code.

**Analysis conventions**

The supplied implementation selects MAGMA genes using a gene-level Bonferroni threshold of `P < 0.05 / number_of_MAGMA_rows`.

Overlap is evaluated for two DEG definitions:

- `FDR < 0.05`
- `FDR < 0.05` and `abs(log2FC) > 2`

Permutation values are calculated as the fraction of random gene sets with an overlap strictly greater than the observed overlap. The implementation does not add a plus-one correction. These are unadjusted permutation values.

The ASD function also prints a hypergeometric comparison. The GWAS function exports gene scores that can be used in downstream enrichment software; it does not run ErmineJ.

**Outputs and reproducibility**

Generated files are written to `output/` and are excluded from the source release.

The simple GWAS permutation table contains five disorder rows. The length-and-detectability-matched table contains only ADHD3. ASD overlap tables are labelled `Combined`.

`output/permutation_results.mat` stores the GWAS permutation tables, ASD permutation values, analysis settings, MATLAB version and initial random-number state for that execution.

The runner uses the current MATLAB random-number state and records it before analysis. It does not establish or recover the random-number state used for the manuscript. Exact agreement with historical manuscript values has not been demonstrated.

**Input provenance and reuse**

The input tables are supplied study materials. Their scientific sources are described in the associated manuscript. Preserve attribution and applicable terms for third-party data.

The code licence is provided in `LICENSE`. That licence does not replace any separate terms applying to third-party input data.

**Citation**

Cite the associated manuscript and the Zenodo record for the specific archived software release. The version DOI is provided in that record’s citation metadata.
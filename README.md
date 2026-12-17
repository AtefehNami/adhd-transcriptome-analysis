# ADHD dopaminergic neuron transcriptome analysis code

Code and selected inputs accompanying:

“Transcriptome profiling of iPSC–derived dopaminergic neurons from an individual with ADHD reveals differences associated with neuronal development and maturation”

## Contents

- `overlap analysis/`: MATLAB scripts and input tables for psychiatric GWAS and ASD rare-variant gene overlap. The workflow specifies 100,000 simple permutations for five GWAS disorders and combined ASD rare variants, plus an additional ADHD-only gene-length- and detectability-matched analysis. Diabetes is excluded.
- `rMAT_analysis/`: rMATS-turbo workflow, input validation, junction-count summaries, gene-list preparation and Figure 5A plotting scripts.
- `singscore maturation analysis/`: expression input, MS-117 signature preparation, bidirectional maturation scoring, Welch comparison and Figure 5E plotting scripts.

Read the README within each folder for requirements and execution instructions. Run each workflow from its own folder.

## Scope

This repository contains the three workflows listed above. It does not contain the complete RNA-seq processing and differential-expression pipeline or every manuscript analysis.

The rMATS module does not include the separate downstream splicing GO-enrichment and DEG-comparison scripts for Figure 5B–C.

Raw FASTQ files, BAM alignments and genome reference files are not distributed here. See the manuscript’s data availability statement and the rMATS input instructions.

The singscore workflow downloads its published signature reference on first execution. The rMATS alignment instructions additionally require HISAT2 2.2.3, separately from the supplied rMATS environment.

## Release verification

Release preparation included static inspection of scripts and input structure, Python and shell syntax checks for the rMATS package, and verification of its packaged checksums. The analyses were not rerun during that inspection.

## Reuse and citation

See LICENSE for the code licence. Preserve attribution and applicable terms for third-party inputs and references.

Cite the accompanying manuscript and the Zenodo record for the specific archived release.
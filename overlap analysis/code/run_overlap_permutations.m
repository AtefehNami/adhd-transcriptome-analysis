% Transcriptome paper: case-control gene-overlap analyses.
% Simple permutations: five GWAS disorders and combined ASD rare variants.
% Length and detectability matching: ADHD GWAS only.

which_contrast = {'AN_002vsHDFn'};
thr_logFC = 2;
thr_FDR = 0.05;
num_perm = 100000;
nCandidates = 100;

% Record the initial random-number state for any future execution.
% This does not establish the seed used for the manuscript.
rng_state_before = rng;
matlab_version = version;

% Simple overlap for ADHD, ASD, BIP, MDD and SCZ.
gwas_pvals_simple = DEGanalyses_GWASoverlap( ...
    which_contrast, 'none', thr_logFC, thr_FDR, ...
    num_perm, nCandidates);

% Length-and-detectability-matched overlap for ADHD only.
gwas_pvals_length_det = DEGanalyses_GWASoverlap( ...
    which_contrast, 'lengthANDdet', thr_logFC, thr_FDR, ...
    num_perm, nCandidates);

% Simple overlap for the combined ASD rare-variant gene list.
[p_fdr_fc_simple, p_fdr_simple] = DEGanalysis_ASDrare( ...
    'Combined', 'none', num_perm, nCandidates);

% Save future results under output/, not in the repository root.
save(fullfile('output', 'permutation_results.mat'), ...
    'gwas_pvals_simple', 'gwas_pvals_length_det', ...
    'p_fdr_fc_simple', 'p_fdr_simple', ...
    'which_contrast', 'thr_logFC', 'thr_FDR', ...
    'num_perm', 'nCandidates', ...
    'rng_state_before', 'matlab_version');
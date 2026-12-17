function [p_fdr_fc, p_fdr] = DEGanalysis_ASDrare(which_ASD, perm_match, num_perm, nCandidates)

% Case-control overlap with ASD rare-variant risk genes.
% This release permits simple permutations only.

if nargin < 1 || isempty(which_ASD)
    which_ASD = 'Combined';
end

if nargin < 2 || isempty(perm_match)
    perm_match = 'none';
end

if nargin < 3 || isempty(num_perm)
    num_perm = 100000;
end

if nargin < 4 || isempty(nCandidates)
    nCandidates = 100;
end

if ~strcmp(perm_match, 'none')
    error(['ASD rare-variant overlap is restricted to simple ', ...
           'permutations in this release. Use perm_match = ''none''.']);
end

thr_logFC = 2;
thr_FDR = 0.05;


which_contrast = 'AN_002vsHDFn'; 
DEGdata = import_DEGfile(sprintf('%s.csv', which_contrast));
DEGlength = import_length_file('gene_length_detectability.csv');
DEGlength.Properties.VariableNames{'gene_id'} = 'ensembl_gene_id';

% add length data to the original table
DEGdata = outerjoin(DEGdata, DEGlength, ...
    'Keys', 'ensembl_gene_id', ...
    'MergeKeys', true, ...
    'Type', 'left', ...
    'RightVariables', DEGlength.Properties.VariableNames(3:7));

DEGdata_sig15 = DEGdata(DEGdata.FDR<thr_FDR & abs(DEGdata.AN_002)>1.5,1:7);
writetable(DEGdata_sig15, sprintf('output/%s_DEGgenes_FC1_5', which_contrast), 'Delimiter', '\t')
DEGdata_sig2 = DEGdata(DEGdata.FDR<thr_FDR & abs(DEGdata.AN_002)>2,1:7);
writetable(DEGdata_sig2, sprintf('output/%s_DEGgenes_FC2', which_contrast), 'Delimiter', '\t')

% make a value: fold change sign * -log10(P) value;
DEGdata.zp = sign(DEGdata.AN_002).*-log10(DEGdata.FDR);
DEGdata.logP = -log10(DEGdata.FDR);

%% Analysis 1:Evaluating the overlap of DEGs with rare variant hits for ASD

switch which_ASD
    case 'Fu'
        ASDhits = import_ASD_Fu('ASD_rare_variant_gene_list.xlsx');
        [~, ind_hits] = intersect(DEGdata.gene_name, ASDhits.gene(ASDhits.FDR_TADA_ASD<0.05));
        
    case 'Kyle'
        ASDhits = import_ASD_Kyle('ASD_rare_variant_gene_list.xlsx');
        [~, ind_hits] = intersect(DEGdata.gene_name, ASDhits.gene(ASDhits.qval_dnccPTV<0.05));
        
    case 'Combined'
        ASDhits = import_ASD_combined('ASD_rare_variant_gene_list.xlsx');
        [~, ind_hits] = intersect(DEGdata.gene_name, ASDhits.CombinedGeneList);

end


data_hits = DEGdata(ind_hits,1:7);
numHits = length(ind_hits); 

% the list of genes mentioned as hits with FDR<0.05 and abs FC >2
data_hits_fc_fdr = data_hits(data_hits.FDR<thr_FDR & abs(data_hits.AN_002)>thr_logFC,:);
data_hits_fdr = data_hits(data_hits.FDR<thr_FDR,:);
       
% save output
writetable(data_hits_fdr, sprintf('output/%s_%s_ASDoverlap_%d_fdr.txt', which_contrast, which_ASD, thr_FDR), 'Delimiter', '\t', 'WriteRowNames',true)
writetable(data_hits_fc_fdr, sprintf('output/%s_%s_ASDoverlap_%d_fc_%d_fdr.txt', which_contrast, which_ASD, thr_logFC,thr_FDR), 'Delimiter', '\t', 'WriteRowNames',true)


num_fdr_fc = zeros(num_perm,1); 
num_fdr = zeros(num_perm,1); 


% ============================================================
% Pre-compute length-matched candidate pool
% ============================================================

if ~strcmp(perm_match, 'none')
    candidatePool = precompute_candidate_pool(DEGdata, ind_hits, perm_match, nCandidates);
end

for i=1:num_perm

        switch perm_match
            case 'none'

                % ============================================================
                % Sample from the total gene list
                % ============================================================

                rand_inds = randsample(size(DEGdata,1), length(ind_hits)); 
                rand_hits = DEGdata(rand_inds,1:7);

            case {'length', 'lengthANDdet'}

                % ============================================================
                % Sample one gene from each GWAS gene's candidate pool
                % ============================================================

                used = false(height(DEGdata), 1);
                rand_inds = zeros(numHits, 1);

                for gl = 1:numHits

                    % Remove genes already selected in this permutation
                    candidates = candidatePool(gl,:);
                    candidates = candidates(~used(candidates));

                    % Randomly select one
                    rand_inds(gl) = candidates(randi(numel(candidates)));

                    % Mark as used
                    used(rand_inds(gl)) = true;

                end

                rand_hits = DEGdata(rand_inds, 1:7);

        end
    
    % count, how many fit <thr_FDR >thr_logFC
    rand_hits_fdr_fc = rand_hits(rand_hits.FDR<thr_FDR & abs(rand_hits.AN_002)>thr_logFC,:);
    rand_hits_fdr = rand_hits(rand_hits.FDR<thr_FDR,:);
    
    % save the number
    num_fdr_fc(i) = size(rand_hits_fdr_fc,1); 
    num_fdr(i) = size(rand_hits_fdr,1);

end

% count how many times this number is higher than in real data
p_fdr_fc = sum(num_fdr_fc>size(data_hits_fc_fdr,1))/num_perm; 
p_fdr = sum(num_fdr>size(data_hits_fdr,1))/num_perm; 

fprintf('How likely it is to find more matches FC and FDR? p=%d\n', p_fdr_fc);
fprintf('How likely it is to find more matches FDR? p=%d\n', p_fdr);

% only for FDR run a hypergeometric test for comparison; 

nr_allGenes = size(DEGdata,1); % total number of genes 23 045
nr_sigDEGs = length(find(DEGdata.FDR<thr_FDR)); % number of significant DEGs
nr_hits = length(ind_hits); % number of targets among the total number of genes
nr_matches = length(find(data_hits.FDR<thr_FDR)); % number of matches - significant DEGs that are drug targets;
p_hits = 1-sum(hygepdf(0:nr_matches,nr_allGenes,nr_sigDEGs,nr_hits));

fprintf('How likely it is to find more matches based on simple hypergeometric test? p=%d\n', p_hits);

end
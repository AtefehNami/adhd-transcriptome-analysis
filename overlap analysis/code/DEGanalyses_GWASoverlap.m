function gwas_pvals = DEGanalyses_GWASoverlap(which_contrast, perm_match, thr_logFC, thr_FDR, num_perm, nCandidates)

% Case-control comparison supplied with this release:
% AN_002 versus HDFn.

if nargin < 1 || isempty(which_contrast)
    which_contrast = {'AN_002vsHDFn'};
end

% The loop below uses cell-array indexing.
which_contrast = cellstr(string(which_contrast));

if nargin < 2 || isempty(perm_match)
    perm_match = 'none';
end

if nargin < 3 || isempty(thr_logFC)
    thr_logFC = 2;
end

if nargin < 4 || isempty(thr_FDR)
    thr_FDR = 0.05;
end

if nargin < 5 || isempty(num_perm)
    num_perm = 100000;
end

if nargin < 6 || isempty(nCandidates)
    nCandidates = 100;
end

perm_match = validatestring(perm_match, ...
    {'none', 'length', 'lengthANDdet'});


DEGlength = import_length_file('gene_length_detectability.csv');
DEGlength.Properties.VariableNames{'gene_id'} = 'ensembl_gene_id';


for i=1:length(which_contrast)

    DEGdata = import_DEGfile(sprintf('%s.csv', which_contrast{i}));
    DEGdata.zp = sign(DEGdata.AN_002).*-log10(DEGdata.FDR);
    DEGdata.logP = -log10(DEGdata.FDR);

    % add length data to the original table
    DEGdata = outerjoin(DEGdata, DEGlength, ...
        'Keys', 'ensembl_gene_id', ...
        'MergeKeys', true, ...
        'Type', 'left', ...
        'RightVariables', DEGlength.Properties.VariableNames(3:7));

    %% Analysis 3: save scores for enrichment analysis with entrez IDs
    BIOMARTgeneIDs = import_BIOMARTfile('BIOMART_geneIDs.txt');
    [~,ind_BIOMART,ind_DEGdataID] = intersect(BIOMARTgeneIDs.ensembl_gene_id, DEGdata.ensembl_gene_id, 'stable');
    DEGdata.entrezID(ind_DEGdataID) = BIOMARTgeneIDs.entrezgene_id(ind_BIOMART);

    enrichment_logP = table;
    enrichment_zp_pos = table;
    enrichment_zp_neg = table;

    keep = ~isnan(DEGdata.entrezID)&DEGdata.entrezID~=0; % remove missing values

    % save logP values
    enrichment_logP.gene = DEGdata.entrezID(keep);
    enrichment_logP.score = DEGdata.logP(keep);
    writetable(enrichment_logP, sprintf('output/enrichment_%s_logP', which_contrast{i}), 'Delimiter', '\t')

    % save sign*logP values
    enrichment_zp_pos.gene = DEGdata.entrezID(keep);
    enrichment_zp_pos.score = DEGdata.zp(keep);
    writetable(enrichment_zp_pos, sprintf('output/enrichment_%s_zp_pos', which_contrast{i}), 'Delimiter', '\t')

    % save sign*logP values - negative
    enrichment_zp_neg.gene = DEGdata.entrezID(keep);
    enrichment_zp_neg.score = -DEGdata.zp(keep);
    writetable(enrichment_zp_neg, sprintf('output/enrichment_%s_zp_neg', which_contrast{i}), 'Delimiter', '\t')


    if strcmp(perm_match, 'none')
    disorders = {'ADHD3'; 'ASD'; 'BIP3'; 'MDD4'; 'SCZ3'};
else
    % Any matched GWAS analysis is restricted to ADHD.
    disorders = {'ADHD3'};
end
    gwas_pvals = table('RowNames', disorders);


    for j=1:length(disorders)

        MAGMA_data = import_MAGMAfile(sprintf('pgc%s_MAGMAdefault_genes_entrezID.txt', disorders{j}));
        fprintf('%s: BONF number: %d\n', disorders{j}, size(MAGMA_data,1));

        % evaluate overlap with disorder GWAS genes same as for drugs;
        ind_sig_genes = MAGMA_data.P<(0.05/size(MAGMA_data,1));
        sig_genes = MAGMA_data(ind_sig_genes,:);
        writetable(sig_genes, sprintf('output/MAGMAgwas_genes_%s.txt', disorders{j}), 'Delimiter', '\t')

        [~, ind_DEGgwas] = intersect(DEGdata.ensembl_gene_id, sig_genes.GENE);
        DEGgwas = DEGdata(ind_DEGgwas,1:7);
        nGWAS = size(DEGgwas,1); % number of genes to select
        fprintf('%s: number of significant GWAS genes: %d\n', disorders{j}, nGWAS);

        % number of DEG fdr<0.05 is
        data_deg_fc_fdr = DEGdata(DEGdata.FDR<thr_FDR & abs(DEGdata.AN_002)>thr_logFC,:);
        data_deg_fdr = DEGdata(DEGdata.FDR<thr_FDR,:);
        fprintf('%s: number DEGs that meet FDR<0.05 and fc>2: %d\n', disorders{j}, size(data_deg_fc_fdr,1));
        fprintf('%s: number DEGs that meet FDR<0.05: %d\n', disorders{j}, size(data_deg_fdr,1));

        % the list of genes mentioned as GWAS hits with FDR<0.05 and abs FC >2
        data_gwas_fc_fdr = DEGgwas(DEGgwas.FDR<thr_FDR & abs(DEGgwas.AN_002)>thr_logFC,:);
        data_gwas_fdr = DEGgwas(DEGgwas.FDR<thr_FDR,:);

        fprintf('%s: number of significant GWAS genes that meet FDR<0.05 and fc>2: %d\n', disorders{j}, size(data_gwas_fc_fdr,1));
        fprintf('%s: number of significant GWAS genes that meet FDR<0.05: %d\n', disorders{j}, size(data_gwas_fdr,1));

        % save output
        writetable(data_gwas_fc_fdr, sprintf('output/%s_MAGMAgwas_overlap_%d_fc_%d_fdr_%s.txt',which_contrast{i}, thr_logFC, thr_FDR, disorders{j}), 'Delimiter', '\t')
        writetable(data_gwas_fdr, sprintf('output/%s_MAGMAgwas_overlap_%d_fdr_%s.txt',which_contrast{i}, thr_FDR, disorders{j}), 'Delimiter', '\t')


        % get p-value using permutation testing
        gwas_num_fdr_fc = zeros(num_perm,1);
        gwas_num_fdr = zeros(num_perm,1);
        % get p-value using permutation
        % from the total list of genes, select the number of GWAS-implicated genes and count, how many fit <thr_FDR >thr_logFC
        % count how many times this number is higher than in real data
        % add options for length and length+detectability matched permutation

        % ============================================================
        % Pre-compute length-matched candidate pool
        % ============================================================

        if ~strcmp(perm_match, 'none')
            candidatePool = precompute_candidate_pool(DEGdata, ind_DEGgwas, perm_match, nCandidates);
        end
        % ============================================================
        % Run permutations using pre-computed candidate pools for matched versions
        % ============================================================

        for k=1:num_perm

            switch perm_match
                case 'none'
                    % from the total list of genes, select the number of gwas genes
                    rand_inds = randsample(size(DEGdata,1), length(ind_DEGgwas));
                    rand_gwas = DEGdata(rand_inds,1:7);

                case {'length', 'lengthANDdet'}

                    % ============================================================
                    % Sample one gene from each GWAS gene's candidate pool
                    % ============================================================

                    used = false(height(DEGdata), 1);
                    rand_inds = zeros(nGWAS, 1);

                    for gl = 1:nGWAS

                        % Remove genes already selected in this permutation
                        candidates = candidatePool(gl,:);
                        candidates = candidates(~used(candidates));

                        % Randomly select one
                        rand_inds(gl) = candidates(randi(numel(candidates)));

                        % Mark as used
                        used(rand_inds(gl)) = true;
                    end

                    rand_gwas = DEGdata(rand_inds, 1:7);

            end


            % count, how many fit <thr_FDR >thr_logFC
            rand_gwas_fdr_fc = rand_gwas(rand_gwas.FDR<thr_FDR & abs(rand_gwas.AN_002)>thr_logFC,:);
            rand_gwas_fdr = rand_gwas(rand_gwas.FDR<thr_FDR,:);

            % save the number
            gwas_num_fdr_fc(k) = size(rand_gwas_fdr_fc,1);
            gwas_num_fdr(k) = size(rand_gwas_fdr,1);
            fprintf('%s: perm %d\n', disorders{j}, k);

        end


        % count how many times this number is higher than in real data
        gwas_p_fdr_fc = sum(gwas_num_fdr_fc>size(data_gwas_fc_fdr,1))/num_perm;
        gwas_p_fdr = sum(gwas_num_fdr>size(data_gwas_fdr,1))/num_perm;

        fprintf('%s: how likely it is to find more matches FC and FDR? p=%d\n', disorders{j}, gwas_p_fdr_fc);
        fprintf('%s: how likely it is to find more matches FDR? p=%d\n', disorders{j}, gwas_p_fdr);


        % save values
        gwas_pvals.p_fdr_fc(j) = gwas_p_fdr_fc;
        gwas_pvals.p_fdr(j) = gwas_p_fdr;

    end

    writetable(gwas_pvals, sprintf('output/%s_match_%s_MAGMAgwas_overlap_pvals_%d_fc_%d_fdr.txt', which_contrast{i}, perm_match, thr_logFC, thr_FDR), 'Delimiter', '\t', 'WriteRowNames', true)

end
end


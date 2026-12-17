function candidatePool = precompute_candidate_pool(DEGdata, ind_DEGgwas, perm_match, nCandidates)  

if nargin<3

    perm_match = 'length';
    nCandidates = 100;

end

% ============================================================
% Pre-compute length-matched candidate pool
% ============================================================


% pre-compute candidate gene pool in both length and length +
% detectability matching before the permutation loop to save time

        switch perm_match

            case 'length'

                % ============================================================
                % Pre-compute length-matched candidate pool
                % ============================================================

                gene_length = DEGdata.log10_exonic_union_length;
                gwas_length = gene_length(ind_DEGgwas);
                nGWAS = length(gwas_length);

                % N closest genes for each GWAS gene
                candidatePool = zeros(nGWAS, nCandidates);

                for gl = 1:nGWAS

                    dist = abs(gene_length - gwas_length(gl));
                    [~, order] = mink(dist, nCandidates);
                    candidatePool(gl,:) = order;

                end

            case 'lengthANDdet'

                % ============================================================
                % Pre-compute length + detectability matched candidate pool
                % ============================================================

                gene_length   = DEGdata.log10_exonic_union_length;
                detectability = DEGdata.detectability_score;

                % ------------------------------------------------------------
                % Create detectability bins - bin detectability = 1 into a
                % separate bin and the rest into 5 ~equal sized ones; ~80%
                % of genes have detectability of 1.
                % ------------------------------------------------------------

                detectBin = zeros(height(DEGdata), 1);

                % Genes with detectability < 1
                idx_lt1 = detectability < 1;

                % Five approximately equal-sized quantile bins
                q = quantile(detectability(idx_lt1), 0:0.2:1);

                % Remove duplicate boundaries if there are tied values
                q = unique(q);

                % Assign <1 genes to bins 1-5
                [~, ~, bin] = histcounts(detectability(idx_lt1), q);

                detectBin(idx_lt1) = bin;

                % Detectability = 1 gets its own bin
                detectBin(detectability == 1) = max(detectBin) + 1;

                % ------------------------------------------------------------
                % GWAS gene matching variables
                % ------------------------------------------------------------

                gwas_length = gene_length(ind_DEGgwas);
                gwas_bin    = detectBin(ind_DEGgwas);
                nGWAS = length(gwas_length);

                % ------------------------------------------------------------
                % Pre-compute candidate pool
                % ------------------------------------------------------------

                candidatePool = zeros(nGWAS, nCandidates);

                for gl = 1:nGWAS

                    % Genes in same detectability bin
                    eligible = detectBin == gwas_bin(gl);

                    % Check that enough candidates exist
                    nAvailable = sum(eligible);

                    if nAvailable < nCandidates
                        error(['GWAS gene %d has only %d eligible genes in its ', ...
                            'detectability bin; need at least %d.'], ...
                            ind_DEGgwas(gl), nAvailable, nCandidates);
                    end

                    % Length distance
                    dist = abs(gene_length - gwas_length(gl));

                    % Exclude genes outside detectability bin
                    dist(~eligible) = Inf;

                    % 100 closest
                    [~, order] = mink(dist, nCandidates);

                    candidatePool(gl,:) = order;
                end

        end
end

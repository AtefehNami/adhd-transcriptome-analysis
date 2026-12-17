# Figure 5E. The distributed TPM table contains the complete Degust-tested
# universe for the nine libraries. Keep each Ensembl locus as a separate row.
library(data.table)
dirs <- c("reference", "metadata", "results", "figures")
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
meta <- fread("config/sample_metadata.csv")
stopifnot(nrow(meta) == 9L, !anyDuplicated(meta$Sample),
          sum(meta$Group == "Control") == 3L, sum(meta$Group == "ADHD") == 6L)

# Shan et al. (2024), Table S2, https://doi.org/10.1016/j.crmeth.2024.100858
# Rows 2-118 are MS-117. CNR1 is a separate loading control in row 121.
# Derive direction from the sign alone. No coefficient weights enter singscore.
ref_file <- "reference/Shan_2024_Table_S2.xlsx"
ref_url <- "https://pmc-oa-opendata.s3.amazonaws.com/PMC11440061.1/mmc3.xlsx"
if (!file.exists(ref_file)) {
  tmp <- tempfile(fileext = ".xlsx")
  download.file(ref_url, tmp, mode = "wb")
  stopifnot(unname(tools::md5sum(tmp)) == "be431910579c19e0e4668c56cc3bf4e0")
  stopifnot(file.copy(tmp, ref_file))
}
stopifnot(unname(tools::md5sum(ref_file)) == "be431910579c19e0e4668c56cc3bf4e0")
ref <- as.data.table(readxl::read_excel(ref_file, sheet = "Sheet1", range = "A1:D118"))
stopifnot(names(ref)[1] == "Ensembl ID", names(ref)[4] == "Corrective Coefficient")
setnames(ref, c("gene_id", "published_symbol", "function_note", "coefficient"))
stopifnot(!anyNA(ref), all(ref$coefficient != 0), !anyDuplicated(ref$gene_id),
          !anyDuplicated(ref$published_symbol))
sig <- ref[, .(gene_id, published_symbol, direction = ifelse(coefficient > 0, "up", "down"))]
stopifnot(sum(sig$direction == "up") == 82L, sum(sig$direction == "down") == 35L)
for (dir_label in c("up", "down")) {
  fwrite(sig[direction == dir_label], sprintf("reference/MS117_maturation_%s.csv", dir_label))
}
samples <- meta$Sample
input_file <- "input/Figure5E_TPM.tsv"
# Optional reconstruction from the original local study files. Only the tested
# gene IDs are read from the whole-transcriptome Degust export. Original TPM
# values are preserved, and the row order contains no differential ranking.
if (!file.exists(input_file)) {
  tpm <- fread("input/salmon.merged.gene_tpm.tsv", select = c("gene_id", "gene_name", samples))
  tested <- fread("input/degust.csv", select = "gene_id")$gene_id
  stopifnot(length(tested) == 23045L, !anyNA(tested), !anyDuplicated(tested),
            !anyDuplicated(tpm$gene_id), all(tested %in% tpm$gene_id))
  selected <- tpm[gene_id %in% tested]
  setorder(selected, gene_id)
  fwrite(selected, input_file, sep = "\t")
}
expr <- fread(input_file)
stopifnot(identical(names(expr), c("gene_id", "gene_name", samples)),
          nrow(expr) == 23045L, !anyNA(expr$gene_id), all(nzchar(expr$gene_id)),
          !anyDuplicated(expr$gene_id))
counts_by_symbol <- expr[, .N, by = gene_name]
gene_map <- expr[, .(gene_id, salmon_symbol = gene_name)]
gene_map[, tested_ids_with_symbol := counts_by_symbol$N[match(salmon_symbol, counts_by_symbol$gene_name)]]
fwrite(gene_map, "metadata/tested_gene_matching.csv")

# Distinct loci sharing a symbol remain separate rows in the rank universe.
mat <- as.matrix(expr[, ..samples])
stopifnot(is.numeric(mat), all(is.finite(mat)), all(mat >= 0))
rownames(mat) <- expr$gene_id
coverage <- merge(sig, gene_map, by = "gene_id", all.x = TRUE, sort = FALSE)
coverage[, represented := gene_id %in% expr$gene_id]
coverage[, symbol_agrees := published_symbol == salmon_symbol]
fwrite(coverage, "results/signature_coverage.csv")
fwrite(coverage[represented == FALSE], "results/missing_signature_genes.csv")
if (!all(coverage$represented)) stop("Incomplete reference coverage. See the coverage table.")
fwrite(expr[, c("gene_id", samples), with = FALSE], "results/scoring_expression_TPM.tsv", sep = "\t")
inputs <- c(input_file, "config/sample_metadata.csv", ref_file)
fwrite(data.table(file = inputs, md5 = unname(tools::md5sum(inputs))),
       "metadata/input_checksums.csv")
message(sprintf("Tested rows %d | up %d | down %d | libraries %d",
                nrow(expr), sum(sig$direction == "up"),
                sum(sig$direction == "down"), length(samples)))

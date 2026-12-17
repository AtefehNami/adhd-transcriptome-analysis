library(data.table)
meta <- fread("config/sample_metadata.csv")
expr <- fread("results/scoring_expression_TPM.tsv")
mat <- as.matrix(expr[, meta$Sample, with = FALSE])
rownames(mat) <- expr$gene_id
up <- fread("reference/MS117_maturation_up.csv")$gene_id
down <- fread("reference/MS117_maturation_down.csv")$gene_id
stopifnot(all(c(up, down) %in% rownames(mat)))
ranks <- singscore::rankGenes(mat, tiesMethod = "min", stableGenes = NULL)
score <- singscore::simpleScore(ranks, upSet = up, downSet = down, subSamples = NULL,
                                centerScore = TRUE, dispersionFun = stats::mad, knownDirection = TRUE)
stopifnot(identical(rownames(score), meta$Sample),
          isTRUE(all.equal(score$TotalScore, score$UpScore + score$DownScore)))
out <- meta[, .(Sample, Group)]
out[, `:=`(Maturation_up_component = score$UpScore, Maturation_down_component = score$DownScore,
         Total_singscore = score$TotalScore)]
fwrite(out, "results/maturation_scores.csv")
summ <- out[, .(N = .N, Mean = mean(Total_singscore), SD = sd(Total_singscore)), by = Group]
fwrite(summ, "results/group_summary.csv")
# Descriptive checks of the clone pattern and the contribution of each
# directional component to the difference in mean scores (Figure 5E).
by_clone <- merge(out, meta[, .(Sample, Clone)], by = "Sample")
print(by_clone[, .(Mean_up = mean(Maturation_up_component),
                   Mean_down = mean(Maturation_down_component),
                   Mean_total = mean(Total_singscore)), by = Clone])
print(out[, .(Mean_up = mean(Maturation_up_component),
              Mean_down = mean(Maturation_down_component)), by = Group])
adhd <- out[Group == "ADHD", Total_singscore]
control <- out[Group == "Control", Total_singscore]
test <- t.test(adhd, control, paired = FALSE, var.equal = FALSE, alternative = "two.sided",
               conf.level = 0.95)
fwrite(data.table(Contrast = "ADHD minus HDFn", Difference = mean(adhd) - mean(control),
                  CI_lower = test$conf.int[1], CI_upper = test$conf.int[2],
                  t = unname(test$statistic), df = unname(test$parameter), P = test$p.value),
       "results/welch_comparison.csv")
# GraphPad Prism Column table. Rows across columns do not signify pairing.
fwrite(data.table(Control = c(control, rep(NA_real_, length(adhd) - length(control))),
                  ADHD = adhd), "results/Prism_scores.csv")
print(summ)
print(test)

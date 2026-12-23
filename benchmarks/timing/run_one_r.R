# Time one complete altiro analysis in R (called by time_altiro.py).
# Usage: Rscript run_one_r.R <counts.tsv.gz> <samples.tsv> <out.json>
# Runs altiro() (DESeq2 contrasts and classification with the default rules) and then the
# classification alone, and writes both wall times and the number of genes tested.
a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(altiro))
counts <- as.matrix(read.delim(a[1], row.names = 1, check.names = FALSE))
samples <- read.delim(a[2], row.names = 1)
if ("line" %in% names(samples)) {
  g <- unique(samples$line); tr <- unique(samples$treatment)
  ab <- if ("PL12" %in% g) c("PL12", "IL22") else c("CisS", "CisR")
  cs <- if ("Salt" %in% tr) c("Control", "Salt") else c("Vehicle", "Brequinar")
  p <- list(group_col = "line", condition_col = "treatment", group_a = ab[1], group_b = ab[2], control = cs[1], stress = cs[2])
} else {
  p <- list(group_col = "group", condition_col = "condition", group_a = "A", group_b = "B", control = "control", stress = "stress")
}
t0 <- proc.time()[["elapsed"]]
res <- suppressWarnings(suppressMessages(do.call(altiro, c(list(counts, samples), p))))
t1 <- proc.time()[["elapsed"]]
invisible(classify_responses(res$contrasts))
t2 <- proc.time()[["elapsed"]]
writeLines(sprintf('{"seconds_workflow": %.3f, "seconds_classification": %.3f, "features_tested": %d}',
                   t1 - t0, t2 - t1, nrow(res$classification)), a[3])

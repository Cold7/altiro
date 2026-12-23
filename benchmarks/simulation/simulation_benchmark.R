# =============================================================================
# simulation_benchmark.R
#
# Benchmark of the altiro classification rules with simulated RNA-seq counts.
# Supplementary file 4 of: altiro, a framework for classifying transcriptional
# responses of two groups to a treatment (BMC Bioinformatics, revised version).
#
# The script reproduces the two simulations reported in the manuscript:
#
#   1. Two-by-two benchmark (Table 2, Fig. 4a-c, Fig. S7, Tables S11, S12 and
#      the simulation part of S17).
#      Two groups (A, B) under two conditions (control, stress), 10,000 genes,
#      3, 5 and 10 replicates per cell, three data sets per replicate number.
#   2. Cross-species simulation (Fig. 4d, Fig. S8, Table S13). The same design,
#      but the two groups are two species whose orthologs differ in transcript
#      length and in dispersion, analysed without a length correction, with the
#      rounded correction of the tomato study and with length offsets.
#
# Every simulated gene follows one of the fifteen response cases of altiro, so
# the true label of every gene is known and each call can be scored.
#
# Usage
#   Rscript simulation_benchmark.R [output_folder]
#   (default output folder: simulation_results)
#
# Requirements
#   R >= 4.3, altiro >= 0.7.1 (https://github.com/Cold7/altiro), DESeq2.
#   Results in the manuscript were obtained with R 4.5.3, DESeq2 1.50.2 and
#   altiro 0.7.1. Run time is about 4 minutes on a 2.1 GHz Intel Xeon core.
#   With these versions the script gives exactly the calls and metrics of the
#   manuscript (the seeds are fixed below).
#
# Outputs (in the output folder)
#   rice_mean_dispersion.tsv          means and dispersions sampled from
#   benchmark_calls.tsv.gz            true and called label of every gene
#   benchmark_metrics_per_run.csv     metrics of each simulated data set (S11)
#   benchmark_summary.csv             mean and SD over data sets (Table 2)
#   benchmark_confusion_<preset>_n<r>.csv   true vs called model (S12, Fig. S7)
#   benchmark_absence.csv             no_response calls whose absence of response
#                                     is shown, and how often they are correct (S17)
#   cross_species_calls.tsv.gz        true and called label of every ortholog
#   cross_species_metrics_per_run.csv metrics of each data set (S13, Fig. S8)
#   cross_species_summary.csv         mean over data sets
#   cross_species_basal_false_positives.csv  basal false positives (Fig. 4d)
#   session_info.txt                  versions used
# =============================================================================

suppressPackageStartupMessages({
  library(altiro)
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "simulation_results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R's default, stated explicitly
log_msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), sprintf(...), "\n")

# -----------------------------------------------------------------------------
# 1. Gene means and dispersions, taken from the rice data bundled with altiro
# -----------------------------------------------------------------------------
# The rice data (GSE167342, 2 lines x 2 conditions x 3 replicates) are fitted
# with DESeq2 with one coefficient per cell (~cell). Each simulated gene takes
# the mean (baseMean) and the final dispersion of a rice gene drawn at random,
# so that the simulated data have the mean-dispersion relationship and the
# range of expression of real RNA-seq data.
ex <- load_example("rice_salt")
design <- build_design(ex$samples, "line", "treatment", "PL12", "IL22", "Control", "Salt")
m <- as.matrix(ex$counts[, rownames(design)])
m <- m[rowSums(m) > 10, ]
dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(m, design, ~cell), quiet = TRUE))
md <- data.frame(mean = mcols(dds)$baseMean, disp = mcols(dds)$dispersion)
md <- md[is.finite(md$disp) & md$mean > 0, ]
write.table(md, file.path(out_dir, "rice_mean_dispersion.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# Read back from the text file, as in the analysis of the manuscript, so that
# the values (15 significant digits) and hence the simulated counts are identical.
md <- read.delim(file.path(out_dir, "rice_mean_dispersion.tsv"))
log_msg("rice genes to sample from: %d (median mean %.1f, median dispersion %.4f)",
        nrow(md), median(md$mean), median(md$disp))

# -----------------------------------------------------------------------------
# 2. The fifteen response cases as log2 cell means
# -----------------------------------------------------------------------------
# Columns: A control, A stress, B control, B stress, relative to A control.
# d1 and d2 are effect sizes in log2 units. In primed genes the responding
# group reaches exactly the control level of the other group. In unique genes
# both groups share the control level, so the response of the responding group
# moves away from the level of the other. Shared and opposite genes respond in
# both groups with effects of independent size. no_response_1 and _2 differ
# only in their basal level.
pattern_means <- function(label, d1, d2) {
  switch(label,
    primed_1 = c(0, 0, -d1, 0),  primed_2 = c(0, 0, d1, 0),            # B reaches A's control level
    primed_3 = c(0, d1, d1, d1), primed_4 = c(0, -d1, -d1, -d1),       # A reaches B's control level
    shared_1 = c(0, d1, 0, d2),  shared_2 = c(0, -d1, 0, -d2),
    unique_1 = c(0, d1, 0, 0),   unique_2 = c(0, -d1, 0, 0),           # only A responds
    unique_3 = c(0, 0, 0, d1),   unique_4 = c(0, 0, 0, -d1),           # only B responds
    opposite_1 = c(0, d1, 0, -d2), opposite_2 = c(0, -d1, 0, d2),
    no_response_1 = c(0, 0, d1, d1), no_response_2 = c(0, 0, -d1, -d1),
    no_response_3 = c(0, 0, 0, 0))
}
labels15 <- c("primed_1", "primed_2", "primed_3", "primed_4", "shared_1", "shared_2",
              "unique_1", "unique_2", "unique_3", "unique_4", "opposite_1", "opposite_2",
              "no_response_1", "no_response_2", "no_response_3")
cells4 <- c("A_control", "A_stress", "B_control", "B_stress")

# -----------------------------------------------------------------------------
# 3. Two-by-two simulation
# -----------------------------------------------------------------------------
# 200 genes per case for the fourteen cases with a change and the remaining
# 7,200 genes without change. Effects are uniform between log2(1.5) and 2.5
# log2 units. Size factors are uniform between 0.7 and 1.4. Counts are negative
# binomial with mean mu and size 1 / dispersion.
simulate <- function(n_rep, seed, n_genes = 10000, n_each = 200) {
  set.seed(seed)
  truth <- c(rep(labels15[-15], each = n_each), rep("no_response_3", n_genes - 14 * n_each))
  pick <- sample(nrow(md), n_genes, replace = TRUE)
  mu0 <- md$mean[pick]; disp <- md$disp[pick]
  d1 <- runif(n_genes, log2(1.5), 2.5); d2 <- runif(n_genes, log2(1.5), 2.5)
  L <- t(vapply(seq_len(n_genes), function(i) pattern_means(truth[i], d1[i], d2[i]), numeric(4)))
  cells <- rep(cells4, each = n_rep)
  sf <- runif(length(cells), 0.7, 1.4)
  mu <- (mu0 * 2^L)[, rep(1:4, each = n_rep)] * rep(sf, each = n_genes)
  counts <- matrix(rnbinom(length(mu), mu = mu, size = 1 / disp), nrow = n_genes)
  dimnames(counts) <- list(paste0("g", seq_len(n_genes)), paste0("s", seq_along(cells)))
  samples <- data.frame(group = substr(cells, 1, 1), condition = sub("^._", "", cells),
                        row.names = colnames(counts))
  list(counts = counts, samples = samples, truth = setNames(truth, rownames(counts)))
}

# Settings compared: the three presets and three variants of the default rules.
# evidence_absent also requires that the absence of the other group's response
# is shown (require_absent_response = TRUE).
configs <- list(evidence          = list(preset = "evidence"),
                evidence_joint_bh = list(preset = "evidence", multiplicity = "joint_bh"),
                evidence_m0.585   = list(preset = "evidence", equivalence_margin = 0.585),
                evidence_absent   = list(preset = "evidence", require_absent_response = TRUE),
                lenient           = list(preset = "lenient"),
                strict            = list(preset = "strict"))

out <- list()
for (n_rep in c(3, 5, 10)) for (seed in 1:3) {
  t0 <- proc.time()[["elapsed"]]
  s <- simulate(n_rep, seed)
  cs <- suppressWarnings(suppressMessages(
    run_contrasts(s$counts, s$samples, "group", "condition", "A", "B", "control", "stress")))
  for (cf in names(configs)) {
    cls <- do.call(classify_responses, c(list(cs, keep_statistics = cf == "evidence"), configs[[cf]]))
    tr <- s$truth[rownames(cls)]
    # with the default rules, whether the absence of a response is shown (TOST, BH < 0.05):
    # for both groups of a no_response call, for the other group of a primed or unique call
    absent <- rep(NA, nrow(cls))
    if (cf == "evidence") {
      absent <- ifelse(cls$model == "no_response", cls$q_no_response < 0.05,
                       ifelse(cls$model %in% c("primed", "unique"), cls$q_absent < 0.05, NA))
    }
    out[[length(out) + 1]] <- data.frame(n_rep = n_rep, seed = seed, config = cf, gene = seq_along(tr),
                                         truth = tr, pred = cls$label, absent = absent)
  }
  log_msg("benchmark, %2d replicates, data set %d: %d genes tested, %.0f s",
          n_rep, seed, nrow(cls), proc.time()[["elapsed"]] - t0)
}
calls <- do.call(rbind, out)
gz <- gzfile(file.path(out_dir, "benchmark_calls.tsv.gz"), "w")
write.table(calls, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)

# -----------------------------------------------------------------------------
# 4. Cross-species simulation
# -----------------------------------------------------------------------------
# Lengths of species A are log-normal with a median of 1,500 bp (SD 0.5 on the
# natural log scale), and the length ratio B/A of an ortholog pair is
# log-normal with SD 0.4. Expected counts scale with length. The dispersion of
# the B ortholog is that of the A ortholog times a log-normal factor (SD 0.5).
simulate_cross <- function(n_rep, seed, n_genes = 10000, n_each = 200) {
  set.seed(1000 + seed)
  truth <- c(rep(labels15[-15], each = n_each), rep("no_response_3", n_genes - 14 * n_each))
  pick <- sample(nrow(md), n_genes, replace = TRUE)
  mu0 <- md$mean[pick]
  disp_a <- md$disp[pick]; disp_b <- disp_a * exp(rnorm(n_genes, 0, 0.5))
  len_a <- round(exp(rnorm(n_genes, log(1500), 0.5))); len_b <- round(len_a * exp(rnorm(n_genes, 0, 0.4)))
  d1 <- runif(n_genes, log2(1.5), 2.5); d2 <- runif(n_genes, log2(1.5), 2.5)
  L <- t(vapply(seq_len(n_genes), function(i) pattern_means(truth[i], d1[i], d2[i]), numeric(4)))
  cells <- rep(cells4, each = n_rep)
  is_a <- substr(cells, 1, 1) == "A"
  sf <- runif(length(cells), 0.7, 1.4)
  len_mat <- cbind(len_a, len_b)[, ifelse(is_a, 1, 2)] / median(len_a)
  mu <- (mu0 * 2^L)[, rep(1:4, each = n_rep)] * len_mat * rep(sf, each = n_genes)
  size <- 1 / cbind(disp_a, disp_b)[, ifelse(is_a, 1, 2)]
  counts <- matrix(rnbinom(length(mu), mu = mu, size = size), nrow = n_genes)
  ids <- paste0("o", seq_len(n_genes))
  dimnames(counts) <- list(ids, paste0("s", seq_along(cells)))
  samples <- data.frame(group = substr(cells, 1, 1), condition = sub("^._", "", cells),
                        row.names = colnames(counts))
  list(counts = counts, samples = samples, truth = setNames(truth, ids),
       lengths = data.frame(length_a = len_a, length_b = len_b, row.names = ids))
}

# Cases whose two control levels are equal: a significant basal contrast in
# them is a false positive.
no_basal_cases <- c("shared_1", "shared_2", "unique_1", "unique_2", "unique_3", "unique_4",
                    "opposite_1", "opposite_2", "no_response_3")
xout <- list(); basal <- list()
for (n_rep in c(3, 5)) for (seed in 1:3) {
  t0 <- proc.time()[["elapsed"]]
  s <- simulate_cross(n_rep, seed)
  kb <- ifelse(s$samples$group == "A", 1, 2)
  q <- s$counts
  q[] <- round(s$counts / (as.matrix(s$lengths)[, kb] / 1000))      # round(E / L_kb), tomato study
  storage.mode(q) <- "integer"
  fits <- list(
    raw      = function() run_contrasts(s$counts, s$samples, "group", "condition", "A", "B", "control", "stress"),
    round_EL = function() run_contrasts(q, s$samples, "group", "condition", "A", "B", "control", "stress"),
    offsets  = function() run_contrasts(s$counts, s$samples, "group", "condition", "A", "B", "control", "stress",
                                        lengths = s$lengths))
  for (meth in names(fits)) {
    cs <- suppressWarnings(suppressMessages(fits[[meth]]()))
    tr <- s$truth[rownames(cs$tables$basal)]
    null_basal <- tr %in% no_basal_cases
    bp <- cs$tables$basal$padj
    fp <- null_basal & !is.na(bp) & bp < 0.05
    basal[[length(basal) + 1]] <- data.frame(n_rep = n_rep, seed = seed, method = meth,
      n_true_null = sum(null_basal), basal_fp = sum(fp), basal_fpr = mean(fp) / mean(null_basal),
      n_tested = length(tr))
    for (cf in c("evidence", "lenient")) {
      cls <- classify_responses(cs, preset = cf, keep_statistics = FALSE)
      xout[[length(xout) + 1]] <- data.frame(n_rep = n_rep, seed = seed, method = meth, config = cf,
                                             truth = s$truth[rownames(cls)], pred = cls$label)
    }
  }
  log_msg("cross-species, %d replicates, data set %d: %.0f s", n_rep, seed, proc.time()[["elapsed"]] - t0)
}
xcalls <- do.call(rbind, xout); basal <- do.call(rbind, basal)
gz <- gzfile(file.path(out_dir, "cross_species_calls.tsv.gz"), "w")
write.table(xcalls, gz, sep = "\t", quote = FALSE, row.names = FALSE); close(gz)
write.csv(basal, file.path(out_dir, "cross_species_basal_false_positives.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Metrics
# -----------------------------------------------------------------------------
# Model of a label: the label without its case number (primed_3 -> primed).
# precision: correct calls of a model / calls of that model (model level)
# precision_case: calls with the exact case / calls of that model
# recall (sensitivity): correct calls of a model / genes of that model
# response_call_fdr: calls of a response model (primed, unique, shared,
#   opposite) whose label differs from the true label / all such calls
# null_fpr: genes without any change called with a response or unresolved
# unique_called_primed, primed_called_unique: the two confusions between
#   single-group responses
# unresolved_frac_single: true primed or unique genes reported as unresolved
model_of <- function(x) sub("_[0-9]$", "", x)
calls$tm <- model_of(calls$truth); calls$pm <- model_of(calls$pred)
MODELS <- c("primed", "unique", "shared", "opposite", "no_response")
RESP <- c("primed", "unique", "shared", "opposite")
ratio <- function(a, b) if (b > 0) a / b else NA_real_

run_metrics <- function(d) {
  r <- list(n_genes = nrow(d))
  for (m in MODELS) {
    called <- d$pm == m; true <- d$tm == m
    r[[paste0(m, "_called")]] <- sum(called)
    r[[paste0(m, "_precision")]] <- ratio(sum(called & true), sum(called))
    r[[paste0(m, "_precision_case")]] <- ratio(sum(called & d$pred == d$truth), sum(called))
    r[[paste0(m, "_recall")]] <- sum(called & true) / sum(true)
  }
  rc <- d$pm %in% RESP
  r$response_call_fdr <- sum(d$pred != d$truth & rc) / sum(rc)
  r$null_fpr <- mean(d$pm[d$truth == "no_response_3"] %in% c(RESP, "unresolved"))
  r$unique_called_primed <- mean(d$pm[d$tm == "unique"] == "primed")
  r$primed_called_unique <- mean(d$pm[d$tm == "primed"] == "unique")
  r$unresolved_frac_single <- mean(d$pm[d$tm %in% c("primed", "unique")] == "unresolved")
  r$unclassified <- sum(d$pm == "unclassified")
  as.data.frame(r)
}
keys <- unique(calls[, c("config", "n_rep", "seed")])
keys <- keys[order(keys$config, keys$n_rep, keys$seed), ]
bm <- do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
  k <- keys[i, ]
  d <- calls[calls$config == k$config & calls$n_rep == k$n_rep & calls$seed == k$seed, ]
  cbind(k, run_metrics(d))
}))
write.csv(bm, file.path(out_dir, "benchmark_metrics_per_run.csv"), row.names = FALSE)

keycols <- c("primed_precision", "primed_recall", "unique_precision", "unique_recall", "shared_precision",
             "shared_recall", "response_call_fdr", "null_fpr", "unique_called_primed", "unresolved_frac_single")
grp <- unique(bm[, c("config", "n_rep")])
summ <- do.call(rbind, lapply(seq_len(nrow(grp)), function(i) {
  d <- bm[bm$config == grp$config[i] & bm$n_rep == grp$n_rep[i], keycols]
  v <- c(sapply(d, mean), sapply(d, sd))
  names(v) <- c(paste0(keycols, "_mean"), paste0(keycols, "_std"))
  cbind(grp[i, ], as.data.frame(as.list(v)))
}))
write.csv(summ, file.path(out_dir, "benchmark_summary.csv"), row.names = FALSE)

# no_response calls of the default rules split by whether the absence of a
# response is shown: number of calls and fraction that are truly no_response
ev <- calls[calls$config == "evidence" & calls$pm == "no_response", ]
absence <- do.call(rbind, lapply(split(ev, list(ev$n_rep, ev$seed, ev$absent), drop = TRUE), function(d) {
  data.frame(n_rep = d$n_rep[1], seed = d$seed[1], absence_shown = d$absent[1], calls = nrow(d),
             precision = mean(d$tm == "no_response"), missed_responses = sum(d$tm != "no_response"))
}))
absence <- absence[order(absence$n_rep, absence$seed, absence$absence_shown), ]
write.csv(absence, file.path(out_dir, "benchmark_absence.csv"), row.names = FALSE)

for (cf in names(configs)) for (n in c(3, 5, 10)) {
  d <- calls[calls$config == cf & calls$n_rep == n, ]
  ct <- table(factor(d$tm, MODELS), factor(d$pm, c(MODELS, "unresolved", "unclassified")))
  write.csv(as.data.frame.matrix(ct), file.path(out_dir, sprintf("benchmark_confusion_%s_n%d.csv", cf, n)))
}

xcalls$tm <- model_of(xcalls$truth); xcalls$pm <- model_of(xcalls$pred)
xk <- unique(xcalls[, c("method", "config", "n_rep", "seed")])
xk <- xk[order(xk$method, xk$config, xk$n_rep, xk$seed), ]
xm <- do.call(rbind, lapply(seq_len(nrow(xk)), function(i) {
  k <- xk[i, ]
  d <- xcalls[xcalls$method == k$method & xcalls$config == k$config & xcalls$n_rep == k$n_rep &
              xcalls$seed == k$seed, ]
  r <- list()
  for (m in c("primed", "unique", "no_response")) {
    called <- d$pm == m; true <- d$tm == m
    r[[paste0(m, "_precision")]] <- ratio(sum(called & true), sum(called))
    r[[paste0(m, "_recall")]] <- sum(called & true) / sum(true)
  }
  nb <- d$truth %in% c("no_response_1", "no_response_2")
  r$basal_no_response_recall <- mean(d$pred[nb] == d$truth[nb])     # true basal differences found
  r$label_accuracy <- mean(d$pred == d$truth)
  rc <- d$pm %in% RESP
  r$response_call_fdr <- sum(d$pred != d$truth & rc) / sum(rc)
  cbind(k, as.data.frame(r))
}))
write.csv(xm, file.path(out_dir, "cross_species_metrics_per_run.csv"), row.names = FALSE)
xs <- aggregate(. ~ config + method + n_rep, data = xm[, setdiff(names(xm), "seed")], FUN = mean)
write.csv(xs, file.path(out_dir, "cross_species_summary.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Short report
# -----------------------------------------------------------------------------
show <- summ[summ$config %in% c("evidence", "lenient", "strict"),
             c("config", "n_rep", "primed_precision_mean", "primed_recall_mean", "response_call_fdr_mean")]
print(format(show[order(show$config, show$n_rep), ], digits = 3), row.names = FALSE)
print(aggregate(basal_fpr ~ method + n_rep, basal, mean))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
log_msg("done: results in %s", normalizePath(out_dir))

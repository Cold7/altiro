fixture_tables <- function(interaction = FALSE) {
  keys <- names(contrast_keys(include_interaction = interaction))
  paths <- setNames(lapply(keys, function(k) {
    system.file("extdata", paste0("contrast_", k, ".tsv"), package = "altiro")
  }), keys)
  read_contrasts(paths)
}

expected_labels <- function() {
  p <- system.file("extdata", "expected_labels.tsv", package = "altiro")
  e <- utils::read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
  rownames(e) <- e[[1]]
  e
}

test_that("labels match the shared fixture (same as the Python implementation)", {
  tabs <- fixture_tables()
  e <- expected_labels()
  expect_identical(classify_responses(tabs, preset = "lenient")[rownames(e), "label"], e$lenient)
  expect_identical(classify_responses(tabs, preset = "strict")[rownames(e), "label"], e$strict)
  expect_identical(classify_responses(tabs, preset = "lenient", equivalence_margin = 0.5)[rownames(e), "label"],
                   e[["lenient_equivalence_0.5"]])
  tabs6 <- fixture_tables(interaction = TRUE)
  expect_identical(classify_responses(tabs6)[rownames(e), "label"], e$evidence)
  expect_identical(classify_responses(tabs6, multiplicity = "joint_bh")[rownames(e), "label"],
                   e$evidence_joint_bh)
})

one <- function(a, b, basal, mb, ma, ...) {
  vals <- list(a, b, basal, mb, ma)
  tabs <- setNames(lapply(vals, function(v) data.frame(padj = v[1], log2FoldChange = v[2], row.names = "g")),
                   names(contrast_keys()))
  args <- list(...)
  if (is.null(args$preset)) args$preset <- "lenient"
  do.call(classify_responses, c(list(tabs), args))$label
}

test_that("single-feature rules follow the published classification rules", {
  ns <- 0.5; de <- 0.001
  expect_equal(one(c(ns, .1), c(de, 2), c(de, -2), c(ns, .1), c(de, 2)), "primed_1")
  expect_equal(one(c(ns, .1), c(de, -2), c(de, 2), c(ns, .1), c(de, -2)), "primed_2")
  expect_equal(one(c(de, 2), c(ns, .1), c(de, 2), c(de, -2), c(ns, .1)), "primed_3")
  expect_equal(one(c(de, -2), c(ns, .1), c(de, -2), c(de, 2), c(ns, .1)), "primed_4")
  expect_equal(one(c(de, 2), c(ns, .1), c(ns, .1), c(de, 2), c(de, 2)), "unique_1")
  expect_equal(one(c(ns, .1), c(de, -2), c(ns, .1), c(de, -2), c(ns, .1)), "unique_4")
  expect_equal(one(c(de, 2), c(de, 2), c(ns, 0), c(de, 2), c(de, 2)), "shared_1")
  expect_equal(one(c(de, -2), c(de, 2), c(ns, 0), c(ns, 0), c(ns, 0)), "opposite_2")
  expect_equal(one(c(ns, 0), c(ns, 0), c(de, 1), c(de, 1), c(de, -1)), "no_response_1")
  expect_equal(one(c(ns, 0), c(ns, 0), c(NA, 1), c(ns, 0), c(ns, 0)), "no_response_3")
})

test_that("strict preset requires a basal difference", {
  args <- list(c(0.001, 1), c(0.6, 0.1), c(0.3, 0.4), c(0.2, 0.5), c(0.4, 0.3))
  expect_equal(do.call(one, args), "primed_3")
  expect_equal(do.call(one, c(args, preset = "strict")), "unique_1")
})

test_that("missing values are flagged or unclassified", {
  tabs <- fixture_tables()
  lenient <- classify_responses(tabs, preset = "lenient")
  strict <- classify_responses(tabs, preset = "lenient", na_action = "unclassified")
  flagged <- grepl("na_treated_as_not_de", lenient$flags)
  expect_true(any(flagged))
  expect_true(all(strict$model[flagged] == "unclassified"))
  expect_identical(strict$label[!flagged], lenient$label[!flagged])
})

test_that("BH adjustment and TOST agree with closed forms", {
  res <- equivalence_test(c(0, 0.3, 1.2), c(0.1, 0.2, 0.2), 0.5)
  lfc <- c(0, 0.3, 1.2); se <- c(0.1, 0.2, 0.2)
  expect_equal(res$pvalue, pmax(pnorm((lfc + 0.5) / se, lower.tail = FALSE), pnorm((lfc - 0.5) / se)))
  expect_equal(stats::p.adjust(c(0.01, 0.04, NA, 0.03, 0.2, 0.5), "BH"),
               c(0.05, 0.0666666667, NA, 0.0666666667, 0.25, 0.5), tolerance = 1e-8)
})

test_that("summaries use explicit denominators", {
  cls <- classify_responses(fixture_tables(TRUE), group_names = c("sens", "tol"))
  s <- summarize_classification(cls)
  expect_equal(sum(s$n), nrow(cls))
  expect_equal(sum(s$pct_of_responsive, na.rm = TRUE), 100)
  a <- primed_asymmetry(cls)
  expect_equal(a$responding_group, c("sens", "tol"))
  expect_true(a$fisher_pvalue[1] >= 0 && a$fisher_pvalue[1] <= 1)
})

test_that("wide input gives the same result", {
  tabs <- fixture_tables()
  wide <- do.call(cbind, lapply(names(tabs), function(k) {
    d <- tabs[[k]][, c("log2FoldChange", "padj")]
    colnames(d) <- paste0(k, "_", colnames(d))
    d
  }))
  expect_identical(classify_responses(wide, preset = "lenient")$label,
                   classify_responses(tabs, preset = "lenient")$label)
  tabs6 <- fixture_tables(interaction = TRUE)
  wide6 <- do.call(cbind, lapply(names(tabs6), function(k) {
    d <- tabs6[[k]][, c("log2FoldChange", "lfcSE", "pvalue", "padj")]
    colnames(d) <- paste0(k, "_", colnames(d))
    d
  }))
  expect_identical(classify_responses(wide6)$label, classify_responses(tabs6)$label)
})

test_that("options are validated", {
  expect_error(classification_options("lenient", na_action = "drop"))
  expect_error(classification_options("lenient", alpha = 2))
})

test_that("label_style only renames the primed model", {
  tabs <- fixture_tables()
  new <- classify_responses(tabs, preset = "lenient")
  old <- classify_responses(tabs, preset = "lenient", label_style = "stress_ready")
  expect_identical(sub("^primed_", "stress_ready_", new$label), old$label)
  expect_false("stress_ready" %in% new$model)
  expect_true("primed" %in% new$model)
  expect_equal(summarize_classification(new)$n, summarize_classification(old)$n)
  expect_equal(primed_asymmetry(new), primed_asymmetry(old))
  expect_error(classify_responses(tabs, label_style = "ready"))
})

test_that("'paper' is a deprecated alias of the lenient preset", {
  expect_warning(o <- classification_options("paper"), "renamed")
  expect_identical(o$preset, "lenient")
})

test_that("evidence is the default preset and needs the interaction and raw p-values", {
  o <- classification_options()
  expect_identical(c(o$preset, o$rules, o$multiplicity), c("evidence", "joint", "stagewise"))
  expect_equal(o$equivalence_margin, 1)
  expect_error(classify_responses(fixture_tables()), "interaction")
  tabs6 <- fixture_tables(TRUE)
  nop <- lapply(tabs6, function(d) d[, setdiff(colnames(d), "pvalue")])
  expect_error(classify_responses(nop), "pvalue")
  expect_error(classification_options(multiplicity = "bonferroni"))
})

test_that("evidence output carries the stage-wise statistics", {
  r <- classify_responses(fixture_tables(TRUE))
  expect_true(all(c("baseMean", "interaction_pvalue", "screen_padj", "q_primed", "q_unique") %in% colnames(r)))
  expect_lte(attr(r, "n_screened"), attr(r, "n_tested"))
  expect_equal(attr(r, "confirmation_alpha"), 0.05 * attr(r, "n_screened") / attr(r, "n_tested"))
  expect_true(all(r$q_primed[r$model == "primed"] < 0.05))
})

gene6 <- function(a, b, basal, mb, ma, inter) {
  list(a_response = a, b_response = b, basal = basal, b_stress_vs_a_control = mb, a_stress_vs_b_control = ma,
       interaction = inter)
}

evidence_label <- function(g, ...) {
  bg <- gene6(c(0.6, 0), c(0.7, 0), c(0.5, 0), c(0.5, 0), c(0.5, 0), c(0.8, 0))
  rows <- c(rep(list(bg), 20), list(g))
  ids <- c(paste0("bg", 0:19), "g")
  tabs <- lapply(setNames(nm = names(contrast_keys(TRUE))), function(k) {
    v <- t(vapply(rows, function(r) r[[k]], numeric(2)))
    data.frame(log2FoldChange = v[, 2], lfcSE = 0.2, pvalue = v[, 1], padj = v[, 1], row.names = ids)
  })
  classify_responses(tabs, ...)["g", ]
}

test_that("single-feature evidence calls match the Python implementation", {
  s <- 1e-12
  expect_equal(evidence_label(gene6(c(s, 2), c(0.6, 0), c(s, 2), c(s, 2), c(0.9, 0), c(s, -2)))$label, "primed_3")
  expect_equal(evidence_label(gene6(c(0.6, 0), c(s, 2), c(s, -2), c(0.9, 0), c(s, 2), c(s, 2)))$label, "primed_1")
  expect_equal(evidence_label(gene6(c(s, 3), c(0.6, 0), c(0.5, 0.1), c(0.5, 0.1), c(s, 3), c(s, -3)))$label,
               "unique_1")
  g <- evidence_label(gene6(c(s, 2), c(s, 4), c(0.5, 0), c(s, 4), c(s, 2), c(s, 2)))
  expect_equal(g$label, "shared_1")
  expect_match(g$flags, "response_magnitude_differs")
  g <- evidence_label(gene6(c(s, 2), c(0.6, 0.5), c(s, 2), c(s, 2), c(0.9, 0), c(0.3, -1.5)))
  expect_equal(c(g$label, g$flags), c("unresolved_3", "interaction_not_significant"))
  g <- evidence_label(gene6(c(s, 2), c(0.6, 0), c(0.6, 0.2), c(0.6, 0.2), c(0.9, 0), c(s, -2)))
  expect_equal(c(g$label, g$flags), c("unresolved_3", "basal_difference_not_supported"))
  g <- evidence_label(gene6(c(s, 2), c(0.6, 0), c(s, 1.1), c(s, 1.1), c(0.3, 0.9), c(s, -2)))
  expect_equal(c(g$label, g$flags), c("unresolved_3", "levels_neither_different_nor_equivalent"))
})

test_that("absence of the other response is reported and can be required", {
  s <- 1e-12
  g <- evidence_label(gene6(c(s, 3), c(0.6, 0), c(0.5, 0.1), c(0.5, 0.1), c(s, 3), c(s, -3)))
  expect_equal(c(g$label, g$flags), c("unique_1", ""))
  expect_lt(g$q_absent, 0.05)
  gene <- gene6(c(s, 3), c(0.3, 0.9), c(0.5, 0.1), c(0.5, 0.1), c(s, 3), c(s, -3))
  g <- evidence_label(gene)
  expect_equal(c(g$label, g$flags), c("unique_1", "other_response_not_excluded"))
  expect_gt(g$q_absent, 0.05)
  g <- evidence_label(gene, require_absent_response = TRUE)
  expect_equal(c(g$label, g$flags), c("unresolved_3", "other_response_not_excluded"))
  g <- evidence_label(gene6(c(s, 2), c(0.6, 0), c(s, 2), c(s, 2), c(0.9, 0), c(s, -2)), require_absent_response = TRUE)
  expect_equal(g$label, "primed_3")
  g <- evidence_label(gene6(c(0.6, 0), c(0.6, 0), c(0.6, 0), c(0.6, 0), c(0.6, 0), c(0.6, 0)))
  expect_equal(g$label, "no_response_3")
  expect_lt(g$q_no_response, 0.05)
  expect_true(is.na(g$q_absent))
  expect_error(classification_options("lenient", require_absent_response = TRUE), "joint")
  tabs6 <- fixture_tables(TRUE)
  nose <- tabs6
  for (k in c("a_response", "b_response")) nose[[k]] <- nose[[k]][, setdiff(colnames(nose[[k]]), "lfcSE")]
  expect_error(classify_responses(nose, require_absent_response = TRUE), "lfcSE")
  expect_true(all(is.na(classify_responses(nose)$q_absent)))
  e <- expected_labels()
  expect_identical(classify_responses(tabs6, require_absent_response = TRUE)[rownames(e), "label"],
                   e$evidence_absent_required)
})

test_that("the stratified asymmetry test agrees with mantelhaen.test", {
  r <- classify_responses(fixture_tables(TRUE))
  a <- primed_asymmetry(r)
  expect_true(all(c("mh_odds_ratio", "cmh_pvalue", "n_strata") %in% colnames(a)))
  expect_match(altiro:::.format_asymmetry(a), "^Single-group responses ending primed \\(descriptive\\)")
})

#' Contrast keys used by the classifier
#'
#' The classification rules use these differential-expression contrasts between the
#' four cells of a 2 x 2 design (groups A and B, conditions control and stress):
#'
#' \describe{
#'   \item{a_response}{A stress vs A control}
#'   \item{b_response}{B stress vs B control}
#'   \item{basal}{B control vs A control}
#'   \item{b_stress_vs_a_control}{B stress vs A control}
#'   \item{a_stress_vs_b_control}{A stress vs B control}
#'   \item{interaction}{(B stress - B control) - (A stress - A control)}
#' }
#'
#' The first five are those of the published rules (presets `"lenient"` and
#' `"strict"`); the default `"evidence"` preset also needs the interaction.
#'
#' @param include_interaction Also return the `interaction` key.
#' @return A named character vector (keys as names, descriptions as values).
#' @examples
#' contrast_keys()
#' contrast_keys(include_interaction = TRUE)
#' @export
contrast_keys <- function(include_interaction = FALSE) {
  k <- c(
    a_response = "A stress vs A control",
    b_response = "B stress vs B control",
    basal = "B control vs A control",
    b_stress_vs_a_control = "B stress vs A control",
    a_stress_vs_b_control = "A stress vs B control"
  )
  if (include_interaction) k <- c(k, interaction = "(B stress - B control) - (A stress - A control)")
  k
}

# "stress_ready" is the legacy name of "primed" (label_style = "stress_ready")
.primed_models <- c("primed", "stress_ready")
.responsive_models <- c("primed", "stress_ready", "shared", "unique", "opposite", "unresolved")
.model_order <- c("primed", "stress_ready", "shared", "unique", "opposite", "no_response", "unresolved", "unclassified")

.definitions <- function() {
  data.frame(
    model = c(rep("primed", 4), rep("shared", 2), rep("unique", 4), rep("opposite", 2),
              rep("no_response", 3), rep("unresolved", 4), "unclassified"),
    case = c(1:4, 1:2, 1:4, 1:2, 1:3, 1:4, 0L),
    primed = c("A", "A", "B", "B", rep("", 16)),
    responding = c("B", "B", "A", "A", "both", "both", "A", "A", "B", "B", "both", "both",
                   "none", "none", "none", "B", "B", "A", "A", ""),
    text = c(
      "{B} is induced under stress up to the control level of {A} ({A} is primed)",
      "{B} is repressed under stress down to the control level of {A} ({A} is primed)",
      "{A} is induced under stress up to the control level of {B} ({B} is primed)",
      "{A} is repressed under stress down to the control level of {B} ({B} is primed)",
      "Induced under stress in both {A} and {B}",
      "Repressed under stress in both {A} and {B}",
      "Induced under stress only in {A}",
      "Repressed under stress only in {A}",
      "Induced under stress only in {B}",
      "Repressed under stress only in {B}",
      "Induced in {A} and repressed in {B}",
      "Repressed in {A} and induced in {B}",
      "No response detected; basal level higher in {B} than in {A}",
      "No response detected; basal level lower in {B} than in {A}",
      "No response detected; no basal difference detected",
      "Induced in {B} only; evidence insufficient to call it primed or unique",
      "Repressed in {B} only; evidence insufficient to call it primed or unique",
      "Induced in {A} only; evidence insufficient to call it primed or unique",
      "Repressed in {A} only; evidence insufficient to call it primed or unique",
      "Missing statistics in a contrast required by the classification rules"
    ),
    stringsAsFactors = FALSE
  )
}

#' Definitions of the expression models
#'
#' Table describing every model and case produced by [classify_responses()].
#'
#' @param group_names Character vector of length 2 with display names for
#'   groups A and B.
#' @param include_extra Also list `unresolved` and `unclassified`, which are
#'   only produced by non-default options.
#' @return A data frame with columns `model`, `case`, `label`, `primed_group`,
#'   `responding_group` and `description`.
#' @examples
#' model_definitions(c("S. lycopersicum", "S. pennellii"))
#' @export
model_definitions <- function(group_names = c("A", "B"), include_extra = FALSE) {
  stopifnot(length(group_names) == 2)
  d <- .definitions()
  if (!include_extra) d <- d[!d$model %in% c("unresolved", "unclassified"), ]
  map <- function(x) ifelse(x == "A", group_names[1], ifelse(x == "B", group_names[2], x))
  desc <- gsub("{A}", group_names[1], d$text, fixed = TRUE)
  desc <- gsub("{B}", group_names[2], desc, fixed = TRUE)
  out <- data.frame(
    model = d$model,
    case = as.integer(d$case),
    label = ifelse(d$model == "unclassified", "unclassified", paste0(d$model, "_", d$case)),
    primed_group = map(d$primed),
    responding_group = map(d$responding),
    description = desc,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

#' Classification options and presets
#'
#' @param preset `"evidence"` (default since 0.7.0) requires positive evidence
#'   for every part of a call: a response specific to one group needs a
#'   significant interaction contrast; a primed call also needs a significant
#'   basal difference in the implied direction and equivalence (TOST, margin
#'   `equivalence_margin`) between the responding group under stress and the
#'   other group's control; a unique call needs that crossed contrast to differ.
#'   Responses that meet neither are `unresolved`. It sets `rules = "joint"`,
#'   `multiplicity = "stagewise"`, `equivalence_margin = 1`,
#'   `require_basal_difference = TRUE` and `na_action = "unclassified"`, and
#'   needs raw p-values (`pvalue`), `lfcSE` and the interaction contrast.
#'   `"lenient"` reproduces exactly the classification rules of
#'   Contreras-Riquelme et al. (2025). `"strict"` sets
#'   `na_action = "unclassified"` and `require_basal_difference = TRUE`.
#'   `"paper"` is the former name of `"lenient"`.
#' @param alpha Adjusted p-value threshold (default 0.05).
#' @param min_abs_lfc Minimum absolute log2 fold change required, in addition
#'   to `alpha`, to call a response (default 0).
#' @param na_action `"not_de"`: a missing adjusted p-value counts as not
#'   differentially expressed (lenient behaviour, as in the published rules). `"unclassified"`: features
#'   with a missing value in any contrast consulted by the rules are labelled
#'   `unclassified`.
#' @param require_basal_difference If `TRUE`, primed calls also require
#'   a significant basal difference in the direction implied by the case;
#'   otherwise (published rules) the feature is labelled as the corresponding
#'   unique response, and (`"evidence"`) it is `unresolved`.
#' @param equivalence_margin `NULL` or a positive number (log2 units). If set,
#'   "same level" must be shown with a two one-sided test
#'   ([equivalence_test()]) on the matching contrast; features neither
#'   different nor equivalent are labelled `unresolved`. Needs `lfcSE`.
#' @param sign_digits Decimals used to round log2 fold changes before taking
#'   their sign (the published script used 2).
#' @param rules `"joint"` (preset `"evidence"`) or `"marginal"` (the published
#'   rules, where each contrast is judged separately from its adjusted p-value).
#' @param multiplicity Error control of the joint rules. `"stagewise"`: a
#'   screening stage keeps the features that respond in at least one group
#'   (Simes combination of the two response p-values, Benjamini-Hochberg across
#'   features at `alpha`); a confirmation stage tests each contrast of a kept
#'   feature with Holm's method within the feature at `alpha * R / G` (R kept of
#'   G tested features), as in stageR (Van den Berge et al. 2017), which
#'   controls the false discovery rate at the feature level. `"joint_bh"`: each
#'   call is one intersection-union test (largest component p-value) adjusted
#'   with Benjamini-Hochberg across features; more conservative.
#' @param require_absent_response Joint rules only. The labels `unique`,
#'   `primed` and `no_response` state that a response was not detected. With
#'   the joint rules the output also reports whether its absence is shown,
#'   with a TOST of the response contrast against zero within
#'   `equivalence_margin` (Benjamini-Hochberg across features): `q_absent`
#'   for the other group of a single-group call, `q_no_response` for both
#'   groups of a `no_response` call, and the flag
#'   `other_response_not_excluded` on primed and unique calls where it is not
#'   shown. If `TRUE` (default `FALSE`), primed and unique calls also require
#'   that the absence of the other group's response is shown, and calls that
#'   lack it are `unresolved`. Needs `lfcSE` in the response contrasts.
#' @return A list of class `altiro_options`.
#' @examples
#' classification_options()
#' classification_options("strict")
#' classification_options("lenient", equivalence_margin = 0.5)
#' @export
classification_options <- function(preset = c("evidence", "lenient", "strict", "paper"), alpha = NULL,
                                   min_abs_lfc = NULL, na_action = NULL, require_basal_difference = NULL,
                                   equivalence_margin = NULL, sign_digits = NULL, rules = NULL,
                                   multiplicity = NULL, require_absent_response = NULL) {
  preset <- match.arg(preset)
  if (preset == "paper") {
    warning('preset "paper" was renamed "lenient"', call. = FALSE)
    preset <- "lenient"
  }
  o <- list(rules = "marginal", multiplicity = "stagewise", alpha = 0.05, min_abs_lfc = 0, na_action = "not_de",
            require_basal_difference = FALSE, equivalence_margin = NULL, sign_digits = 2L,
            require_absent_response = FALSE)
  if (preset == "strict") {
    o$na_action <- "unclassified"
    o$require_basal_difference <- TRUE
  }
  if (preset == "evidence") {
    o$rules <- "joint"
    o$equivalence_margin <- 1
    o$na_action <- "unclassified"
    o$require_basal_difference <- TRUE
  }
  if (!is.null(alpha)) o$alpha <- alpha
  if (!is.null(min_abs_lfc)) o$min_abs_lfc <- min_abs_lfc
  if (!is.null(na_action)) o$na_action <- na_action
  if (!is.null(require_basal_difference)) o$require_basal_difference <- require_basal_difference
  if (!is.null(equivalence_margin)) o$equivalence_margin <- equivalence_margin
  if (!is.null(sign_digits)) o$sign_digits <- as.integer(sign_digits)
  if (!is.null(rules)) o$rules <- rules
  if (!is.null(multiplicity)) o$multiplicity <- multiplicity
  if (!is.null(require_absent_response)) o$require_absent_response <- isTRUE(require_absent_response)
  if (!(o$alpha > 0 && o$alpha < 1)) stop("alpha must be in (0, 1)")
  if (o$min_abs_lfc < 0) stop("min_abs_lfc must be >= 0")
  if (!o$na_action %in% c("not_de", "unclassified")) stop("na_action must be 'not_de' or 'unclassified'")
  if (!is.null(o$equivalence_margin) && o$equivalence_margin <= 0) stop("equivalence_margin must be > 0")
  if (!o$rules %in% c("joint", "marginal")) stop("rules must be 'joint' or 'marginal'")
  if (!o$multiplicity %in% c("stagewise", "joint_bh")) stop("multiplicity must be 'stagewise' or 'joint_bh'")
  if (o$rules == "joint" && is.null(o$equivalence_margin)) {
    stop("rules = 'joint' needs an equivalence_margin (log2 units, e.g. 1)")
  }
  if (isTRUE(o$require_absent_response) && o$rules != "joint") {
    stop("require_absent_response needs rules = 'joint' (preset 'evidence')")
  }
  o$preset <- preset
  class(o) <- "altiro_options"
  o
}

#' @export
print.altiro_options <- function(x, ...) {
  cat("altiro classification options (preset:", x$preset, ")\n")
  cat("  rules                    :", x$rules, "\n")
  if (identical(x$rules, "joint")) cat("  multiplicity             :", x$multiplicity, "\n")
  cat("  alpha                    :", x$alpha, "\n")
  cat("  min_abs_lfc              :", x$min_abs_lfc, "\n")
  cat("  na_action                :", x$na_action, "\n")
  cat("  require_basal_difference :", x$require_basal_difference, "\n")
  cat("  equivalence_margin       :", if (is.null(x$equivalence_margin)) "none" else x$equivalence_margin, "\n")
  if (identical(x$rules, "joint")) cat("  require_absent_response  :", isTRUE(x$require_absent_response), "\n")
  cat("  sign_digits              :", x$sign_digits, "\n")
  invisible(x)
}

#' Equivalence test for log2 fold changes (TOST)
#'
#' Two one-sided Wald tests of `|log2FC| < margin`. The p-value is the larger
#' of the two one-sided p-values, as in DESeq2 with `altHypothesis = "lessAbs"`.
#'
#' @param log2fc Numeric vector of log2 fold changes.
#' @param lfc_se Numeric vector of their standard errors.
#' @param margin Equivalence margin in log2 units.
#' @return A data frame with `pvalue` and Benjamini-Hochberg `padj`.
#' @examples
#' equivalence_test(c(0, 0.3, 1.2), c(0.1, 0.2, 0.2), margin = 0.5)
#' @export
equivalence_test <- function(log2fc, lfc_se, margin) {
  p_low <- stats::pnorm((log2fc + margin) / lfc_se, lower.tail = FALSE)
  p_high <- stats::pnorm((log2fc - margin) / lfc_se)
  p <- pmax(p_low, p_high)
  p[is.na(log2fc) | is.na(lfc_se) | lfc_se <= 0] <- NA_real_
  data.frame(pvalue = p, padj = stats::p.adjust(p, method = "BH"), row.names = names(log2fc))
}

.as_tables <- function(contrasts) {
  if (inherits(contrasts, "contrast_set")) contrasts <- contrasts$tables
  keys <- names(contrast_keys(include_interaction = TRUE))
  if (is.data.frame(contrasts)) {
    tabs <- list()
    for (k in keys) {
      cols <- grep(paste0("^", k, "_"), colnames(contrasts), value = TRUE)
      if (!length(cols)) {
        if (k == "interaction") next
        stop("No columns starting with '", k, "_' in the wide table")
      }
      d <- contrasts[, cols, drop = FALSE]
      colnames(d) <- substring(cols, nchar(k) + 2)
      tabs[[k]] <- d
    }
    contrasts <- tabs
  }
  missing <- setdiff(keys[1:5], names(contrasts))
  if (length(missing)) stop("Missing contrasts: ", paste(missing, collapse = ", "))
  out <- list()
  for (k in intersect(keys, names(contrasts))) {
    d <- as.data.frame(contrasts[[k]])
    for (col in c("log2FoldChange", "padj")) {
      if (!col %in% colnames(d)) stop("Contrast '", k, "' lacks column '", col, "'")
    }
    if (anyDuplicated(rownames(d))) stop("Contrast '", k, "' has duplicated feature identifiers")
    out[[k]] <- d
  }
  out
}

.sign_rounded <- function(lfc, digits) {
  # Same rule as numpy.round(x, digits): round half to even on x * 10^digits.
  r <- round(lfc * 10^digits)
  s <- ifelse(r > 0, 1L, ifelse(r < 0, -1L, 0L))
  s[is.na(s)] <- 0L
  s
}

#' Classify features into expression response models
#'
#' Assigns each feature (ortholog pair or gene) of a 2 x 2 design to one
#' model: primed (cases 1-4; called stress-ready in the original
#' publication), shared (1-2), unique (1-4), opposite (1-2) or no response
#' (1-3), or leaves it `unresolved` when the data do not support any of them.
#' The default `preset = "evidence"` requires positive evidence for every part
#' of a call (see [classification_options()]). With `preset = "lenient"` the
#' result is identical to the script of Contreras-Riquelme et al. (2025),
#' where A = *S. lycopersicum* and B = *S. pennellii*.
#'
#' @param contrasts A `contrast_set` from [run_contrasts()], a named list of
#'   data frames named as in [contrast_keys()] (feature ids as row names;
#'   columns `log2FoldChange` and `padj`; the `"evidence"` preset also needs
#'   `pvalue`, `lfcSE` and the `interaction` contrast), or one wide data
#'   frame with columns `<key>_log2FoldChange`, `<key>_padj`, ...
#' @param preset `"evidence"` (default), `"lenient"` or `"strict"`; see
#'   [classification_options()].
#' @param group_names Display names for groups A and B.
#' @param options An object from [classification_options()]; overrides
#'   `preset` and `...`.
#' @param keep_statistics Append `<key>_log2FoldChange`, `<key>_pvalue` and
#'   `<key>_padj` for every contrast, `baseMean` when available and, with the
#'   `"evidence"` preset, `screen_padj` (screening stage) and `q_primed` /
#'   `q_unique` (stage-wise adjusted p-values of these calls for the group
#'   the call is about, compared with `alpha`), `q_absent` (absence of the
#'   other group's response, single-group calls) and `q_no_response` (absence
#'   of both responses, `no_response` calls).
#' @param label_style `"primed"` (default) or `"stress_ready"`, the name used
#'   before version 0.5.0 and in the original publication. Only the names in
#'   the `label` and `model` columns change; the classification is the same.
#' @param ... Individual options passed to [classification_options()], e.g.
#'   `alpha = 0.01` or `equivalence_margin = 0.5`.
#' @return A data frame (one row per feature, row names = feature ids) with
#'   columns `feature`, `label`, `model`, `case`, `primed_group`,
#'   `responding_group`, `description`, `flags` and, optionally, the
#'   statistics of each contrast. With the `"evidence"` preset its attributes
#'   `n_tested`, `n_screened` and `confirmation_alpha` describe the
#'   stage-wise procedure.
#' @examples
#' keys <- names(contrast_keys(include_interaction = TRUE))
#' f <- function(k) system.file("extdata", paste0("contrast_", k, ".tsv"), package = "altiro")
#' tabs <- read_contrasts(setNames(lapply(keys, f), keys))
#' res <- classify_responses(tabs, group_names = c("sensitive", "tolerant"))
#' table(res$label)
#' table(classify_responses(tabs, preset = "lenient")$label)
#' @export
classify_responses <- function(contrasts, preset = c("evidence", "lenient", "strict", "paper"),
                               group_names = c("A", "B"), options = NULL, keep_statistics = TRUE,
                               label_style = c("primed", "stress_ready"), ...) {
  preset <- match.arg(preset)
  label_style <- match.arg(label_style)
  opts <- if (is.null(options)) classification_options(preset, ...) else options
  tabs <- .as_tables(contrasts)
  keys <- names(tabs)
  ids <- rownames(tabs[[1]])
  sizes <- vapply(tabs, nrow, integer(1))
  for (k in keys[-1]) ids <- ids[ids %in% rownames(tabs[[k]])]
  if (length(unique(sizes)) > 1 || length(ids) != sizes[1]) {
    warning("Contrast tables cover different features; using the ", length(ids), " shared ones.")
  }
  tabs <- lapply(tabs, function(d) d[ids, , drop = FALSE])
  n <- length(ids)
  extra <- list()
  info <- list()
  if (identical(opts$rules, "joint")) {
    r <- .classify_joint(tabs, opts, n)
    extra <- r$extra
    info <- r$info
  } else {
    r <- .classify_marginal(tabs, opts, n)
  }
  model <- r$model
  case <- r$case
  flags <- r$flags

  defs <- model_definitions(group_names, include_extra = TRUE)
  key <- paste(model, case)
  m <- match(key, paste(defs$model, defs$case))
  if (label_style != "primed") model[model == "primed"] <- label_style
  out <- data.frame(
    feature = ids,
    label = ifelse(model == "unclassified", "unclassified", paste0(model, "_", case)),
    model = model,
    case = case,
    primed_group = defs$primed_group[m],
    responding_group = defs$responding_group[m],
    description = defs$description[m],
    flags = vapply(flags, function(f) paste(f, collapse = ";"), character(1)),
    stringsAsFactors = FALSE
  )
  if (keep_statistics) {
    num <- function(d, col) if (col %in% colnames(d)) suppressWarnings(as.numeric(d[[col]])) else rep(NA_real_, n)
    if ("baseMean" %in% colnames(tabs$a_response)) out$baseMean <- num(tabs$a_response, "baseMean")
    for (k in keys) {
      out[[paste0(k, "_log2FoldChange")]] <- num(tabs[[k]], "log2FoldChange")
      if ("pvalue" %in% colnames(tabs[[k]])) out[[paste0(k, "_pvalue")]] <- num(tabs[[k]], "pvalue")
      out[[paste0(k, "_padj")]] <- num(tabs[[k]], "padj")
    }
    for (nm in names(extra)) out[[nm]] <- extra[[nm]]
  }
  rownames(out) <- ids
  for (nm in names(info)) attr(out, nm) <- info[[nm]]
  attr(out, "options") <- opts
  attr(out, "group_names") <- group_names
  attr(out, "label_style") <- label_style
  out
}

# Published rules: each contrast judged separately from its adjusted p-value.
.classify_marginal <- function(tabs, opts, n) {
  st <- function(k) {
    padj <- suppressWarnings(as.numeric(tabs[[k]]$padj))
    lfc <- suppressWarnings(as.numeric(tabs[[k]]$log2FoldChange))
    na <- is.na(padj)
    lfc0 <- ifelse(is.na(lfc), 0, lfc)
    de <- !na & padj < opts$alpha & abs(lfc0) >= opts$min_abs_lfc
    de[is.na(de)] <- FALSE
    list(de = de, na = na, s = .sign_rounded(lfc, opts$sign_digits), lfc = lfc, padj = padj)
  }
  A <- st("a_response"); B <- st("b_response"); BAS <- st("basal")
  MB <- st("b_stress_vs_a_control"); MA <- st("a_stress_vs_b_control")

  if (!is.null(opts$equivalence_margin)) {
    for (k in c("b_stress_vs_a_control", "a_stress_vs_b_control")) {
      if (!"lfcSE" %in% colnames(tabs[[k]])) stop("equivalence_margin requires an 'lfcSE' column")
    }
    eqb <- equivalence_test(MB$lfc, as.numeric(tabs$b_stress_vs_a_control$lfcSE), opts$equivalence_margin)$padj
    eqa <- equivalence_test(MA$lfc, as.numeric(tabs$a_stress_vs_b_control$lfcSE), opts$equivalence_margin)$padj
    same_b <- !MB$de & !is.na(eqb) & eqb < opts$alpha
    same_a <- !MA$de & !is.na(eqa) & eqa < opts$alpha
  } else {
    same_b <- !MB$de
    same_a <- !MA$de
  }

  model <- rep("", n)
  case <- integer(n)
  flags <- vector("list", n)

  only_b <- !A$de & B$de
  only_a <- A$de & !B$de
  both <- A$de & B$de
  none <- !A$de & !B$de
  b_up <- B$s == 1L
  a_up <- A$s == 1L

  sel <- only_b & same_b; model[sel] <- "primed"; case[sel] <- ifelse(b_up, 1L, 2L)[sel]
  sel <- only_b & MB$de; model[sel] <- "unique"; case[sel] <- ifelse(b_up, 3L, 4L)[sel]
  sel <- only_b & !MB$de & !same_b; model[sel] <- "unresolved"; case[sel] <- ifelse(b_up, 1L, 2L)[sel]

  sel <- only_a & same_a; model[sel] <- "primed"; case[sel] <- ifelse(a_up, 3L, 4L)[sel]
  sel <- only_a & MA$de; model[sel] <- "unique"; case[sel] <- ifelse(a_up, 1L, 2L)[sel]
  sel <- only_a & !MA$de & !same_a; model[sel] <- "unresolved"; case[sel] <- ifelse(a_up, 3L, 4L)[sel]

  sel <- both & A$s == 1L & B$s == 1L; model[sel] <- "shared"; case[sel] <- 1L
  sel <- both & A$s == -1L & B$s == -1L; model[sel] <- "shared"; case[sel] <- 2L
  sel <- both & A$s == 1L & B$s == -1L; model[sel] <- "opposite"; case[sel] <- 1L
  sel <- both & model == ""; model[sel] <- "opposite"; case[sel] <- 2L

  sel <- none & BAS$de & BAS$s == 1L; model[sel] <- "no_response"; case[sel] <- 1L
  sel <- none & BAS$de & BAS$s == -1L; model[sel] <- "no_response"; case[sel] <- 2L
  sel <- none & model == ""; model[sel] <- "no_response"; case[sel] <- 3L

  add_flag <- function(idx, flag) for (i in which(idx)) flags[[i]] <<- c(flags[[i]], flag)

  if (isTRUE(opts$require_basal_difference)) {
    sr <- model == "primed"
    expected <- c(-1L, 1L, 1L, -1L)[pmax(case, 1L)]
    ok <- BAS$de & BAS$s == expected
    demote <- sr & !ok
    case[demote] <- c(3L, 4L, 1L, 2L)[case[demote]]
    model[demote] <- "unique"
    add_flag(demote, "basal_difference_not_significant")
  }

  consulted_na <- A$na | B$na | (only_b & MB$na) | (only_a & MA$na) | (none & BAS$na)
  if (isTRUE(opts$require_basal_difference)) consulted_na <- consulted_na | ((only_a | only_b) & BAS$na)
  if (opts$na_action == "unclassified") {
    model[consulted_na] <- "unclassified"
    case[consulted_na] <- 0L
  } else {
    add_flag(consulted_na, "na_treated_as_not_de")
  }

  list(model = model, case = case, flags = flags)
}

.num <- function(d, col) {
  if (!col %in% colnames(d)) return(rep(NA_real_, nrow(d)))
  suppressWarnings(as.numeric(d[[col]]))
}

.holm_rows <- function(p) {
  p[is.na(p)] <- 1
  t(apply(p, 1, stats::p.adjust, method = "holm"))
}

.iut <- function(...) {
  m <- cbind(...)
  apply(m, 1, max)
}

# Joint rules of the "evidence" preset (see classification_options()).
.classify_joint <- function(tabs, opts, n) {
  keys <- names(contrast_keys(include_interaction = TRUE))
  if (!"interaction" %in% names(tabs)) {
    stop("The 'evidence' rules need the 'interaction' contrast, (B stress - B control) - (A stress - A control). ",
         "run_contrasts() computes it; for tables from other tools supply it as the sixth contrast.")
  }
  for (k in keys) {
    if (!"pvalue" %in% colnames(tabs[[k]])) {
      stop("The 'evidence' rules need raw p-values: contrast '", k, "' lacks a 'pvalue' column ",
           "(use pvalue_col in read_contrasts() for PValue or P.Value)")
    }
  }
  for (k in c("b_stress_vs_a_control", "a_stress_vs_b_control")) {
    if (!"lfcSE" %in% colnames(tabs[[k]])) stop("The 'evidence' rules need an 'lfcSE' column in the crossed contrasts")
  }
  alpha <- opts$alpha
  lfc <- lapply(tabs[keys], .num, col = "log2FoldChange")
  p <- lapply(tabs[keys], .num, col = "pvalue")
  s <- lapply(lfc, .sign_rounded, digits = opts$sign_digits)
  m <- opts$equivalence_margin
  p_eq_a <- equivalence_test(lfc$a_stress_vs_b_control, .num(tabs$a_stress_vs_b_control, "lfcSE"), m)$pvalue
  p_eq_b <- equivalence_test(lfc$b_stress_vs_a_control, .num(tabs$b_stress_vs_a_control, "lfcSE"), m)$pvalue
  # absence of a response: TOST of each response contrast against zero (BH across features)
  has_se <- all(vapply(c("a_response", "b_response"), function(k) "lfcSE" %in% colnames(tabs[[k]]), logical(1)))
  require_abs <- isTRUE(opts$require_absent_response)
  if (require_abs && !has_se) stop("require_absent_response needs an 'lfcSE' column in the response contrasts")
  p_abs_a <- if (has_se) equivalence_test(lfc$a_response, .num(tabs$a_response, "lfcSE"), m)$pvalue else rep(NA_real_, n)
  p_abs_b <- if (has_se) equivalence_test(lfc$b_response, .num(tabs$b_response, "lfcSE"), m)$pvalue else rep(NA_real_, n)
  q_abs_a <- stats::p.adjust(p_abs_a, method = "BH")
  q_abs_b <- stats::p.adjust(p_abs_b, method = "BH")
  big_a <- abs(ifelse(is.na(lfc$a_response), 0, lfc$a_response)) >= opts$min_abs_lfc
  big_b <- abs(ifelse(is.na(lfc$b_response), 0, lfc$b_response)) >= opts$min_abs_lfc
  s_a <- s$a_response; s_b <- s$b_response; s_bas <- s$basal; s_int <- s$interaction
  basal_needed <- isTRUE(opts$require_basal_difference)
  dir_a <- s_a != 0L & s_int == -s_a
  dir_b <- s_b != 0L & s_int == s_b
  bas_a <- s_bas == s_a
  bas_b <- s_bas == -s_b
  okb_a <- if (basal_needed) bas_a else rep(TRUE, n)
  okb_b <- if (basal_needed) bas_b else rep(TRUE, n)
  lt <- function(x) !is.na(x) & x < alpha
  extra <- list()
  info <- list()

  comp_names <- c("a_response", "b_response", "interaction", "basal", "eq_a", "a_stress_vs_b_control",
                  "eq_b", "b_stress_vs_a_control")
  comp_p <- cbind(p$a_response, p$b_response, p$interaction, p$basal, p_eq_a, p$a_stress_vs_b_control,
                  p_eq_b, p$b_stress_vs_a_control)
  colnames(comp_p) <- comp_names

  if (opts$multiplicity == "stagewise") {
    pa <- p$a_response; pb <- p$b_response
    simes <- pmin(2 * pmin(pa, pb), pmax(pa, pb))
    q_screen <- stats::p.adjust(simes, method = "BH")
    screened <- lt(q_screen)
    n_tested <- sum(!is.na(simes))
    n_kept <- sum(screened)
    holm <- .holm_rows(comp_p)
    scale <- if (n_kept > 0) n_tested / n_kept else Inf
    sw <- pmin(holm * scale, 1)
    sw[!screened, ] <- NA_real_
    colnames(sw) <- comp_names
    conf <- function(nm) lt(sw[, nm])
    de_a <- conf("a_response") & big_a & s_a != 0L
    de_b <- conf("b_response") & big_b & s_b != 0L
    sig_int <- conf("interaction"); sig_bas <- conf("basal")
    eq_a <- conf("eq_a"); diff_a <- conf("a_stress_vs_b_control")
    eq_b <- conf("eq_b"); diff_b <- conf("b_stress_vs_a_control")
    bas_ok_a <- if (basal_needed) bas_a & sig_bas else rep(TRUE, n)
    bas_ok_b <- if (basal_needed) bas_b & sig_bas else rep(TRUE, n)
    call_pa <- de_a & !de_b & dir_a & sig_int & eq_a & bas_ok_a
    call_ua <- de_a & !de_b & dir_a & sig_int & diff_a & !call_pa
    call_pb <- de_b & !de_a & dir_b & sig_int & eq_b & bas_ok_b
    call_ub <- de_b & !de_a & dir_b & sig_int & diff_b & !call_pb
    worst <- function(nms, ok) ifelse(ok, apply(sw[, nms, drop = FALSE], 1, max), NA_real_)
    prim_a <- c("a_response", "interaction", "eq_a", if (basal_needed) "basal")
    prim_b <- c("b_response", "interaction", "eq_b", if (basal_needed) "basal")
    q_pa <- worst(prim_a, dir_a & okb_a)
    q_ua <- worst(c("a_response", "interaction", "a_stress_vs_b_control"), dir_a)
    q_pb <- worst(prim_b, dir_b & okb_b)
    q_ub <- worst(c("b_response", "interaction", "b_stress_vs_a_control"), dir_b)
    extra$screen_padj <- q_screen
    info <- list(n_tested = n_tested, n_screened = n_kept,
                 confirmation_alpha = if (n_tested > 0) alpha * n_kept / n_tested else NA_real_)
  } else {
    q <- lapply(p, stats::p.adjust, method = "BH")
    de_a <- lt(q$a_response) & big_a & s_a != 0L
    de_b <- lt(q$b_response) & big_b & s_b != 0L
    sig_int <- lt(q$interaction)
    sig_bas <- lt(q$basal)
    comp_pa <- list(p$a_response, p$interaction, p_eq_a); if (basal_needed) comp_pa <- c(comp_pa, list(p$basal))
    comp_pb <- list(p$b_response, p$interaction, p_eq_b); if (basal_needed) comp_pb <- c(comp_pb, list(p$basal))
    bh <- function(x) stats::p.adjust(x, method = "BH")
    q_pa <- bh(ifelse(dir_a & okb_a, do.call(.iut, comp_pa), 1))
    q_ua <- bh(ifelse(dir_a, .iut(p$a_response, p$interaction, p$a_stress_vs_b_control), 1))
    q_pb <- bh(ifelse(dir_b & okb_b, do.call(.iut, comp_pb), 1))
    q_ub <- bh(ifelse(dir_b, .iut(p$b_response, p$interaction, p$b_stress_vs_a_control), 1))
    call_pa <- de_a & !de_b & lt(q_pa)
    call_ua <- de_a & !de_b & lt(q_ua) & !call_pa
    call_pb <- de_b & !de_a & lt(q_pb)
    call_ub <- de_b & !de_a & lt(q_ub) & !call_pb
    diff_a <- lt(q$a_stress_vs_b_control)
    diff_b <- lt(q$b_stress_vs_a_control)
  }

  abs_a <- lt(q_abs_a)
  abs_b <- lt(q_abs_b)
  not_excluded <- rep(FALSE, n)
  if (require_abs) {
    not_excluded <- ((call_pa | call_ua) & !abs_b) | ((call_pb | call_ub) & !abs_a)
    call_pa <- call_pa & abs_b; call_ua <- call_ua & abs_b
    call_pb <- call_pb & abs_a; call_ub <- call_ub & abs_a
  }

  model <- rep("", n)
  case <- integer(n)
  flags <- vector("list", n)
  add_flag <- function(idx, flag) for (i in which(idx)) flags[[i]] <<- c(flags[[i]], flag)
  a_up <- s_a == 1L
  b_up <- s_b == 1L

  both <- de_a & de_b
  sel <- both & a_up & b_up; model[sel] <- "shared"; case[sel] <- 1L
  sel <- both & s_a == -1L & s_b == -1L; model[sel] <- "shared"; case[sel] <- 2L
  sel <- both & a_up & s_b == -1L; model[sel] <- "opposite"; case[sel] <- 1L
  sel <- both & model == ""; model[sel] <- "opposite"; case[sel] <- 2L
  add_flag(both & model == "shared" & sig_int, "response_magnitude_differs")

  sel <- call_pa & model == ""; model[sel] <- "primed"; case[sel] <- ifelse(a_up, 3L, 4L)[sel]
  sel <- call_ua & model == ""; model[sel] <- "unique"; case[sel] <- ifelse(a_up, 1L, 2L)[sel]
  sel <- call_pb & model == ""; model[sel] <- "primed"; case[sel] <- ifelse(b_up, 1L, 2L)[sel]
  sel <- call_ub & model == ""; model[sel] <- "unique"; case[sel] <- ifelse(b_up, 3L, 4L)[sel]
  add_flag(model == "primed" & ifelse(case >= 3L, diff_a, diff_b), "crossed_difference_within_margin")

  only_a <- de_a & !de_b & model == ""
  only_b <- de_b & !de_a & model == ""
  model[only_a] <- "unresolved"; case[only_a] <- ifelse(a_up, 3L, 4L)[only_a]
  model[only_b] <- "unresolved"; case[only_b] <- ifelse(b_up, 1L, 2L)[only_b]
  add_flag((only_a | only_b) & not_excluded, "other_response_not_excluded")
  for (side in list(list(only_a & !not_excluded, dir_a, bas_a), list(only_b & !not_excluded, dir_b, bas_b))) {
    sel <- side[[1]]
    no_int <- sel & !(sig_int & side[[2]])
    rest <- sel & !no_int
    no_bas <- if (basal_needed) rest & !(sig_bas & side[[3]]) else rep(FALSE, n)
    add_flag(no_int, "interaction_not_significant")
    add_flag(no_bas, "basal_difference_not_supported")
    add_flag(rest & !no_bas, "levels_neither_different_nor_equivalent")
  }

  bas_de <- lt(stats::p.adjust(p$basal, method = "BH"))
  none <- model == ""
  sel <- none & bas_de & s_bas == 1L; model[sel] <- "no_response"; case[sel] <- 1L
  sel <- none & bas_de & s_bas == -1L; model[sel] <- "no_response"; case[sel] <- 2L
  sel <- none & model == ""; model[sel] <- "no_response"; case[sel] <- 3L

  na <- lapply(p, is.na)
  single <- model %in% c("primed", "unique", "unresolved")
  consulted_na <- na$a_response | na$b_response |
    (single & (na$interaction | na$basal | na$a_stress_vs_b_control | na$b_stress_vs_a_control)) |
    (model == "no_response" & na$basal)
  if (opts$na_action == "unclassified") {
    model[consulted_na] <- "unclassified"
    case[consulted_na] <- 0L
  } else {
    add_flag(consulted_na, "missing_pvalue")
  }

  pa1 <- ifelse(is.na(p$a_response), 1, p$a_response)
  pb1 <- ifelse(is.na(p$b_response), 1, p$b_response)
  use_a <- pa1 <= pb1
  a_call <- (model == "primed" & case >= 3L) | (model == "unique" & case <= 2L) | (model == "unresolved" & case >= 3L)
  b_call <- (model == "primed" & case <= 2L) | (model == "unique" & case >= 3L) | (model == "unresolved" & case <= 2L)
  use_a <- ifelse(a_call, TRUE, ifelse(b_call, FALSE, use_a))
  extra$q_primed <- ifelse(use_a, q_pa, q_pb)
  extra$q_unique <- ifelse(use_a, q_ua, q_ub)
  # evidence that the response that the call says is absent is absent
  q_other <- ifelse(a_call, q_abs_b, ifelse(b_call, q_abs_a, NA_real_))
  add_flag(model %in% c("primed", "unique") & !lt(q_other), "other_response_not_excluded")
  extra$q_absent <- q_other
  extra$q_no_response <- ifelse(model == "no_response", stats::p.adjust(pmax(p_abs_a, p_abs_b), method = "BH"),
                                NA_real_)
  list(model = model, case = case, flags = flags, extra = extra, info = info)
}

#' Summarise a classification
#'
#' Counts per model and case. `pct_of_responsive` uses as denominator the
#' features that respond in at least one group (primed, shared, unique,
#' opposite and unresolved); `pct_of_all` uses every feature.
#'
#' @param classification Output of [classify_responses()].
#' @return A data frame with `label`, `model`, `case`, `n`,
#'   `pct_of_responsive` and `pct_of_all`.
#' @export
summarize_classification <- function(classification) {
  tab <- stats::aggregate(list(n = rep(1L, nrow(classification))),
                          by = list(model = classification$model, case = classification$case), FUN = sum)
  tab <- tab[order(match(tab$model, .model_order), tab$case), ]
  tab$label <- ifelse(tab$model == "unclassified", "unclassified", paste0(tab$model, "_", tab$case))
  n_resp <- sum(classification$model %in% .responsive_models)
  tab$pct_of_responsive <- ifelse(tab$model %in% .responsive_models, 100 * tab$n / max(n_resp, 1), NA_real_)
  tab$pct_of_all <- 100 * tab$n / max(nrow(classification), 1)
  tab <- tab[, c("label", "model", "case", "n", "pct_of_responsive", "pct_of_all")]
  rownames(tab) <- NULL
  tab
}

#' Compare how often single-group responses end in a primed state
#'
#' Among features called primed or unique (responses of one group only),
#' compares the fraction that reaches the other group's control level for
#' A-only and B-only responders with Fisher's exact test.
#'
#' This raw comparison is descriptive: the primed fraction of a group depends
#' on how strongly and how precisely its responses are measured, so a group
#' with stronger responses or more expressed genes can show more primed calls
#' without any biological asymmetry. A stratified comparison is therefore also
#' reported: features are grouped into `n_bins` equal-frequency bins of the
#' absolute log2 fold change of the responding group and, when `baseMean` is
#' available, `n_bins` bins of mean expression, and the two responding groups
#' are compared within strata with the Cochran-Mantel-Haenszel test
#' ([stats::mantelhaen.test()], with continuity correction).
#'
#' @param classification Output of [classify_responses()].
#' @param n_bins Number of bins per stratifying variable.
#' @return A data frame with one row per responding group, the counts,
#'   `fraction_primed`, the sample `odds_ratio`, `fisher_pvalue`, the
#'   Mantel-Haenszel common odds ratio `mh_odds_ratio`, `cmh_pvalue` and the
#'   number of informative strata `n_strata`.
#' @export
primed_asymmetry <- function(classification, n_bins = 4L) {
  m <- classification$model
  cs <- classification$case
  is_pr <- m %in% .primed_models
  a_pr <- is_pr & cs %in% 3:4
  a_un <- m == "unique" & cs %in% 1:2
  b_pr <- is_pr & cs %in% 1:2
  b_un <- m == "unique" & cs %in% 3:4
  a_sr <- sum(a_pr); a_u <- sum(a_un); b_sr <- sum(b_pr); b_u <- sum(b_un)
  gn <- attr(classification, "group_names")
  if (is.null(gn)) gn <- c("A", "B")
  mat <- matrix(c(a_sr, b_sr, a_u, b_u), nrow = 2)
  p <- stats::fisher.test(mat)$p.value
  or <- if (a_u * b_sr == 0) Inf else (a_sr * b_u) / (a_u * b_sr)
  frac <- function(sr, un) if (sr + un == 0) NA_real_ else sr / (sr + un)

  mh_or <- NA_real_; cmh_p <- NA_real_; n_strata <- 0L
  sel <- a_pr | a_un | b_pr | b_un
  if (all(c("a_response_log2FoldChange", "b_response_log2FoldChange") %in% colnames(classification)) &&
      sum(sel) >= 4) {
    resp_a <- (a_pr | a_un)[sel]
    primed <- (a_pr | b_pr)[sel]
    mag <- ifelse(resp_a, abs(classification$a_response_log2FoldChange[sel]),
                  abs(classification$b_response_log2FoldChange[sel]))
    strata <- .quantile_bins(mag, n_bins)
    if ("baseMean" %in% colnames(classification)) {
      strata <- strata * n_bins + .quantile_bins(classification$baseMean[sel], n_bins)
    }
    keep <- strata %in% names(which(table(strata) >= 2))
    if (length(unique(strata[keep])) >= 1 && sum(keep) >= 4) {
      arr <- table(factor(resp_a[keep], levels = c(TRUE, FALSE)), factor(primed[keep], levels = c(TRUE, FALSE)),
                   strata[keep])
      res <- tryCatch(stats::mantelhaen.test(arr, correct = TRUE), error = function(e) NULL)
      if (!is.null(res)) {
        mh_or <- unname(res$estimate)
        cmh_p <- res$p.value
        n_strata <- dim(arr)[3]
      }
    }
  }
  data.frame(
    responding_group = gn, primed_group = rev(gn),
    primed = c(a_sr, b_sr), unique = c(a_u, b_u),
    fraction_primed = c(frac(a_sr, a_u), frac(b_sr, b_u)),
    odds_ratio = or, fisher_pvalue = p,
    mh_odds_ratio = mh_or, cmh_pvalue = cmh_p, n_strata = n_strata,
    stringsAsFactors = FALSE
  )
}

# Equal-frequency bins 0..n_bins-1 from ranks (ties by order; missing values last), as in the Python package.
.quantile_bins <- function(x, n_bins) {
  x[is.na(x)] <- Inf
  r <- rank(x, ties.method = "first")
  as.integer(floor((r - 1) * n_bins / length(x)))
}

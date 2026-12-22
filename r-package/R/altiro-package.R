#' altiro: Analysis of Latent Transcriptional Induction and Response Outcomes (ALTIRO)
#'
#' Classifies orthologs (cross-species) or genes (within species) into
#' primed (called stress-ready in the original publication), shared, unique,
#' opposite and no-response models from six
#' differential-expression contrasts between two groups (species, genotypes,
#' cell lines) under control and stress conditions. The default `"evidence"`
#' rules require positive evidence for each part of a call (group-by-treatment
#' interaction, basal difference, equivalence test) with stage-wise control of
#' the false discovery rate; the `"lenient"` preset reproduces the
#' classification rules of Contreras-Riquelme et al. (2025)
#' \doi{10.1371/journal.pone.0324724}.
#'
#' Main functions:
#' * [altiro()] - counts to classification in one call.
#' * [run_contrasts()] - DESeq2 fit and the six contrasts.
#' * [classify_responses()] - the classification rules.
#' * [summarize_classification()], [primed_asymmetry()] - summaries.
#' * [reciprocal_best_hits()], [merge_ortholog_counts()], [ortholog_lengths()] - cross-species input.
#' * [plot_model_patterns()], [plot_summary()] - figures.
#'
#' @keywords internal
"_PACKAGE"

# altiro 0.7.1

* **Evidence for the absence of a response.** The labels `unique`, `primed` and `no_response`
  state that a response was not detected. With the `evidence` preset the classification now also
  reports whether that absence is shown, with two one-sided tests of the response contrast against
  zero within `equivalence_margin` (Benjamini-Hochberg across features): `q_absent` gives it for the
  other group of a single-group call, `q_no_response` for both groups of a `no_response` call, and
  primed and unique calls where it is not shown carry the flag `other_response_not_excluded`.
  Labels are unchanged.
* New option `require_absent_response` (default `FALSE`; command line `--require-absent-response`).
  With `TRUE`, primed and unique calls also require that the absence of the other group's response
  is shown, and calls that lack it are `unresolved` with the flag `other_response_not_excluded`.
  It needs `lfcSE` in the response contrasts.

# altiro 0.7.0

* **New default preset `evidence`.** Every part of a call now needs positive evidence. A response
  specific to one group needs a significant group-by-treatment interaction; a primed call also
  needs a significant basal difference in the direction implied by the case and equivalence
  (two one-sided tests, margin `equivalence_margin = 1`, twofold) between the responding group under
  stress and the other group's control; a unique call needs that crossed contrast to differ.
  Single-group responses without that evidence are `unresolved`, with a flag naming what is
  missing (`interaction_not_significant`, `basal_difference_not_supported`,
  `levels_neither_different_nor_equivalent`). The published rules stay available unchanged as
  `preset = "lenient"` (and `"strict"`); pass it explicitly to reproduce earlier results.
* Error control of the new rules is stage-wise (`multiplicity = "stagewise"`, after stageR,
  Van den Berge et al. 2017): a screening stage on the Simes combination of the two response
  p-values, then Holm's method within each feature at `alpha * R / G`. `multiplicity = "joint_bh"`
  (intersection-union tests adjusted with Benjamini-Hochberg) is the conservative alternative.
  The rules use raw p-values, so independent filtering no longer leaves features unclassified.
* `run_contrasts()` returns a sixth contrast, `interaction`, (B stress - B control) - (A stress - A
  control), from the same `~ cell` fit. `read_contrasts()` gains `pvalue_col` and reads an optional
  interaction table; the command line gains `classify --interaction` and `--pvalue-col`.
* The classification table gains `baseMean`, `<key>_pvalue`, `screen_padj`, `q_primed` and
  `q_unique`; with the `evidence` preset it carries `n_tested`, `n_screened` and
  `confirmation_alpha` as attributes.
* `primed_asymmetry()` adds a Cochran-Mantel-Haenszel test stratified by response size and mean
  expression (`mh_odds_ratio`, `cmh_pvalue`, `n_strata`), and both tests are described as
  descriptive.
* Cross-species designs: R `run_contrasts()` and `altiro()` gain `lengths`, which enter DESeq2 as
  normalization factors (`normMatrix`, as tximport does). New `ortholog_lengths()` (R and Python).
  `merge_ortholog_counts(length_normalize = TRUE)` (`round(E / L)`) is deprecated and warns.
* Model descriptions of `no_response` and `unresolved` are reworded ("No response detected";
  "evidence insufficient to call it primed or unique").
* A zero fold change no longer counts as a response under the `evidence` rules.

# altiro 0.6.5

* Documented the source and terms of use of the bundled example data
  (`DATA_SOURCES.md`, installed with both packages, plus the README, the
  manual and `?list_examples`). The data come from NCBI GEO (GSE167342 and
  GSE283381), are not covered by the MIT license of the code, and should be
  cited through the original studies. No code changes.

# altiro 0.6.4

* The default preset `paper` is renamed `lenient`, a name that describes what it does (equal
  levels mean "not significantly different", missing adjusted p-values count as not DE) instead
  of where it came from. `preset = "paper"` still works and gives a deprecation warning
  (`FutureWarning` in Python). Labels and results are unchanged.

# altiro 0.6.3

* Documentation and messages call the classification "classification rules" instead of
  "decision tree", to avoid confusion with the machine-learning algorithm. The description of
  `unclassified` features changes accordingly; labels and results are unchanged.
* Manual: new subsection on the significance threshold `alpha` (Python, R and command line,
  re-classification without refitting, effect on primed calls).

# altiro 0.6.2

* `altiro classify` (command line) gains `--lfc-col`, `--padj-col` and `--se-col`, so contrast tables
  from edgeR (`logFC`, `FDR`) or limma (`logFC`, `adj.P.Val`) are read directly.
* Manual: the section on precomputed contrasts now shows complete edgeR and limma-voom workflows in R,
  the Python and command-line equivalents, and the column names of each tool.

# altiro 0.6.1

* Manual: new subsection on the optional length correction of `merge_ortholog_counts()`
  (how to pass `lengths_a`/`lengths_b`, integer output, caveats for DESeq2).
* Tests now check that length-normalised matrices stay integer in Python and R.

# altiro 0.6.0

* The package is renamed from `orthoresponse` to `altiro` (ALTIRO, Analysis of Latent Transcriptional Induction and Response Outcomes).
  R: `orthoresponse()` is now `altiro()` and `save_orthoresponse()` is `save_altiro()`.
  Python: `import altiro`, `run_orthoresponse()` is now `run_altiro()`, `OrthoResponseResult` is `AltiroResult`,
  and the command line tool is `altiro`. Results, options and file formats are unchanged.
* The GitHub repository moves to `Cold7/altiro`.

# altiro 0.5.1

* `altiro()` / `run_altiro()` gain `group_names` to set display names of groups A and B independently of the sample-table values; the CLI option `run --group-names` now works.
* Manual: new section on customizing names and labels.

# altiro 0.5.0

* The stress-ready model is now called **primed** (`primed_1` ... `primed_4`), a neutral name for any treatment, organism or group. The classification is unchanged.
* `classify_responses(label_style = "stress_ready")` (and the Python/CLI equivalents) returns the old names.
* `primed_asymmetry()` columns are now `primed` and `fraction_primed`; `plot_model_patterns()` uses the row label "Primed" and the key `primed` in `model_labels` (the old key `stress_ready` is still accepted).

# altiro 0.4.1

* Python: `print(res)` shows the same summary as `print(res)` in R, including the stress-ready asymmetry line with its Fisher p-value; the command line prints it too. New `format_asymmetry()`.

# altiro 0.4.0

* `save_altiro()` (R) and `AltiroResult.save()` (Python) also save the figures `model_patterns` and `model_summary` (PNG and PDF) by default; options `plots`, `condition_labels`, `model_labels`, `group_names`, `title`, `formats`.
* New `save_plots()` in both languages; Python CLI options `--condition-labels`, `--plot-formats`, `--no-plots`.
* `plot_summary()` (R) leaves room for the value labels.

# altiro 0.3.0

* New bundled example `ovarian_brequinar` (GEO GSE283381): OVCAR5 cisplatin-sensitive vs -resistant cells, vehicle vs brequinar, raw HTSeq counts deposited by the authors. It replaces the GSE232890 example.
* README documents where the example files are and how to load them from the package or from file paths.

# altiro 0.2.0

* Example data bundled with the package: rice salt stress, GEO GSE167342 (`load_example()`, `example_files()`, `export_example()`, `list_examples()`; Python CLI: `altiro example`).

# altiro 0.1.0

* First release: decision tree of Contreras-Riquelme et al. (2025) (`preset = "paper"`), strict options (missing values, basal difference, equivalence test), DESeq2 wrapper, reciprocal best hits, ortholog count merging, summaries and plots.
* `plot_model_patterns()` accepts custom `condition_labels` (default `c("C", "S")`) and `title`.
* `plot_model_patterns()` accepts custom row labels (`model_labels`) and draws shared and opposite responses in the first and fourth columns.

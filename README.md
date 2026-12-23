# ALTIRO

**A**nalysis of **L**atent **T**ranscriptional **I**nduction and **R**esponse **O**utcomes
(package name `altiro`, formerly `orthoresponse`).

Classify genes or ortholog pairs into **expression response models** in a
2 x 2 design: two groups (species, genotypes, cultivars, cell lines) measured
under a control and a stress condition.

![Expression models](docs/figures/model_patterns.png)

| model | meaning |
|---|---|
| **primed** (1-4) | one group responds and reaches the *constitutive* level of the other group, which is therefore primed |
| **shared** (1-2) | both groups respond in the same direction |
| **unique** (1-4) | only one group responds, beyond the other group's control level |
| **opposite** (1-2) | both respond, in opposite directions |
| **no response** (1-3) | neither responds (basal level higher, lower or equal) |

*Primed* features are called *stress-ready* in the original publication;
`label_style="stress_ready"` returns the old label names.

The default rules (preset `evidence`, since 0.7.0) require positive evidence
for every part of a call: a response specific to one group needs a
significant group-by-treatment interaction, a primed call also needs a basal
difference in the expected direction and an equivalence test (TOST, twofold
margin) showing that the responding group reaches the other group's control
level, and errors are controlled with a stage-wise procedure (as in stageR).
Single-group responses without that evidence are reported as `unresolved`.
Since 0.7.1 the output also tests whether the responses that a call reports
as not detected are absent (`q_absent`, `q_no_response`), and
`require_absent_response=True` makes that absence a condition of primed and
unique calls.
The `lenient` preset reproduces exactly the classification rules of
Contreras-Riquelme *et al.* (2025) *PLoS One* 20(5): e0324724
([doi:10.1371/journal.pone.0324724](https://doi.org/10.1371/journal.pone.0324724)).

The same functionality is available in **Python** and **R** with the same
function names; both give identical classifications for identical inputs.

## Installation

**Python** (>= 3.9)

```bash
pip install "altiro[all] @ git+https://github.com/Cold7/altiro.git#subdirectory=python"
```

**R** (>= 4.1)

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install("DESeq2")
remotes::install_github("Cold7/altiro", subdir = "r-package", build_vignettes = TRUE)
```

## Example data

Two real data sets are included, both with raw counts deposited by the authors
in GEO and 3 replicates per group:

| name | data set | group A vs group B | control vs stress | size |
|---|---|---|---|---|
| `rice_salt` | GEO GSE167342, rice leaves | PL12 (salt-sensitive) vs IL22 (*Saltol* introgression line, tolerant) | Control vs Salt (24 h, 80 mM NaCl) | 36,844 genes x 12 samples |
| `ovarian_brequinar` | GEO GSE283381, OVCAR5 ovarian cancer cells | CisS (cisplatin-sensitive) vs CisR (cisplatin-resistant) | Vehicle vs Brequinar (DHODH inhibitor) | 59,453 genes x 12 samples |

### Data sources and terms of use

The example data are redistributed from NCBI GEO and are **not** covered by
the MIT license of altiro, which applies to the code only. GEO places no
restrictions on the use or distribution of its data, but the original
submitters may claim rights over them, so their terms apply
([GEO disclaimer](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html)).
If you use these data, please cite the original studies:

* `rice_salt`: GEO [GSE167342](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167342), submitted by M. Bundó (CRAG, Barcelona). Bundó M, Martín-Cardoso H, Pesenti M, Gómez-Ariza J, Castillo L, Frouin J, Serrat X, Nogués S, Courtois B, Grenier C, Sacchi GA, San Segundo B (2022). Integrative approach for precise genotyping and transcriptomics of salt tolerant introgression rice lines. *Frontiers in Plant Science* 12: 797141. https://doi.org/10.3389/fpls.2021.797141
* `ovarian_brequinar`: GEO [GSE283381](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283381), submitted by D. Matei (Northwestern University, Chicago). Cardenas H, Wang Y, Zhao G, Hao DX, Isac AM, Hernandez V, Kim U, Qiang W, Zhang HF, Matei D (2026). Metabolic dependency on de novo pyrimidine synthesis is a targetable vulnerability in platinum-resistant ovarian cancer. *Cancer Research* 86(2): 387-401. https://doi.org/10.1158/0008-5472.CAN-25-0043

The same note is in [`DATA_SOURCES.md`](DATA_SOURCES.md) and is installed
with both packages.

### Where the files are

They are bundled inside the packages, not in `examples/`:

| file | in this repository (Python copy; the R copy is identical) | after installing |
|---|---|---|
| rice counts | `python/src/altiro/data/rice_GSE167342_counts.tsv.gz` | Python: `alt.example_files("rice_salt")["counts"]`; R: `example_files("rice_salt")[["counts"]]` |
| rice samples | `python/src/altiro/data/rice_GSE167342_samples.tsv` | Python: `alt.example_files("rice_salt")["samples"]`; R: `example_files("rice_salt")[["samples"]]` |
| ovarian counts | `python/src/altiro/data/ovarian_GSE283381_counts.tsv.gz` | Python: `alt.example_files("ovarian_brequinar")["counts"]`; R: `example_files("ovarian_brequinar")[["counts"]]` |
| ovarian samples | `python/src/altiro/data/ovarian_GSE283381_samples.tsv` | Python: `alt.example_files("ovarian_brequinar")["samples"]`; R: `example_files("ovarian_brequinar")[["samples"]]` |

The R copies are in `r-package/inst/extdata/` with the same file names. Count
files are tab-separated and gzip-compressed (genes in rows, samples in
columns); pandas and R read them directly. Each sample table maps every column
to its group and condition, for example (rice):

```text
sample  line  treatment  geo_sample  title
S40     PL12  Control    GSM5102551  Control-PL12-1
S52     IL22  Control    GSM5102554  Control-IL22-1
S58     PL12  Salt       GSM5102557  Salt-PL12-1
S70     IL22  Salt       GSM5102560  Salt-IL22-1
...     (12 rows)
```

### Loading them

**Option 1: from the installed package** (no paths needed; use `"ovarian_brequinar"` for the second data set)

```python
import altiro as alt
ex = alt.load_example("rice_salt")              # ex.counts, ex.samples, ex.params
res = alt.run_altiro(ex.counts, ex.samples, **ex.params)
print(res)                                      # summary + asymmetry test
```

```r
library(altiro)
ex <- load_example("rice_salt")                  # ex$counts, ex$samples, ex$params
res <- do.call(altiro, c(list(ex$counts, ex$samples), ex$params))
res
```

**Option 2: from the files of a cloned repository** (paths relative to the repository root)

```python
import pandas as pd
import altiro as alt

counts  = pd.read_csv("python/src/altiro/data/rice_GSE167342_counts.tsv.gz", sep="\t", index_col=0)
samples = pd.read_csv("python/src/altiro/data/rice_GSE167342_samples.tsv", sep="\t", index_col=0)

res = alt.run_altiro(counts, samples, group_col="line", condition_col="treatment",
                     group_a="PL12", group_b="IL22", control="Control", stress="Salt")
```

```r
library(altiro)
counts  <- as.matrix(read.delim("r-package/inst/extdata/rice_GSE167342_counts.tsv.gz",
                                row.names = 1, check.names = FALSE))
samples <- read.delim("r-package/inst/extdata/rice_GSE167342_samples.tsv", row.names = 1)

res <- altiro(counts, samples, group_col = "line", condition_col = "treatment",
              group_a = "PL12", group_b = "IL22", control = "Control", stress = "Salt")
```

For the ovarian data set, read `ovarian_GSE283381_counts.tsv.gz` and
`ovarian_GSE283381_samples.tsv` the same way and use `group_a="CisS"`,
`group_b="CisR"`, `control="Vehicle"`, `stress="Brequinar"`.

**Option 3: copy them to your own folder** and use them as a template for your data:
`altiro example --out my_folder` (command line; add `--name ovarian_brequinar`
for the second set), `alt.export_example("my_folder")` (Python) or
`export_example("my_folder")` (R). This writes `my_folder/counts.tsv.gz` and
`my_folder/samples.tsv`.

The values in `line` and `treatment` are exactly what you pass as
`group_a`/`group_b` and `control`/`stress` (case-sensitive), and the sample
table must be tab-separated.

## Quick start

```python
import pandas as pd, altiro as alt

counts  = pd.read_csv("counts.tsv",  sep="\t", index_col=0)   # raw counts, genes x samples
samples = pd.read_csv("samples.tsv", sep="\t", index_col=0)   # columns: line, treatment

res = alt.run_altiro(counts, samples, group_col="line", condition_col="treatment",
                     group_a="sensitive", group_b="tolerant",
                     control="control", stress="drought")
print(res)           # summary table + asymmetry test (same output as R)
res.save("results")  # tables + figures (model_patterns, model_summary; PNG and PDF)
```

```r
library(altiro)
res <- altiro(counts, samples, group_col = "line", condition_col = "treatment",
              group_a = "sensitive", group_b = "tolerant",
              control = "control", stress = "drought")
res
save_altiro(res, "results")   # tables + figures
```

```bash
altiro run --counts counts.tsv --samples samples.tsv --group-col line \
  --condition-col treatment --group-a sensitive --group-b tolerant \
  --control control --stress drought --out results
```

Already have differential-expression results? Pass the six contrasts
(including the interaction) to `classify_responses()`, or the five of the
published rules with `preset="lenient"`. Working with two species? Use
`reciprocal_best_hits()` and `merge_ortholog_counts()` first, and in R give
the ortholog lengths to the model with `lengths = ortholog_lengths(...)`.

## Documentation

* **[User manual (PDF)](docs/altiro_manual.pdf)**: illustrated manual with diagrams,
  figures and worked examples (LaTeX source in `docs/latex/`, build with
  `latexmk -xelatex altiro_manual.tex`).
* **[User manual (Markdown)](docs/manual.md)**: concepts, input formats, classification rules,
  options, outputs, cross-species workflow, worked examples, caveats.
* R vignette: `vignette("altiro")`.
* Worked examples with public, already-counted data (no alignment needed):
  * [`examples/rice_salt_GSE167342`](examples/rice_salt_GSE167342): rice,
    salt-sensitive PL12 vs salt-tolerant *Saltol* introgression line IL22.
  * [`examples/ovarian_brequinar_GSE283381`](examples/ovarian_brequinar_GSE283381):
    human ovarian cancer cells, cisplatin-resistant vs sensitive, vehicle vs brequinar.

## Repository layout

```text
python/        Python package (pip-installable, src layout, pytest suite)
r-package/     R package (roxygen2 docs, testthat suite, vignette)
docs/          user manual and figures
examples/      runnable examples in both languages
benchmarks/    simulation benchmark and timing scripts of the manuscript
tools/         maintenance scripts (shared test fixture)
```

## Citation

If you use altiro, please cite it using the metadata in
[`CITATION.cff`](CITATION.cff) (GitHub's *Cite this repository* button).

## License

The code is released under the MIT license, see [LICENSE](LICENSE). The
bundled example data keep the terms of their original submitters, see
[`DATA_SOURCES.md`](DATA_SOURCES.md).

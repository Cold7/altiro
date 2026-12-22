"""Rice salt stress: salt-sensitive PL12 (group A) vs salt-tolerant Saltol introgression line IL22 (group B).

Data: GEO GSE167342 (leaves, control vs 24 h 80 mM NaCl, 3 replicates), bundled with the package.
Requires: pip install "altiro[all]"
Run from this folder:  python run_python.py
"""

from pathlib import Path

import altiro as alt

HERE = Path(__file__).parent


def main():
    ex = alt.load_example("rice_salt")        # counts: 36,844 genes x 12 samples (S40 ... S72)
    print(ex.samples[["line", "treatment"]])

    # ex.params = group_col="line", condition_col="treatment", group_a="PL12", group_b="IL22",
    #             control="Control", stress="Salt"
    res = alt.run_altiro(ex.counts, ex.samples, **ex.params)
    # tables + figures (model_patterns.png/pdf, model_summary.png/pdf)
    out = res.save(HERE / "results_python", condition_labels=("Ctrl", "NaCl"))

    print(res.summary.to_string(index=False, float_format=lambda x: f"{x:.1f}"))
    print("\nPrimed-state asymmetry among single-group responders:")
    print(res.asymmetry.to_string(index=False))

    # Same contrasts, published rules (lenient) and their stricter variant
    names = ("PL12", "IL22")
    lenient = alt.classify_responses(res.contrasts, preset="lenient", group_names=names)
    strict = alt.classify_responses(res.contrasts, preset="strict", group_names=names)
    print("\nPrimed genes, evidence (default) / lenient / strict:",
          int((res.classification.model == "primed").sum()), "/",
          int((lenient.model == "primed").sum()), "/", int((strict.model == "primed").sum()))

    # Genes for which the tolerant line is primed (IL22 constitutively at the salt-induced level of PL12)
    primed = res.classification.query("label == 'primed_3'")
    top = primed.sort_values("a_response_log2FoldChange", ascending=False).head(15)
    top[["a_response_log2FoldChange", "a_response_padj", "basal_log2FoldChange"]].to_csv(
        out / "top_primed_3.tsv", sep="\t")

    print(f"\nResults in {out}/")


if __name__ == "__main__":
    main()

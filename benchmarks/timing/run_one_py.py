"""Time one complete altiro analysis in Python (called by time_altiro.py).

Usage: python run_one_py.py <counts.tsv.gz> <samples.tsv> <out.json>
Runs run_altiro() (PyDESeq2 contrasts and classification with the default rules) on one core
and then the classification alone, and writes both wall times and the number of genes tested.
The example data sets of altiro (columns line and treatment) are recognized by their labels.
"""
import json, sys, time
import warnings; warnings.filterwarnings("ignore")
import pandas as pd
import altiro as alt
counts = pd.read_csv(sys.argv[1], sep="\t", index_col=0)
samples = pd.read_csv(sys.argv[2], sep="\t", index_col=0)
p = dict(group_col="group", condition_col="condition", group_a="A", group_b="B", control="control", stress="stress")
if "line" in samples.columns:
    g = samples["line"].unique().tolist(); t = samples["treatment"].unique().tolist()
    a, b = ("PL12", "IL22") if "PL12" in g else ("CisS", "CisR")
    c, s = ("Control", "Salt") if "Salt" in t else ("Vehicle", "Brequinar")
    p = dict(group_col="line", condition_col="treatment", group_a=a, group_b=b, control=c, stress=s)
t0 = time.perf_counter()
res = alt.run_altiro(counts, samples, n_cpus=1, **p)
t1 = time.perf_counter()
alt.classify_responses(res.contrasts)
t2 = time.perf_counter()
json.dump({"seconds_workflow": t1 - t0, "seconds_classification": t2 - t1,
           "features_tested": int(len(res.classification))}, open(sys.argv[3], "w"))

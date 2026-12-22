import numpy as np
import pandas as pd
import pytest

from altiro import CONTRAST_KEYS, INTERACTION_KEY, adjust_bh


def random_contrasts(n=2000, seed=0, na_frac=0.05, interaction=True):
    """Random contrast tables that visit every branch of the classification rules.

    The five contrasts of the published rules keep the values of versions before
    0.7.0; raw p-values (``pvalue``, missing less often than ``padj``, as with
    independent filtering) and the ``interaction`` table come from a second
    generator so that adding them changed nothing else.
    """
    rng = np.random.default_rng(seed)
    idx = [f"ortholog_{i}" for i in range(n)]
    tables = {}
    for key in CONTRAST_KEYS:
        padj = rng.choice([0.001, 0.01, 0.049, 0.05, 0.2, 0.9], size=n)
        lfc = rng.normal(0, 1.5, size=n)
        lfc[rng.random(n) < 0.03] = 0.0           # exact zero fold changes
        lfc[rng.random(n) < 0.03] = rng.choice([0.004, -0.004, 0.006, -0.006], size=1)[0]
        padj[rng.random(n) < na_frac] = np.nan     # independent filtering / outliers
        se = rng.uniform(0.05, 1.0, size=n)
        tables[key] = pd.DataFrame({"baseMean": rng.uniform(5, 5000, n), "log2FoldChange": lfc,
                                    "lfcSE": se, "padj": padj}, index=pd.Index(idx, name="feature"))
    rng2 = np.random.default_rng(seed + 1000)
    pv_choices = [1e-8, 1e-5, 1e-3, 0.01, 0.04, 0.2, 0.7]
    for key in CONTRAST_KEYS:
        pv = rng2.choice(pv_choices, size=n)
        pv[rng2.random(n) < na_frac / 2] = np.nan
        tables[key]["pvalue"] = pv
    if interaction:
        pv = rng2.choice(pv_choices, size=n)
        pv[rng2.random(n) < na_frac / 2] = np.nan
        lfc = tables["b_response"]["log2FoldChange"].to_numpy() - tables["a_response"]["log2FoldChange"].to_numpy()
        flip = rng2.random(n) < 0.1                 # occasionally inconsistent signs
        lfc[flip] = -lfc[flip]
        tables[INTERACTION_KEY] = pd.DataFrame(
            {"baseMean": tables["a_response"]["baseMean"].to_numpy(), "log2FoldChange": lfc,
             "lfcSE": rng2.uniform(0.1, 1.4, size=n), "pvalue": pv, "padj": adjust_bh(pv)},
            index=pd.Index(idx, name="feature"))
    return tables


@pytest.fixture
def contrasts():
    return random_contrasts()

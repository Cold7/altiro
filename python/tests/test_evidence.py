"""Tests of the default ``evidence`` preset (joint rules with stage-wise error control)."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from altiro import ALL_CONTRAST_KEYS, CONTRAST_KEYS, adjust_bh, classify_responses, primed_asymmetry

from conftest import random_contrasts


def _tables(rows):
    """rows: {feature: {key: (pvalue, lfc)}}, lfcSE 0.2 everywhere."""
    out = {}
    for key in ALL_CONTRAST_KEYS:
        p = [rows[f][key][0] for f in rows]
        l = [rows[f][key][1] for f in rows]
        out[key] = pd.DataFrame({"log2FoldChange": l, "lfcSE": 0.2, "pvalue": p, "padj": p}, index=list(rows))
    return out


def _gene(a, b, basal, mb, ma, inter):
    return dict(zip(ALL_CONTRAST_KEYS, (a, b, basal, mb, ma, inter)))


# background of non-responding features so that the screening stage behaves as in real data
BACKGROUND = {f"bg{i}": _gene((0.6, 0.0), (0.7, 0.0), (0.5, 0.0), (0.5, 0.0), (0.5, 0.0), (0.8, 0.0))
              for i in range(20)}


def _label(gene, **kw):
    rows = dict(BACKGROUND, g=gene)
    return classify_responses(_tables(rows), **kw).loc["g"]


def test_evidence_is_default():
    from altiro import DEFAULT_PRESET, classification_options

    assert DEFAULT_PRESET == "evidence"
    o = classification_options()
    assert (o.rules, o.multiplicity, o.equivalence_margin) == ("joint", "stagewise", 1.0)


def test_single_feature_calls():
    s = 1e-12
    # A induced, B flat, B control above A control, A stress ~ B control, interaction negative
    assert _label(_gene((s, 2), (0.6, 0), (s, 2), (s, 2), (0.9, 0.0), (s, -2)))["label"] == "primed_3"
    assert _label(_gene((s, -2), (0.6, 0), (s, -2), (s, -2), (0.9, 0.0), (s, 2)))["label"] == "primed_4"
    # B induced, A flat, B control below A control, B stress ~ A control, interaction positive
    assert _label(_gene((0.6, 0), (s, 2), (s, -2), (0.9, 0.0), (s, 2), (s, 2)))["label"] == "primed_1"
    assert _label(_gene((0.6, 0), (s, -2), (s, 2), (0.9, 0.0), (s, -2), (s, -2)))["label"] == "primed_2"
    # A induced past B's control level: unique
    assert _label(_gene((s, 3), (0.6, 0), (0.5, 0.1), (0.5, 0.1), (s, 3), (s, -3)))["label"] == "unique_1"
    assert _label(_gene((0.6, 0), (s, -3), (0.5, 0.1), (s, -3), (0.5, 0.1), (s, -3)))["label"] == "unique_4"
    # both respond
    g = _label(_gene((s, 2), (s, 4), (0.5, 0), (s, 4), (s, 2), (s, 2)))
    assert g["label"] == "shared_1" and "response_magnitude_differs" in g["flags"]
    assert _label(_gene((s, -2), (s, 2), (0.5, 0), (s, 2), (s, -2), (s, 4)))["label"] == "opposite_2"
    # nothing responds; basal difference splits no_response
    assert _label(_gene((0.6, 0), (0.6, 0), (s, 1), (s, 1), (s, -1), (0.6, 0)))["label"] == "no_response_1"
    assert _label(_gene((0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0)))["label"] == "no_response_3"


def test_unresolved_reasons():
    s = 1e-12
    g = _label(_gene((s, 2), (0.6, 0.5), (s, 2), (s, 2), (0.9, 0.0), (0.3, -1.5)))
    assert g["label"] == "unresolved_3" and g["flags"] == "interaction_not_significant"
    g = _label(_gene((s, 2), (0.6, 0), (0.6, 0.2), (0.6, 0.2), (0.9, 0.0), (s, -2)))
    assert g["label"] == "unresolved_3" and g["flags"] == "basal_difference_not_supported"
    # crossed contrast neither different (p = 0.3) nor within the margin (lfc 0.9, SE 0.2)
    g = _label(_gene((s, 2), (0.6, 0), (s, 1.1), (s, 1.1), (0.3, 0.9), (s, -2)))
    assert g["label"] == "unresolved_3" and g["flags"] == "levels_neither_different_nor_equivalent"


def test_missing_padj_is_not_missing_evidence():
    """Independent filtering sets padj to NA but keeps pvalue: evidence does not need padj."""
    s = 1e-12
    gene = _gene((s, 2), (0.6, 0), (s, 2), (s, 2), (0.9, 0.0), (s, -2))
    tabs = _tables(dict(BACKGROUND, g=gene))
    for key in ALL_CONTRAST_KEYS:
        tabs[key].loc["g", "padj"] = np.nan
    assert classify_responses(tabs).loc["g", "label"] == "primed_3"
    tabs["interaction"].loc["g", "pvalue"] = np.nan
    assert classify_responses(tabs).loc["g", "label"] == "unclassified"


def test_evidence_needs_interaction_and_pvalues(contrasts):
    five = {k: v for k, v in contrasts.items() if k in CONTRAST_KEYS}
    with pytest.raises(KeyError, match="interaction"):
        classify_responses(five)
    nop = {k: v.drop(columns="pvalue") for k, v in contrasts.items()}
    with pytest.raises(KeyError, match="pvalue"):
        classify_responses(nop)
    # the published presets still run on five tables without p-values
    classify_responses({k: v.drop(columns="pvalue") for k, v in five.items()}, preset="lenient")


def _stagewise_oracle(t, alpha=0.05, m=1.0):
    """Feature-by-feature implementation of the stage-wise evidence rules, written independently."""
    idx = t["a_response"].index
    get = lambda k, c: t[k][c].to_numpy(dtype=float)  # noqa: E731
    p = {k: get(k, "pvalue") for k in ALL_CONTRAST_KEYS}
    l = {k: get(k, "log2FoldChange") for k in ALL_CONTRAST_KEYS}
    sg = {k: np.sign(np.round(l[k], 2)) for k in ALL_CONTRAST_KEYS}
    simes = np.minimum(2 * np.minimum(p["a_response"], p["b_response"]), np.maximum(p["a_response"], p["b_response"]))
    q_screen = adjust_bh(simes)
    G = np.sum(~np.isnan(simes))
    R = np.sum(q_screen < alpha)
    q_bas = adjust_bh(p["basal"])

    def tost(key):
        lf, se = get(key, "log2FoldChange"), get(key, "lfcSE")
        return np.maximum(norm.sf((lf + m) / se), norm.cdf((lf - m) / se))

    eqa, eqb = tost("a_stress_vs_b_control"), tost("b_stress_vs_a_control")
    labels = []
    for i in range(len(idx)):
        need_basic = [p["a_response"][i], p["b_response"][i]]
        comps = [p["a_response"][i], p["b_response"][i], p["interaction"][i], p["basal"][i], eqa[i],
                 p["a_stress_vs_b_control"][i], eqb[i], p["b_stress_vs_a_control"][i]]
        if any(np.isnan(need_basic)):
            labels.append("unclassified")
            continue
        conf = [False] * 8
        if q_screen[i] < alpha:
            pv = [1.0 if np.isnan(x) else x for x in comps]
            order = sorted(range(8), key=lambda j: pv[j])
            running = 0.0
            for rank, j in enumerate(order):
                running = max(running, min(1.0, pv[j] * (8 - rank)))
                conf[j] = running * G / R < alpha
        ca, cb, ci, cbas, ea, da, eb, db = conf
        sa, sb, si, sbas = sg["a_response"][i], sg["b_response"][i], sg["interaction"][i], sg["basal"][i]
        ca, cb = ca and sa != 0, cb and sb != 0           # a zero fold change is no response
        single_na = any(np.isnan([p[k][i] for k in ("interaction", "basal", "a_stress_vs_b_control",
                                                       "b_stress_vs_a_control")]))
        if ca and cb:
            if sa > 0:
                lab = "shared_1" if sb > 0 else "opposite_1"
            else:
                lab = "shared_2" if sb < 0 else "opposite_2"
        elif ca:
            if single_na:
                lab = "unclassified"
            elif ci and si == -sa and cbas and sbas == sa and ea:
                lab = "primed_3" if sa > 0 else "primed_4"
            elif ci and si == -sa and da:
                lab = "unique_1" if sa > 0 else "unique_2"
            else:
                lab = "unresolved_3" if sa > 0 else "unresolved_4"
        elif cb:
            if single_na:
                lab = "unclassified"
            elif ci and si == sb and cbas and sbas == -sb and eb:
                lab = "primed_1" if sb > 0 else "primed_2"
            elif ci and si == sb and db:
                lab = "unique_3" if sb > 0 else "unique_4"
            else:
                lab = "unresolved_1" if sb > 0 else "unresolved_2"
        else:
            if np.isnan(p["basal"][i]):
                lab = "unclassified"
            elif q_bas[i] < alpha and sbas > 0:
                lab = "no_response_1"
            elif q_bas[i] < alpha and sbas < 0:
                lab = "no_response_2"
            else:
                lab = "no_response_3"
        labels.append(lab)
    return pd.Series(labels, index=idx)


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_stagewise_matches_feature_by_feature_oracle(seed):
    t = random_contrasts(n=1500, seed=seed)
    got = classify_responses(t)["label"]
    exp = _stagewise_oracle(t)
    assert (got == exp).all()
    assert {"primed", "unique", "unresolved", "shared", "opposite", "no_response"} <= set(
        classify_responses(t)["model"])


def test_joint_bh_is_more_conservative_on_primed_and_unique(contrasts):
    sw = classify_responses(contrasts)
    jb = classify_responses(contrasts, multiplicity="joint_bh")
    assert set(jb["model"]) <= set(sw["model"]) | {"unresolved"}
    with pytest.raises(ValueError):
        classify_responses(contrasts, multiplicity="bonferroni")


def test_statistics_columns(contrasts):
    c = classify_responses(contrasts)
    for col in ("baseMean", "interaction_log2FoldChange", "interaction_pvalue", "screen_padj", "q_primed",
                "q_unique"):
        assert col in c.columns
    assert c.attrs["n_screened"] <= c.attrs["n_tested"]
    assert np.isclose(c.attrs["confirmation_alpha"], 0.05 * c.attrs["n_screened"] / c.attrs["n_tested"])
    called = c["model"].isin(["primed"])
    assert (c.loc[called, "q_primed"] < 0.05).all()


def test_cmh_matches_statsmodels(contrasts):
    sm = pytest.importorskip("statsmodels.stats.contingency_tables")
    from altiro.classify import _cmh

    rng = np.random.default_rng(1)
    tabs = [rng.integers(1, 30, size=(2, 2)) for _ in range(9)]
    odds, p, used = _cmh(tabs)
    st = sm.StratifiedTable([t.astype(float) for t in tabs])
    assert np.isclose(odds, st.oddsratio_pooled)
    assert np.isclose(p, st.test_null_odds(correction=True).pvalue)
    assert used == 9
    t = primed_asymmetry(classify_responses(contrasts))
    assert {"mh_odds_ratio", "cmh_pvalue", "n_strata"} <= set(t.columns)


def test_absence_of_the_other_response():
    """q_absent and the flag tell whether the response that a call says is absent is shown to be absent."""
    s = 1e-12
    # A induced past B's control level, B flat with lfc 0: absence of B's response shown
    g = _label(_gene((s, 3), (0.6, 0), (0.5, 0.1), (0.5, 0.1), (s, 3), (s, -3)))
    assert g["label"] == "unique_1" and g["q_absent"] < 0.05 and g["flags"] == ""
    # same, but B's response is 0.9 log2 with SE 0.2: not significant, not shown absent within 1 log2
    gene = _gene((s, 3), (0.3, 0.9), (0.5, 0.1), (0.5, 0.1), (s, 3), (s, -3))
    g = _label(gene)
    assert g["label"] == "unique_1" and g["q_absent"] > 0.05 and g["flags"] == "other_response_not_excluded"
    g = _label(gene, require_absent_response=True)
    assert g["label"] == "unresolved_3" and g["flags"] == "other_response_not_excluded"
    # primed call with B flat: unchanged by the requirement
    gene = _gene((s, 2), (0.6, 0), (s, 2), (s, 2), (0.9, 0.0), (s, -2))
    assert _label(gene, require_absent_response=True)["label"] == "primed_3"
    # no_response: both responses within the margin
    g = _label(_gene((0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0), (0.6, 0)))
    assert g["label"] == "no_response_3" and g["q_no_response"] < 0.05 and np.isnan(g["q_absent"])


def test_require_absent_response_validation(contrasts):
    with pytest.raises(ValueError, match="joint"):
        classify_responses(contrasts, preset="lenient", require_absent_response=True)
    nose = {k: (v.drop(columns="lfcSE") if k in ("a_response", "b_response") else v) for k, v in contrasts.items()}
    with pytest.raises(KeyError, match="lfcSE"):
        classify_responses(nose, require_absent_response=True)
    c = classify_responses(nose)
    assert c["q_absent"].isna().all() and c["q_no_response"].isna().all()
    # the requirement only moves primed and unique calls to unresolved
    base = classify_responses(contrasts)
    req = classify_responses(contrasts, require_absent_response=True)
    moved = base["label"] != req["label"]
    assert base.loc[moved, "model"].isin(["primed", "unique"]).all()
    assert (req.loc[moved, "model"] == "unresolved").all()
    assert (base.loc[moved, "q_absent"] >= 0.05).all()

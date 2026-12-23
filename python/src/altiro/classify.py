"""Rule-based classification of expression response models in a 2 x 2 design.

The design has two *groups* (species, genotypes, cell lines, ...) called A and B,
each measured under a *control* and a *stress* condition. Every feature (an
ortholog pair, or a gene when both groups share a genome) is assigned to one
expression model by a set of hierarchical classification rules that use these
differential-expression contrasts:

=========================  ==================================================
key                        contrast (numerator vs denominator)
=========================  ==================================================
``a_response``             A stress  vs A control
``b_response``             B stress  vs B control
``basal``                  B control vs A control
``b_stress_vs_a_control``  B stress  vs A control
``a_stress_vs_b_control``  A stress  vs B control
``interaction``            (B stress - B control) - (A stress - A control)
=========================  ==================================================

Three presets are available. ``"evidence"`` (default since version 0.7.0)
requires positive statistical evidence for each part of a call: a response
specific to one group needs a significant group-by-treatment interaction, a
primed call also needs a significant basal difference in the expected
direction and an equivalence test (TOST) showing that the responding group
reaches the control level of the other group. Error is controlled with a
stage-wise procedure (screening of responding features, then confirmation of
each contrast within the feature, as in stageR).
``"lenient"`` reproduces exactly the classification rules published in
Contreras-Riquelme et al. (2025, PLoS One 20(5): e0324724), where
A = *Solanum lycopersicum* and B = *Solanum pennellii*; ``"strict"`` adds a
basal-difference requirement and treats missing statistics explicitly.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Dict, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, norm

__all__ = [
    "CONTRAST_KEYS",
    "INTERACTION_KEY",
    "ALL_CONTRAST_KEYS",
    "DEFAULT_PRESET",
    "CONTRAST_LABELS",
    "ClassificationOptions",
    "PRIMED_MODELS",
    "classification_options",
    "model_definitions",
    "equivalence_test",
    "adjust_bh",
    "classify_responses",
    "summarize_classification",
    "primed_asymmetry",
]

CONTRAST_KEYS: Tuple[str, ...] = (
    "a_response",
    "b_response",
    "basal",
    "b_stress_vs_a_control",
    "a_stress_vs_b_control",
)

INTERACTION_KEY = "interaction"
ALL_CONTRAST_KEYS: Tuple[str, ...] = CONTRAST_KEYS + (INTERACTION_KEY,)

CONTRAST_LABELS: Dict[str, str] = {
    "a_response": "A stress vs A control",
    "b_response": "B stress vs B control",
    "basal": "B control vs A control",
    "b_stress_vs_a_control": "B stress vs A control",
    "a_stress_vs_b_control": "A stress vs B control",
    "interaction": "(B stress - B control) - (A stress - A control)",
}

DEFAULT_PRESET = "evidence"

RESPONSIVE_MODELS = ("primed", "stress_ready", "shared", "unique", "opposite", "unresolved")
# "stress_ready" is the legacy name of "primed" (label_style="stress_ready"), kept for compatibility
PRIMED_MODELS = ("primed", "stress_ready")
LABEL_STYLES = ("primed", "stress_ready")

_NA_ACTIONS = ("not_de", "unclassified")
_RULES = ("joint", "marginal")
_MULTIPLICITY = ("stagewise", "joint_bh")


@dataclass(frozen=True)
class ClassificationOptions:
    """Options controlling how differential-expression calls are turned into models.

    Attributes
    ----------
    rules:
        ``"joint"`` (preset ``"evidence"``): every call needs positive evidence
        for each contrast it involves, computed from raw p-values; a response
        specific to one group requires a significant ``interaction`` contrast,
        and "same level" requires an equivalence test. ``"marginal"`` (presets
        ``"lenient"`` and ``"strict"``): each contrast is judged separately
        from its adjusted p-value, as in the published rules.
    multiplicity:
        Error control of the ``"joint"`` rules. ``"stagewise"`` (default): a
        screening stage keeps the features that respond in at least one group
        (Simes combination of the two response p-values, Benjamini-Hochberg
        across features at ``alpha``); a confirmation stage tests each
        contrast of a kept feature with Holm's method within the feature at
        ``alpha * R / G`` (R kept of G tested features), as in stageR
        (Van den Berge et al. 2017, Genome Biology 18:151), which controls the
        false discovery rate at the feature level. ``"joint_bh"``: each call is
        one intersection-union test (largest component p-value) adjusted with
        Benjamini-Hochberg across features; more conservative.
    alpha:
        Adjusted p-value threshold for a significant difference (default 0.05).
    min_abs_lfc:
        Minimum absolute log2 fold change required, in addition to ``alpha``,
        to call a contrast significant (default 0, i.e. sign only).
    na_action:
        ``"not_de"`` (lenient behaviour, as in the published rules): a missing adjusted p-value (independent
        filtering, Cook's outliers) counts as *not differentially expressed*.
        ``"unclassified"``: features with a missing value in any contrast that
        the classification rules consult are labelled ``unclassified``.
    require_basal_difference:
        If True, a primed call also requires a significant basal
        difference (``basal`` contrast) in the direction implied by the case.
        Features failing this check are labelled as the corresponding unique
        response.
    equivalence_margin:
        If set (log2 units, e.g. 0.5), "same expression level" must be
        demonstrated with a two one-sided test (TOST) on the matching contrast
        instead of being inferred from a non-significant difference. Features
        that are neither different nor equivalent are labelled ``unresolved``.
        Requires an ``lfcSE`` column.
    sign_digits:
        Number of decimals used to round log2 fold changes before taking their
        sign (the published script used 2).
    require_absent_response:
        Joint rules only. The labels ``unique``, ``primed`` and ``no_response``
        state that a response was *not detected*; with the joint rules the
        output also reports whether its absence is shown, with a TOST of the
        response contrast against zero within ``equivalence_margin``
        (Benjamini-Hochberg across features): ``q_absent`` for the other
        group of a single-group call and ``q_no_response`` for both groups of
        a ``no_response`` call, and the flag ``other_response_not_excluded``
        on primed and unique calls where it is not shown. If True (default
        False), primed and unique calls also require that the absence of the
        other group's response is shown, and calls that lack it are labelled
        ``unresolved``. Needs ``lfcSE`` in the response contrasts.

    The dataclass defaults are those of the ``"lenient"`` preset; use
    :func:`classification_options` to obtain any preset.
    """

    rules: str = "marginal"
    multiplicity: str = "stagewise"
    alpha: float = 0.05
    min_abs_lfc: float = 0.0
    na_action: str = "not_de"
    require_basal_difference: bool = False
    equivalence_margin: Optional[float] = None
    sign_digits: int = 2
    require_absent_response: bool = False

    def __post_init__(self) -> None:
        if not 0 < self.alpha < 1:
            raise ValueError("alpha must be in (0, 1)")
        if self.min_abs_lfc < 0:
            raise ValueError("min_abs_lfc must be >= 0")
        if self.na_action not in _NA_ACTIONS:
            raise ValueError(f"na_action must be one of {_NA_ACTIONS}")
        if self.equivalence_margin is not None and self.equivalence_margin <= 0:
            raise ValueError("equivalence_margin must be > 0 or None")
        if self.rules not in _RULES:
            raise ValueError(f"rules must be one of {_RULES}")
        if self.multiplicity not in _MULTIPLICITY:
            raise ValueError(f"multiplicity must be one of {_MULTIPLICITY}")
        if self.rules == "joint" and self.equivalence_margin is None:
            raise ValueError("rules='joint' needs an equivalence_margin (log2 units, e.g. 1)")
        if self.require_absent_response and self.rules != "joint":
            raise ValueError("require_absent_response needs rules='joint' (preset 'evidence')")


_PRESETS: Dict[str, ClassificationOptions] = {
    "evidence": ClassificationOptions(rules="joint", equivalence_margin=1.0, na_action="unclassified",
                                      require_basal_difference=True),
    "lenient": ClassificationOptions(),
    "strict": ClassificationOptions(na_action="unclassified", require_basal_difference=True),
}


def classification_options(preset: str = DEFAULT_PRESET, **overrides) -> ClassificationOptions:
    """Return the options of a preset, optionally overriding individual fields.

    Presets
    -------
    ``"evidence"`` (default)
        ``rules="joint"``, ``multiplicity="stagewise"``,
        ``equivalence_margin=1`` (twofold), ``require_basal_difference=True``
        and ``na_action="unclassified"``.
        Needs the ``interaction`` contrast, raw p-values (``pvalue``) and
        standard errors (``lfcSE``). A primed call requires a significant
        response, a significant interaction, a significant basal difference in
        the direction implied by the case and equivalence of the crossed
        contrast within the margin; a unique call requires a significant
        response, a significant interaction and a significant crossed
        contrast. Responses that meet neither are ``unresolved``, with a flag
        that names the missing evidence. The output adds ``screen_padj``
        (screening stage) and ``q_primed`` / ``q_unique`` (stage-wise adjusted
        p-values of the two calls, compared with ``alpha``), and its ``attrs``
        hold ``n_tested``, ``n_screened`` and ``confirmation_alpha``.
    ``"lenient"``
        Exact rules of the published methodology: equal levels are inferred
        from the absence of a significant difference and a missing adjusted
        p-value counts as not differentially expressed. ``"paper"`` is accepted
        as the former name of this preset.
    ``"strict"``
        ``na_action="unclassified"`` and ``require_basal_difference=True``.

    Examples
    --------
    >>> classification_options("lenient", equivalence_margin=0.5).equivalence_margin
    0.5
    >>> classification_options().rules
    'joint'
    """
    if preset == "paper":
        import warnings

        warnings.warn('preset "paper" was renamed "lenient"', FutureWarning, stacklevel=2)
        preset = "lenient"
    if preset not in _PRESETS:
        raise ValueError(f"Unknown preset {preset!r}; choose from {sorted(_PRESETS)}")
    unknown = set(overrides) - set(ClassificationOptions.__dataclass_fields__)
    if unknown:
        raise TypeError(f"Unknown option(s): {sorted(unknown)}")
    overrides = {k: v for k, v in overrides.items() if v is not None}
    return replace(_PRESETS[preset], **overrides)


# ----------------------------------------------------------------------------
# Model definitions
# ----------------------------------------------------------------------------

_DEFINITIONS = [
    # model, case, primed, responding, description template
    ("primed", 1, "A", "B", "{B} is induced under stress up to the control level of {A} ({A} is primed)"),
    ("primed", 2, "A", "B", "{B} is repressed under stress down to the control level of {A} ({A} is primed)"),
    ("primed", 3, "B", "A", "{A} is induced under stress up to the control level of {B} ({B} is primed)"),
    ("primed", 4, "B", "A", "{A} is repressed under stress down to the control level of {B} ({B} is primed)"),
    ("shared", 1, "", "both", "Induced under stress in both {A} and {B}"),
    ("shared", 2, "", "both", "Repressed under stress in both {A} and {B}"),
    ("unique", 1, "", "A", "Induced under stress only in {A}"),
    ("unique", 2, "", "A", "Repressed under stress only in {A}"),
    ("unique", 3, "", "B", "Induced under stress only in {B}"),
    ("unique", 4, "", "B", "Repressed under stress only in {B}"),
    ("opposite", 1, "", "both", "Induced in {A} and repressed in {B}"),
    ("opposite", 2, "", "both", "Repressed in {A} and induced in {B}"),
    ("no_response", 1, "", "none", "No response detected; basal level higher in {B} than in {A}"),
    ("no_response", 2, "", "none", "No response detected; basal level lower in {B} than in {A}"),
    ("no_response", 3, "", "none", "No response detected; no basal difference detected"),
    ("unresolved", 1, "", "B", "Induced in {B} only; evidence insufficient to call it primed or unique"),
    ("unresolved", 2, "", "B", "Repressed in {B} only; evidence insufficient to call it primed or unique"),
    ("unresolved", 3, "", "A", "Induced in {A} only; evidence insufficient to call it primed or unique"),
    ("unresolved", 4, "", "A", "Repressed in {A} only; evidence insufficient to call it primed or unique"),
    ("unclassified", 0, "", "", "Missing statistics in a contrast required by the classification rules"),
]


def model_definitions(group_names: Sequence[str] = ("A", "B"), include_extra: bool = False) -> pd.DataFrame:
    """Table describing every expression model and case.

    Parameters
    ----------
    group_names:
        Display names for groups A and B, used in the descriptions.
    include_extra:
        Also list ``unresolved`` and ``unclassified``, which the ``"lenient"``
        preset never produces.
    """
    a, b = group_names
    rows = []
    for model, case, primed, responding, text in _DEFINITIONS:
        if not include_extra and model in ("unresolved", "unclassified"):
            continue
        rows.append(
            {
                "model": model,
                "case": case,
                "label": model if model == "unclassified" else f"{model}_{case}",
                "primed_group": {"A": a, "B": b}.get(primed, ""),
                "responding_group": {"A": a, "B": b}.get(responding, responding),
                "description": text.format(A=a, B=b),
            }
        )
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------
# Statistics helpers
# ----------------------------------------------------------------------------

def adjust_bh(p: Union[Sequence[float], np.ndarray]) -> np.ndarray:
    """Benjamini-Hochberg adjustment that ignores missing values (like R's ``p.adjust``)."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m == 0:
        return out
    pv = p[ok]
    order = np.argsort(pv)[::-1]
    ranks = np.arange(m, 0, -1)
    adj = np.minimum.accumulate(pv[order] * m / ranks)
    res = np.empty(m)
    res[order] = np.minimum(adj, 1.0)
    out[ok] = res
    return out


def equivalence_test(log2fc, lfc_se, margin: float) -> pd.DataFrame:
    """Two one-sided Wald tests (TOST) for ``|log2FC| < margin``.

    Returns a DataFrame with ``pvalue`` (the larger of the two one-sided
    p-values) and ``padj`` (Benjamini-Hochberg). This is the same Wald-based
    construction used by DESeq2 with ``altHypothesis = "lessAbs"``.
    """
    lfc = np.asarray(log2fc, dtype=float)
    se = np.asarray(lfc_se, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        p_low = norm.sf((lfc + margin) / se)   # H0: lfc <= -margin
        p_high = norm.cdf((lfc - margin) / se)  # H0: lfc >= +margin
    p = np.fmax(p_low, p_high)
    p[np.isnan(lfc) | np.isnan(se) | (se <= 0)] = np.nan
    idx = getattr(log2fc, "index", None)
    return pd.DataFrame({"pvalue": p, "padj": adjust_bh(p)}, index=idx)


# ----------------------------------------------------------------------------
# Input handling
# ----------------------------------------------------------------------------

ContrastInput = Union[Mapping[str, pd.DataFrame], pd.DataFrame, "object"]


def _as_tables(contrasts) -> Dict[str, pd.DataFrame]:
    """Accept a mapping of DataFrames, a ContrastSet, or one wide DataFrame.

    The five contrasts in :data:`CONTRAST_KEYS` are required; ``interaction``
    is kept when present.
    """
    if hasattr(contrasts, "tables"):
        contrasts = contrasts.tables
    if isinstance(contrasts, pd.DataFrame):
        tables = {}
        for key in ALL_CONTRAST_KEYS:
            cols = {c: c[len(key) + 1:] for c in contrasts.columns if c.startswith(key + "_")}
            if not cols:
                if key == INTERACTION_KEY:
                    continue
                raise KeyError(f"No columns starting with '{key}_' in the wide table")
            tables[key] = contrasts[list(cols)].rename(columns=cols)
        contrasts = tables
    missing = [k for k in CONTRAST_KEYS if k not in contrasts]
    if missing:
        raise KeyError(f"Missing contrasts: {missing}. Required keys: {list(CONTRAST_KEYS)}")
    out = {}
    for key in ALL_CONTRAST_KEYS:
        if key not in contrasts:
            continue
        df = contrasts[key]
        for col in ("log2FoldChange", "padj"):
            if col not in df.columns:
                raise KeyError(f"Contrast '{key}' lacks column '{col}'")
        if df.index.has_duplicates:
            raise ValueError(f"Contrast '{key}' has duplicated feature identifiers")
        out[key] = df
    return out


def _align(tables: Dict[str, pd.DataFrame]) -> Tuple[pd.Index, Dict[str, pd.DataFrame]]:
    index = tables[CONTRAST_KEYS[0]].index
    for key in list(tables)[1:]:
        index = index.intersection(tables[key].index, sort=False)
    sizes = {k: len(v) for k, v in tables.items()}
    if len(set(sizes.values())) > 1 or len(index) != sizes[CONTRAST_KEYS[0]]:
        import warnings

        warnings.warn(
            f"Contrast tables cover different features {sizes}; using the {len(index)} shared ones.",
            stacklevel=3,
        )
    return index, {k: v.loc[index] for k, v in tables.items()}


# ----------------------------------------------------------------------------
# Classification
# ----------------------------------------------------------------------------

def _sign(lfc: np.ndarray, digits: int) -> np.ndarray:
    r = np.round(lfc, digits)
    with np.errstate(invalid="ignore"):
        return np.where(r > 0, 1, np.where(r < 0, -1, 0))


def _classify_marginal(t: Dict[str, pd.DataFrame], opts: ClassificationOptions, n: int):
    """Published rules: each contrast judged separately from its adjusted p-value."""
    def stats(key):
        df = t[key]
        padj = pd.to_numeric(df["padj"], errors="coerce").to_numpy(dtype=float)
        lfc = pd.to_numeric(df["log2FoldChange"], errors="coerce").to_numpy(dtype=float)
        na = np.isnan(padj)
        with np.errstate(invalid="ignore"):
            de = (~na) & (padj < opts.alpha) & (np.abs(np.nan_to_num(lfc)) >= opts.min_abs_lfc)
        return de, na, _sign(lfc, opts.sign_digits), lfc

    de_a, na_a, s_a, _ = stats("a_response")
    de_b, na_b, s_b, _ = stats("b_response")
    de_bas, na_bas, s_bas, _ = stats("basal")
    de_mb, na_mb, _, _ = stats("b_stress_vs_a_control")
    de_ma, na_ma, _, _ = stats("a_stress_vs_b_control")

    if opts.equivalence_margin is not None:
        for key in ("b_stress_vs_a_control", "a_stress_vs_b_control"):
            if "lfcSE" not in t[key].columns:
                raise KeyError("equivalence_margin requires an 'lfcSE' column in the matching contrasts")
        eq_b = equivalence_test(t["b_stress_vs_a_control"]["log2FoldChange"], t["b_stress_vs_a_control"]["lfcSE"],
                                opts.equivalence_margin)["padj"].to_numpy()
        eq_a = equivalence_test(t["a_stress_vs_b_control"]["log2FoldChange"], t["a_stress_vs_b_control"]["lfcSE"],
                                opts.equivalence_margin)["padj"].to_numpy()
        with np.errstate(invalid="ignore"):
            same_b = (~de_mb) & (eq_b < opts.alpha)
            same_a = (~de_ma) & (eq_a < opts.alpha)
    else:
        same_b = ~de_mb
        same_a = ~de_ma

    model = np.full(n, "", dtype=object)
    case = np.zeros(n, dtype=int)
    flags = [[] for _ in range(n)]

    only_b = ~de_a & de_b
    only_a = de_a & ~de_b
    both = de_a & de_b
    none = ~de_a & ~de_b

    # --- only group B responds: primed 1/2 or unique 3/4 -----------------------
    b_up = s_b == 1
    model[only_b & same_b] = "primed"
    case[only_b & same_b] = np.where(b_up, 1, 2)[only_b & same_b]
    sel = only_b & de_mb
    model[sel] = "unique"
    case[sel] = np.where(b_up, 3, 4)[sel]
    sel = only_b & ~de_mb & ~same_b
    model[sel] = "unresolved"
    case[sel] = np.where(b_up, 1, 2)[sel]

    # --- only group A responds: primed 3/4 or unique 1/2 -----------------------
    a_up = s_a == 1
    model[only_a & same_a] = "primed"
    case[only_a & same_a] = np.where(a_up, 3, 4)[only_a & same_a]
    sel = only_a & de_ma
    model[sel] = "unique"
    case[sel] = np.where(a_up, 1, 2)[sel]
    sel = only_a & ~de_ma & ~same_a
    model[sel] = "unresolved"
    case[sel] = np.where(a_up, 3, 4)[sel]

    # --- both respond: shared or opposite ----------------------------------------
    sel = both & (s_a == 1) & (s_b == 1)
    model[sel], case[sel] = "shared", 1
    sel = both & (s_a == -1) & (s_b == -1)
    model[sel], case[sel] = "shared", 2
    sel = both & (s_a == 1) & (s_b == -1)
    model[sel], case[sel] = "opposite", 1
    sel = both & (model == "")  # remaining sign combinations, as in the published script
    model[sel], case[sel] = "opposite", 2

    # --- no response ----------------------------------------------------------------
    sel = none & de_bas & (s_bas == 1)
    model[sel], case[sel] = "no_response", 1
    sel = none & de_bas & (s_bas == -1)
    model[sel], case[sel] = "no_response", 2
    sel = none & (model == "")
    model[sel], case[sel] = "no_response", 3

    # --- optional: require a significant basal difference for primed calls -------
    if opts.require_basal_difference:
        sr = model == "primed"
        expected = np.select([case == 1, case == 2, case == 3, case == 4], [-1, 1, 1, -1], 0)
        ok = de_bas & (s_bas == expected)
        demote = sr & ~ok
        model[demote] = "unique"
        case[demote] = np.select([case == 1, case == 2, case == 3, case == 4], [3, 4, 1, 2], 0)[demote]
        for i in np.flatnonzero(demote):
            flags[i].append("basal_difference_not_significant")

    # --- missing values ---------------------------------------------------------------
    consulted_na = na_a | na_b
    consulted_na |= only_b & na_mb
    consulted_na |= only_a & na_ma
    consulted_na |= none & na_bas
    if opts.require_basal_difference:
        consulted_na |= (only_a | only_b) & na_bas
    if opts.na_action == "unclassified":
        model[consulted_na] = "unclassified"
        case[consulted_na] = 0
    else:
        for i in np.flatnonzero(consulted_na):
            flags[i].append("na_treated_as_not_de")

    return model, case, flags


def _num(df: pd.DataFrame, col: str) -> np.ndarray:
    if col not in df.columns:
        return np.full(len(df), np.nan)
    return pd.to_numeric(df[col], errors="coerce").to_numpy(dtype=float)


def _iut(*pvalues: np.ndarray) -> np.ndarray:
    """Intersection-union p-value: the largest of the component p-values (NaN if any is NaN)."""
    return np.max(np.vstack(pvalues), axis=0)


def _holm_rows(p: np.ndarray) -> np.ndarray:
    """Holm-adjusted p-values within each row of a matrix (NaN treated as 1)."""
    p = np.where(np.isnan(p), 1.0, p)
    k = p.shape[1]
    order = np.argsort(p, axis=1)
    srt = np.take_along_axis(p, order, axis=1)
    adj = np.maximum.accumulate(np.minimum(srt * (k - np.arange(k)), 1.0), axis=1)
    out = np.empty_like(adj)
    np.put_along_axis(out, order, adj, axis=1)
    return out


def _classify_joint(t: Dict[str, pd.DataFrame], opts: ClassificationOptions, n: int):
    """Joint rules of the ``"evidence"`` preset.

    A call is made only when every contrast it involves supports it:

    * a response of group X: X's response contrast;
    * a response of X only (primed or unique): X responds, the other group's
      response is not significant, and the ``interaction`` contrast is
      significant with the sign implied by X's response;
    * primed: in addition, a basal difference in the implied direction and
      equivalence (TOST, margin ``equivalence_margin``) between X under stress
      and the other group's control;
    * unique: in addition, X under stress differs from the other group's control.

    Raw p-values are used throughout, so DESeq2's independent filtering (which
    only sets ``padj`` to missing) does not remove features; a feature is
    ``unclassified`` only when a raw p-value its call needs is missing.
    """
    if INTERACTION_KEY not in t:
        raise KeyError("The 'evidence' rules need the 'interaction' contrast, "
                       "(B stress - B control) - (A stress - A control). run_contrasts() computes it; "
                       "for tables from other tools supply it as the sixth contrast.")
    for key in ALL_CONTRAST_KEYS:
        if "pvalue" not in t[key].columns:
            raise KeyError(f"The 'evidence' rules need raw p-values: contrast '{key}' lacks a 'pvalue' column "
                           "(use pvalue_col= in read_contrasts for PValue or P.Value)")
    for key in ("b_stress_vs_a_control", "a_stress_vs_b_control"):
        if "lfcSE" not in t[key].columns:
            raise KeyError("The 'evidence' rules need an 'lfcSE' column in the crossed contrasts")

    alpha = opts.alpha
    lfc = {k: _num(t[k], "log2FoldChange") for k in ALL_CONTRAST_KEYS}
    p = {k: _num(t[k], "pvalue") for k in ALL_CONTRAST_KEYS}
    s = {k: _sign(lfc[k], opts.sign_digits) for k in ALL_CONTRAST_KEYS}
    m = opts.equivalence_margin
    p_eq_a = equivalence_test(lfc["a_stress_vs_b_control"], _num(t["a_stress_vs_b_control"], "lfcSE"), m)["pvalue"].to_numpy()
    p_eq_b = equivalence_test(lfc["b_stress_vs_a_control"], _num(t["b_stress_vs_a_control"], "lfcSE"), m)["pvalue"].to_numpy()
    # absence of a response: TOST of each response contrast against zero (BH across features)
    has_se = all("lfcSE" in t[k].columns for k in ("a_response", "b_response"))
    if opts.require_absent_response and not has_se:
        raise KeyError("require_absent_response needs an 'lfcSE' column in the response contrasts")
    nan_n = np.full(n, np.nan)
    p_abs_a = equivalence_test(lfc["a_response"], _num(t["a_response"], "lfcSE"), m)["pvalue"].to_numpy() if has_se else nan_n
    p_abs_b = equivalence_test(lfc["b_response"], _num(t["b_response"], "lfcSE"), m)["pvalue"].to_numpy() if has_se else nan_n
    q_abs_a, q_abs_b = adjust_bh(p_abs_a), adjust_bh(p_abs_b)
    with np.errstate(invalid="ignore"):
        abs_a = np.nan_to_num(q_abs_a, nan=1.0) < opts.alpha
        abs_b = np.nan_to_num(q_abs_b, nan=1.0) < opts.alpha
    with np.errstate(invalid="ignore"):
        big_a = np.abs(np.nan_to_num(lfc["a_response"])) >= opts.min_abs_lfc
        big_b = np.abs(np.nan_to_num(lfc["b_response"])) >= opts.min_abs_lfc
    s_a, s_b, s_bas, s_int = s["a_response"], s["b_response"], s["basal"], s["interaction"]
    basal_needed = opts.require_basal_difference
    dir_a = (s_a != 0) & (s_int == -s_a)       # interaction says A responds more
    dir_b = (s_b != 0) & (s_int == s_b)        # interaction says B responds more
    bas_a = (s_bas == s_a)                       # A starts where B ends: B control above A control if A induced
    bas_b = (s_bas == -s_b)
    ones = np.ones(n)
    extra: Dict[str, np.ndarray] = {}

    # components, in a fixed order
    comp_names = ["a_response", "b_response", "interaction", "basal", "eq_a", "a_stress_vs_b_control",
                  "eq_b", "b_stress_vs_a_control"]
    comp_p = np.vstack([p["a_response"], p["b_response"], p["interaction"], p["basal"], p_eq_a,
                        p["a_stress_vs_b_control"], p_eq_b, p["b_stress_vs_a_control"]]).T

    if opts.multiplicity == "stagewise":
        pa, pb = p["a_response"], p["b_response"]
        simes = np.minimum(2 * np.minimum(pa, pb), np.maximum(pa, pb))
        q_screen = adjust_bh(simes)
        with np.errstate(invalid="ignore"):
            screened = q_screen < alpha
        n_tested = int(np.sum(~np.isnan(simes)))
        n_kept = int(np.sum(screened))
        holm = _holm_rows(comp_p)
        scale = n_tested / n_kept if n_kept else np.inf
        # stage-wise adjusted p-values: comparable with alpha
        sw = np.where(screened[:, None], np.minimum(holm * scale, 1.0), np.nan)
        conf = {name: np.nan_to_num(sw[:, i], nan=1.0) < alpha for i, name in enumerate(comp_names)}
        de_a = conf["a_response"] & big_a & (s_a != 0)
        de_b = conf["b_response"] & big_b & (s_b != 0)
        sig_int, sig_bas = conf["interaction"], conf["basal"]
        eq_a, diff_a, eq_b, diff_b = conf["eq_a"], conf["a_stress_vs_b_control"], conf["eq_b"], conf["b_stress_vs_a_control"]
        call_pa = de_a & ~de_b & dir_a & sig_int & eq_a & ((bas_a & sig_bas) if basal_needed else True)
        call_ua = de_a & ~de_b & dir_a & sig_int & diff_a & ~call_pa
        call_pb = de_b & ~de_a & dir_b & sig_int & eq_b & ((bas_b & sig_bas) if basal_needed else True)
        call_ub = de_b & ~de_a & dir_b & sig_int & diff_b & ~call_pb

        def worst(names, ok):
            idx = [comp_names.index(x) for x in names]
            return np.where(ok, np.max(sw[:, idx], axis=1), np.nan)

        prim_a = ["a_response", "interaction", "eq_a"] + (["basal"] if basal_needed else [])
        prim_b = ["b_response", "interaction", "eq_b"] + (["basal"] if basal_needed else [])
        q_pa = worst(prim_a, dir_a & (bas_a if basal_needed else True))
        q_ua = worst(["a_response", "interaction", "a_stress_vs_b_control"], dir_a)
        q_pb = worst(prim_b, dir_b & (bas_b if basal_needed else True))
        q_ub = worst(["b_response", "interaction", "b_stress_vs_a_control"], dir_b)
        extra["screen_padj"] = q_screen
        extra["_attrs"] = {"n_tested": n_tested, "n_screened": n_kept,
                           "confirmation_alpha": alpha * n_kept / n_tested if n_tested else np.nan}
    else:  # joint_bh
        q = {k: adjust_bh(p[k]) for k in ALL_CONTRAST_KEYS}
        with np.errstate(invalid="ignore"):
            de_a = (q["a_response"] < alpha) & big_a & (s_a != 0)
            de_b = (q["b_response"] < alpha) & big_b & (s_b != 0)
            sig_int = q["interaction"] < alpha
            sig_bas = q["basal"] < alpha
        comp_pa = [p["a_response"], p["interaction"], p_eq_a] + ([p["basal"]] if basal_needed else [])
        comp_pb = [p["b_response"], p["interaction"], p_eq_b] + ([p["basal"]] if basal_needed else [])
        q_pa = adjust_bh(np.where(dir_a & (bas_a if basal_needed else True), _iut(*comp_pa), ones))
        q_ua = adjust_bh(np.where(dir_a, _iut(p["a_response"], p["interaction"], p["a_stress_vs_b_control"]), ones))
        q_pb = adjust_bh(np.where(dir_b & (bas_b if basal_needed else True), _iut(*comp_pb), ones))
        q_ub = adjust_bh(np.where(dir_b, _iut(p["b_response"], p["interaction"], p["b_stress_vs_a_control"]), ones))
        eq_a = adjust_bh(p_eq_a) < alpha
        eq_b = adjust_bh(p_eq_b) < alpha
        with np.errstate(invalid="ignore"):
            call_pa = de_a & ~de_b & (q_pa < alpha)
            call_ua = de_a & ~de_b & (q_ua < alpha) & ~call_pa
            call_pb = de_b & ~de_a & (q_pb < alpha)
            call_ub = de_b & ~de_a & (q_ub < alpha) & ~call_pb
            diff_a = q["a_stress_vs_b_control"] < alpha
            diff_b = q["b_stress_vs_a_control"] < alpha

    not_excluded = np.zeros(n, dtype=bool)
    if opts.require_absent_response:
        not_excluded = (call_pa | call_ua) & ~abs_b | (call_pb | call_ub) & ~abs_a
        call_pa, call_ua = call_pa & abs_b, call_ua & abs_b
        call_pb, call_ub = call_pb & abs_a, call_ub & abs_a

    model = np.full(n, "", dtype=object)
    case = np.zeros(n, dtype=int)
    flags = [[] for _ in range(n)]
    a_up, b_up = s_a == 1, s_b == 1

    # --- both respond: shared or opposite -------------------------------------
    both = de_a & de_b
    for sel, mdl, cs in ((both & a_up & b_up, "shared", 1), (both & (s_a == -1) & (s_b == -1), "shared", 2),
                         (both & a_up & (s_b == -1), "opposite", 1)):
        model[sel], case[sel] = mdl, cs
    sel = both & (model == "")
    model[sel], case[sel] = "opposite", 2
    for i in np.flatnonzero(both & (model == "shared") & sig_int):
        flags[i].append("response_magnitude_differs")
    # --- one group responds -----------------------------------------------------
    for sel, mdl, cs in ((call_pa, "primed", np.where(a_up, 3, 4)), (call_ua, "unique", np.where(a_up, 1, 2)),
                         (call_pb, "primed", np.where(b_up, 1, 2)), (call_ub, "unique", np.where(b_up, 3, 4))):
        sel = sel & (model == "")
        model[sel] = mdl
        case[sel] = cs[sel]
    for i in np.flatnonzero((model == "primed") & np.where(case >= 3, diff_a, diff_b)):
        flags[i].append("crossed_difference_within_margin")
    only_a = de_a & ~de_b & (model == "")
    only_b = de_b & ~de_a & (model == "")
    model[only_a] = "unresolved"
    case[only_a] = np.where(a_up, 3, 4)[only_a]
    model[only_b] = "unresolved"
    case[only_b] = np.where(b_up, 1, 2)[only_b]
    for i in np.flatnonzero((only_a | only_b) & not_excluded):
        flags[i].append("other_response_not_excluded")
    for sel, dirok, basok in ((only_a & ~not_excluded, dir_a, bas_a), (only_b & ~not_excluded, dir_b, bas_b)):
        no_int = sel & ~(sig_int & dirok)
        rest = sel & ~no_int
        no_bas = rest & ~(sig_bas & basok) if basal_needed else np.zeros(n, dtype=bool)
        for i in np.flatnonzero(no_int):
            flags[i].append("interaction_not_significant")
        for i in np.flatnonzero(no_bas):
            flags[i].append("basal_difference_not_supported")
        for i in np.flatnonzero(rest & ~no_bas):
            flags[i].append("levels_neither_different_nor_equivalent")
    # --- no response detected -----------------------------------------------------
    q_bas_marg = adjust_bh(p["basal"])
    with np.errstate(invalid="ignore"):
        bas_de = q_bas_marg < alpha
    none = model == ""
    for sel, cs in ((none & bas_de & (s_bas == 1), 1), (none & bas_de & (s_bas == -1), 2)):
        model[sel], case[sel] = "no_response", cs
    sel = none & (model == "")
    model[sel], case[sel] = "no_response", 3

    # --- missing raw p-values in a contrast that the call needs -------------------
    na = {k: np.isnan(p[k]) for k in ALL_CONTRAST_KEYS}
    single = np.isin(model, ["primed", "unique", "unresolved"])
    consulted_na = na["a_response"] | na["b_response"]
    consulted_na |= single & (na["interaction"] | na["basal"] | na["a_stress_vs_b_control"] | na["b_stress_vs_a_control"])
    consulted_na |= (model == "no_response") & na["basal"]
    if opts.na_action == "unclassified":
        model[consulted_na] = "unclassified"
        case[consulted_na] = 0
    else:
        for i in np.flatnonzero(consulted_na):
            flags[i].append("missing_pvalue")

    # report the q-values of the group whose response the call is about (else the stronger response)
    use_a = np.nan_to_num(p["a_response"], nan=1.0) <= np.nan_to_num(p["b_response"], nan=1.0)
    a_call = ((model == "primed") & (case >= 3)) | (np.isin(model, ["unique"]) & (case <= 2)) | \
             ((model == "unresolved") & (case >= 3))
    b_call = ((model == "primed") & (case <= 2)) | (np.isin(model, ["unique"]) & (case >= 3)) | \
             ((model == "unresolved") & (case <= 2))
    use_a = np.where(a_call, True, np.where(b_call, False, use_a))
    extra["q_primed"] = np.where(use_a, q_pa, q_pb)
    extra["q_unique"] = np.where(use_a, q_ua, q_ub)
    # evidence that the response that the call says is absent is absent
    q_other = np.where(a_call, q_abs_b, np.where(b_call, q_abs_a, np.nan))
    shown = np.nan_to_num(q_other, nan=1.0) < opts.alpha
    for i in np.flatnonzero(np.isin(model, ["primed", "unique"]) & ~shown):
        flags[i].append("other_response_not_excluded")
    extra["q_absent"] = q_other
    extra["q_no_response"] = np.where(model == "no_response", adjust_bh(np.maximum(p_abs_a, p_abs_b)), np.nan)
    return model, case, flags, extra


def classify_responses(
    contrasts,
    preset: str = DEFAULT_PRESET,
    group_names: Sequence[str] = ("A", "B"),
    options: Optional[ClassificationOptions] = None,
    keep_statistics: bool = True,
    label_style: str = "primed",
    **overrides,
) -> pd.DataFrame:
    """Assign every feature to an expression model.

    Parameters
    ----------
    contrasts:
        Either a mapping ``{key: DataFrame}`` with the keys in
        :data:`ALL_CONTRAST_KEYS` (each DataFrame indexed by feature id with at
        least ``log2FoldChange`` and ``padj``; the default ``"evidence"``
        preset also needs ``pvalue``, ``lfcSE`` and the ``interaction``
        contrast, the ``"lenient"`` and ``"strict"`` presets only the first
        five contrasts), a :class:`~altiro.contrasts.ContrastSet`, or one wide
        DataFrame whose columns are ``<key>_log2FoldChange``, ``<key>_padj`` ...
    preset:
        ``"evidence"`` (default), ``"lenient"`` or ``"strict"``; see
        :func:`classification_options`.
    group_names:
        Display names for groups A and B (e.g. ``("S. lycopersicum", "S. pennellii")``).
    options:
        A :class:`ClassificationOptions` instance; overrides ``preset``.
    keep_statistics:
        Append ``<key>_log2FoldChange``, ``<key>_pvalue`` and ``<key>_padj``
        columns for every contrast, ``baseMean`` when available and, with the
        ``"evidence"`` preset, the joint adjusted p-values ``q_primed`` and
        ``q_unique`` (for the group with the stronger response), ``q_absent``
        (absence of the other group's response, single-group calls) and
        ``q_no_response`` (absence of both responses, ``no_response`` calls).
    label_style:
        ``"primed"`` (default) or ``"stress_ready"``, the name used before
        version 0.5.0 and in the original publication. Only the names in the
        ``label`` and ``model`` columns change; the classification is the same.
    **overrides:
        Any field of :class:`ClassificationOptions`, e.g. ``alpha=0.01``.

    Returns
    -------
    pandas.DataFrame
        Indexed by feature with columns ``label``, ``model``, ``case``,
        ``primed_group``, ``responding_group``, ``description`` and ``flags``.
    """
    if label_style not in LABEL_STYLES:
        raise ValueError(f"label_style must be one of {LABEL_STYLES}")
    opts = options if options is not None else classification_options(preset, **overrides)
    tables = _as_tables(contrasts)
    index, t = _align(tables)
    n = len(index)
    extra: Dict[str, np.ndarray] = {}
    if opts.rules == "joint":
        model, case, flags, extra = _classify_joint(t, opts, n)
    else:
        model, case, flags = _classify_marginal(t, opts, n)

    defs = model_definitions(group_names, include_extra=True).set_index(["model", "case"])
    keys = list(zip(model, case))
    if label_style != "primed":
        model = np.where(model == "primed", label_style, model)
    out = pd.DataFrame(
        {
            "label": [m if m == "unclassified" else f"{m}_{c}" for m, c in zip(model, case)],
            "model": model.astype(str),
            "case": case,
            "primed_group": [defs.loc[k, "primed_group"] for k in keys],
            "responding_group": [defs.loc[k, "responding_group"] for k in keys],
            "description": [defs.loc[k, "description"] for k in keys],
            "flags": [";".join(f) for f in flags],
        },
        index=index,
    )
    out.index.name = "feature"
    if keep_statistics:
        if "baseMean" in t["a_response"].columns:
            out["baseMean"] = _num(t["a_response"], "baseMean")
        for key in ALL_CONTRAST_KEYS:
            if key not in t:
                continue
            out[f"{key}_log2FoldChange"] = _num(t[key], "log2FoldChange")
            if "pvalue" in t[key].columns:
                out[f"{key}_pvalue"] = _num(t[key], "pvalue")
            out[f"{key}_padj"] = _num(t[key], "padj")
    attrs = extra.pop("_attrs", {}) if isinstance(extra.get("_attrs"), dict) else {}
    if keep_statistics:
        for name, values in extra.items():
            out[name] = values
    out.attrs.update(attrs)
    out.attrs["options"] = opts
    out.attrs["group_names"] = tuple(group_names)
    out.attrs["label_style"] = label_style
    return out


# ----------------------------------------------------------------------------
# Summaries
# ----------------------------------------------------------------------------

def summarize_classification(classification: pd.DataFrame) -> pd.DataFrame:
    """Counts per model and case.

    ``pct_of_responsive`` uses as denominator the features that respond to the
    stress in at least one group (primed, shared, unique, opposite and
    unresolved); ``pct_of_all`` uses every classified feature. Reporting both
    avoids confusing the two denominators.
    """
    counts = classification.groupby(["model", "case"]).size().rename("n").reset_index()
    order = {m: i for i, m in enumerate(("primed", "stress_ready", "shared", "unique", "opposite", "no_response", "unresolved", "unclassified"))}
    counts["_o"] = counts["model"].map(order)
    counts = counts.sort_values(["_o", "case"]).drop(columns="_o").reset_index(drop=True)
    counts.insert(0, "label", [m if m == "unclassified" else f"{m}_{c}" for m, c in zip(counts["model"], counts["case"])])
    n_resp = int(classification["model"].isin(RESPONSIVE_MODELS).sum())
    n_all = len(classification)
    counts["pct_of_responsive"] = np.where(
        counts["model"].isin(RESPONSIVE_MODELS), 100 * counts["n"] / max(n_resp, 1), np.nan
    )
    counts["pct_of_all"] = 100 * counts["n"] / max(n_all, 1)
    return counts


def _quantile_bins(x: np.ndarray, n_bins: int) -> np.ndarray:
    """Equal-frequency bins 0..n_bins-1 from ranks (ties by order; missing values last), as in the R package."""
    x = np.where(np.isnan(x), np.inf, x)
    rank = np.empty(len(x), dtype=float)
    rank[np.argsort(x, kind="stable")] = np.arange(1, len(x) + 1)
    return np.floor((rank - 1) * n_bins / len(x)).astype(int)


def _cmh(tables: Sequence[np.ndarray]) -> Tuple[float, float, int]:
    """Cochran-Mantel-Haenszel test with continuity correction (as R's ``mantelhaen.test``).

    Returns the Mantel-Haenszel common odds ratio, the p-value and the number
    of strata used (strata with fewer than two features carry no information).
    """
    from scipy.stats import chi2

    num = den = dev = var = 0.0
    used = 0
    for tab in tables:
        a, b, c, d = (float(x) for x in np.asarray(tab).ravel())
        nk = a + b + c + d
        if nk < 2:
            continue
        used += 1
        num += a * d / nk
        den += b * c / nk
        dev += a - (a + b) * (a + c) / nk
        var += (a + b) * (c + d) * (a + c) * (b + d) / (nk ** 2 * (nk - 1))
    if var <= 0:
        return float("nan"), float("nan"), used
    yates = 0.5 if abs(dev) >= 0.5 else 0.0
    stat = (abs(dev) - yates) ** 2 / var
    odds = num / den if den > 0 else float("inf")
    return odds, float(chi2.sf(stat, 1)), used


def primed_asymmetry(classification: pd.DataFrame, n_bins: int = 4) -> pd.DataFrame:
    """Compare how often single-group responses end in a primed state.

    Among features called primed or unique (responses of one group only), the
    fraction that reaches the other group's control level is computed for
    A-only and B-only responders and compared with Fisher's exact test.

    This raw comparison is descriptive: the primed fraction of a group depends
    on how strongly and how precisely that group's responses are measured, so
    a group with stronger responses or more expressed genes can show more
    primed calls without any biological asymmetry. A stratified comparison is
    therefore also reported: features are grouped into ``n_bins`` quantile
    bins of the absolute log2 fold change of the responding group and, when
    ``baseMean`` is available, ``n_bins`` bins of mean expression, and the
    responding groups are compared within strata with the
    Cochran-Mantel-Haenszel test (common odds ratio ``mh_odds_ratio`` and
    ``cmh_pvalue``).
    """
    m, c = classification["model"], classification["case"]
    is_pr = m.isin(PRIMED_MODELS)
    a_pr = is_pr & c.isin([3, 4])
    a_un = (m == "unique") & c.isin([1, 2])
    b_pr = is_pr & c.isin([1, 2])
    b_un = (m == "unique") & c.isin([3, 4])
    a_sr, a_u, b_sr, b_u = (int(x.sum()) for x in (a_pr, a_un, b_pr, b_un))
    names = classification.attrs.get("group_names", ("A", "B"))
    table = pd.DataFrame(
        {
            "responding_group": [names[0], names[1]],
            "primed_group": [names[1], names[0]],
            "primed": [a_sr, b_sr],
            "unique": [a_u, b_u],
        }
    )
    table["fraction_primed"] = table["primed"] / (table["primed"] + table["unique"]).replace(0, np.nan)
    odds, pval = fisher_exact([[a_sr, a_u], [b_sr, b_u]])
    table["odds_ratio"] = odds
    table["fisher_pvalue"] = pval

    # stratified comparison
    mh_or, cmh_p, n_strata = float("nan"), float("nan"), 0
    sel = a_pr | a_un | b_pr | b_un
    lfc_a = classification.get("a_response_log2FoldChange")
    lfc_b = classification.get("b_response_log2FoldChange")
    if lfc_a is not None and lfc_b is not None and sel.sum() >= 4:
        resp_a = (a_pr | a_un)[sel].to_numpy()
        primed = (a_pr | b_pr)[sel].to_numpy()
        mag = np.where(resp_a, np.abs(lfc_a[sel].to_numpy(dtype=float)), np.abs(lfc_b[sel].to_numpy(dtype=float)))
        strata = _quantile_bins(mag, n_bins)
        if "baseMean" in classification.columns:
            bm = classification.loc[sel, "baseMean"].to_numpy(dtype=float)
            strata = strata * n_bins + _quantile_bins(bm, n_bins)
        tabs = []
        for k in np.unique(strata):
            w = strata == k
            tabs.append(np.array([[np.sum(resp_a[w] & primed[w]), np.sum(resp_a[w] & ~primed[w])],
                                  [np.sum(~resp_a[w] & primed[w]), np.sum(~resp_a[w] & ~primed[w])]]))
        mh_or, cmh_p, n_strata = _cmh(tabs)
    table["mh_odds_ratio"] = mh_or
    table["cmh_pvalue"] = cmh_p
    table["n_strata"] = n_strata
    table.attrs["odds_ratio"] = odds
    table.attrs["fisher_pvalue"] = pval
    table.attrs["mh_odds_ratio"] = mh_or
    table.attrs["cmh_pvalue"] = cmh_p
    return table

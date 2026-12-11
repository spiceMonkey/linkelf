"""Noise budget: the noise terms (RMS at the slicer) per source, several runs side by side."""

from __future__ import annotations

import numpy as np

from linkelf.viz.theme import INK2, new_axes, series_styles

__all__ = ["BUDGET_NAMES", "noise_budget"]

#: readable names of the budget terms: the report's fields and the engine Result's budget keys
BUDGET_NAMES = {
    "sgm_TX": "Tx noise", "sgm_N": "receiver noise", "sgm_rjit": "random jitter", "sgm_p_DD": "dual-Dirac jitter",
    "sgm_G": "Gaussian total", "sgm_isi": "residual ISI", "sgm_xt": "crosstalk", "sgm_Q": "ADC quantization",
    "sgm_isi_xt": "ISI and crosstalk", "sgm_Ani__isi_xt_noise": "all (A_ni / Q)",
    "sigma_tx_v": "Tx noise", "sigma_rx_v": "receiver noise", "sigma_rj_v": "random jitter",
    "sigma_dd_jitter_v": "dual-Dirac jitter", "sigma_gaussian_v": "Gaussian total", "sigma_isi_v": "residual ISI",
    "sigma_xtalk_v": "crosstalk", "sigma_adc_v": "ADC quantization",
}


def _terms(b) -> dict:
    if hasattr(b, "budget"):  # an engine Result
        b = b.budget
    return {k: (None if v is None else float(v)) for k, v in dict(b).items()}


def noise_budget(ax, budgets, *, ax_rel=None, reference=None, terms=None, names=None, styles=None, colors=None,
                 unit="mV", legend="lower center"):
    """Grouped horizontal bars of noise terms, and each run's relative difference from the reference.

    Parameters
    ----------
    ax : matplotlib.axes.Axes or None
        Where to draw (a new figure when None).
    budgets : dict or Mapping or Result
        Label -> mapping term -> sigma in V (or an engine :class:`~linkelf.engines.base.Result`, whose
        ``budget`` is used); one mapping alone is labelled "budget". ``None`` values are skipped.
    ax_rel : matplotlib.axes.Axes, optional
        Panel (sharing the y axis) for ``|run - reference| / reference`` per term on a log scale (zero
        drawn at 1e-17).
    reference : str, optional
        Reference label (its values are written next to its bars).
    terms : list of str, optional
        Terms and their order (default: :data:`BUDGET_NAMES` order, then any others).
    names : dict, optional
        Term -> display name (default :data:`BUDGET_NAMES`).
    styles, colors : dict, optional
    unit : {"mV", "V"}
    legend : str or None
        Legend placed above the panel at this anchor.

    Returns
    -------
    matplotlib.axes.Axes
    """
    if not isinstance(budgets, dict) or not all(isinstance(v, dict) or hasattr(v, "budget") for v in budgets.values()):
        budgets = {"budget": budgets}
    data = {lb: _terms(b) for lb, b in budgets.items()}
    labels = [lb for lb in data if any(v is not None for v in data[lb].values())]
    names = {**BUDGET_NAMES, **(names or {})}
    present = {t for lb in labels for t, v in data[lb].items() if v is not None}
    terms = list(terms) if terms else [t for t in names if t in present] + sorted(present - set(names))
    ax = new_axes(ax, figsize=(8, 0.42 * len(terms) + 1.5))
    scale = 1e3 if unit == "mV" else 1.0
    st = series_styles(labels, reference=reference, colors=colors, overrides=styles)
    h = 0.8 / max(1, len(labels))
    y0 = np.arange(len(terms))
    vals = {lb: np.array([data[lb].get(t) if data[lb].get(t) is not None else np.nan for t in terms]) * scale
            for lb in labels}
    for i, lb in enumerate(labels):
        off = (i - (len(labels) - 1) / 2) * h
        ax.barh(y0 + off, vals[lb], height=h * 0.85, color=st[lb]["color"], label=lb)
        if lb == reference:
            for y, v in zip(y0, vals[lb]):
                if np.isfinite(v):
                    ax.text(v, y + off, f" {v:.4g}", va="center", fontsize=7.5, color=INK2)
    ax.set_yticks(y0, [f"{names.get(t, t)}  ({t})" for t in terms])
    ax.invert_yaxis()
    ax.set_xlabel(f"sigma at the slicer ({unit})")
    ax.grid(axis="y", visible=False)
    if legend:
        ax.legend(loc=legend, bbox_to_anchor=(0.5, 1.02), ncol=len(labels))
    if ax_rel is not None and reference in vals:
        ref = vals[reference]
        for lb in labels:
            if lb == reference:
                continue
            with np.errstate(invalid="ignore", divide="ignore"):
                rel = np.abs(vals[lb] - ref) / np.abs(ref)
            ax_rel.scatter(np.where(rel > 0, rel, np.where(rel == 0, 1e-17, np.nan)), y0, s=30, color=st[lb]["color"], label=lb, zorder=3)
        ax_rel.set_xscale("log")
        ax_rel.set_xlim(1e-17, 1)
        ax_rel.set_xlabel(f"|run - {reference}| / {reference}")
        ax_rel.grid(axis="y", visible=False)
    return ax

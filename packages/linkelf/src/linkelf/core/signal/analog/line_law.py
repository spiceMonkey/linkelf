"""A line's per-length law against its strip's width: what a short interposer line's transfer takes, R_dc, the skin
effect's corner f_d, L_inf, C' and tan_delta, as functions of the width, from a field calculation's table.

**The law.** Each row of the table is the field calculation of one cross-section (C' by a 2-D method of moments, R(f) and L(f) by a
partial-element model with the ground plane's return), fitted to the causal law

    Z'(f) = R_dc sqrt(1 + j f / f_d) + j 2 pi f L_inf,        Y'(f) = 2 pi f C' (tan_delta + j)

(:func:`~linkelf.core.signal.analog.sparams.rlgc_line_s2p`, the law
:class:`~linkelf.blocks.network.RlgcLine` takes). Between the rows each of R_dc, f_d, L_inf and C' is a monotone cubic in log width of
its logarithm (each is a power law over a decade to first order: R_dc about 1 / w, C' about a plate's w / h plus a fringe), exact at
the rows. :attr:`LineWidthLaw.fit_tolerance` states the causal law's own error against the field's loss over its rows (the law's
single skin term misses a wide strip's proximity effect most), :meth:`LineWidthLaw.at` gives the law at a width and
:meth:`LineWidthLaw.width_for_z0` the width of a lossless impedance (the round trip). The width is the free variable a realization
pass moves, bounded by the process's rule table's minimum and a stated maximum.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from linkelf.core.signal.analog.circuit_contract import FreeVariable, check_values

__all__ = ["LineWidthLaw", "LINE_LAW_FIELDS"]

#: the per-length figures the law gives, by the names :class:`~linkelf.blocks.network.RlgcLine` takes
LINE_LAW_FIELDS = ("r_dc_ohm_per_mm", "skin_corner_hz", "l_h_per_mm", "c_f_per_mm")


@dataclass(frozen=True)
class LineWidthLaw:
    """A line's per-length law against its strip's width, from a field calculation's rows (module notes).

    Parameters
    ----------
    widths_m : tuple of float
        The rows' widths, increasing, m.
    r_dc_ohm_per_mm, skin_corner_hz, l_h_per_mm, c_f_per_mm : tuple of float
        Each row's causal law: R_dc, f_d, L_inf and C', per mm.
    tan_delta : float
        The dielectric's loss tangent (the stack's, the same at every width).
    width_min_m, width_max_m : float, optional
        The width's bounds (the rule table's minimum and a stated maximum); default the rows' first and last.
    fit_tolerance : float, default 0
        The causal law's largest relative error against the field calculation's loss over its rows (stated, not used).
    source : str, default ""

    Examples
    --------
    >>> law = LineWidthLaw((2e-6, 4e-6, 8e-6), (10.18, 5.154, 2.618), (9.8e9, 4.9e9, 2.7e9), (0.418e-9, 0.324e-9, 0.229e-9),
    ...                    (107e-15, 137e-15, 192e-15), 0.002)
    >>> v = law.at(4e-6)
    >>> round(v["c_f_per_mm"] * 1e15, 3), round(law.z0_ohm(4e-6), 2)
    (137.0, 48.63)
    >>> round(law.width_for_z0(law.z0_ohm(5e-6)) * 1e6, 9)
    5.0
    """

    widths_m: tuple
    r_dc_ohm_per_mm: tuple
    skin_corner_hz: tuple
    l_h_per_mm: tuple
    c_f_per_mm: tuple
    tan_delta: float
    width_min_m: float | None = None
    width_max_m: float | None = None
    fit_tolerance: float = 0.0
    source: str = ""

    def __post_init__(self):
        w = np.asarray(self.widths_m, dtype=float)
        if w.ndim != 1 or len(w) < 2 or not np.all(np.isfinite(w)) or not np.all(w > 0) or not np.all(np.diff(w) > 0):
            raise ValueError(f"a line law's widths are two or more, finite, above 0 and increasing, not {self.widths_m!r}")
        for name in LINE_LAW_FIELDS:
            v = np.asarray(getattr(self, name), dtype=float)
            if v.shape != w.shape or not np.all(np.isfinite(v)) or not np.all(v > 0):
                raise ValueError(f"a line law's {name} is one finite value above 0 per width, not {getattr(self, name)!r}")
        if not (math.isfinite(float(self.tan_delta)) and float(self.tan_delta) >= 0):
            raise ValueError(f"a loss tangent is finite and 0 or more, not {self.tan_delta!r}")
        lo, hi = self.bounds
        if not (w[0] * (1 - 1e-12) <= lo < hi <= w[-1] * (1 + 1e-12)):
            raise ValueError(f"a line law's width bounds ({lo!r}, {hi!r}) lie inside its rows' {w[0]!r} to {w[-1]!r}")

    @property
    def bounds(self) -> tuple:
        """The width's (low, high), m."""
        w = self.widths_m
        return (float(w[0] if self.width_min_m is None else self.width_min_m),
                float(w[-1] if self.width_max_m is None else self.width_max_m))

    def _interp(self, name: str, width_m):
        from scipy.interpolate import PchipInterpolator

        x = np.log(np.asarray(self.widths_m, dtype=float))
        y = np.log(np.asarray(getattr(self, name), dtype=float))
        return np.exp(PchipInterpolator(x, y)(np.log(width_m)))

    def at(self, width_m: float) -> dict:
        """The law at ``width_m``: ``r_dc_ohm_per_mm``, ``skin_corner_hz``, ``l_h_per_mm``, ``c_f_per_mm`` and ``tan_delta``.

        Raises
        ------
        ValueError
            A width outside the law's bounds.
        """
        w = float(width_m)
        lo, hi = self.bounds
        if not (lo * (1 - 1e-12) <= w <= hi * (1 + 1e-12)):
            raise ValueError(f"a width of {width_m!r} m is outside the line law's {lo:.6g} to {hi:.6g} m")
        out = {name: float(self._interp(name, w)) for name in LINE_LAW_FIELDS}
        out["tan_delta"] = float(self.tan_delta)
        return out

    def z0_ohm(self, width_m: float) -> float:
        """The lossless impedance sqrt(L_inf / C') at ``width_m``, ohm."""
        v = self.at(width_m)
        return math.sqrt(v["l_h_per_mm"] / v["c_f_per_mm"])

    def width_for_z0(self, z0_ohm: float) -> float:
        """The width whose lossless impedance is ``z0_ohm`` (it falls as the strip widens), m.

        Raises
        ------
        ValueError
            An impedance no width inside the bounds gives.
        """
        from scipy.optimize import brentq

        lo, hi = self.bounds
        z_hi, z_lo = self.z0_ohm(lo), self.z0_ohm(hi)
        if not (z_lo <= float(z0_ohm) <= z_hi):
            raise ValueError(f"a lossless impedance of {z0_ohm!r} ohm is outside the {z_lo:.6g} to {z_hi:.6g} ohm the widths give")
        return float(brentq(lambda w: self.z0_ohm(w) - float(z0_ohm), lo, hi, xtol=1e-15, rtol=1e-13))

    def free_variables(self, value_m: float, bounds=None) -> tuple:
        """The width, seeded at ``value_m``, bounded by ``bounds`` (``(low, high[, source])``) or the law's own."""
        lo, hi = self.bounds
        b = tuple(bounds) if bounds is not None else (lo, hi, "the line law's widths")
        src = str(b[2]) if len(b) > 2 else "the line law's widths"
        return (FreeVariable("width_m", float(value_m), float(b[0]), float(b[1]), "m", src),)

    def realize(self, value_m: float, values=None) -> dict:
        """The law at the width ``values`` names (``{"width_m": w}``), or at ``value_m`` where it names none; with the width."""
        v = check_values(self.free_variables(value_m, (0.0, math.inf)), values)
        w = float(v.get("width_m", value_m))
        return {"width_m": w, **self.at(w)}

    @classmethod
    def from_table(cls, table: dict) -> "LineWidthLaw":
        """The law from a table (``rows``, each with ``width_m`` and the law's figures; ``tan_delta``."""
        rows = sorted(table["rows"], key=lambda r: float(r["width_m"]))
        cols = {name: tuple(float(r[name]) for r in rows) for name in LINE_LAW_FIELDS}
        tol = max((float(r.get("fit_alpha_max_rel_error", 0.0)) for r in rows), default=0.0)
        return cls(tuple(float(r["width_m"]) for r in rows), **cols, tan_delta=float(table["tan_delta"]),
                   width_min_m=table.get("width_min_m"), width_max_m=table.get("width_max_m"), fit_tolerance=tol,
                   source=str(table.get("source", "")))

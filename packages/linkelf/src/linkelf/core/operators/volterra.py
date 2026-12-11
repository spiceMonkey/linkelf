"""The Volterra form: a function of a window of samples as a sum of products of them.

Over a window ``x[n], x[n - 1], ..., x[n - span + 1]`` (newest first, as a FIR reads it), the form of orders 1 to K is

    y[n] = h0 + sum_i h_i x_i + sum_{i <= j} h_ij x_i x_j + sum_{i <= j <= k} h_ijk x_i x_j x_k + ...

one coefficient per product of distinct indices up to their order, so a span of 5 has 5, 15 and 35 terms of orders 1, 2 and 3.
It has memory, which a transfer curve has not (a curve is one sample in and one out), so it is a module of its own
beside :mod:`~linkelf.core.operators.transfer_curves`. No engine knows it. It has three jobs, each where the linear FFE does the
same one:

- evaluating it on a window (:func:`volterra_evaluate`): the Rx nonlinear FFE, on ADC samples, which are not from a finite set;
- fitting its coefficients to input and output samples (:func:`volterra_fit`): least squares, since the form is linear in its
  coefficients;
- filling a 2D LUT from it (:func:`lut2d_from_volterra`): the DPD FFE filled with fewer coefficients than it has entries.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations_with_replacement

import numpy as np

from linkelf.core.operators.lut import Lut2d, lut2d_from_function

__all__ = ["VolterraForm", "volterra_products", "volterra_terms", "volterra_evaluate", "volterra_fit", "lut2d_from_volterra"]


def volterra_products(span: int, orders) -> list[tuple[int, ...]]:
    """The products of the form, each a tuple of window indices (nondecreasing), by order and then in lexicographic order; order 0
    is the constant, the empty tuple.

    Examples
    --------
    >>> volterra_products(2, (1, 2))
    [(0,), (1,), (0, 0), (0, 1), (1, 1)]
    >>> len(volterra_products(5, (2,))), len(volterra_products(5, (3,)))
    (15, 35)
    """
    out = []
    for k in sorted({int(o) for o in orders}):
        if k < 0:
            raise ValueError("orders are 0 or more")
        out += [tuple(c) for c in combinations_with_replacement(range(int(span)), k)]
    return out


def volterra_terms(window, orders=(1, 2, 3)) -> np.ndarray:
    """The regressors of the form: each product of a window's samples, as columns.

    Parameters
    ----------
    window : array_like
        Shape (n, span), each row a window newest first.
    orders : sequence of int, default (1, 2, 3)

    Returns
    -------
    numpy.ndarray
        Shape (n, n_terms), in the order of :func:`volterra_products`.

    Examples
    --------
    >>> volterra_terms([[2.0, 3.0]], (0, 1, 2)).tolist()
    [[1.0, 2.0, 3.0, 4.0, 6.0, 9.0]]
    """
    w = np.asarray(window, dtype=float)
    if w.ndim != 2:
        raise ValueError("a window is (n, span)")
    cols = []
    for p in volterra_products(w.shape[1], orders):
        c = np.ones(w.shape[0])
        for i in p:
            c = c * w[:, i]
        cols.append(c)
    return np.stack(cols, axis=1) if cols else np.zeros((w.shape[0], 0))


@dataclass(frozen=True, eq=False)
class VolterraForm:
    """A Volterra form over a window: its span, its orders and one coefficient per product (:func:`volterra_products`).

    Raises
    ------
    ValueError
        A coefficient count that does not match the span and orders.

    Examples
    --------
    >>> f = VolterraForm(2, (1, 2), [1.0, 0.5, 0.0, 0.1, 0.0])
    >>> f.n_terms, float(volterra_evaluate(f, [[1.0, 2.0]])[0])        # 1 + 0.5 * 2 + 0.1 * 1 * 2
    (5, 2.2)
    """

    span: int
    orders: tuple
    coefficients: np.ndarray

    def __post_init__(self):
        orders = tuple(sorted({int(o) for o in self.orders}))
        c = np.asarray(self.coefficients, dtype=float).ravel()
        n = len(volterra_products(int(self.span), orders))
        if c.size != n:
            raise ValueError(f"a span of {self.span} and orders {orders} have {n} coefficients, not {c.size}")
        object.__setattr__(self, "span", int(self.span))
        object.__setattr__(self, "orders", orders)
        object.__setattr__(self, "coefficients", c)

    @property
    def n_terms(self) -> int:
        return int(self.coefficients.size)

    @property
    def products(self) -> list[tuple[int, ...]]:
        return volterra_products(self.span, self.orders)


def volterra_evaluate(form: VolterraForm, window) -> np.ndarray:
    """The form on each window (shape (n, span), newest first): ``volterra_terms(window) @ coefficients``."""
    w = np.asarray(window, dtype=float)
    if w.ndim != 2 or w.shape[1] != form.span:
        raise ValueError(f"a window of the form is (n, {form.span})")
    return volterra_terms(w, form.orders) @ form.coefficients


def volterra_fit(window, target, *, orders=(1, 2, 3), weights=None) -> VolterraForm:
    """The least-squares coefficients of the form from input windows to output samples (it is linear in them).

    Parameters
    ----------
    window : array_like
        Shape (n, span), newest first.
    target : array_like
        The output of each window, shape (n,).
    orders : sequence of int, default (1, 2, 3)
    weights : array_like, optional
        A weight per window: the fit minimizes ``sum w (y - target)^2``.

    Returns
    -------
    VolterraForm

    Raises
    ------
    ValueError
        Fewer windows than coefficients, or a target of another length.

    Examples
    --------
    >>> rng = np.random.default_rng(0)
    >>> w = rng.choice([-1.0, -1 / 3, 1 / 3, 1.0], size=(400, 2))
    >>> y = 0.9 * w[:, 0] + 0.2 * w[:, 1] - 0.05 * w[:, 0] ** 3
    >>> np.round(volterra_fit(w, y, orders=(1, 3)).coefficients, 9).tolist() == [0.9, 0.2, -0.05, 0.0, 0.0, 0.0]
    True
    """
    w = np.asarray(window, dtype=float)
    y = np.asarray(target, dtype=float).ravel()
    if w.ndim != 2 or w.shape[0] != y.size:
        raise ValueError("a window per target: (n, span) and (n,)")
    a = volterra_terms(w, orders)
    if a.shape[0] < a.shape[1]:
        raise ValueError(f"{a.shape[0]} windows for {a.shape[1]} coefficients")
    if weights is not None:
        s = np.sqrt(np.asarray(weights, dtype=float).ravel())
        a, y = a * s[:, None], y * s
    coef, *_ = np.linalg.lstsq(a, y, rcond=None)
    return VolterraForm(w.shape[1], tuple(orders), coef)


def lut2d_from_volterra(form: VolterraForm, levels, *, main: int = 0) -> Lut2d:
    """The 2D LUT the form gives: each entry the form on its window's levels.

    Parameters
    ----------
    form : VolterraForm
    levels : array_like
        The level of each symbol.
    main : int, default 0
        The main symbol's place in the window (:class:`~linkelf.core.operators.lut.Lut2d`).

    Returns
    -------
    Lut2d

    Examples
    --------
    >>> t = lut2d_from_volterra(VolterraForm(2, (1,), [1.0, 0.25]), [-1.0, 1.0])
    >>> t.values.tolist()
    [[-1.25, -0.75], [0.75, 1.25]]
    """
    return lut2d_from_function(lambda w: volterra_evaluate(form, w), levels, form.span, main=main)

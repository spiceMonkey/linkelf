"""Plots of LinkElf results: curves with difference panels, frequency responses, tap weights, observables, noise spectra
and budgets, bathtubs and eyes.

Plain functions that draw on a matplotlib ``Axes`` (``ax=``; a new figure when omitted) and return
it, so they compose: an engine's eye contour drawn over a time-domain eye density, a reference curve
under LinkElf's with a difference panel below. They take plain arrays or LinkElf's data types
(:class:`~linkelf.core.types.Response`, :class:`~linkelf.core.types.Spectrum`,
:class:`~linkelf.core.types.Distribution`, an engine :class:`~linkelf.engines.base.Result`), and
several curves as a dict keyed by label. One shared look (:mod:`linkelf.viz.theme`): light
background, a fixed categorical palette, a wide grey reference curve. Plots are a layer of their own, with no
superclass: they read results and change none, and blocks and engines never import them.

matplotlib is an optional dependency (``pip install linkelf[viz]``) imported only when a function
draws, so ``import linkelf`` and ``import linkelf.viz`` never need it.

Modules:

- :mod:`~linkelf.viz.theme`: palette, rcParams, :func:`~linkelf.viz.theme.style` context,
  :func:`~linkelf.viz.theme.series_styles`, :func:`~linkelf.viz.theme.save`;
- :mod:`~linkelf.viz.curves`: :func:`~linkelf.viz.curves.compare` (overlay and difference panel),
  :func:`~linkelf.viz.curves.pulse_response`, :func:`~linkelf.viz.curves.frequency_response`,
  :func:`~linkelf.viz.curves.noise_psd`, :func:`~linkelf.viz.curves.distribution`, :func:`~linkelf.viz.curves.bathtub`;
- :mod:`~linkelf.viz.taps`: :func:`~linkelf.viz.taps.tap_weights`;
- :mod:`~linkelf.viz.observe`: :func:`~linkelf.viz.observe.observable`, and :func:`~linkelf.viz.observe.recorded`, which finds it
  in a run;
- :mod:`~linkelf.viz.eye`: :func:`~linkelf.viz.eye.eye_density`, :func:`~linkelf.viz.eye.eye_contour`,
  :func:`~linkelf.viz.eye.eye_contour_levels`;
- :mod:`~linkelf.viz.budget`: :func:`~linkelf.viz.budget.noise_budget`.
"""

from linkelf.viz.budget import noise_budget
from linkelf.viz.curves import bathtub, compare, distribution, frequency_response, noise_psd, pulse_response
from linkelf.viz.eye import eye_contour, eye_contour_levels, eye_density
from linkelf.viz.observe import observable, recorded
from linkelf.viz.taps import tap_weights
from linkelf.viz.theme import save, series_styles, style

__all__ = ["style", "series_styles", "save", "compare", "pulse_response", "frequency_response", "tap_weights", "observable",
           "recorded", "noise_psd", "distribution", "bathtub", "eye_density", "eye_contour", "eye_contour_levels", "noise_budget"]

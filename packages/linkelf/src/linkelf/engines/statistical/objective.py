"""The statistical engine's figure of merit as an objective: its bounds and its value.

:class:`SignalToNoise` reads a candidate's observables and holds what the evaluator must not: the arithmetic of the two
upper bounds on the figure (802.3 93A.1.6, Eq. 93A-36) and the choice of how the figure is read. The noise terms stay
in :mod:`linkelf.engines.statistical.candidate` and the crosstalk kernels in :mod:`linkelf.engines.statistical.noise`.
"""

from __future__ import annotations

import math

import numpy as np

from linkelf.engines.base import Objective
from linkelf.engines.statistical import candidate as CD

__all__ = ["Margin", "SignalToNoise"]


class SignalToNoise(Objective):
    """The figure of merit of 802.3 93A.1.6: the available signal over the RMS of the noise terms, in dB (Eq. 93A-36).

    Every noise term adds, so a figure computed from some of the terms is an upper bound on the whole figure:
    :meth:`bound` gives two of those, and a candidate whose bound is below the best so far cannot win.

    Parameters
    ----------
    xtalk : {"worst_phase", "spectral"}
        The crosstalk term's model (Eqs. 93A-33 and 93A-34, or the frequency-domain integral of Annex 178A):
        ``model`` of :func:`~linkelf.engines.statistical.noise.fom_xtalk_sigma_v`.
    par : Parameters
        The working records of the run. The figure reads them when it is computed: the eye limit
        ``par.search.min_veo_test_mv`` can change between passes of a search.
    thru : Rec
        The THRU channel, for a figure read from the eye.
    eye : bool, default False
        Read the figure from the eye in the timing window ``T_O`` (:func:`~linkelf.engines.statistical.candidate.figure_of_merit`).
    solved : bool, default False
        The Rx FFE's solve has the figure already (802.3 178A): :meth:`value` passes it on and :attr:`stages` is empty,
        since the work a bound could save is done.
    """

    name = "signal_to_noise"
    needs = frozenset(("A_s", "precursors", "far_cursors", "sigma_isi", "total_noise_rms", "sigma_N", "sigma_TX",
                       "cursor_i", "sbr", "FOM"))

    def __init__(self, *, xtalk, par, thru, eye=False, solved=False):
        self.xtalk, self.par, self.thru, self.eye, self.solved = xtalk, par, thru, eye, solved
        self.stages = () if solved else ("rx_ffe", "dfe")

    def bound(self, stage, partial):
        """An upper bound on the figure, in dB.

        ``"rx_ffe"``: the signal over the residual cursors outside the DFE's span, known before the DFE. ``"dfe"``:
        the signal over the ISI left after the DFE, all other noise terms left out.

        Parameters
        ----------
        stage : str
        partial : Observation
            ``values`` holds ``A_s`` and, at ``"rx_ffe"``, ``precursors`` and ``far_cursors``, at ``"dfe"``, ``sigma_isi``.

        Returns
        -------
        float
            Infinite at any other stage.

        Examples
        --------
        >>> from linkelf.core.parameters import Parameters
        >>> from linkelf.engines.statistical.records import Rec
        >>> from linkelf.engines.statistical.evaluate import Observation
        >>> par = Parameters()
        >>> par.signal.sigma_x = 1.0
        >>> fom = SignalToNoise(xtalk="spectral", par=par, thru=Rec())
        >>> v = Rec(A_s=0.5, precursors=np.array([0.03]), far_cursors=np.array([0.04]), sigma_isi=0.05)
        >>> partial = Observation({}, "partial", values=v)
        >>> round(float(fom.bound("rx_ffe", partial)), 6), round(float(fom.bound("dfe", partial)), 6)
        (20.0, 20.0)
        """
        v = partial.values
        if stage == "rx_ffe":
            sigma = self.par.signal.sigma_x * np.linalg.norm(np.r_[v.precursors, v.far_cursors])
            with np.errstate(divide="ignore", invalid="ignore"):
                return 20 * np.log10(np.abs(v.A_s) / np.float64(sigma))
        if stage == "dfe":
            with np.errstate(divide="ignore"):
                return 20 * np.log10(v.A_s / v.sigma_isi)
        return math.inf

    def value(self, obs):
        """The figure in dB, or None when the candidate is dropped (the eye is below its limit)."""
        v = obs.values
        if self.solved:
            return v.FOM
        return CD.figure_of_merit(v, self.par, self.eye, self.thru, v.sbr)


class Margin(Objective):
    """The slicer margin at the detector error ratio of each candidate, from its final interference-and-noise PDF (93A.1.7),
    about 1 s a candidate.

    The figure of merit's solves and its eye rule decide which candidates reach a figure; this objective then reads the margin where
    the figure of merit would be read. It has no bound, so an optimizer gets no early skip from it.

    Parameters
    ----------
    fom : SignalToNoise, optional
        Whose solves and crosstalk model the candidates go through. None: the run's own, given by the engine.

    Examples
    --------
    >>> Margin().name, Margin().stages, Margin().bound("dfe", None)
    ('margin', (), inf)
    """

    name = "margin"
    needs = frozenset(("margin_db",))
    stages = ()
    final = True  #: the evaluator computes the margin for a candidate that reaches a figure

    def __init__(self, fom=None):
        self.fom = fom

    @property
    def xtalk(self):
        return self.fom.xtalk

    def on(self, fom) -> "Margin":
        """The same objective through ``fom``'s solves."""
        return Margin(fom)

    def value(self, obs):
        """The margin in dB, as the evaluator put it in ``obs.values``; None for a candidate that has none."""
        v = obs.values.get("margin_db")
        return None if v is None else float(np.min(np.real(v)))     # a walk's run gives a list: its worst

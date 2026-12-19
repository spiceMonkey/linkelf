"""The equalizer contract: what every block that applies taps says of its hardware.

**One set of algorithms, several implementations**: the mixed-signal equalizers use the same algorithms as the
DSP ones. The algorithms are the core's and stay what they are: the MMSE FFE and DFE and zero forcing
(:mod:`~linkelf.core.signal.dsp.taps`, :func:`~linkelf.core.signal.dsp.adapt.solve_taps`), the adaptation loops
(:class:`~linkelf.engines.adapters.EqualizerAdaptation`) and the designs' own solves. The implementations are blocks that apply taps:
the DSP blocks :class:`~linkelf.blocks.tx_dsp.TxFfe` (a FIR before the DAC), :class:`~linkelf.blocks.receiver.SymbolFFE` (a FIR after
the sampler) and :class:`~linkelf.blocks.receiver.DecisionFeedback` (an exact subtraction at the slicer), and the mixed-signal blocks
beside them (a Tx FFE in the driver, an analog Rx FFE, an analog DFE). Each takes its taps as the DSP block does (built with
``taps=``, from a fixed solve, or on a Live adapter's route), so the same solver drives every one of them; what differs is what its
hardware does with the taps it is given, which it says through this contract, :class:`TapEqualizer`:

- ``equalizer_role``: ``"tx_ffe"``, a transmitter's FFE; ``"ffe"``, a receiver's feed-forward equalizer (after the sampler, or in the
  continuous-time path before it); ``"dfe"``, the decision feedback at the slicer (:data:`EQUALIZER_ROLES`).
- :meth:`TapEqualizer.realized_taps`: the taps its hardware applies for the taps asked (a tap DAC's codes, range and resolution,
  :mod:`~linkelf.core.signal.ams.tap_dac`; a driver's segments). The block applies the realized taps in both views and reports both;
  an adapter keeps updating the taps asked, as a hardware loop updates its codes. The ideal blocks return the taps unchanged.
- :meth:`TapEqualizer.tap_basis`: what each of its taps does to the link's pulse at the decision
  (:class:`~linkelf.core.signal.dsp.basis.FfeBasis`, :class:`~linkelf.core.signal.dsp.basis.DfeBasis`), which a solve takes so that it
  solves for this hardware. None is the ideal basis (the UI-spaced FIR, the feedback that cancels its own post-cursor),
  on which the solve is the solve as it was, to the bit. A basis carries the block's own timing and noise terms where it has them
  (each counted once, each block adding only its own).
- :attr:`TapEqualizer.equalizer_level`: which level it runs at, one of :data:`EQUALIZER_LEVELS`: ``"off"``, ``"ideal"``, ``"system"``
  (behavioural parameters from a datasheet or a spec), ``"circuit"`` (a topology).

**Switches, the same words for every block** (the CTLE's and the TIA's pattern):

- ``bypass``: off. A Tx FFE or an Rx FFE is a through; a DFE is its plain slicer, since a slicer has no through (it makes the
  decisions): bypassed, its taps go and it stays the decision device.
- the system level: behavioural parameters, each defaulting to the ideal block, so that a block built with its defaults is the
  ideal block to the bit (``equalizer_level`` ``"ideal"``);
- the circuit level, a switch kept for later: ``circuit``, a topology of the family's contract built from the block's response and
  its loading or refused with :class:`~linkelf.core.signal.analog.circuit_contract.UnrealizableResponse`, attached by
  ``with_circuit(topology, **device)``; its own noise and large-signal law each a further switch, ``circuit_noise`` and
  ``circuit_compression``, as the CTLE's and the TIA's are. The mixed-signal equalizers are built at their system level, every
  analog limit a behavioural parameter (of the analog circuits only the TIA's and the CTLE's are modelled), so no
  equalizer has a topology yet and none runs at ``"circuit"``.

**The engines.** The time domain runs everything. The statistical walk takes the linear parts (realized taps, the basis, a feedback's
residue as ISI from the decisions, poles, noise as a Gaussian at the decision) and refuses a part that is not linear, naming it.
A DFE block may give a clock recovery its edge samples with the feedback read at the edge instant, as
``observables["edges"]`` in the sampler's form ``(first_ui, values)``: the clock recovery then reads its edges from the DFE block.
"""

from __future__ import annotations

from typing import ClassVar

import numpy as np

__all__ = ["TapEqualizer", "EQUALIZER_ROLES", "EQUALIZER_LEVELS"]

#: what a block of the contract is to a link: a transmitter's FFE, a receiver's FFE, the decision feedback at the slicer
EQUALIZER_ROLES = ("tx_ffe", "ffe", "dfe")

#: the levels a block of the contract runs at, the words a profile's rows use
EQUALIZER_LEVELS = ("off", "ideal", "system", "circuit")


class TapEqualizer:
    """The equalizer contract, with the ideal hardware's answers: a block that applies taps inherits it beside
    :class:`~linkelf.blocks.base.Block` and overrides what its hardware does otherwise.

    Attributes
    ----------
    equalizer_role : {"tx_ffe", "ffe", "dfe"}
        What it is to a link (:data:`EQUALIZER_ROLES`), a class attribute.

    Notes
    -----
    The ideal answers: :meth:`realized_taps` the taps as asked, :meth:`tap_basis` None (the ideal basis), :attr:`equalizer_level`
    ``"off"`` when bypassed and ``"ideal"`` otherwise. A mixed-signal block overrides them from its own parameters: its tap DAC
    (:mod:`~linkelf.core.signal.ams.tap_dac`), its paths' responses and noise, its feedback's settling, its level's switches.

    Examples
    --------
    >>> from linkelf.blocks import DecisionFeedback, SymbolFFE
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> ffe = SymbolFFE("ffe", np.array([-0.1, 1.0, -0.2]), tb, cursor=1)
    >>> ffe.equalizer_role, ffe.equalizer_level, ffe.realized_taps().tolist(), ffe.tap_basis() is None
    ('ffe', 'ideal', [-0.1, 1.0, -0.2], True)
    >>> dfe = DecisionFeedback("dfe", np.array([-1.0, 1.0]), tb, taps=(0.3,))
    >>> off = dfe.with_settings(bypass=True)
    >>> off.equalizer_level, off.taps, ffe.with_settings(bypass=True).equalizer_level
    ('off', (), 'off')
    """

    equalizer_role: ClassVar[str] = ""

    def realized_taps(self, taps=None) -> np.ndarray:
        """The taps its hardware applies for ``taps`` (None: the block's own ``taps``). The ideal hardware applies them as asked:
        the same values, to the bit.

        Parameters
        ----------
        taps : array_like, optional

        Returns
        -------
        numpy.ndarray
        """
        return np.asarray(self.taps if taps is None else taps, dtype=float)

    def tap_basis(self, pulse=None):
        """What each of its taps does at the decision, for a solve (:mod:`~linkelf.core.signal.dsp.basis`): an
        :class:`~linkelf.core.signal.dsp.basis.FfeBasis` for an FFE, a :class:`~linkelf.core.signal.dsp.basis.DfeBasis` for a DFE,
        or None, the ideal basis.

        Parameters
        ----------
        pulse : SolvePulse, optional
            The pulse the solve works from (:class:`~linkelf.core.signal.dsp.basis.SolvePulse`), which an FFE in the
            continuous-time path puts through each of its taps' paths. The ideal blocks do not read it.

        Returns
        -------
        FfeBasis or DfeBasis or None
            None here: the ideal basis, on which a solve is the solve as it was, to the bit.
        """
        return None

    @property
    def equalizer_level(self) -> str:
        """Which level it runs at (:data:`EQUALIZER_LEVELS`): ``"off"`` bypassed, else ``"ideal"`` here."""
        return "off" if self.bypass else "ideal"

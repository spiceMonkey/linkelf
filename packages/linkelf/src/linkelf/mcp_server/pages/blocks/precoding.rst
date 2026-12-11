TxPrecoder and RxPrecodingDecoder
=================================

:class:`~linkelf.blocks.tx_dsp.TxPrecoder` is in ``linkelf.blocks.tx_dsp`` and :class:`~linkelf.blocks.receiver.RxPrecodingDecoder`
in ``linkelf.blocks.receiver``.

What it models
--------------

The precoding of a PAM4 lane (P802.3dj D3.3 176.7.1.2): the transmitting PMA applies 1/(1+D) mod 4 to the Gray-coded symbols, and the
receiving PMA applies (1+D) mod 4 to its decisions before the inverse Gray map. Each side is enabled on its own, per lane and per
direction, through link training; the draft's receiver tests and transmitter functional test enable it when the receiver asks for it
(180.9.8, 180.9.14, 180.9.15 and Clauses 181 to 183). :class:`~linkelf.blocks.tx_dsp.TxPrecoder` sits ahead of the level table, on its
own in front of a transmitter that takes symbols, or as a :doc:`PamTransmitter <pam_transmitter>`'s ``precoder``;
:class:`~linkelf.blocks.receiver.RxPrecodingDecoder` is the last block of the through path, right after the block that decides.

Model and equations
-------------------

On symbols :math:`G(j)` and :math:`P(j)` in 0 to 3 (:mod:`linkelf.core.signal.dsp.precoding`):

.. math::

   P(j) = \big(G(j) - P(j-1)\big) \bmod 4, \qquad \hat G(j) = \big(\hat P(j) + \hat P(j-1)\big) \bmod 4,

with :math:`P(-1) = 0` at both ends. 176.7.1.2 defers the precoder's detail to 802.3 135.5.7.2, which LinkElf does not cover: this is LinkElf's
reading of the transfer function, on the Gray-coded symbols (176.7.1 lists the Gray map and then precoding). A decision error
:math:`e(j) = \hat P(j) - P(j) \bmod 4` gives the decoded error :math:`e(j) + e(j-1) \bmod 4`
(:func:`~linkelf.core.signal.dsp.precoding.decoded_errors`): one error becomes two adjacent ones, and a burst of errors that alternate
in sign, as a DFE's error propagation gives them, becomes two, at its ends.

Knobs
-----

.. block-knobs: TxPrecoder

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``name``
     - —
     - required
     - unique in the link
     - Block name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The grid; it works at one symbol per UI.
   * - ``n_levels``
     - —
     - ``4``
     - 2 or more
     - M of the mod-M precoder: enabled, its transmitter's levels. :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree on it.
   * - ``enabled``
     - —
     - ``False``
     - True, False
     - Whether it precodes. Off, it is a through, and a transmitter with it gives today's numbers to the last bit.

.. block-knobs: RxPrecodingDecoder

.. list-table::
   :header-rows: 1
   :widths: 16 8 14 22 40

   * - Field
     - Unit
     - Default
     - Range
     - Meaning
   * - ``name``
     - —
     - required
     - unique in the link
     - Block name.
   * - ``timebase``
     - —
     - required
     - :class:`~linkelf.core.types.TimeBase`
     - The grid.
   * - ``n_levels``
     - —
     - ``4``
     - 2 or more
     - M of the mod-M decoder: enabled, its lane's levels. :func:`~linkelf.system.config.configure` refuses a lane whose blocks disagree on it.
   * - ``enabled``
     - —
     - ``False``
     - True, False
     - Whether it decodes. Off, its decisions are those of the block before it.

Noise
-----

None.

Engine views
------------

**Time-domain engine (process view).** The precoder: a ``"symbols"`` chunk in and out, its state the last precoded symbol. The
decoder: the decision block's ``"samples"`` chunk passes through, and the engine gives it that block's decisions each step
(``SettingUpdate("decisions", ...)``); its ``"symbols"`` observable, the decoded symbols, is what the run counts. A clock recovery
that would observe the decoder is refused (it reads the slicer's own decisions); a run whose transmitter precodes and whose receiver
does not decode, or the other way round, warns.

**Statistical engine, on a link.** Enabled, each is taken as off, with one warning that names them (:func:`~linkelf.engines.statistical.walk.precoding_stages`, :func:`~linkelf.engines.statistical.walk.precoding_warning`), on the pulse
path and on the pattern path alike. Precoded symbols that are independent and equally likely are so again, so the slicer margin, A_ni and the
error ratio at the detector are those of the link with precoding off, to the bit; the margin judges the detector before any decoding (the
target detector error ratio of 178A.1.9.2 is the probability of the initial error of a burst). The decoded error ratio is not given:
it depends on the bursts of a DFE's error propagation, which neither path models, and the record below shows it from 0.55 to 2.03
times the unprecoded one. So a run's error ratios on a precoded link are named as the detector's (``detector_ser``,
``detector_ber``, and ``detector_ser_error`` and ``detector_level_ser`` on the pattern path), and the ``Ber`` objective, which reads
``ber``, is refused with a message that names the time-domain engine. The pattern path's noiseless pass runs with the precoder off
(each decision is labelled by the symbol sent), and it passes over the decoder. The precoder on its own in front of a transmitter is
refused like any block ahead of it, enabled or not: the transmit DSP is read from the transmitter, so give it as the transmitter's
``precoder``.

**Statistical engine, on a sheet.** No counterpart: a sheet's parameters hold no precoding. A link built from a sheet that precodes is
lowered as if precoding were off (:func:`~linkelf.system.lower.lower`), which names the blocks in the setup's ``precoded``, and the
run's provenance gives the walk's warning, so the two entries agree.

**Linear view.** None.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``enabled``
     - Precodes, decodes.
     - None.
     - Taken as off, with a warning; error ratios at the detector only.

Loop and modes
--------------

No loop. :func:`~linkelf.system.stressed_rx.with_precoding` turns both ends of a lane on or off (adding a precoder to the transmitter
and a decoder after the decision where there are none); the functional test (:func:`~linkelf.system.functional_test.run_functional_test`)
and the stressed receiver test (:func:`~linkelf.system.stressed_rx.run_stressed_receiver`) take a ``precoding`` option.

Relation to the standard
------------------------

P802.3dj D3.3 176.7.1.2 (and 177.4.8.2 for the inner FEC): 1/(1+D) mod 4, enabled per lane and direction. 135.5.7.2, which it defers
to, is not covered by LinkElf: it would settle the algorithm's own statement (the subtraction's order), the precoder's state when it is enabled
or reset, and whether lanes share it (here each lane has its own).

Validation
----------

- Tests: the round trip on every pattern, chunked as one, the decoder's two errors per decision error, the
  alternating burst's two, the refusals.
- Tests: the blocks alone and in a transmitter, off a through to the last bit, enabled and disabled per
  lane, the engine's decisions to the decoder in both modes, the warnings and refusals.
- what a DFE's error propagation
  makes of precoding.
- the statistical engine's pulse path, pattern path, linearized screen and sheet path of a
  precoded link equal those of the link with precoding off, to the bit, with one warning; the detector's error ratio against the
  time domain's slicer error ratio with the decoder on; the ``Ber`` objective's refusals.

Not modelled
------------

The link training that enables it, a precoder that is switched during a run.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, SettingUpdate, TimeBase
>>> from linkelf.blocks import RxPrecodingDecoder, TxPrecoder
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
>>> pre, dec = TxPrecoder("pre", tb, enabled=True), RxPrecodingDecoder("dec", tb, enabled=True)
>>> sent = np.array([3, 1, 0, 2, 2, 3])
>>> p = pre.process(Chunk(sent, 0, tb, "symbols", ""), 0).out.values
>>> p.tolist()
[3, 2, 2, 0, 2, 1]
>>> r = dec.process(Chunk(np.zeros(6), 0, tb, "samples", "V"), 0, (SettingUpdate("decisions", p, 0),))
>>> r.observables["symbols"].tolist() == sent.tolist()
True

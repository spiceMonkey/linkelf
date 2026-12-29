DriverFfe
=========

:class:`~linkelf.blocks.analog.DriverFfe` is in ``linkelf.blocks.analog``; its law is in :mod:`linkelf.core.signal.ams.driver_ffe`.

What it models
--------------

The transmitter's FFE built by its driver, at the system level or with its output stage
built from its circuit: a voltage-mode driver
is a row of identical segments at the output pad, each driving the data or a delayed copy of it, so each tap is a group of segments
and its weight that group's share; the copies add at the output node. It is a :doc:`TxFfe <tx_ffe>` (a subclass), so it goes where a
Tx FFE goes, a :doc:`PamTransmitter <pam_transmitter>`'s ``ffe``, and speaks the equalizer contract
(:class:`~linkelf.blocks.equalizer.TapEqualizer`) in the role ``"tx_ffe"``. It lives inside the transmitter, not after it, because
every tap is retimed on the transmitter's clock: the clock's jitter, the transmitter's own, is common to all the taps, and only what
each tap's path adds is its own.

Its behavioural parameters, each off by default:

- the **weights**: continuous (the default), normalized to the driver's peak (``normalize_peak``), or each tap a whole number of the
  driver's N segments (``segments``), the main tap taking the rest;
- each tap's **skew**, its path's static delay error against the others (``tap_skew_ui``);
- each tap's **own random jitter**, white and independent of the clock's and of the other taps' (``tap_jitter_rms_ui``);
- the **output node's pole**, which every tap's current sees (``pole_hz``);
- the **output impedance** per setting, reported for the port that drives the link (``output_ohm``).

Built with its defaults it is :doc:`TxFfe <tx_ffe>` to the bit, alone and in a transmitter, in both engines. With any
parameter away from its default its ``equalizer_level`` is ``"system"``; with a circuit
(:meth:`~linkelf.blocks.analog.DriverFfe.with_circuit`) it is ``"circuit"``.

Its taps come from the same solve the designs use for a Tx FFE: zero forcing or MMSE on the link's pulse
(:func:`~linkelf.core.signal.dsp.taps.zf_ffe`, :func:`~linkelf.core.signal.dsp.adapt.solve_taps`), on this block's basis
(:meth:`~linkelf.blocks.analog.DriverFfe.tap_basis`) where it has one; never an adaptation. A two-tap FFE under peak normalization
has one free value, its post-tap: :meth:`~linkelf.blocks.analog.DriverFfe.from_post_tap` builds the block from it, at no cost, for a
search over that value with the receiver's own solve at each; a post-tap of 0 is the ideal through.

Model and equations
-------------------

The sources are the thesis UCB/EECS-2016-178, Ch. 2: the shunt-branch segmented driver keeps its termination at every
setting with a linear map from segments to weight (PDF p. 37, Eqs. (2.22) and (2.23)); the built driver has 2 taps, the second a pre-
or post-cursor, on 15 segments, a step of about 6.7 % (PDF p. 40); its three buffer chains are sized for matched delays (PDF p. 41);
pad and ESD capacitance with the termination put the output's pole near 4 GHz in that test chip, whose measured setting is
(10 x[n] - 5 x[n - 1]) / 15 (PDF p. 46); its output impedance stays near 52 ohm over swings and settings (PDF p. 47). Thakkar's thesis
(UCB/EECS-2014-189) is the reference for the mixed-signal equalizers' system view.

**Weights.** For taps :math:`c` asked, the weights applied are :math:`w = c` (continuous), :math:`w = c / \sum_k |c_k|` (peak
normalized), or with :math:`N` segments

.. math::

   n_k = \operatorname{sign}(\hat w_k)\,\lfloor |\hat w_k| N + \tfrac12 \rfloor \ (k \neq \text{main}), \qquad
   n_\text{main} = \operatorname{sign}(\hat w_\text{main}) \Big(N - \sum_{k \neq \text{main}} |n_k|\Big), \qquad w_k = n_k / N,

with :math:`\hat w` the peak-normalized taps (:func:`~linkelf.core.signal.ams.driver_ffe.driver_weights`). Every segment drives, so
:math:`\sum |w_k| = 1` and the peak output is the driver's swing whatever the taps; the swing given up is the cursor's share
:math:`|w_\text{main}|` and a long run's :math:`|\sum w_k|`, in dB (:func:`~linkelf.core.signal.ams.driver_ffe.swing_share`).

**Transfer.** On the waveform the taps drive, the analog FIR with each tap's delay :math:`(k + \delta_k) T` and the node's pole:

.. math::

   H(f) = \frac{\sum_k w_k \, e^{-j 2 \pi f (k + \delta_k) T}}{1 + j f / f_p}.

The blocks run its sampled form exactly (:func:`~linkelf.core.signal.ams.driver_ffe.driver_ffe_sampled_response`): each tap's
whole samples, a fraction :math:`\phi` of a sample as the transmitter's hold places an edge, :math:`(1 - \phi) + \phi z^{-1}`, and the
pole through the bilinear map (:func:`~linkelf.core.signal.ams.driver_ffe.pole_sos`).

**Its own jitter.** Tap :math:`k` moves each of its edges (in the transmitter's ``"edge"`` mode each transition, of size
:math:`w_k (a_n - a_{n-1})`; in ``"pulse"`` mode each symbol's pulse, of size :math:`w_k a_n`) from its skew by its own draw of RMS
:math:`\sigma_k`. A move of a fraction of a sample splits the step between two samples, so the moved response at a decision is linear
in the offset between whole samples and its moments are exact, interval by interval, from the normal's truncated moments, as the walk
takes the transmitter's own random jitter. With the moves' mean :math:`\mu_j` and second moments :math:`G_{jk}` at the decision's
positions one UI apart, the error's autocorrelation at lag :math:`L` per unit weight is, in edge mode,

.. math::

   R[L] = \operatorname{var}(a) \sum_j \big(2 G_{j, j+L} - \mu_j \mu_{j+L-1} - \mu_j \mu_{j+L+1}\big),

(adjacent transitions share a symbol) and :math:`R[0]` the variance
(:func:`~linkelf.core.signal.ams.driver_ffe.tap_jitter_autocorrelation`); the taps' terms add with their weights squared. To first
order on a smooth response it is :math:`2 \operatorname{var}(a) \sigma_k^2 \sum_j s'_j{}^2`, the step's slope per UI at the decision.

**Its basis.** Row :math:`i` is the response at the slicer to tap :math:`i` alone, per unit weight: the pulse with the block bypassed,
delayed by :math:`i + \delta_i` UI and through the pole, read UI-spaced at the sampler's phase; the decision is the main tap's; the
noise paths are zero (the receiver's noise does not pass through a transmitter's taps); its own noise is the taps' jitter, the
diagonal :math:`R_i[0]` (:func:`~linkelf.core.signal.ams.driver_ffe.driver_ffe_basis`). With no skew, no pole and no jitter it is the
ideal basis, and :meth:`tap_basis` gives None.

**The driver's circuit** (:mod:`linkelf.core.signal.analog.driver_ffe_circuit`; the library's entries
:doc:`/circuits/driver.sst_segmented`, :doc:`/circuits/driver.shunt_branch` and :doc:`/circuits/driver.current_mode`). It is derived
from the swing :math:`V_{sig}` (``swing_v``, the differential amplitude at a matched receiver), the number of taps and the segments, on
the pad :math:`C_{pad}` and the line :math:`R_t` (``loading``). Every topology keeps its differential output matched whatever the taps,
so its output is the FIR above. With :math:`s = \sum_k w_k a_{n-k}` the output over its swing:

- :class:`~linkelf.core.signal.analog.driver_ffe_circuit.SegmentedVoltageDriver`, every segment on a rail:
  :math:`V_{drv} = 2 V_{sig}` and a supply current :math:`I(s) = \frac{V_{drv}}{R_t} \big(\tfrac12 - \tfrac{s^2}{4}\big)`;
- :class:`~linkelf.core.signal.analog.driver_ffe_circuit.ShuntBranchDriver`, the segments whose taps cancel put across the line:
  :math:`I(s) = \frac{V_{drv}}{2 R_t} |s| \big(1 - \tfrac{|s|}{2}\big)`;
- :class:`~linkelf.core.signal.analog.driver_ffe_circuit.CurrentModeFfeDriver`, a pair and a tail per tap:
  :math:`I_T = 2 V_{sig} / R_t` whatever the data.

The signalling power is :math:`V_{DD}` times the mean of :math:`I(s)` over the data; the logic and the driver's gates switch
:math:`C V_{DD}^2 f_b / 4` beside it, a shunt's gate counted as often as its segment's taps come to cancel. The termination fixes the impedance level, so the node's pole follows from the loading and the
devices' own drains, and no current moves it. For the voltage-mode drivers, with :math:`n_{sw}` switches a segment and a share
:math:`x_s` of the termination in the resistor,

.. math::

   \frac{1}{2 \pi f_p} = \frac{R_t C_{pad}}{2} + n_{sw} (R_{on} W) \frac{C_d}{W} \, \frac{1 + x_s}{2}.

A stated ``pole_hz`` is then the least that pole may be: a driver that does not reach it is refused, as is one whose supply cannot give
the swing or whose tails and pairs have no headroom. The circuit's noise at the receiver is :math:`2 k T R_t` (V²/Hz, one-sided,
differential), and a current-mode driver adds its tails'; it is white ahead of the node's pole, drawn per sample by the transmitter and
carried as a density by the walk. The link says where its port or the first shunt after the transmitter holds the pad again, or drives
from another resistance. When the swing, the number of taps, the segments or the loading moves, the block derives the circuit again with the same
devices; a transmitter sets the swing to its own outer level.

Knobs
-----

.. block-knobs: DriverFfe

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
     - The grid: its transmitter's.
   * - ``taps``
     - —
     - ``(1.0,)``
     - any, the main tap the largest
     - The taps asked, one per UI, from its design's solve; two (a main and one post-cursor) is the thesis's driver.
   * - ``form``
     - —
     - ``'taps'``
     - ``"taps"`` only
     - A driver's FFE is its taps; a 2D LUT is a :doc:`TxFfe <tx_ffe>`'s (refused).
   * - ``table``
     - —
     - ``None``
     - None
     - Not used (a :doc:`TxFfe <tx_ffe>`'s 2D LUT).
   * - ``floating_banks``
     - UI
     - ``()``
     - empty
     - Not used: a driver's taps are its segment groups from the first UI (refused).
   * - ``n_fixed``
     - UI
     - ``None``
     - None
     - Not used (with ``floating_banks``).
   * - ``levels_v``
     - V
     - ``None``
     - None
     - Not used (a 2D LUT's).
   * - ``tap_mask``
     - —
     - derived
     - —
     - None: every tap.
   * - ``segments``
     - —
     - ``None``
     - a whole number of 1 or more
     - N, the driver's segments: each tap a whole number of them, the main tap the rest (the thesis's 15). Implies the peak
       normalized. None: continuous weights.
   * - ``normalize_peak``
     - —
     - ``False``
     - True, False
     - The weights divided by the sum of their magnitudes, every segment driving.
   * - ``tap_skew_ui``
     - UI
     - ``()``
     - one finite value per tap, inside the transmitter's ``max_offset_ui``
     - Each tap's delay error, positive later. Empty: none.
   * - ``tap_jitter_rms_ui``
     - UI
     - ``0.0``
     - 0 or more, one value or one per tap
     - Each tap's own random jitter, RMS, white: only what its path adds to the clock's.
   * - ``pole_hz``
     - Hz
     - ``None``
     - 0 to fs / 2
     - The output node's pole. None: none.
   * - ``output_ohm``
     - ohm
     - ``None``
     - above 0, or a function of the weights
     - The output impedance per leg, reported (``output_impedance_ohm``); the port that drives the link is not changed.
   * - ``swing_v``
     - V
     - ``None``
     - above 0; keyword only
     - The driver's differential amplitude at a matched receiver, for its circuit. A transmitter sets it to its outer level.
   * - ``loading``
     - —
     - ``None``
     - a :class:`~linkelf.core.signal.analog.driver_ffe_contract.DriverFfeLoading`; keyword only
     - Each output's pad capacitance and the line it matches. Needed to attach a circuit.
   * - ``circuit``
     - —
     - ``None``
     - any :class:`~linkelf.core.signal.analog.driver_ffe_contract.DriverFfeCircuit`, without ``pole_hz`` or ``output_ohm``; keyword only
     - The circuit its output stage is built from, given by ``with_circuit``.
   * - ``circuit_noise``
     - —
     - ``True``
     - keyword only
     - With a circuit: its transmitter draws its noise.
   * - ``stated``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.analog.StatedDriverFfe`; keyword only
     - The stated pole and resistance its circuit took over, for comparison.
   * - ``weights``
     - —
     - derived
     - —
     - The weights applied, their segment codes, the taps asked and the scale
       (:class:`~linkelf.core.signal.ams.driver_ffe.DriverWeights`).

Noise
-----

Its taps' own jitter, drawn by its transmitter: each tap's stream from its own white draw, after everything else the transmitter
draws, so with none given no other draw moves. The transmitter declares it as a voltage source at its output,
``<block>.tap_jitter``, its density at first order (the edges' white size through the transmitter's edge and the node's pole). The
clock's jitter is the transmitter's own (``jitter_rj_ui`` and the rest), counted once; a tap's own jitter equal to the
transmitter's random jitter is warned as the same jitter given twice (:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`).

Engine views
------------

**Time-domain engine (process view).** In a transmitter, with no skew and no tap jitter: the transmitter's FIR on the levels with
the weights applied and one hold, as with a :doc:`TxFfe <tx_ffe>`. With either: each tap's stream :math:`w_k a_{n-k}` held on its own,
its edges moved by the clock's offset (the transmitter's jitter and DDJ), its skew and its own draw, each clipped at the
transmitter's ``max_offset_ui`` and counted (``"jitter_clipped"``); the holds added, the transmitter's noise held at the clock's offset;
then the transmitter's edge and the node's pole. Alone, on a ``"samples"`` chunk, the FIR with the weights applied; a skew, a tap
jitter or a pole acts on the waveform and is refused there.

**Statistical engine, on a link.** The walk's pulse takes the weights applied, each tap at its skew
(:func:`~linkelf.core.signal.ams.driver_ffe.driver_pulse`) and the node's pole on the path's response, so it is the time domain's.
The taps' jitter is a Gaussian voltage noise at the decision with the transmitter's (``sigma_TX``; in Annex 178A's placement a density
through the Rx FFE): each tap's moves at its skew, exact under the hold (above). The transmitter's jitter in edge mode is read at the
taps' unskewed edges: a skew's move of where the clock's jitter acts is second order and left out.

**Statistical engine, on a sheet.** A sheet's Tx FFE is the search's own taps; a driver's FFE is a link's block.

**Linear view.** With no skew and no pole, the taps' response, symbol-spaced, as a :doc:`TxFfe <tx_ffe>`'s. With either, the analog FIR
on the waveform it drives (:math:`H(f)` above), its transmitter's hold and edge apart; the transmitter's own view holds the whole.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``taps``, ``segments``, ``normalize_peak``
     - The FIR with the weights applied.
     - Its response.
     - The pulse's Tx FFE, the weights applied.
   * - ``tap_skew_ui``
     - Each tap held at its skew.
     - Each tap's delay.
     - Each tap at its skew on the pulse.
   * - ``tap_jitter_rms_ui``
     - Each tap's own draws.
     - None (a noise).
     - A Gaussian noise at the decision.
   * - ``pole_hz``
     - After the transmitter's edge.
     - The pole.
     - On the path's response.

Loop and modes
--------------

No loop. Its taps are set by its design's solve, on its basis where it has one, and applied as its segments realize them
(:meth:`realized_taps`). A two-tap search builds it from the post-tap (:meth:`from_post_tap`); its basis, per unit weight, does not
depend on the taps, so a search takes it once. Bypassed it is a through: its taps, skews, jitter and pole all gone.

Relation to the standard
------------------------

802.3 defines the transmitter's equalizer by its taps (93A.1.4.2) and measures it at the test point, whatever builds it; the skews,
the taps' own jitter and the node's pole are the hardware's, which the standard's transmitter tests see in the waveform.

Validation
----------

- Tests: its transfer against the analog closed form and the bilinear pole, the transmitter's response
  over a plain one against the sampled law, runs against their symbol responses; a skewed tap's step as the hold splits it; the
  jitter's law exact on a ramp, at first order on a smooth step, against the transmitter's own draws in both hold modes; the clock's
  draws unmoved; the declared density; its defaults :doc:`TxFfe <tx_ffe>` to the bit in every jitter mode and point, in the walk, the
  spectra and the time domain; the weights, codes and swing; the transmitter's peak; the zero-forcing solve on its basis against a
  stacked solve of the transmitter's own taps; the basis's own noise against the transmitter's draws; each setting recomputed; the
  post-tap and its ideal through; the two engines on a minimal link (cursors to 1e-6, the taps' jitter within five standard errors);
  the refusals and warnings.
- faults planted in the package, each caught by that file.

Not modelled
------------

In the circuit: the switches' nonlinearity and mismatch, the supply regulator, the calibration loops and a fan-out chain ahead of the
driver's gates; one on-resistance figure stands for every switch, at the gate drive its device table states; the taps' skew and jitter stay stated figures. A tap's own nonlinearity; jitter of
a tap correlated with its data or with the other taps; a skew's move of where the clock's jitter acts, in the walk; the output
impedance's effect on the line (reported, not applied: the port is the link's).

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import DriverFfe, PamTransmitter
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
>>> drv = DriverFfe("tx.ffe", tb, taps=(0.75, -0.375), segments=15, tap_skew_ui=(0.0, 0.05), pole_hz=30e9)
>>> drv.realized_taps().tolist(), drv.codes.tolist(), round(drv.swing.main_db, 2), drv.equalizer_level
([0.6666666666666666, -0.3333333333333333], [10, -5], -3.52, 'system')
>>> tx = PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, ffe=drv)
>>> wave = tx.process(Chunk(np.array([0, 3, 3, 0]), 0, tb, "symbols", ""), tx.init_state(tb, None)).out.values
>>> wave.size, float(np.max(np.abs(wave))) <= 0.4
(64, True)
>>> DriverFfe.from_post_tap("tx.ffe", tb, 0.0).taps.tolist()
[1.0]

The shunt-branch driver's circuit at 200 mV on 100 fF and 50 ohm, its signalling power beside the conventional segmented driver's:

>>> from linkelf.core.signal.analog.driver_ffe_circuit import SegmentedVoltageDriver, ShuntBranchDriver
>>> from linkelf.core.signal.analog.driver_ffe_contract import DriverFfeLoading
>>> from linkelf.devices import load_device_table
>>> table = load_device_table("example_finfet")
>>> tb32 = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
>>> d = DriverFfe("tx.ffe", tb32, taps=(0.75, -0.375), segments=15, swing_v=0.2, loading=DriverFfeLoading(100e-15))
>>> shunt, conventional = (d.with_circuit(t, **t.device_from_table(table)) for t in (ShuntBranchDriver, SegmentedVoltageDriver))
>>> [round(x.figures()["signal_power_w"].value * 1e3, 2) for x in (shunt, conventional)], round(shunt.pole_in_run_hz / 1e9, 1)
([1.24, 2.31], 56.0)

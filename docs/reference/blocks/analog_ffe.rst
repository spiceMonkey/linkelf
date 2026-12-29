AnalogFfe
=========

:class:`~linkelf.blocks.receiver.AnalogFfe` is in ``linkelf.blocks.receiver``; its law is
:mod:`~linkelf.core.signal.ams.analog_ffe`, its summer's noise :func:`~linkelf.core.noise.devices.summer_noise_psd`. Its adapter is
:doc:`EqualizerAdaptation <equalizer_adaptation>`.

What it models
--------------

A receive FFE in the continuous-time path before the sampler: a tapped delay line whose taps are weighted by their coefficients and
summed, the sum driving the sampler. Such an FFE is a FIR whose delays are analog elements, continuous-time (an LC
line with buffers, active-inductor cells) or discrete-time (sample-and-hold cascades or interleaved banks), each with its own
trade-offs of linearity, resolution, tuning range and power (Thakkar, "Design of Multi-Gb/s Multi-Coefficient Mixed-Signal
Equalizers", UC Berkeley EECS-2014-189, 2014, pp. 53 to 55); its delays may be one UI or a fraction of one ("Energy-Efficient
Equalization Circuits", UC Berkeley technical report EECS-2016-178, 2016, p. 4 and its note 2). This block is the continuous-time
line, at its system level: behavioural values a data sheet or a design's specification gives, each defaulting to the ideal line
; or, with a circuit attached, at the ``"circuit"`` level
(below, "Its circuit").

It speaks the equalizer contract (:class:`~linkelf.blocks.equalizer.TapEqualizer`, role ``"ffe"``): the same
adapter and solve as the DSP FFE after the sampler (:doc:`SymbolFFE <symbol_ffe>`) drive it, and it says what its hardware does with
the taps it is given: the taps its DAC realizes, and its basis, what each tap does at the decision.

Model and equations
-------------------

**The ideal line.** n taps, n - 1 cells each delaying by the spacing :math:`s` UI (default 1), an ideal summer:

.. math::

   y(t) = \sum_{i=0}^{n-1} c_i \, x(t - i s T).

On the waveform's grid of M samples per UI, with :math:`sM` a whole number, this is the FIR with tap :math:`c_i` at sample
:math:`isM` and zeros between: built with its defaults the block runs as a :class:`~linkelf.blocks.fir.FIRBlock` holding that FIR,
by the same code (``scipy.signal.lfilter``), to the bit.

**Its system level.** Cell :math:`k` (1 to n - 1) has a delay toward DC :math:`D_k = s + e_k` (its delay error :math:`e_k`), a
pole :math:`f_k` and a gain :math:`g_k = 10^{-L_k/20}` (its loss :math:`L_k`, dB); the summer has a pole :math:`f_s`. A cell's
delay is what a cell measures, its pole's own delay toward DC, :math:`1/(2\pi f_k)`, included, so its pure delay is
:math:`D_k - 1/(2\pi f_k T)`, which may not be negative. Tap i's path, per unit coefficient, and the line:

.. math::

   H_i(f) = \frac{\prod_{k \le i} g_k / (1 + j f / f_k)}{1 + j f / f_s}\, e^{-j 2\pi f P_i T}, \qquad
   P_i = \sum_{k \le i} \left(D_k - \frac{1}{2\pi f_k T}\right), \qquad H(f) = \sum_i c_i H_i(f)

(:func:`~linkelf.core.signal.ams.analog_ffe.analog_ffe_response`). Tap i's delay toward DC is :math:`\sum_{k \le i} D_k` and the
summer's :math:`1/(2\pi f_s)`.

**On the grid**, what both engines run (:func:`~linkelf.core.signal.ams.analog_ffe.tap_paths`): each pole by the bilinear transform
at the grid's rate, as every rational block of the package (:doc:`RationalFilter <channel>`); a pure delay of a whole number of
samples exactly, a fraction of one by the cubic (four-point Lagrange) interpolation a sampler reads a waveform with
(:func:`~linkelf.core.signal.ams.analog_ffe.lagrange_delay`: exact at a whole sample, its delay toward DC exact at any). A fraction
under one sample is refused, since the interpolation needs the sample after it. Each path is cut past its last sample above
:math:`10^{-15}` of its peak, and the line is one FIR, :math:`\sum_i c_i h_i[n]`
(:func:`~linkelf.core.signal.ams.analog_ffe.ffe_fir`, :meth:`~linkelf.blocks.receiver.AnalogFfe.waveform_taps`). Its DC gain and each
path's delay toward DC are the closed form's to rounding; its response is the closed form's within the bilinear transform's error,
2e-3 of the peak to :math:`f_b/2` at 32 samples per UI on the tests' line.

**The taps applied.** With a tap DAC (``tap_dac``, a :class:`~linkelf.core.signal.ams.tap_dac.TapDac`), each tap asked for is
rounded to its nearest code, half away from zero, and clipped to the DAC's range
(:func:`~linkelf.core.signal.ams.tap_dac.tap_dac_realize`); the line applies the codes times the step in both views
(:meth:`~linkelf.blocks.receiver.AnalogFfe.realized_taps`), keeps the taps asked in ``taps``, and reports both with the codes and
which saturated (:meth:`~linkelf.blocks.receiver.AnalogFfe.tap_report`).

**The summer's linear range** is the block's ``transfer_curve`` (:meth:`TransferCurve.saturation
<linkelf.blocks.stages.TransferCurve.saturation>`, :meth:`TransferCurve.compression
<linkelf.blocks.stages.TransferCurve.compression>`), on its output after the summer and its noise, as an amplifier's output
compression is.

**Its circuit**. :meth:`AnalogFfe.with_circuit <linkelf.blocks.receiver.AnalogFfe.with_circuit>` derives one of two
topologies (:mod:`~linkelf.core.signal.analog.rx_ffe_circuit`) from the cells' delays, the taps' range (the tap DAC's, or the taps
themselves), the summer's pole and the capacitance it drives (``loading``). Both weight their taps by a differential pair each on one load,

.. math::

   R_D = \frac{\tau_s - (\rho_{dd}/\omega_T) \sum_i B_i}{C_L}, \qquad g_i = \frac{|c_i|}{R_D}, \qquad
   \overline{v_n^2} = \frac{2 k T}{C_S}\left(1 + \gamma \sum_i |c_i|\right),

:math:`B_i` tap i's largest weight and :math:`C_S` the summer's whole capacitance. What differs is the line:

- coils (:class:`~linkelf.core.signal.analog.rx_ffe_circuit.LcLineFfe`, :doc:`/circuits/rx_ffe.lc_line`): n constant-k sections a cell, :math:`L =
  Z_0 D/n` and :math:`C = D/(Z_0 n)`, which stop at :math:`n/(\pi D)`; the pairs' gates are part of C. The input is the wave the stage before
  the line sends into its match :math:`Z_0`;
- buffers (:class:`~linkelf.core.signal.analog.rx_ffe_circuit.BufferLineFfe`, :doc:`/circuits/rx_ffe.buffer_line`): m equal stages a cell of
  :math:`\tau_b = D/m` each, so a bandwidth of :math:`\sqrt{2^{1/m} - 1}\, m/(2\pi D)`, refused where a stage cannot drive its like in
  :math:`\tau_b`.

A stated ``cell_bandwidth_hz`` is the least a cell of the circuit may have: the sections or stages are the fewest that reach it. The block then runs
the circuit's own paths in place of the cells' poles and losses, in both engines and in the basis. Each tap's pair compresses the whole signal by its
own law before the sum, and a line of buffers at every stage, in place of a stated ``transfer_curve``: with ``circuit_compression`` on (the default) the time domain alone runs the link.
At 53.125 GBd, on the example table, a UI's delay of 40 GHz takes four sections a cell of lossless coils and has no line of buffers at all: 16 stages
reach 28 GHz and a seventeenth cannot drive the next. :ref:`sphx_glr_auto_examples_filters_plot_rx_ffe_circuits.py` draws it.

**Its basis**, for a solve (:meth:`~linkelf.blocks.receiver.AnalogFfe.tap_basis`): row i is the solve's pulse through
tap i's path, read UI-spaced at the sampler's phase and interpolation; the decided symbol is the one the cursor tap's path puts
nearest the sampler's instant, its delay toward DC with the summer's rounded to whole UI
(:func:`~linkelf.core.signal.ams.analog_ffe.decision_delay_ui`); the noise at the line's input reaches each tap through its path,
taken as band-limited to :math:`f_b/2` with the solve's UI-spaced autocorrelation (:func:`~linkelf.core.signal.ams.analog_ffe.noise_paths`:
the path's response read through the band, :math:`u_i[m] = \sum_n h_i[n] \operatorname{sinc}(m - n/M)`, the identity for whole-UI
delays). The ideal line's basis is the ideal one, None, on which a solve is the solve as it was, to the bit.

Knobs
-----

.. block-knobs: AnalogFfe

.. list-table::
   :header-rows: 1
   :widths: 18 8 14 22 38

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
     - The engine grid.
   * - ``taps``
     - V/V
     - ``(0.0, 1.0, 0.0)``
     - real, flattened, 1 or more
     - The coefficients asked for, one per tap (one more than the cells): one before the cursor, the cursor, one after by default.
   * - ``cursor``
     - —
     - ``1``
     - index into ``taps``
     - The cursor tap: where a solve puts the decision.
   * - ``tap_spacing_ui``
     - UI
     - ``1.0``
     - above 0
     - The cells' delay: one UI, or a fraction for a fractionally spaced line.
   * - ``cell_bandwidth_hz``
     - Hz
     - ``None``
     - above 0, below the grid's half rate; its own delay no longer than the cell's
     - Each cell's pole, once for every cell or once per cell. None: no pole.
   * - ``cell_loss_db``
     - dB
     - ``0.0``
     - finite
     - Each cell's loss, once for every cell or once per cell; tap i's path carries the losses of the cells before it.
   * - ``cell_delay_error_ui``
     - UI
     - ``0.0``
     - the cell's delay above 0
     - Each cell's delay error, once for every cell or once per cell: its delay toward DC is the spacing plus it.
   * - ``tap_dac``
     - —
     - ``None``
     - one value for every tap or one per tap
     - The taps' DAC, its step and range of codes. None: the taps applied as asked.
   * - ``summer_bandwidth_hz``
     - Hz
     - ``None``
     - above 0, below the grid's half rate
     - The summer's pole, on the summed signal and on its own noise. None: none.
   * - ``summer_noise_v_per_rthz``
     - V/√Hz
     - ``0.0``
     - 0 or more; needs ``summer_bandwidth_hz``
     - The summer's input-referred white noise density.
   * - ``taps_input``
     - —
     - ``False``
     - ``False``
     - Kept for the adapters, which set it False; True is refused (no Live loop drives this block).
   * - ``floating_banks``
     - —
     - ``()``
     - ``()``
     - Kept for the contract; a bank is refused (the line is one delay line).
   * - ``loading``
     - —
     - ``None``
     - an :class:`~linkelf.core.signal.analog.rx_ffe_contract.RxFfeLoading`
     - What each side of the summer drives, F; required to attach a circuit.
   * - ``circuit``
     - —
     - ``None``
     - an :class:`~linkelf.core.signal.analog.rx_ffe_contract.RxFfeCircuit`
     - The circuit it is built from; :meth:`~linkelf.blocks.receiver.AnalogFfe.with_circuit` derives it. ``cell_bandwidth_hz`` and ``cell_loss_db`` are
       not given beside it.
   * - ``circuit_noise``
     - —
     - ``True``
     - ``True`` or ``False``
     - With a circuit, whether its own noise runs. Off: the stated one.
   * - ``circuit_compression``
     - —
     - ``True``
     - ``True`` or ``False``
     - With a circuit, whether its pairs compress the signal. Off: its small-signal response, which the statistical engine takes.
   * - ``stated``
     - —
     - ``None``
     - a :class:`~linkelf.blocks.receiver.StatedRxFfe`
     - The stated figures its circuit took over, for comparison.
   * - ``tap_mask``
     - —
     - derived
     - None
     - No banks.

Noise
-----

**Its own: the summer's.** A white density :math:`N_0` (``summer_noise_v_per_rthz``) at the summer's input through its pole: at its
output :math:`N_0^2/(1 + (f/f_s)^2)`, of variance :math:`N_0^2 \pi f_s / 2` and autocorrelation
:math:`N_0^2 (\pi f_s/2)\, e^{-2\pi f_s |\tau|}`. On the grid it is that noise sampled, the density folded into the band, which for one
pole is :math:`N_0^2 (\pi f_s/f_s')\sinh b / (\cosh b - \cos(2\pi f/f_s'))`, :math:`b = 2\pi f_s/f_s'` at the grid's rate
:math:`f_s'`: the analog variance and autocorrelation at every lag of the grid, exactly
(:func:`~linkelf.core.noise.devices.summer_noise_psd`). It is declared at the block's output (``"<name>.summer_noise"``), drawn by the
block in a time-domain run on a 4,097-point grid (as a CTLE draws its own) and weighed by the walk from the same density. It does not
depend on the taps, so it does not move a solve. A noise needs the summer's pole: a white noise to the grid's half rate would change
with the samples per UI, so it is refused.

**Its circuit's.** With a circuit, what it draws in place of the stated density is the line's and the summer's own, at the taps applied
(:meth:`~linkelf.core.signal.analog.rx_ffe_contract.RxFfeCircuit.noise_v2_per_hz`): it moves with the taps, and a solve does not see it.
``circuit_noise=False`` gives the stated one back.

**Upstream noise** crosses the line as the signal does: in the time domain through its FIR, in the walk through its linear view.

Engine views
------------

**Time-domain engine (process view).** A ``"waveform"`` chunk in and out: the FIR by ``lfilter`` where the line is a sparse FIR (no
pole, every delay a whole number of samples) and by overlap-save otherwise, then the summer's noise, then the block's curve. Any cut
of the input gives the same output. With no noise its state is the filter's alone and nothing is drawn.

**Statistical engine, on a sheet.** A sheet's link reaches the engine as the sheet's setup, which :func:`~linkelf.system.lower.lower`
makes from the link. The sheet's reference receiver has no FFE before its sampler, so a sheet's link that holds one is refused, naming
it.

**Statistical engine, on a link.** The walk takes the line among the path's FIRs (its :meth:`~linkelf.blocks.receiver.AnalogFfe.waveform_taps`,
the FIR the time domain runs), so the two engines see the same equalized pulse to rounding; the summer's noise joins from its
declaration. A curve that is not linear is refused, naming the block: the time domain runs it.

**Linear view.** The DTFT of the FIR, with the summer's noise; for the ideal line periodic in the sample rate.

**Two-port view.** None.

.. list-table::
   :header-rows: 1
   :widths: 22 30 24 24

   * - Setting
     - ``process``
     - ``linear()``
     - Statistical engine
   * - ``taps``, ``tap_dac``
     - The FIR of the realized taps.
     - Its DTFT.
     - On a sheet, refused. On a link, the FIR on the pulse.
   * - ``cursor``
     - No effect in the filter.
     - No effect.
     - Where a solve puts the decision.
   * - the cells' and the summer's values
     - The FIR.
     - Its DTFT.
     - The FIR on the pulse.
   * - ``summer_noise_v_per_rthz``
     - Drawn at the output.
     - Declared.
     - Weighed at the decision.

Loop and modes
--------------

Driven by :doc:`EqualizerAdaptation <equalizer_adaptation>`, as an Rx FFE, through ``link.add_route("adapt", "ffe", "taps",
latency_ui)``:

- **Off**: the block keeps the taps it was built with.
- **Fixed**: the engine sets ``taps`` before the run, given, or solved once from the pulse at the sampler's input with this block taken
  out (``pulse_v``): with ``solve_on="hardware"`` (the default) on the block's basis, so the taps are this line's,
  and with ``noise_autocorr_v2="carried"`` against the noise at its input. The block applies the taps its DAC realizes.
- **Live**: not built for this block (its taps come from a direct solve); ``taps_input=True`` is refused.

The decisions' delay after the sampler is the time domain's delay search's, as for any delay before the sampler; the sampler's
phase reads the equalized pulse, so set it where the cursor tap puts the pulse's cursor (one UI later than without the line, for the
default cursor).

Relation to the standard
------------------------

None: the reference receivers of IEEE 802.3's clauses put their FFE after the sampler (:doc:`SymbolFFE <symbol_ffe>`), and a design
profile puts this one where its receiver has it.

Validation
----------

Not modelled
------------

- a discrete-time line (sample-and-hold cascades or interleaved banks): kT/C noise, gain mismatch and offsets accumulating along a
  cascade, charge injection and the switches' feedthrough (Thakkar pp. 55, 70);
- at the system level, the weight cells' distortion, which grows with the swing and, for small weights, with the weighting (Thakkar p. 69, Fig.
  4.15), but for the summer's curve: a circuit has it, each tap's pair by its own law;
- the tap DAC's nonlinearity (INL, DNL) and settling: its codes are uniform steps (a weight that is not linear in its current needs
  more bits than its effective resolution, Thakkar p. 70);
- per-tap timing jitter: the cells' timing wander is a voltage noise at the summer (the summer's noise), only their static delay
  errors are in the line and its basis;
- at the system level, a cell's own noise apart from the summer's (a circuit has it); a per-tap offset, and drift with temperature or supply;
- the delay line's tuning and calibration loop, and a Live adaptation of the taps;
- of its circuit: a pair in weak inversion (a weight set by turning its tail far down), the noise away from a pair's balance, the coils' own capacitance and coupling, a line of samplers.

Example
-------

>>> import numpy as np
>>> from linkelf.blocks import AnalogFfe
>>> from linkelf.core.types import Chunk, TimeBase
>>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=4)
>>> ffe = AnalogFfe("rx_ffe", tb, taps=(-0.1, 1.0, -0.25))
>>> ffe.waveform_taps().tolist()
[-0.1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -0.25]
>>> x = np.r_[1.0, np.zeros(11)]
>>> ffe.process(Chunk(x, 0, tb, "waveform", "V"), ffe.init_state(tb, None)).out.values.round(12).tolist()
[-0.1, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, -0.25, 0.0, 0.0, 0.0]

Its system level, with cells that have a pole and a loss: the DC gain carries each tap's losses, and each path's delay toward DC is
its cells':

>>> line = AnalogFfe("rx_ffe", TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32), taps=(-0.1, 1.0, -0.25), cell_bandwidth_hz=80e9,
...                  cell_loss_db=0.5)
>>> line.equalizer_level, round(float(line.linear([0.0]).h[0].real), 6)
('system', 0.621248)
>>> round(-0.1 + 1.0 * 10 ** (-0.5 / 20) - 0.25 * 10 ** (-1.0 / 20), 6)
0.621248

A pole slower than its cell's delay is refused:

>>> AnalogFfe("rx_ffe", tb, cell_bandwidth_hz=5e9)
Traceback (most recent call last):
...
ValueError: rx_ffe: cell 1's pole at 5 GHz delays 1.691 UI by itself, more than its delay of 1 UI: no cell of that bandwidth has that delay

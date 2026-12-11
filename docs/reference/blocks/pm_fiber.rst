PmFiber
=======

:class:`~linkelf.blocks.optical.PmFiber` is in ``linkelf.blocks.optical``.

What it models
--------------

A length of polarization-maintaining fiber, such as the pigtail from an external laser module to a silicon-photonics chip
(a CwLaser, optional PM fiber and couplers, then the modulator). It guides two linear modes on its slow and fast
axes; light launched at an angle to the slow axis splits between them, their phases part by the birefringent phase, which
drifts with temperature, and a little power crosses between the axes, which the fiber's polarization extinction ratio (PER)
states. Before a polarization-selective part, a TE-only modulator or grating coupler, the received power then wanders with the
birefringent phase.

Model and equations
-------------------

A Jones matrix from the launch frame (first component: the polarization the light arrives in) to the fiber's axes at its
output (first component: the slow axis, which the next part is aligned to),

.. math::

   J(f) = 10^{-\alpha L / 20}\; C\; \begin{pmatrix} e^{-j(\delta + 2\pi f \tau_d)} & 0 \\ 0 & 1 \end{pmatrix} R(-\theta),
   \qquad C = R\bigl(\arcsin\sqrt{f_x}\bigr),
   \qquad f_x = \frac{r}{1 + r},\quad r = 10^{-\mathrm{PER}/10} \text{ or } \tanh(hL),

:math:`R` a rotation, :math:`\theta` the launch angle, :math:`\delta` the birefringent phase, :math:`\tau_d` the slow axis's
differential group delay, and the coupling lumped at the output (:func:`~linkelf.core.signal.optical.polarization.pm_fiber_jones`,
:func:`~linkelf.core.signal.optical.polarization.pm_crosstalk_fraction`). The power the slow axis delivers from light that arrives in the
first component is :math:`|\sqrt{1 - f_x}\cos\theta\, e^{-j\delta} + \sqrt{f_x}\sin\theta|^2`, which over :math:`\delta` spans

.. math::

   \bigl(\sqrt{1 - f_x}\,|\cos\theta| \mp \sqrt{f_x}\,|\sin\theta|\bigr)^2

(:func:`~linkelf.core.signal.optical.polarization.pm_fiber_power_bounds`): at 20 dB and 10 degrees, -0.02 to -0.33 dB, where the PER as a plain
loss says -0.04 dB (the optical note's PmFiber row). A delay of a whole number of samples is a shift; any other is a
Kaiser-windowed sinc of ``n_taps`` taps on the slow axis, with the fast axis delayed by its centre, so the block then delays both
by ``(n_taps - 1) // 2`` samples (``delay_samples()``).

Knobs
-----

.. block-knobs: PmFiber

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
     - The engine grid.
   * - ``length_m``
     - m
     - ``1.0``
     - 0 or more
     - Length. A knob.
   * - ``attenuation_db_per_km``
     - dB/km
     - ``0.0``
     - 0 or more
     - Loss of both axes. A knob.
   * - ``launch_angle_deg``
     - deg
     - ``0.0``
     - any
     - Angle of the arriving polarization to the slow axis. A knob.
   * - ``extinction_ratio_db``
     - dB
     - ``inf``
     - above 0
     - The fiber's PER; ``inf``: no coupling. A knob.
   * - ``coupling_per_m``
     - 1/m
     - ``None``
     - 0 or more
     - The h-parameter, in place of the PER.
   * - ``differential_delay_ps_per_m``
     - ps/m
     - ``0.0``
     - 0 or more
     - The axes' differential group delay (about 1.4 ps/m for a PANDA fiber). A knob.
   * - ``birefringent_phase_rad``
     - rad
     - ``0.0``
     - a number or ``"random"``
     - The slow axis's phase behind the fast's: given, to sweep, or drawn per run. A knob.
   * - ``n_taps``
     - —
     - ``32``
     - 4 or more
     - Length of the fractional-delay filter, when one is needed.

Noise
-----

None of its own. A random birefringent phase is a draw per run from the block's generator.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk of two components in and out; one component is refused. The block is
polarization-dependent, so :func:`~linkelf.system.config.configure` gives the link two components. The delay's samples are
carried across chunks. It observes ``"power_w"``.

**Statistical engine.** An optical link is taken by its symbol patterns (:func:`~linkelf.engines.statistical.patterns.pattern_walk`): the block runs in a noiseless
pass of the time-domain engine, and the laser's noise riding on the field crosses it as the field does: the block's own code runs on an
impulse in each component, its delay and coupling included, and each component's term is summed before the variance. A
random birefringent phase is the pass's own draw there too. The linearized screen takes it the same way at the mean field:
its delay and coupling between the components, which make the delayed and the prompt field interfere at a polarizer, turn the
laser's phase noise into intensity noise there too.

**Linear view.** None: a Jones matrix has no one-component response.

Loop and modes
--------------

No loop drives it. Bypassed, it passes the field unchanged.

Relation to the standard
------------------------

The OIF external-laser agreement for co-packaged optics states PM fiber and polarization extinction requirements; its text is
not covered by LinkElf.

Validation
----------

- Tests: through the engine, before a TE-only Coupler and before a TE-only MachZehnder, the
  received power over the birefringent phase spans the bounds (-0.0244 and -0.3307 dB at 20 dB and 10 degrees); the bounds
  against the Jones matrix swept; lossless and aligned it keeps the power (exactly, or within the fractional filter's ripple);
  the delayed slow axis; chunks; the random phase; the refusals.

Not modelled
------------

The fiber's chromatic dispersion (negligible over metres), distributed coupling (lumped at the output), a birefringent phase that
drifts during a run.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import PmFiber
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> x = Chunk(np.stack([np.full(2, np.sqrt(1e-3) + 0j), np.zeros(2, complex)]), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> for delta in (0.0, np.pi):
...     pmf = PmFiber("pmf", tb, launch_angle_deg=10.0, extinction_ratio_db=20.0, birefringent_phase_rad=delta)
...     y = pmf.process(x, pmf.init_state(tb, np.random.default_rng(1))).out.values
...     print(round(float(10 * np.log10(abs(y[0, 0]) ** 2 / 1e-3)), 4))
-0.0244
-0.3307

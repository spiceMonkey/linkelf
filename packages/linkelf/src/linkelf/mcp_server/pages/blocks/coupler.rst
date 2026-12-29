Coupler and OpticalAttenuator
=============================

:class:`~linkelf.blocks.optical.Coupler` and :class:`~linkelf.blocks.optical.OpticalAttenuator` are in ``linkelf.blocks.optical``.

What it models
--------------

**Coupler**: the coupling interface between a :doc:`CwLaser <cw_laser>` and an external modulator, with its
coupling loss and its polarization loss. **OpticalAttenuator**: a loss on the field, such as a variable optical attenuator
or a connector's loss.

Model and equations
-------------------

With one polarization component a coupler scales the field by :math:`10^{-(L_c + L_p)/20}`, :math:`L_c` the coupling loss and
:math:`L_p` the polarization loss: the link carries the polarization the modulator takes, and the light outside it is lost.
With two components the coupling loss scales both and a Jones matrix acts on the pair,

.. math::

   \begin{pmatrix} E_x' \\ E_y' \end{pmatrix} = 10^{-L_c/20}\, J \begin{pmatrix} E_x \\ E_y \end{pmatrix},
   \qquad J = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix},
   \quad \cos^2\theta = 10^{-L_p/10},

or the matrix given as ``jones``. The rotation by the misalignment :math:`\theta` leaves the light it does not couple in the
second component, where a TE modulator after it drops it and a photodetector still counts it; one component and two then give
the same result behind a polarization-selective block. An attenuator scales every component by :math:`10^{-L/20}`.

*Reference:* the Jones calculus, R. C. Jones, J. Opt. Soc. Am. 31(7), 1941; each loss is a value given, no device model.

Knobs
-----

.. block-knobs: Coupler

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
   * - ``loss_db``
     - dB
     - ``0.0``
     - 0 or more
     - Coupling loss, both components. A knob.
   * - ``polarization_loss_db``
     - dB
     - ``0.0``
     - 0 or more
     - Loss into the polarization the link carries. A knob.
   * - ``jones``
     - —
     - ``None``
     - a 2x2 complex matrix
     - In place of the rotation. The block is then polarization-dependent, so the link carries two components.

.. block-knobs: OpticalAttenuator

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
   * - ``loss_db``
     - dB
     - ``0.0``
     - 0 or more
     - Power loss. A knob.
   * - ``step_ui``
     - UI
     - ``None``
     - a whole number, 0 or more
     - The UI of the run from which the loss is ``loss_db + step_db``: a test's attenuator moved at that instant.
       None, no step, the loss constant (the block as before, to the bit).
   * - ``step_db``
     - dB
     - ``0.0``
     - ``loss_db + step_db`` 0 or more; given only with ``step_ui``
     - The loss's change at the step: positive lowers the power.

Noise
-----

None.

Engine views
------------

**Time-domain engine (process view).** A ``"field"`` chunk in and out, of the same carrier. A coupler with a Jones matrix
refuses one component; :func:`~linkelf.system.config.configure` gives a link that holds one two.

**Statistical engine.** An optical link's curves are not linear (the modulator's, the photodiode's square law), so the statistical
engine refuses it, its message naming the curved blocks and the time-domain engine, which runs it (:doc:`/guide/time_domain`); there the laser's noise riding on the field crosses the block as the field does, on each polarization
component.

**Linear view.** The scalar on the field, for one component; a coupler with a Jones matrix has none, and an attenuator whose loss
steps (``step_ui``) has none either: the statistical engine refuses a link that holds one, naming it, since no one pulse response
describes a link that changes with time.

Loop and modes
--------------

No loop drives them. A bypassed one passes the field unchanged.

Relation to the standard
------------------------

The OIF external-laser agreement for co-packaged optics states coupling and polarization losses; its text is not covered by
LinkElf.

Validation
----------

- Tests: the two losses with one component, the rotation with two (the coupled power, and
  the coupling loss alone summed over both), a Jones matrix applied, the refusals, a bypassed block is a through.
- Tests: through the engine, a TE modulator after a coupler gives the current one component
  gives, a photodetector counts the light a Jones coupler moves, lossless parts keep the power.

Not modelled
------------

The coupler's reflectance and its wavelength dependence (later); a polarization-dependent loss of
the attenuator.

Example
-------

>>> import numpy as np
>>> from linkelf.core.types import Chunk, TimeBase
>>> from linkelf.blocks import Coupler, OpticalAttenuator
>>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=4)
>>> x = Chunk(np.full((2, 3), [[1e-2], [0.0]], dtype=complex), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
>>> y = Coupler("cpl", loss_db=1.0, polarization_loss_db=3.0).process(x, None).out.values
>>> round(float(10 * np.log10(np.abs(y[0, 0]) ** 2 / 1e-4)), 6), round(float(10 * np.log10((np.abs(y[:, 0]) ** 2).sum() / 1e-4)), 6)
(-4.0, -1.0)
>>> OpticalAttenuator("voa", 3.0).linear([0.0]).h.round(6).tolist()
[(0.707946+0j)]

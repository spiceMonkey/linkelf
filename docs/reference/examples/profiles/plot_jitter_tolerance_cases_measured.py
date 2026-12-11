"""
Jitter tolerance cases set and measured back at the test point
===============================================================

The electrical PMD clauses test their receivers' jitter tolerance at the cases of a table (IEEE Std 802.3ck-2022 Table 162-17
for Clauses 162 and 163; IEEE P802.3dj D3.3 Table 179-16 for Clauses 178 and 179, a draft): a sinusoidal jitter of the case's
frequency, its peak-to-peak amplitude set as measured at the transmitter's test point (162.9.5.4.2, 163.9.3.6, 178.9.3.5.2,
179.9.5.4.2). The cases are profile data (:func:`linkelf.profiles.rx_jitter_amplitude.jitter_cases`), and
:func:`linkelf.system.rx_jitter_tolerance.case_transmitter` gives a transmitter the case's sinusoid (half the peak-to-peak as its
peak, moving its edges).

Here a 53.125 GBd PAM4 transmitter (its edge the Gaussian H_t of a 7.5 ps transition time, its noise and jitter off) is set to
each case of Table 162-17 and measured back through the test system's 40 GHz Bessel-Thomson response
(:func:`linkelf.system.rx_jitter_tolerance.measure_case_jitter`,
:func:`linkelf.core.analysis.tx_characterization.sinusoidal_jitter`): against the nominal clock, and through the clause's
reference clock recovery unit (first order, 4 MHz), which leaves A abs(1 - H(f)) of the jitter and is referred back by it. The
left panel holds the amplitudes against the cases; the right the residual the reference unit leaves, near 0.05 UI peak to peak
at every case: the cases lie on a shape whose amplitude falls as 1/f up to the unit's corner.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks.transmitter import PamTransmitter
from linkelf.core.analysis.clock_recovery import reference_cru_transfer
from linkelf.core.signal.sources.stimulus import edge_filter
from linkelf.core.types import TimeBase
from linkelf.profiles.rx_jitter_amplitude import jitter_cases
from linkelf.system.rx_jitter_tolerance import measure_case_jitter

name = "802.3ck-2022-163-KR"
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
tx = PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, jitter_point="output", edge=edge_filter("gaussian", 7.5e-12, tb.dt_s))
cases = jitter_cases(name)
rows = [(c, measure_case_jitter(name, tx, c.label)) for c in cases]
for c, j in rows:
    print(f"Case {c.label}: {c.f_hz / 1e6:7.3f} MHz, {c.amplitude_pp_ui:4.2f} UI pp; measured {j.pp_ui:.4f} UI pp against the nominal "
          f"clock, {j.referred_pp_ui:.4f} through the reference unit referred back (abs(1 - H) = {j.error_transfer:.4f})")

f = np.array([c.f_hz for c in cases])
amp = np.array([c.amplitude_pp_ui for c in cases])
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 3.6))
a1.loglog(f / 1e6, amp, "o", color="#2a78d6", label="the case (Table 162-17)", markersize=8, fillstyle="none")
a1.loglog(f / 1e6, [j.pp_ui for _, j in rows], "x", color="#eb6834", label="against the nominal clock")
a1.loglog(f / 1e6, [j.referred_pp_ui for _, j in rows], "+", color="#1baf7a", label="through the 4 MHz unit, referred back",
          markersize=10)
a1.set_xlabel("Jitter frequency (MHz)")
a1.set_ylabel("Sinusoidal jitter (UI pp)")
a1.legend(fontsize=7)
ff = np.geomspace(2e4, 1e8, 200)
a2.semilogx(ff / 1e6, np.maximum(2e5 / ff, 0.05) * np.abs(reference_cru_transfer(ff, 4e6).error), color="#888888",
            label="the cases' shape through the unit")
a2.semilogx(f / 1e6, [j.through_cru_pp_ui for _, j in rows], "o", color="#eb6834", label="measured residual")
a2.set_xlabel("Jitter frequency (MHz)")
a2.set_ylabel("Left by the reference unit (UI pp)")
a2.set_ylim(0, 0.06)
a2.legend(fontsize=7)
fig.suptitle("Jitter tolerance cases of Table 162-17, set and measured back")
fig.tight_layout()
plt.show()

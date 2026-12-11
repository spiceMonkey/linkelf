"""
TDECQ of an optical PAM4 transmitter, by both method families
==============================================================

An externally modulated laser (:class:`~linkelf.blocks.optical.Eml`) is driven with IEEE 802.3's SSPRQ pattern
(:func:`~linkelf.core.signal.sources.symbols.ssprq`) through the time-domain engine, its light goes through 500 m of
single-mode fiber into a photodetector, and the current is filtered by the reference receiver's fourth-order
Bessel-Thomson response. Two whole periods of the pattern are the capture
(:func:`~linkelf.core.analysis.optical.tdecq.capture`).

**Left: the histogram family** (IEEE 802.3-2022 121.8.5.3 with the numbers 124.8.5 gives it at 53.125 GBd: a receiver
at 26.5625 GHz, target SER 4.8e-4, five taps summing to 1, the main tap at positions 1 to 3 and at least 0.8, thresholds
within 1 % of the OMA). :func:`~linkelf.core.analysis.optical.tdecq.min_tdecq` searches the taps by Nelder-Mead from
the unit-sum MMSE start, then once more from its best point (its default polish pass); the eye is the equalized
waveform, with the two histogram windows (0.04 UI wide, 0.1 UI apart) and the three thresholds at the result.

**Right: the MMSE family** (P802.3dj D3.3 180.9.6.4 at 106.25 GBd: a receiver at 53.125 GHz, target SER 4.56e-4, 15
feed-forward taps and one feedback tap under Table 180-16's limits, thresholds within 2 % of OMA_TDECQ).
:func:`~linkelf.core.analysis.optical.tdecq.tdecq_mmse` solves the taps by MMSE with the trial noise at every sampling
phase; the eye is equalized with the taps of the best phase, the feedback symbol changing half a UI before it, with
the two regions and the thresholds. **Third panel:** its TDECQ against the sampling phase; TDECQ is the minimum.

The EML's 26 GHz electrode and its curved transmission close the 53.125 GBd eye without equalization (TDECQ near 18 dB
at the identity taps); the reference equalizer opens it to about 3 dB. The numbers are illustrative, not a compliance
claim.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Eml, Link, PamTransmitter, Photodetector, SingleModeFiber
from linkelf.core.analysis.optical import tdecq as T
from linkelf.core.signal.dsp.taps import MainTapRule, RatioTapRule
from linkelf.core.signal.sources.symbols import ssprq
from linkelf.core.types import Stimulus, TimeBase
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure
from linkelf.viz.eye import eye_density
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

M = 32
PATTERN = ssprq()
CURVE = ([-2.0, -1.5, -1.0, -0.5, 0.0], [0.04, 0.10, 0.25, 0.5, 0.8])     # the EML's power transmission T(V)


def bessel_thomson(f, f3db):
    s = 1j * f / f3db * 2.1139176749042154
    return 105.0 / (s**4 + 10 * s**3 + 45 * s**2 + 105 * s + 105)


def engine_capture(baud, electrode_hz, receiver_hz):
    """Two periods of SSPRQ through the transmitter, fiber and detector, then the reference receiver's response."""
    tb = TimeBase(ui_s=1 / baud, samples_per_ui=M)
    link = Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                      Eml("eml", tb, curve=CURVE, chirp_alpha=0.6, bias_v=-1.0, bandwidth_hz=electrode_hz, power_dbm=6.0,
                          wavelength_nm=1311.0),
                      SingleModeFiber("smf", tb, length_m=500.0),
                      Photodetector("pd", tb, responsivity_a_per_w=1.0, bandwidth_hz=2.0 * receiver_hz))
    conf = configure(link, design_profile("eml", values={"n_levels": 4}))
    run = TimeDomainEngine().run(conf, Stimulus("symbols", symbols=PATTERN), 3 * PATTERN.size, seed=1)
    i = run.values["outputs"][conf.link.through[-1]][1][-2 * PATTERN.size * M:]      # past the first period
    f = np.fft.rfftfreq(i.size, 1 / (baud * M))
    return T.capture(np.fft.irfft(np.fft.rfft(i) * bessel_thomson(f, receiver_hz), n=i.size), M, PATTERN)


def equalized(c, w, main, b=0.0, phase_ui=0.0):
    """The capture through the taps on every sample (tap k weights the waveform k - main UI earlier), less the feedback
    tap times the previous symbol, which changes half a UI before the sampling phase; and each sample's time in UI from
    the sampling instant (the symbol centre plus ``phase_ui``)."""
    r = c.waveform
    y = sum(wk * np.roll(r, (k - main) * M) for k, wk in enumerate(w) if wk)
    u = (np.arange(r.size) - c.offset) / M - phase_ui
    n = np.floor(u + 0.5).astype(int)
    x_prev = 2.0 * np.resize(c.symbols, r.size // M)[(n - 1) % (r.size // M)] / 3.0 - 1.0
    return u, y - b * x_prev


def draw(ax, u, y, res, width, phase_ui, title):
    """The eye over two UI centred on the sampling instant, the thresholds (dashed) and the two windows (solid)."""
    t = ((u + 1.0 + 0.5 / M) % 2.0) - 1.0 - 0.5 / M                 # one bin per sample time
    eye_density(ax, t, y * 1e3, bins=(2 * M, 220), range=((-1.0 - 0.5 / M, 1.0 - 0.5 / M), (y.min() * 1e3, y.max() * 1e3)),
                cmap="Blues", alpha=0.9, unit="V")
    for th in res.thresholds:
        ax.axhline(th * 1e3, color=PALETTE[1], lw=1.0, ls="--")
    for centre in res.windows_ui:
        for side in (-1, 1):
            ax.axvline(centre - phase_ui + side * width / 2, color=PALETTE[2], lw=1.0)
    ax.set_xlabel("Time (UI from the sampling instant)")
    ax.set_ylabel("Current (mA)")
    ax.set_title(title)


# ------------------------------------------------------------------ the histogram family at 53.125 GBd
c53 = engine_capture(53.125e9, 26e9, 26.5625e9)
hist = T.TdecqMethod("histogram", 53.125e9, 26.5625e9, 4.8e-4, MainTapRule(5, (0, 1, 2), 0.8), 0.01)
ident = T.tdecq_histogram(c53, [0, 1, 0, 0, 0], hist)
search = T.min_tdecq(c53, hist, tol=2e-3)
rh = search.result
print(f"histogram family: TDECQ {rh.tdecq_db:.2f} dB (identity taps {ident.tdecq_db:.1f} dB), C_eq {rh.ceq:.3f}, "
      f"TDECQ - 10 log10(C_eq) {rh.tdecq_less_ceq_db:.2f} dB, taps {np.round(rh.taps, 3).tolist()}; Nelder-Mead "
      f"{search.n_evaluations} evaluations, converged {search.converged}")

# ------------------------------------------------------------------ the MMSE family at 106.25 GBd
c106 = engine_capture(106.25e9, 60e9, 53.125e9)
limits = ((-3, -0.15, 0.1), (-2, -0.1, 0.25), (-1, -0.5, 0.1), (1, -0.6, 0.2), (2, -0.2, 0.3), (3, -0.15, 0.15),
          (4, -0.15, 0.15), (5, -0.15, 0.15), (6, -0.15, 0.15))
rule = RatioTapRule(15, (0, 1, 2, 3), limits, (-0.1, 0.1), main_min=0.9, main_max=2.5, prepost_max=0.25, b1_min=0.0,
                    b1_max=0.33)
mmse = T.TdecqMethod("mmse", 106.25e9, 53.125e9, 4.56e-4, rule, 0.02, phase_step=2)
rm = T.tdecq_mmse(c106, mmse)
print(f"MMSE family: TDECQ {rm.tdecq_db:.2f} dB at phase {rm.phase_ui:+.3f} UI, C_eq {rm.ceq:.3f}, main tap "
      f"{rm.main}, b(1) {rm.b1:.3f} of the target gain (OMA_TDECQ / 2 measured {rm.b1_reference * 1e3:.3f} mA)")

with style():
    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(13.0, 4.0), gridspec_kw={"width_ratios": [1.0, 1.0, 0.62]})
    draw(a1, *equalized(c53, rh.taps, rh.main), rh, hist.window_ui, rh.phase_ui,
         f"Histogram family, 53.125 GBd: {rh.tdecq_db:.2f} dB")
    draw(a2, *equalized(c106, rm.taps, rm.main, float(rm.dfe[0]), rm.phase_ui), rm, mmse.window_ui, rm.phase_ui,
         f"MMSE family, 106.25 GBd: {rm.tdecq_db:.2f} dB")
    phases = np.sort((np.arange(0, M, mmse.phase_step) + M // 2) % M - M // 2) / M
    finite = np.isfinite(rm.per_phase_db)
    a3.plot(phases[finite], rm.per_phase_db[finite], color=PALETTE[0], lw=1.5, marker="o", ms=3)
    a3.axvline(rm.phase_ui, color=REFERENCE_COLOR, lw=1.0)
    a3.set_xlabel("Sampling phase (UI)")
    a3.set_ylabel("TDECQ at the phase (dB)")
    a3.set_title("MMSE family: the phase scan")
    fig.tight_layout()
    plt.show()

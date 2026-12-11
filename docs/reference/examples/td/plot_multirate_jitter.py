"""
A reference clock's phase noise as jitter at one value per UI
=============================================================

A reference clock's single-sideband phase noise, given as anchor points from 1 kHz to 100 MHz (log-log between
them, flat beyond), becomes a timing spectrum in UI^2/Hz for a link at 53.125 GBd with a half-rate clock
(S_UI = 2 * 10^(L / 10) * (f_baud / (2 pi f0))^2, f0 = f_baud / 2). Almost all of its shape lies below 13 MHz, the
first bin of the single-rate shaper (f_baud / 4096), which therefore holds the 1 kHz level over that whole bin. The
multirate stream synthesizes the slow part at decimated rates and interpolates it to one value per UI, so the
sequence's PSD follows the profile from its lowest frequency (here 1 kHz) up to f_baud / 2.

The left panel draws the PSD each stream realizes (exactly, from its filters) and the Welch estimate of a run of
2^23 UI (158 us, which resolves offsets down to about 100 kHz). The right panel shows the new stream's sampling
offsets over that run averaged over 1024 UI (19 ns), which hides the white floor and shows the slow wander of the
profile's low offsets; a single-rate stream of this size has none below 13 MHz.
Uses :func:`linkelf.core.noise.streams.multirate_noise_new`, :func:`linkelf.core.noise.streams.gaussian_noise_new`,
:func:`linkelf.core.noise.streams.stream_psd`, :func:`linkelf.core.noise.streams.noise_read` and
:func:`linkelf.core.noise.streams.psd_estimate`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise.streams import (gaussian_noise_new, multirate_noise_new, noise_read, psd_estimate,
                                        stream_psd)

f_baud = 53.125e9
f0 = f_baud / 2                                                         # the half-rate clock the profile is for
anchors_hz = np.array([1e3, 1e4, 1e5, 1e6, 3e6, 1e7, 1e8])
anchors_dbc = np.array([-85.0, -105.0, -115.0, -118.0, -120.0, -135.0, -150.0])

f = np.r_[0.0, np.geomspace(1e3, f_baud / 2, 800)]
l_dbc = np.interp(np.log10(np.maximum(f, 1e3)), np.log10(anchors_hz), anchors_dbc)   # log-log, flat beyond the ends
s_ui = 2 * 10 ** (l_dbc / 10) * (f_baud / (2 * np.pi * f0)) ** 2                      # UI^2/Hz, one-sided

new = multirate_noise_new(f, s_ui, f_baud, np.random.default_rng(2026), f_min_hz=1e3)
old = gaussian_noise_new(f, s_ui, f_baud, np.random.default_rng(2026))
print(f"multirate stream: {len(new.bands)} bands, from {new.f_min_hz:.0f} Hz")
print(f"rms jitter: profile from 1 kHz {np.sqrt(np.trapezoid(s_ui[1:], f[1:])) * 1e3:.3f} mUI, "
      f"new stream {np.sqrt(new.variance) * 1e3:.3f} mUI (left out below 1 kHz: {np.sqrt(new.omitted_variance) * 1e3:.3f}"
      f" mUI), single-rate shaper {np.sqrt(np.sum(old.fir ** 2)) * 1e3:.1f} mUI")

n, chunk = 2**23, 2**18
runs = {}
for name, stream in (("new", new), ("old", old)):
    x = np.empty(n)
    for k in range(0, n, chunk):                                        # read as the engine does, chunk by chunk
        stream, x[k: k + chunk] = noise_read(stream, chunk)
    runs[name] = x
print(f"run of {n} UI: rms {np.std(runs['new']) * 1e3:.3f} mUI (new), {np.std(runs['old']) * 1e3:.1f} mUI (single-rate)")

fp = np.geomspace(1e3, f_baud / 2, 1200)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 3.8), gridspec_kw={"width_ratios": [1.35, 1]})
for name, stream, color, label in (("old", old, "#eb6834", "single-rate shaper (n_fft 4096)"),
                                   ("new", new, "#2a78d6", "multirate stream")):
    fe, pe = psd_estimate(runs[name], f_baud, 2**19)
    keep = fe > 2e5
    a1.loglog(fe[keep], pe[keep], color=color, lw=0.6, alpha=0.35)
    a1.loglog(fp, stream_psd(stream, fp, f_baud), color=color, lw=1.6, label=label)
a1.loglog(fp, np.interp(fp, f, s_ui), color="#0b0b0b", lw=1.0, ls="--", label="profile")
a1.axvline(f_baud / 4096, color="#d9d8d4", lw=1.0)
a1.text(f_baud / 4096 * 1.15, 3e-9, "f_baud / 4096", color="#52514e", fontsize=8)
a1.set_xlim(1e3, f_baud / 2)
a1.set_ylim(1e-19, 1e-8)
a1.set_xlabel("Offset frequency (Hz)")
a1.set_ylabel("Jitter PSD (UI^2/Hz)")
a1.set_title("Realized PSD (solid) and Welch estimate (light)", fontsize=9)
a1.legend(fontsize=8, loc="lower left")
t_us = (np.arange(n // 1024) + 0.5) * 1024 / f_baud * 1e6
a2.plot(t_us, runs["new"].reshape(-1, 1024).mean(axis=1) * 1e3, color="#2a78d6", lw=0.8)
a2.set_xlabel("Time (us)")
a2.set_ylabel("Sampling offset, 1024-UI mean (mUI)")
a2.set_title("Multirate stream over the run", fontsize=9)
plt.tight_layout()
plt.show()

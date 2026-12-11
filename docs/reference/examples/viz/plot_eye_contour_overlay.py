"""
Statistical eye contours over a time-domain eye
===============================================

One PAM4 pulse response seen two ways. The time-domain view: 20,000 random symbols through the pulse,
plus Gaussian noise, drawn as a sample density with :func:`linkelf.viz.eye.eye_density`. The
statistical view: at every phase of the UI, the interference PDF of the other cursors
(:func:`linkelf.core.operators.distributions.pdf_peak_distortion`) convolved with the same Gaussian noise
(:func:`linkelf.core.operators.distributions.pdf_gaussian`, :func:`linkelf.core.operators.distributions.pdf_convolve`), and per eye the
bottom contour of the upper level and the top contour of the lower level at a target BER, one array
of shape ``(S, 2 (L - 1))``, drawn over it with :func:`linkelf.viz.eye.eye_contour`. The lower the BER, the further
the contours move into the eye; the 1e-2 contours run along the edges of the simulated clouds
(20,000 symbols per phase reach probabilities of about 1e-4).
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf import viz
from linkelf.core.operators.distributions import pam_levels, pdf_convolve, pdf_gaussian, pdf_peak_distortion

m, levels, sigma = 32, 4, 2.0e-3               # samples per UI, PAM4, noise RMS in V
t = np.arange(12 * m) / m
pulse = 0.12 * np.exp(-0.5 * ((t - 3.0) / 0.4) ** 2) + 0.012 * np.exp(-(t - 3.0) / 1.5) * (t > 3.0)
peak = int(np.argmax(pulse))

# time domain: random symbols, the waveform as a sum of shifted pulses, noise
rng = np.random.default_rng(7)
a = pam_levels(levels)[rng.integers(0, levels, 20_000)]
up = np.zeros(a.size * m)
up[::m] = a
wave = np.convolve(up, pulse)[: a.size * m] + rng.normal(0, sigma, a.size * m)
n = np.arange(wave.size)[20 * m:]               # skip the start-up
phase = (n - peak + m // 2) % m                  # sample m // 2 is the pulse peak (eye centre)
t_ui = (phase - m // 2) / m

# statistical: per phase, other cursors' interference * noise; contours at a BER
bin_v = 1e-4
noise = pdf_gaussian(sigma, 8.0, bin_v)


def contour(ber):
    out = np.zeros((m, 2 * (levels - 1)))
    for p in range(m):
        k = peak + p - m // 2
        main = pulse[k]
        others = np.delete(pulse[k % m::m], k // m)
        isi = pdf_convolve(pdf_peak_distortion(others, levels, bin_v), noise)
        x, cdf = isi.x_v, np.cumsum(isi.y)
        low, high = x[np.argmax(cdf > ber)], x[np.argmax(cdf > 1 - ber)]   # BER quantiles of the spread
        for e in range(levels - 1):
            lo_level, up_level = pam_levels(levels)[e] * main, pam_levels(levels)[e + 1] * main
            out[p, 2 * e], out[p, 2 * e + 1] = up_level + low, lo_level + high
    return out


contours = {ber: contour(ber) for ber in (1e-2, 1e-6, 1e-12)}
print("eye height at the centre, middle eye (mV):",
      {f"{b:g}": round(float(1e3 * (c[m // 2, 2] - c[m // 2, 3])), 2) for b, c in contours.items()})

with viz.style():
    fig, ax = plt.subplots(figsize=(7, 4.4))
    viz.eye_density(ax, t_ui, wave[n], bins=(m, 200), range=((-0.5, 0.5), (-0.18, 0.18)))
    viz.eye_contour(ax, {f"BER {b:g}": c for b, c in contours.items()},
                    colors={"BER 0.01": "#eda100", "BER 1e-06": "#eb6834", "BER 1e-12": "#2a78d6"})
    ax.set_title("PAM4: time-domain eye with statistical contours")
    plt.show()  # sphinx-gallery captures the figure

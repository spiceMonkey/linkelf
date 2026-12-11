"""
MLSE: a Viterbi detector on 1 + b1 D against the error-event model
==================================================================

The MLSE reference receiver of the draft Annex 178A (802.3dj) keeps the first post-cursor b1 of the
Rx FFE output and detects the sequence instead of slicing each symbol. Its statistical model sums the
probabilities of the alternating error events (178A-37/38). Here a Viterbi detector runs on PAM4
through 1 + 0.6 D with white Gaussian noise; its counted error events (normalized as a detector error
ratio) are compared with the model and with a data-aided DFE at several noise levels. Uses :func:`linkelf.core.signal.dsp.viterbi.viterbi_new`,
:func:`linkelf.core.signal.dsp.viterbi.viterbi_chunk`, :func:`linkelf.core.signal.dsp.viterbi.error_events` and
:func:`linkelf.core.analysis.mlse.mlse_detector_error_ratio`.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from linkelf.core.analysis.mlse import mlse_detector_error_ratio
from linkelf.core.operators.distributions import pam_levels, pdf_gaussian
from linkelf.core.signal.dsp.viterbi import error_events, viterbi_chunk, viterbi_flush, viterbi_new

L, b1, n = 4, 0.6, 1 << 18
lv = pam_levels(L)
A = 1 / (L - 1)                                      # half the level spacing
norm = L / (2 * (L - 1))                             # normalization of the detector error ratio
rng = np.random.default_rng(1)
a = rng.integers(0, L, n)
w = rng.standard_normal(n)
sigmas = A / 10 ** (np.array([15.5, 16.5, 17.5, 18.5]) / 20) * 3
counted, model, dfe = [], [], []
for s in sigmas:
    z = lv[a] + b1 * np.r_[lv[0], lv[a[:-1]]] + s * w
    v = viterbi_new(lv, [b1], depth=64)
    r = viterbi_chunk(v, z)
    d = np.r_[r.symbols, viterbi_flush(r.state).symbols]
    counted.append(error_events(d[100:], a[100:]).n_events / (n - 100) * norm)
    model.append(mlse_detector_error_ratio(pdf_gaussian(s, 16.0, s / 400), np.r_[1.0, np.zeros(100)], b1, A, L,
                                           max_ui=100).der)
    dfe.append(stats.norm.sf(A / s))
    print(f"sigma {s * 1e3:.1f} mV: Viterbi DER {counted[-1]:.3g}, error-event model {model[-1]:.3g}, DFE {dfe[-1]:.3g}")

fig, ax = plt.subplots(figsize=(6.4, 3.4))
ax.semilogy(sigmas * 1e3, model, color="#2a78d6", label="error-event model (178A-37/38)")
ax.semilogy(sigmas * 1e3, counted, "o", color="#eb6834", label="Viterbi, counted error events")
ax.semilogy(sigmas * 1e3, dfe, ":", color="#1baf7a", label="DFE (correct decisions), Q(A/sigma)")
ax.set_xlabel("Noise rms (mV), levels +-1, +-1/3")
ax.set_ylabel("Detector error ratio")
ax.legend(fontsize=8)
fig.tight_layout()
plt.show()

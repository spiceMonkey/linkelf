"""
Receiver sensitivity: the search for the lowest OMA, and the NOTE's estimate
============================================================================

IEEE 802.3's optical PMD clauses measure a receiver's sensitivity, and its stressed sensitivity, as the lowest OMA_outer at
which it meets its error ratio (IEEE Std 802.3-2022 121.8.9 and 121.8.10; P802.3dj D3.3 180.9.14 and 180.9.15). A simulated run
proves a fail, and a pass only when it is long enough, so each OMA gets a verdict of ``pass``, ``fail`` or ``not proven``, and
:func:`~linkelf.core.analysis.sensitivity.search_lowest_level` bisects for where the verdict changes
(:mod:`linkelf.system.rx_sensitivity` runs the time-domain engine at each OMA through an attenuator).

The left panel is a receiver whose BER is known in closed form: Gray-coded PAM4 with equal level spacing and Gaussian noise of
RMS sigma at the slicer, BER = 3/4 Q(OMA / 6 sigma). Each OMA's run counts the bit errors of 2 million bits (a binomial draw)
and is judged against the 2.4e-4 of 121.1.1 by its Clopper-Pearson bounds at 99 %. The search finds the highest OMA proven
failing and the lowest proven passing, each to 0.05 dB of the OMAs the runs could not settle; the closed form's threshold lies
between them.

The right panel is the NOTE of 180.9.14 and 180.9.15: to predict the block error ratio from a short test, fit a straight line
to log10 Hm(k) over the three highest bins with ten or more counts and extrapolate to Hm(16)
(:func:`~linkelf.core.analysis.error_ratio.histogram_estimate`). On the histogram of random errors (the binomial of Equation
(174A-5)) the line falls more slowly than the binomial's tail, so the estimate reads high, the more so the fewer the test
blocks counted: an estimate, never a verdict.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

from linkelf.core.analysis import error_ratio as E
from linkelf.core.analysis.sensitivity import search_lowest_level

sigma, target, bits = 1.0e-5, 2.4e-4, 2_000_000


def ber(oma_dbm):
    return 0.75 * stats.norm.sf(10 ** (np.asarray(oma_dbm) / 10) * 1e-3 / (6 * sigma))


def run(oma_dbm):
    """A run of 2e6 bits: its errors a binomial draw (one uniform for every OMA, as one seed gives), judged at 99 %."""
    k = int(stats.binom.ppf(0.4, bits, ber(oma_dbm)))
    lo = stats.beta.ppf(0.01, k, bits - k + 1) if k else 0.0
    hi = stats.beta.ppf(0.99, k + 1, bits - k)
    return ("fail" if lo > target else "pass" if hi <= target else "not proven"), {"ber": k / bits, "runs": 1, "bits": bits}


threshold = 10 * np.log10(6 * sigma * stats.norm.isf(target / 0.75) / 1e-3)
s = search_lowest_level(run, threshold - 3, threshold + 3, resolution=0.05)
print(f"closed-form threshold {threshold:.3f} dBm; highest proven fail {s.highest_fail:.3f} dBm, lowest proven pass "
      f"{s.lowest_pass:.3f} dBm; not proven at {[round(x, 3) for x in s.not_proven]}; {s.evaluations} runs, monotone {s.monotone}")

blue, orange, green, ink, muted = "#2a78d6", "#eb6834", "#1baf7a", "#3d3d3d", "#8c8c8c"
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.8))
x = np.linspace(threshold - 2, threshold + 2, 200)
ax1.semilogy(x, ber(x), color=ink, lw=1.5, label="3/4 Q(OMA / 6 sigma)")
ax1.axhline(target, color=muted, lw=0.8, ls="--")
for verdict, c in (("fail", orange), ("not proven", muted), ("pass", green)):
    pts = [(p.level, p.info["ber"]) for p in s.points if p.verdict == verdict and p.info["ber"] > 0]
    if pts:
        ax1.semilogy(*zip(*pts), "o", color=c, ms=5, label=verdict)
ax1.axvspan(s.highest_fail, s.lowest_pass, color=blue, alpha=0.12, lw=0)
ax1.set_xlim(x[0], x[-1])
ax1.set_ylim(1e-6, 1e-2)
ax1.set_xlabel("OMA_outer at the receiver (dBm)")
ax1.set_ylabel("BER")
ax1.set_title("Bisection; shaded: highest fail to lowest pass", fontsize=9)
ax1.legend(fontsize=7, loc="upper right")
ax1.grid(True, which="major", color="#e6e6e6", lw=0.6)

bm = E.ber_max(2.921e-4, 6.4e-5)
h = E.hmax(0.8 * bm, p=1, tail=True)
true = E.bler_per_lane(h, p=1, ber_added=6.4e-5)
k = np.arange(1, 17)
ax2.semilogy(k, h[1:], color=ink, lw=1.8, label="binomial, 0.8 BERmax")
for blocks, c in ((1e4, orange), (1e6, blue)):
    est = E.error_ratio_estimate(np.round(h * blocks).astype(np.int64), p=1, ber_added=6.4e-5, bler_limit=1.45e-11,
                                 ber_total=2.921e-4)
    ax2.semilogy(k, est.histogram.hm[1:], "--", color=c, lw=1.4,
                 label=f"{blocks:.0e} blocks: fit on k = {est.histogram.fit_k[0]} to {est.histogram.fit_k[-1]}")
    print(f"{blocks:.0e} test blocks: estimated BLER {est.bler:.3g} against the true {true:.3g} ({est.bler / true:.0f} times); "
          f"under the limit: {est.bler_under_limit} (an estimate)")
ax2.set_xlabel("Errored test symbols per test block, k")
ax2.set_ylabel("Hm(k)")
ax2.set_ylim(1e-16, 1)
ax2.set_title("The NOTE's line (dashed) against the binomial tail", fontsize=9)
ax2.legend(fontsize=7, loc="lower left")
ax2.grid(True, which="major", color="#e6e6e6", lw=0.6)
fig.tight_layout()
plt.show()

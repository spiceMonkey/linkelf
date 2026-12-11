"""
Error ratio methods of Annex 174A: the receiver mask and the BLER
=================================================================

The 200 Gb/s per lane PMDs of IEEE P802.3dj D3.3 (an unapproved draft) judge a receiver by Annex 174A: a PRBS checker counts,
in each test block of 544 / p test symbols (five PAM4 symbols each), the test symbols with an error, and the histogram of those
counts is held against a mask Hmax(k) (174A.9.5) or turned into a block error ratio, BLER (174A.9.6, 174A.9.7), which must stay
below the codeword error ratio of the PCS-to-PCS path, 1.45e-11 (174A.6). The clauses' numbers are profile data
(:mod:`linkelf.profiles.error_ratio`); the methods are :mod:`linkelf.core.analysis.error_ratio`.

The left panel draws Hmax(k) from Equations (174A-5) and (174A-6) (:func:`~linkelf.core.analysis.error_ratio.hmax`) at
Clause 180's BERmax, 2.921e-4 less 6.4e-5, for p = 1, 2, 4 and 8, against Table 180-20 as the draft prints it: every entry
agrees to its last printed digit.

The right panel draws the BLER of one lane by 174A.9.6 (:func:`~linkelf.core.analysis.error_ratio.bler_per_lane`) against the
lane's BER, for random bit errors, with the BERadded of Clause 180 and of Clause 178. A lane exactly at BERmax gives a BLER above
the limit (by 7.7 % for Clause 180, 2.7 % for Clause 178): the method convolves the added errors' histogram on test symbols of
their own, so the composite has a heavier tail than one binomial at BERtotal. The BER that meets the limit by this method is a
little below BERmax.
"""

import matplotlib.pyplot as plt
import numpy as np
from scipy import optimize

from linkelf.core.analysis import error_ratio as E
from linkelf.profiles.error_ratio import error_ratio_profile, receiver_mask

p180, p178 = error_ratio_profile("P802.3dj-D3.3-180-DR"), error_ratio_profile("P802.3dj-D3.3-178-KR")
limit = p180.value("bler_limit")
bmax = E.ber_max(p180.value("ber_total"), p180.value("ber_added"))
print(f"Clause 180: BERtotal {p180.value('ber_total'):g}, BERadded {p180.value('ber_added'):g}, BERmax {bmax:.4g}, "
      f"BLER limit {limit:g}")
print(f"codeword error ratio of RS(544,514) at BERtotal: {E.codeword_error_ratio(p180.value('ber_total')):.4g}")

k = np.arange(1, 17)
blue, orange, green, ink, muted = "#2a78d6", "#eb6834", "#1baf7a", "#3d3d3d", "#8c8c8c"
colors = {1: ink, 2: blue, 4: green, 8: orange}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.8))
for p, c in colors.items():
    got = E.hmax(bmax, p=p)[1:]
    printed = np.array(receiver_mask("180-20", p))
    digits = np.array([len(f"{w:e}".split("e")[0].replace(".", "").rstrip("0")) for w in printed])
    units = np.abs(got - printed) / 10.0 ** (np.floor(np.log10(printed)) - digits + 1)
    print(f"p = {p}: Hmax(1) {got[0]:.3g}, Hmax(16) {got[-1]:.3g}; off Table 180-20 by at most {units.max():.2f} of its last digit")
    ax1.semilogy(k, got, color=c, lw=1.8, label=f"p = {p}")
    ax1.semilogy(k, printed, "o", color=c, mfc="white", ms=5)
ax1.set_xlabel("Errored test symbols per test block, k")
ax1.set_ylabel("Hmax(k)")
ax1.set_title("Equation (174A-5) (lines), Table 180-20 (circles)", fontsize=9)
ax1.legend(fontsize=7, loc="lower left")
ax1.grid(True, which="major", color="#e6e6e6", lw=0.6)

ber = np.geomspace(1.5e-4, 3.2e-4, 80)
for prof, c in ((p180, blue), (p178, green)):
    added = prof.value("ber_added")
    m = E.ber_max(prof.value("ber_total"), added)
    bler = [E.bler_per_lane(E.hmax(b, p=1, tail=True), p=1, ber_added=added) for b in ber]
    at_max = E.bler_per_lane(E.hmax(m, p=1, tail=True), p=1, ber_added=added)
    meets = optimize.brentq(lambda b: np.log(E.bler_per_lane(E.hmax(b, tail=True), p=1, ber_added=added) / limit), 1e-4, 3e-4)
    print(f"Clause {prof.value('clause')}: BLER at BERmax {m:.4g} is {at_max:.4g} ({at_max / limit:.3f} of the limit); "
          f"the limit is met up to a BER of {meets:.4g}")
    ax2.loglog(ber, bler, color=c, lw=2, label=f"Clause {prof.value('clause')}, BERadded {added:g}")
    ax2.axvline(m, color=c, lw=0.8, ls="--")
    ax2.plot([m], [at_max], "o", color=c)
ax2.axhline(limit, color=ink, lw=1, label="BLER limit, 1.45e-11")
ax2.set_xlabel("Lane BER (random bit errors)")
ax2.set_ylabel("BLER by 174A.9.6")
ax2.set_title("BERmax dashed; the dot is the lane at BERmax", fontsize=9)
ax2.legend(fontsize=7, loc="upper left")
ax2.grid(True, which="major", color="#e6e6e6", lw=0.6)
fig.tight_layout()
plt.show()

# %%
# A run's verdict
# ---------------
# :func:`~linkelf.core.analysis.error_ratio.error_ratio_report` takes a run's decisions and transmitted symbols per lane. A
# simulated run is short: here 400 test blocks of a lane at BERmax, judged by Clause 180's numbers for 200GBASE-DR1. A short run
# proves a fail, never a pass; the report says how many test blocks an error-free lane would need to prove one.

rng = np.random.default_rng(1)
n = 100 * 4 * 5 * 544                                                 # 100 sets of four test blocks
tx = rng.integers(0, 4, n)
flip = rng.random(n) < 2 * bmax                                       # a PAM4 symbol errs with probability 2 BER (one bit)
rx = np.where(flip, np.where(tx == 3, 2, tx + 1), tx)
r = E.error_ratio_report([rx], [tx], ber_total=p180.value("ber_total"), ber_added=p180.value("ber_added"), bler_limit=limit,
                         mask=receiver_mask("180-20", 1))
lane = r.lanes[0]
print("bin counters:", lane.counts.tolist())
print("verdicts:", r.verdicts)
print(f"BLER {lane.bler:.3g}, bounds {lane.bler_bounds[0]:.3g} to {lane.bler_bounds[1]:.3g}")
print(f"test blocks held: {r.blocks}; to prove a pass an error-free lane needs {r.blocks_needed['per_lane']:.3g} (BLER) "
      f"and {r.blocks_needed['mask']:.3g} (mask)")

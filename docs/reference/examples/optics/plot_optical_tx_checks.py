"""
An optical transmitter's transition time, OFF power, wavelength and SMSR against its transmit table
=====================================================================================================

Beside TDECQ, the transmit tables of the optical PMD clauses bound the transmitter transition time, the average launch power of
the OFF transmitter, the lane wavelength and the side-mode suppression ratio. :func:`~linkelf.system.optical_tx.run_transmitter_checks`
judges a transmitter against those rows of a TDECQ profile (:mod:`linkelf.profiles.tdecq`, ``transmitter_limits``):

- the **transition time**, the slower of the 20 % to 80 % rise and the 80 % to 20 % fall of OMA_outer, on a pattern the clause's
  table names for it (:func:`~linkelf.system.optical_tx.test_pattern`: the square wave for the 2022 clauses, SSPRQ for the drafts),
  through the clause's fourth-order Bessel-Thomson O/E and oscilloscope and a short patch cable (no return loss, no test fiber);
- the **OFF transmitter**: the transmitter with its light turned off (:func:`~linkelf.system.optical_tx.transmitter_off`), as the
  transmit disable functions do, its average power at its output; a transmitter that leaks light when off is the user's model;
- the **wavelength**: the laser block's, within its lane's closed range; the **SMSR**: the transmitter's declared value, since no
  laser model carries side modes.

The same PAM4 driver and EML, at a fast and a slow electrode (its pole at 0.6 and 0.25 times the signaling rate), are judged against
IEEE 802.3-2022 Clause 140 (100GBASE-DR, 17 ps) and P802.3dj D3.3 Clause 180 (200GBASE-DR1, 8 ps, an unapproved draft). The plot
shows each transmitter's averaged rising edge through the clause's filter, with the 20 % and 80 % levels of OMA_outer. The
transmitters' numbers are illustrative, not a product's.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Eml, Link, PamTransmitter
from linkelf.core.analysis.optical import signal_checks as S
from linkelf.core.analysis.optical.tdecq import outer_levels
from linkelf.core.types import TimeBase
from linkelf.system.optical_tx import run_transmitter_checks
from linkelf.viz.theme import PALETTE, style

M = 32


def transmitter(baud, pole):
    """A PAM4 driver into an EML at 1311 nm whose electrode has a single pole at ``pole`` times the signaling rate."""
    tb = TimeBase(ui_s=1 / baud, samples_per_ui=M)
    return Link.chain(PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.5),
                      Eml("eml", tb, curve=lambda v: np.clip(0.5 + 0.8 * np.asarray(v), 0.0, 1.0), power_dbm=3.0, wavelength_nm=1311.0,
                          bandwidth_hz=pole * baud))


CASES = (("100GBASE-DR", "802.3-2022-140-100GBASE-DR", 53.125e9), ("200GBASE-DR1", "P802.3dj-D3.3-180-DR1", 106.25e9))
runs = {}
for pmd, profile, baud in CASES:
    for pole in (0.6, 0.25):
        r = run_transmitter_checks(transmitter(baud, pole), profile, smsr_db=35.0)
        runs[pmd, pole] = (r, baud)
        print(f"\n{pmd}, electrode pole {pole} x the signaling rate: {r.verdict.upper()} (transition time on {r.values['patterns']['transition_time']})")
        for q, measured, bound, limit, margin, passed in r.table():
            print(f"  {q:20s} {measured:10.3f}   {bound:>4s} {limit:9.2f} {margin:+9.3f}  {'pass' if passed else 'FAIL'}")


def rising_edge(c):
    """The capture's averaged rising edge (the sequence of five zeros then six threes), in UI from the symbol boundary."""
    m, n, k = c.samples_per_ui, c.symbols.size, len(S.RISING)
    fold = np.roll(c.waveform, -(c.offset - m // 2)).reshape(-1, n * m).mean(axis=0)       # one period, as the measurement folds it
    ext = np.r_[c.symbols, c.symbols[:k - 1]]
    at = np.flatnonzero(np.all([ext[j:j + n] == v for j, v in enumerate(S.RISING)], axis=0))
    y = np.mean([np.take(fold, (i * m + np.arange(k * m)) % fold.size) for i in at], axis=0)
    return np.arange(y.size) / m - 5.0, y


with style():
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.0))
    for ax, pmd in zip(axes, ("100GBASE-DR", "200GBASE-DR1")):
        for k, pole in enumerate((0.6, 0.25)):
            r, baud = runs[pmd, pole]
            c = r.values["capture"]
            t, y = rising_edge(c)
            p3, p0 = outer_levels(c)
            chk = r.checks[0]
            ax.plot(t * 1e12 / baud, (y - p0) / (p3 - p0), color=PALETTE[k],
                    label=f"pole {pole} x rate: {chk.measured:.2f} ps ({'pass' if chk.passed else 'fail'}, limit {chk.limit:g} ps)")
        for level in (0.2, 0.8):
            ax.axhline(level, color=PALETTE[3], lw=0.8, ls="--")
        ax.set_xlim(-2.5e12 / baud, 4e12 / baud)
        ax.set_xlabel("Time from the symbol boundary (ps)")
        ax.set_ylabel("Power, fraction of OMA_outer")
        ax.set_title(f"{pmd}: the transition time's rising edge")
        ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    plt.show()

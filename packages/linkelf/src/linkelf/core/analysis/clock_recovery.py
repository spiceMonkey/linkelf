"""The reference clock recovery unit of IEEE 802.3's optical and electrical measurements, as a jitter transfer.

The single-mode PMD clauses measure a transmitter's eye (TDECQ and TECQ) and calibrate the stressed receiver's test signal
(SECQ) on a clock recovered from the signal itself. The standard states that clock recovery unit (CRU) by two numbers only, a
corner frequency and a slope of 20 dB per decade, and lets it be built in hardware or software: IEEE Std 802.3-2022 121.8.5.1
and 122.8.5.1 (4 MHz), which Clauses 124, 140 and 151 take by reference; IEEE P802.3dj D3.3 180.9.2 (4 MHz), which 181.9.2 takes by
reference, and 182.9.2 and 183.9.2 (4.27 MHz, for the rate of 113.4375 GBd, repeated in the TDECQ exceptions of 182.9.6 and
183.9.6). The electrical PMD clauses state the unit of their transmitter measurements the same way, 4 MHz and 20 dB per
decade: IEEE Std 802.3ck-2022 162.9.4.1.1 (the linear fit to the measured waveform) and 162.9.4.7 (output jitter, which
states the corner for its even-odd jitter on PRBS13Q and allows 1 MHz there instead; its JRMS and J3u follow 120D.3.1.8.1,
whose CRU 120D.3.1.8 states the same), which Clause 163 takes through its Table 163-5, and IEEE
P802.3dj D3.3 179.9.4.2.1 and 179.9.4.7, which Clause 178 takes through its Table 178-6. A unit with one corner and one
slope is a first-order loop. Its jitter transfer, the recovered clock's phase over the data's phase at a jitter frequency f,
and its error transfer, the jitter left between the data and that clock, which is what the measurement sees, are

    H(f) = 1 / (1 + j f / f_c),        E(f) = 1 - H(f) = (j f / f_c) / (1 + j f / f_c).

So |H| = |E| = 1 / sqrt(2) at the corner f_c; H falls at 20 dB per decade above the corner (the unit stops following the
jitter) and E rises at 20 dB per decade below it (slow jitter is tracked out of the eye). The profiles carry the corner and
the slope per clause (``cru_corner_mhz``, ``cru_slope_db_per_decade``; :func:`linkelf.profiles.jtol.cru_transfer` reads
them), so a design CDR's jitter transfer (:func:`linkelf.core.signal.dsp.cdr.jitter_transfer`) and its tolerance
(:func:`linkelf.core.analysis.jtol.jtol_linear`) can be set beside the reference unit's on the same link.

The software unit TDECQ runs (:func:`linkelf.core.analysis.optical.tdecq.recover_clock`: a first-order loop updated at the
signal's crossings) realizes this transfer; on a capture with known sinusoidal jitter its recovered clock follows H within
0.01 between a tenth and ten times the corner.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

__all__ = ["CruTransfer", "reference_cru_transfer"]


class CruTransfer(NamedTuple):
    """A reference clock recovery unit's response: ``jitter`` the jitter transfer H(f) (complex), ``error`` the error
    transfer 1 - H(f) (complex), on ``f_hz``, for the unit's ``corner_hz``."""

    f_hz: np.ndarray
    jitter: np.ndarray
    error: np.ndarray
    corner_hz: float


def reference_cru_transfer(f_hz, corner_hz, *, slope_db_per_decade=20.0) -> CruTransfer:
    """The jitter and error transfers of IEEE 802.3's reference clock recovery unit: first order, its corner at ``corner_hz``.

    Parameters
    ----------
    f_hz : array_like
        Jitter frequencies, Hz.
    corner_hz : float
        The corner: 4 MHz in IEEE Std 802.3-2022 121.8.5.1 and 122.8.5.1 and IEEE P802.3dj D3.3 180.9.2, 4.27 MHz in
        P802.3dj D3.3 182.9.2 and 183.9.2; for the electrical transmitter measurements 4 MHz in IEEE Std 802.3ck-2022
        162.9.4.1.1 and 162.9.4.7 (1 MHz allowed for the even-odd jitter on PRBS13Q) and P802.3dj D3.3 179.9.4.2.1 and
        179.9.4.7 (a profile's ``cru_corner_mhz``).
    slope_db_per_decade : float, default 20
        The slope the clause states; the 802.3 unit is first order, so 20 is the only slope built.

    Returns
    -------
    CruTransfer
        H(f) = 1 / (1 + j f / f_c) and E(f) = 1 - H(f).

    Raises
    ------
    ValueError
        A corner that is not a positive finite frequency, or a slope other than 20 dB per decade.

    Examples
    --------
    >>> t = reference_cru_transfer([4e5, 4e6, 4e7, 4e8], 4e6)
    >>> np.abs(t.jitter).round(4).tolist()
    [0.995, 0.7071, 0.0995, 0.01]
    >>> np.abs(t.error).round(4).tolist()
    [0.0995, 0.7071, 0.995, 1.0]
    """
    fc = float(corner_hz)
    if not (np.isfinite(fc) and fc > 0):
        raise ValueError(f"corner_hz must be a positive finite frequency, not {corner_hz!r}")
    if float(slope_db_per_decade) != 20.0:
        raise ValueError(f"the 802.3 reference clock recovery unit is first order, 20 dB per decade; "
                         f"a slope of {slope_db_per_decade!r} dB per decade is not built")
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    x = 1j * f / fc
    return CruTransfer(f, 1.0 / (1.0 + x), x / (1.0 + x), fc)

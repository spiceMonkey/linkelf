"""Laser noise as named data, and a design profile's laser-noise parameters read as a number or a name.

A laser's RIN and phase noise each come as a number or a spectrum. A number is a flat RIN in dB/Hz, or a linewidth in Hz. A
spectrum is a :class:`~linkelf.core.noise.optical.laser.RinProfile` (RIN in dB/Hz against frequency) or a
:class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile` on the optical carrier, built from a frequency-noise spectrum in
Hz^2/Hz. The named spectra are profile data (``profiles/data/example_laser_noise.json``). Each point is marked ``"I"`` there, an
assumption, with its rule: the entry's stated form evaluated at assumed parameters. They are illustrative, no laser's
measurement and no design's values.

========================== ======================================================================================================
name                       what it is
========================== ======================================================================================================
``"dfb_1310_ro15ghz"``     a DFB laser at 1310 nm with a relaxation-oscillation peak at 15 GHz: RIN -155 dB/Hz at low
                           frequency rising about 15 dB to the peak; frequency noise of a 2 MHz linewidth with alpha = 3, its
                           relaxation peak, and flicker below 1 MHz
========================== ======================================================================================================

A design profile's RIN parameter (``eml_rin_db_per_hz``, ``laser_rin_db_per_hz``) takes a number or the name of a RIN spectrum
here (:func:`rin_setting`). Its linewidth parameter (``eml_linewidth_hz``, ``laser_linewidth_hz``) takes a number or the name of a
frequency-noise spectrum here (:func:`phase_noise_setting`). A number stays a number, so a design given numbers runs as before.

Examples
--------
>>> r = rin_profile("dfb_1310_ro15ghz")
>>> round(float(r.rin_db(15e9)), 2), round(r.integrated_db(0.0, 50e9), 1)        # the peak; the integrated RIN to 50 GHz
(-140.15, -39.2)
>>> p = laser_phase_noise("dfb_1310_ro15ghz")
>>> round(p.carrier_hz / 1e12, 2), p.beyond
(228.85, 'white_fm')
>>> round(float(p.frequency_noise(1e8)) * 3.141592653589793 / 1e6, 2)     # pi S_nu: the 2 MHz linewidth
2.02
"""

from __future__ import annotations

import copy
import json
import math
from functools import lru_cache
from importlib import resources

from linkelf.core.noise.optical.laser import RinProfile
from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S

__all__ = ["LASER_NOISE_FILE", "laser_noise", "rin_profile", "laser_phase_noise", "laser_noise_source", "names_laser_noise",
           "rin_setting", "phase_noise_setting"]

#: the data file under ``linkelf/profiles/data``
LASER_NOISE_FILE = "example_laser_noise.json"


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", LASER_NOISE_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def laser_noise() -> dict:
    """The file's entries as they stand: every point with its mark and its rule, the form and its parameters.

    Returns
    -------
    dict
        ``"status"`` (``"illustrative"``), ``"sources"`` (key to citation) and ``"lasers"`` (name to entry); a copy, safe to
        change.

    Examples
    --------
    >>> d = laser_noise()
    >>> d["status"], sorted(d["lasers"])
    ('illustrative', ['dfb_1310_ro15ghz'])
    >>> sorted({p[2] for p in d["lasers"]["dfb_1310_ro15ghz"]["rin"]})
    ['I']
    """
    return copy.deepcopy(_data())


def _entry(name: str) -> dict:
    lasers = _data()["lasers"]
    if name not in lasers:
        raise ValueError(f"{name!r} is not one of the named laser noises: {sorted(lasers)}")
    return lasers[name]


def laser_noise_source(name: str) -> str:
    """The citation behind a source key of the file (``"rp_rin"``, ``"henry1982"``, ``"henry1983"``, ``"agrawal"``).

    Raises
    ------
    ValueError
        A key the file does not hold.

    Examples
    --------
    >>> laser_noise_source("henry1982")[:10]
    'C. H. Henr'
    """
    sources = _data()["sources"]
    if name not in sources:
        raise ValueError(f"{name!r} is not a source key: {sorted(sources)}")
    return sources[name]


def rin_profile(name: str = "dfb_1310_ro15ghz") -> RinProfile:
    """A named laser's RIN spectrum.

    Parameters
    ----------
    name : str, default "dfb_1310_ro15ghz"

    Returns
    -------
    RinProfile

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> r = rin_profile()
    >>> r.covers_hz
    (1000000.0, 10000000000000.0)
    """
    e = _entry(name)
    return RinProfile.from_points([(p[0], p[1]) for p in e["rin"]],
                                  source=f"{name} (illustrative): {laser_noise_source(e['form']['source'])}")


def laser_phase_noise(name: str = "dfb_1310_ro15ghz", carrier_hz: float | None = None) -> PhaseNoiseProfile:
    """A named laser's phase noise, a profile on the optical carrier built from its frequency-noise spectrum
    (:meth:`PhaseNoiseProfile.from_frequency_noise <linkelf.core.noise.phase_noise.PhaseNoiseProfile.from_frequency_noise>`),
    extended beyond its points as white frequency noise.

    Parameters
    ----------
    name : str, default "dfb_1310_ro15ghz"
    carrier_hz : float, optional
        The optical carrier c / lambda. Default: the entry's wavelength's.

    Returns
    -------
    PhaseNoiseProfile

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> p = laser_phase_noise()
    >>> round(float(p.l_dbc_hz(1e9)), 2)              # L = S_nu / (2 f^2) at 1 GHz
    -124.94
    """
    e = _entry(name)
    if carrier_hz is None:
        carrier_hz = SPEED_OF_LIGHT_M_S / (float(e["wavelength_nm"][0]) * 1e-9)
    return PhaseNoiseProfile.from_frequency_noise([(p[0], p[1]) for p in e["frequency_noise"]], float(carrier_hz),
                                                  source=f"{name} (illustrative): {laser_noise_source(e['form']['source'])}")


def names_laser_noise(value) -> bool:
    """Whether a profile's value gives laser noise as a spectrum rather than a number: the name of an entry in the file, a
    :class:`RinProfile` or a :class:`~linkelf.core.noise.phase_noise.PhaseNoiseProfile`. A design's builder reads every other
    value as it did, so a number gives the result it gave.

    Examples
    --------
    >>> names_laser_noise("dfb_1310_ro15ghz"), names_laser_noise(-145.0), names_laser_noise("-145")
    (True, False, False)
    """
    if isinstance(value, (RinProfile, PhaseNoiseProfile)):
        return True
    return isinstance(value, str) and value in _data()["lasers"]


def _number(value):
    """A number from a profile's value (a number, or text that is one), else None."""
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    if isinstance(value, str):
        try:
            return float(value)
        except ValueError:
            return None
    return None


def rin_setting(value, *, parameter: str = "the RIN"):
    """A design profile's RIN parameter as the laser takes it: a number in dB/Hz, a :class:`RinProfile`, or None.

    Parameters
    ----------
    value : float, str, RinProfile or None
        A number (or text that is one), the name of a RIN spectrum in the file (:func:`rin_profile`), a RIN profile, or None
        (no RIN).
    parameter : str, keyword only
        The parameter's name, for the message.

    Returns
    -------
    float, RinProfile or None

    Raises
    ------
    ValueError
        Anything else: text that is neither a number nor a name in the file, or another type.

    Examples
    --------
    >>> rin_setting(-145.0), rin_setting("-150"), rin_setting(None)
    (-145.0, -150.0, None)
    >>> rin_setting("dfb_1310_ro15ghz").covers_hz[0]
    1000000.0
    """
    if value is None or isinstance(value, RinProfile):
        return value
    number = _number(value)
    if number is not None:
        if not math.isfinite(number):
            raise ValueError(f"{parameter}: a RIN in dB/Hz is finite, not {value!r}")
        return number
    if isinstance(value, str):
        if value in _data()["lasers"]:
            return rin_profile(value)
        raise ValueError(f"{parameter}: {value!r} is neither a number in dB/Hz nor a named RIN spectrum "
                         f"({sorted(_data()['lasers'])})")
    raise ValueError(f"{parameter}: a RIN is a number in dB/Hz or the name of a RIN spectrum, not {type(value).__name__}")


def phase_noise_setting(value, wavelength_nm: float, *, parameter: str = "the linewidth") -> dict:
    """A design profile's linewidth parameter as the laser takes it: ``{"linewidth_hz": ..., "phase_noise": ...}``, one of them
    set.

    Parameters
    ----------
    value : float, str, PhaseNoiseProfile or None
        A linewidth in Hz (a number, or text that is one), the name of a frequency-noise spectrum in the file
        (:func:`laser_phase_noise`, on the carrier of ``wavelength_nm``), a phase-noise profile, or None (no phase noise).
    wavelength_nm : float
        The laser's wavelength, whose carrier c / lambda a named spectrum's profile takes.
    parameter : str, keyword only
        The parameter's name, for the message.

    Returns
    -------
    dict
        ``linewidth_hz`` (a float, 0 where a profile is given) and ``phase_noise`` (a profile, or None).

    Raises
    ------
    ValueError
        Anything else, or a negative linewidth.

    Examples
    --------
    >>> phase_noise_setting(2e6, 1310.0)
    {'linewidth_hz': 2000000.0, 'phase_noise': None}
    >>> s = phase_noise_setting("dfb_1310_ro15ghz", 1310.0)
    >>> s["linewidth_hz"], s["phase_noise"].beyond
    (0.0, 'white_fm')
    """
    if value is None:
        return {"linewidth_hz": 0.0, "phase_noise": None}
    if isinstance(value, PhaseNoiseProfile):
        return {"linewidth_hz": 0.0, "phase_noise": value}
    number = _number(value)
    if number is not None:
        if not (math.isfinite(number) and number >= 0):
            raise ValueError(f"{parameter}: a linewidth in Hz is 0 or more and finite, not {value!r}")
        return {"linewidth_hz": number, "phase_noise": None}
    if isinstance(value, str):
        if value in _data()["lasers"]:
            carrier = SPEED_OF_LIGHT_M_S / (float(wavelength_nm) * 1e-9)
            return {"linewidth_hz": 0.0, "phase_noise": laser_phase_noise(value, carrier)}
        raise ValueError(f"{parameter}: {value!r} is neither a linewidth in Hz nor a named frequency-noise spectrum "
                         f"({sorted(_data()['lasers'])})")
    raise ValueError(f"{parameter}: a linewidth is a number in Hz or the name of a frequency-noise spectrum, not "
                     f"{type(value).__name__}")

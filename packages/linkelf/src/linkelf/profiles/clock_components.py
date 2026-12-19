"""Illustrative clock components: a reference oscillator, an LC VCO, clock-buffer stages, a supply and two regulators.

The values are profile data (``profiles/data/example_clock_components.json``), each marked as read from its published source
(``"R"``, scaled where the entry says) or as an interpolation, extrapolation, derivation or assumption (``"I"``, with its rule).
They are illustrative: they show the PLL and clock-path models (:mod:`linkelf.core.noise.pll`,
:mod:`linkelf.core.noise.clock_distribution`, :mod:`linkelf.core.noise.supply`) on plausible numbers and are no design's values.

================================== ================================================================================================
name                               what it is, and its source
================================== ================================================================================================
``"xo_156p25mhz"``                 a 156.25 MHz crystal oscillator, L(f) from 100 Hz to 20 MHz (a vendor datasheet's typical table)
``"lc_vco_26p5625ghz"``            a free-running LC VCO measured at 27.3 GHz (Hu, Siriburanon and Staszewski,
                                   ESSCIRC 2017), scaled to 26.5625 GHz, the half-rate clock of 53.125 GBd; its supply pushing
``"cml"``, ``"cmos"``              a clock-buffer stage of each logic style (swing, edge, noise, delay per supply volt)
``"buck_2p2mhz"``                  a low-ripple buck's output: white noise in its stated band, -40 dB/decade above; one ripple tone
``"board_ldo"``, ``"on_chip_ldo"`` a board linear regulator's PSRR (datasheet) and a fully integrated one's (measured)
================================== ================================================================================================

**A stand-in PLL's output**: :func:`example_lcpll_phase_noise`, the phase noise of an LC PLL at 26.5625 GHz (the
half-rate clock of 53.125 GBd), the reference clock of a phase-interpolator clock recovery, with its reference spur. Its data are two
files under ``profiles/data`` (:data:`EXAMPLE_LCPLL_FILE`, :data:`EXAMPLE_LCPLL_SPURS_FILE`): each point read from a published
56 GHz PLL (Zhao, Memioglu, Kong and Razavi, IEEE JSSC 58(1), 2023) scaled by 20 log10 of the carriers' ratio, or marked as an
interpolation or an assumption on its own line. Illustrative: a stand-in built from published examples, not a measured part.

:func:`clock_components` returns the file's entries with their marks and sources; the other functions build the package's
objects from them. A loop composed from them (:class:`~linkelf.core.noise.pll.ChargePumpLoop`) adds its filter resistor's thermal
noise 4 k T R by default (``temperature_k`` 300 K), which past the loop's bandwidth can lie above the VCO's own; the example below and
the record's composition give ``temperature_k=0.0`` to see the components' profiles alone. Every value is in SI units (Hz, s, V, V^2/Hz) or dBc/Hz and dB.

Examples
--------
>>> from linkelf.core.noise.pll import ChargePumpLoop, pll_noise
>>> ref, vco = reference_oscillator(), oscillator()
>>> loop = ChargePumpLoop.from_natural_frequency(156.25e6, 170, 1e-3, 2e9, 1.6e6, 1.0, temperature_k=0.0)
>>> pll = pll_noise(loop, ref, vco)
>>> round(pll.bandwidth_hz / 1e6, 2)
3.97
>>> sorted(pll.breakdown(1e4, 1e8).share)
['oscillator', 'reference']
"""

from __future__ import annotations

import copy
import json
from functools import lru_cache
from importlib import resources

from linkelf.core.noise.clock_distribution import ClockStage
from linkelf.core.noise.phase_noise import PhaseNoiseProfile
from linkelf.core.noise.pll import VcoPushing
from linkelf.core.noise.supply import Rail, Regulator, SupplyNoise

__all__ = ["CLOCK_COMPONENTS_FILE", "clock_components", "reference_oscillator", "oscillator", "oscillator_pushing", "clock_stage",
           "supply_noise", "regulator", "component_source", "EXAMPLE_LCPLL_FILE", "EXAMPLE_LCPLL_SPURS_FILE",
           "EXAMPLE_LCPLL_CARRIER_HZ", "example_lcpll_phase_noise"]

#: the data file under ``linkelf/profiles/data``
CLOCK_COMPONENTS_FILE = "example_clock_components.json"
#: the stand-in LC PLL's phase noise under ``linkelf/profiles/data``: offset in Hz and L(f) in dBc/Hz, each point marked
EXAMPLE_LCPLL_FILE = "example_lcpll_26p5625ghz.csv"
#: its spurs: offset in Hz and one sideband's level in dBc
EXAMPLE_LCPLL_SPURS_FILE = "example_lcpll_26p5625ghz_spurs.csv"
#: its carrier, Hz: the half-rate clock of a 53.125 GBd link (the files do not carry it)
EXAMPLE_LCPLL_CARRIER_HZ = 26.5625e9


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", CLOCK_COMPONENTS_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def clock_components() -> dict:
    """The file's entries as they stand: every value with its mark (``"R"`` or ``"I"``), its rule and its source key.

    Returns
    -------
    dict
        Sections ``"sources"`` (key to citation), ``"reference_oscillators"``, ``"oscillators"``, ``"clock_stages"``,
        ``"supplies"`` and ``"regulators"``, and ``"status"`` (``"illustrative"``); a copy, safe to change.

    Examples
    --------
    >>> d = clock_components()
    >>> d["status"], sorted(d["clock_stages"])
    ('illustrative', ['cml', 'cmos'])
    >>> [p[2] for p in d["oscillators"]["lc_vco_26p5625ghz"]["points"]]
    ['I', 'R', 'R', 'R', 'I', 'I']
    """
    return copy.deepcopy(_data())


def _entry(section: str, name: str) -> dict:
    entries = _data()[section]
    if name not in entries:
        raise ValueError(f"{name!r} is not one of the {section.replace('_', ' ')}: {sorted(entries)}")
    return entries[name]


def component_source(name: str) -> str:
    """The citation behind a source key of the file (``"ax7"``, ``"hu2017"``, ...).

    Examples
    --------
    >>> component_source("hu2017")[:8]
    'Y. Hu, T'
    """
    sources = _data()["sources"]
    if name not in sources:
        raise ValueError(f"{name!r} is not a source key: {sorted(sources)}")
    return sources[name]


def _profile(section: str, name: str) -> PhaseNoiseProfile:
    e = _entry(section, name)
    return PhaseNoiseProfile.from_points([(p[0], p[1]) for p in e["points"]], e["carrier_hz"], point=e["point"],
                                         source=f"{name} (illustrative): {component_source(e['source'])}")


def reference_oscillator(name: str = "xo_156p25mhz") -> PhaseNoiseProfile:
    """A reference oscillator's phase noise, ``point="reference"`` at its own carrier.

    Parameters
    ----------
    name : str, default "xo_156p25mhz"

    Returns
    -------
    PhaseNoiseProfile

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> xo = reference_oscillator()
    >>> xo.carrier_hz, xo.point
    (156250000.0, 'reference')
    >>> round(xo.rms(12e3, 20e6, "s") * 1e15)     # fs; the datasheet's table states 123 fs over this band
    124
    """
    return _profile("reference_oscillators", name)


def oscillator(name: str = "lc_vco_26p5625ghz") -> PhaseNoiseProfile:
    """A free-running oscillator's phase noise, ``point="oscillator"`` at its carrier.

    Parameters
    ----------
    name : str, default "lc_vco_26p5625ghz"

    Returns
    -------
    PhaseNoiseProfile

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> vco = oscillator()
    >>> vco.carrier_hz / 1e9, float(vco.l_dbc_hz(1e6))
    (26.5625, -106.24)
    """
    return _profile("oscillators", name)


def oscillator_pushing(rail, name: str = "lc_vco_26p5625ghz") -> VcoPushing:
    """The oscillator's supply pushing on a rail.

    Parameters
    ----------
    rail : Rail or SupplyNoise
        The oscillator's supply.
    name : str, default "lc_vco_26p5625ghz"

    Returns
    -------
    VcoPushing

    Examples
    --------
    >>> oscillator_pushing(supply_noise()).k_vdd_hz_per_v
    30000000.0
    """
    return VcoPushing(rail, float(_entry("oscillators", name)["pushing_hz_per_v"][0]))


def clock_stage(logic: str = "cml", *, rail: Rail | SupplyNoise | None = None, name: str | None = None) -> ClockStage:
    """A clock-buffer stage of a logic style, with its values from the file.

    Parameters
    ----------
    logic : {"cml", "cmos"}, default "cml"
    rail : Rail or SupplyNoise, optional
        The stage's supply; with none, its delay per supply volt pushes nothing.
    name : str, optional
        Default: the logic style.

    Returns
    -------
    ClockStage

    Raises
    ------
    ValueError
        A logic style the file does not hold.

    Examples
    --------
    >>> st = clock_stage("cmos")
    >>> st.swing_v, st.delay_per_v_s
    (0.75, -2.667e-11)
    >>> st.edge_shape, [round(s / 1e9, 1) for s in st.slopes()]    # a sine's slope, pi f swing, in V/ns
    ('sine', [62.6, 62.6])
    """
    e = _entry("clock_stages", logic)
    kw = {k: float(e[k][0]) for k in ("swing_v", "rise_s", "delay_per_v_s", "rise_fall_mismatch_s")}
    if "noise_v" in e:
        kw["noise_v"] = float(e["noise_v"][0])
    if "floor_dbc_hz" in e:
        kw["floor_dbc_hz"] = float(e["floor_dbc_hz"][0])
    if "edge_shape" in e:
        kw["edge_shape"] = str(e["edge_shape"][0])
    return ClockStage(rail=rail, name=name or logic, **kw)


def supply_noise(name: str = "buck_2p2mhz") -> SupplyNoise:
    """A supply's noise from the file: its spectrum and its tones.

    Each call returns a new object, so each is an independent supply: give the one object to every part that shares it.

    Examples
    --------
    >>> s = supply_noise()
    >>> s.tones
    ((0.000396, 2200000.0, 0.0),)
    >>> round(s.rms(1e2, 1e5) * 1e6, 1)                     # uV RMS over 100 Hz to 100 kHz
    16.9
    """
    e = _entry("supplies", name)
    pts = e.get("psd_v2_hz", [])
    return SupplyNoise([p[0] for p in pts], [p[1] for p in pts], tones=[tuple(t[:3]) for t in e.get("tones", [])], name=name,
                       source=f"{name} (illustrative): {component_source(e['source'])}")


def regulator(name: str = "on_chip_ldo") -> Regulator:
    """A regulator's PSRR from the file.

    Examples
    --------
    >>> round(float(regulator("on_chip_ldo").psrr_at(2.2e6)), 2)
    61.04
    """
    e = _entry("regulators", name)
    return Regulator([(p[0], p[1]) for p in e["psrr_db"]], name=name,
                     source=f"{name} (illustrative): {component_source(e['source'])}")


def example_lcpll_phase_noise(*, spurs: bool = True) -> PhaseNoiseProfile:
    """The stand-in LC PLL's output phase noise: a named input profile, read from the profiles' data.

    :data:`EXAMPLE_LCPLL_FILE` (L(f) from 1 kHz to 1 GHz, held flat above, :meth:`PhaseNoiseProfile.from_file`'s ``"flat"`` rule) at
    its carrier :data:`EXAMPLE_LCPLL_CARRIER_HZ`, with the spurs of :data:`EXAMPLE_LCPLL_SPURS_FILE` (a reference spur of -65 dBc at
    156.25 MHz, an assumption within published SerDes PLLs' range) unless ``spurs=False``. The in-band plateau near -105 dBc/Hz and
    the corner near 6 MHz are read from a published 56 GHz PLL scaled to this carrier; the points between and the VCO's 1/f^2 line
    with a -154 dBc/Hz floor above 40 MHz are marked in the file as interpolations. Illustrative: not a measured part.

    Parameters
    ----------
    spurs : bool, default True
        Take the spurs file's tones.

    Returns
    -------
    PhaseNoiseProfile
        ``point="output"``: the clock as the clock recovery's interpolator takes it.

    Examples
    --------
    >>> pn = example_lcpll_phase_noise()
    >>> pn.carrier_hz, pn.levels_dbc_hz[:2], pn.spurs
    (26562500000.0, (-86.0, -96.0), ((156250000.0, -65.0),))
    """
    with resources.as_file(resources.files("linkelf.profiles").joinpath("data", EXAMPLE_LCPLL_FILE)) as path:
        tones = _spur_rows() if spurs else ()
        return PhaseNoiseProfile.from_file(path, carrier_hz=EXAMPLE_LCPLL_CARRIER_HZ, spurs=tones,
                                           source=f"{EXAMPLE_LCPLL_FILE} (illustrative, a stand-in LC PLL)")


def _spur_rows() -> tuple:
    """The spurs file's rows, (offset_hz, dBc), comments and its header skipped."""
    text = resources.files("linkelf.profiles").joinpath("data", EXAMPLE_LCPLL_SPURS_FILE).read_text(encoding="utf-8")
    rows = []
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or not (line[0].isdigit() or line[0] in "+-."):
            continue
        f, level = (float(x) for x in line.split(",")[:2])
        rows.append((f, level))
    return tuple(rows)

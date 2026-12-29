"""Published VCSELs, as the values a laser's law is built from, each with where it comes from.

``data/vcsel_devices.json`` holds them, read by :func:`vcsel_law` into one of the two laws of
:mod:`linkelf.core.signal.optical.vcsel` and by :func:`vcsel_use` into the bias and the chirp factor a
:class:`~linkelf.blocks.optical.Vcsel` takes beside it:

=============================== ====================================================================================================================
``micro_1060nm_3um``            a 1060 nm backside-emitting micro-VCSEL with a 3 um aperture, for a multicore fiber (W. Zhang, M. Hu, 2026): its
                                threshold, slope, V-I curve and response are read or fitted; its noise, chirp, capacitance and heat are assumed
``micro_1060nm_3um_electrical`` the same laser with its published response's dB read as electrical, 20 log, not optical, 10 log: the paper does not
                                say which, the optical reading fits better, and a link is best shown with both
``sm_1060nm_4um``               a 1060 nm single-mode VCSEL with a 4 um aperture (E. Simpanen et al., 2019): nearly every figure printed
``mm_850nm_7um``                an 850 nm multimode datacom VCSEL with a 7 um aperture (A. Grabowski et al., 2021): the whole quantum-well circuit,
                                two of its printed values corrected
=============================== ====================================================================================================================

Beside them, what joins a driver to such a laser (:func:`laser_package`): ``flip_chip_bump`` and ``wirebond``.

Every value has a mark: ``given`` (printed), ``read`` (off a figure), ``derived``, ``fitted``, ``assumed`` (no paper gives it) or
``corrected`` (printed otherwise, the paper's value kept beside it as ``printed``, with the reason). :func:`vcsel_marks` lists them.

Examples
--------
>>> law = vcsel_law("sm_1060nm_4um")
>>> s = law.steady(4e-3)
>>> round(s.power_w * 1e3, 2), round(s.voltage_v, 2)                    # published at 4 mA: 1.7 mW, 2.8 V
(1.72, 2.8)
>>> vcsel_marks("micro_1060nm_3um")["assumed"][:3]
['bias_a', 'capacitance_f', 'chirp_alpha']
"""

from __future__ import annotations

import copy
import json
from functools import lru_cache
from importlib import resources

from linkelf.core.signal.analog.laser_driver_contract import LaserPackage
from linkelf.core.signal.optical.vcsel import QuantumWellLaw, RateEquationLaw, VcselLaw

__all__ = ["VCSEL_FILE", "VCSEL_ORIGINS", "vcsel_devices", "vcsel_source", "vcsel_marks", "vcsel_law", "vcsel_use", "laser_packages", "laser_package"]

#: the data file under ``linkelf/profiles/data``
VCSEL_FILE = "vcsel_devices.json"
#: where a value can come from
VCSEL_ORIGINS = ("given", "read", "derived", "fitted", "assumed", "corrected")


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", VCSEL_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def vcsel_devices() -> dict:
    """The file's devices as they stand: name to ``about``, ``law`` (``"figures"`` or ``"quantum_well"``), ``values`` and ``use``; a copy.

    Examples
    --------
    >>> sorted(vcsel_devices())
    ['micro_1060nm_3um', 'micro_1060nm_3um_electrical', 'mm_850nm_7um', 'sm_1060nm_4um']
    """
    return copy.deepcopy(_data()["devices"])


def _entry(name: str) -> dict:
    devices = _data()["devices"]
    if name not in devices:
        raise ValueError(f"{name!r} is not one of the published VCSELs: {sorted(devices)}")
    return devices[name]


def vcsel_source(key: str) -> str:
    """The citation behind a source key (``"grabowski2021"``, ``"grabowski2022"``, ``"simpanen2019"``, ``"zhang2026"``, ``"this file"``); a value's source may add a place in the paper.

    Raises
    ------
    ValueError
        A key the file does not hold.

    Examples
    --------
    >>> vcsel_source("zhang2026")[:16]
    'W. Zhang, M. Hu,'
    """
    sources = _data()["sources"]
    if key not in sources:
        raise ValueError(f"{key!r} is not a source key: {sorted(sources)}")
    return sources[key]


def vcsel_marks(name: str) -> dict:
    """The device's fields by where their values come from, one of :data:`VCSEL_ORIGINS` each, sorted.

    Raises
    ------
    ValueError
        A name the file does not hold.
    """
    e = _entry(name)
    out: dict[str, list] = {m: [] for m in VCSEL_ORIGINS}
    for key, value in {**e["values"], **e["use"]}.items():
        out[value["mark"]].append(key)
    return {m: sorted(v) for m, v in out.items() if v}


def vcsel_law(name: str = "micro_1060nm_3um", *, printed: bool = False, **changes) -> VcselLaw:
    """A published device's law.

    Parameters
    ----------
    name : str, default "micro_1060nm_3um"
    printed : bool, default False
        Take a corrected value as the paper prints it, to see what the correction does.
    **changes
        Values to use instead, by their names: :meth:`RateEquationLaw.from_figures
        <linkelf.core.signal.optical.vcsel.RateEquationLaw.from_figures>`'s arguments, or
        :class:`~linkelf.core.signal.optical.vcsel.QuantumWellLaw`'s fields.

    Returns
    -------
    VcselLaw

    Raises
    ------
    ValueError
        A name the file does not hold; figures that no such law can give.

    Examples
    --------
    >>> round(vcsel_law("micro_1060nm_3um").steady(5e-3).power_w * 1e3, 2)
    2.88
    >>> round(vcsel_law("mm_850nm_7um").steady(5e-3).power_w * 1e3, 2)
    3.44
    """
    e = _entry(name)
    values = {k: (v["printed"] if printed and "printed" in v else v["value"]) for k, v in e["values"].items()}
    if e["law"] == "quantum_well":
        values = {k: tuple(v) if isinstance(v, list) else v for k, v in values.items()}
        return QuantumWellLaw(**{**values, **changes})
    if "parasitic_pole_hz" in changes:
        values.pop("capacitance_f", None)
    if "capacitance_f" in changes:
        values.pop("parasitic_pole_hz", None)
    return RateEquationLaw.from_figures(**{**values, **changes})


def vcsel_use(name: str = "micro_1060nm_3um") -> dict:
    """What a block takes beside the law: ``bias_a`` and ``chirp_alpha``.

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> vcsel_use("sm_1060nm_4um")
    {'bias_a': 0.004, 'chirp_alpha': 2.1}
    """
    return {k: v["value"] for k, v in _entry(name)["use"].items()}


def laser_packages() -> dict:
    """The file's packages as they stand: name to ``about`` and ``values``, each with its mark; a copy.

    Examples
    --------
    >>> sorted(laser_packages())
    ['flip_chip_bump', 'wirebond']
    """
    return copy.deepcopy(_data()["packages"])


def laser_package(name: str = "flip_chip_bump", **changes) -> LaserPackage:
    """What joins a driver to a laser, as a :class:`~linkelf.blocks.optical.Vcsel` (``package``) and a driver's loading take it.

    Parameters
    ----------
    name : {"flip_chip_bump", "wirebond"}
    **changes
        Values to use instead: ``r_ohm``, ``l_h``, ``c_laser_f``, ``c_driver_f``.

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> bump, wire = laser_package(), laser_package("wirebond")
    >>> [round(x.l_h * 1e12) for x in (bump, wire)], round(bump.c_laser_f * 1e15)
    ([10, 400], 12)
    """
    packages = _data()["packages"]
    if name not in packages:
        raise ValueError(f"{name!r} is not one of the laser packages: {sorted(packages)}")
    return LaserPackage(**{**{k: v["value"] for k, v in packages[name]["values"].items()}, "name": name, **changes})

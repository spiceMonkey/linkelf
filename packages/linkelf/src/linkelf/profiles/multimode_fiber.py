"""Graded-index multimode fibers by what they are made for, as the values
:class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber` is built from, each with where it comes from.

``data/multimode_fibers.json`` holds them, read by :func:`multimode_fiber` and :func:`multimode_fiber_loss_db_per_km`:

==================== ================================================================================================================
``om4``              sold for 850 nm, a worst case: 4,700 MHz km at 850 nm and 1,460 at 953 nm, the grade's guidance
``om5``              the wideband grade, a worst case: 4,700 MHz km at 850 nm and 2,470 at 953 nm
``made_for_1060nm``  made for 1060 nm, 4,000 MHz km there, its paper's lower bound (T. Kise et al., 2015)
==================== ================================================================================================================

Where two bandwidths are given, both the profile's errors are **fitted** to them, the wavelength it is best at and its delay scatter; where one
is, the scatter alone, the exponent the best at the wavelength the fiber is made for. The bandwidth at any other wavelength is the model's,
averaged over fibers with that scatter. Every value has a mark: ``given`` (printed), ``read`` (off a figure) or ``assumed``.

Examples
--------
>>> f = multimode_fiber("om4")
>>> [round(f.modal_bandwidth_hz_m(nm * 1e-9) / 1e9, -1) for nm in (850, 1060)]                # MHz km: sold for 850, used at 1060
[4700.0, 930.0]
>>> multimode_fiber_loss_db_per_km("made_for_1060nm", 1060)
1.0
"""

from __future__ import annotations

import copy
import json
from functools import lru_cache
from importlib import resources

from linkelf.core.signal.optical.multimode import GradedIndexFiber

__all__ = ["MULTIMODE_FIBER_FILE", "MULTIMODE_FIBER_ORIGINS", "multimode_fibers", "multimode_fiber_source", "multimode_fiber",
           "multimode_fiber_loss_db_per_km"]

#: the data file under ``linkelf/profiles/data``
MULTIMODE_FIBER_FILE = "multimode_fibers.json"
#: where a value can come from
MULTIMODE_FIBER_ORIGINS = ("given", "read", "assumed")


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", MULTIMODE_FIBER_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def multimode_fibers() -> dict:
    """The file's fibers as they stand: name to ``about``, ``values`` and ``attenuation_db_per_km``; a copy.

    Examples
    --------
    >>> sorted(multimode_fibers())
    ['made_for_1060nm', 'om4', 'om5']
    """
    return copy.deepcopy(_data()["fibers"])


def _entry(name: str) -> dict:
    fibers = _data()["fibers"]
    if name not in fibers:
        raise ValueError(f"{name!r} is not one of the multimode fibers: {sorted(fibers)}")
    return fibers[name]


def multimode_fiber_source(key: str) -> str:
    """The citation behind a value's source key.

    Raises
    ------
    ValueError
        A key the file does not hold.

    Examples
    --------
    >>> multimode_fiber_source("li2026")[:9]
    'M.-J. Li,'
    """
    sources = _data()["sources"]
    if key not in sources:
        raise ValueError(f"{key!r} is not a source key: {sorted(sources)}")
    return sources[key]


@lru_cache(maxsize=32)
def _built(name: str, changes: tuple) -> GradedIndexFiber:
    v = {k: x["value"] for k, x in _entry(name)["values"].items()} | dict(changes)
    made, bandwidth = v.pop("design_wavelength_m"), v.pop("bandwidth_hz_m")
    second, at = v.pop("second_bandwidth_hz_m", None), v.pop("second_wavelength_m", None)
    fiber = GradedIndexFiber.for_wavelength(made, **v)
    if bandwidth is None:
        return fiber
    return fiber.with_bandwidth(bandwidth, made) if second is None else fiber.with_bandwidths(bandwidth, made, second, at)


def multimode_fiber(name: str = "made_for_1060nm", **changes) -> GradedIndexFiber:
    """A fiber of the file, its profile's errors fitted to its bandwidths. ``changes``: its values to use instead, ``design_wavelength_m``,
    ``bandwidth_hz_m`` (None: a perfect profile), ``second_wavelength_m`` and ``second_bandwidth_hz_m`` (None: the scatter alone is fitted) and :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber`'s own fields but the
    exponent and the scatter.

    Raises
    ------
    ValueError
        A name the file does not hold, or a bandwidth the profile cannot give.
    """
    return _built(name, tuple(sorted(changes.items())))


def multimode_fiber_loss_db_per_km(name: str, wavelength_nm: float) -> float:
    """The fiber's attenuation at one of the wavelengths the file gives it at, dB/km.

    Raises
    ------
    ValueError
        A wavelength the file gives none at.
    """
    table = _entry(name)["attenuation_db_per_km"]
    key = f"{float(wavelength_nm):g}"
    if key not in table:
        raise ValueError(f"the file gives {name!r} no attenuation at {wavelength_nm!r} nm; it has {sorted(table)}")
    return float(table[key]["value"])

"""Published surface-illuminated photodiodes, as the values :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin` is built
from, each with where it comes from.

``data/pin_photodiodes.json`` holds them, read by :func:`pin_photodiode`:

======================== ============================================================================================================
``ingaas_1060nm_30ghz``  a 1060 nm InGaAs photodiode lit through its substrate, 52 fF and 30 GHz (H. Hu et al., 2027): its thickness and
                         diameter are derived from those two figures
``gaas_850nm_40um``      an 850 nm GaAs photodiode with its layers printed (M. Gokkavas et al., 2001)
``gaas_850nm_20um``      an 850 nm GaAs photodiode of 26 GHz with its absorber printed (Y.-T. Peng et al., 2018)
``ingaas_1550nm_30um``   a planar InGaAs photodiode with a 1.85 um absorber (W.-J. Ho et al., 1995)
======================== ============================================================================================================

Beside them, silicon's lateral diodes for blue light, as :class:`~linkelf.core.signal.optical.lateral_photodiode.LateralPin` is built from, read by :func:`lateral_photodiode`:

======================== ============================================================================================================
``silicon_430nm_15um``   15 um across in a standard process's substrate, its amplifier beside it (B. Pezeshki, 2022)
``silicon_420nm_30um``   a 30 um square in 130 nm of silicon over a buried oxide (B. Pezeshki et al., 2021)
======================== ============================================================================================================

Every value has a mark: ``given`` (printed), ``read`` (off a figure), ``derived`` or ``assumed`` (no source gives it).
:func:`pin_photodiode_marks` lists them. How far the model is from each published device is on the manual's page
:doc:`/blocks/photodetector`.

Examples
--------
>>> d = pin_photodiode()
>>> round(d.c_junction_f * 1e15, 1), round(d.bandwidth_hz(load_ohm=50) / 1e9, 1), round(d.responsivity_a_per_w, 2)
(52.0, 30.0, 0.57)
>>> pin_photodiode_marks("ingaas_1060nm_30ghz")["assumed"]
['light_side', 'r_s_ohm', 'surface_reflectance']
"""

from __future__ import annotations

import copy
import json
from functools import lru_cache
from importlib import resources

from linkelf.core.signal.optical.lateral_photodiode import LateralPin
from linkelf.core.signal.optical.pin_photodiode import SurfacePin

__all__ = ["PIN_PHOTODIODE_FILE", "PIN_PHOTODIODE_ORIGINS", "pin_photodiodes", "pin_photodiode_source", "pin_photodiode_marks",
           "pin_photodiode", "lateral_photodiodes", "lateral_photodiode"]

#: the data file under ``linkelf/profiles/data``
PIN_PHOTODIODE_FILE = "pin_photodiodes.json"
#: where a value can come from
PIN_PHOTODIODE_ORIGINS = ("given", "read", "derived", "assumed")


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", PIN_PHOTODIODE_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def pin_photodiodes() -> dict:
    """The file's devices as they stand: name to ``about`` and ``values``; a copy.

    Examples
    --------
    >>> sorted(pin_photodiodes())
    ['gaas_850nm_20um', 'gaas_850nm_40um', 'ingaas_1060nm_30ghz', 'ingaas_1550nm_30um']
    """
    return copy.deepcopy(_data()["devices"])


def _entry(name: str) -> dict:
    devices = _data()["devices"]
    if name not in devices:
        raise ValueError(f"{name!r} is not one of the published photodiodes: {sorted(devices)}")
    return devices[name]


def pin_photodiode_source(key: str) -> str:
    """The citation behind a value's source key.

    Raises
    ------
    ValueError
        A key the file does not hold.

    Examples
    --------
    >>> pin_photodiode_source("adachi1989")[:9]
    'S. Adachi'
    """
    sources = _data()["sources"]
    if key not in sources:
        raise ValueError(f"{key!r} is not a source key: {sorted(sources)}")
    return sources[key]


def pin_photodiode_marks(name: str) -> dict:
    """The device's fields, a lateral one's too, by where their values come from, one of :data:`PIN_PHOTODIODE_ORIGINS` each, sorted.

    Raises
    ------
    ValueError
        A name the file does not hold.
    """
    out: dict[str, list] = {m: [] for m in PIN_PHOTODIODE_ORIGINS}
    lateral = _data()["lateral_devices"]
    for key, value in (lateral[name] if name in lateral else _entry(name))["values"].items():
        out[value["mark"]].append(key)
    return {m: sorted(v) for m, v in out.items() if v}


def pin_photodiode(name: str = "ingaas_1060nm_30ghz", **changes) -> SurfacePin:
    """A published device as a :class:`~linkelf.core.signal.optical.pin_photodiode.SurfacePin`, ``changes`` its fields to use instead.

    Raises
    ------
    ValueError
        A name the file does not hold, or a value out of its range.

    Examples
    --------
    >>> round(pin_photodiode("gaas_850nm_40um").transit_hz / 1e9, 1)                 # GHz, from its layers
    34.0
    """
    return SurfacePin(**{**{k: v["value"] for k, v in _entry(name)["values"].items()}, **changes})


def lateral_photodiodes() -> dict:
    """The file's lateral silicon devices as they stand: name to ``about`` and ``values``; a copy.

    Examples
    --------
    >>> sorted(lateral_photodiodes())
    ['silicon_420nm_30um', 'silicon_430nm_15um']
    """
    return copy.deepcopy(_data()["lateral_devices"])


def lateral_photodiode(name: str = "silicon_430nm_15um", **changes) -> LateralPin:
    """A published lateral device as a :class:`~linkelf.core.signal.optical.lateral_photodiode.LateralPin`, ``changes`` its fields to use instead.

    Raises
    ------
    ValueError
        A name the file does not hold, or a value out of its range.

    Examples
    --------
    >>> d = lateral_photodiode()
    >>> round(d.c_junction_f * 1e15, 1), round(d.external_efficiency, 2), round(d.transit_hz / 1e9, 1)               # fF; GHz
    (2.5, 0.6, 11.4)
    """
    devices = _data()["lateral_devices"]
    if name not in devices:
        raise ValueError(f"{name!r} is not one of the lateral photodiodes: {sorted(devices)}")
    return LateralPin(**{**{k: v["value"] for k, v in devices[name]["values"].items()}, **changes})

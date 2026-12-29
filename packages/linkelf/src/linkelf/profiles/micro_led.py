"""Published micro-LEDs, as the values :class:`~linkelf.core.signal.optical.micro_led.MicroLedLaw` is built from, each with where it comes from.

``data/micro_leds.json`` holds them, read by :func:`micro_led_law` and by :func:`micro_led_use` into the bias and the swing they are published with:

============================== ==================================================================================================================
``blue_420nm_10um``            a 10 um diode of a wafer made for speed (B. Pezeshki et al., 2021): its recombination, its linear light, series
                               resistance and capacitance fitted to the published bandwidths of its 4 and 8 um neighbours and to its light curve
``blue_420nm_10um_source_out`` the same with the 50 ohm of the measurement read as already taken out: the source does not say, so a link is best
                               shown with both
``blue_430nm_15um``            a 15 um diode at 430 nm (B. Pezeshki, 2022), its layers taken as the first's
``blue_2025_slides``           a 2025-class diode, fitted to one slide's picture of its response
``blue_standard_32um``         a 32 um diode of a standard display wafer, the slow comparison of the first measurement
============================== ==================================================================================================================

Every value has a mark: ``given`` (printed), ``read`` (off a figure), ``derived``, ``fitted`` or ``assumed`` (no source gives it). :func:`micro_led_marks` lists them.

Examples
--------
>>> led, use = micro_led_law(), micro_led_use()
>>> s = led.steady(use["bias_a"])
>>> round(s.voltage_v, 2), round(s.efficiency, 3)                       # published: 3 V, about 5 %
(3.0, 0.05)
>>> micro_led_marks("blue_420nm_10um")["given"]
['diameter_m', 'swing_v', 'wavelength_m', 'width_m']
"""

from __future__ import annotations

import copy
import json
from functools import lru_cache
from importlib import resources

from linkelf.core.signal.optical.micro_led import MicroLedLaw

__all__ = ["MICRO_LED_FILE", "MICRO_LED_ORIGINS", "micro_leds", "micro_led_source", "micro_led_marks", "micro_led_law", "micro_led_use"]

#: the data file under ``linkelf/profiles/data``
MICRO_LED_FILE = "micro_leds.json"
#: where a value can come from
MICRO_LED_ORIGINS = ("given", "read", "derived", "fitted", "assumed")


@lru_cache(maxsize=1)
def _data() -> dict:
    text = resources.files("linkelf.profiles").joinpath("data", MICRO_LED_FILE).read_text(encoding="utf-8")
    return json.loads(text)


def micro_leds() -> dict:
    """The file's devices as they stand: name to ``about``, ``values`` and ``use``; a copy.

    Examples
    --------
    >>> sorted(micro_leds())
    ['blue_2025_slides', 'blue_420nm_10um', 'blue_420nm_10um_source_out', 'blue_430nm_15um', 'blue_standard_32um']
    """
    return copy.deepcopy(_data()["devices"])


def _entry(name: str) -> dict:
    devices = _data()["devices"]
    if name not in devices:
        raise ValueError(f"{name!r} is not one of the published micro-LEDs: {sorted(devices)}")
    return devices[name]


def micro_led_source(key: str) -> str:
    """The citation behind a value's source key; a value's source may add a place in the paper.

    Raises
    ------
    ValueError
        A key the file does not hold.

    Examples
    --------
    >>> micro_led_source("pezeshki2022")[:12]
    'B. Pezeshki,'
    """
    sources = _data()["sources"]
    if key not in sources:
        raise ValueError(f"{key!r} is not a source key: {sorted(sources)}")
    return sources[key]


def micro_led_marks(name: str) -> dict:
    """The device's fields by where their values come from, one of :data:`MICRO_LED_ORIGINS` each, sorted.

    Raises
    ------
    ValueError
        A name the file does not hold.
    """
    e = _entry(name)
    out: dict[str, list] = {m: [] for m in MICRO_LED_ORIGINS}
    for key, value in {**e["values"], **e["use"]}.items():
        out[value["mark"]].append(key)
    return {m: sorted(v) for m, v in out.items() if v}


def micro_led_law(name: str = "blue_420nm_10um", **changes) -> MicroLedLaw:
    """A published device's law. ``changes``: its fields to use instead, such as the ``diameter_m`` another size of the same wafer has.

    Raises
    ------
    ValueError
        A name the file does not hold, or a value out of its range.

    Examples
    --------
    >>> round(micro_led_law(diameter_m=4e-6).series_ohm)
    834
    """
    return MicroLedLaw(**{**{k: v["value"] for k, v in _entry(name)["values"].items()}, **changes})


def micro_led_use(name: str = "blue_420nm_10um") -> dict:
    """What it is published with: ``bias_a`` and ``swing_v``, the drive's peak to peak.

    Raises
    ------
    ValueError
        A name the file does not hold.

    Examples
    --------
    >>> micro_led_use()
    {'bias_a': 0.000433, 'swing_v': 0.8}
    """
    return {k: v["value"] for k, v in _entry(name)["use"].items()}

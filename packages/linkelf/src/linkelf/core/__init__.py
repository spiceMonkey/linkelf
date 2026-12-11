"""Shared functions used by both engines (statistical and time domain) and by blocks.

Contract:

- pure: plain NumPy arrays and scalars in, plain arrays or named results out; no global state,
  no ``param``/``OP``/``chdata`` records;
- unit-bearing argument names in SI (``f_hz``, ``t_s``, ``ui_s``, ``gain_db``);
- batch-first: leading axes broadcast, the last axis is time, frequency or taps;
- indices 0-based, ranges half-open;
- the standard's behaviour by default; a verification switch is a keyword-only parameter, off by
  default, whose docstring gives its id. No global switches: every such choice
  is an argument;
- randomness only through an explicit ``numpy.random.Generator`` argument.
"""

from linkelf.core.types import (
    Chunk,
    Distribution,
    NoiseSource,
    Quantity,
    Response,
    SettingUpdate,
    Spectrum,
    Stimulus,
    TimeBase,
    same_quantity,
)

__all__ = ["Chunk", "Distribution", "NoiseSource", "Quantity", "Response", "SettingUpdate", "Spectrum",
           "Stimulus", "TimeBase", "same_quantity"]

"""A design's CTLE at its circuit level, private: the builders of the package's design profiles
state their CTLE at its system level, the response per setting, and pass it here, which attaches the circuit the profile names.

The profile's rows (:mod:`linkelf.profiles.design`'s notes): ``ctle_topology`` None leaves the block as built, to the bit;
``"source_degenerated"`` derives a :class:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle` from the block's response
and the loading ``ctle_loading_c_f`` (:meth:`Ctle.with_circuit <linkelf.blocks.analog.Ctle.with_circuit>`, the second step of
The flow), its input devices' figures from the device table the design names for its CTLE (:func:`~linkelf.system._designs._devices.ctle_device`; the design's own ``ctle_gamma`` and ``ctle_f_t_hz`` where it names none, the
transit frequency w_T = 2 pi f_T), its bias ``ctle_v_star_v`` (the tail current g_m V*, the design's choice), and sets
the block's two switches from ``ctle_circuit_noise`` and ``ctle_circuit_compression``.
"""

from __future__ import annotations

import dataclasses

from linkelf.blocks.analog import Ctle
from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle
from linkelf.core.signal.analog.ctle_contract import CtleLoading
from linkelf.profiles.design import _CTLE_TOPOLOGIES
from linkelf.system._designs import _devices

__all__: list[str] = []

#: the topology classes by the name a profile gives them
_TOPOLOGY = {"source_degenerated": SourceDegeneratedCtle}


def _row(profile, name: str, default=None):
    """A row of ``profile``, or ``default`` where it has none (an older profile)."""
    return profile.value(name) if name in getattr(profile, "parameters", {}) else default


def at_circuit_level(ctle: Ctle, profile) -> Ctle:
    """``ctle``, a design's CTLE at its system level, with the circuit ``profile``'s rows name; itself where they name none.

    Raises
    ------
    ValueError
        A ``ctle_topology`` that is not one of :data:`~linkelf.profiles.design._CTLE_TOPOLOGIES`, or no ``ctle_loading_c_f``; what
        :meth:`Ctle.with_circuit <linkelf.blocks.analog.Ctle.with_circuit>` raises.
    UnrealizableResponse
        No circuit of the topology gives the response on the loading (a gain-bandwidth at or past f_T, say).

    Examples
    --------
    >>> from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile
    >>> from linkelf.blocks.analog import CtleStage
    >>> from linkelf.core.types import TimeBase
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
    >>> ctle = Ctle("ctle", tb, CtleStage(13.28125e9, 13.28125e9, 53.125e9, (-12.0, -6.0, 0.0)), index=1)
    >>> at_circuit_level(ctle, pam4_pluggable_profile()) is ctle
    True
    >>> c = at_circuit_level(ctle, pam4_pluggable_profile(ctle_topology="source_degenerated"))
    >>> type(c.circuit).__name__, c.index, round(c.circuit.i_tail_a / c.circuit.g_m_s, 3)
    ('SourceDegeneratedCtle', 1, 0.3)
    """
    topology = _row(profile, "ctle_topology")
    if topology is None:
        return ctle
    if topology not in _CTLE_TOPOLOGIES:
        raise ValueError(f"ctle_topology is one of {list(_CTLE_TOPOLOGIES)}, not {topology!r}")
    c_l = _row(profile, "ctle_loading_c_f")
    if c_l is None:
        raise ValueError("a CTLE at its circuit level is derived from its response and its loading: give ctle_loading_c_f")
    device = _devices.ctle_device(profile, _TOPOLOGY[topology])[0]
    v_star = _row(profile, "ctle_v_star_v")
    if v_star is not None:
        device["v_star_v"] = float(v_star)
    out = ctle.with_loading(CtleLoading(float(c_l))).with_circuit(_TOPOLOGY[topology], **device)
    noise, compression = bool(_row(profile, "ctle_circuit_noise", True)), bool(_row(profile, "ctle_circuit_compression", True))
    if (noise, compression) == (out.circuit_noise, out.circuit_compression):
        return out
    return dataclasses.replace(out, circuit_noise=noise, circuit_compression=compression)


def settle_first(link, settle_ui: int) -> int:
    """The UIs a design's short noiseless pass runs before its own symbols, so that its AC coupling has settled where the link's CTLE
    compresses: the coupling starts uncharged and passes the signal's DC (the photocurrent's, through the TIA) at first, which holds a
    pair with a tail current saturated, so a pass of a few dozen UI from the start reads a pulse of nothing. A link whose CTLE does not
    compress takes 0: its passes stay as they were, to the bit (the difference of two linear passes holds no DC).

    Examples
    --------
    >>> from types import SimpleNamespace
    >>> settle_first(SimpleNamespace(blocks={}), 20_000)
    0
    """
    ctle = link.blocks.get("ctle")
    return int(settle_ui) if ctle is not None and bool(getattr(ctle, "compresses", False)) else 0

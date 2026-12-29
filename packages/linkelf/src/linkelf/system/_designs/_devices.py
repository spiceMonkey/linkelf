"""Which device table each circuit of a design reads, private: the design builders and
:func:`~linkelf.system.config.configure` read the same choice.

A design's circuits take their device figures from a device table (:mod:`linkelf.devices`): a transmit side and a receive side
may be built in different technologies, and the circuits on one die share its table. A design profile names them by rows:

- ``tx_device_table``, ``rx_device_table``: a side's table, a shipped table's name (:func:`~linkelf.devices.device_tables`) or a
  table file's path;
- ``ctle_device_table``, ``tia_device_table``, ``driver_device_table``, and the equalizers' ``rx_ffe_device_table``,
  ``rx_dfe_device_table`` and ``cdr_pi_device_table``: one circuit's own, over its side's (a per-block row, the
  simpler of the two forms the step allowed: each a plain name or path, as the side's are);
- ``tx_temperature_k``, ``rx_temperature_k``: the circuits' temperature on a side, K; None: the table's provenance block's
  ``temperature_k`` (where its figures were read), else 300 K.

**Every design names its tables**: the four designs with a CTLE alone ``example_finfet`` at their receive side,
which no circuit reads while the CTLE is at its system level; the micro-ring design its own working figures as shipped tables of
their own, ``oci_design_rx`` (the receiver die's, its TIA's), ``oci_design_ctle`` (its CTLE's pair's) and ``oci_design_tx`` (its
transmit die's, the driver's), the figures its rows ``die_*`` and ``dev_core_*`` and ``dev_thick_*`` held, to the bit (those rows
retired into the tables). **Where none is named** the CTLE reads its design's own device rows (:data:`OWN_ROWS`) as a table of
their own (each figure's source ``project:``, naming its row): ``ctle_f_t_hz`` and ``ctle_gamma`` with the rho_dd of 1, the 1.0 V
supply and no flicker. The TIA and the driver have no rows of their own: one of them
with no table named is refused, naming the rows that name one. The names the receive group's record of its rows gives the TIA's
figures stay the retired rows' (:data:`RECORDED_ROWS`), so a table that holds those figures is no change to its stale check.

**The device class** a circuit reads is its topology's (``DEVICE_CLASS`` of each circuit class: a CTLE's pair, a TIA's stages and a
stacked or core inverter driver ``"core"``, a thick-oxide inverter ``"thick"``). **Bias choices stay design rows**: the CTLE's
``ctle_v_star_v``, the TIA's stages' ``die_v_star_v`` and the receiver die's chosen supply ``die_vdd_v``, which is
checked between its table's class's ``v_dd`` and ``v_max``.

Each table is loaded once (by its name, or by its path, size and modification time) and named in a run's record with its digest and
provenance (:func:`tables_used`, read by :func:`~linkelf.system.config.configure`).
"""

from __future__ import annotations

import dataclasses
import math
import re
from functools import lru_cache
from pathlib import Path
from typing import NamedTuple

from linkelf.devices import DeviceTable, TableFigure, load_device_table
from linkelf.profiles.base import ProfileConflict

__all__: list[str] = []

#: each circuit a design's profile may name a table for, by its side
BLOCKS = {"ctle": "rx", "tia": "rx", "driver": "tx", "rx_ffe": "rx", "rx_dfe": "rx", "cdr_pi": "rx"}
#: the sides' rows
SIDES = ("tx", "rx")
#: the temperature where neither the design nor its table states one, K
DEFAULT_TEMPERATURE_K = 300.0


class _Row(NamedTuple):
    """A figure from a design's row: its value times ``scale`` (omega_T is 2 pi f_T), ``default`` where the profile has no row."""

    name: str
    scale: float = 1.0
    default: object = None


class _Const(NamedTuple):
    """A figure a circuit held fixed before the tables, with why."""

    value: float
    why: str


#: the CTLE's own device rows, read where no table is named, by device class and figure (module notes)
OWN_ROWS = {
    "ctle": {"core": {
        "omega_T": _Row("ctle_f_t_hz", 2 * math.pi),
        "gamma_n": _Row("ctle_gamma", 1.0, 2.0 / 3.0),
        "rho_dd": _Const(1.0, "the CTLE's C_dd / C_gg, held at 1 for this design"),
        "v_dd": _Const(1.0, "the CTLE's supply, held at 1.0 V for this design"),
        "f_flicker": _Const(0.0, "no flicker in the CTLE's pair for this design"),
    }},
}

#: the TIA's figures by the names of the rows they were, the names the receive group's record of its rows
#: (the profile's ``rx_front_rows``) holds them by (:func:`equivalent_rows`; module notes)
RECORDED_ROWS = {
    "tia": {"core": {
        "omega_T": _Row("die_f_t_hz", 2 * math.pi),
        "rho_dd": _Row("die_gamma_cap"),
        "rho_gd": _Row("die_c_gd_ratio"),
        "gamma_n": _Row("die_gamma_noise"),
        "a_v0": _Row("die_a_v0"),
    }},
}

#: the units of the figures a design's own rows give, the vocabulary's
_UNITS = {"omega_T": "rad/s", "gamma_n": "", "rho_dd": "", "rho_gd": "", "a_v0": "V/V", "v_star": "V", "v_dd": "V", "v_max": "V",
          "v_th": "V", "r_sw_w": "ohm m", "c_g_per_w": "F/m", "c_d_per_w": "F/m", "a_vt": "V m", "l_ch": "m", "f_flicker": "Hz"}


class DeviceChoice(NamedTuple):
    """The table a circuit of a design reads.

    Attributes
    ----------
    block : str
        One of :data:`BLOCKS`.
    side : str
    table : DeviceTable
    named_by : str
        The row that named it (``"ctle_device_table"``, ``"rx_device_table"``, ...), or ``""`` for the design's own rows.
    named : str or None
        What the row holds: a shipped table's name or a path; None for the design's own rows.
    temperature_k : float
    temperature_from : str
        ``"row <name>"``, ``"provenance"`` or ``"default"``.
    """

    block: str
    side: str
    table: DeviceTable
    named_by: str
    named: object
    temperature_k: float
    temperature_from: str

    @property
    def own(self) -> bool:
        """Whether the circuit reads its design's own rows (no table named)."""
        return not self.named_by


def _has(p, name: str) -> bool:
    return name in getattr(p, "parameters", {})


def _row(p, name: str, default=None):
    return p.value(name) if _has(p, name) else default


def has_block(p, block: str) -> bool:
    """Whether the design's profile holds ``block``'s table row (a design with that circuit)."""
    return _has(p, f"{block}_device_table")


def table_rows(p, block: str) -> tuple:
    """The rows that may name ``block``'s table, the first that names one wins: its own, then its side's."""
    return (f"{block}_device_table", f"{BLOCKS[block]}_device_table")


@lru_cache(maxsize=64)
def _load_name(name: str) -> DeviceTable:
    return load_device_table(name)


@lru_cache(maxsize=64)
def _load_path(path: str, mtime_ns: int, size: int) -> DeviceTable:
    return load_device_table(Path(path))


def load(named) -> DeviceTable:
    """A table by a row's value: a shipped table's name, or a file's path; each loaded once (a file again where it changed).

    Raises
    ------
    DeviceTableError
        A name the package does not ship, a file that cannot be read, or a table that is not valid.
    """
    if isinstance(named, str) and "/" not in named and "\\" not in named and not named.endswith(".json"):
        return _load_name(named)
    path = Path(named).expanduser().resolve()
    try:
        st = path.stat()
    except OSError:
        return load_device_table(path)                         # its own error, naming the path
    return _load_path(str(path), st.st_mtime_ns, st.st_size)


def _table_name(p, block: str) -> str:
    base = re.sub(r"[^a-z0-9_]+", "_", str(getattr(p, "name", "design")).lower()).strip("_") or "design"
    return (base if base[0].isalpha() else "design_" + base) + f"_{block}_rows"


def _figure(p, fig: str, spec) -> TableFigure | None:
    if isinstance(spec, _Const):
        return TableFigure(float(spec.value), _UNITS[fig], "as the circuit held it", f"project: {spec.why}")
    v = _row(p, spec.name, spec.default)
    if v is None:
        return None
    cond = f"{'2 pi times ' if spec.scale != 1.0 else ''}the design's row {spec.name}"
    return TableFigure(float(v) * spec.scale if spec.scale != 1.0 else float(v), _UNITS[fig], cond, f"project: the row {spec.name}")


@lru_cache(maxsize=128)
def _own(name: str, title: str, block: str, items: tuple) -> DeviceTable:
    classes = {c: dict(figs) for c, figs in items}
    rows = sorted({f.source.removeprefix("project: the row ") for figs in classes.values() for f in figs.values()
                   if f.source.startswith("project: the row ")})
    desc = (f"{title}: the design's own device rows of its {block} ({', '.join(rows) or 'none'}) as a table, "
            "read where no table is named for it; a design's example of assumed figures, not a process's data")
    return DeviceTable(name, desc, classes)


def own_table(p, block: str) -> DeviceTable:
    """``block``'s own device rows as a table (:data:`OWN_ROWS`; module notes): each figure whose row the profile holds (and the
    constants the circuit held), by device class.

    Raises
    ------
    DeviceTableError
        A row outside its figure's broad physical range.
    ProfileConflict
        A circuit with no rows of its own (the TIA, the driver): a table must be named for it.
    """
    if block not in OWN_ROWS:
        raise ProfileConflict(f"{getattr(p, 'name', 'design')}: the {block}'s circuit reads its device figures from a device table "
                              f"and none is named: name one by {' or '.join(table_rows(p, block))} (a shipped table's name, "
                              "linkelf.devices.device_tables(), or a table file's path)")
    items = []
    for c, figs in OWN_ROWS[block].items():
        got = tuple((f, t) for f, spec in figs.items() if (t := _figure(p, f, spec)) is not None)
        if got:
            items.append((c, got))
    return _own(_table_name(p, block), str(getattr(p, "name", "design")), block, tuple(items))


def _temperature(p, side: str, table: DeviceTable) -> tuple[float, str]:
    row = f"{side}_temperature_k"
    v = _row(p, row)
    if v is not None:
        return float(v), f"row {row}"
    t = table.provenance.get("temperature_k")
    if t is not None:
        return float(t), "provenance"
    return DEFAULT_TEMPERATURE_K, "default"


def choice(p, block: str) -> DeviceChoice:
    """The table ``block`` of a design reads (module notes): its own row's, its side's, or its design's own rows.

    Raises
    ------
    DeviceTableError
        A named table the package does not ship, a file that cannot be read, or a table that is not valid.
    ProfileConflict
        No table named for a circuit with no rows of its own (:func:`own_table`).
    """
    side = BLOCKS[block]
    for row in table_rows(p, block):
        named = _row(p, row)
        if named is not None:
            table = load(named)
            return DeviceChoice(block, side, table, row, named, *_temperature(p, side, table))
    table = own_table(p, block)
    return DeviceChoice(block, side, table, "", None, *_temperature(p, side, table))


def check_supply(c: DeviceChoice, device_class: str, supply_v: float, row: str) -> float:
    """A design's chosen supply ``supply_v`` (its ``row``) checked between the table's class's ``v_dd`` and ``v_max`` (those the class
    holds); the supply.

    Raises
    ------
    ProfileConflict
        A supply below the class's nominal or past its rating, named with the table and the class.
    """
    figs = c.table.figures(device_class)
    lo = float(figs["v_dd"].value) if "v_dd" in figs else -math.inf
    hi = float(figs["v_max"].value) if "v_max" in figs else math.inf
    if not lo <= float(supply_v) <= hi:
        raise ProfileConflict(f"{row} = {float(supply_v):g} V is outside the {device_class} class's supply of the device table "
                              f"{c.table.name!r} ({c.block}'s, {_how(c)}): from its v_dd {lo:g} V to its rating v_max {hi:g} V")
    return float(supply_v)


def _how(c: DeviceChoice) -> str:
    return "the design's own rows" if c.own else f"named by {c.named_by}"


def ctle_device(p, topology) -> tuple[dict, float]:
    """The CTLE's device keywords for ``topology.from_response`` (its device class's figures) and its supply, the
    class's ``v_dd``. The design's own rows with ``ctle_f_t_hz`` None state no device limit: ``omega_T`` is then left out."""
    c = choice(p, "ctle")
    cls = topology.DEVICE_CLASS
    device = topology.device_from_table(c.table, cls, temperature_k=c.temperature_k, optional=("omega_T",) if c.own else ())
    return device, float(c.table.value(cls, "v_dd"))


def equalizer_device(p, block: str, topology) -> dict:
    """The device keywords of an equalizer's or the interpolator's circuit (``block`` ``"rx_ffe"``, ``"rx_dfe"`` or ``"cdr_pi"``) for
    ``topology.from_response``: its class's figures from the table ``block`` reads, its temperature, and its supply ``v_dd_v`` the
    receiver die's chosen one, ``die_vdd_v``, checked against the class's (:func:`check_supply`)."""
    c = choice(p, block)
    cls = topology.DEVICE_CLASS
    vdd = check_supply(c, cls, float(p.value("die_vdd_v")), "die_vdd_v")
    names = {"omega_t_rad_per_s": "omega_T", "rho_dd": "rho_dd", "rho_gd": "rho_gd", "gamma": "gamma_n", "r_sw_w": "r_sw_w",
             "c_d_per_w": "c_d_per_w", "c_g_per_w": "c_g_per_w"}
    takes = {f.name for f in dataclasses.fields(topology)}
    return {"v_dd_v": vdd, "temperature_k": c.temperature_k, **{k: float(c.table.value(cls, v)) for k, v in names.items() if k in takes}}


def device_class(p, which: str, *, block: str = "driver"):
    """The driver's device class ``which`` (``"core"`` or ``"thick"``) from its table
    (:meth:`~linkelf.core.signal.analog.driver_contract.DeviceClass.from_table`)."""
    from linkelf.core.signal.analog.driver_contract import DeviceClass

    return DeviceClass.from_table(choice(p, block).table, which)


def equivalent_rows(p, block: str) -> dict:
    """``{row: value}``: ``block``'s figures by their rows' names (:data:`OWN_ROWS`, :data:`RECORDED_ROWS`) as the table it reads
    gives them (a figure over its scale), where a table is named; empty where it reads its own rows. The receive group's stale check
    compares these with the rows its values were found at, so a table that holds the rows' own figures is no change and any other
    is."""
    c = choice(p, block)
    if c.own:
        return {}
    out = {}
    for cls, figs in {**OWN_ROWS, **RECORDED_ROWS}.get(block, {}).items():
        have = c.table.classes.get(cls, {})
        for fig, spec in figs.items():
            if isinstance(spec, _Row) and fig in have:
                v = float(have[fig].value)
                out[spec.name] = v / spec.scale if spec.scale != 1.0 else v
    return out


def key(p) -> tuple:
    """What a cache of a design's circuits keys on beside its rows: each named table's digest, for every block the design has (a
    circuit with no rows of its own and no table named keys as None: it is refused where it is built, not here)."""
    out = []
    for b in BLOCKS:
        if not has_block(p, b):
            continue
        if b not in OWN_ROWS and all(_row(p, r) is None for r in table_rows(p, b)):
            out.append((b, None))
            continue
        c = choice(p, b)
        if not c.own:
            out.append((b, c.table.digest()))
    return tuple(out)


def _built(p, block: str) -> bool:
    """Whether the design builds ``block``'s circuit at its rows, so a run reads its table: the CTLE at a ``ctle_topology``; the
    TIA where its stages are sized from the die (an ``integration`` other than ``"recorded"`` and ``tia_build`` ``"codesigned"``
    or ``"rebuilt"``); the driver, the Rx FFE, the DFE and the phase interpolator at their models' ``"circuit"``."""
    if block == "ctle":
        return _row(p, "ctle_topology") is not None
    if block == "tia":
        return _row(p, "integration", "recorded") != "recorded" and _row(p, "tia_build", "codesigned") in ("codesigned", "rebuilt")
    if block == "rx_dfe" and not _row(p, "dfe_taps", 0):
        return False                                       # no tap, no summer
    return _row(p, "tx_driver_model" if block == "driver" else f"{block}_model", "system") == "circuit"


def tables_used(p) -> tuple:
    """Each table the design's circuits read where they are built (:func:`_built`), one ``(block, side, table, digest, named_by,
    temperature_k, provenance)`` per block, in :data:`BLOCKS`'s order: ``named_by`` the row and what it holds, or ``"the design's
    own rows"``; ``provenance`` the table's block as ``(field, value)`` pairs. Empty for a profile with no table rows (a standard,
    a sheet)."""
    out = []
    for b in BLOCKS:
        if not (has_block(p, b) and _built(p, b)):
            continue
        c = choice(p, b)
        out.append((b, c.side, c.table.name, c.table.digest(), "the design's own rows" if c.own else f"{c.named_by} = {c.named!s}",
                    c.temperature_k, tuple(c.table.provenance.items())))
    return tuple(out)


def rows_read(p) -> tuple:
    """The rows that choose the tables and temperatures of the circuits the design builds (:func:`_built`): what a run reads of
    them, so configure takes them off the record's ``unused``; a row of a circuit not built acted on nothing and stays there."""
    out = []
    for b in BLOCKS:
        if has_block(p, b) and _built(p, b):
            out += [r for r in (*table_rows(p, b), f"{BLOCKS[b]}_temperature_k") if _has(p, r)]
    return tuple(dict.fromkeys(out))

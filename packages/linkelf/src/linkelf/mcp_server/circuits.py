"""Choosing and sizing a block's circuit through the server, one way for every circuit family.

A block that can run as a circuit takes it by a **request**, plain JSON with no type tags, the same for every family:

- ``topology``: one of the block type's :func:`options`, by its key in the circuit model library (``driver.shunt_branch``);
- ``loading``: what the circuit drives or is driven from, where the block does not hold it already;
- ``response``: what the circuit is sized to, where the block does not hold it (:data:`SLOTS` says which do not);
- ``device_table``: a shipped device table's name, or a table file's path in an allowed folder, with ``device_class``; the topology
  reads the figures it needs from it;
- ``device``: device values and biases by name, over the table's;
- ``fields``: fields of the block to change with it, where a type takes the block's response in another form (an integrating summer's
  ``summer_window_ui`` in place of ``summer_tau_ui``).

The request goes in ``edit_link``'s ``circuit`` edit, or in a block's ``circuit`` where a block is given (``create_link`` from blocks,
``insert``, ``replace``). :func:`compare` sizes several topologies on one request and gives their figures side by side; it changes
nothing. A request with no topology is refused with the options: the server never picks one (:data:`RULE`).

Nothing here computes a circuit: each function calls the block's own ``with_circuit``, or the topology's ``from_response`` where the
block takes the circuit whole.
"""

from __future__ import annotations

import dataclasses
import importlib
import inspect
import math
import re
import warnings
from dataclasses import dataclass

from linkelf.blocks.spec import decode, encode
from linkelf.core.noise.jitter import JitterNotTakenWarning
from linkelf.mcp_server.library import ToolError, data_only
from linkelf.mcp_server.views import plain

__all__ = ["RULE", "Slot", "SLOTS", "REQUEST_KEYS", "choices", "options", "resolve", "attach", "made_with", "needs_type", "compare", "circuit_view"]

#: how a client picks a circuit's topology
RULE = ("Choosing a circuit: (1) the user did not ask for a circuit: stay at the system level and say so. (2) The user named a type: use it. "
        "(3) The user wants a circuit and named no type: call compare_circuits, show the user every type's power, bandwidth, noise and "
        "refusals side by side, recommend one with the reason, and let the user decide. (4) The user told you to decide: pick by the goal "
        "they stated and report the type and the reason. The server never picks a type.")

#: the keys of a circuit request
REQUEST_KEYS = ("topology", "loading", "response", "device_table", "device_class", "device", "fields")

_ANALOG = "linkelf.core.signal.analog."


@dataclass(frozen=True)
class Slot:
    """Where a block type takes a circuit.

    Attributes
    ----------
    contract : str
        ``"module:Class"``, the topology contract its circuits meet.
    loading : str
        ``"module:Class"`` of its loading; empty: the block's own fields give it.
    response : str
        ``"module:Class"`` of what the circuit is sized to, where the request gives it; empty: the block's own fields do.
    needs : str
        What the block must hold for a circuit to be derived, in words.
    whole : bool
        Whether the block cannot be built without its circuit.
    inner : str
        The field that holds the block whose circuit it is (a transmitter's ``ffe``); empty: the block itself.
    example : dict
        A block with its circuit, as ``create_link`` takes it.
    """

    contract: str
    loading: str
    response: str
    needs: str
    whole: bool = False
    inner: str = ""
    example: dict = dataclasses.field(default_factory=dict)


#: the block types that take a circuit, by their name
SLOTS = {
    "Ctle": Slot(_ANALOG + "ctle_contract:CtleCircuit", _ANALOG + "ctle_contract:CtleLoading", "",
                 "main, one stage's response, and no shelf", example={
        "type": "Ctle", "name": "ctle", "fields": {"main": {"__type__": "linkelf.blocks.analog:CtleStage", "fields": {
            "f_zero_hz": 13.28125e9, "f_pole1_hz": 13.28125e9, "f_pole2_hz": 53.125e9, "dc_gain_db": -6.0}}},
        "circuit": {"topology": "ctle.source_degenerated_pair", "loading": {"c_l_f": 20e-15}, "device_table": "example_finfet",
                    "device": {"v_star_v": 0.2}}}),
    "Tia": Slot(_ANALOG + "tia_contract:TiaCircuit", _ANALOG + "tia_contract:TiaLoading", "",
                "z_t_ohm, bandwidth_hz and q (or peaking_db)", example={
        "type": "Tia", "name": "tia", "fields": {"z_t_ohm": 400.0, "bandwidth_hz": 40e9, "q": 0.70710678},
        "circuit": {"topology": "tia.shunt_feedback", "loading": {"c_t_f": 100e-15}, "device": {"e_n_v_per_rthz": 0.5e-9}}}),
    "DriverFfe": Slot(_ANALOG + "driver_ffe_contract:DriverFfeCircuit", _ANALOG + "driver_ffe_contract:DriverFfeLoading", "",
                      "taps whose magnitudes add to 1, segments and swing_v. It runs in a link inside a transmitter, as a PamTransmitter's ffe: "
                      "there the circuit is asked of the PamTransmitter", example={
        "type": "DriverFfe", "name": "drv_ffe", "fields": {"taps": [0.75, -0.25], "segments": 16, "swing_v": 0.2},
        "circuit": {"topology": "driver.shunt_branch", "loading": {"c_pad_f": 100e-15}, "device_table": "example_finfet"}}),
    "PamTransmitter": Slot(_ANALOG + "driver_ffe_contract:DriverFfeCircuit", _ANALOG + "driver_ffe_contract:DriverFfeLoading", "",
                           "ffe, a DriverFfe with taps whose magnitudes add to 1, segments and swing_v (amplitude_v's own value); the circuit, and "
                           "the request's fields, are that DriverFfe's", inner="ffe", example={
        "type": "PamTransmitter", "name": "tx", "fields": {"n_levels": 4, "amplitude_v": 0.2, "ffe": {
            "type": "DriverFfe", "name": "drv_ffe", "fields": {"taps": [0.75, -0.25], "segments": 16, "swing_v": 0.2}}},
        "circuit": {"topology": "driver.shunt_branch", "loading": {"c_pad_f": 100e-15}, "device_table": "example_finfet"}}),
    "AnalogFfe": Slot(_ANALOG + "rx_ffe_contract:RxFfeCircuit", _ANALOG + "rx_ffe_contract:RxFfeLoading", "",
                      "taps, summer_bandwidth_hz and, unless device gives sections or stages, cell_bandwidth_hz, the least a cell of the circuit may "
                      "have; cell_loss_db, where a loss is allowed", example={
        "type": "AnalogFfe", "name": "rx_ffe", "fields": {"taps": [-0.1, 1.0, -0.25], "cell_bandwidth_hz": 40e9, "summer_bandwidth_hz": 50e9},
        "circuit": {"topology": "rx_ffe.lc_line", "loading": {"c_l_f": 10e-15}, "device_table": "example_finfet",
                    "device": {"coil_q": 15, "coil_q_f_hz": 26.6e9}}}),
    "AnalogDfe": Slot(_ANALOG + "summer_contract:SummerCircuit", _ANALOG + "summer_contract:SummerLoading", "",
                      "taps, tap_full_scale, and summer_tau_ui (a settling summer) or summer_window_ui (an integrating one)", example={
        "type": "AnalogDfe", "name": "dfe", "fields": {"levels_v": [-0.2, 0.2], "taps": [0.1], "feedback_delay_ui": 0.5,
                                                       "summer_tau_ui": 0.16666667, "tap_bits": 6, "tap_full_scale": 0.15},
        "circuit": {"topology": "summer.resistive", "loading": {"c_l_f": 10e-15}, "device_table": "example_finfet",
                    "device": {"v_star_v": 0.2}}}),
    "DigitalCdr": Slot(_ANALOG + "interpolator_contract:InterpolatorCircuit", _ANALOG + "interpolator_contract:InterpolatorLoading",
                       _ANALOG + "interpolator_contract:InterpolatorResponse",
                       "nothing: the request's response gives the interpolator's codes, clock, time constant and swing", example={
        "type": "DigitalCdr", "name": "cdr", "fields": {"kp": 0.01},
        "circuit": {"topology": "interpolator.cmos_inverter", "loading": {"c_l_f": 10e-15},
                    "response": {"codes_per_turn": 128, "f_clk_hz": 13.28125e9, "tau_s": 9.4e-12}, "device_table": "example_finfet"}}),
    "SwitchingDriver": Slot(_ANALOG + "driver_contract:DriverCircuit", _ANALOG + "driver_contract:DriveLoad",
                            _ANALOG + "driver_contract:DriverResponse",
                            "nothing: the request's response gives the swing, the edge and the symbol rate", whole=True, example={
        "type": "SwitchingDriver", "name": "drv", "fields": {},
        "circuit": {"topology": "driver.stacked_cmos", "loading": {"c_f": [50e-15, 15e-15], "r_ohm": [60.0]},
                    "response": {"swing_v": 1.2, "edge_s": 20e-12, "f_b_hz": 53.125e9}, "device_table": "example_finfet"}}),
    "LaserDriver": Slot(_ANALOG + "laser_driver_contract:LaserDriverCircuit", _ANALOG + "laser_driver_contract:LaserLoad", _ANALOG + "laser_driver_contract:LaserDriverResponse",
                        "nothing: the request's response gives the laser's swing and bias, its loading the laser and the package by their names. The Vcsel after it takes the port it comes to: the same "
                        "law and bias, drive_port with the figures' r_port_ohm and c_port_f, package and peaking_h", whole=True, example={
        "type": "LaserDriver", "name": "drv", "fields": {},
        "circuit": {"topology": "driver.laser_push_pull", "loading": {"law": "micro_1060nm_3um", "package": "flip_chip_bump"},
                    "response": {"swing_a": 3.4e-3, "bias_a": 5e-3, "f_b_hz": 32e9}, "device_table": "example_finfet"}}),
    "EsdNetwork": Slot(_ANALOG + "esd_contract:EsdCircuit", "", "",
                       "c_esd_f and termination_ohm, its loading (c_pad_f, c_core_f too), and damping, sections and band_hz. It always runs as "
                       "one of these types, so it is given with its circuit or its topology field", example={
        "type": "EsdNetwork", "name": "esd", "fields": {"c_esd_f": 40e-15, "termination_ohm": 50.0},
        "circuit": {"topology": "esd.bridged_t_coil"}}),
}


def _load(path: str):
    module, _, name = path.partition(":")
    return getattr(importlib.import_module(module), name)


def _slot(block_type: str) -> Slot:
    if block_type not in SLOTS:
        raise ToolError(f"a {block_type} takes no circuit; the block types that do: {sorted(SLOTS)}")
    return SLOTS[block_type]


def _entries(block_type: str) -> dict:
    """``{key: library entry}`` of a block type's topologies: those of the library built by a class of its contract that derives itself
    from a response."""
    from linkelf.core.signal.analog.circuit_model_library import registry

    contract = _load(_slot(block_type).contract)
    out = {}
    for e in registry.entries():
        cls = e.implementation
        if isinstance(cls, type) and issubclass(cls, contract) and not e.composite and (
                cls.from_response.__func__ is not getattr(contract.from_response, "__func__", None)):
            out[e.key] = e
    return out


def choices(block_type: str) -> dict:
    """``{key: topology class}``, the circuits a block type takes, by their keys in the circuit model library.

    Examples
    --------
    >>> list(choices("DriverFfe"))
    ['driver.sst_segmented', 'driver.shunt_branch', 'driver.current_mode']
    """
    return {k: e.implementation for k, e in _entries(block_type).items()}


# ------------------------------------------------------------------ what a topology takes

_PARAM = re.compile(r"^(\w+(?:, \w+)*)(?: :.*)?$")


def _meanings(doc: str | None) -> dict:
    """``{parameter: meaning}`` of a docstring's Parameters section, or its Attributes."""
    text = inspect.cleandoc(doc or "")
    m = re.search(r"^(?:Parameters|Attributes)\n-+\n(.*?)(?=^\w[^\n]*\n-+\n|\Z)", text, re.S | re.M)
    out, names, said = {}, [], []
    for line in (m.group(1).splitlines() if m else []) + ["end"]:
        head = _PARAM.match(line) if line and not line.startswith(" ") else None
        if head:
            out.update({n: _plain_text(" ".join(said)) for n in names})
            names, said = head.group(1).split(", "), []
        elif line.strip():
            said.append(line.strip())
    return out


def _plain_text(s: str) -> str:
    s = re.sub(r":\w+:`~?(?:[\w.]*\.)?([\w ]+)(?:\s*<[^>]*>)?`", r"\1", s)
    return re.sub(r"\s+", " ", s.replace("``", "")).strip()


def _fields(path: str) -> list[dict]:
    """The fields of a loading or a response, as the request's JSON takes them."""
    if not path:
        return []
    cls = _load(path)
    said = _meanings(cls.__doc__)
    if hasattr(cls, "_fields"):
        rows = [(n, n not in cls._field_defaults, cls._field_defaults.get(n)) for n in cls._fields]
    else:
        rows = [(f.name, f.default is dataclasses.MISSING and f.default_factory is dataclasses.MISSING,
                 None if f.default is dataclasses.MISSING else f.default) for f in dataclasses.fields(cls) if f.init]
    return [{"name": n, "required": need, "default": _json(d), "meaning": said.get(n, "")} for n, need, d in rows if n != "name"]


def _json(v):
    """A default as JSON: a number past JSON's as words."""
    return str(v) if isinstance(v, float) and not math.isfinite(v) else plain(v)


def _is_driver(cls) -> bool:
    return issubclass(cls, _load(_ANALOG + "driver_contract:DriverCircuit"))


def _is_laser_driver(cls) -> bool:
    return issubclass(cls, _load(_ANALOG + "laser_driver_contract:LaserDriverCircuit"))


#: what ``from_response`` calls the response and the loading, by whatever name a topology gives them
_NOT_DEVICE = {"cls", "response", "loading", "load", "device", "r_t_ohm", "c_t_f", "c_l_f", "bandwidth_hz", "f0_hz", "q", "peaking_db", "c_pd_f",
               "f_zero_hz", "f_pole1_hz", "f_pole2_hz", "dc_gain_db", "buffer_bandwidth_hz", "n_taps", "segments", "r_ohm", "r1_ohm", "r2_ohm",
               "r_section_ohm", "cell_gain"}

#: device values a topology's own docstring leaves to another's, or says in its notes
_SAID = {
    "temperature_k": "The temperature its noise is at, K.",
    "law": "The pairs' large-signal law: 'square' or 'tanh'.",
    "flicker_corner_hz": "The input devices' 1/f noise corner, Hz.",
    "g_m_tail_s": "The tail sources' transconductance, S, whose noise is added; 0: none.",
    "i_tail_a": "The pair's tail current, A, which turns its compression on; or give v_star_v.",
    "e_n_corner_hz": "The 1/f corner of e_n, Hz.",
    "i_n_a_per_rthz": "The amplifier's input current noise density, A/sqrt(Hz).",
    "i_gate_a": "The input device's gate leakage, A, whose shot noise is added.",
    "e_out_v_per_rthz": "The amplifier's noise referred to its output, V/sqrt(Hz).",
    "coil_q": "The coils' quality factor at coil_q_f_hz; left out: ideal coils.",
    "coil_q_f_hz": "The frequency coil_q is stated at, Hz.",
    "n_max": "The most devices in series a half may have.",
    "fanout": "The pre-driver chain's fan-out per stage, above 1.",
    "c0_f": "The input capacitance of the pre-driver chain's first inverter, F.",
    "pn_mismatch": "The relative mismatch of the pull-up's and the pull-down's strengths, which gives the rise-fall skew.",
    "stated_r_out_ohm": "An output resistance the design states, ohm, shown beside the circuit's own.",
    "sizing": "'closed form' (first moment) or 'exact' (the width whose solved edge is the response's).",
}


def _device_values(cls) -> list[dict]:
    """The device values and biases a topology takes beside its response and loading: each its name, default, meaning, and the figure
    of a device table that gives it."""
    from linkelf.core.signal.analog.circuit_model_library import registry

    said = dict(_SAID)
    for doc in (*(c.__doc__ for c in reversed(cls.__mro__[:-1])), cls.from_response.__doc__):         # the nearest said last
        said.update({k: v for k, v in _meanings(doc).items() if v and not v.startswith("As ")})
    for e in registry.entries():                                         # a value another topology of the family says
        if isinstance(e.implementation, type) and e.implementation.__module__ == cls.__module__:
            for k, v in _meanings(e.implementation.__doc__).items():
                if v and not v.startswith("As "):
                    said.setdefault(k, v)
    rows, figures = {}, dict(getattr(cls, "TABLE_FIGURES", {}) or {}) if hasattr(cls, "device_from_table") else {}
    if _is_driver(cls):
        dc = _load(_ANALOG + "driver_contract:DeviceClass")
        meant = _meanings(dc.__doc__)
        figures = {k: k for k in dc.TABLE_FIGURES}
        rows.update({k: (True, None, meant.get(k, "")) for k in dc.TABLE_FIGURES})
    elif _is_laser_driver(cls):                                          # its devices whole: every figure of the classes it reads
        figures = {k: "every figure of its classes" for k in ("pair", "cascodes", "switch")} | {"r_on_w": "r_on_w", "clm_per_v": "a_v0 and v_star"}
    open_ended = False
    for name, p in inspect.signature(cls.from_response).parameters.items():
        if p.kind is p.VAR_KEYWORD:
            open_ended = True
        elif name not in _NOT_DEVICE:
            rows[name] = (p.default is p.empty, None if p.default is p.empty else p.default, said.get(name, ""))
    if open_ended:
        for name, (need, default) in _open(cls).items():
            rows.setdefault(name, (need, default, said.get(name, "")))
    return [{"name": n, "required": need, "default": _json(d), "from_table": figures.get(n), "meaning": m} for n, (need, d, m) in rows.items()]


def _open(cls) -> dict:
    """The keywords a topology's ``**device`` takes, ``{name: (required, default)}``: the module's own list of them where it has one, else the
    class's fields with a default."""
    module = importlib.import_module(cls.__module__)
    if _is_driver(cls):
        build = inspect.signature(cls._build).parameters if hasattr(cls, "_build") else {}
        return {n: (False, None if p.default is p.empty else p.default) for n, p in build.items() if p.kind is p.KEYWORD_ONLY and p.default is not p.empty
                and n not in ("v_bias", "n_max")}
    listed = getattr(cls, "DEVICE_KEYWORDS", None) or getattr(module, "_DEVICE", None)
    fields = {f.name: f for f in dataclasses.fields(cls) if f.init}
    names = [n for n in (listed or fields) if n not in _NOT_DEVICE and (n not in fields or listed or fields[n].default is not dataclasses.MISSING)]
    out = {}
    for n in names:
        f = fields.get(n)
        default = None if f is None or f.default is dataclasses.MISSING else f.default
        out[n] = (f is not None and f.default is dataclasses.MISSING, default)
    if listed and "k_reset" in fields:
        out["k_reset"] = (False, fields["k_reset"].default)
    return out


def options(block_type: str) -> dict | None:
    """What ``describe_block_type`` says of a block type's circuits; None where it takes none.

    Examples
    --------
    >>> o = options("DigitalCdr")
    >>> [t["topology"] for t in o["topologies"]], [f["name"] for f in o["response"]]
    (['interpolator.current_summing', 'interpolator.cmos_inverter'], ['codes_per_turn', 'f_clk_hz', 'tau_s', 'swing_v'])
    """
    from linkelf.devices import device_tables

    if block_type not in SLOTS:
        return None
    slot = SLOTS[block_type]
    return {"rule": RULE, "needs": slot.needs, "loading": _fields(slot.loading), "response": _fields(slot.response),
            "device_tables": list(device_tables()),
            "topologies": [{"topology": k, "name": e.name, "choose": e.choose, "device": _device_values(e.implementation)}
                           for k, e in _entries(block_type).items()],
            "example": slot.example}


# ------------------------------------------------------------------ a request

def _offered(block_type: str) -> str:
    return "; ".join(f"{k} ({e.choose})" for k, e in _entries(block_type).items())


def resolve(ws, block_type: str, request: dict) -> dict:
    """``request`` checked and made whole: a device table given as a file read now, inside the allowed folders, its figures put among
    ``device``, so the kept link does not read it again.

    Raises
    ------
    ToolError
        A block type that takes no circuit, a key no request has, no topology (the options are named), or one it does not take, a file
        outside the allowed folders or that is no device table.
    """
    from linkelf.devices import device_tables

    slot = _slot(block_type)
    if not isinstance(request, dict):
        raise ToolError("a circuit is {'topology': ..., 'loading': {...}, 'device_table': ..., 'device': {...}}")
    unknown = sorted(set(request) - set(REQUEST_KEYS))
    if unknown:
        raise ToolError(f"a circuit takes {list(REQUEST_KEYS)}; not {unknown}")
    out = {k: v for k, v in request.items() if v is not None}
    key = out.get("topology")
    if key is None:
        raise ToolError(f"a {block_type}'s circuit needs its topology, and the server does not pick one. {RULE} The types: {_offered(block_type)}")
    if not isinstance(key, str) or key not in choices(block_type):
        raise ToolError(f"a {block_type} takes no circuit {key!r}; its types: {_offered(block_type)}")
    for k, takes in (("loading", slot.loading), ("response", slot.response)):
        if k in out and not takes:
            raise ToolError(f"a {block_type}'s {k} is given by its own fields ({slot.needs}), not by the circuit's request")
    for k in ("loading", "response", "device", "fields"):
        if k in out and not isinstance(out[k], dict):
            raise ToolError(f"a circuit's {k} is an object of values by name")
    table = out.get("device_table")
    if table is None and "device_class" in out and block_type != "SwitchingDriver":
        raise ToolError("device_class names a class of a device_table: give the table, or leave the class out")
    if table is not None and not hasattr(choices(block_type)[key], "device_from_table") and not _is_driver(choices(block_type)[key]):
        raise ToolError(f"{key} reads no device table: give its device values by name, of {[d['name'] for d in _device_values(choices(block_type)[key])]}")
    if table is not None and table not in device_tables():
        path = _readable(ws, table)
        given = out.get("device") or {}
        read = _from_table(choices(block_type)[key], path, out.get("device_class"), given)
        out["device"] = {**({k: encode(v) for k, v in read.items()} if _is_laser_driver(choices(block_type)[key]) else plain(read)), **given}
        del out["device_table"]
    return out


def _readable(ws, table) -> str:
    """A device table as the package takes it: a shipped one's name, or a file's whole path inside the allowed folders."""
    from linkelf.devices import device_tables
    from linkelf.mcp_server.store import StoreError

    if table in device_tables():
        return table
    try:
        return str(ws.readable(str(table), "device table"))
    except StoreError as e:
        raise ToolError(f"device_table: {e}; the shipped tables: {list(device_tables())}") from None


def _from_table(cls, table: str, device_class: str | None, device: dict) -> dict:
    """A device table's figures as ``cls``'s device values, by name; one ``device`` gives already is not read."""
    from linkelf.devices import DeviceTableError, load_device_table

    if _is_laser_driver(cls):
        name, reads = device_class, None
    elif _is_driver(cls):
        name = device_class or cls.device_class_of(**({"side": device["side"]} if "side" in device else {}))
        reads = {f: f for f in _load(_ANALOG + "driver_contract:DeviceClass").TABLE_FIGURES}
    else:
        name, reads = device_class or cls.DEVICE_CLASS, cls.TABLE_FIGURES
    try:
        read = load_device_table(table)
    except DeviceTableError as e:
        raise ToolError(f"device_table {table}: {e}") from None
    try:
        if reads is None:                                                                # a laser driver's devices: more than one class, each whole
            return {k: v for k, v in cls.device_from_table(read, **({"device_class": name} if name else {})).items() if k not in device}
        return {k: read.value(name, f) for k, f in reads.items() if k not in device}
    except LookupError as e:                                                             # a class or a figure the table lacks
        raise ToolError(f"device_table {table}: {e.args[0] if e.args else e}; give it in device, or name another table") from None


def _values(values: dict, what: str) -> dict:
    """A request's values by name as the package takes them: numbers and text as given, a list as a tuple, a tagged value read as a link spec's."""
    got = {k: decode(data_only(v, f"the circuit's {what}.{k}")) for k, v in values.items()}
    return {k: tuple(v) if isinstance(v, list) else v for k, v in got.items()}


def _made(path: str, values: dict, what: str):
    """A loading or a response from its values by name."""
    fields = _fields(path)
    strange = sorted(set(values) - {f["name"] for f in fields})
    lacks = [f for f in fields if f["required"] and values.get(f["name"]) is None]
    if strange or lacks:
        raise ToolError(f"the circuit's {what} " + " and ".join(
            ([f"takes no {strange}"] if strange else []) + ([f"needs {', '.join(f['name'] for f in lacks)}"] if lacks else []))
            + ". It takes " + "; ".join(f["name"] + (": " if f["required"] else " (optional): ") + f["meaning"] for f in fields))
    try:
        return _load(path)(**_values(values, what))
    except (TypeError, ValueError) as e:
        raise ToolError(f"the circuit's {what}: {e}") from None


def _device(cls, request: dict) -> dict:
    """The device values of a request: the table's figures, the given ones over them."""
    given = _values(request.get("device") or {}, "device")
    listed = _device_values(cls)
    known = {d["name"] for d in listed}
    unknown = sorted(set(given) - known)
    if unknown:
        raise ToolError(f"{cls.__name__} takes no device value {unknown}; it takes {sorted(known)}")
    table = request.get("device_table")
    out = {**({} if table is None else _from_table(cls, table, request.get("device_class"), given)), **given}
    lacks = [d for d in listed if d["required"] and out.get(d["name"]) is None]
    if lacks:
        raise ToolError("the circuit needs " + "; ".join(f"{d['name']}: {d['meaning']}" for d in lacks) + " Name a device_table, or give them in device")
    return out


def _laser(loading: dict) -> dict:
    """A laser driver's loading with a published laser's name, and a package's, put in their place."""
    from linkelf.profiles.vcsel import laser_package, vcsel_law

    named = {"law": vcsel_law, "package": laser_package}
    try:
        return {k: encode(named[k](v)) if k in named and isinstance(v, str) else v for k, v in loading.items()}
    except ValueError as e:
        raise ToolError(f"the circuit's loading: {e}") from None


def _circuit(block_type: str, cls, request: dict):
    """The circuit of a request where the block takes it whole: ``cls.from_response`` on the request's response and loading."""
    slot = SLOTS[block_type]
    for k in ("response", "loading"):
        if k not in request:
            raise ToolError(f"a {block_type}'s circuit needs {k}: {', '.join(f['name'] for f in _fields(getattr(slot, k)))}")
    drives = _laser(request["loading"]) if _is_laser_driver(cls) else request["loading"]
    response, loading = _made(slot.response, request["response"], "response"), _made(slot.loading, drives, "loading")
    device = _device(cls, request)
    if not _is_driver(cls):
        return cls.from_response(response, loading, **device)
    dc = _load(_ANALOG + "driver_contract:DeviceClass")
    missing = [f for f in dc.TABLE_FIGURES if f not in device]
    if missing:
        raise ToolError(f"{cls.__name__} needs its devices' {missing}: name a device_table, or give them in device")
    side = {"side": device["side"]} if "side" in device else {}
    name = request.get("device_class") or cls.device_class_of(**side)
    devices = dc(name, "thick" if name == "thick" else "thin", *(device.pop(f) for f in dc.TABLE_FIGURES))
    return cls.from_response(response, loading, devices, **device)


def _named(what: str, fn):
    """``fn()``, a refusal of the package told as the tool's."""
    try:
        return fn()
    except ToolError:
        raise
    except (TypeError, ValueError, LookupError, ArithmeticError) as e:
        raise ToolError(f"{what}: {e}") from None


def attach(block, request: dict, timebase=None):
    """``block`` with the circuit of ``request`` (one :func:`resolve` checked), sized by the package.

    An interpolator's own jitter is not in the table a clock recovery reads: a warning gives it.

    Raises
    ------
    ToolError
        What :func:`resolve` refuses, a block that has a circuit already or is bypassed, or the package's refusal with its reason.
    """
    kind = type(block).__name__
    slot, key = _slot(kind), request["topology"]
    where = f"{block.name}, {key}"
    if getattr(block, "bypass", False):
        raise ToolError(f"{block.name} is bypassed: restore it first ({{'op': 'bypass', 'block': {block.name!r}, 'on': false}})")
    if slot.inner:
        held = getattr(block, slot.inner)
        if type(held).__name__ not in SLOTS:
            raise ToolError(f"{block.name}'s {slot.inner} takes no circuit: a {kind}'s circuit needs {slot.needs}")
        return _named(where, lambda: dataclasses.replace(block, **{slot.inner: attach(held, request, timebase)}))
    cls = choices(kind)[key]
    if request.get("fields"):
        block = _named(where, lambda: dataclasses.replace(block, **_changed(type(block), request["fields"])))
    if kind in ("SwitchingDriver", "LaserDriver"):
        return _named(where, lambda: dataclasses.replace(block, circuit=_circuit(kind, cls, request)))
    if kind == "EsdNetwork":
        name = next(n for n, c in _load(_ANALOG + "esd_circuit:ESD_TOPOLOGIES").items() if c is cls)
        return _named(where, lambda: dataclasses.replace(block, topology=name, device=_device(cls, request) or None))
    if (kind == "DigitalCdr" and getattr(block.interpolator, "source", None) in choices(kind)) or getattr(block, "circuit", None) is not None:
        raise ToolError(f"{block.name} has a circuit already: apply this edit to the link as it was before that circuit (an earlier handle), or "
                        "replace the block with its system level first")
    if kind == "DigitalCdr":
        return _named(where, lambda: _with_interpolator(block, _circuit(kind, cls, request), key, timebase))
    if "loading" in request:
        block = _named(where, lambda: dataclasses.replace(block, loading=_made(slot.loading, request["loading"], "loading")))
    if block.loading is None:
        raise ToolError(f"{where}: a circuit is sized on its loading: give " + "; ".join(f"{f['name']}: {f['meaning']}" for f in _fields(slot.loading)))
    return _named(where, lambda: block.with_circuit(cls, **_device(cls, request)))


def _changed(cls, fields: dict) -> dict:
    """A request's ``fields`` as the block type takes them."""
    held = {"name", "timebase", "circuit"} & set(fields)
    if held:
        raise ToolError("a circuit's fields change the block's own values, not its name, timebase or circuit")
    names = {f.name for f in dataclasses.fields(cls) if f.init}
    strange = sorted(set(fields) - names)
    if strange:
        raise ToolError(f"a {cls.__name__} has no field {strange}; describe_block_type {cls.__name__} gives its fields")
    return _values(fields, "fields")


def _with_interpolator(block, circuit, key: str, timebase):
    from linkelf.core.signal.ams.phase_interpolator import PhaseInterpolator

    ui = (timebase or block.timebase).ui_s
    turn = 1.0 / (circuit.f_clk_hz * ui)
    if abs(turn - round(turn)) > 1e-6 * turn:
        raise ValueError(f"a turn of its {circuit.f_clk_hz / 1e9:.6g} GHz clock is {turn:.6g} UI at this link's rate, not a whole number: "
                         f"f_clk_hz is {1e-9 / ui:.6g} GHz over 1, 2, 4 or 8")
    warnings.warn(f"{block.name}: the interpolator's table carries its circuit's nonlinearity; the circuit's own noise, "
                  f"{circuit.performance().jitter_rms_s / ui:.3g} UI RMS at its worst code, is not in the run", JitterNotTakenWarning, stacklevel=2)
    return dataclasses.replace(block, interpolator=PhaseInterpolator.from_circuit(circuit, ui_per_turn=round(turn), source=key),
                               pi_steps_per_ui=None, pi_bits=None, pi_ui_per_turn=None)


def made_with(cls, name: str, fields: dict, request: dict, timebase=None):
    """The block ``cls(name, **fields)`` with the circuit of ``request``: built with it where the block cannot be without one."""
    if SLOTS[cls.__name__].whole:
        top = choices(cls.__name__)[request["topology"]]
        fields = {**fields, **_changed(cls, request.get("fields") or {})}
        return _named(f"{name}, {request['topology']}", lambda: cls(name=name, **{**fields, "circuit": _circuit(cls.__name__, top, request)}))
    return attach(cls(name=name, **fields), request, timebase)


def needs_type(block_type: str, fields: dict) -> str:
    """Why a block given with no circuit is refused, in words: one that always runs as a circuit, whose type was not said. Empty: it stands."""
    if block_type in ("SwitchingDriver", "LaserDriver") and "circuit" not in fields or block_type == "EsdNetwork" and "topology" not in fields:
        return f"a {block_type} always runs as a circuit, and the server does not pick its type: give 'circuit' with one of {_offered(block_type)}"
    return ""


# ------------------------------------------------------------------ what a circuit came to

def _figure_rows(figures) -> list[dict]:
    return [{"name": f.name, "value": plain(f.value), "unit": f.unit} for f in figures.figures]


_PERFORMANCE_UNITS = {"inl_peak_lsb": "LSB", "dnl_peak_lsb": "LSB", "monotonic": "", "amplitude_min_v": "V", "amplitude_max_v": "V",
                      "jitter_rms_s": "s", "power_w": "W"}


def _interpolator_rows(circuit) -> list[dict]:
    p = circuit.performance()
    return ([{"name": n, "value": plain(v), "unit": u} for n, v, u in circuit.values()]
            + [{"name": n, "value": plain(v), "unit": _PERFORMANCE_UNITS[n]} for n, v in zip(p._fields, p)])


#: figures that say how fast a circuit is
_SPEED = ("pole_hz", "cell_bandwidth_hz", "bandwidth_hz", "bandwidth_extension", "tau_s", "edge_s", "bragg_hz", "f_pole1_hz")


def circuit_view(block, supply_v: float | None = None) -> dict | None:
    """A block's circuit as ``describe_link`` gives it: its topology's key, its figures and what the package gives no figure of; None with no
    circuit. ``supply_v``: the supply its power is at, where the circuit holds none."""
    kind = type(block).__name__
    if kind not in SLOTS:
        return None
    if SLOTS[kind].inner:
        held = getattr(block, SLOTS[kind].inner)
        return circuit_view(held, supply_v) if type(held).__name__ != "DriverFfe" else _driver_view(held, block)
    if kind == "DigitalCdr":
        table = block.interpolator
        if getattr(table, "source", None) not in choices(kind):
            return None
        lin = table.linearity()
        return {"topology": table.source, "figures": [{"name": n, "value": plain(getattr(lin, n)), "unit": "LSB"}
                                                      for n in ("inl_peak_lsb", "inl_rms_lsb", "dnl_peak_lsb", "dnl_rms_lsb")],
                "note": "its table's nonlinearity; its power, its jitter and its sizes are compare_circuits's"}
    if kind == "DriverFfe":
        return _driver_view(block, None)
    if block.circuit is None:
        return None
    supply = getattr(block.circuit, "supply_v", None) or supply_v
    takes = supply is not None and "supply_v" in inspect.signature(block.figures).parameters
    return _view(block, kind, (lambda: block.figures(supply_v=supply)) if takes else block.figures, f"power at a {supply:g} V supply" if takes else "")


def _driver_view(ffe, tx) -> dict | None:
    """A driver's FFE's circuit; its power for its transmitter's own levels, or two where it stands alone."""
    if ffe.circuit is None:
        return None
    if tx is None:
        return _view(ffe, "DriverFfe", ffe.figures, "power for data of two levels")
    levels = [float(x) for x in tx.level_table]
    return _view(ffe, "DriverFfe", lambda: ffe.figures(levels=levels), f"power for its transmitter's {len(levels)} levels")


def _view(block, kind: str, figures, note: str) -> dict:
    key = next((k for k, c in choices(kind).items() if type(block.circuit) is c), type(block.circuit).__name__)
    if getattr(block, "bypass", False) or (kind == "AnalogDfe" and not len(block.taps)):
        return {"topology": key, "figures": [], "note": "bypassed: it does not run"}
    rows = _figure_rows(figures())
    names = [r["name"] for r in rows]
    lacks = [w for w, has in (("power", any("power" in n or "energy" in n for n in names)), ("bandwidth", any(n in _SPEED for n in names)),
                              ("noise", any("noise" in n for n in names))) if not has]
    said = [note] if note and "power" not in lacks else []
    if "power" in lacks and "supply_v" in inspect.signature(block.figures).parameters:
        lacks.remove("power")
        said.append("its power needs a supply: compare_circuits gives it at the device table's")
    if "bandwidth" in lacks and kind in ("Ctle", "AnalogDfe"):
        lacks.remove("bandwidth")
        said.append("its bandwidth is the one it was sized to")
    if lacks:
        said.append(f"the package gives no {', '.join(lacks)} for it")
    return {"topology": key, "figures": rows, "note": "; ".join(said)}


def _over(request: dict, own: dict) -> dict:
    """``request`` with one topology's ``own`` values over it, an object's value by value."""
    return {**request, **{k: {**request.get(k, {}), **v} if isinstance(v, dict) else v for k, v in own.items()}}


def compare(ws, block_type: str, make, request: dict, topologies=None, by_topology=None) -> list[dict]:
    """Each topology sized on one request, in the library's order: its figures, or the package's refusal.

    Parameters
    ----------
    make : callable
        ``make(request)`` gives the block with that request's circuit.
    request : dict
        Without ``topology``. A ``device`` value a topology does not take is left out of its sizing and named in ``not_taken``.
    topologies : list of str, optional
        Default: every one the block type takes.
    by_topology : dict, optional
        ``{key: values}``: what one topology takes otherwise, a request's keys over ``request``'s; every value of it must be one the
        topology takes. A value of None takes the common one away.

    Returns
    -------
    list of dict
        ``{"topology", "name", "choose", "fits", "refusal", "not_taken", "figures", "note"}`` each.
    """
    entries, own = _entries(block_type), dict(by_topology or {})
    given = dict(request.get("device") or {})
    known = {k: {d["name"] for d in _device_values(e.implementation)} for k, e in entries.items()}
    keys = list(topologies or entries)
    strange = sorted((set(keys) | set(own)) - set(entries))
    if strange:
        raise ToolError(f"a {block_type} takes no circuit {strange}; its types: {_offered(block_type)}")
    if set(own) - set(keys):
        raise ToolError(f"by_topology gives values for {sorted(set(own) - set(keys))}, which topologies leaves out")
    for k, v in own.items():
        if not isinstance(v, dict) or "topology" in v or set(v) - set(REQUEST_KEYS):
            raise ToolError(f"by_topology's {k} is an object of what that type takes otherwise, of {[x for x in REQUEST_KEYS if x != 'topology']}")
    lost = sorted(set(given) - set().union(*(known[k] for k in keys)))
    if lost:
        raise ToolError(f"none of {keys} takes the device value {lost}; they take {sorted(set().union(*(known[k] for k in keys)))}")
    for table in {x.get("device_table") for x in (request, *own.values())} - {None}:
        _readable(ws, table)                                                    # a file outside the folders is refused once, for all
    rows = []
    for key in keys:
        part = _over({**request, "topology": key, "device": {k: v for k, v in given.items() if k in known[key]}}, own.get(key) or {})
        part = {k: {n: x for n, x in v.items() if x is not None} if isinstance(v, dict) and k != "fields" else v for k, v in part.items()}
        row = {"topology": key, "name": entries[key].name, "choose": entries[key].choose, "fits": True, "refusal": "",
               "not_taken": sorted(set(given) - known[key]), "figures": [], "note": ""}
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                supply = _supply(entries[key].implementation, part)
                part = resolve(ws, block_type, part)
                made = make(part)                                               # an interpolator's clock against the link's rate too
                if block_type == "DigitalCdr":
                    row["figures"] = _interpolator_rows(_circuit(block_type, entries[key].implementation, part))
                else:
                    seen = circuit_view(made, supply)
                    row["figures"], row["note"] = seen["figures"], seen["note"]
        except ToolError as e:
            row.update(fits=False, refusal=str(e))
        rows.append(row)
    return rows


def _supply(cls, request: dict) -> float | None:
    """The supply a comparison's power is at where the topology holds none: the one given, or the device table's."""
    from linkelf.devices import DeviceTableError, load_device_table

    given, table = request.get("device") or {}, request.get("device_table")
    if given.get("supply_v") is not None:
        return float(given["supply_v"])
    try:
        return None if table is None else float(load_device_table(table).value(request.get("device_class") or getattr(cls, "DEVICE_CLASS", "core"), "v_dd"))
    except (DeviceTableError, LookupError, OSError):
        return None

"""Device tables by name or by path.

The package ships its tables as data, ``linkelf/devices/tables/<name>.json``, read through :mod:`importlib.resources` so an
installed wheel serves them as a working copy does. :func:`device_tables` names them; :func:`load_device_table` loads one by its
name, or any table's file by its path, and checks it (:func:`linkelf.devices.checks.validate`).

The shipped tables are examples (``example_finfet``, ``example_planar``): figures from published sources where any were found and
stated guesses otherwise, not any process's data; and the micro-ring co-packaged design's own working figures (``oci_design_rx``,
``oci_design_ctle``, ``oci_design_tx``), the figures its rows held, kept as tables its design names. Real use extracts a table per
process, from that process's own models, and loads it by its path.
"""

from __future__ import annotations

import re
from importlib import resources
from pathlib import Path

from linkelf.devices.checks import NAME_PATTERN, validate
from linkelf.devices.table import DeviceTable, DeviceTableError, _read_json

__all__ = ["TABLES_DIR", "device_tables", "load_device_table"]

#: the shipped tables' folder in the package, under ``linkelf/devices``
TABLES_DIR = "tables"


def _shipped():
    """The shipped tables' folder, as :mod:`importlib.resources` serves it."""
    return resources.files("linkelf.devices").joinpath(TABLES_DIR)


def device_tables() -> tuple[str, ...]:
    """The names of the tables the package ships, sorted.

    Examples
    --------
    >>> device_tables()
    ('example_finfet', 'example_planar', 'oci_design_ctle', 'oci_design_rx', 'oci_design_tx')
    """
    return tuple(sorted(p.name.removesuffix(".json") for p in _shipped().iterdir() if p.name.endswith(".json")))


def load_device_table(name_or_path) -> DeviceTable:
    """A device table: a shipped one by its name, or a table's JSON file by its path; checked before it is given.

    A text that is a plain name (lower case, digits and underscores, no folder and no ``.json``) is a shipped table's name;
    anything else, or a :class:`~pathlib.Path`, is a file's path.

    Parameters
    ----------
    name_or_path : str or Path
        ``"example_finfet"``, say, or ``"tables/my_process.json"``.

    Returns
    -------
    DeviceTable

    Raises
    ------
    DeviceTableError
        A name the package does not ship (the shipped ones listed), a file that cannot be read or is not JSON, a table that is not
        valid (every problem listed), or a shipped table whose own name is not its file's.

    Examples
    --------
    >>> t = load_device_table("example_finfet")
    >>> t.class_names(), round(t.value("core", "omega_T") / 6.283185307179586e9)
    (('core', 'thick'), 250)
    """
    if isinstance(name_or_path, str) and re.fullmatch(NAME_PATTERN, name_or_path):
        names = device_tables()
        if name_or_path not in names:
            raise DeviceTableError(f"no shipped device table {name_or_path!r}; the shipped ones: {', '.join(names)} (give a file's "
                                   "path to load another)")
        data = _read_json(_shipped().joinpath(f"{name_or_path}.json").read_text(encoding="utf-8"))
        if data.get("name") != name_or_path:
            raise DeviceTableError(f"the shipped table {name_or_path}.json is named {data.get('name')!r} inside")
        return validate(data)
    if not isinstance(name_or_path, (str, Path)):
        raise TypeError(f"a device table is loaded by its name or its file's path, not by {type(name_or_path).__name__}")
    return validate(Path(name_or_path))

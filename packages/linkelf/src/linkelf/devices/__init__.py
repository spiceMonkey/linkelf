"""Device tables: the figures a technology gives its circuits, one table per technology, loaded by name.

A circuit built from its response needs a few numbers from the technology it is drawn in: a device's transit
frequency, its capacitance ratios, its noise coefficient, a switch's resistance per width, the supply. This package holds them
apart from everything else, so that another tool can write them and every circuit on a die reads the same ones. A transmitter and a
receiver may be built in different technologies, each side its own table; the circuits on one die share theirs. A design's profile
names them by rows (``tx_device_table``, ``rx_device_table``, and a circuit's own over its side's), and ``configure`` records each
table a run's circuits read, with its digest and provenance (the user guide's page on device tables).

- :mod:`~linkelf.devices.vocabulary`: the vocabulary of device figures (:class:`DeviceFigure`, :data:`DEVICE_FIGURES`), each
  figure's broad physical range (:data:`FIGURE_RANGES`), the figures that may differ for the p-channel device
  (:data:`P_CHANNEL_FIGURES`), and the physical constants; moved here from the circuit model library, which re-exports them;
- :mod:`~linkelf.devices.table`: :class:`DeviceTable`, a frozen table of :class:`TableFigure` by device class, with its accessors,
  its digest, its optional provenance block (where its figures were read, :data:`PROVENANCE_FIELDS`) and its JSON
  form; :class:`DeviceTableError` and :class:`MissingFigureError`;
- :mod:`~linkelf.devices.checks`: the published format, a JSON Schema the package ships (:func:`table_schema`), and the checks
  (:func:`validate`, :func:`table_problems`);
- :mod:`~linkelf.devices.loader`: :func:`load_device_table` by name or by path, and :func:`device_tables`, the shipped names.

The shipped tables, ``example_finfet`` and ``example_planar``, are examples: figures from published sources where any were found and
stated guesses otherwise, not any process's data. Beside them the micro-ring co-packaged design's own working figures
(``oci_design_rx``, ``oci_design_ctle``, ``oci_design_tx``), the figures its rows held, which its design names. Real use extracts a
table per process.

It imports nothing else of LinkElf: the circuits import it, never the reverse.

Examples
--------
>>> from linkelf.devices import load_device_table
>>> t = load_device_table("example_planar")
>>> t.value("core", "v_dd"), t.figure("core", "v_dd").unit
(0.9, 'V')
"""

from linkelf.devices.checks import SCHEMA_FILE, schema_from_vocabulary, table_problems, table_schema, validate
from linkelf.devices.loader import device_tables, load_device_table
from linkelf.devices.table import (POLARITIES, SOURCE_KINDS, TABLE_FORMAT, DeviceTable, DeviceTableError, MissingFigureError,
                                   TableFigure)
from linkelf.devices.vocabulary import (BOLTZMANN_J_PER_K, DEVICE_FIGURES, ELECTRON_CHARGE_C, FIGURE_RANGES, P_CHANNEL_FIGURES,
                                        PLANCK_J_S, PROVENANCE_FIELDS, PROVENANCE_RANGES, SPEED_OF_LIGHT_M_PER_S, DeviceFigure)

__all__ = ["DeviceTable", "TableFigure", "DeviceTableError", "MissingFigureError", "load_device_table", "device_tables", "validate",
           "table_problems", "table_schema", "schema_from_vocabulary", "DeviceFigure", "DEVICE_FIGURES", "FIGURE_RANGES",
           "P_CHANNEL_FIGURES", "PROVENANCE_FIELDS", "PROVENANCE_RANGES", "TABLE_FORMAT", "SOURCE_KINDS", "POLARITIES",
           "SCHEMA_FILE", "BOLTZMANN_J_PER_K", "ELECTRON_CHARGE_C", "PLANCK_J_S", "SPEED_OF_LIGHT_M_PER_S"]

"""The statistical engine: the channel operating margin of IEEE 802.3 Annex 93A and its figures, on LinkElf.

One engine: it follows the standard where the text specifies the computation, and LinkElf's documented choices
(``linkelf.core``) where the text leaves a step open. The entry is :func:`~linkelf.system.run.run_system`, which runs a configured
link here; :meth:`StatisticalEngine.run` takes a :class:`~linkelf.system.config.ConfiguredLink`, which it walks at the settings its
blocks hold (:mod:`~linkelf.engines.statistical.walk`, :mod:`~linkelf.engines.statistical.patterns`), or a :class:`SheetSetup`, a
config sheet's ranges as :func:`~linkelf.system.lower.lower` or :func:`sheet_setup` gives them, which it runs with an optimizer.
Modules, in flow order:

- :mod:`~linkelf.engines.statistical.setup`: the profile boundary (:class:`~linkelf.core.parameters.Parameters`, as a sheet fills them);
- :mod:`~linkelf.engines.statistical.chain`: reference-receiver filters and frequency-to-time;
- :mod:`~linkelf.engines.statistical.channels`: channel set, packages, TDR/ERL, FD figures, TD;
- :mod:`~linkelf.engines.statistical.search`: the equalizer search: its grid, what every candidate reuses, and the optimizer run;
- :mod:`~linkelf.engines.statistical.evaluate`: the search's numbers, shared by parts of a setting;
- :mod:`~linkelf.engines.statistical.objective`: the figure of merit as an objective, its bounds and its value;
- :mod:`~linkelf.engines.statistical.solvers`: the solvers by name, and what a run takes from its records;
- :mod:`~linkelf.engines.statistical.candidate`: one candidate setting through CTLE, Tx FFE,
  sampling instant, Rx FFE, DFE, noise and figure of merit;
- :mod:`~linkelf.engines.statistical.noise`: noise spectra, sigma terms and the final PDF;
- :mod:`~linkelf.engines.statistical.eye`: eye scan, eye width and VEO;
- :mod:`~linkelf.engines.statistical.report`: the chosen setting applied, the slicer margin, MLSE and the report;
- :mod:`~linkelf.engines.statistical.flow`: per package case, channels to the slicer margin;
- :mod:`~linkelf.engines.statistical.walk`: a configured link at the settings its blocks hold, by its pulse;
- :mod:`~linkelf.engines.statistical.patterns`: a link whose curves are not all linear, by its symbol patterns, and the
  labelled linearized screen;
- :mod:`~linkelf.engines.statistical.records`: what a package case produced (``keep_records``);
- :mod:`~linkelf.engines.statistical.engine`: :class:`StatisticalEngine`.
"""

from linkelf.engines.statistical.engine import VALIDATED_AGAINST, StatisticalEngine
from linkelf.engines.statistical.records import CaseRecord, EqualizerSetting
from linkelf.engines.statistical.setup import SheetSetup, sheet_setup

__all__ = ["StatisticalEngine", "SheetSetup", "sheet_setup", "CaseRecord", "EqualizerSetting", "VALIDATED_AGAINST"]

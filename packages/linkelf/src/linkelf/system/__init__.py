"""The system layer, above the engines: profiles become settings on a link, and an engine runs the result.

- :mod:`~linkelf.system.table`: the mapping table, where each parameter of a profile goes;
- :mod:`~linkelf.system.config`: :func:`~linkelf.system.config.configure`, which gives a
  :class:`~linkelf.system.config.ConfiguredLink`;
- :mod:`~linkelf.system.adapt`: :func:`~linkelf.system.adapt.between_runs`, an adapter stepped between runs;
- :mod:`~linkelf.system.reference`: :func:`~linkelf.system.reference.reference_link`, the link a standard's sheet describes;
- :mod:`~linkelf.system.lower`: :func:`~linkelf.system.lower.lower`, a configured link as a reference run's input;
- :mod:`~linkelf.system.run`: :func:`~linkelf.system.run.run_system`, the public entry: an engine runs a configured link, and a search
  happens only when an optimizer is passed;
- :mod:`~linkelf.system.tdecq`: :func:`~linkelf.system.tdecq.run_tdecq`, a builder: a transmitter's TDECQ through a
  profile's compliance channel and reference receiver, built from blocks;
- :mod:`~linkelf.system.tdec`: :func:`~linkelf.system.tdec.run_tdec`, a builder: an NRZ optical transmitter's TDEC and its interface's
  transmitter rows through a TDEC profile's reference receiver, and :func:`~linkelf.system.tdec.judge_sensitivity`, a receiver
  sensitivity against the limit the same profile sets;
- :mod:`~linkelf.system.tx_characterization`: :func:`~linkelf.system.tx_characterization.run_tx_characterization`, a builder: an
  electrical transmitter's linear fit, linearity, SNDR and jitter at its test point, against a profile's limits;
- :mod:`~linkelf.system.stressed_rx`: :func:`~linkelf.system.stressed_rx.calibrate_stressed_signal` and
  :func:`~linkelf.system.stressed_rx.run_stressed_receiver`, a builder: an optical PMD's stressed receiver conformance signal,
  calibrated by its clause, and the receiver under test judged at the clause's OMA by its BER or block error ratio; imported
  from its module, so that a statistical run's imports stay as they were;
- :mod:`~linkelf.system.optical_tx`: :func:`~linkelf.system.optical_tx.run_transmitter_checks`, a builder: an optical transmitter's
  transition time, the average launch power of its OFF state, its lane wavelength and its declared SMSR against a TDECQ profile's
  transmit table; imported from its module, as the stressed receiver's builder is;
- :mod:`~linkelf.system.build`: :func:`~linkelf.system.build.build_link`, the link a profile describes: a standard's sheet's
  reference link, a design its profile's builder builds (the reference designs, at their corners, and a design's transmitter for its
  transmitter's test), or a link the profile holds as data; :func:`~linkelf.system.run.run_system` runs a design's link against its
  target, its receiver found by its profile's own search;
- :mod:`~linkelf.system.link_analysis`: analyses of a configured link beyond its run, any link that has what each needs:
  :func:`~linkelf.system.link_analysis.optical_sensitivity`, an optical link's receiver sensitivity and power margin, and
  :func:`~linkelf.system.link_analysis.link_jitter_transfer` and :func:`~linkelf.system.link_analysis.link_jitter_tolerance`, its
  clock recovery's jitter transfer and tolerance in either engine, against the profile's mask;
- :mod:`~linkelf.system.compliance`: :func:`~linkelf.system.compliance.check_compliance`, the one compliance call: the tests a PMD's list
  names, run on what is under test, and its report; imported from its module, as the builders are.

Only this package may import both the engines and the profiles.
"""

from linkelf.system.adapt import BetweenRuns, between_runs
from linkelf.engines.base import NoSearch
from linkelf.system.config import ConfigRecord, ConfiguredLink, ConfigureError, at_settings, configure
from linkelf.system.lower import channel_files, lower, lowered_parameters
from linkelf.system.reference import (ChannelFiles, ChosenSettings, chosen_of_record, chosen_settings, packaged_channel, package_case_settings,
                                      package_scenarios, reference_link, sheet_parameters, sheet_rules, to_time_domain_settings)
from linkelf.system.run import ScenarioResult, SystemResult, run_system
from linkelf.system.build import build_link, build_options
from linkelf.system.link_analysis import JitterTransfer, link_jitter_tolerance, link_jitter_transfer, optical_sensitivity
from linkelf.system.table import SHEET_BINDINGS, READER_FIELDS, Binding, BindingTable, Role
from linkelf.system.tdec import TdecCheck, TdecRun, judge_sensitivity, rin_test_links, run_tdec
from linkelf.system.tdecq import TdecqRun, reference_receiver, run_tdecq, score_captures
from linkelf.system.tx_characterization import TxCharacterizationRun, characterize_captures, run_tx_characterization

__all__ = ["BetweenRuns", "Binding", "BindingTable", "SHEET_BINDINGS", "ChannelFiles", "ChosenSettings", "ConfigRecord", "ConfigureError",
           "ConfiguredLink", "NoSearch", "READER_FIELDS", "Role", "ScenarioResult", "SystemResult", "at_settings", "between_runs", "channel_files",
           "chosen_of_record", "chosen_settings", "packaged_channel", "configure", "lower", "lowered_parameters", "package_case_settings",
           "package_scenarios", "reference_link", "reference_receiver", "run_system", "run_tdecq", "score_captures", "sheet_parameters",
           "sheet_rules", "to_time_domain_settings", "TdecqRun", "TxCharacterizationRun", "characterize_captures",
           "run_tx_characterization", "build_link", "build_options", "optical_sensitivity", "JitterTransfer", "link_jitter_transfer",
           "link_jitter_tolerance", "TdecCheck", "TdecRun", "judge_sensitivity", "rin_test_links", "run_tdec"]

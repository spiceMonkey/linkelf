"""The statistical engine's input: a config sheet's parameters, the channel files and the run's overrides.

The engine reads :class:`~linkelf.core.parameters.Parameters`, and a config sheet is how they are filled:
:func:`linkelf.io.com_params.read_parameters` reads the sheet and :func:`linkelf.io.com_params.derive_parameters` adds
what follows from it (UI, sample interval, symbol power, filter cut-offs). :class:`SheetSetup` is that
boundary: everything downstream reads only ``setup.par``.

:func:`sheet_setup` takes the sheet's command line (``config_file, n_fext, n_next, files..., overrides``); the files
are opened relative to ``base_dir``.

Beside the sheet's parameters, a setup carries LinkElf's own run options: :attr:`SheetSetup.mmse_tap_limits`
chooses how the MMSE Rx FFE/DFE solve applies the tap limits (a choice of spec procedure). :attr:`SheetSetup.annex` names the annex whose
procedures the run follows where the standards differ, or it is inferred from the config
(:func:`linkelf.core.methods.infer_annex`). :func:`~linkelf.system.lower.lower` fills a setup from a configured link and gives it the
methods its profile selects (:attr:`SheetSetup.methods`) and what the link's configuration recorded (:attr:`SheetSetup.record`): an engine
reads no profile. The engine copies the options into ``par.run`` under the same names.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from linkelf._reference import ComQuirks, as_com_quirks
from linkelf.core.methods import (TEXT_SWITCHES, ANNEXES, TextSwitches, AnnexMethods, text_switches_default, annex_methods, as_text_switches,
                                infer_annex)
from linkelf.core.signal.dsp.taps import MMSE_TAP_LIMIT_METHODS
from linkelf.core.signal.ams.adc import AdcChain
from linkelf.core.parameters import Parameters, get_record, set_record
from linkelf.engines.statistical._records import truth, vec
from linkelf.io import com_params as CP

__all__ = ["SheetSetup", "sheet_setup", "SetupError", "MMSE_TAP_LIMITS", "ANNEXES"]

#: values of :attr:`SheetSetup.mmse_tap_limits` (the ``method`` of :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe`)
MMSE_TAP_LIMITS = MMSE_TAP_LIMIT_METHODS


class SetupError(ValueError):
    """A COM command line or parameter set the engine cannot run."""


@dataclass
class SheetSetup:
    """One run's input: parameters, controls, channel files and overrides.

    Attributes
    ----------
    par : Parameters
        The parameters, with the derived values of :func:`linkelf.io.com_params.derive_parameters`.
    config_file : str
        The config file as given.
    files : list of str
        Channel files as given: THRU, FEXT..., NEXT... (and the noise channel with ``PSDRXCAL``).
    n_fext, n_next : int
    base_dir : Path
        Directory the files and the config are opened relative to.
    overrides : dict
        ``mod_str<k>``: the text of each override applied (the results report them).
    mmse_tap_limits : {"sequential", "constrained"}, default "sequential"
        How the MMSE Rx FFE/DFE solve applies the tap limits (``method`` of
        :func:`linkelf.core.signal.dsp.taps.mmse_ffe_dfe`). ``"sequential"`` is the procedure IEEE 802.3dj
        Annex 178A specifies (unconstrained solve, clip the DFE taps, re-solve the FFE, clip it
        relative to the cursor, renormalise, recompute and clip the DFE taps): the standard's figure.
        ``"constrained"`` puts the limits inside the optimization, for design exploration: different,
        usually better taps and a higher margin, but not the standard's figure. A choice of spec procedure,
        not a verification switch.
    workers : int or None, default None
        Processes for the equalizer search (:func:`linkelf.engines.statistical.search.optimize`).
        None (auto): the environment variable ``LINKELF_WORKERS`` if set, else ``os.cpu_count()``
        capped at 8; 1 runs serially (no process pool). Any count gives a result bit-identical to the
        serial one (the parent replays the workers' traces in the serial order; the first candidate with
        the highest FOM wins). The pool uses the "spawn" start method on every platform;
        its workers run with one BLAS thread each. A local search (``LOCAL_SEARCH`` > 0) runs serially.
        Benches that run cases in parallel set ``LINKELF_WORKERS=1`` (no nested pools).
    annex : {"93A", "93A+ck", "178A"} or None, default None
        The annex whose procedures the engine follows where the standards differ: the
        FOM crosstalk model (worst phase per 93A-33/34, or spectral) and the DFE floating-bank
        placement (the search of :func:`linkelf.core.signal.dsp.taps.find_banks`, or 802.3ck 93A.1.6.1's greedy rule); see
        :mod:`linkelf.core.methods`. None infers it from the config (:func:`infer_annex`: an Rx FFE
        means 178A, DFE floating taps without one 93A+ck, else 93A); :attr:`resolved_annex` is the one
        used, recorded in the result's provenance. With :attr:`methods`, ``annex`` must be None or the same.
    methods : AnnexMethods or None, default None
        The methods a run's profile selected (:func:`linkelf.profiles.standard.profile_methods`), which replace the inference.
        None: :attr:`annex`'s, or those of the annex inferred.
    record : ConfigRecord or None, default None
        What a configured link recorded (:class:`~linkelf.system.config.ConfigRecord`), which the result's provenance copies.
    adc_chain : AdcChain or None, default None
        The ADC's range and the VGA (:class:`linkelf.core.signal.ams.adc.AdcChain`), from a configured link's
        profile. None: the clip rule per candidate with clipping not modelled, the only path the standard defines.
    adc_clipping_forced : bool, default False
        The profile asked for a clipping model and the run's verification switches turned it off: the standard defines none.
    text_switches : TextSwitches or None, default None
        Switches toward the text of Annex 178A where the engine differs from it (:class:`linkelf.core.methods.TextSwitches`, its
        subclauses in :data:`linkelf.core.methods.TEXT_SWITCHES`): on, the run follows the text there; off, the
        reference form. None, the default, takes the annex's (:attr:`resolved_text_switches`): for annex
        ``"178A"`` ``TextSwitches()``, every switch the text's way, the joint placement of the floating Rx FFE groups included
        (off, 2026-11-14); for ``"93A"`` and ``"93A+ck"`` every switch off. Given, it is
        taken as it is, whatever the annex.
        The engine copies the switches it takes to ``par.run.text_switches`` only when one is on.
    precoded : tuple, default ()
        The (block, stage name) pairs of the configured link that precode or decode
        (:func:`~linkelf.engines.statistical.walk.precoding_stages`), which :func:`~linkelf.system.lower.lower` copies. A sheet's
        parameters hold no precoding, so the run is that of the link with them off, as a walk takes them: its
        provenance warns as a walk does (:func:`~linkelf.engines.statistical.walk.precoding_warning`), and an objective that reads
        an error ratio is refused.
    """

    par: Parameters
    config_file: str
    files: list
    n_fext: int
    n_next: int
    base_dir: Path
    overrides: dict = field(default_factory=dict)
    mmse_tap_limits: str = "sequential"
    _quirks: ComQuirks = field(default_factory=ComQuirks)
    workers: int | None = None
    annex: str | None = None
    methods: AnnexMethods | None = None
    record: object = None
    adc_chain: AdcChain | None = None
    adc_clipping_forced: bool = False
    text_switches: TextSwitches | None = None
    precoded: tuple = ()

    def __post_init__(self):
        if self.annex is not None and self.annex not in ANNEXES:
            raise SetupError(f"annex must be None (infer) or one of {ANNEXES}, not {self.annex!r}")
        if self.methods is not None and self.annex is not None and self.annex != self.methods.annex:
            raise SetupError(f"annex={self.annex!r} contradicts the profile, which names {self.methods.annex!r}")
        if self.mmse_tap_limits not in MMSE_TAP_LIMITS:
            raise SetupError(f"mmse_tap_limits must be one of {MMSE_TAP_LIMITS}, not {self.mmse_tap_limits!r}")
        try:
            self._quirks = as_com_quirks(self._quirks)
        except ValueError as e:
            raise SetupError(str(e)) from e
        if self.workers is not None and int(self.workers) < 1:
            raise SetupError(f"workers must be None (auto) or at least 1, not {self.workers!r}")
        try:
            self.text_switches = as_text_switches(self.text_switches)  # None stays None: the annex's, resolved_text_switches
        except ValueError as e:
            raise SetupError(str(e)) from e

    @property
    def resolved_annex(self) -> str:
        """The annex of :attr:`methods`, else :attr:`annex`, else the one inferred from the parameters."""
        if self.methods is not None:
            return self.methods.annex
        return self.annex if self.annex is not None else infer_annex(self.par)

    @property
    def resolved_methods(self) -> AnnexMethods:
        """The methods of the run: :attr:`methods`, else the annex's (:attr:`resolved_annex`)."""
        return self.methods if self.methods is not None else annex_methods(self.resolved_annex)

    @property
    def resolved_text_switches(self) -> TextSwitches:
        """The switches toward the text of Annex 178A the run takes: :attr:`text_switches` when given, else the annex's
        (:func:`linkelf.core.methods.text_switches_default`), with the reference form of each switch whose
        id is on in the run's verification switches."""
        if self.text_switches is not None:
            return self.text_switches
        applied = set(self._quirks.applied_ids())
        reference = [name for name, s in TEXT_SWITCHES.items() if s.quirk in applied]
        return text_switches_default(self.resolved_methods, reference)

    @property
    def text_switches_origin(self) -> str:
        """How :attr:`resolved_text_switches` was chosen: ``"given"``, or ``"the annex's default"`` with the switches
        the run's verification switches turned back."""
        if self.text_switches is not None:
            return "given"
        if self.resolved_annex != "178A":
            return "the annex's default"
        default, taken = TextSwitches(), self.resolved_text_switches
        back = [n for n in default.applied() if not getattr(taken, n)]
        return "the annex's default" + (f"; the reference code's switches give the reference form of {', '.join(back)}" if back else "")

    @property
    def annex_inferred(self) -> bool:
        """True when neither a profile nor :attr:`annex` named the annex."""
        return self.annex is None and self.methods is None

    @property
    def annex_origin(self) -> str:
        """How the annex was chosen: ``"profile <name>"``, ``"given"`` or ``"inferred from the config; no
        profile given"`` (or ``"...; the profile names none"``)."""
        if self.methods is not None:
            return "profile " + "+".join(self.record.names if self.record is not None else ())
        if self.annex is not None:
            return "given"
        return "inferred from the config; " + ("no profile given" if self.record is None else "the profile names none")

    def path(self, name: str) -> Path:
        """``name`` resolved against :attr:`base_dir`."""
        p = Path(str(name).replace("\\", "/"))
        return p if p.is_absolute() else self.base_dir / p


_PATH_RE = re.compile(r"^\s*(param|OP)((?:\.[A-Za-z_]\w*)+)\s*$")


def _apply_override(par: Parameters, target: str, text) -> str:
    """Set what ``param.a.b`` or ``OP.a``, a command line's names, stand for; returns the override's text for the report."""
    m = _PATH_RE.match(str(target))
    if m is None:
        raise SetupError(f"Unsupported parameter override {target}")
    path = m.group(2).split(".")[1:]
    name = f"{m.group(1).lower()}.{path[0]}"
    value = get_record(par, name)
    missing = SetupError(f"Attempted override of a non-existing parameter {target}.")
    if value is None:
        raise missing
    node, key = None, path[0]
    if len(path) > 1:  # into a table of the sheet: on a copy, so what was read stays as it was
        if not isinstance(value, dict):
            raise missing
        node = dict(value)
        set_record(par, name, node)
        for key in path[1:-1]:
            if not isinstance(node.get(key), dict):
                raise missing
            node[key] = dict(node[key])
            node = node[key]
        key = path[-1]
        if key not in node:
            raise missing
        value = node[key]

    def put(new):
        if node is None:
            set_record(par, name, new)
        else:
            node[key] = new

    if isinstance(value, str):
        put(str(text))
        return f"{target} = '{text}';"
    try:
        put(CP.eval_numeric_text(str(text)) if isinstance(text, str) else text)
    except ValueError as e:
        raise SetupError(f'Error evaluating "{target} = {text};".') from e
    return f"{target} = {text};"


def sheet_setup(*args, base_dir: str | Path | None = None, mmse_tap_limits: str = "sequential",
              _quirks=None, workers: int | None = None, annex: str | None = None, text_switches=None) -> SheetSetup:
    """A run's input from a sheet's command line.

    Parameters
    ----------
    *args
        ``[keyword,] config_file, n_fext, n_next, thru, fext..., next...[, noise]``
        followed by override pairs ``"param.<name>", value`` or ``"OP.<name>", value``.
    base_dir : str or Path, optional
        Directory relative file names are opened from (default: the current directory).
    mmse_tap_limits : {"sequential", "constrained"}, default "sequential"
        See :attr:`SheetSetup.mmse_tap_limits`.
    workers : int or None, default None
        Processes for the equalizer search (:attr:`SheetSetup.workers`): None auto, 1 serial.
    annex : {"93A", "93A+ck", "178A"} or None, default None
        See :attr:`SheetSetup.annex` (None: inferred from the config).
    text_switches : None, "all", iterable of str or TextSwitches, optional
        Switches toward the text of Annex 178A (:attr:`SheetSetup.text_switches`, :func:`linkelf.core.methods.as_text_switches`): None
        (default) takes the annex's (for annex ``"178A"`` every switch the text's way, the joint
        placement of the floating Rx FFE groups included; every switch off for any other annex); ``"all"`` every switch; names those switches only; an
        :class:`~linkelf.core.methods.TextSwitches` as it is (``TextSwitches(rx_ffe_banks_joint=False)``: the groups placed one at a
        time, the other seven the text's way).

    Returns
    -------
    SheetSetup

    Raises
    ------
    SetupError
        Missing counts or files, an unknown override, an interactive-only request, or an unknown
        ``mmse_tap_limits``, worker count, annex or switch of ``text_switches``.
    """
    if workers is not None and int(workers) < 1:
        raise SetupError(f"workers must be None (auto) or at least 1, not {workers!r}")
    if mmse_tap_limits not in MMSE_TAP_LIMITS:
        raise SetupError(f"mmse_tap_limits must be one of {MMSE_TAP_LIMITS}, not {mmse_tap_limits!r}")
    if annex is not None and annex not in ANNEXES:
        raise SetupError(f"annex must be None (infer) or one of {ANNEXES}, not {annex!r}")
    try:
        quirk_set = as_com_quirks(_quirks)
        switches = as_text_switches(text_switches)
    except ValueError as e:
        raise SetupError(str(e)) from e
    base = Path.cwd() if base_dir is None else Path(base_dir)
    a = CP.parse_com_arguments(*args)
    if a.config_file in (None, ""):
        raise SetupError("a config file is required")
    op0 = {"TESTING": 0, "TDMODE": a.td_mode, "GET_FD": a.get_fd, "CONFIG2MAT_ONLY": a.config_to_mat_only}
    cfg = Path(str(a.config_file))
    cfg_path = cfg if cfg.is_absolute() else base / cfg
    par = CP.read_parameters(cfg_path, op0)
    par.display.save_keyword_file = 0
    tfx1 = float(vec(par.report.tfx_ns)[0])
    erl_package = tfx1 == -1 and truth(par.report.erl_only) and par.report.erl == 2
    n_fext, n_next = a.n_fext, a.n_next
    if n_fext is None:
        if truth(par.calibration.rx) or erl_package:
            n_fext = 1
        elif truth(par.report.erl_only):
            n_fext = 0
        else:
            raise SetupError("the number of FEXT channels is required")
    if n_next is None:
        if erl_package or truth(par.calibration.rx) or truth(par.report.erl_only):
            n_next = 0
        else:
            raise SetupError("the number of NEXT channels is required")
    n_fext = int(float(n_fext))
    n_next = int(float(n_next))
    par.file.n_next, par.file.n_fext = float(n_next), float(n_fext)
    par.file.n_files = float(n_fext + n_next + 1 + (1 if truth(par.calibration.psd) else 0))
    files = list(a.files)
    overrides = {}
    if files:
        if "EXTERNAL_IR" in str(files[0]).upper():
            raise SetupError("External IR mode is no longer supported")
        if truth(par.file.td_input):
            par.file.get_fd = False
        if len(files) < n_fext + n_next + 1:
            raise SetupError("files must include next + fext + a thru")
        extra = files[n_fext + n_next + 1:]  # COM reads pairs from here (a PSDRXCAL noise file is unpaired)
        for k in range(0, (len(extra) // 2) * 2, 2):
            text = _apply_override(par, extra[k], extra[k + 1])
            overrides[f"mod_str{k + 1}"] = f'"{text}"' if "," in text else text
    return SheetSetup(CP.derive_parameters(par), str(a.config_file), files, n_fext, n_next, base, overrides, mmse_tap_limits, quirk_set,
                    workers, annex, text_switches=switches)

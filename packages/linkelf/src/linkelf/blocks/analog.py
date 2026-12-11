"""Basic analog blocks: first versions, meant to be refined later.

Each block is the simplest honest model of what it names, and its docstring says what is left out
under "Not modelled". Each runs as a discrete filter on the engine grid
(:class:`~linkelf.blocks.linear.RationalFilter`, bilinear transform), so its linear view is the
frequency response of its process view.

- :class:`Tia`: transimpedance amplifier, current in, voltage out, with input-referred current noise
  declared;
- :class:`TxDriver`: transmitter output stage, a gain and one pole, with an optional level mismatch;
- :class:`Ctle`: the CTLE family of :func:`~linkelf.core.signal.analog.filters.ctle_zpk` with its settings as knobs.

Each can instead be built from a measurement, with ``sparams=``: it then offers a two-port view, and with
``ports=4`` a four-port view, and joins the adjacent network section
(:class:`~linkelf.blocks.network.SparamsOption`).
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field
from typing import NamedTuple

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.operators.filters import Zpk, allpole_zpk, bessel_thomson_3db_zpk, sos_chunk, zpk_response
from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.operators.sampled_filters import sos_df2_chunk, sos_df2_switch, sos_response
from linkelf.core.signal.sources.stimulus import hold_upsample, rlm_levels, symbol_levels
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.base import Knob, LinearView, ProcessResult
from linkelf.blocks.linear import RationalFilter, _same_kind
from linkelf.blocks.network import SparamsOption
from linkelf.blocks.stages import Filter, Source

__all__ = ["Tia", "TxDriver", "CtleStage", "Ctle", "CTLE_DISCRETIZATIONS"]


def _single_pole(gain, bandwidth_hz, timebase: TimeBase) -> Zpk:
    """gain / (1 + s / w_p), w_p = 2 pi ``bandwidth_hz``, which must lie below the grid's Nyquist frequency."""
    if not 0 < bandwidth_hz < 0.5 / timebase.dt_s:
        raise ValueError(f"bandwidth_hz must be between 0 and fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    pole = allpole_zpk((1.0, 1.0), bandwidth_hz)
    return pole._replace(gain=float(gain) * pole.gain)


#: a driver's response forms (:class:`TxDriver`'s ``response``)
_DRIVER_RESPONSES = ("pole", "bessel-thomson")


def _driver_response(gain, bandwidth_hz, timebase: TimeBase, response: str, order: int) -> Zpk:
    """A driver's analog response at its -3 dB ``bandwidth_hz``: one pole, or a Bessel-Thomson of ``order``."""
    if response == "pole":
        return _single_pole(gain, bandwidth_hz, timebase)
    if not 0 < bandwidth_hz < 0.5 / timebase.dt_s:
        raise ValueError(f"bandwidth_hz must be between 0 and fs / 2 = {0.5 / timebase.dt_s:g} Hz")
    bt = bessel_thomson_3db_zpk(bandwidth_hz, int(order))
    return bt._replace(gain=float(gain) * bt.gain)


@dataclass
class Tia(SparamsOption):
    """Transimpedance amplifier: a gain ``z_t_ohm`` and one pole.

    Z_T(s) = z_t_ohm / (1 + s / (2 pi bandwidth_hz)), in V/A.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    z_t_ohm : float
        Transimpedance at DC, in ohms (V/A).
    bandwidth_hz : float or None
        The pole, the -3 dB frequency of the analog response. None: no pole, a flat transimpedance, as the O/E converter
        of a reference receiver whose response a filter after it gives (:mod:`linkelf.system.tdecq`).
    noise_a_per_rthz : float, default 0
        Input-referred current noise density in A/sqrt(Hz), flat.
    sparams : path or two-port block, optional
        A measurement of the block. It then offers the two-port view and only that one, joins the adjacent
        section, and needs neither ``z_t_ohm`` nor ``bandwidth_hz`` (:class:`~linkelf.blocks.network.SparamsOption`).
        A measured TIA has wave ports: what drives it is a section's source, in V or in A.
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    input_port : RxPort, optional
        The input a section ending at this block sees, normally with ``sense="current"``. Used only when a section
        ends here.

    Notes
    -----
    Process view: a ``"waveform"`` chunk of unit ``"A"`` in, unit ``"V"`` out; any other unit is an
    error, so a voltage cannot reach the input by mistake. It is noiseless: the noise is a declaration,
    which configure places as for every block, on the output of the TIA and shaped
    by |Z_T|^2, and every engine then takes::

        configure(link, profile, noise=NS.NoiseSet(blocks=(tia.block_noise(),)),
                  noise_options={"transfers": {tia.name: tia.transfer}})

    Without that declaration ``noise_a_per_rthz`` reaches no run, and every run says so in its warnings (a walk, the pattern path and
    the linearized screen, and a time-domain run).

    Linear view: h = Z_T (the discretized filter, what the process view does), with the same noise
    referred to the output as one voltage source. ``noise`` stays empty, so the placed noise is not
    declared twice in a link.

    Not modelled: the frequency shape of real TIA noise (1/f, the f^2 rise of the input-referred
    density), shot noise, noise from the feedback resistor as its own source, input capacitance and
    source impedance (the bandwidth is given, not derived), a second pole and peaking, output swing
    limits and compression, and DC offset.

    A negative ``z_t_ohm`` is taken as given: it inverts the link after the photodiode, so the received levels fall as the symbol
    rises (how each engine takes an inverting link is on the :class:`~linkelf.blocks.receiver.DecisionFeedback` block's
    page).

    Its domain is A in and V out, so a link refuses a block that gives V before it when the link is built. What drives
    it is a network section closed by an :class:`~linkelf.blocks.network.RxPort` with ``sense="current"``, whose output
    is in A, or a :class:`~linkelf.blocks.optical.Photodetector`.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tia = Tia("tia", tb, z_t_ohm=1e3, bandwidth_hz=40e9, noise_a_per_rthz=12e-12)
    >>> round(float(abs(tia.z_t(0.0))), 6)
    1000.0
    >>> [d.source_id for d in tia.block_noise().resolve([0.0, 1e9], 1e9)[0]]
    ['tia.input_noise']
    """

    name: str
    timebase: TimeBase
    z_t_ohm: float | None = None
    bandwidth_hz: float | None = None
    noise_a_per_rthz: float = 0.0
    noise: tuple = field(default=(), init=False)
    views = frozenset({"linear", "process"})
    noise_dependent = False
    input_domain = "A"
    KNOBS = (Knob("z_t_ohm", "value", "ohm"), Knob("bandwidth_hz", "value", "Hz"),
             Knob("noise_a_per_rthz", "value", "A/rtHz"))
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    input_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)

    def __post_init__(self):
        if self.sparams is not None:
            if self.noise_a_per_rthz:
                raise ValueError(f"{self.name}: a network section realizes no noise; declare it at the block after it")
            self._take_sparams()
            self.filter = None
            return
        self._no_sparams_options()
        if self.z_t_ohm is None:
            raise ValueError(f"{self.name}: give z_t_ohm (and bandwidth_hz), or sparams")
        flat = Zpk(np.zeros(0), np.zeros(0), float(self.z_t_ohm))
        self.filter = RationalFilter(self.name, flat if self.bandwidth_hz is None else
                                     _single_pole(self.z_t_ohm, self.bandwidth_hz, self.timebase), self.timebase)

    def z_t(self, f_hz) -> np.ndarray:
        """The transimpedance at ``f_hz`` in V/A: the response of the process view."""
        return sos_response(self.filter.sos, f_hz, 1 / self.timebase.dt_s)

    @property
    def transfer(self) -> NS.Transfer:
        """The block's transfer, current to voltage, for :func:`~linkelf.core.noise.declarations.refer` and
        the ``transfers`` of :func:`~linkelf.blocks.noise.place_noise`."""
        return NS.Transfer(self.z_t, "current", "voltage")

    def block_noise(self) -> NS.BlockNoise:
        """The block's noise as a declaration: input-referred current, flat."""
        return NS.BlockNoise(self.name, self.transfer, input=NS.NoiseDeclaration(
            f"{self.name}.input_noise", "current", NS.FlatDensity(float(self.noise_a_per_rthz) ** 2),
            NS.Node(self.name, "input"), referred="input"))

    def no_through(self) -> str:
        return "it turns a current into a voltage"

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        return (Source("noise", declares=(self.block_noise(),)),            # placed in the link by the run
                Filter("response", self.forward, form=self.filter.zpk, h=self._h), self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        lv = self.filter.linear(f_hz)
        sources = ()
        if self.noise_a_per_rthz:
            nyquist = 0.5 / self.timebase.dt_s
            out = NS.refer(self.block_noise().input, self.transfer, f_hz, nyquist)
            sources = (NS.to_noise_source(out, f_hz, nyquist),)
        return LinearView(f_hz=f_hz, h=lv.h, noise=sources, note=f"V/A; {lv.note}")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return self.filter.init_state(timebase, rng)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.unit != "A":
            raise ValueError(f"{self.name} takes a current (unit 'A'), not unit {chunk.unit!r}")
        r = self.filter.forward(chunk, state, settings)
        return dataclasses.replace(r, out=dataclasses.replace(r.out, unit="V"))


@dataclass
class TxDriver(SparamsOption):
    """Transmitter output stage: a gain and one pole (or a Bessel-Thomson response), on PAM symbols or on a waveform.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    bandwidth_hz : float
        The -3 dB frequency of the analog response: the pole's, or the Bessel-Thomson's with ``response="bessel-thomson"``.
    gain : float, default 1
        ``kind="symbols"``: the output swing, the peak level in V, so the outer levels are at +-gain
        (peak to peak 2 gain). ``kind="waveform"``: the gain in V/V; a negative one, an inverting stage, is taken as given.
    kind : {"symbols", "waveform"}, default "symbols"
        ``"symbols"``: the first block of a link. It takes a ``"symbols"`` chunk and holds each
        level for the UI. ``"waveform"``: it follows a :class:`~linkelf.blocks.transmitter.PamTransmitter`
        (which then owns the Tx FFE, noise and jitter) and takes a ``"waveform"`` chunk.
    n_levels : int, default 4
        ``kind="symbols"`` only.
    rlm : float, default 1
        Level separation mismatch ratio on the PAM levels (:func:`~linkelf.core.signal.sources.stimulus.rlm_levels`,
        PAM4), ``kind="symbols"`` only: a waveform carries no levels to move.
    rlm_direction : {"inner-in", "inner-out"}, default "inner-in"
        Where the mismatch moves the inner levels: towards the middle, or towards the outer levels (the
        direction of a compressing driver). Both give the same R_LM. The default is provisional, as
        :func:`~linkelf.core.signal.sources.stimulus.rlm_levels` says.
    sparams : path or two-port block, optional
        A measurement of the block, with ``kind="waveform"`` behind a transmitter, because symbols are not waves.
        It then offers the two-port view and only that one, joins the adjacent section, and needs no
        ``bandwidth_hz`` (:class:`~linkelf.blocks.network.SparamsOption`).
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    output_port : TxPort, optional
        The source a section starting after this block sees: its output impedance and whether it is Thevenin
        or Norton. Used only when a section starts here.
    response : {"pole", "bessel-thomson"}, default "pole", keyword only
        The analog response's form at ``bandwidth_hz``: one pole, as before, or a Bessel-Thomson low-pass of
        ``response_order`` set by its -3 dB frequency (:func:`~linkelf.core.operators.filters.bessel_thomson_3db_zpk`), the
        maximally flat delay a linear driver's response is often modelled by. Another name is refused, with a
        ValueError, as an order below 1 is.
    response_order : int, default 4, keyword only
        The Bessel-Thomson's order, with ``response="bessel-thomson"``.

    Notes
    -----
    Linear view: h = gain / (1 + j f / bandwidth_hz), or gain times the Bessel-Thomson, as the discretized filter (the bilinear
    transform); for ``kind="symbols"`` also the hold, so the input is one level per UI, as for
    :class:`~linkelf.blocks.transmitter.PamTransmitter`. With ``rlm != 1`` the block is not linear in
    the signal and it offers the process view only (the statistical engine keeps R_LM as its A_s).

    **Compression** goes in the block's curve slot, on its output (:meth:`~linkelf.blocks.base.Block.with_curve`): a tanh fitted to
    the 1 dB point or the intercept (:meth:`TransferCurve.compression <linkelf.blocks.stages.TransferCurve.compression>`), or to a
    data sheet's total harmonic distortion at full swing (:meth:`TransferCurve.compression_from_thd
    <linkelf.blocks.stages.TransferCurve.compression_from_thd>`). With a curve that is not linear the statistical engine takes the
    link by its patterns.

    Not modelled: anything else a driver does. No Tx FFE, noise or jitter of its own (they stay in
    ``PamTransmitter``), no asymmetric mismatch (ES_1 != ES_2) or level skew (R_LM moves the PAM levels, it is not a transfer
    curve), no rise-fall asymmetry. Without ``output_port`` or ``sparams``, no output impedance and no back-reflection.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> tx = TxDriver("tx", tb, bandwidth_hz=60e9, gain=0.4)
    >>> r = tx.process(Chunk(np.array([3, 0]), 5, tb, "symbols", ""), tx.init_state(tb, None))
    >>> r.out.start, r.out.n, r.out.unit
    (80, 32, 'V')
    >>> sorted(TxDriver("tx", tb, bandwidth_hz=60e9, rlm=0.95).views)
    ['process']
    >>> bt = TxDriver("drv", tb, bandwidth_hz=45e9, kind="waveform", response="bessel-thomson")
    >>> (z,) = bt.filter.zpk                                                       # the analog response, one Zpk
    >>> round(float(20 * np.log10(abs(zpk_response(45e9, z)))), 4), len(z.poles_rad_s)
    (-3.0103, 4)
    """

    name: str
    timebase: TimeBase
    bandwidth_hz: float | None = None
    gain: float = 1.0
    kind: str = "symbols"
    n_levels: int = 4
    rlm: float = 1.0
    rlm_direction: str = "inner-in"
    noise: tuple = ()
    noise_dependent = False
    KNOBS = (Knob("gain", "value"), Knob("bandwidth_hz", "value", "Hz"), Knob("rlm", "value"))
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    output_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)
    response: str = field(default="pole", kw_only=True)
    response_order: int = field(default=4, kw_only=True)

    def __post_init__(self):
        if self.kind not in ("symbols", "waveform"):
            raise ValueError('kind must be "symbols" or "waveform"')
        if self.response not in _DRIVER_RESPONSES:
            raise ValueError(f"{self.name}: response is one of {_DRIVER_RESPONSES}, not {self.response!r}")
        if self.response == "bessel-thomson" and int(self.response_order) < 1:
            raise ValueError(f"{self.name}: a Bessel-Thomson response's order is 1 or more, not {self.response_order!r}")
        if self.kind == "waveform" and self.rlm != 1:
            raise ValueError(f"{self.name}: a level mismatch needs the PAM levels, kind='symbols'")
        rlm_levels(self.n_levels, self.rlm, rlm_direction=self.rlm_direction)     # checks the mismatch
        if self.sparams is not None:
            if self.kind != "waveform":
                raise ValueError(f"{self.name}: a measured driver takes a waveform, kind='waveform' behind a "
                                 "transmitter: symbols are not waves")
            self._take_sparams()
            self.filter = None
            return
        self._no_sparams_options()
        if self.bandwidth_hz is None:
            raise ValueError(f"{self.name}: give bandwidth_hz, or sparams")
        self.views = frozenset({"linear", "process"} if self.rlm == 1 else {"process"})
        self.filter = RationalFilter(self.name, _driver_response(self.gain, self.bandwidth_hz, self.timebase, self.response,
                                                                 self.response_order), self.timebase)

    @property
    def input_kinds(self):
        return frozenset({self.kind})

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        symbols = (Source("symbols", what="symbols"),) if self.kind == "symbols" else ()
        return (*symbols, Filter("response", self.forward, form=self.filter.zpk, h=self._h if self.rlm == 1 else None),
                self.curve_stage())

    def _linear(self, f_hz) -> LinearView:
        if self.rlm != 1:
            raise NotImplementedError(f"{self.name}: with a level mismatch it is not linear in the signal")
        f_hz = np.asarray(f_hz, dtype=float)
        lv = self.filter.linear(f_hz)
        if self.kind == "waveform":
            return dataclasses.replace(lv, noise=self.noise)
        n = np.arange(self.timebase.samples_per_ui)
        hold = np.exp(-2j * np.pi * f_hz[..., None] * n * self.timebase.dt_s).sum(axis=-1)
        return LinearView(f_hz=f_hz, h=hold * lv.h, noise=self.noise,
                          note=f"per-symbol response: input is one level per UI at the symbol rate; {lv.note}")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        return self.filter.init_state(timebase, rng)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != self.kind:
            raise ValueError(f"{self.name} takes a {self.kind} chunk, not {chunk.kind}")
        if self.kind == "waveform":
            return self.filter.forward(chunk, state, settings)
        m = self.timebase.samples_per_ui
        levels = symbol_levels(np.asarray(chunk.values, dtype=np.int64), self.n_levels, rlm=self.rlm,
                               rlm_direction=self.rlm_direction)
        y, state = sos_chunk(self.filter.sos, hold_upsample(levels, m), state)
        return ProcessResult(out=Chunk(y, chunk.start * m, self.timebase, "waveform", "V"), state=state,
                             consumed=chunk.n)


class CtleStage(NamedTuple):
    """One stage of a CTLE, the arguments of :func:`~linkelf.core.signal.analog.filters.ctle_zpk`: each field is one
    value, or one value per setting (a table), and a one-value field holds for every setting.
    ``(f_z, f_p1, f_p2, g_dc_db)`` tuples of
    :func:`linkelf.engines.statistical.chain.ctle_settings` have this form."""

    f_zero_hz: object
    f_pole1_hz: object
    f_pole2_hz: object = np.inf
    dc_gain_db: object = 0.0


def _n_settings(stage: CtleStage) -> int:
    return max(np.size(v) for v in stage)


def _setting(stage: CtleStage, i: int) -> tuple:
    n = _n_settings(stage)
    if not 0 <= i < n:
        raise ValueError(f"setting index {i} is outside 0 .. {n - 1}")
    return tuple(float(np.broadcast_to(np.asarray(v, dtype=float).ravel(), (n,))[i]) for v in stage)


#: values of :attr:`Ctle.discretization`
CTLE_DISCRETIZATIONS = ("prewarp", "bilinear")


@dataclass
class Ctle(SparamsOption):
    """The CTLE family with its settings as knobs: a thin wrapper over :func:`~linkelf.core.signal.analog.filters.ctle_zpk`
    and :class:`~linkelf.blocks.linear.RationalFilter`.

    One stage is H(s) = (g + s / w_z) / ((1 + s / w_p1) (1 + s / w_p2)), g = 10^(dc_gain_db / 20): the main
    stage and, with ``shelf``, the low-frequency stage of IEEE 802.3 Eq. (93A-22), in cascade. The transfer
    function is the one the statistical engine uses: ``ctle_zpk`` of the selected setting, nothing added.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    main : CtleStage
        The main stage; a value or a table per field.
    shelf : CtleStage, optional
        The low-frequency stage. CL120d: ``CtleStage(f_lf, f_lf, np.inf, g_dc2)``, the table of g_DC2 with
        its own ``shelf_index``. CL120e: ``CtleStage(f_hp_z, f_hp_p)``, a table that moves with ``index``.
        None: CL93, the main stage alone.
    index : int, default 0
        Setting of the main stage, 0-based (:func:`~linkelf.engines.statistical.chain.ctle_settings`
        counts from 1).
    shelf_index : int, optional
        Setting of the shelf; None: the same as ``index``, or its only setting.
    bypass : bool, default False
        A through (h = 1): the loop's Off mode.
    setting_input : bool, default False
        The main stage's setting comes from a Live :class:`~linkelf.engines.adapters.CtleAdaptation`, routed by the
        engine in closed-loop mode as ``SettingUpdate("setting", indices, apply_at_symbol=first_ui)``, one index
        per UI; UI k covers the waveform samples from ``k M + ui0_sample``. The block holds back input it has no
        setting for and emits it when the setting arrives, as a timed sampler does. ``index`` is the first
        setting.
    ui0_sample : int, optional
        Default: the engine sets it to the sampling instant of UI 0, so a setting decided from a sample acts
        after that sample in simulated time.
    sparams : path, two-port block, or dict of them, optional
        A measurement of the block. It then offers the two-port view and only that one, joins the adjacent
        section, and needs no ``main`` (:class:`~linkelf.blocks.network.SparamsOption`). A CTLE has knobs, so this
        is a table of one measurement per setting: ``{index: file}``, or ``{(index, shelf_index): file}`` when
        ``shelf_index`` is set. A single measurement is the table of the present setting. :meth:`with_setting`
        moves along the table; the section is cascaded with the setting it finds when it is built, and a setting
        the table does not have is an error. ``setting_input`` is refused in a section, because a Live change would
        need the section cascaded again during the run.
    ports : {2, 4}, optional
        With ``sparams``: 4 reads both modes of a file, so the block joins a 4-port section. Default: 2 for a file,
        and what a block given in ``sparams`` holds.
    port_order : sequence of int or dict, optional
        With ``sparams``: which port of a file is which pin, as in :class:`~linkelf.blocks.network.TouchstoneNetwork`.
        Blocks already read keep their own.
    input_port : RxPort, optional
        The input a section ending at this block sees. Used only when a section ends here.
    discretization : {"prewarp", "bilinear"}, default "prewarp"
        How the analog stages become discrete sections (:func:`~linkelf.core.operators.sampled_filters.discretize_zpk`):
        ``"prewarp"``, the bilinear transform prewarped at half the symbol rate, f_b / 2, where the response is then exact;
        ``"bilinear"``, the plain bilinear transform, the form before it, whose frequency
        axis is warped by f_a = (f_s / pi) tan(pi f / f_s) (the CTLE's response at f_b / 2 read at 1.0008 f_b / 2 at 32
        samples per UI, 1.013 at 8). A grid of one sample per UI takes ``"bilinear"``: f_b / 2 is not below
        its Nyquist frequency.

    Notes
    -----
    Settings are by index (the fields above) or by value (:meth:`with_setting`). In this family the DC gain
    g_DC *is* the peaking knob: it lowers DC and leaves the high-frequency gain alone, so there are not
    two independent knobs per stage. :attr:`peaking_db` reads the peaking of a setting, and
    :meth:`with_setting` can pick a setting by it. A flat gain is the VGA's job.

    The linear view is the discretized filter (``discretization``), what the process view does.

    A setting that changes during a run keeps the filter's state (:func:`~linkelf.core.operators.sampled_filters.sos_df2_chunk`):
    where the poles stay, as they do when only g_DC moves, the output steps at once onto what the new setting
    gives on the same input, and nothing rings. The step itself is the physical glitch. A real circuit's step
    has a settling time of its own, which is not modelled.

    Not modelled: the CTLE's noise, and its output swing limits and compression. Real silicon's pole and zero
    movement with the setting is there only if the table says so.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
    >>> c = Ctle("ctle", tb, CtleStage(10.625e9, 26.5625e9, 53.125e9, (-9.0, -6.0, -3.0, 0.0)), index=1)
    >>> c.dc_gain_db, c.with_setting(index=3).dc_gain_db, c.with_setting(dc_gain_db=-9.0).index
    (-6.0, 0.0, 0)
    >>> bool(c.with_setting(index=0).peaking_db > c.peaking_db > c.with_setting(index=3).peaking_db)
    True
    >>> c.with_setting(bypass=True).linear([1e9]).h.tolist()
    [(1+0j)]
    """

    name: str
    timebase: TimeBase
    main: CtleStage | None = None
    shelf: CtleStage | None = None
    index: int = 0
    shelf_index: int | None = None
    setting_input: bool = False
    ui0_sample: int | None = None
    noise: tuple = ()
    views = frozenset({"linear", "process"})
    noise_dependent = False
    KNOBS = (Knob("index", "index"), Knob("shelf_index", "index"))
    observables = frozenset({"setting"})
    filter: RationalFilter = field(init=False, repr=False)
    sparams: object = None
    input_port: object = None
    ports: int | None = field(default=None, kw_only=True)
    port_order: object = field(default=None, kw_only=True)
    discretization: str = field(default="prewarp", kw_only=True)

    def __post_init__(self):
        if self.discretization not in CTLE_DISCRETIZATIONS:
            raise ValueError(f"{self.name}: discretization must be one of {CTLE_DISCRETIZATIONS}, not {self.discretization!r}")
        if self.sparams is not None:
            self._take_sparams(self.sparams_setting())
            self.filter = None
            return
        self._no_sparams_options()
        if self.main is None:
            raise ValueError(f"{self.name}: give main, or sparams")
        self.main = CtleStage(*self.main)
        stages = [ctle_zpk(*_setting(self.main, self.index))]
        if self.shelf is not None:
            self.shelf = CtleStage(*self.shelf)
            j = self.shelf_index
            if j is None:
                j = self.index if _n_settings(self.shelf) > 1 else 0
            stages.append(ctle_zpk(*_setting(self.shelf, j)))
        f_match = 0.5 / self.timebase.ui_s                                       # f_b / 2
        if self.discretization == "prewarp" and f_match < 0.5 / self.timebase.dt_s * (1 - 1e-9):
            self.filter = RationalFilter(self.name, stages, self.timebase, discretization="prewarp", f_match_hz=f_match)
        else:
            self.filter = RationalFilter(self.name, stages, self.timebase)

    def sparams_setting(self):
        return self.index if self.shelf_index is None else (self.index, self.shelf_index)

    @property
    def n_settings(self) -> int:
        """Settings of the main stage; measured, the entries of its table."""
        return len(self.sparams) if self.sparams is not None else _n_settings(self.main)

    @property
    def dc_gain_db(self) -> float:
        """g_DC of the selected setting."""
        return _setting(self.main, self.index)[3]

    @property
    def peaking_db(self) -> float:
        """Largest gain over 0 to f_baud against the DC gain, in dB, of the analog response (0 when bypassed)."""
        if self.bypass:
            return 0.0
        f_baud = 1 / self.timebase.ui_s
        f = np.r_[0.0, np.geomspace(1e-4, 1.0, 801) * f_baud]
        mag = np.abs(np.prod([zpk_response(f, z) for z in self.filter.zpk], axis=0))
        return float(20 * np.log10(np.max(mag) / mag[0]))

    def with_setting(self, *, index=None, shelf_index=None, dc_gain_db=None, shelf_dc_gain_db=None, peaking_db=None,
                     bypass=None) -> "Ctle":
        """The same CTLE at another setting, by index or by value.

        Parameters
        ----------
        index, shelf_index : int, optional
            The setting.
        dc_gain_db, shelf_dc_gain_db : float, optional
            By value: the entry of the stage's table with this g_DC (or g_DC2), an error if it has none. A
            stage with a single value takes the new value as it is, so it is a continuous knob.
        peaking_db : float, optional
            The main stage's setting whose :attr:`peaking_db` is nearest; needs a table.
        bypass : bool, optional

        Returns
        -------
        Ctle
            A new block; this one does not change.
        """
        changes = {k: v for k, v in (("index", index), ("shelf_index", shelf_index), ("bypass", bypass))
                   if v is not None}
        if peaking_db is not None:
            n = _n_settings(self.main)
            if n == 1:
                raise ValueError(f"{self.name}: peaking is chosen from a table of settings, and this one has one entry")
            live = dataclasses.replace(self, bypass=False)
            got = [dataclasses.replace(live, index=i).peaking_db for i in range(n)]
            changes["index"] = int(np.argmin(np.abs(np.asarray(got) - peaking_db)))
        if dc_gain_db is not None:
            changes.update(self._by_value("main", "index", dc_gain_db))
        if shelf_dc_gain_db is not None:
            if self.shelf is None:
                raise ValueError(f"{self.name} has no shelf")
            changes.update(self._by_value("shelf", "shelf_index", shelf_dc_gain_db))
        return dataclasses.replace(self, **changes)

    def _by_value(self, stage_name, index_name, value) -> dict:
        stage = getattr(self, stage_name)
        table = np.atleast_1d(np.asarray(stage.dc_gain_db, dtype=float))
        if table.size == 1:
            return {stage_name: stage._replace(dc_gain_db=float(value))}
        found = np.flatnonzero(np.isclose(table, value, rtol=0.0, atol=1e-9))
        if not found.size:
            raise ValueError(f"{self.name}: {value:g} dB is not one of the settings {table.tolist()}")
        return {index_name: int(found[0])}

    def stages(self) -> tuple:
        if self.sparams is not None:
            return (Filter("measured", form=self.measured()),)
        return Filter("response", self.forward, form=self.filter.zpk, h=self._h), self.curve_stage()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return dataclasses.replace(self.filter.linear(f_hz), noise=self.noise)

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        self.filter.init_state(timebase, rng)                          # checks the grid
        if not self.setting_input:
            return None
        return {"w": None, "index": self.index, "held": np.zeros(0), "held_start": 0, "chosen": np.zeros(0, np.int64),
                "chosen_start": 0, "sos": {}}

    def _sos_of(self, st, i):
        """The sections of setting ``i``, kept in the state: a setting takes part again and again."""
        if i not in st["sos"]:
            st["sos"][i] = dataclasses.replace(self, index=i).filter.sos
        return st["sos"][i]

    def _process_scheduled(self, chunk, state, settings):
        """Emit the held waveform up to the last sample whose UI has a setting."""
        st = dict(state)
        m = self.timebase.samples_per_ui
        s0 = int(self.ui0_sample or 0)
        held = np.r_[st["held"], np.asarray(chunk.values, dtype=float)]
        start, chosen = st["held_start"], st["chosen"]
        for s in settings:
            if s.name != "setting":
                continue
            if s.apply_at_symbol != st["chosen_start"] + chosen.size:
                raise ValueError(f"{self.name}: settings must continue at UI {st['chosen_start'] + chosen.size}")
            chosen = np.r_[chosen, np.asarray(s.value, dtype=np.int64)]
        n = 0
        if chosen.size:
            n = int(np.clip(s0 + m * (st["chosen_start"] + chosen.size) - start, 0, held.size))
        if n == 0:
            st.update(held=held, chosen=chosen)
            return ProcessResult(out=Chunk(np.zeros(0), start, chunk.timebase, "waveform", chunk.unit), state=st,
                                 consumed=chunk.n, observables={"setting": st["index"]})
        ui = np.floor_divide(start + np.arange(n) - s0, m)             # samples before UI 0 take UI 0's setting
        which = chosen[np.maximum(ui - st["chosen_start"], 0)]
        cuts = np.flatnonzero(np.diff(which)) + 1
        y = np.empty(n)
        for a, b in zip(np.r_[0, cuts], np.r_[cuts, n]):
            i = int(which[a])
            if i != st["index"]:
                st["w"] = None if st["w"] is None else sos_df2_switch(self._sos_of(st, st["index"]), self._sos_of(st, i), st["w"])
                st["index"] = i
            y[a:b], st["w"] = sos_df2_chunk(self._sos_of(st, i), held[a:b], st["w"])
        stop = start + n
        drop = max(int((stop - s0) // m) - st["chosen_start"], 0)
        st.update(held=held[n:], held_start=stop, chosen=chosen[drop:], chosen_start=st["chosen_start"] + drop)
        return ProcessResult(out=Chunk(y, start, chunk.timebase, "waveform", chunk.unit), state=st, consumed=chunk.n,
                             observables={"setting": st["index"]})

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if self.setting_input:
            _same_kind(self.name, chunk)
            return self._process_scheduled(chunk, state, settings)
        return self.filter.forward(chunk, state, settings)

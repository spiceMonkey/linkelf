"""The VCSEL, a directly modulated laser: drive current or voltage in, field out."""

from __future__ import annotations

import dataclasses
import math
import warnings

from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.network import TxPort
from linkelf.blocks.optical.common import OpticalNoise, _FIELD_UNIT, _OpticalPower, _PowerReport, _check_grid
from linkelf.blocks.optical.sources import _components, _laser_declarations, _polarizations
from linkelf.blocks.stages import Filter, Source, TransferCurve
from linkelf.core.signal.analog.laser_driver_contract import LaserPackage
from linkelf.core.noise.optical.laser import _check_rin
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.laser import cw_laser_new, cw_laser_read
from linkelf.core.signal.optical.vcsel import VcselLaw, VcselPort, vcsel_new, vcsel_read
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.warn import LinkElfWarning

__all__ = ["Vcsel", "VcselNoiseDoubleCountWarning"]


def _drive_port(name: str, p, k, peaking_h) -> VcselPort:
    """A driver's output ``p`` (a TxPort or None) through a package ``k`` (a LaserPackage or None), as a directly driven source's law takes it."""
    if k is not None and not isinstance(k, LaserPackage):
        raise ValueError(f"{name}: a package is a LaserPackage, not {type(k).__name__}")
    r_s, l_s, c_laser, c_drv = (0.0,) * 4 if k is None else (float(x) for x in k.check()[:4])
    if p is None:
        return VcselPort(c_f=c_drv, peaking_h=float(peaking_h), series_ohm=r_s, series_h=l_s, pad_f=c_laser)
    if not isinstance(p, TxPort):
        raise ValueError(f"{name}: a drive_port is a TxPort, not {type(p).__name__}")
    if p.sparams is not None or p.z_ohm is not None or p.edge is not None:
        raise ValueError(f"{name}: a drive_port is a resistance and a capacitance (r_ohm, c_f), solved with the laser: not a file, an impedance function or an edge")
    if not (p.r_ohm is not None and 0 < p.r_ohm < math.inf):
        raise ValueError(f"{name}: a drive_port needs a finite r_ohm above 0; an ideal current source is no port at all")
    return VcselPort(float(p.r_ohm), float(p.c_f) + c_drv, float(peaking_h), r_s, l_s, c_laser)


class VcselNoiseDoubleCountWarning(LinkElfWarning):
    """A :class:`Vcsel` with its Langevin forces on and a RIN stated beside them (``langevin`` and ``rin_db_per_hz``): a measured RIN holds the
    laser's own noise, so the two together count it twice."""


@dataclass
class Vcsel(_OpticalPower, Block):
    """A vertical-cavity surface-emitting laser, directly modulated: its drive changes its current, and its current its light (one block).

    Its physics is a law of :mod:`linkelf.core.signal.optical.vcsel`: carriers, photons, heat, the junction's voltage and what drives it, solved together
    sample by sample. So the rise and the fall differ, the light rings where the laser is little damped, a low level near threshold turns on late, and
    the light rolls over with heat; none of it is a fixed bandwidth.

    **What it takes.** The modulation alone; the bias is ``bias_a``, brought by an ideal bias tee. Separate, because a driver swings about a bias the
    laser's own circuit or a current source sets, and because the steady state the run starts from, the heat included, is the bias's. With no ``drive_port`` the
    input is the laser's current itself, in A: an ideal current source. With one, a :class:`~linkelf.blocks.network.TxPort` of R and C, it is that port's
    waveform, as in a network section: a Thevenin port's in V, half its open-circuit voltage, so that 1 V peak to peak into a matched load is 1 V peak to peak here; a Norton
    port's its source current in A. The laser's voltage follows a curve and its capacitance hangs on the driver's resistance, so the port is part of the laser's own
    equations and not a filter before them. Between the port and the laser there may be a ``package``, a bump or a bond wire, solved with them.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    law : VcselLaw
        A :class:`~linkelf.core.signal.optical.vcsel.RateEquationLaw` or a :class:`~linkelf.core.signal.optical.vcsel.QuantumWellLaw`; a published
        device's from :func:`linkelf.profiles.vcsel.vcsel_law`.
    bias_a : float
        The bias current.
    chirp_alpha : float, default 0
        The linewidth enhancement factor alpha, the sign of :mod:`linkelf.core.signal.optical.field`: above 0 the frequency rises with the light.
    ambient_c : float, optional
        Ambient temperature, Celsius. None: the law's.
    langevin : bool, default False
        Draw the noise of the carriers' and photons' own randomness, from the law: that of the light in the cavity, which is above the leaving light's (:meth:`~linkelf.core.signal.optical.vcsel.VcselLaw.rin`),
        so a run with a photodiode's shot noise after it errs on the noisy side.
    rin_db_per_hz : float, pair, callable or RinProfile, optional
        Or a stated RIN, put on the light as :class:`~linkelf.blocks.optical.CwLaser` does. Not with ``langevin``: that warns.
    polarizations : {1, 2}, optional
        Components of the field, the light in the first; None: as :func:`~linkelf.system.config.configure` chooses.
    drive_port : TxPort, optional, keyword only
        The driver's output, its ``r_ohm`` and ``c_f``. None: an ideal current source.
    package : LaserPackage, optional, keyword only
        What joins the driver to the laser: its series resistance and inductance and the capacitance at either end, beyond the driver's ``c_f`` and the laser's own (:func:`linkelf.profiles.vcsel.laser_package`).
        None: nothing.
    peaking_h : float, default 0, keyword only
        A shunt-peaking coil in series with ``drive_port``'s resistance.
    substeps : int, optional, keyword only
        Substeps per sample, even. None: from the fastest rate at the bias.

    Raises
    ------
    ValueError
        No law, a bias not above 0, polarizations other than 1 or 2, a RIN of none of its forms, a port given by a file, by an impedance function or with an edge, or
        with no resistance above 0; a package that is not one, or a coil that meets a node of no capacitance.

    Warns
    -----
    VcselNoiseDoubleCountWarning
        ``langevin`` with a ``rin_db_per_hz``.
    VcselAmbientWarning
        When it is asked for a steady state, a response or a run at an ``ambient_c`` other than its law's reference with a law built with nothing that follows the heat
        (:class:`~linkelf.core.signal.optical.vcsel.VcselAmbientWarning`).

    Notes
    -----
    A bias within the swing of threshold is allowed: a low level there turns on late and by an amount that depends on the bits before, as the laser does. An ideal current
    source cannot pull the current below 0; it is held there.

    Not modelled: transverse modes and mode partition noise, spatial hole burning, light reflected back into the laser, polarization switching, the crosstalk of an
    array's lasers, electrical or thermal, and aging.

    Examples
    --------
    A published 1060 nm micro-VCSEL behind a 50 ohm driver, 0.3 V peak to peak:

    >>> from linkelf.blocks.network import TxPort
    >>> from linkelf.profiles.vcsel import vcsel_law, vcsel_use
    >>> tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
    >>> v = Vcsel("vcsel", tb, vcsel_law("micro_1060nm_3um"), **vcsel_use("micro_1060nm_3um"), drive_port=TxPort("drv", r_ohm=50.0))
    >>> round(v.bias_point().power_w * 1e3, 2), round(v.bandwidth_hz() / 1e9, 1)
    (2.88, 15.9)
    >>> drive = np.repeat([-0.15, 0.15], 2000)
    >>> out = v.process(Chunk(drive, 0, tb, "waveform", "V"), v.init_state(tb, np.random.default_rng(1))).out
    >>> np.round(np.abs(out.values[[1999, 3999]]) ** 2 * 1e3, 2).tolist()                        # the two settled levels, mW
    [2.28, 3.49]
    """

    name: str
    timebase: TimeBase
    law: VcselLaw = None
    bias_a: float = 0.0
    chirp_alpha: float = 0.0
    ambient_c: float | None = None
    langevin: bool = False
    rin_db_per_hz: object = None
    polarizations: int | None = None
    drive_port: TxPort | None = field(default=None, kw_only=True)
    package: LaserPackage | None = field(default=None, kw_only=True)
    peaking_h: float = field(default=0.0, kw_only=True)
    substeps: int | None = field(default=None, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("bias_a", "value", "A"), Knob("chirp_alpha", "value"), Knob("ambient_c", "value", "C"), Knob("rin_db_per_hz", "value", "dB/Hz"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"

    def __post_init__(self):
        if not isinstance(self.law, VcselLaw):
            raise ValueError(f"{self.name}: give the laser's law, a RateEquationLaw or a QuantumWellLaw (linkelf.profiles.vcsel holds published devices')")
        if not (math.isfinite(self.bias_a) and self.bias_a > 0):
            raise ValueError(f"{self.name}: bias_a must be finite and above 0, not {self.bias_a!r}")
        if not math.isfinite(self.chirp_alpha):
            raise ValueError(f"{self.name}: chirp_alpha must be finite")
        _polarizations(self.polarizations)
        _check_rin(self.rin_db_per_hz, self.name)
        self.port()
        if self.langevin and self.rin_db_per_hz is not None:
            warnings.warn(f"{self.name}: langevin draws the laser's own noise, and rin_db_per_hz states a RIN that holds it too: counted twice; give one",
                          VcselNoiseDoubleCountWarning, stacklevel=3)

    def port(self) -> VcselPort:
        """What drives the laser, as its law takes it."""
        return self._checked(_drive_port(self.name, self.drive_port, self.package, self.peaking_h))

    def _checked(self, port: VcselPort) -> VcselPort:
        """A port the law can be stepped behind, or the reason it cannot, by the block's name."""
        if not any(port[2:]):
            return port
        try:
            self.law._state(self.law._operating_point(self.bias_a, self.law.ambient_c), port)
        except ValueError as e:
            raise ValueError(f"{self.name}: {e}") from None
        return port

    @property
    def input_domain(self) -> str:
        """``"A"`` for a current, ``"V"`` for a Thevenin port's waveform."""
        return "A" if self.drive_port is None else self.drive_port.input_unit

    @property
    def _amperes(self) -> float:
        """The port's source current per unit of the input."""
        return 1.0 if self.input_domain == "A" else 2.0 / float(self.drive_port.r_ohm)

    def bias_point(self):
        """The steady state at the bias, a :class:`~linkelf.core.signal.optical.vcsel.VcselSteady`."""
        return self.law.steady(self.bias_a, self.ambient_c)

    @property
    def carrier_hz(self) -> float:
        """The optical frequency at the bias, Hz."""
        return SPEED_OF_LIGHT_M_S / float(self.bias_point().wavelength_m)

    def small_signal_response(self, f_hz) -> np.ndarray:
        """The light's response to the input about the bias, W per unit of the input, the temperature held."""
        return self._amperes * self.law.small_signal(f_hz, self.bias_a, self.ambient_c, port=self.port(), thermal=False)

    def bandwidth_hz(self, *, electrical: bool = True) -> float:
        """The -3 dB bandwidth about the bias with its driver, Hz: 20 log10 of the light's response, or 10 log10 (``electrical`` False)."""
        return self.law.bandwidth_hz(self.bias_a, self.ambient_c, port=self.port(), electrical=electrical)

    def steady_field(self, drive) -> np.ndarray:
        """The field a drive held for good settles to, the laser's heat with it: the L-I curve through the port, in sqrt(W)."""
        x = np.asarray(drive, dtype=float)
        levels, back = np.unique(x.ravel() * self._amperes, return_inverse=True)
        port, start = self.port(), self.bias_point()
        g = port.conductance()
        power = np.empty(levels.size)
        for k, i_drive in enumerate(levels):
            i = self.bias_a + i_drive
            if g:
                i = self._settled_current(self.bias_a + i_drive, g, start.voltage_v)
            power[k] = 0.0 if i <= 0 else self.law.steady(i, self.ambient_c).power_w
        return np.sqrt(power)[back].reshape(x.shape)

    def _settled_current(self, i_source, g, v_bias) -> float:
        """The laser's current where what the source gives meets what the port and the laser take."""
        from scipy.optimize import brentq

        r_s = 0.0 if self.package is None else self.package.r_ohm

        def left(i):
            return i_source - g * (self.law.steady(i, self.ambient_c).voltage_v - v_bias + r_s * (i - self.bias_a)) - i

        lo, hi = 1e-9, max(self.bias_a, 1e-6)
        if left(lo) <= 0:
            return 0.0
        while left(hi) > 0:
            lo, hi = hi, 1.5 * hi
        return float(brentq(left, lo, hi, xtol=1e-12))

    def noise_declarations(self) -> tuple:
        """Its own noise at the bias, as a RIN from its law, or the stated RIN, or both where both are given."""
        out = ()
        if self.langevin:
            f = np.linspace(0.1e9, 100e9, 1000)
            level = 10 * np.log10(self.law.rin(f, self.bias_a, self.ambient_c, port=self.port(), cavity=True))
            out = (OpticalNoise(f"{self.name}.langevin", "intensity", (f, level), "dB/Hz",
                                note="the RIN at the bias of the Langevin forces the run draws, one-sided: the cavity's light's, above the leaving light's"),)
        return out + _laser_declarations(self.name, 0.0, self.rin_db_per_hz)

    def no_through(self) -> str:
        return "it turns a drive into a field"

    def quiet(self) -> "Vcsel":
        """The same laser with no noise."""
        return dataclasses.replace(self, langevin=False, rin_db_per_hz=None)

    def stages(self) -> tuple:
        noise = self.noise_declarations()
        return ((Source("laser", what="field", declares=noise),) if noise else ()) + (
            TransferCurve("light", curve=self.steady_field, takes=f"drive, {self.input_domain}", gives="field, settled"),
            Filter("carriers and photons", self.forward))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        own, stated = rng.spawn(2)
        fs = 1 / timebase.dt_s
        rin = None if self.rin_db_per_hz is None else cw_laser_new(fs, 1.0, stated, rin_db_per_hz=self.rin_db_per_hz, name=self.name)
        return {"laser": vcsel_new(self.law, fs, self.bias_a, ambient_c=self.ambient_c, port=self.port(), chirp_alpha=self.chirp_alpha,
                                   rng=own if self.langevin else None, substeps=self.substeps),
                "rin": rin, "carrier_hz": self.carrier_hz}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform" or chunk.unit != self.input_domain:
            raise ValueError(f"{self.name} takes a waveform chunk of the drive in {self.input_domain}, not {chunk.kind} in {chunk.unit}")
        state = dict(state)
        power, phase, state["laser"] = vcsel_read(state["laser"], np.asarray(chunk.values, dtype=float) * self._amperes)
        e = np.sqrt(power) * np.exp(1j * phase)
        if state["rin"] is not None:
            wobble, state["rin"] = cw_laser_read(state["rin"], chunk.n)
            e = e * wobble
        e = _components(e, _polarizations(self.polarizations))
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=state["carrier_hz"]), state=state,
                             consumed=chunk.n, observables=_PowerReport(e))

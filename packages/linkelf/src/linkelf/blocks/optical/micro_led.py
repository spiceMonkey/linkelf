"""The micro-LED: drive current or voltage in, light with no phase out."""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from linkelf.blocks.base import Block, Knob, ProcessResult
from linkelf.blocks.network import TxPort
from linkelf.blocks.optical.common import _FIELD_UNIT, _OpticalPower, _PowerReport, _check_grid
from linkelf.blocks.optical.sources import _polarizations
from linkelf.blocks.optical.vcsel import _drive_port
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.signal.analog.laser_driver_contract import LaserPackage
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.micro_led import MicroLedLaw, micro_led_new, micro_led_read
from linkelf.core.signal.optical.vcsel import VcselPort
from linkelf.core.types import Chunk, SettingUpdate, TimeBase

__all__ = ["MicroLed"]


@dataclass
class MicroLed(_OpticalPower, Block):
    """A micro light-emitting diode, directly driven: its drive fills its carriers, and they give its light as they recombine.

    Its physics is :class:`~linkelf.core.signal.optical.micro_led.MicroLedLaw`'s: the carriers, the junction's voltage and capacitance and what drives them, solved together sample by sample. So its
    speed follows its current density and its driver's resistance, its rise and its fall differ, and none of it is a fixed bandwidth.

    **What it takes** is what a :class:`~linkelf.blocks.optical.Vcsel` takes: the modulation alone about ``bias_a``; the diode's current in A with no ``drive_port``, else that port's waveform, a Thevenin
    port's in V (half its open-circuit voltage), a Norton port's in A. A :class:`~linkelf.blocks.analog.LaserDriver` drives it too, its loading a :class:`~linkelf.core.signal.analog.laser_driver_contract.LaserLoad` of this law.

    **Its light has no phase.** It is spontaneous, tens of nanometres wide, in very many modes. The output is a field whose square is the power and whose phase says nothing, as a
    :class:`~linkelf.blocks.optical.MultimodeFiber`'s is: a :class:`~linkelf.blocks.link.Link` with a block after it that acts on the field is refused. What may follow uses the power alone: a
    :class:`~linkelf.blocks.optical.Photodetector`, straight or through an :class:`~linkelf.blocks.optical.OpticalAttenuator` or a plain :class:`~linkelf.blocks.optical.Coupler`.

    **It draws no noise.** Its light's own is that of thermal light in all those modes, tens of dB below the photodiode's shot noise (:meth:`~linkelf.core.signal.optical.micro_led.MicroLedLaw.excess_rin`), and the detector draws that.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    law : MicroLedLaw
        A published device's from :func:`linkelf.profiles.micro_led.micro_led_law`.
    bias_a : float
        The bias current.
    ambient_c : float, optional
        Ambient temperature, Celsius, on which the light alone follows, where the law has a table of it. None: the law's.
    polarizations : {1, 2}, optional
        Components of the field; half the power in each of two, as the light is unpolarized. None: as :func:`~linkelf.system.config.configure` chooses.
    drive_port : TxPort, optional, keyword only
        The driver's output, its ``r_ohm`` and ``c_f``. None: an ideal current source.
    package : LaserPackage, optional, keyword only
        What joins the driver to the diode.
    peaking_h : float, default 0, keyword only
        A shunt-peaking coil in series with ``drive_port``'s resistance.
    substeps : int, optional, keyword only
        Substeps per sample, even. None: from the fastest rate up to four times the bias.

    Raises
    ------
    ValueError
        No law, a bias not above 0, polarizations other than 1 or 2, an ambient the law has no figure for, or a port or a package a :class:`~linkelf.blocks.optical.Vcsel` would refuse.

    Notes
    -----
    Not modelled: heat and what it does to the light and the speed, the slow part of a published diode's roll-off, crosstalk between an array's diodes, lenses, aging.

    Examples
    --------
    >>> from linkelf.profiles.micro_led import micro_led_law
    >>> tb = TimeBase(ui_s=1 / 4e9, samples_per_ui=32)
    >>> led = MicroLed("led", tb, micro_led_law(diameter_m=5e-6), 1e-3, drive_port=TxPort("drv", r_ohm=50.0))
    >>> round(led.bandwidth_hz() / 1e9, 2)
    1.78
    >>> out = led.process(Chunk(np.repeat([-0.1, 0.1], 2000), 0, tb, "waveform", "V"), led.init_state(tb, np.random.default_rng(1))).out
    >>> np.round(np.abs(out.values[[1999, 3999]]) ** 2 * 1e6).tolist()                                   # the two settled levels, uW
    [83.0, 134.0]
    """

    name: str
    timebase: TimeBase
    law: MicroLedLaw = None
    bias_a: float = 0.0
    ambient_c: float | None = None
    polarizations: int | None = None
    drive_port: TxPort | None = field(default=None, kw_only=True)
    package: LaserPackage | None = field(default=None, kw_only=True)
    peaking_h: float = field(default=0.0, kw_only=True)
    substeps: int | None = field(default=None, kw_only=True)
    views = frozenset({"process"})
    KNOBS = (Knob("bias_a", "value", "A"), Knob("ambient_c", "value", "C"))
    input_kinds = frozenset({"waveform"})
    output_kind = "field"
    output_domain = "field"

    def __post_init__(self):
        if not isinstance(self.law, MicroLedLaw):
            raise ValueError(f"{self.name}: give the diode's law, a MicroLedLaw (linkelf.profiles.micro_led holds published devices')")
        if not (math.isfinite(self.bias_a) and self.bias_a > 0):
            raise ValueError(f"{self.name}: bias_a must be finite and above 0, not {self.bias_a!r}")
        _polarizations(self.polarizations)
        try:
            self.law.light_factor(self.ambient_c)
            self.port().network(self.law.pad_f)
        except ValueError as e:
            raise ValueError(str(e) if str(e).startswith(self.name) else f"{self.name}: {e}") from None

    def port(self) -> VcselPort:
        """What drives the diode, as its law takes it."""
        return _drive_port(self.name, self.drive_port, self.package, self.peaking_h)

    @property
    def sums_powers(self) -> bool:
        """Its light is a power with no phase."""
        return not self.bypass

    @property
    def input_domain(self) -> str:
        """``"A"`` for a current, ``"V"`` for a Thevenin port's waveform."""
        return "A" if self.drive_port is None else self.drive_port.input_unit

    @property
    def _amperes(self) -> float:
        """The port's source current per unit of the input."""
        return 1.0 if self.input_domain == "A" else 2.0 / float(self.drive_port.r_ohm)

    def bias_point(self):
        """The steady state at the bias, a :class:`~linkelf.core.signal.optical.micro_led.MicroLedSteady`."""
        return self.law.steady(self.bias_a, self.ambient_c)

    @property
    def carrier_hz(self) -> float:
        """The middle of its spectrum, Hz."""
        return SPEED_OF_LIGHT_M_S / float(self.law.wavelength_m)

    def small_signal_response(self, f_hz) -> np.ndarray:
        """The light's response to the input about the bias, W per unit of the input."""
        return self._amperes * self.law.small_signal(f_hz, self.bias_a, self.ambient_c, port=self.port())

    def bandwidth_hz(self, *, electrical: bool = True) -> float:
        """The -3 dB bandwidth about the bias with its driver, Hz: 20 log10 of the light's response, or 10 log10 (``electrical`` False)."""
        return self.law.bandwidth_hz(self.bias_a, port=self.port(), electrical=electrical)

    def steady_field(self, drive) -> np.ndarray:
        """The square root of the light a drive held for good settles to, in sqrt(W)."""
        from scipy.optimize import brentq

        x = np.asarray(drive, dtype=float)
        levels, back = np.unique(x.ravel() * self._amperes, return_inverse=True)
        g, start = self.port().conductance(), self.bias_point()
        r_s = 0.0 if self.package is None else float(self.package.r_ohm)
        power = np.empty(levels.size)
        for k, moved in enumerate(levels):
            i = self.bias_a + moved
            if g:
                def left(i):
                    return self.bias_a + moved - g * (self.law.steady(i).voltage_v - start.voltage_v + r_s * (i - self.bias_a)) - i

                lo, hi = 1e-15, self.bias_a
                while left(hi) > 0:
                    hi *= 1.5
                i = brentq(left, lo, hi, xtol=1e-18, rtol=1e-13) if left(lo) > 0 else 0.0
            power[k] = 0.0 if i <= 0 else self.law.steady(i, self.ambient_c).power_w
        return np.sqrt(power)[back].reshape(x.shape)

    def no_through(self) -> str:
        return "it turns a drive into light"

    def stages(self) -> tuple:
        return (TransferCurve("light", curve=self.steady_field, takes=f"drive, {self.input_domain}", gives="field without phase, settled"), Filter("carriers and junction", self.forward))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return micro_led_new(self.law, 1 / timebase.dt_s, self.bias_a, ambient_c=self.ambient_c, port=self.port(), substeps=self.substeps)

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        if chunk.kind != "waveform" or chunk.unit != self.input_domain:
            raise ValueError(f"{self.name} takes a waveform chunk of the drive in {self.input_domain}, not {chunk.kind} in {chunk.unit}")
        power, state = micro_led_read(state, np.asarray(chunk.values, dtype=float) * self._amperes)
        e = np.sqrt(power).astype(complex)
        if _polarizations(self.polarizations) == 2:                              # unpolarized: half the power in each
            e = np.stack([e, e]) * math.sqrt(0.5)
        return ProcessResult(out=Chunk(e, chunk.start, self.timebase, "field", _FIELD_UNIT, carrier_hz=self.carrier_hz), state=state, consumed=chunk.n, observables=_PowerReport(e))

"""Fiber: single-mode fiber (loss and chromatic dispersion) and polarization-maintaining fiber.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

import numpy as np
from scipy import signal
from scipy.signal.windows import kaiser

from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.signal.optical.fiber import (fiber_fir, fiber_spread_s, smf_dispersion_ps_per_nm_km,
                                               smf_dispersion_slope_ps_per_nm2_km)
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.polarization import pm_crosstalk_fraction, pm_fiber_jones, rotation_jones
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_OpticalPower, _PowerReport, _apply_2x2, _check_grid, _field_chunk,
                                           _phase_setting)

__all__ = ["SingleModeFiber", "PmFiber"]


@dataclass
class SingleModeFiber(_OpticalPower, Block):
    """A length of single-mode fiber: loss and chromatic dispersion on the field, a complex filter carried across chunks.

    H(f) = 10^(-a L / 20) exp(-j (beta2 / 2) L w^2 - j (beta3 / 6) L w^3) (:func:`~linkelf.core.signal.optical.fiber.fiber_transfer`),
    run as the FIR of :func:`~linkelf.core.signal.optical.fiber.fiber_fir`: ``n_taps`` complex taps, centred, so the output is delayed by
    ``n_taps // 2`` samples (:meth:`delay_samples_at`), the middle of the response. The last ``n_taps - 1`` inputs stay in
    the state, so the result does not depend on how a run is cut into chunks. With ``fir_design="periodic"`` the output
    over a periodic record of ``n_taps`` samples is :func:`~linkelf.core.signal.optical.fiber.apply_fiber` on that record, delayed; the
    default, ``"window"``, holds H closer between the grid's frequencies, about 1e-6 in band.

    The fiber takes its wavelength from the carrier of the chunks unless it is given, and its dispersion from D and S when
    given, or else from the zero-dispersion wavelength and slope (:func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    length_m : float, default 0
        0 is a through: one tap, the loss alone.
    attenuation_db_per_km : float, default 0
        Loss in dB/km (power).
    dispersion_ps_per_nm_km : float, optional
        D at the carrier. None: from ``zero_dispersion_wavelength_nm`` and ``zero_dispersion_slope_ps_per_nm2_km``.
    slope_ps_per_nm2_km : float, optional
        S at the carrier, with D; None: 0 when D is given (beta3 still follows from D, :func:`~linkelf.core.signal.optical.fiber.dispersion_to_beta`).
    zero_dispersion_wavelength_nm : float, default 1312
    zero_dispersion_slope_ps_per_nm2_km : float, default 0.092
        lambda_0 and S_0 of the fit of a standard fiber (not a standard's worst case).
    wavelength_nm : float, optional
        The carrier's wavelength, for the linear view; a run then refuses chunks of another carrier. None: the first
        chunk's carrier.
    n_taps : int, optional
        Taps of the FIR. Default: 1 for no length or no dispersion (the loss alone), else a power of 2 of at least 4 times
        the response's length, :func:`~linkelf.core.signal.optical.fiber.fiber_spread_s` in samples, and at least 256.
    fir_design : {"window", "periodic"}, default "window"
        As :func:`~linkelf.core.signal.optical.fiber.fiber_fir`.

    Notes
    -----
    Not modelled: PMD (about 0.3 ps over 10 km against a 9.4 ps symbol at 106 GBd), fiber
    nonlinearity, reflections.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
    >>> smf = SingleModeFiber("smf", tb, length_m=10e3, attenuation_db_per_km=0.35, wavelength_nm=1271.0)
    >>> round(smf.dispersion_at(1271e-9)[0], 3), smf.n_taps_at(1271e-9), smf.delay_samples_at(1271e-9)
    (-3.958, 1024, 512)
    >>> round(float(20 * np.log10(abs(smf.linear([0.0]).h[0]))), 6)
    -3.5
    """

    name: str
    timebase: TimeBase
    length_m: float = 0.0
    attenuation_db_per_km: float = 0.0
    dispersion_ps_per_nm_km: float | None = None
    slope_ps_per_nm2_km: float | None = None
    zero_dispersion_wavelength_nm: float = 1312.0
    zero_dispersion_slope_ps_per_nm2_km: float = 0.092
    wavelength_nm: float | None = None
    n_taps: int | None = None
    fir_design: str = "window"
    KNOBS = (Knob("length_m", "value", "m"), Knob("attenuation_db_per_km", "value", "dB/km"))
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if self.length_m < 0 or self.attenuation_db_per_km < 0:
            raise ValueError(f"{self.name}: length_m and attenuation_db_per_km cannot be negative")
        if self.n_taps is not None and int(self.n_taps) < 1:
            raise ValueError(f"{self.name}: n_taps must be at least 1")
        if self.fir_design not in ("window", "periodic"):
            raise ValueError(f'{self.name}: fir_design must be "window" or "periodic"')
        self.views = frozenset({"linear", "process"} if self.wavelength_nm is not None else {"process"})

    def dispersion_at(self, wavelength_m: float) -> tuple[float, float]:
        """D and S at a wavelength, ps/(nm km) and ps/(nm^2 km)."""
        if self.dispersion_ps_per_nm_km is not None:
            return float(self.dispersion_ps_per_nm_km), float(self.slope_ps_per_nm2_km or 0.0)
        lam0, s0 = self.zero_dispersion_wavelength_nm * 1e-9, self.zero_dispersion_slope_ps_per_nm2_km
        return (float(smf_dispersion_ps_per_nm_km(wavelength_m, lam0, s0)),
                float(smf_dispersion_slope_ps_per_nm2_km(wavelength_m, lam0, s0)))

    def _beta_args(self, wavelength_m: float) -> dict:
        d, s = self.dispersion_at(wavelength_m)
        return {"dispersion_ps_per_nm_km": d, "slope_ps_per_nm2_km": s}

    def n_taps_at(self, wavelength_m: float) -> int:
        """The FIR's length at a carrier wavelength (``n_taps``, or the default)."""
        if self.n_taps is not None:
            return int(self.n_taps)
        fs = 1 / self.timebase.dt_s
        spread = fiber_spread_s(fs, self.length_m, wavelength_m, **self._beta_args(wavelength_m)) * fs
        if spread == 0:
            return 1
        return max(256, 1 << max(0, int(np.ceil(np.log2(4 * spread)))))          # a spread below a quarter sample: 256

    def delay_samples_at(self, wavelength_m: float) -> int:
        """The delay the FIR adds at a carrier wavelength, ``n_taps // 2`` samples."""
        return self.n_taps_at(wavelength_m) // 2

    def fir_at(self, wavelength_m: float):
        """The FIR at a carrier wavelength (:func:`~linkelf.core.signal.optical.fiber.fiber_fir`)."""
        return fiber_fir(1 / self.timebase.dt_s, self.n_taps_at(wavelength_m), self.length_m, wavelength_m,
                         attenuation_db_per_km=self.attenuation_db_per_km, design=self.fir_design, **self._beta_args(wavelength_m))

    @property
    def taps(self):
        """The FIR's taps at ``wavelength_nm``; None when the wavelength comes from the carrier."""
        return None if self.wavelength_nm is None else self.fir_at(self.wavelength_nm * 1e-9).taps

    def stages(self) -> tuple:
        return Filter("dispersion", self.forward, h=self._h if self.wavelength_nm is not None else None), TransferCurve.linear()

    def _linear(self, f_hz) -> LinearView:
        if self.wavelength_nm is None:
            raise NotImplementedError(f"{self.name} takes its wavelength from the carrier: give wavelength_nm for its linear view")
        f_hz = np.asarray(f_hz, dtype=float)
        fir = self.fir_at(self.wavelength_nm * 1e-9)
        n = np.arange(fir.taps.size)
        h = np.exp(-2j * np.pi * f_hz[..., None] * n * self.timebase.dt_s) @ fir.taps
        return LinearView(f_hz=f_hz, h=h, note=f"on the field, two-sided offsets from the carrier; the FIR of {fir.taps.size} taps, "
                                               f"delayed {fir.delay_samples} samples")

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if state is None:
            if self.wavelength_nm is not None and not np.isclose(chunk.carrier_hz * self.wavelength_nm * 1e-9, SPEED_OF_LIGHT_M_S,
                                                                 rtol=1e-9, atol=0):
                raise ValueError(f"{self.name} is built for {self.wavelength_nm:g} nm, and the carrier is at "
                                 f"{SPEED_OF_LIGHT_M_S / chunk.carrier_hz * 1e9:g} nm")
            taps = self.fir_at(SPEED_OF_LIGHT_M_S / chunk.carrier_hz).taps
            state = {"carrier_hz": chunk.carrier_hz, "taps": taps,
                     "history": np.zeros((*np.shape(x)[:-1], taps.size - 1), dtype=complex)}
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved from {state['carrier_hz']:g} Hz to {chunk.carrier_hz:g} Hz")
        taps = state["taps"]
        if taps.size == 1:
            y = x * taps[0]
            return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))
        full = np.concatenate([state["history"], x], axis=-1)
        kernel = taps if full.ndim == 1 else taps[None, :]
        y = signal.oaconvolve(full, kernel, mode="valid", axes=-1) if chunk.n else np.zeros_like(x)
        state = {**state, "history": full[..., full.shape[-1] - (taps.size - 1):]}
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))


@dataclass
class PmFiber(_OpticalPower, Block):
    """A length of polarization-maintaining fiber: a Jones matrix on the two components (the optional PM fiber).

    From the launch frame (first component: the polarization the light arrives in) to the fiber's axes at its output
    (first component: the slow axis, which the next polarization-selective part is aligned to):
    J = 10^(-loss / 20) C diag(exp(-j delta) D_tau, 1) R(-theta) (:func:`~linkelf.core.signal.optical.polarization.pm_fiber_jones`):
    the rotation by the launch angle theta, the slow axis's birefringent phase delta and its delay tau behind the fast
    axis, and the lumped coupling C that moves the fraction f of the power between the axes, set by the polarization
    extinction ratio or the h-parameter (:func:`~linkelf.core.signal.optical.polarization.pm_crosstalk_fraction`). Before a TE-only
    block the received power wanders with delta between the bounds of
    :func:`~linkelf.core.signal.optical.polarization.pm_fiber_power_bounds`.

    The block is polarization-dependent, so :func:`~linkelf.system.config.configure` gives the link two components. A
    delay of a whole number of samples is a shift; any other is a windowed-sinc filter of ``n_taps`` taps on the slow axis,
    with the fast axis delayed by its centre, ``(n_taps - 1) // 2`` samples (:meth:`delay_samples`). The state carries
    the samples a delay needs across chunks.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    length_m : float, default 1
    attenuation_db_per_km : float, default 0
        Loss of both axes.
    launch_angle_deg : float, default 0
        theta, the angle of the arriving polarization to the slow axis.
    extinction_ratio_db : float, default inf
        The fiber's polarization extinction ratio, P_own / P_other; inf: no coupling.
    coupling_per_m : float, optional
        The h-parameter, in place of the extinction ratio: P_other / P_own = tanh(h L).
    differential_delay_ps_per_m : float, default 0
        The axes' differential group delay per metre (about 1.4 ps/m for a PANDA fiber at 1550 nm).
    birefringent_phase_rad : float or "random", default 0
        delta, the slow axis's phase behind the fast axis's: a number, swept for the worst case, or "random", uniform in
        [0, 2 pi) per run from the block's generator. It drifts with temperature, so it is a setting, not computed from
        the length.
    n_taps : int, default 32
        Length of the fractional-delay filter, when one is needed.

    Notes
    -----
    Not modelled: the fiber's chromatic dispersion (negligible over metres), distributed coupling (lumped at the output),
    a delta that drifts during a run.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> pmf = PmFiber("pmf", tb, launch_angle_deg=10.0, extinction_ratio_db=20.0, birefringent_phase_rad=np.pi)
    >>> x = Chunk(np.stack([np.full(3, np.sqrt(1e-3) + 0j), np.zeros(3, complex)]), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> y = pmf.process(x, pmf.init_state(tb, np.random.default_rng(1))).out.values
    >>> round(float(10 * np.log10(np.abs(y[0, 0]) ** 2 / 1e-3)), 4), round(float(np.sum(np.abs(y[:, 0]) ** 2) / 1e-3), 12)
    (-0.3307, 1.0)
    """

    name: str
    timebase: TimeBase
    length_m: float = 1.0
    attenuation_db_per_km: float = 0.0
    launch_angle_deg: float = 0.0
    extinction_ratio_db: float = np.inf
    coupling_per_m: float | None = None
    differential_delay_ps_per_m: float = 0.0
    birefringent_phase_rad: object = 0.0
    n_taps: int = 32
    views = frozenset({"process"})
    KNOBS = (Knob("length_m", "value", "m"), Knob("attenuation_db_per_km", "value", "dB/km"), Knob("launch_angle_deg", "value", "deg"),
             Knob("extinction_ratio_db", "value", "dB"), Knob("differential_delay_ps_per_m", "value", "ps/m"),
             Knob("birefringent_phase_rad", "value", "rad"))
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"
    polarization_dependent = True

    def __post_init__(self):
        if self.length_m < 0 or self.attenuation_db_per_km < 0 or self.differential_delay_ps_per_m < 0:
            raise ValueError(f"{self.name}: length_m, attenuation_db_per_km and differential_delay_ps_per_m are 0 or more")
        if self.coupling_per_m is not None and not np.isinf(self.extinction_ratio_db):
            raise ValueError(f"{self.name}: give extinction_ratio_db or coupling_per_m, not both")
        if int(self.n_taps) < 4:
            raise ValueError(f"{self.name}: n_taps must be at least 4")
        self.birefringent_phase_rad = _phase_setting(self.name, self.birefringent_phase_rad)
        if self.birefringent_phase_rad == "carrier":
            raise ValueError(f"{self.name}: the birefringent phase is a number or 'random'")
        self.crosstalk_fraction                                                 # refuses a bad extinction ratio or h

    @property
    def crosstalk_fraction(self) -> float:
        """f, the fraction of the power moved between the axes."""
        if self.coupling_per_m is not None:
            return pm_crosstalk_fraction(coupling_per_m=self.coupling_per_m, length_m=self.length_m)
        return pm_crosstalk_fraction(extinction_ratio_db=self.extinction_ratio_db)

    @property
    def differential_delay_s(self) -> float:
        """tau, the slow axis's delay behind the fast axis's."""
        return self.differential_delay_ps_per_m * 1e-12 * self.length_m

    def jones_matrix(self, f_hz=0.0, birefringent_phase_rad=None) -> np.ndarray:
        """J at offsets ``f_hz`` from the carrier, with ``birefringent_phase_rad`` (default the block's, which must be a number)."""
        delta = self.birefringent_phase_rad if birefringent_phase_rad is None else float(birefringent_phase_rad)
        if isinstance(delta, str):
            raise ValueError(f"{self.name}: its birefringent phase is drawn per run; give one")
        return pm_fiber_jones(f_hz, launch_angle_rad=np.deg2rad(self.launch_angle_deg), crosstalk_fraction=self.crosstalk_fraction,
                              birefringent_phase_rad=delta, differential_delay_s=self.differential_delay_s,
                              loss_db=self.attenuation_db_per_km * self.length_m / 1e3)

    def _delay(self) -> tuple[int, float]:
        """The slow axis's delay in samples, whole and fraction (a fraction below 1e-9 of a sample is none)."""
        d = self.differential_delay_s / self.timebase.dt_s
        whole = int(np.floor(d + 1e-9))
        frac = d - whole
        return whole, (0.0 if abs(frac) < 1e-9 else float(frac))

    def delay_samples(self) -> int:
        """The delay the block adds to both axes: 0, or the fractional-delay filter's centre."""
        return 0 if self._delay()[1] == 0.0 else (int(self.n_taps) - 1) // 2

    def slow_axis_taps(self) -> np.ndarray:
        """The slow axis's filter, the whole delay included: a shift, or a Kaiser-windowed sinc at the fraction, gain 1 at DC."""
        whole, frac = self._delay()
        if frac == 0.0:
            return np.r_[np.zeros(whole), 1.0]
        n, c = int(self.n_taps), (int(self.n_taps) - 1) // 2
        k = np.arange(n)
        h = np.sinc(k - c - frac) * kaiser(n, 8.0)
        return np.r_[np.zeros(whole), h / h.sum()]

    def stages(self) -> tuple:
        return Filter("jones", self.forward), TransferCurve.linear()

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"delta": float(rng.uniform(0.0, 2.0 * np.pi)) if self.birefringent_phase_rad == "random" else self.birefringent_phase_rad,
                "history": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if np.ndim(x) != 2:
            raise ValueError(f"{self.name}: a PM fiber needs two polarization components; configure gives the link two")
        state = dict(state) if state is not None else {"delta": self.birefringent_phase_rad, "history": None}
        if isinstance(state["delta"], str):
            raise ValueError(f"{self.name}: a random phase is drawn from the run's generator; start from init_state")
        u = _apply_2x2(rotation_jones(-np.deg2rad(self.launch_angle_deg)).astype(complex), x)
        taps = self.slow_axis_taps()
        held = taps.size - 1
        n = chunk.n
        if held == 0:
            slow, fast = u[0], u[1]
        else:
            if state["history"] is None:
                state["history"] = np.zeros((2, held), dtype=complex)
            full = np.concatenate([state["history"], u], axis=-1)
            centre = self.delay_samples()
            if self._delay()[1] == 0.0:
                slow = full[0, :n]
            else:
                slow = signal.oaconvolve(full[0], taps, mode="valid") if n else np.zeros(0, complex)
            fast = full[1, held - centre:held - centre + n]
            state["history"] = full[:, full.shape[-1] - held:]
        f = self.crosstalk_fraction
        couple = rotation_jones(np.arcsin(np.sqrt(f))).astype(complex) * 10.0 ** (-self.attenuation_db_per_km * self.length_m / 1e3 / 20.0)
        y = _apply_2x2(couple, np.stack([slow * np.exp(-1j * state["delta"]), fast]))
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=n, observables=_PowerReport(y))

"""Fiber: single-mode fiber (loss, chromatic dispersion and polarization mode dispersion), polarization-maintaining fiber,
graded-index multimode fiber (loss, chromatic and modal dispersion), and an imaging fiber's core for a light-emitting diode's light.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

import numpy as np
from scipy import signal
from scipy.signal.windows import kaiser

from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.signal.optical.fiber import (dispersion_intensity_response, fiber_fir, fiber_spread_s, smf_dispersion_ps_per_nm_km,
                                               smf_dispersion_slope_ps_per_nm2_km)
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.imaging_fiber import StepCore
from linkelf.core.signal.optical.multimode import GradedIndexFiber, delays_fir
from linkelf.core.signal.optical.pmd import draw_pmd_vectors, linear_pmd_vector, mean_dgd_s, pmd_fir, pmd_jones
from linkelf.core.signal.optical.polarization import pm_crosstalk_fraction, pm_fiber_jones, rotation_jones
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_OpticalPower, _PowerReport, _apply_2x2, _check_grid, _field_chunk,
                                           _phase_setting)

__all__ = ["SingleModeFiber", "PmFiber", "MultimodeFiber", "ImagingFiber"]


@dataclass
class SingleModeFiber(_OpticalPower, Block):
    """A length of single-mode fiber: loss, chromatic dispersion and, on request, polarization mode dispersion (PMD) on the field, a
    complex filter carried across chunks.

    H(f) = 10^(-a L / 20) exp(-j (beta2 / 2) L w^2 - j (beta3 / 6) L w^3) (:func:`~linkelf.core.signal.optical.fiber.fiber_transfer`),
    run as the FIR of :func:`~linkelf.core.signal.optical.fiber.fiber_fir`: ``n_taps`` complex taps, centred, so the output is delayed by
    ``n_taps // 2`` samples (:meth:`delay_samples_at`), the middle of the response. The last ``n_taps - 1`` inputs stay in
    the state, so the result does not depend on how a run is cut into chunks. With ``fir_design="periodic"`` the output
    over a periodic record of ``n_taps`` samples is :func:`~linkelf.core.signal.optical.fiber.apply_fiber` on that record, delayed; the
    default, ``"window"``, holds H closer between the grid's frequencies, about 1e-6 in band.

    The fiber takes its wavelength from the carrier of the chunks unless it is given, and its dispersion from D and S when
    given, or else from the zero-dispersion wavelength and slope (:func:`~linkelf.core.signal.optical.fiber.smf_dispersion_ps_per_nm_km`).

    **PMD** (:mod:`linkelf.core.signal.optical.pmd`), off by default. ``dgd_ps`` states one differential group delay between two linear
    principal states, the slow one at ``launch_angle_deg`` to the light's x: at 45 degrees the power splits in half, the worst case.
    ``pmd_ps_per_sqrt_km`` gives the fiber's PMD coefficient instead: the mean DGD is the coefficient times the root of the length, and
    each run draws its own fiber from the block's generator, its DGD Maxwellian and its states in any direction, first order with one
    of ``pmd_sections`` and with the higher orders in more. A fiber's PMD drifts over minutes to hours, so it stands still in a run:
    run several seeds for its spread, or state the DGD an allowance is written for. Either runs as four FIRs after the dispersion's,
    centred, which add their own delay (:meth:`delay_samples_at`), and makes the block polarization-dependent, so
    :func:`~linkelf.system.config.configure` gives the link two components. ``output_rotation_deg`` turns the light at the output, for a
    part that takes one polarization only.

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
    dgd_ps : float, optional
        A stated DGD, ps, whatever the length. None or 0: none.
    launch_angle_deg : float, default 45
        With ``dgd_ps``: the slow principal state's angle to x. The slow state takes cos^2 of it of the power.
    pmd_ps_per_sqrt_km : float, default 0
        The PMD coefficient, ps per root km; 0: none. Not with ``dgd_ps``.
    pmd_sections : int, default 1
        With the coefficient: the sections the fiber is drawn as.
    output_rotation_deg : float, default 0
        The angle both polarizations are turned by at the output.

    Notes
    -----
    Not modelled: the birefringence's own rotation but for ``output_rotation_deg`` (the light leaves in its launched polarization at the
    carrier, as through an ideal polarization controller), a PMD that drifts during a run, polarization-dependent loss, fiber
    nonlinearity, reflections (:class:`~linkelf.blocks.optical.Reflections`).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 106.25e9, samples_per_ui=8)
    >>> smf = SingleModeFiber("smf", tb, length_m=10e3, attenuation_db_per_km=0.35, wavelength_nm=1271.0)
    >>> round(smf.dispersion_at(1271e-9)[0], 3), smf.n_taps_at(1271e-9), smf.delay_samples_at(1271e-9)
    (-3.958, 1024, 512)
    >>> round(float(20 * np.log10(abs(smf.linear([0.0]).h[0]))), 6)
    -3.5
    >>> split = SingleModeFiber("smf", tb, length_m=500.0, dgd_ps=2.24)
    >>> split.polarization_dependent, round(split.mean_dgd_ps, 3)
    (True, 2.24)
    >>> round(SingleModeFiber("smf", tb, length_m=2e3, pmd_ps_per_sqrt_km=0.1).mean_dgd_ps, 4)
    0.1414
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
    dgd_ps: float | None = None
    launch_angle_deg: float = 45.0
    pmd_ps_per_sqrt_km: float = 0.0
    pmd_sections: int = 1
    output_rotation_deg: float = 0.0
    KNOBS = (Knob("length_m", "value", "m"), Knob("attenuation_db_per_km", "value", "dB/km"), Knob("dgd_ps", "value", "ps"),
             Knob("launch_angle_deg", "value", "deg"), Knob("pmd_ps_per_sqrt_km", "value", "ps/sqrt(km)"),
             Knob("output_rotation_deg", "value", "deg"))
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
        if (self.dgd_ps is not None and not 0 <= self.dgd_ps < np.inf) or not 0 <= self.pmd_ps_per_sqrt_km < np.inf:
            raise ValueError(f"{self.name}: dgd_ps and pmd_ps_per_sqrt_km are 0 or more")
        if self.dgd_ps and self.pmd_ps_per_sqrt_km:
            raise ValueError(f"{self.name}: give a stated DGD (dgd_ps) or a PMD coefficient (pmd_ps_per_sqrt_km), not both")
        if int(self.pmd_sections) != self.pmd_sections or self.pmd_sections < 1:
            raise ValueError(f"{self.name}: pmd_sections is a whole number, 1 or more")
        self.views = frozenset({"linear", "process"} if self.wavelength_nm is not None and not self.polarization_dependent else {"process"})

    @property
    def mean_dgd_ps(self) -> float:
        """The DGD stated, or the mean of the drawn one, ps."""
        return float(self.dgd_ps) if self.dgd_ps else mean_dgd_s(self.pmd_ps_per_sqrt_km, self.length_m) * 1e12

    @property
    def polarization_dependent(self) -> bool:
        """Whether it treats the two polarization components differently: with PMD, or a rotation at its output."""
        return self.mean_dgd_ps > 0 or self.output_rotation_deg != 0

    def _pmd_reach_s(self) -> float:
        """The longest delay its PMD's FIRs keep whole: half a stated DGD; five means of a drawn one, which its DGD passes with a
        probability of about 1e-13."""
        return self.mean_dgd_ps * 1e-12 * (0.5 if self.dgd_ps else 2.5)

    def _pmd_vectors(self, rng) -> np.ndarray:
        """The PMD vectors of a run (:mod:`linkelf.core.signal.optical.pmd`): the stated one, or the run's draw."""
        if self.dgd_ps:
            return linear_pmd_vector(self.dgd_ps * 1e-12, np.deg2rad(self.launch_angle_deg))
        if rng is None:
            raise ValueError(f"{self.name}: a drawn PMD comes from the run's generator; start from init_state")
        return draw_pmd_vectors(self.mean_dgd_ps * 1e-12, rng, int(self.pmd_sections))

    def jones_matrix(self, f_hz=0.0, vectors_s=None) -> np.ndarray:
        """Its Jones matrix at offsets ``f_hz`` from the carrier, the loss and the chromatic dispersion left out: the PMD's with
        ``vectors_s``, a run's draw (the state's ``"pmd_vectors_s"``; default the stated DGD's), and the output's rotation."""
        v = (self._pmd_vectors(None) if self.mean_dgd_ps > 0 else np.zeros((1, 3))) if vectors_s is None else vectors_s
        return rotation_jones(np.deg2rad(self.output_rotation_deg)) @ pmd_jones(f_hz, v)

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
        """The delay the FIRs add at a carrier wavelength: ``n_taps // 2`` samples, and the PMD's centre where it has one."""
        return self.n_taps_at(wavelength_m) // 2 + self._pmd_delay_samples()

    def _pmd_delay_samples(self) -> int:
        return pmd_fir(1 / self.timebase.dt_s, np.zeros((1, 3)), self._pmd_reach_s()).delay_samples if self.mean_dgd_ps > 0 else 0

    def fir_at(self, wavelength_m: float):
        """The loss and dispersion's FIR at a carrier wavelength (:func:`~linkelf.core.signal.optical.fiber.fiber_fir`)."""
        return fiber_fir(1 / self.timebase.dt_s, self.n_taps_at(wavelength_m), self.length_m, wavelength_m,
                         attenuation_db_per_km=self.attenuation_db_per_km, design=self.fir_design, **self._beta_args(wavelength_m))

    @property
    def taps(self):
        """The FIR's taps at ``wavelength_nm``; None when the wavelength comes from the carrier."""
        return None if self.wavelength_nm is None else self.fir_at(self.wavelength_nm * 1e-9).taps

    def stages(self) -> tuple:
        scalar = self.wavelength_nm is not None and not self.polarization_dependent
        return Filter("dispersion", self.forward, h=self._h if scalar else None), TransferCurve.linear()

    def _linear(self, f_hz) -> LinearView:
        if self.polarization_dependent:
            raise NotImplementedError(f"{self.name} maps two polarization components by a Jones matrix, which one response does not hold: "
                                      "read jones_matrix, or run it in the time domain")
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
        return {"pmd_vectors_s": self._pmd_vectors(rng)} if self.mean_dgd_ps > 0 else None

    def _polarized(self, y, state) -> np.ndarray:
        """The PMD's FIRs and the output's rotation on the two components, the last inputs kept in ``state``."""
        if "pmd_vectors_s" in state:
            if "pmd_taps" not in state:
                state["pmd_taps"] = pmd_fir(1 / self.timebase.dt_s, state["pmd_vectors_s"], self._pmd_reach_s()).taps
                state["pmd_history"] = np.zeros((2, state["pmd_taps"].shape[-1] - 1), dtype=complex)
            h, full = state["pmd_taps"], np.concatenate([state["pmd_history"], y], axis=-1)
            if y.shape[-1]:
                through = [[signal.oaconvolve(full[j], h[i, j], mode="valid") for j in range(2)] for i in range(2)]
                y = np.stack([through[0][0] + through[0][1], through[1][0] + through[1][1]])
            state["pmd_history"] = full[:, full.shape[-1] - (h.shape[-1] - 1):]
        if self.output_rotation_deg != 0:
            y = _apply_2x2(rotation_jones(np.deg2rad(self.output_rotation_deg)).astype(complex), y)
        return y

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        polarized = self.polarization_dependent
        if polarized and np.ndim(x) != 2:
            raise ValueError(f"{self.name}: a fiber with PMD or a rotation needs two polarization components; configure gives the link two")
        if state is None or "taps" not in state:
            if self.wavelength_nm is not None and not np.isclose(chunk.carrier_hz * self.wavelength_nm * 1e-9, SPEED_OF_LIGHT_M_S,
                                                                 rtol=1e-9, atol=0):
                raise ValueError(f"{self.name} is built for {self.wavelength_nm:g} nm, and the carrier is at "
                                 f"{SPEED_OF_LIGHT_M_S / chunk.carrier_hz * 1e9:g} nm")
            taps = self.fir_at(SPEED_OF_LIGHT_M_S / chunk.carrier_hz).taps
            if state is None and self.mean_dgd_ps > 0:
                state = {"pmd_vectors_s": self._pmd_vectors(None)}
            state = {**(state or {}), "carrier_hz": chunk.carrier_hz, "taps": taps,
                     "history": np.zeros((*np.shape(x)[:-1], taps.size - 1), dtype=complex)}
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved from {state['carrier_hz']:g} Hz to {chunk.carrier_hz:g} Hz")
        taps = state["taps"]
        if taps.size == 1:
            y = x * taps[0]
            if polarized:
                state = dict(state)
                y = self._polarized(y, state)
            return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))
        full = np.concatenate([state["history"], x], axis=-1)
        kernel = taps if full.ndim == 1 else taps[None, :]
        y = signal.oaconvolve(full, kernel, mode="valid", axes=-1) if chunk.n else np.zeros_like(x)
        state = {**state, "history": full[..., full.shape[-1] - (taps.size - 1):]}
        if polarized:
            y = self._polarized(y, state)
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


def _sum_of_taps(taps: np.ndarray, full: np.ndarray, n: int) -> np.ndarray:
    """The last ``n`` outputs of an FIR over ``full``, real, tap by tap: every sample's sum is made in the same order whatever the chunk,
    so the chunks do not show in the last bit (a transform's or a vector loop's would)."""
    first = full.shape[-1] - n
    out = np.zeros((*full.shape[:-1], n))
    for k in range(taps.size):
        out += taps[k] * full[..., first - k:first - k + n]
    return out


@dataclass
class MultimodeFiber(_OpticalPower, Block):
    """A length of graded-index multimode fiber: loss, chromatic dispersion on the field, then its mode groups, each with its own delay,
    whose powers add at the detector.

    What the profile, the glass and the launch give is :class:`~linkelf.core.signal.optical.multimode.GradedIndexFiber`'s, at the
    carrier's wavelength: the groups' delays and powers, and D and S. In a run:

    1. the field passes the chromatic dispersion, an FIR of ``n_taps`` complex taps as :class:`SingleModeFiber`'s, the laser's chirp with it:
       every mode carries the same field;
    2. its power, in each polarization component, is shared among the groups and each share delayed by its group's delay, an FIR of taps that
       are 0 or more (:func:`~linkelf.core.signal.optical.multimode.delays_fir`), and the shares add: the modes are orthogonal over the
       detector's face, so their beats cancel there;
    3. the output is a field whose power is that sum: its square root, with **no phase**. No single field leaves a multimode fiber.

    So what follows may use the power alone: a :class:`~linkelf.blocks.optical.Photodetector`, straight or through an
    :class:`~linkelf.blocks.optical.OpticalAttenuator` or a :class:`~linkelf.blocks.optical.Coupler` of plain loss. A block that acts on the
    field (another fiber, a ring, a modulator, a reflection) would find no chirp and a spectrum the light does not have, and would add in
    phase what adds in power: a :class:`~linkelf.blocks.link.Link` with one after this block is refused. Put a second span's length in this one.

    **A light-emitting diode's light** (:class:`~linkelf.blocks.optical.MicroLed`) is a power with no phase from the start, and wide: say its width, ``light_width_m``. Then steps 1 and 2 are one, on the power: every colour with its own delay in each of its groups
    (:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.wide_fir`). Such light fills every mode unless a launch says otherwise (``launch_spot_m=None``).

    Parameters
    ----------
    name : str
    timebase : TimeBase
    length_m : float, default 0
        0 is a through, the field untouched.
    fiber : GradedIndexFiber, optional
        The profile, its error and the launch. Default: the fiber whose exponent is best at 1060 nm, its scatter fitted to 4,000 MHz km there,
        so the average over fibers with that scatter.
    attenuation_db_per_km : float, default 0
        Loss in dB/km (power).
    wavelength_nm : float, optional
        The carrier's wavelength, for :meth:`intensity_response`; a run then refuses another. None: the first chunk's.
    n_taps : int, optional
        Taps of the chromatic dispersion's FIR. Default: a power of 2, at least 4 times the response's length and 256.
    light_width_m : float, default 0
        The full width at half its height, in wavelength, of a light-emitting diode's spectrum. 0: a laser's line, a field.

    Notes
    -----
    Not modelled: modal noise (a connector or a detector that takes some modes and not others), mode partition (a laser's modes at different
    wavelengths, their powers moving), modes changing into one another, the higher groups' extra loss, crosstalk between a multicore
    fiber's cores. A launch is the fiber's ``launch_spot_m`` or ``powers``, the same for every polarization component and at every moment.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 32e9, samples_per_ui=32)
    >>> mmf = MultimodeFiber("mmf", tb, length_m=50.0, attenuation_db_per_km=1.0, wavelength_nm=1060.0)
    >>> round(mmf.dispersion_at(1060e-9)[0], 1), round(mmf.fiber.modal_bandwidth_hz_m(1060e-9) / 1e9)
    (-32.8, 4000)
    >>> round(float(20 * np.log10(abs(mmf.intensity_response(16e9)))), 2)            # the detected signal at the Nyquist frequency, dB
    -0.24
    """

    name: str
    timebase: TimeBase
    length_m: float = 0.0
    fiber: GradedIndexFiber | None = None
    attenuation_db_per_km: float = 0.0
    wavelength_nm: float | None = None
    n_taps: int | None = None
    light_width_m: float = 0.0
    KNOBS = (Knob("length_m", "value", "m"), Knob("attenuation_db_per_km", "value", "dB/km"))
    views = frozenset({"process"})
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if not (0 <= self.length_m < np.inf and 0 <= self.attenuation_db_per_km < np.inf):
            raise ValueError(f"{self.name}: length_m and attenuation_db_per_km are 0 or more")
        if not 0 <= self.light_width_m < 100e-9:
            raise ValueError(f"{self.name}: light_width_m is a spectrum's width in m, 0 or more and below 100 nm, not {self.light_width_m!r}")
        if self.fiber is None:
            self.fiber = GradedIndexFiber.for_wavelength(1060e-9).with_bandwidth(4000e9, 1060e-9)
        if not isinstance(self.fiber, GradedIndexFiber):
            raise ValueError(f"{self.name}: fiber is a GradedIndexFiber, not {type(self.fiber).__name__}")
        if self.n_taps is not None and int(self.n_taps) < 1:
            raise ValueError(f"{self.name}: n_taps is 1 or more, not {self.n_taps!r}")

    @property
    def sums_powers(self) -> bool:
        """Whether its output is a sum of powers with no phase: with any length."""
        return self.length_m > 0 and not self.bypass

    def dispersion_at(self, wavelength_m: float) -> tuple[float, float]:
        """D and S at a wavelength, ps/(nm km) and ps/(nm^2 km), from the profile and the glass."""
        return self.fiber.chromatic_dispersion(wavelength_m)

    def _beta_args(self, wavelength_m: float) -> dict:
        d, s = self.dispersion_at(wavelength_m)
        return {"dispersion_ps_per_nm_km": d, "slope_ps_per_nm2_km": s}

    def fir_at(self, wavelength_m: float):
        """The loss and the chromatic dispersion's FIR on the field (:func:`~linkelf.core.signal.optical.fiber.fiber_fir`)."""
        fs, kw = 1 / self.timebase.dt_s, self._beta_args(wavelength_m)
        n = self.n_taps
        if n is None:
            n = max(256, 1 << max(0, int(np.ceil(np.log2(max(4 * fiber_spread_s(fs, self.length_m, wavelength_m, **kw) * fs, 1.0))))))
        return fiber_fir(fs, n, self.length_m, wavelength_m, attenuation_db_per_km=self.attenuation_db_per_km, **kw)

    def group_fir_at(self, wavelength_m: float) -> tuple:
        """The FIR on the power, the mode groups' and a wide spectrum's colours' with them: ``(taps, delay_samples)``, taps of 0 or more that sum to 1."""
        if self.light_width_m > 0:
            return self.fiber.wide_fir(self.length_m, wavelength_m, self.light_width_m, self.timebase.dt_s)
        g = self.fiber.groups(wavelength_m)
        t = (g.delay_s_per_m - g.power @ g.delay_s_per_m) * self.length_m
        return delays_fir(t, g.power, self.timebase.dt_s, scatter_s=self.fiber.delay_scatter_s_per_m * self.length_m)

    def delay_samples_at(self, wavelength_m: float) -> int:
        """The delay its FIRs add at a carrier wavelength, samples."""
        if self.length_m == 0:
            return 0
        return self.group_fir_at(wavelength_m)[1] + (0 if self.light_width_m > 0 else self.fir_at(wavelength_m).delay_samples)

    def intensity_response(self, f_hz, *, chirp_alpha: float = 0.0) -> np.ndarray:
        """The detected response to a small modulation of the light's power, 1 at DC, its delay taken out: the chromatic dispersion's with a
        transmitter's chirp factor (:func:`~linkelf.core.signal.optical.fiber.dispersion_intensity_response`) times the groups'
        (:meth:`~linkelf.core.signal.optical.multimode.GradedIndexFiber.modal_response`). It takes ``wavelength_nm``."""
        if self.wavelength_nm is None:
            raise ValueError(f"{self.name} takes its wavelength from the carrier: give wavelength_nm for its response")
        lam = self.wavelength_nm * 1e-9
        if self.light_width_m > 0:
            if chirp_alpha:
                raise ValueError(f"{self.name}: a light-emitting diode's light has no chirp")
            return self.fiber.wide_response(f_hz, self.length_m, lam, self.light_width_m)
        return (dispersion_intensity_response(f_hz, self.length_m, lam, chirp_alpha=chirp_alpha, **self._beta_args(lam))
                * self.fiber.modal_response(f_hz, self.length_m, lam))

    def stages(self) -> tuple:
        return (Filter("dispersion"), TransferCurve("powers", self.forward, curve=np.abs, takes="field, sqrt(W)", gives="field without phase, sqrt(W)"),
                Filter("mode groups"))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if self.length_m == 0:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables=_PowerReport(x))
        if state is None:
            lam = SPEED_OF_LIGHT_M_S / chunk.carrier_hz
            if self.wavelength_nm is not None and not np.isclose(lam, self.wavelength_nm * 1e-9, rtol=1e-9, atol=0):
                raise ValueError(f"{self.name} is built for {self.wavelength_nm:g} nm, and the carrier is at {lam * 1e9:g} nm")
            groups = self.group_fir_at(lam)[0]
            taps = np.array([10 ** (-self.attenuation_db_per_km * self.length_m / 1e3 / 20)], dtype=complex) if self.light_width_m > 0 else self.fir_at(lam).taps
            shape = np.shape(x)[:-1]
            state = {"carrier_hz": chunk.carrier_hz, "taps": taps, "group_taps": groups,
                     "history": np.zeros((*shape, taps.size - 1), dtype=complex), "power_history": np.zeros((*shape, groups.size - 1))}
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved during the run, from {state['carrier_hz']:g} to {chunk.carrier_hz:g} Hz")
        n, h, g = chunk.n, state["taps"], state["group_taps"]
        full = np.concatenate([state["history"], x], axis=-1)
        re = _sum_of_taps(h.real, full.real, n) - _sum_of_taps(h.imag, full.imag, n)
        im = _sum_of_taps(h.real, full.imag, n) + _sum_of_taps(h.imag, full.real, n)
        power = np.concatenate([state["power_history"], re * re + im * im], axis=-1)
        y = np.sqrt(_sum_of_taps(g, power, n)).astype(complex)
        state = {**state, "history": full[..., full.shape[-1] - (h.size - 1):], "power_history": power[..., power.shape[-1] - (g.size - 1):]}
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=n, observables=_PowerReport(y))


@dataclass
class ImagingFiber(_OpticalPower, Block):
    """A length of imaging fiber's core for a light-emitting diode's light: loss, and the spread its glass and its angles give a pulse of power.

    The light it takes has no phase: tens of nanometres wide, spontaneous, in very many modes (:class:`~linkelf.blocks.optical.MicroLed`). So it acts on the power alone, by
    :class:`~linkelf.core.signal.optical.imaging_fiber.StepCore`'s taps of 0 or more, every colour with its own delay by the glass's whole curve and every angle with its own, and hands on the root of
    the power with no phase, as it came: a block that acts on the field is refused after it, and a second
    span's length goes into this one, since each colour is as late in the second as in the first, which two blocks in a row would take as chance.

    A laser's field is no light for it: a narrow line in a few modes beats, and disperses as a field (:class:`SingleModeFiber`, :class:`MultimodeFiber`). A link that feeds it one is refused.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    length_m : float, default 0
        0 is a through.
    width_m : float, default 20e-9
        The light's spectrum's full width at half its height, in wavelength; its middle is the carrier's.
    core : StepCore, optional
        The core and how the light fills it. Default: a 4 um silica core with no spread of angles.
    attenuation_db_per_m : float, default 0.2
        Loss, of the power.

    Raises
    ------
    ValueError
        A value out of its range.

    Notes
    -----
    Not modelled: light that crosses between cores (crosstalk), the loss's own colour, the coupling at either end, which an :class:`OpticalAttenuator` holds.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 4e9, samples_per_ui=32)
    >>> f = ImagingFiber("fiber", tb, length_m=10.0)
    >>> round(f.loss_db, 1), round(float(20 * np.log10(abs(f.intensity_response(2e9, 430e-9)))), 1)       # dB; the detected signal at 4 Gb/s's Nyquist frequency
    (2.0, -4.0)
    """

    name: str
    timebase: TimeBase
    length_m: float = 0.0
    width_m: float = 20e-9
    core: StepCore | None = None
    attenuation_db_per_m: float = 0.2
    KNOBS = (Knob("length_m", "value", "m"), Knob("attenuation_db_per_m", "value", "dB/m"))
    views = frozenset({"process"})
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if not (0 <= self.length_m < np.inf and 0 <= self.attenuation_db_per_m < np.inf):
            raise ValueError(f"{self.name}: length_m and attenuation_db_per_m are 0 or more")
        if not 0 <= self.width_m < 100e-9:
            raise ValueError(f"{self.name}: width_m is a spectrum's width in m, 0 or more and below 100 nm, not {self.width_m!r}")
        if self.core is None:
            self.core = StepCore()
        if not isinstance(self.core, StepCore):
            raise ValueError(f"{self.name}: core is a StepCore, not {type(self.core).__name__}")

    @property
    def sums_powers(self) -> bool:
        """Whether its output is a sum of powers with no phase: with any length."""
        return self.length_m > 0 and not self.bypass

    @property
    def loss_db(self) -> float:
        return float(self.attenuation_db_per_m * self.length_m)

    def fir_at(self, wavelength_m: float) -> tuple:
        """Its taps on the power at a wavelength, ``(taps, delay_samples)``, the loss in them."""
        taps, at = self.core.fir(self.length_m, wavelength_m, self.width_m, self.timebase.dt_s)
        return taps * 10 ** (-self.loss_db / 10), at

    def intensity_response(self, f_hz, wavelength_m: float) -> np.ndarray:
        """The detected response over its value at DC, its delay taken out."""
        return self.core.response(f_hz, self.length_m, wavelength_m, self.width_m)

    def stages(self) -> tuple:
        return (TransferCurve("powers", self.forward, curve=np.abs, takes="field, sqrt(W)", gives="field without phase, sqrt(W)"), Filter("colours and angles"))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return None

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if self.length_m == 0:
            return ProcessResult(out=chunk, state=state, consumed=chunk.n, observables=_PowerReport(x))
        if state is None:
            taps = self.fir_at(SPEED_OF_LIGHT_M_S / chunk.carrier_hz)[0]
            state = {"carrier_hz": chunk.carrier_hz, "taps": taps, "history": np.zeros((*np.shape(x)[:-1], taps.size - 1))}
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved during the run, from {state['carrier_hz']:g} to {chunk.carrier_hz:g} Hz")
        g = state["taps"]
        power = np.concatenate([state["history"], x.real * x.real + x.imag * x.imag], axis=-1)
        y = np.sqrt(_sum_of_taps(g, power, chunk.n)).astype(complex)
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state={**state, "history": power[..., power.shape[-1] - (g.size - 1):]}, consumed=chunk.n, observables=_PowerReport(y))

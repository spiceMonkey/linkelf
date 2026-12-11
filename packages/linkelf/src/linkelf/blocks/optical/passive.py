"""Passive optical parts: the coupler, the attenuator and pairs of reflections.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

import numpy as np

from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter, TransferCurve
from linkelf.core.signal.optical.polarization import rotation_jones
from linkelf.core.signal.optical.reflections import round_trip_delay_s
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_OpticalPower, _PowerReport, _apply_2x2, _check_grid, _field_chunk,
                                           _phase_setting)

__all__ = ["Coupler", "OpticalAttenuator", "ReflectionPair", "Reflections"]


@dataclass
class Coupler(_OpticalPower, Block):
    """The coupling interface between a laser and a modulator: a coupling loss and a polarization loss.

    With one polarization component the field is scaled by 10^(-(loss_db + polarization_loss_db) / 20): the link carries
    the polarization the modulator takes, and the light outside it is lost. With two, the coupling loss scales both and a
    Jones matrix J acts on the pair: ``jones`` if given, or else the rotation by the misalignment theta that leaves
    cos^2 theta = 10^(-polarization_loss_db / 10) of the power in the first component and the rest in the second, where a
    polarization-selective block after it (a TE modulator) drops it and a photodetector still counts it.

    Parameters
    ----------
    name : str
    loss_db : float, default 0
        Coupling loss, both components.
    polarization_loss_db : float, default 0
        Loss into the polarization the link carries.
    jones : array_like, optional
        A 2x2 complex Jones matrix, in place of the rotation. The block is then polarization-dependent, so the link carries
        two components.

    Notes
    -----
    Its linear view (one component, no ``jones``) is the scalar above. Not modelled: its reflectance and its wavelength
    dependence (later).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> c = Coupler("cpl", loss_db=1.0, polarization_loss_db=2.0)
    >>> x = Chunk(np.full(3, 1e-2 + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> y = c.process(x, None).out.values
    >>> round(float(10 * np.log10(np.abs(y[0]) ** 2 / 1e-4)), 9)
    -3.0
    >>> two = Chunk(np.stack([x.values, 0 * x.values]), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> p = np.abs(c.process(two, None).out.values[:, 0]) ** 2 / 1e-4
    >>> np.round(10 * np.log10(p), 9).tolist(), round(float(10 * np.log10(p.sum())), 9)
    ([-3.0, -5.329234333], -1.0)
    """

    name: str
    loss_db: float = 0.0
    polarization_loss_db: float = 0.0
    jones: object = None
    KNOBS = (Knob("loss_db", "value", "dB"), Knob("polarization_loss_db", "value", "dB"))
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if self.loss_db < 0 or self.polarization_loss_db < 0:
            raise ValueError(f"{self.name}: a loss is 0 dB or more")
        if self.jones is not None:
            self.jones = np.asarray(self.jones, dtype=complex)
            if self.jones.shape != (2, 2):
                raise ValueError(f"{self.name}: a Jones matrix is 2x2, not {self.jones.shape}")
        self.views = frozenset({"linear", "process"} if self.jones is None else {"process"})

    @property
    def polarization_dependent(self) -> bool:
        """With a Jones matrix: the link then carries two components."""
        return self.jones is not None

    def jones_matrix(self) -> np.ndarray:
        """The 2x2 matrix that acts on two components, the coupling loss included."""
        if self.jones is not None:
            j = self.jones
        else:
            c = 10.0 ** (-self.polarization_loss_db / 20.0)
            s = np.sqrt(max(0.0, 1.0 - c * c))
            j = np.array([[c, -s], [s, c]], dtype=complex)
        return 10.0 ** (-self.loss_db / 20.0) * j

    def stages(self) -> tuple:
        return Filter("coupling", self.forward, h=self._h if "linear" in self.views else None), TransferCurve.linear()

    def _linear(self, f_hz) -> LinearView:
        if self.jones is not None:
            raise NotImplementedError(f"{self.name}: a Jones matrix has no one-component linear view")
        f_hz = np.asarray(f_hz, dtype=float)
        g = 10.0 ** (-(self.loss_db + self.polarization_loss_db) / 20.0)
        return LinearView(f_hz=f_hz, h=np.full(f_hz.shape, g, dtype=complex), note="on the field, one component")

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if np.ndim(x) == 1:
            if self.jones is not None:
                raise ValueError(f"{self.name}: a Jones matrix needs two polarization components; configure gives the link two")
            y = x * 10.0 ** (-(self.loss_db + self.polarization_loss_db) / 20.0)
        else:
            y = self.jones_matrix() @ x
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))


@dataclass
class OpticalAttenuator(_OpticalPower, Block):
    """A loss on the field: every component scaled by 10^(-loss_db / 20).

    Parameters
    ----------
    name : str
    loss_db : float, default 0
        Power loss in dB, 0 or more.

    Examples
    --------
    >>> OpticalAttenuator("voa", 3.0).linear([0.0]).h.round(6).tolist()
    [(0.707946+0j)]
    """

    name: str
    loss_db: float = 0.0
    views = frozenset({"linear", "process"})
    KNOBS = (Knob("loss_db", "value", "dB"),)
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if self.loss_db < 0:
            raise ValueError(f"{self.name}: a loss is 0 dB or more")

    def stages(self) -> tuple:
        return Filter("loss", self.forward, h=self._h), TransferCurve.linear()

    def _linear(self, f_hz) -> LinearView:
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.full(f_hz.shape, 10.0 ** (-self.loss_db / 20.0), dtype=complex), note="on the field")

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        y = _field_chunk(self.name, chunk).values * 10.0 ** (-self.loss_db / 20.0)
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))


@dataclass(frozen=True, eq=False)
class ReflectionPair:
    """Two reflections a fiber length apart, which send a weak copy of the field after it.

    Light reflected backwards at the second point and forwards again at the first reaches the receiver a round trip
    tau = 2 n_g d / c late (:func:`~linkelf.core.signal.optical.reflections.round_trip_delay_s`), its field sqrt(R1 R2) times the fiber's
    loss over the extra 2 d, with the carrier phase theta.

    Parameters
    ----------
    reflectance1_db, reflectance2_db : float
        Power reflectances in dB, below 0 (-26 dB for a connector, -55 dB for a good one).
    spacing_m : float
        d, the fiber between them, 0 or more.
    group_index : float, default 1.4677
        n_g of that fiber (a standard single-mode fiber's at 1310 nm).
    attenuation_db_per_km : float, default 0
        The fiber's loss, taken over the round trip 2 d.
    phase_rad : float, "carrier" or "random", default "carrier"
        theta. "carrier": -2 pi f_c tau, the round trip's phase at the carrier, fixed by the spacing; "random": uniform in
        [0, 2 pi), drawn per run from the block's generator; a number: that phase (to sweep the worst case).
    polarization_factor : float, default 1
        The overlap of the copy's polarization with the signal's, in [0, 1]; 1, aligned, is the worst case. With one
        component the copy's field is scaled by it; with two the copy is rotated by arccos of it, so its power is kept.
    jones : array_like, optional
        A 2x2 Jones matrix on the copy, in place of the rotation: the block is then polarization-dependent, so the link
        carries two components.
    """

    reflectance1_db: float
    reflectance2_db: float
    spacing_m: float
    group_index: float = 1.4677
    attenuation_db_per_km: float = 0.0
    phase_rad: object = "carrier"
    polarization_factor: float = 1.0
    jones: object = None

    def __post_init__(self):
        if not (self.reflectance1_db < 0 and self.reflectance2_db < 0):
            raise ValueError("a reflectance is below 0 dB")
        if self.spacing_m < 0 or not self.group_index > 0 or self.attenuation_db_per_km < 0:
            raise ValueError("spacing_m and attenuation_db_per_km are 0 or more, group_index more than 0")
        if not 0.0 <= self.polarization_factor <= 1.0:
            raise ValueError("polarization_factor is in [0, 1]")
        object.__setattr__(self, "phase_rad", _phase_setting("phase_rad", self.phase_rad))
        if self.jones is not None:
            j = np.asarray(self.jones, dtype=complex)
            if j.shape != (2, 2):
                raise ValueError(f"a Jones matrix is 2x2, not {j.shape}")
            object.__setattr__(self, "jones", j)

    @property
    def delay_s(self) -> float:
        """tau = 2 n_g d / c."""
        return float(round_trip_delay_s(self.spacing_m, self.group_index))

    @property
    def copy_amplitude(self) -> float:
        """The copy's field over the signal's: sqrt(R1 R2) times the loss over 2 d."""
        return float(10.0 ** ((self.reflectance1_db + self.reflectance2_db) / 20.0
                              - self.attenuation_db_per_km * 2.0 * self.spacing_m / 1e3 / 20.0))

    @property
    def main_transmission(self) -> float:
        """The signal's field through both points, sqrt((1 - R1) (1 - R2))."""
        r1, r2 = 10.0 ** (self.reflectance1_db / 10.0), 10.0 ** (self.reflectance2_db / 10.0)
        return float(np.sqrt((1.0 - r1) * (1.0 - r2)))


@dataclass
class Reflections(_OpticalPower, Block):
    """Reflections along a fiber and the multipath interference (MPI) they cause: delayed copies of the field.

    E_out(t) = T (E(t) + sum_k a_k J_k E(t - tau_k) exp(j theta_k)), one term per :class:`ReflectionPair`: a_k its
    :attr:`~ReflectionPair.copy_amplitude`, tau_k its round trip, theta_k its phase, J_k its polarization factor (one
    component) or rotation or Jones matrix (two), and T the product of the pairs' main-path transmissions, the
    (1 - R) losses. Copies of copies, of order R^2, are left out, and pairs act independently.

    The delayed copy carries the laser's phase of tau earlier, so the photodiode turns the laser's phase noise into
    intensity noise: in the incoherent regime (tau much longer than the coherence time) a noise of variance 2 R1 R2 P_s P_d
    (:func:`~linkelf.core.noise.optical.mpi.mpi_intensity_variance_w2`), in the coherent regime a slow offset within
    +-2 sqrt(R1 R2) P set by theta. The field model needs no switch between them.

    Each delay is a whole number of samples, the nearest to tau (a quarter of a millimetre of fiber at 8 samples per
    UI and 106 GBd, finer than any spacing is known); the carrier phase "carrier" uses the exact tau. The last samples
    are carried across chunks in a buffer as long as the longest delay, microseconds of field at the engine's rate, so
    the result does not depend on how a run is cut into chunks, to the last bit. Before the run there was no light: the
    first tau of a run has no copy.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    pairs : ReflectionPair or tuple of them
        One or more.
    copied : tuple of int, optional
        The pairs whose copy is applied, by their place in ``pairs``; the others keep only their main path's loss. None: every pair.
        The statistical engine's noiseless pass leaves out the copies it takes as MPI noise (:meth:`quiet`).
    through_loss : bool, default True
        Whether the signal loses the (1 - R) of each pair's points, T. False: T = 1, for points whose loss a block of their own
        already holds (a connection's insertion loss, :func:`~linkelf.system.optical_channel.channel_blocks`).

    Notes
    -----
    Not modelled: light reflected back into the laser (optical feedback), reflections of other
    lanes, a delay that is not a whole number of samples.

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=8)
    >>> mpi = Reflections("mpi", tb, ReflectionPair(-20.0, -20.0, 0.1, phase_rad=0.0))
    >>> mpi.delays_samples(), round(mpi.main_transmission ** 2, 6)
    ((416,), 0.9801)
    >>> x = Chunk(np.full(420, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> p = np.abs(mpi.process(x, mpi.init_state(tb, np.random.default_rng(1))).out.values) ** 2 / 1e-3
    >>> np.round(p[[0, 415, 416, 419]], 6).tolist()                       # 0.9801 until the copy arrives, then 0.9801 * 1.01^2
    [0.9801, 0.9801, 0.9998, 0.9998]
    """

    name: str
    timebase: TimeBase
    pairs: object = ()
    copied: tuple | None = None
    through_loss: bool = True
    views = frozenset({"process"})
    KNOBS = (Knob("pairs", "value"),)
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        pairs = (self.pairs,) if isinstance(self.pairs, ReflectionPair) else tuple(self.pairs)
        if not pairs or not all(isinstance(p, ReflectionPair) for p in pairs):
            raise ValueError(f"{self.name}: give one ReflectionPair or more")
        self.pairs = pairs
        if self.copied is not None:
            self.copied = tuple(int(k) for k in self.copied)
            if any(not 0 <= k < len(pairs) for k in self.copied) or len(set(self.copied)) != len(self.copied):
                raise ValueError(f"{self.name}: copied names pairs by their place, 0 to {len(pairs) - 1}, each once")

    def quiet(self) -> "Reflections":
        """The same reflections with no copy: the main path's loss alone. The copies' interference is the MPI noise that the
        statistical engine adds per level (:func:`~linkelf.core.noise.optical.mpi.mpi_beat_phasors`)."""
        return dataclasses.replace(self, copied=())

    def _applied(self) -> tuple:
        return tuple(range(len(self.pairs))) if self.copied is None else self.copied

    @property
    def polarization_dependent(self) -> bool:
        """When a pair has a Jones matrix: the link then carries two components."""
        return any(p.jones is not None for p in self.pairs)

    def delays_samples(self) -> tuple[int, ...]:
        """Each pair's delay on the sample grid, the nearest whole number of samples to its tau."""
        fs = 1 / self.timebase.dt_s
        return tuple(int(round(p.delay_s * fs)) for p in self.pairs)

    @property
    def main_transmission(self) -> float:
        """T, the signal's field through every pair (1 without ``through_loss``)."""
        if not self.through_loss:
            return 1.0
        return float(np.prod([p.main_transmission for p in self.pairs]))

    def phases_rad(self, carrier_hz, draws=None) -> np.ndarray:
        """Each pair's theta at a carrier frequency, with ``draws`` the run's draws for the random ones."""
        out = []
        for k, p in enumerate(self.pairs):
            if p.phase_rad == "carrier":
                out.append(float(np.mod(-2.0 * np.pi * float(carrier_hz) * p.delay_s, 2.0 * np.pi)))
            elif p.phase_rad == "random":
                if draws is None:
                    raise ValueError(f"{self.name}: a random phase is drawn from the run's generator; start from init_state")
                out.append(float(draws[k]))
            else:
                out.append(float(p.phase_rad))
        return np.asarray(out)

    def _copies(self, carrier_hz, components: int, draws) -> list:
        out = []
        for p, theta in zip(self.pairs, self.phases_rad(carrier_hz, draws)):
            c = p.copy_amplitude * np.exp(1j * theta)
            if components == 1:
                if p.jones is not None:
                    raise ValueError(f"{self.name}: a Jones matrix needs two polarization components; configure gives the link two")
                out.append(c * p.polarization_factor)
            else:
                m = p.jones if p.jones is not None else rotation_jones(np.arccos(p.polarization_factor))
                out.append(c * np.asarray(m, dtype=complex))
        return out

    def stages(self) -> tuple:
        return Filter("copies", self.forward), TransferCurve.linear()

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"draws": rng.uniform(0.0, 2.0 * np.pi, len(self.pairs)), "history": None, "carrier_hz": None, "copies": None}

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        state = dict(state) if state is not None else {"draws": None, "history": None, "carrier_hz": None, "copies": None}
        delays = self.delays_samples()
        longest = max(delays)
        if state["history"] is None:
            state["copies"] = self._copies(chunk.carrier_hz, 1 if np.ndim(x) == 1 else 2, state["draws"])
            state["carrier_hz"] = chunk.carrier_hz
            state["history"] = np.zeros((*np.shape(x)[:-1], longest), dtype=complex)
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved from {state['carrier_hz']:g} Hz to {chunk.carrier_hz:g} Hz")
        elif state["history"].shape[:-1] != np.shape(x)[:-1]:
            raise ValueError(f"{self.name}: the field's components changed during the run")
        n = chunk.n
        full = np.concatenate([state["history"], x], axis=-1)
        y = np.array(x, dtype=complex)
        applied = self._applied()
        for k, (d, c) in enumerate(zip(delays, state["copies"])):
            if k not in applied:
                continue
            seg = full[..., longest - d:longest - d + n]
            y = y + (c * seg if np.ndim(x) == 1 else _apply_2x2(c, seg))
        y = self.main_transmission * y
        state["history"] = full[..., full.shape[-1] - longest:]
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=n, observables=_PowerReport(y))

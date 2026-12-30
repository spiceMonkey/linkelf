"""Passive optical parts: the coupler, the attenuator, pairs of reflections and the add-drop ring filter.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

import numpy as np

from linkelf.blocks.base import Block, Knob, LinearView, ProcessResult
from linkelf.blocks.stages import Filter, Source, TransferCurve
from linkelf.core.signal.optical.microring import (RingRates, add_drop_rates, micro_ring_new, micro_ring_read,
                                                   ring_add_drop_transmission)
from linkelf.core.signal.optical.polarization import rotation_jones
from linkelf.core.signal.optical.reflections import round_trip_delay_s
from linkelf.core.types import Chunk, SettingUpdate, TimeBase
from linkelf.blocks.optical.common import (_OpticalPower, _PowerReport, _apply_2x2, _check_grid, _field_chunk,
                                           _phase_setting)

__all__ = ["Coupler", "OpticalAttenuator", "ReflectionPair", "Reflections", "RingFilter"]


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

    A step in the loss: from UI ``step_ui`` of the run on (sample ``step_ui`` M of the field that
    reaches the block, the run's own time), the loss is ``loss_db + step_db``, as a test's variable attenuator moved at that instant;
    before it, ``loss_db``. A receiver that acquires its clock at its operating power and keeps its loop's coefficients as the power
    falls is counted this way: the loop pulls in before the step, the count after it. The step is instantaneous: whatever follows the
    block (a reflection's copies, an AC coupling, a loop) settles from it as it would. A stepped attenuator has no linear view (one
    loss would misstate the run either side of the step), so the statistical engine refuses a link that holds one, naming it, and
    :func:`~linkelf.system.lower.lower` does too; the time-domain engine runs it.

    Parameters
    ----------
    name : str
    loss_db : float, default 0
        Power loss in dB, 0 or more.
    step_ui : int, optional
        The UI of the run from which the loss is ``loss_db + step_db``; None, the default: no step, the loss constant (the block as
        before the decision, to the bit).
    step_db : float, default 0
        The loss's change at the step, dB: positive lowers the power. ``loss_db + step_db`` is 0 or more. Given only with
        ``step_ui``.

    Raises
    ------
    ValueError
        A loss below 0 dB, before or after the step; a step's UI that is not a whole number of 0 or more; a ``step_db`` that is not
        finite, or not 0 with no ``step_ui``.

    Examples
    --------
    >>> OpticalAttenuator("voa", 3.0).linear([0.0]).h.round(6).tolist()
    [(0.707946+0j)]
    >>> tb = TimeBase(ui_s=1e-11, samples_per_ui=2)
    >>> x = Chunk(np.ones(8, dtype=complex), 0, tb, "field", "sqrt(W)", carrier_hz=229e12)
    >>> y = OpticalAttenuator("voa", 0.0, step_ui=2, step_db=20.0).process(x, None).out.values
    >>> np.abs(y).round(6).tolist()
    [1.0, 1.0, 1.0, 1.0, 0.1, 0.1, 0.1, 0.1]
    """

    name: str
    loss_db: float = 0.0
    step_ui: int | None = None
    step_db: float = 0.0
    views = frozenset({"linear", "process"})
    KNOBS = (Knob("loss_db", "value", "dB"),)
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if self.loss_db < 0:
            raise ValueError(f"{self.name}: a loss is 0 dB or more")
        if self.step_ui is None:
            if self.step_db != 0:
                raise ValueError(f"{self.name}: step_db {self.step_db!r} needs the UI of its step, step_ui")
            return
        if isinstance(self.step_ui, bool) or not isinstance(self.step_ui, (int, np.integer)) or int(self.step_ui) < 0:
            raise ValueError(f"{self.name}: step_ui is a whole number of UI, 0 or more, not {self.step_ui!r}")
        if not np.isfinite(float(self.step_db)):
            raise ValueError(f"{self.name}: step_db is finite, not {self.step_db!r}")
        if self.loss_db + self.step_db < 0:
            raise ValueError(f"{self.name}: a loss is 0 dB or more, and after the step it is {self.loss_db + self.step_db:g} dB")
        self.views = frozenset({"process"})                      # no one linear view: the loss steps

    @property
    def steps(self) -> bool:
        """Whether its loss steps during the run (``step_ui`` given)."""
        return self.step_ui is not None

    def stages(self) -> tuple:
        if self.steps:                                           # a time-domain-only stage: the statistical engine refuses it
            return Filter("loss_step", self.forward, h=None), TransferCurve.linear()
        return Filter("loss", self.forward, h=self._h), TransferCurve.linear()

    def _linear(self, f_hz) -> LinearView:
        if self.steps:
            raise NotImplementedError(f"{self.name}: its loss steps from {self.loss_db:g} dB to {self.loss_db + self.step_db:g} dB at UI "
                                      f"{int(self.step_ui)}, so no one linear view describes it; the time-domain engine runs it")
        f_hz = np.asarray(f_hz, dtype=float)
        return LinearView(f_hz=f_hz, h=np.full(f_hz.shape, 10.0 ** (-self.loss_db / 20.0), dtype=complex), note="on the field")

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        if not self.steps:
            y = x * 10.0 ** (-self.loss_db / 20.0)
        else:                                                    # the loss before and from the step's sample
            at = int(self.step_ui) * int(chunk.timebase.samples_per_ui) - int(chunk.start)
            before, after = 10.0 ** (-self.loss_db / 20.0), 10.0 ** (-(self.loss_db + self.step_db) / 20.0)
            if at <= 0:
                y = x * after
            elif at >= chunk.n:
                y = x * before
            else:
                y = x * np.where(np.arange(chunk.n) < at, before, after)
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
        pairs = tuple(self.pairs[k] for k in self._applied())
        declared = (Source("reflections", what="interference", declares=pairs),) if pairs else ()     # added by the next stage's code
        return (*declared, Filter("copies", self.forward), TransferCurve.linear())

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


_PORTS = ("drop", "through")


@dataclass
class RingFilter(_OpticalPower, Block):
    """An add-drop ring between two buses, a wavelength demultiplexer's filter: field in, the drop port's (or the through port's)
    field out.

    The ring couples to the input bus at 1/tau_e and to the drop bus at 1/tau_d, and loses 1/tau_l; its amplitude follows the
    coupled-mode equation da/dt = (j w0 - 1/tau) a + kappa_e s_in, 1/tau = 1/tau_e + 1/tau_d + 1/tau_l, and the two ports carry
    s_through = s_in - kappa_e a and s_drop = -kappa_d a, kappa = sqrt(2 / tau) of each coupling. It is the all-pass ring with the
    drop coupling as one more loss (:func:`~linkelf.core.signal.optical.microring.micro_ring_read`, exact for a field held over each
    sample, stable for any step, both ports read at the middle of each sample's hold), so
    s_drop = sqrt(tau_e / tau_d) (s_through - s_in). In the steady state
    (:func:`~linkelf.core.signal.optical.microring.ring_add_drop_transmission`) the drop passes 4 / (tau_e tau_d) / (1/tau^2 + w0^2)
    of the power: (1 - Q_L / Q_i)^2 on resonance for equal couplings, and a neighbour df away is isolated by
    10 log10(1 + (2 df / FWHM)^2) dB (B. E. Little et al., "Microring resonator channel dropping filters", J. Lightwave Technol.
    15(6), 1997). The drop's loss on resonance follows from the linewidth and the intrinsic Q, not set beside them, so a wider
    filter loses less and isolates less.

    A ring's resonances repeat every free spectral range, and far from one the others add: with ``fsr_hz`` the steady state is the
    ring of that round trip, every order (:func:`~linkelf.core.signal.optical.microring.ring_add_drop_transmission`), and a
    neighbour df away is isolated by 10 log10(1 + 4 rho sin^2(pi df / FSR) / (1 - rho)^2) dB, rho = exp(-pi FWHM / FSR): 26.45 dB
    at 1,200 GHz for 57.2 GHz and an FSR of 1.99 THz, where one resonance gives 32.5 dB and the nearest order alone 28.8 dB. In time
    the block runs the resonance nearest the carrier, with its sign, and adds the other orders as their steady response at the
    carrier (they are far wider than a lane's band from it), so a still field gives the exact ring.

    The ring is linear in the field, so its curve is the identity; it filters the field's envelope about the
    chunk's carrier, which a neighbour's lane, on a carrier of its own, sees at its own detuning (``resonance_hz``). The run's
    first sample starts the ring in its steady state, and its amplitude is carried across chunks.

    Parameters
    ----------
    name : str
    timebase : TimeBase
    linewidth_hz : float
        FWHM of the resonance, Hz: f_res / Q_L, Q_L the loaded Q with both buses.
    q_intrinsic : float, default inf
        Q_i, the ring's own loss (an undoped filter ring's is tens of thousands; inf a lossless ring).
    drop_share : float, default 0.5
        The drop bus's share of the coupling 1/tau - 1/tau_l, in (0, 1): 0.5 equal couplings.
    detuning_hz : float, default 0
        f_res - f_carrier: the resonance's offset from the chunk's carrier, 0 a filter tuned to its lane.
    resonance_hz : float, optional
        f_res itself, in place of ``detuning_hz``: the detuning is then f_res - the chunk's carrier, for lanes on carriers of their
        own through one filter.
    port : {"drop", "through"}, default "drop"
        The port the block passes on.
    fsr_hz : float, optional
        The free spectral range, Hz, above the linewidth: the ring's other resonances taken (above). None: the one resonance.

    Raises
    ------
    ValueError
        A linewidth, Q or resonance not above 0, a share outside (0, 1), a linewidth no wider than the loss alone gives, both
        ``detuning_hz`` and ``resonance_hz``, an unknown ``port``, an ``fsr_hz`` not finite or not above the linewidth; at a run, a
        chunk that is not a field, a carrier that moves.

    Notes
    -----
    Not modelled: in time, the other orders' own dynamics and the drop port's half round trip of delay (the orders' steady response
    at the carrier is taken: within 26.6 GHz of the carrier, half a 53.125 GBd lane's band, that moves the response's magnitude by
    under 0.11 dB at a neighbour 1,200 GHz away and under 0.011 dB within 13 GHz of a resonance, for 57.2 GHz and an FSR of 1.99
    THz); backscatter's splitting of the resonance, a coupling that changes with wavelength, the ring's thermal drift and its
    tuning (the filter is held where it is set), polarization (it filters every component alike).

    Examples
    --------
    >>> tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=32)
    >>> demux = RingFilter("demux", tb, 57.2e9, q_intrinsic=40000.0)
    >>> x = Chunk(np.full(64, np.sqrt(1e-3) + 0j), 0, tb, "field", "sqrt(W)", carrier_hz=228.8e12)
    >>> round(float(10 * np.log10(np.abs(demux.process(x, None).out.values[-1]) ** 2 / 1e-3)), 4)    # the drop's loss, dB
    -0.9151
    >>> round(float(demux.isolation_db(400e9)), 4)                                                    # a neighbour 400 GHz away
    22.936
    >>> periodic = RingFilter("demux", tb, 57.2e9, q_intrinsic=40000.0, fsr_hz=1.99e12)              # every order
    >>> np.round(periodic.isolation_db([400e9, 1200e9]), 2).tolist()
    [22.35, 26.45]
    """

    name: str
    timebase: TimeBase
    linewidth_hz: float
    q_intrinsic: float = np.inf
    drop_share: float = 0.5
    detuning_hz: float = 0.0
    resonance_hz: float | None = None
    port: str = "drop"
    fsr_hz: float | None = None
    views = frozenset({"process"})
    KNOBS = (Knob("detuning_hz", "value", "Hz"),)
    input_kinds = frozenset({"field"})
    output_kind = "field"
    input_domain = "field"
    output_domain = "field"

    def __post_init__(self):
        if self.port not in _PORTS:
            raise ValueError(f"{self.name}: port must be one of {_PORTS}")
        if not 0.0 < float(self.drop_share) < 1.0:
            raise ValueError(f"{self.name}: drop_share is the drop bus's share of the coupling, in (0, 1)")
        if self.resonance_hz is not None:
            if self.detuning_hz != 0.0:
                raise ValueError(f"{self.name}: give detuning_hz or resonance_hz, not both")
            if not 0 < float(self.resonance_hz) < np.inf:
                raise ValueError(f"{self.name}: resonance_hz must be finite and above 0")
        if not float(self.q_intrinsic) > 0:
            raise ValueError(f"{self.name}: q_intrinsic must be above 0 (inf: a lossless ring)")
        if self.fsr_hz is not None and not (np.isfinite(float(self.fsr_hz)) and float(self.fsr_hz) > float(self.linewidth_hz) > 0):
            raise ValueError(f"{self.name}: fsr_hz must be finite and above the linewidth ({self.linewidth_hz!r} Hz), got {self.fsr_hz!r}")
        try:                                     # the loss against the linewidth is checked here with f_res given, else at a run
            add_drop_rates(self.linewidth_hz, 1.0 if self.resonance_hz is None else self.resonance_hz,
                           q_intrinsic=self.q_intrinsic if self.resonance_hz is not None else np.inf, drop_share=self.drop_share)
        except ValueError as err:
            raise ValueError(f"{self.name}: {err}") from err

    def detuning(self, carrier_hz) -> float:
        """f_res - f_carrier for a field on ``carrier_hz``, Hz."""
        if self.resonance_hz is None:
            return float(self.detuning_hz)
        return float(self.resonance_hz) - float(carrier_hz)

    def rates(self, carrier_hz):
        """The ring's rates (:func:`~linkelf.core.signal.optical.microring.add_drop_rates`), its loss at its resonance."""
        f_res = float(carrier_hz) + self.detuning(carrier_hz)
        try:
            return add_drop_rates(self.linewidth_hz, f_res, q_intrinsic=self.q_intrinsic, drop_share=self.drop_share)
        except ValueError as err:
            raise ValueError(f"{self.name}: {err}") from err

    def transmission(self, carrier_hz, offset_hz=0.0):
        """The port's steady field transmission for light ``offset_hz`` above the carrier (an array as given)."""
        through, drop = ring_add_drop_transmission(self.detuning(carrier_hz) - np.asarray(offset_hz, dtype=float), self.rates(carrier_hz),
                                                   fsr_hz=self.fsr_hz)
        return drop if self.port == "drop" else through

    def isolation_db(self, spacing_hz) -> np.ndarray:
        """The drop's isolation of a neighbour ``spacing_hz`` from the resonance, dB: 10 log10(1 + (2 df / FWHM)^2) for one
        resonance; with ``fsr_hz``, every order, 10 log10(1 + 4 rho sin^2(pi df / FSR) / (1 - rho)^2), rho = exp(-pi FWHM / FSR)."""
        df = np.asarray(spacing_hz, dtype=float)
        if self.fsr_hz is None:
            return 10.0 * np.log10(1.0 + (2.0 * df / float(self.linewidth_hz)) ** 2)
        rho = np.exp(-np.pi * float(self.linewidth_hz) / float(self.fsr_hz))
        return 10.0 * np.log10(1.0 + 4.0 * rho * np.sin(np.pi * df / float(self.fsr_hz)) ** 2 / (1.0 - rho) ** 2)

    def stages(self) -> tuple:
        return Filter("resonator", self.forward), TransferCurve.linear()

    def forward(self, chunk: Chunk, state, settings: tuple[SettingUpdate, ...] = ()) -> ProcessResult:
        x = _field_chunk(self.name, chunk).values
        state = dict(state) if state is not None else {"ring": None, "carrier_hz": None}
        if state["ring"] is None:
            r = self.rates(chunk.carrier_hz)
            state["ring"] = micro_ring_new(1 / self.timebase.dt_s, RingRates(r.input_per_s, r.drop_per_s + r.loss_per_s))
            state["carrier_hz"] = chunk.carrier_hz
        elif chunk.carrier_hz != state["carrier_hz"]:
            raise ValueError(f"{self.name}: the carrier moved from {state['carrier_hz']:g} Hz to {chunk.carrier_hz:g} Hz")
        detuning, sign = self.detuning(chunk.carrier_hz), 1.0
        if self.fsr_hz is not None:                            # the order nearest the carrier, with its sign on the drop
            order = int(np.round(detuning / float(self.fsr_hz)))
            detuning, sign = detuning - order * float(self.fsr_hz), (-1.0) ** order
        y, state["ring"] = micro_ring_read(state["ring"], x, detuning)
        r = self.rates(chunk.carrier_hz)
        if self.port == "drop":
            y = sign * np.sqrt(r.drop_per_s / r.input_per_s) * (y - x)
        if self.fsr_hz is not None:                            # the other orders: their steady response at the carrier
            t1, d1 = ring_add_drop_transmission(detuning, r)
            t, d = ring_add_drop_transmission(self.detuning(chunk.carrier_hz), r, fsr_hz=self.fsr_hz)
            y = y + (complex(d) - sign * complex(d1) if self.port == "drop" else complex(t) - complex(t1)) * x
        return ProcessResult(out=dataclasses.replace(chunk, values=y), state=state, consumed=chunk.n, observables=_PowerReport(y))

    def init_state(self, timebase: TimeBase, rng: np.random.Generator):
        _check_grid(self.name, self.timebase, timebase)
        return {"ring": None, "carrier_hz": None}

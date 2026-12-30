"""Electrical device noise: VGA, transmitter SNR, ADC quantization, calibration noise, a shunt-feedback TIA's circuit, a CTLE's
circuit, an analog FFE's summer.

A circuit model splits on the core's layers: its transfer in :mod:`linkelf.core.signal`, its noise here. The
shunt-feedback TIA's circuit and transfer are :mod:`linkelf.core.signal.analog.tia_circuit`; its noise, each source through its own
transfer, is :func:`tia_noise`. A CTLE's circuits, the source-degenerated pair, the passive RC network and a
cascade of pairs, are :mod:`linkelf.core.signal.analog.ctle_circuit`; their noise is :func:`ctle_noise`.

A circuit TIA referred to its pin, with what drives it: its noise with the source impedance its pin
sees, :func:`tia_pin_noise`; and a passive network's own thermal noise by Bosma's noise waves, :func:`bosma_noise_waves` and
:func:`source_noise_current`, which a pin-form TIA takes as its front end's.

An analog FFE's summer: its own noise, a white density at its input through its pole, :func:`summer_noise_psd`; the
delay line's law is :mod:`linkelf.core.signal.ams.analog_ffe`.

A DFE's summer from its circuit: :func:`summer_circuit_noise_v2`; the circuits are
:mod:`linkelf.core.signal.analog.summer_circuit`.

A Tx FFE's driver from its circuit: :func:`driver_ffe_noise_v2_per_hz`; the circuits are
:mod:`linkelf.core.signal.analog.driver_ffe_circuit`.

A laser's driver: :func:`laser_driver_noise_a2_per_hz`; the circuits are
:mod:`linkelf.core.signal.analog.laser_driver_circuit`.

A current-summing phase interpolator's pairs over their clock's period: :func:`switched_pair_noise_a2_per_hz`; the circuits are
:mod:`linkelf.core.signal.analog.interpolator_circuit`.

A switching driver's noise at a modulator's junction: :func:`driver_junction_noise_v2`, the circuits'
:mod:`linkelf.core.signal.analog.driver_circuit`.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.constants import BOLTZMANN_J_PER_K as BOLTZMANN
from linkelf.core.signal.optical.field import ELEMENTARY_CHARGE_C

__all__ = ["vga_noise", "tx_noise_rms_v", "injected_noise_flat", "injected_noise_highpass", "QuantizationNoise",
           "quantization_noise", "TIA_NOISE_SOURCES", "TiaNoise", "tia_noise", "tia_input_density", "tia_has_noise",
           "TiaPinNoise", "tia_pin_noise", "bosma_noise_waves", "source_noise_current", "channel_noise_v_per_rthz",
           "TiaAveragedNoise", "tia_averaged_noise", "tia_e_n_for_averaged_noise", "TiaNetworkNoise", "tia_network_noise",
           "FrontEndNoise", "front_end_noise",
           "CTLE_NOISE_SOURCES", "PASSIVE_CTLE_NOISE_SOURCES", "CtleNoise", "ctle_noise", "ctle_has_noise",
           "pair_noise_sources", "passive_noise_sources", "cascade_noise_sources", "ctle_noise_from_sources", "summer_noise_psd",
           "summer_circuit_noise_v2", "driver_ffe_noise_v2_per_hz", "laser_driver_noise_a2_per_hz", "switched_pair_noise_a2_per_hz",
           "driver_junction_noise_v2", "loaded_pairs_noise_v2_per_hz"]


def vga_noise(block, *, input_v2_per_hz=None, output_v2_per_hz=None):
    """A VGA's noise as declarations, input-referred, output-referred, or both.

    Input-referred noise joins before the gain, so it scales with the gain in force, which is what makes
    a VGA's noise figure depend on its setting; output-referred noise joins after the bandwidth and does
    not. Two given here are separate sources, both added. A block that gives two views of one noise uses
    :class:`~linkelf.core.noise.declarations.BlockNoise`, which :class:`~linkelf.blocks.gain.Vga` also takes.

    Parameters
    ----------
    block : str
        The VGA's block name.
    input_v2_per_hz, output_v2_per_hz : float, optional
        One-sided flat densities in V^2/Hz, over every frequency the node carries.

    Returns
    -------
    tuple of NoiseDeclaration

    Examples
    --------
    >>> [(d.source_id, d.node.label(), d.referred) for d in vga_noise("vga", input_v2_per_hz=1e-18)]
    [('vga.input_noise', 'vga.input', 'input')]
    """
    out = []
    if input_v2_per_hz is not None:
        out.append(NS.NoiseDeclaration(f"{block}.input_noise", "voltage", NS.FlatDensity(float(input_v2_per_hz)),
                                       NS.Node(block, "input"), referred="input"))
    if output_v2_per_hz is not None:
        out.append(NS.NoiseDeclaration(f"{block}.output_noise", "voltage", NS.FlatDensity(float(output_v2_per_hz)),
                                       NS.Node(block, "output"), referred="output"))
    return tuple(out)


def tx_noise_rms_v(amplitude_v, snr_tx_db, n_levels, reference="peak"):
    """RMS of the transmitter noise per symbol at the Tx output, from SNR_TX (SNDR).

    The noise is white per symbol and held for the UI like a symbol, added after the Tx FFE, so it reaches
    the slicer through the pulse response without Tx FFE (S_tn, Equations (178A-21), (178A-22) of IEEE P802.3dj D3.3, a draft).

    Parameters
    ----------
    amplitude_v : float
        Peak level A_v of the transmitter (levels ``A_v * pam_levels(L)``).
    snr_tx_db : float
        SNR_TX in dB; ``inf`` gives 0.
    n_levels : int
    reference : {"peak", "signal"}, default "peak"
        "peak": variance A_v^2 10^(-SNR_TX/10), as 93A-30 (sigma_TX^2 = h(0)^2 10^(-SNR_TX/10)) and 178A
        since D1.3 comment #511 (sheet parameter ``S_tn_w_AM = 0``). "signal": A_v^2 sigma_X^2 10^(-SNR_TX/10),
        the signal power (sheet parameter ``S_tn_w_AM = 1``).

    Returns
    -------
    float

    Examples
    --------
    >>> round(tx_noise_rms_v(1.0, 20.0, 4), 6)
    0.1
    >>> round(tx_noise_rms_v(1.0, 20.0, 4, "signal"), 6)          # sigma_X = sqrt(5/9)
    0.074536
    """
    if reference not in ("peak", "signal"):
        raise ValueError('reference must be "peak" or "signal"')
    power = (n_levels**2 - 1) / (3 * (n_levels - 1) ** 2) if reference == "signal" else 1.0
    return float(amplitude_v) * float(np.sqrt(power * 10 ** (-float(snr_tx_db) / 10)))


def injected_noise_flat(f_hz, f_baud_hz, sigma_v):
    """Single-sided density of calibration noise flat up to f_baud/2, total power sigma_v^2
    (178.9.3.4.2).

    Parameters
    ----------
    f_hz : array_like
    f_baud_hz : float
    sigma_v : float
        RMS of the injected noise in V.

    Returns
    -------
    numpy.ndarray
        One-sided density in V^2/Hz, 0 above f_baud/2.

    Examples
    --------
    >>> injected_noise_flat([0.0, 1.0, 3.0], 4.0, 1.0).tolist()
    [0.5, 0.5, 0.0]
    """
    return (2 * sigma_v**2 / f_baud_hz) * (np.atleast_1d(f_hz) <= f_baud_hz / 2)


def injected_noise_highpass(f_hz, f_baud_hz, f_hp_hz, sigma_v):
    """Single-sided density of calibration noise with a first-order high-pass in power, up to
    f_baud/2, total power sigma_v^2 (179-23).

    Parameters
    ----------
    f_hz : array_like
    f_baud_hz : float
    f_hp_hz : float
        High-pass corner in Hz, positive.
    sigma_v : float

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    >>> f = np.linspace(0, 50e9, 50001)
    >>> s = injected_noise_highpass(f, 100e9, 1e9, 1e-3)
    >>> round(float(np.sum(s) * (f[1] - f[0])) / 1e-6, 3)
    1.0
    """
    if f_hp_hz <= 0:
        raise ValueError("f_hp_hz must be greater than 0")
    f_hz = np.atleast_1d(f_hz)
    beta = 1 - (2 * f_hp_hz / f_baud_hz) * np.arctan(f_baud_hz / (2 * f_hp_hz))
    ratio2 = (f_hz / f_hp_hz) ** 2
    return (2 * sigma_v**2 / (beta * f_baud_hz)) * ratio2 / (1 + ratio2) * (f_hz <= f_baud_hz / 2)


class QuantizationNoise(NamedTuple):
    psd_v2_per_hz: np.ndarray
    lsb_v: float


def quantization_noise(full_scale_v, n_bits, f_baud_hz, num_ui):
    """Flat noise of an ADC with range +-full_scale_v: LSB^2 / 12 spread over the UI rate.

    Parameters
    ----------
    full_scale_v : float
        Full scale in V, which sets the LSB. By default it is also the clip level; a clip backoff
        moves where the input saturates and not the LSB.
    n_bits : int
    f_baud_hz : float
    num_ui : int

    Returns
    -------
    QuantizationNoise

    Notes
    -----
    This is the noise at the ADC output. The statistical engine then passes it through the Rx FFE like the
    other sources.

    Examples
    --------
    >>> q = quantization_noise(1.5, 2, 1.0, 2)
    >>> q.lsb_v, q.psd_v2_per_hz.round(6).tolist()
    (1.0, [0.083333, 0.083333])
    """
    lsb_v = 2 * full_scale_v / (2**n_bits - 1)
    return QuantizationNoise(np.full(int(num_ui), lsb_v**2 / 12 / f_baud_hz), lsb_v)


# ------------------------------------------------------------------ a shunt-feedback TIA's circuit

#: a circuit TIA's noise sources, in the order :class:`TiaNoise` holds them
TIA_NOISE_SOURCES = ("feedback_resistor", "input_current", "input_voltage", "output_stage")


class TiaNoise(NamedTuple):
    """A circuit TIA's noise on a grid (:func:`tia_noise`): one-sided densities.

    Attributes
    ----------
    f_hz : numpy.ndarray
    z_t : numpy.ndarray
        The transimpedance Z_T(j 2 pi f), V/A.
    output : dict of str to numpy.ndarray
        Each source's density at the output, V^2/Hz, by its name in :data:`TIA_NOISE_SOURCES`.
    input : dict of str to numpy.ndarray
        Each source referred to the input, A^2/Hz: its output density over |Z_T|^2.
    output_v2_per_hz : numpy.ndarray
        Their sum at the output: the TIA's output-referred spectrum.
    input_a2_per_hz : numpy.ndarray
        Their sum at the input, output_v2_per_hz / |Z_T|^2: the equivalent input-referred spectrum.
    """

    f_hz: np.ndarray
    z_t: np.ndarray
    output: dict
    input: dict
    output_v2_per_hz: np.ndarray
    input_a2_per_hz: np.ndarray

    def output_variance_v2(self) -> dict:
        """Each source's output variance, the trapezoid of its density over the grid, V^2, and ``"total"``."""
        out = {k: float(np.trapezoid(v, self.f_hz)) for k, v in self.output.items()}
        out["total"] = float(np.trapezoid(self.output_v2_per_hz, self.f_hz))
        return out

    def shares(self) -> dict:
        """Each source's share of the output variance over the grid; they sum to 1 (all 0 when there is no noise)."""
        v = self.output_variance_v2()
        total = v.pop("total")
        return {k: (x / total if total > 0 else 0.0) for k, x in v.items()}


def _tia_input_sources(circuit, f_hz) -> dict:
    """Each source of a circuit TIA referred to the input, A^2/Hz, by name (:data:`TIA_NOISE_SOURCES`): exact for the circuit."""
    f = np.asarray(f_hz, dtype=float)
    w = 2 * np.pi * f
    y2 = (1.0 / float(circuit.r_f_ohm)) ** 2 + (w * (circuit.c_t_f + float(circuit.c_f_f))) ** 2         # |Y_F + j w C_T|^2
    with np.errstate(divide="ignore", invalid="ignore"):
        flicker = np.where(f > 0, float(circuit.e_n_corner_hz) / np.where(f > 0, f, 1.0), 0.0)
    a2 = np.abs(circuit.amplifier_gain(f)) ** 2
    ones = np.ones(f.shape)
    return {"feedback_resistor": 4.0 * BOLTZMANN * float(circuit.temperature_k) / float(circuit.r_f_ohm) * ones,
            "input_current": (float(circuit.i_n_a_per_rthz) ** 2 + 2.0 * ELEMENTARY_CHARGE_C * float(circuit.i_gate_a)) * ones,
            "input_voltage": float(circuit.e_n_v_per_rthz) ** 2 * (1.0 + flicker) * y2,
            "output_stage": float(circuit.e_out_v_per_rthz) ** 2 * y2 / a2}


def tia_input_density(circuit, f_hz) -> np.ndarray:
    """A circuit TIA's equivalent input-referred spectrum, A^2/Hz: its sources' sum (:func:`tia_noise`; form 2).

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`.
    f_hz : array_like

    Returns
    -------
    numpy.ndarray
    """
    return sum(_tia_input_sources(circuit, f_hz).values())


def tia_has_noise(circuit) -> bool:
    """Whether any of a circuit TIA's sources is on: R_F's always is above 0 K."""
    return circuit.temperature_k > 0 or any(getattr(circuit, k) > 0 for k in ("e_n_v_per_rthz", "i_n_a_per_rthz", "i_gate_a",
                                                                                "e_out_v_per_rthz"))


def tia_noise(circuit, f_hz) -> TiaNoise:
    """A shunt-feedback TIA's noise from its circuit on ``f_hz``: each source at the output through its own transfer, their sum, and the
    same referred to the input.

    References, paraphrased: [P] S. Palermo, "Transimpedance Amplifiers (TIAs)", lecture 5 of ECEN 689, Optical Interconnects Circuits
    and Systems, Texas A&M University (2022), slides 21 to 28; [T] X. Ramus, "Transimpedance Considerations for High-Speed Amplifiers",
    Texas Instruments application report SBOA122 (2009), Figure 4 and Equation (13).

    The circuit and its transfer Z_T are :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`'s: an amplifier A(s) = A0 /
    (1 + s / w_A), R_F with C_F across it (Y_F = 1 / R_F + s C_F), and C_T = C_pd + C_in at the summing node. One-sided densities, each
    source through its own transfer to the output:

    - the feedback resistor's thermal noise, a current 4 k T / R_F across R_F ([P] slide 25; [T] Equation (13)): it enters the summing
      node as the photocurrent does, so it reaches the output through |Z_T|^2;
    - the amplifier's input current noise i_n^2, with an optional shot term 2 q I_G of its gate or bias current ([P] slide 26):
      through |Z_T|^2;
    - the amplifier's input voltage noise e_n^2 (1 + f_c / f), white with an optional 1/f corner f_c (a FET's channel noise is
      e_n^2 = 4 k T Gamma / g_m, [P] slides 26 and 27): through |Z_T|^2 |Y_F + j w C_T|^2, so referred to the input it is
      e_n^2 (1 / R_F^2 + w^2 (C_T + C_F)^2), the flat part and the f^2 rise ([P] slides 27 and 28; [T] Equation (13), whose C_S is
      read here as C_T + C_F);
    - an optional output-stage voltage noise e_o^2 at the amplifier's output, inside the loop: through |Z_T|^2 |Y_F + j w C_T|^2 /
      |A|^2, suppressed by the loop gain where it is large.

    The output spectrum is their sum (the accurate form of the TIA's noise), and the input-referred spectrum is that
    divided by |Z_T|^2: 4 k T / R_F + i_n^2 + 2 q I_G + (e_n^2 (1 + f_c / f) + e_o^2 / |A|^2) |Y_F + j w C_T|^2. Each term's
    transfer is exact for this circuit at any A0 and w_A, so the input-referred e_n term is e_n^2 |Y_F + j w C_T|^2 with no
    approximation. The 1/f part has no value at 0 Hz: a frequency of 0 takes the white part alone.

    **What [T]'s Equation (13) averages.** [T]'s equivalent input noise current is the input-referred density averaged over 0 to a
    brick-wall limit F: i_EQ^2 = (1 / F) times its integral, i_n^2 + e_n^2 / R_F^2 + 4 k T / R_F + (e_n 2 pi C_S)^2 F^2 / 3. This
    input-referred spectrum averaged the same way gives exactly that, with C_S = C_T + C_F, where [T]'s terms are all there is: with no
    output-stage noise e_o and no 1/f corner, the two terms [T]'s sum does not hold.

    Not modelled: correlation between e_n and i_n, the induced gate noise of a FET; and, as the circuit, a source admittance.

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`.
    f_hz : array_like

    Returns
    -------
    TiaNoise

    Examples
    --------
    [T]'s section 5 with its OPA657 (GBP 1.65 GHz, e_n 4.8 nV/sqrt(Hz), i_n 1.3 fA/sqrt(Hz), 5.2 pF of input capacitance): R_F
    310 kOhm and a 200 pF photodiode, C_F for a Butterworth response, A0 10^4 an assumption (the report states the product):

    >>> from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia, feedback_capacitance_for_q
    >>> c_f = feedback_capacitance_for_q(2 ** -0.5, r_f_ohm=310e3, a0=1e4, f_a_hz=1.65e9 / 1e4, c_t_f=205.2e-12)
    >>> tia = ShuntFeedbackTia(310e3, 1e4, 1.65e9 / 1e4, c_pd_f=200e-12, c_in_f=5.2e-12, c_f_f=c_f, e_n_v_per_rthz=4.8e-9,
    ...                        i_n_a_per_rthz=1.3e-15, temperature_k=290.0)
    >>> f = np.linspace(0.0, 1.4e6, 2001)
    >>> round(float(np.sqrt(np.trapezoid(tia_noise(tia, f).input_a2_per_hz, f) / 1.4e6)) * 1e12, 2)   # [T]: 5 pA/sqrt(Hz)
    5.02
    """
    f = np.asarray(f_hz, dtype=float)
    z = circuit.z_t(f)
    z2 = np.abs(z) ** 2
    inputs = _tia_input_sources(circuit, f)
    outputs = {k: v * z2 for k, v in inputs.items()}
    return TiaNoise(f, z, outputs, inputs, sum(outputs.values()), sum(inputs.values()))


# ------------------------------------------------------------------ referred to its pin, with its source

class TiaPinNoise(NamedTuple):
    """A pin-referred circuit TIA's noise with the source impedance its pin sees (:func:`tia_pin_noise`), one-sided densities on
    ``f_hz``.

    Attributes
    ----------
    f_hz : numpy.ndarray
    share : numpy.ndarray
        Z_s / (Z_s + Z_in): the share of a current at the summing node that enters the pin from the source side's point of view, the
        factor that turns a node current into the equivalent current into the pin (1 with no source impedance, an ideal current
        source).
    node : dict of str to numpy.ndarray
        Each of the circuit's sources as a current at the summing node, A^2/Hz, by name (:data:`TIA_NOISE_SOURCES`), e_n's and e_o's
        with their weight abs(Y_s + j w C_in + Y_F)^2 (and 1 / abs(A)^2 for e_o).
    front_end : numpy.ndarray
        The source side's own thermal noise as a current at the node, A^2/Hz: 4 k T Re(1 / Z_s) at the front end's temperature (0
        when it is 0).
    pin_a2_per_hz : numpy.ndarray
        Everything as the equivalent current into the pin, (sum of ``node`` + ``front_end``) abs(share)^2: through the pin's
        transimpedance Z_T,pin, the output density.
    """

    f_hz: np.ndarray
    share: np.ndarray
    node: dict
    front_end: np.ndarray
    pin_a2_per_hz: np.ndarray


def tia_pin_noise(circuit, f_hz, z_source_ohm=None, *, front_end_temperature_k: float = 0.0,
                  front_end_a2_per_hz=None) -> TiaPinNoise:
    """A circuit TIA's noise referred to its pin, with the source impedance Z_s(f) its pin sees looking back:
    the noise the form takes for a capacitance at the summing node, for any source.

    Current balance at the summing node, the pin, with the source side as an admittance Y_s = 1 / Z_s to ground, C_in, the
    feedback Y_F = 1 / R_F + s C_F to the output, and the output at -A (v + e_n) + e_o: a current i at the node gives the output
    A Z_node i, Z_node = 1 / (Y_s + Y_in), Y_in = 1 / Z_in = s C_in + Y_F (1 + A); e_n gives what a node current
    e_n (Y_s + s C_in + Y_F) gives, and e_o what e_o (Y_s + s C_in + Y_F) / A gives. So every source is one node current,

        i_eq^2 = 4 k T / R_F + i_n^2 + 2 q I_G + (e_n^2 (1 + f_c / f) + e_o^2 / abs(A)^2) abs(Y_s + j w C_in + Y_F)^2,

    whose output A Z_node i_eq = Z_T,pin share i_eq, share = Z_s / (Z_s + Z_in): the equivalent current into the pin is i_eq times
    share, and through the block's own Z_T,pin it is the nodal solution. e_n's weight holds Y_s, so its correlation with the current
    it drives through the source is kept, not two independent sources at the pin (Part 0's D5: treated as independent they read 0.53
    to 0.58 of the noise power at 10 to 40 GHz on a bonded diode, and 1.7 to 4.8 times at 60 GHz). With Z_s = 1 / (s C_pd) it is
    :func:`tia_noise`'s, the form: Y_s + s C_in = s C_T. The source side's own thermal noise, at a uniform temperature, is the
    node current 4 k T Re(Y_s) (Twiss's theorem; :func:`source_noise_current` takes it by Bosma's noise waves, and the two agree).

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        Referred to its pin (``c_pd_f`` 0; C_pd is the source's).
    f_hz : array_like
    z_source_ohm : array_like or None
        Z_s(f) per leg on ``f_hz``; None: none, an ideal current source (Y_s = 0).
    front_end_temperature_k : float, default 0
        The source side's temperature, for its thermal noise as 4 k T Re(Y_s); 0: left out.
    front_end_a2_per_hz : array_like, optional
        Instead: the source side's thermal noise as a current at the node, A^2/Hz on ``f_hz`` (by Bosma's noise waves,
        :func:`source_noise_current`, as a pin-form :class:`~linkelf.blocks.analog.Tia` takes it).

    Returns
    -------
    TiaPinNoise

    Raises
    ------
    ValueError
        A circuit that holds a photodiode's capacitance (``c_pd_f`` above 0) beside a source impedance: C_pd in two places.

    Examples
    --------
    With the photodiode's 60 fF as the source, the pin form gives the input-referred noise times abs(share)^2:

    >>> from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia
    >>> t = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=0.0, c_in_f=40e-15, c_f_f=2e-15, e_n_v_per_rthz=0.58e-9)
    >>> f = np.array([1e9, 30e9])
    >>> zs = 1 / (2j * np.pi * f * 60e-15)
    >>> r325 = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=60e-15, c_in_f=40e-15, c_f_f=2e-15, e_n_v_per_rthz=0.58e-9)
    >>> pin = tia_pin_noise(t, f, zs)
    >>> out = pin.pin_a2_per_hz * np.abs(t.pin_transimpedance(f)) ** 2
    >>> bool(np.allclose(out, tia_noise(r325, f).output_v2_per_hz, rtol=1e-12))
    True
    """
    f = np.asarray(f_hz, dtype=float)
    if z_source_ohm is not None and float(circuit.c_pd_f) > 0:
        raise ValueError("a circuit that holds the photodiode's capacitance (c_pd_f above 0) takes no source impedance beside it: the "
                         "capacitance would be in two places; refer it to its pin (c_pd_f 0) and give the source")
    w = 2 * np.pi * f
    y_f = 1.0 / float(circuit.r_f_ohm) + 1j * w * float(circuit.c_f_f)
    y_in = 1j * w * float(circuit.c_in_f) + y_f * (1.0 + circuit.amplifier_gain(f))
    if z_source_ohm is None:
        y_s = np.zeros(f.shape, dtype=complex)
        share = np.ones(f.shape, dtype=complex)
    else:
        z_s = np.broadcast_to(np.asarray(z_source_ohm, dtype=complex), f.shape)
        with np.errstate(divide="ignore", invalid="ignore"):
            y_s = np.where(np.isfinite(z_s), 1.0 / np.where(z_s == 0, 1.0, z_s), 0.0)
            y_s = np.where(z_s == 0, np.inf, y_s)
        share = y_in / (y_s + y_in)                                   # Z_s / (Z_s + Z_in)
    y2 = np.abs(y_s + 1j * w * float(circuit.c_in_f) + y_f) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        flicker = np.where(f > 0, float(circuit.e_n_corner_hz) / np.where(f > 0, f, 1.0), 0.0)
    a2 = np.abs(circuit.amplifier_gain(f)) ** 2
    ones = np.ones(f.shape)
    node = {"feedback_resistor": 4.0 * BOLTZMANN * float(circuit.temperature_k) / float(circuit.r_f_ohm) * ones,
            "input_current": (float(circuit.i_n_a_per_rthz) ** 2 + 2.0 * ELEMENTARY_CHARGE_C * float(circuit.i_gate_a)) * ones,
            "input_voltage": float(circuit.e_n_v_per_rthz) ** 2 * (1.0 + flicker) * y2,
            "output_stage": float(circuit.e_out_v_per_rthz) ** 2 * y2 / a2}
    if front_end_a2_per_hz is not None:
        front = np.broadcast_to(np.asarray(front_end_a2_per_hz, dtype=float), f.shape)
    else:
        with np.errstate(invalid="ignore"):
            front = np.where(np.isfinite(y_s), 4.0 * BOLTZMANN * float(front_end_temperature_k) * np.maximum(y_s.real, 0.0), 0.0)
    pin = (sum(node.values()) + front) * np.abs(share) ** 2
    return TiaPinNoise(f, share, node, front, pin)


class TiaAveragedNoise(NamedTuple):
    """A circuit TIA's input-referred noise averaged over its bandwidth as a data sheet quotes it (:func:`tia_averaged_noise`).

    Attributes
    ----------
    averaged_a_per_rthz : float
        i_avg = v_rms / (R_T sqrt(BW)), A/sqrt(Hz).
    output_rms_v : float
        v_rms, the output noise's RMS over every frequency through the whole response, V: at the buffer's output where one with a
        pole is given (its gain cancels in i_avg), else at the loop's.
    r_t_ohm : float
        The midband transimpedance, the whole response's value at DC, ohm.
    bandwidth_hz : float
        BW, the -3 dB frequency of the whole response with the source, Hz.
    output_v2 : dict of str to float
        Each source's output variance, V^2, by its name in :data:`TIA_NOISE_SOURCES`, and ``"buffer"``, the buffer's own, where a
        buffer with a pole is given.
    """

    averaged_a_per_rthz: float
    output_rms_v: float
    r_t_ohm: float
    bandwidth_hz: float
    output_v2: dict


def _quoted_impedance(source, f):
    """Z_s per leg of a quoted source, a capacitance with an optional bond in series; None for none (an ideal current source)."""
    if source is None or float(source.c_pd_f) == 0.0:
        return None
    w = 2 * np.pi * np.asarray(f, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = 1j * w * float(source.l_bond_h) + 1.0 / (1j * np.where(w == 0, 1.0, w) * float(source.c_pd_f))
    return np.where(w == 0, np.inf, z)                               # an open at DC


def _with_source(circuit, source, f):
    """``(the response, each source's output density)`` of a circuit TIA with its source on ``f``: the form for a circuit that holds
    its C_pd (``source`` None), else the pin form with the source's impedance (:func:`tia_pin_noise`). The response is the
    photocurrent's: it flows beside the source's C_pd, so behind its bond, and its Norton current at the pin is i_ph / (1 + s^2 L
    C_pd) of the current a source at the pin gives; the circuit's own noise sources act at the
    node, through the share alone."""
    f = np.asarray(f, dtype=float)
    if source is not None and hasattr(source, "norton"):       # the network before the pin, exactly
        nt = source.norton(f)
        y_s = np.asarray(nt.y_s, dtype=complex)
        with np.errstate(divide="ignore", invalid="ignore"):
            z_s = np.where(y_s == 0, np.inf, 1.0 / np.where(y_s == 0, 1.0, y_s))
        pin = tia_pin_noise(circuit, f, z_s)
        z2 = np.abs(circuit.pin_transimpedance(f)) ** 2 * np.abs(pin.share) ** 2
        return circuit.network_transimpedance(f, nt), {k: v * z2 for k, v in pin.node.items()}
    if float(circuit.c_pd_f) > 0:
        if source is not None:
            raise ValueError("a circuit that holds its photodiode's capacitance (c_pd_f above 0) is its own source: give no source "
                             "beside it, or refer it to its pin")
        n = tia_noise(circuit, f)
        return n.z_t, n.output
    z_s = _quoted_impedance(source, f)
    pin = tia_pin_noise(circuit, f, z_s)
    h = circuit.pin_transimpedance(f) * pin.share
    if z_s is not None and float(source.l_bond_h) > 0:                # the photocurrent behind the bond
        s = 2j * np.pi * f
        h = h / (1.0 + s * s * float(source.l_bond_h) * float(source.c_pd_f))
    z2 = np.abs(circuit.pin_transimpedance(f)) ** 2 * np.abs(pin.share) ** 2
    return h, {k: v * z2 for k, v in pin.node.items()}


def _minus_3db(h_of, f_start: float) -> float:
    """The first frequency where abs(H) falls to 1 / sqrt(2) of abs(H(0)): a scan up a geometric grid, then bisection."""
    from scipy.optimize import brentq

    h0 = abs(h_of(np.array([0.0]))[0])
    level = h0 * 2 ** -0.5
    f = float(f_start) * 2.0 ** np.arange(-20, 40, 0.125)
    mag = np.abs(h_of(f))
    below = np.flatnonzero(mag < level)
    if below.size == 0 or below[0] == 0:
        raise ValueError("the response has no -3 dB point on the scan from its DC value")
    a, b = f[below[0] - 1], f[below[0]]
    return float(brentq(lambda x: abs(h_of(np.array([x]))[0]) - level, a, b, xtol=1e-6, rtol=1e-15, maxiter=200))


def tia_averaged_noise(circuit, source=None, *, buffer=None, bandwidth_hz: float | None = None) -> TiaAveragedNoise:
    """A circuit TIA's input-referred noise averaged as a data sheet quotes it, with the source it is quoted with (the circuit calibrated, the averaged figure the data sheet's; through the whole
    response, the output buffer's pole included).

    The definition (the textbook's): the output noise's RMS over the whole response, v_rms = sqrt(integral from 0 to
    infinity of S_out(f) df), with the source at its input and through the output buffer (whose pole bounds it), divided by the
    midband transimpedance R_T (the whole response's value at DC) and by the square root of the whole response's -3 dB bandwidth BW:
    i_avg = v_rms / (R_T sqrt(BW)) (S. Palermo, lecture 5 of ECEN 689, Texas A&M, slides 21 to 28, paraphrased: the input-referred RMS
    noise current over the square root of the bandwidth). S_out is the circuit's own noise, each source through its own transfer
    with that source at the input: R_F's 4 k T / R_F, i_n^2 and a gate current's shot noise, and e_n^2 through what the source and
    the circuit make of it (:func:`tia_noise` for a circuit that holds its C_pd, :func:`tia_pin_noise` for one referred to its pin
    with the source's impedance), each times the buffer's abs(G H_b)^2, and the buffer's own e_b^2 abs(G H_b)^2. The integral is
    exact to its numerical tolerance (adaptive quadrature to 1e-12, relative): each term falls at least as 1 / f^2 above the loop's
    bandwidth (as 1 / f^4 under the pole); the buffer's own term is its closed form, e_b^2 G^2 pi f_b / 2.

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        :class:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia`: holding its photodiode's capacitance (the
        source then its own), or referred to its pin (``c_pd_f`` 0) with ``source``.
    source : QuotedSource or NortonSource, optional
        :class:`~linkelf.core.signal.analog.tia_circuit.QuotedSource`: the capacitance (and bond, per leg) at the pin the figure
        was quoted with; or :class:`~linkelf.core.signal.analog.tia_circuit.NortonSource`, the network before the pin exactly as
        its Norton equivalent (the response A H / (Y_s + Y_in), e_n through abs(Y_s + j w C_in + Y_F), every source
        referred to the photodiode through abs(H)); None with a circuit that holds its own, or for an ideal current source at the pin. The photocurrent flows
        beside its capacitance, behind the bond, so the response (R_T, BW) holds 1 / (1 + s^2 L C_pd); the noise sources act at
        the pin.
    buffer : OutputBuffer, optional
        :class:`~linkelf.core.signal.analog.tia_circuit.OutputBuffer`, the stage after the loop: its pole shapes
        the whole response and bounds its noise, its own noise adds, its gain cancels. None, or a buffer with no pole and no noise
        of its own: the loop alone.
    bandwidth_hz : float, optional
        BW; default the whole response's own -3 dB frequency with the source.

    Returns
    -------
    TiaAveragedNoise

    Raises
    ------
    ValueError
        A 1/f corner (``e_n_corner_hz``) or an output-stage noise (``e_out_v_per_rthz``): the first's integral grows without limit
        towards DC and the second's towards infinity, so the averaged figure would be the band's, not the circuit's; a buffer with
        noise of its own and no pole, for the same reason; a source beside a circuit that holds its C_pd.

    Notes
    -----
    With a :class:`~linkelf.core.signal.analog.tia_circuit.NortonSource` (a network before the pin) the integral is a
    trapezoid on a dense grid, 40,001 points to the knee (50 times the highest of the bandwidth, the loop's natural frequency and the
    poles) and 6,000 geometric to 400 times it, the network's Norton equivalent computed once on it (a network's resonances are not
    a smooth integrand for adaptive quadrature), and beyond it the density taken as falling as 1 / f^2, the slowest the loop gives.

    Examples
    --------
    The 100G pluggable's loop with its quoted 40 fF: R_F alone, at 300 K, averages a little above sqrt(4 k T / R_F) (its noise bandwidth
    over BW, pi / (2 sqrt(2)) for this Butterworth response, as a closed form gives it):

    >>> from linkelf.core.signal.analog.tia_circuit import QuotedSource, ShuntFeedbackTia
    >>> c = ShuntFeedbackTia.from_response(400.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5)
    >>> a = tia_averaged_noise(c.at_pin(), QuotedSource(40e-15))
    >>> round(a.bandwidth_hz / 1e9, 6), round(a.averaged_a_per_rthz * 1e12, 3), round(float(np.sqrt(4 * BOLTZMANN * 300 / c.r_f_ohm)) * 1e12, 3)
    (40.0, 6.395, 6.068)

    The same loop with a buffer's pole at 60 GHz after it: the pole bounds its noise, and the whole response's
    bandwidth falls (:meth:`~linkelf.core.signal.analog.tia_circuit.ShuntFeedbackTia.from_response` with ``buffer_bandwidth_hz``
    solves the loop that keeps it at 40 GHz):

    >>> from linkelf.core.signal.analog.tia_circuit import OutputBuffer
    >>> b = tia_averaged_noise(c.at_pin(), QuotedSource(40e-15), buffer=OutputBuffer(2.5, 60e9))
    >>> round(b.bandwidth_hz / 1e9, 3), round(b.averaged_a_per_rthz * 1e12, 3), round(b.r_t_ohm, 6)
    (33.902, 6.266, 1000.0)
    """
    from scipy.integrate import quad

    if float(circuit.e_n_corner_hz) > 0 or float(circuit.e_out_v_per_rthz) > 0:
        raise ValueError("a 1/f corner (e_n_corner_hz) or an output stage's noise (e_out_v_per_rthz) makes the averaged figure the "
                         "band's, not the circuit's (its integral grows without limit towards DC or infinity): give e_n directly")
    if buffer is not None and buffer.bandwidth_hz is None:
        if float(buffer.e_n_v_per_rthz) > 0:
            raise ValueError("a buffer with noise of its own and no pole makes the averaged figure the band's (its white noise has no "
                             "bound over the whole response): give the buffer its pole")
        buffer = None                                               # a gain alone: it cancels
    _with_source(circuit, source, np.array([0.0]))                  # its refusals first
    if buffer is None:
        resp, weight, poles = (lambda f: _with_source(circuit, source, f)[0]), None, ()
    else:
        def resp(f):
            return _with_source(circuit, source, f)[0] * buffer.response(f)

        def weight(x):
            return float(np.abs(buffer.response(np.array([x]))[0]) ** 2)

        poles = tuple(getattr(buffer, "poles_hz", (float(buffer.bandwidth_hz),)))
    r_t = float(abs(resp(np.array([0.0]))[0]))
    bw = _minus_3db(resp, float(circuit.natural_frequency_hz)) if bandwidth_hz is None else float(bandwidth_hz)
    knee = 50.0 * max(bw, float(circuit.natural_frequency_hz), *poles)
    v2 = {}
    if source is not None and hasattr(source, "norton"):            # a network: on a dense grid, the Norton once
        f = np.concatenate([np.linspace(0.0, knee, 40001), np.geomspace(knee, 400.0 * knee, 6001)[1:]])
        parts = _with_source(circuit, source, f)[1]
        w = 1.0 if buffer is None else np.abs(buffer.response(f)) ** 2
        for name in TIA_NOISE_SOURCES:
            g = parts[name] * w
            v2[name] = float(np.trapezoid(g, f)) + float(g[-1] * f[-1])     # beyond the grid, the density falling as 1 / f^2
    for name in (() if v2 else TIA_NOISE_SOURCES):
        def one(x, name=name):
            v = float(_with_source(circuit, source, np.array([x]))[1][name][0])
            return v if weight is None else v * weight(x)
        if one(knee) == 0.0 and one(0.0) == 0.0 and one(bw) == 0.0:
            v2[name] = 0.0
            continue
        lo = quad(one, 0.0, knee, epsabs=0.0, epsrel=1e-13, limit=4000, points=(bw, float(circuit.natural_frequency_hz), *poles))[0]
        # above the knee f = knee / x, so the tail is an integral over (0, 1] of a bounded integrand (S falls at least as 1 / f^2)
        hi = quad(lambda x, one=one: one(knee / x) * knee / x ** 2 if x > 0 else 0.0, 0.0, 1.0, epsabs=0.0, epsrel=1e-13,
                  limit=4000)[0]
        v2[name] = lo + hi
    if buffer is not None and hasattr(buffer, "own_noise_v2"):      # several gain stages: each stage's own, integrated
        v2["buffer"] = float(buffer.own_noise_v2())
    elif buffer is not None:                                        # its own: e_b^2 G^2 / (1 + (f / f_b)^2), integrated
        v2["buffer"] = float(buffer.e_n_v_per_rthz) ** 2 * float(buffer.gain) ** 2 * np.pi * float(buffer.bandwidth_hz) / 2.0
    total = sum(v2.values())
    return TiaAveragedNoise(float(np.sqrt(total) / (r_t * np.sqrt(bw))), float(np.sqrt(total)), r_t, bw, v2)


def tia_e_n_for_averaged_noise(circuit, averaged_a_per_rthz: float, source=None, *, buffer=None,
                               bandwidth_hz: float | None = None) -> float:
    """The amplifier's input voltage noise e_n that makes a circuit TIA's averaged input-referred noise (:func:`tia_averaged_noise`,
    its definition: through the whole response, the buffer's pole included) equal a data sheet's figure
    with the source it was quoted with (the circuit calibrated). The other sources stay as the circuit and
    the buffer have them (R_F's at its temperature, i_n, a gate current, the buffer's own); the output's variance is theirs plus
    e_n^2 times e_n's own, so e_n follows in closed form from the two integrals.

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        As :func:`tia_averaged_noise` takes it; its own e_n is replaced.
    averaged_a_per_rthz : float
        The data sheet's averaged figure, A/sqrt(Hz).
    source, buffer, bandwidth_hz
        As :func:`tia_averaged_noise`.

    Returns
    -------
    float
        e_n, V/sqrt(Hz).

    Raises
    ------
    ValueError
        A figure the other sources alone already reach (no e_n of 0 or more gives it), with what they average; what
        :func:`tia_averaged_noise` refuses.

    Examples
    --------
    >>> import dataclasses
    >>> from linkelf.core.signal.analog.tia_circuit import QuotedSource, ShuntFeedbackTia
    >>> c = ShuntFeedbackTia.from_response(400.0, c_t_f=105.9e-15, c_pd_f=40e-15, bandwidth_hz=40e9, q=2 ** -0.5).at_pin()
    >>> e_n = tia_e_n_for_averaged_noise(c, 30e-12, QuotedSource(40e-15))
    >>> a = tia_averaged_noise(dataclasses.replace(c, e_n_v_per_rthz=e_n), QuotedSource(40e-15))
    >>> round(e_n * 1e9, 4), round(a.averaged_a_per_rthz * 1e12, 9)
    (1.0413, 30.0)
    """
    import dataclasses

    if not averaged_a_per_rthz >= 0:
        raise ValueError(f"an averaged noise figure is 0 or more, not {averaged_a_per_rthz!r}")
    rest = tia_averaged_noise(dataclasses.replace(circuit, e_n_v_per_rthz=0.0), source, buffer=buffer, bandwidth_hz=bandwidth_hz)
    quiet = None if buffer is None else dataclasses.replace(buffer, e_n_v_per_rthz=0.0)
    unit = tia_averaged_noise(dataclasses.replace(circuit, e_n_v_per_rthz=1.0, temperature_k=0.0, i_n_a_per_rthz=0.0, i_gate_a=0.0),
                              source, buffer=quiet, bandwidth_hz=rest.bandwidth_hz)
    want = float(averaged_a_per_rthz) ** 2 * rest.r_t_ohm ** 2 * rest.bandwidth_hz
    have = rest.output_rms_v ** 2
    if want < have:
        raise ValueError(f"the TIA's other sources (R_F at {float(circuit.temperature_k):g} K, i_n, a gate current, a buffer's own) "
                         f"already average {rest.averaged_a_per_rthz * 1e12:.4g} pA/rtHz with this source, above the stated "
                         f"{float(averaged_a_per_rthz) * 1e12:.4g}: no amplifier noise gives it; check the figure, its source and R_F")
    return float(np.sqrt((want - have) / unit.output_rms_v ** 2))


def channel_noise_v_per_rthz(g_m_s: float, *, gamma: float = 2.0 / 3.0, temperature_k: float = 300.0) -> float:
    """An input device's channel noise referred to its gate as a voltage, e_n = sqrt(4 k T gamma / g_m), V/sqrt(Hz) (an amplifier's e_n from its front device's transconductance where no data sheet states it; [P] slides 26 and 27).

    Parameters
    ----------
    g_m_s : float
        The input device's transconductance, S, above 0.
    gamma : float, default 2/3
        The channel-noise factor: 2/3 for a long-channel device in saturation, as the CTLE's circuit takes it; short-channel devices
        are higher.
    temperature_k : float, default 300

    Examples
    --------
    >>> round(channel_noise_v_per_rthz(20e-3) * 1e9, 4)
    0.7431
    """
    if not (g_m_s > 0 and gamma > 0 and temperature_k >= 0):
        raise ValueError(f"g_m and gamma are above 0 and the temperature 0 or more, not {g_m_s!r}, {gamma!r}, {temperature_k!r}")
    return float(np.sqrt(4.0 * BOLTZMANN * float(temperature_k) * float(gamma) / float(g_m_s)))


def bosma_noise_waves(s, temperature_k: float) -> np.ndarray:
    """The correlation matrix of a passive network's noise waves at a uniform temperature, k T (I - S S^H), W/Hz (Bosma's theorem;
    H. Bosma, "On the theory of linear noisy systems", Philips Research Reports Supplements, 1967;checked against Twiss's 4 k T
    Re(Y)).

    Parameters
    ----------
    s : array_like
        S-parameters, (n_freq, N, N) or (N, N), in a real reference.
    temperature_k : float

    Returns
    -------
    numpy.ndarray
        Same shape as ``s``: the outgoing noise waves' correlation <b b^H> per hertz.

    Examples
    --------
    A matched 3 dB attenuator emits k T (1 - 1 / 2) at each port:

    >>> a = np.array([[0.0, 2 ** -0.5], [2 ** -0.5, 0.0]])
    >>> c = bosma_noise_waves(a, 290.0)
    >>> round(float(c[0, 0].real / (BOLTZMANN * 290.0)), 12), round(float(abs(c[0, 1])), 30)
    (0.5, 0.0)
    """
    m = np.asarray(s, dtype=complex)
    eye = np.eye(m.shape[-1])
    return BOLTZMANN * float(temperature_k) * (eye - m @ np.conj(np.swapaxes(m, -1, -2)))


def source_noise_current(s_pieces, gamma_source, z0_ohm: float, temperature_k: float) -> tuple[np.ndarray, np.ndarray]:
    """The thermal noise a passive source side delivers to its far end, by Bosma's noise waves: the pieces of a section between a
    source termination and a load (each a two-port), with the source's own.

    The pieces' cascade emits noise waves of correlation k T (I - S S^H) (:func:`bosma_noise_waves`) and the source termination
    k T (1 - abs(Gamma_s)^2); closed by the source, the far end sees a one-port of reflection Gamma = S22 + S21 S12 Gamma_s / (1 -
    S11 Gamma_s) that emits b = b2 + S21 (Gamma_s b1 + b_s) / (1 - S11 Gamma_s). Its short-circuit current is 2 b / ((1 + Gamma)
    sqrt(z0)), whose density is 4 k T Re(Y) for a source side at one temperature (Twiss's theorem, which the tests check).

    Parameters
    ----------
    s_pieces : S2p
        The pieces' cascade (:class:`~linkelf.core.signal.analog.sparams.S2p`), port 1 at the source, in the reference ``z0_ohm`` per
        leg (a section's differential S in 2 ``z0_ohm`` of a single-ended chain is its leg's in ``z0_ohm``).
    gamma_source : array_like
        The source termination's reflection in the same reference.
    z0_ohm : float
        The reference, per leg.
    temperature_k : float

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        The short-circuit noise current's one-sided density at the far end, A^2/Hz, and the far end's reflection Gamma.

    Examples
    --------
    A 50 ohm source through a through: the short-circuit current of a 50 ohm resistor, 4 k T / 50:

    >>> from linkelf.core.signal.analog.sparams import S2p
    >>> thru = S2p(*(np.array([v + 0j]) for v in (0.0, 1.0, 1.0, 0.0)))
    >>> i2, g = source_noise_current(thru, np.array([0.0]), 50.0, 300.0)
    >>> round(float(i2[0] / (4 * BOLTZMANN * 300.0 / 50.0)), 12)
    1.0
    """
    s11, s12, s21, s22 = (np.asarray(x, dtype=complex) for x in (s_pieces.s11, s_pieces.s12, s_pieces.s21, s_pieces.s22))
    g_s = np.broadcast_to(np.asarray(gamma_source, dtype=complex), s11.shape)
    s = np.stack([np.stack([s11, s12], -1), np.stack([s21, s22], -1)], -2)
    c = bosma_noise_waves(s, temperature_k)
    d = 1.0 - s11 * g_s
    v = np.stack([s21 * g_s / d, np.ones(s11.shape)], -1)              # b = v . (b1, b2) + (S21 / d) b_s
    b2 = np.einsum("...i,...ij,...j->...", v, c, np.conj(v)).real
    b2 = b2 + np.abs(s21 / d) ** 2 * BOLTZMANN * float(temperature_k) * (1.0 - np.abs(g_s) ** 2)
    gamma = s22 + s21 * s12 * g_s / d
    return 4.0 * np.maximum(b2, 0.0) / (np.abs(1.0 + gamma) ** 2 * float(z0_ohm)), gamma


# ------------------------------------------------------------------ a CTLE's circuit

#: a source-degenerated pair's noise sources, in the order :class:`CtleNoise` holds them
CTLE_NOISE_SOURCES = ("input_pair", "degeneration", "tail", "load")
#: a passive RC CTLE's: R1's and R2's thermal noise
PASSIVE_CTLE_NOISE_SOURCES = ("series_resistor", "shunt_resistor")


class CtleNoise(NamedTuple):
    """A circuit CTLE's noise on a grid (:func:`ctle_noise`): one-sided differential densities.

    Attributes
    ----------
    f_hz : numpy.ndarray
    h : numpy.ndarray
        The CTLE's differential voltage gain H(j 2 pi f).
    output : dict of str to numpy.ndarray
        Each source's density at the output, V^2/Hz, by its name: :data:`CTLE_NOISE_SOURCES` for a pair,
        :data:`PASSIVE_CTLE_NOISE_SOURCES` for the passive network, ``"stage<k>.<name>"`` (k from 1) in a cascade of more than one.
    input : dict of str to numpy.ndarray
        Each referred to the input, V^2/Hz: its output density over abs(H)^2.
    output_v2_per_hz : numpy.ndarray
        Their sum at the output: the CTLE's output-referred spectrum (form 3 of the three, as the TIA's).
    input_v2_per_hz : numpy.ndarray
        Their sum at the input, output_v2_per_hz / abs(H)^2.
    """

    f_hz: np.ndarray
    h: np.ndarray
    output: dict
    input: dict
    output_v2_per_hz: np.ndarray
    input_v2_per_hz: np.ndarray

    def output_variance_v2(self) -> dict:
        """Each source's output variance, the trapezoid of its density over the grid, V^2, and ``"total"``."""
        out = {k: float(np.trapezoid(v, self.f_hz)) for k, v in self.output.items()}
        out["total"] = float(np.trapezoid(self.output_v2_per_hz, self.f_hz))
        return out

    def shares(self) -> dict:
        """Each source's share of the output variance over the grid; they sum to 1 (all 0 when there is no noise)."""
        v = self.output_variance_v2()
        total = v.pop("total")
        return {k: (x / total if total > 0 else 0.0) for k, x in v.items()}


def pair_noise_sources(stage, f_hz, c_next_f: float = 0.0) -> dict:
    """A source-degenerated pair's sources at its differential output, V^2/Hz, by :data:`CTLE_NOISE_SOURCES`'s names
    (:func:`ctle_noise`'s notes): what :meth:`SourceDegeneratedCtle.noise_sources
    <linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.noise_sources>` gives (the sources public, the topology
    the caller). ``stage`` one setting; ``c_next_f`` a load added to its C_L."""
    f = np.asarray(f_hz, dtype=float)
    g, r_s, c_s, r_d, c_l, g_o = stage._values(c_next_f)
    s = 2j * np.pi * f
    y_l = 1.0 / r_d + s * c_l
    y_s = 1.0 + s * r_s * c_s                                         # Y_S R_S / 2
    k = (g + g_o) * r_s / 2.0                                         # (g_m + g_o) R_S / 2
    d2 = np.abs(y_l * (y_s + k) + g_o * y_s) ** 2                     # abs(Delta R_S / 2)^2
    kt4 = 4.0 * BOLTZMANN * float(stage.temperature_k)
    with np.errstate(divide="ignore", invalid="ignore"):
        flicker = np.where(f > 0, float(stage.flicker_corner_hz) / np.where(f > 0, f, 1.0), 0.0)
    # each side's sources, doubled for the differential output (two independent halves; module notes)
    return {"input_pair": 2.0 * kt4 * stage.gamma * g * (1.0 + flicker) * np.abs(y_s) ** 2 / d2,
            "degeneration": 2.0 * (2.0 * kt4 / 4.0) * (g + g_o) ** 2 * r_s * np.ones(f.shape) / d2,     # 8kT/R_S |k|^2 = 2kT(g+g_o)^2 R_S
            "tail": 2.0 * kt4 * stage.gamma * float(stage.g_m_tail_s) * k ** 2 * np.ones(f.shape) / d2,
            "load": 2.0 * kt4 / r_d * np.abs(y_s + k) ** 2 / d2}


def passive_noise_sources(net, f_hz) -> dict:
    """A passive RC CTLE's sources at its differential output, V^2/Hz, by :data:`PASSIVE_CTLE_NOISE_SOURCES`'s names
    (:func:`ctle_noise`'s notes): what :meth:`PassiveRcCtle.noise_sources
    <linkelf.core.signal.analog.ctle_circuit.PassiveRcCtle.noise_sources>` gives. ``net`` one setting."""
    f = np.asarray(f_hz, dtype=float)
    r1, c1, r2, c2 = net._values()
    s = 2j * np.pi * f
    z2 = 1.0 / np.abs(1.0 / r1 + s * c1 + 1.0 / r2 + s * c2) ** 2      # abs(Z1 || Z2)^2
    kt4 = 4.0 * BOLTZMANN * float(net.temperature_k)
    return {"series_resistor": 2.0 * kt4 / r1 * z2, "shunt_resistor": 2.0 * kt4 / r2 * z2}


def cascade_noise_sources(members, f_hz) -> dict:
    """The sources of circuits in cascade at the cascade's output, V^2/Hz (:func:`ctle_noise`'s notes, "A cascade"): each member's
    own (``noise_sources``) through every later member's abs(H)^2 (``transfer``), named ``"stage<k>.<name>"`` (k from 1) when there
    is more than one. ``members`` each one setting with its output node's load already added
    (:meth:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit.with_output_load`)."""
    f = np.asarray(f_hz, dtype=float)
    gains = [np.abs(m.transfer(f)) ** 2 for m in members]
    out: dict = {}
    for k, m in enumerate(members):
        own = m.noise_sources(f)
        after = np.prod(gains[k + 1:], axis=0) if k + 1 < len(members) else np.ones(f.shape)
        for name, v in own.items():
            out[name if len(members) == 1 else f"stage{k + 1}.{name}"] = v * after
    return out


def ctle_noise_from_sources(f_hz, h, out: dict) -> CtleNoise:
    """A :class:`CtleNoise` from a circuit's transfer ``h`` on ``f_hz`` and its sources at its output ``out``: their sum, and each
    referred to the input, over abs(H)^2 (:meth:`CtleCircuit.noise <linkelf.core.signal.analog.ctle_contract.CtleCircuit.noise>`)."""
    f = np.asarray(f_hz, dtype=float)
    h2 = np.abs(h) ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        inp = {k: v / h2 for k, v in out.items()}
    total = sum(out.values())
    return CtleNoise(f, h, out, inp, total, sum(inp.values()))


def ctle_has_noise(circuit) -> bool:
    """Whether a circuit CTLE has noise of its own: its topology's answer
    (:attr:`CtleCircuit.has_noise <linkelf.core.signal.analog.ctle_contract.CtleCircuit.has_noise>`; a pair's or a passive network's
    resistors always do above 0 K, a cascade's when any stage's does)."""
    return bool(circuit.has_noise)


def ctle_noise(circuit, f_hz) -> CtleNoise:
    """A CTLE's noise from its circuit on ``f_hz``: each source at the differential output through its own transfer, their sum, and the
    same referred to the input.

    References, paraphrased: [J] K. Jung, Y. Lu and E. Alon, "Power Analysis and Optimization for High-Speed I/O Transceivers" (IEEE
    MWSCAS 2011), section III, the CTLE's integrated thermal noise; [P] S. Palermo, lecture 18 of ECEN 689 (2010), the circuits
    (:mod:`linkelf.core.signal.analog.ctle_circuit`).

    **The source-degenerated pair.** In the half circuit (the circuit's notes: Y_S = (2 / R_S)(1 + s R_S C_S) at the source, Y_L = 1 /
    R_D + s C_L at the drain, g_o = 1 / r_o), a current J_d into the drain, J_s into the source and i_n through the device from drain
    to source give the drain voltage v_d = (J_d (Y_S + g_m + g_o) + J_s (g_m + g_o) - i_n Y_S) / Delta, Delta = Y_L (Y_S + g_m + g_o) +
    g_o Y_S, the signal's own denominator. One-sided densities in each half:

    - the input device's channel noise, 4 k T gamma g_m (1 + f_c / f), as i_n: shaped like the signal, so referred to the input it is
      flat, 8 k T gamma / g_m differential (each device's 4 k T gamma / g_m at its own gate, and the differential input the
      difference of the two gates, so the two add);
    - the degeneration's thermal noise: R_S between the sources is R_S / 2 to the virtual ground in each half, 4 k T / (R_S / 2) as
      J_s; it is suppressed at low frequencies, where the source follows the gate, and gone where C_S shorts it;
    - each tail source's channel noise, 4 k T gamma g_m_tail, as J_s (0 for an ideal tail);
    - the load's thermal noise, 4 k T / R_D, as J_d, shaped by the output node alone.

    The two halves are independent, so the differential output density is twice each half's: v_od = v_d1 - v_d2. (R_S's own noise
    is one current that leaves one source and enters the other, so it is fully differential at 4 k T / R_S per half, four times that
    at the output: the same as two independent halves at 8 k T / R_S each.) The 1/f part has no value at 0 Hz: a frequency of 0
    takes the white part alone.

    **The closed form of [J].** With r_o infinite, no flicker, the two poles equal (w_p, [J]'s design point) and the tail's g_m equal
    to the input devices', each half's output noise integrated over all frequencies is [J]'s Equation (13): (k T / C_L) (1 + (A / 2)
    (2 gamma - (2 gamma - 1) / B + (2 gamma - 1) / B^2)), A = g_m R_D the peak gain and B = 1 + g_m R_S / 2 the DC loss; for a large
    boost (B much more than 1) the differential output's variance tends to (2 k T / C_L)(1 + gamma A), its Equation (14). Its terms
    split here as the input pair's (A / 2) gamma (1 + B^2) / B^2, the degeneration's (A / 2)(B - 1) / B^2, the tail's (A / 2) gamma
    (B - 1)^2 / B^2 and the load's 1; with an ideal tail, the default, the tail's term is not there.

    **The passive network.** Its two resistors' thermal noise, 4 k T / R1 and 4 k T / R2 as currents, at the output through the leg's
    output impedance Z1 || Z2 from a driving voltage source: 4 k T Re(Z1 || Z2) in each leg together, twice that differential.

    **A cascade.** Each stage's sources pass through every later stage's abs(H)^2; their input is referred through the whole
    cascade's.

    Not modelled: the devices' induced gate noise and its correlation; the noise of what drives the CTLE (the passive network's source
    impedance taken as 0).

    Its topology computes it (:meth:`CtleCircuit.noise <linkelf.core.signal.analog.ctle_contract.CtleCircuit.noise>`, from
    the sources above, :func:`pair_noise_sources`, :func:`passive_noise_sources` and :func:`cascade_noise_sources`); this function is
    its caller, kept for the code that calls it.

    Parameters
    ----------
    circuit : CtleCircuit
        Any topology of the contract (:class:`~linkelf.core.signal.analog.ctle_contract.CtleCircuit`), one setting
        (:meth:`~linkelf.core.signal.analog.ctle_circuit.SourceDegeneratedCtle.at`).
    f_hz : array_like

    Returns
    -------
    CtleNoise

    Raises
    ------
    ValueError
        A circuit whose tables hold more than one setting.

    Examples
    --------
    The pair of the circuit's example: its output noise up to 200 GHz, and the input pair's share:

    >>> from linkelf.core.signal.analog.ctle_circuit import SourceDegeneratedCtle
    >>> c = SourceDegeneratedCtle(20e-3, 200.0, 159.15494e-15, 250.0, 15.915494e-15)
    >>> n = ctle_noise(c, np.linspace(0.0, 200e9, 20001))
    >>> round(float(np.sqrt(n.output_variance_v2()["total"])) * 1e3, 3), round(n.shares()["input_pair"], 3)
    (1.307, 0.642)
    """
    return circuit.noise(f_hz)


def summer_noise_psd(f_hz, v_per_rthz: float, bandwidth_hz: float, *, fs_hz: float | None = None) -> np.ndarray:
    """An analog FFE's summer's own noise at its output: a white density ``v_per_rthz`` at the summer's input, through its single pole.

    The density is N0^2 |S(f)|^2 with S(f) = 1 / (1 + j f / f_s): N0^2 / (1 + (f / f_s)^2), whose integral over every frequency is
    the variance N0^2 pi f_s / 2, and whose autocorrelation is N0^2 (pi f_s / 2) exp(-2 pi f_s |tau|). On a sample grid of rate
    ``fs_hz`` it is that noise sampled: the density folded into the grid's band, sum over k of its values at f + k fs, which for one
    pole is the closed form

        N0^2 (pi f_s / fs) sinh(b) / (cosh(b) - cos(2 pi f / fs)),   b = 2 pi f_s / fs,

    on 0 to fs / 2, so the grid's noise holds the analog variance and autocorrelation exactly at every lag of the grid (the summer's
    pole on the signal is the bilinear transform's, as every rational filter of the package is; the noise, drawn by a shaper of its
    own density, needs no such transform). The noise does not depend on the taps: it joins after the weighted taps are summed, so a
    solve's choice of taps does not move it.

    Parameters
    ----------
    f_hz : array_like
    v_per_rthz : float
        The summer's input-referred white density, V/sqrt(Hz), 0 or more.
    bandwidth_hz : float
        Its pole, above 0.
    fs_hz : float, optional
        The grid's rate: the density sampled at it. None: the analog density.

    Returns
    -------
    numpy.ndarray
        One-sided density in V^2/Hz, on ``f_hz``.

    Raises
    ------
    ValueError
        A negative or non-finite density, or a pole not above 0.

    Examples
    --------
    The grid's density, at 32 samples per UI of 53.125 GBd with the pole at f_b, integrates to the analog variance N0^2 pi f_s / 2:

    >>> fs_b, fs, n0 = 53.125e9, 1.7e12, 2e-9
    >>> f = np.linspace(0.0, fs / 2, 400001)
    >>> round(float(np.trapezoid(summer_noise_psd(f, n0, fs_b, fs_hz=fs), f) / (n0 ** 2 * np.pi * fs_b / 2)), 6)
    1.0
    """
    n0 = float(v_per_rthz)
    fc = float(bandwidth_hz)
    if not (np.isfinite(n0) and n0 >= 0):
        raise ValueError(f"a summer's noise density is 0 or more, not {v_per_rthz!r}")
    if not (np.isfinite(fc) and fc > 0):
        raise ValueError(f"a summer's pole is above 0, not {bandwidth_hz!r}")
    f = np.asarray(f_hz, dtype=float)
    if fs_hz is None:
        return n0 ** 2 / (1.0 + (f / fc) ** 2)
    fs = float(fs_hz)
    b = 2.0 * np.pi * fc / fs
    # cosh(b) - cos(t) written as 2 sinh^2(b / 2) + 2 sin^2(t / 2), which keeps its digits when both are small
    return n0 ** 2 * (np.pi * fc / fs) * np.sinh(b) / (2.0 * np.sinh(0.5 * b) ** 2 + 2.0 * np.sin(np.pi * f / fs) ** 2)


def summer_circuit_noise_v2(g_m_s: float, tap_currents_a, node_c_f: float, *, r_d_ohm: float | None = None, window_s: float | None = None,
                            gamma: float = 2.0 / 3.0, tail_v_star_v: float = 0.2, temperature_k: float = 300.0) -> dict:
    """A current summer's own noise at the slicer's instant, by source, V^2 differential (:mod:`linkelf.core.signal.analog.summer_circuit`).

    The noise currents into the node, one-sided and differential: the cursor pair near balance, 4 k T gamma g_m on each side, 8 k T gamma
    g_m in all (its tail's noise is common to both sides there); each tap's pair, steered hard, passes its tail source's noise whole to
    the side it drives, 4 k T gamma g_tail with g_tail = 2 I_j / V*_tail (one device carrying I_j), and adds none of its own, its on
    device degenerated by the tail; each load resistor, 4 k T / R_D. A tap's noise follows the current it applies, so it moves with
    the tap.

    **On a resistive load** the node is one pole, whose noise bandwidth 1 / (4 R_D C) turns a density S into S R_D^2 / (4 R_D C):

        2 k T / C  (the loads)  +  2 k T gamma g_m R_D / C  +  k T gamma R_D / C sum_j 2 I_j / V*_tail.

    **Integrating over a window W**, a white current of one-sided density S leaves S W / (2 C^2), and the reset leaves k T / C a side:

        2 k T / C  (the reset)  +  4 k T gamma g_m W / C^2  +  2 k T gamma W / C^2 sum_j 2 I_j / V*_tail.

    Parameters
    ----------
    g_m_s : float
        Each cursor device's transconductance, S.
    tap_currents_a : array_like
        Each tap's tail current as applied, A.
    node_c_f : float
        C, each side's whole capacitance, F.
    r_d_ohm, window_s : float
        One of the two: a resistive load's R_D, or an integrating summer's W.
    gamma, tail_v_star_v, temperature_k : float

    Returns
    -------
    dict of str to float
        ``"load"`` or ``"reset"``, ``"cursor_pair"`` and ``"tap_tails"``.

    Raises
    ------
    ValueError
        Both of a load and a window, or neither.

    Examples
    --------
    >>> n = summer_circuit_noise_v2(10e-3, [1e-3], 30e-15, r_d_ohm=100.0)
    >>> round(sum(n.values()) ** 0.5 * 1e3, 4), {k: round(v / sum(n.values()), 3) for k, v in n.items()}
    (0.7431, {'load': 0.5, 'cursor_pair': 0.333, 'tap_tails': 0.167})
    """
    if (r_d_ohm is None) == (window_s is None):
        raise ValueError("a summer has a resistive load (r_d_ohm) or integrates over a window (window_s): give one")
    kt_c = BOLTZMANN * float(temperature_k) / float(node_c_f)
    tails = float(np.sum(2.0 * np.abs(np.asarray(tap_currents_a, dtype=float)))) / float(tail_v_star_v)
    if r_d_ohm is not None:
        r = float(r_d_ohm)
        return {"load": 2.0 * kt_c, "cursor_pair": 2.0 * kt_c * gamma * float(g_m_s) * r, "tap_tails": kt_c * gamma * tails * r}
    r = float(window_s) / float(node_c_f)
    return {"reset": 2.0 * kt_c, "cursor_pair": 4.0 * kt_c * gamma * float(g_m_s) * r, "tap_tails": 2.0 * kt_c * gamma * tails * r}


def driver_ffe_noise_v2_per_hz(r_t_ohm: float, *, temperature_k: float = 300.0, tail_a: float = 0.0, gamma: float = 2.0 / 3.0,
                               tail_v_star_v: float = 0.2) -> dict:
    """A matched driver's own noise at the matched receiver below its output's pole, by source, one-sided, V^2/Hz differential (:mod:`linkelf.core.signal.analog.driver_ffe_circuit`). The receiver's own termination is not the driver's.

    Each output of a matched driver is a resistance R_t at one temperature, whatever switches, resistors and shunts make it, so its open
    noise is 4 k T R_t (Nyquist); the match halves the voltage, two outputs add: 2 k T R_t. A current-mode driver's is its two loads',
    the same, and its tails': steered, each tap's pair passes its tail source's 4 k T gamma g_tail, g_tail = 2 I / V*_tail, whole to one
    output, and adds none of its own; into R_t / 2 the tails give 2 k T gamma (I_T / V*_tail) R_t^2.

    Parameters
    ----------
    r_t_ohm : float
        The termination a side, ohm.
    temperature_k : float, default 300
    tail_a : float, default 0
        A current-mode driver's tails together, A.
    gamma, tail_v_star_v : float

    Returns
    -------
    dict of str to float
        ``"termination"``, and with a tail ``"tails"``.

    Examples
    --------
    >>> n = driver_ffe_noise_v2_per_hz(50.0, tail_a=8e-3)
    >>> [round(v ** 0.5 * 1e9, 4) for v in n.values()]
    [0.6436, 0.7431]
    """
    kt = BOLTZMANN * float(temperature_k)
    r = float(r_t_ohm)
    out = {"termination": 2.0 * kt * r}
    if tail_a:
        out["tails"] = 2.0 * kt * gamma * float(tail_a) / float(tail_v_star_v) * r ** 2
    return out


def laser_driver_noise_a2_per_hz(*, temperature_k: float = 300.0, tail_a: float = 0.0, source_a: float = 0.0, v_star_v: float = 0.2, gamma: float = 2.0 / 3.0,
                                 r_ohm: float = math.inf) -> dict:
    """A laser driver's own noise as a current at its output, by source, one-sided, A^2/Hz (:mod:`linkelf.core.signal.analog.laser_driver_circuit`).

    A current source of I at an overdrive V* has g_m = 2 I / V* and the channel noise 4 k T gamma g_m. The tail's reaches the output whole while the pair steers it there, through a device that is then a cascode and
    adds none of its own, and not at all otherwise: what is given is the first. A resistance across or behind the output, a back termination or a switch in triode, gives 4 k T / R.

    Parameters
    ----------
    temperature_k : float, default 300
    tail_a, source_a : float
        The steered tail and the bias source, A.
    v_star_v, gamma : float
        Of both sources.
    r_ohm : float, default inf

    Returns
    -------
    dict of str to float
        ``"tail"``, ``"bias_source"``, ``"termination"``.

    Examples
    --------
    >>> n = laser_driver_noise_a2_per_hz(tail_a=4e-3, source_a=3e-3, gamma=1.0, r_ohm=300.0)
    >>> [round(v ** 0.5 * 1e12, 2) for v in n.values()]                       # pA/rtHz
    [25.74, 22.29, 7.43]
    """
    kt4 = 4.0 * BOLTZMANN * float(temperature_k)
    of_current = kt4 * float(gamma) * 2.0 / float(v_star_v)
    return {"tail": of_current * float(tail_a), "bias_source": of_current * float(source_a), "termination": kt4 / float(r_ohm)}


def loaded_pairs_noise_v2_per_hz(r_d_ohm: float, g_m_s: float, *, gamma: float = 2.0 / 3.0, temperature_k: float = 300.0) -> float:
    """The noise of differential pairs at balance on one pair of resistive loads, ahead of the node's pole, one-sided, V^2/Hz differential:
    each side its load's 4 k T R_D and its devices' 4 k T gamma g_m R_D^2, two sides. A tail's noise is common to both sides.

    Parameters
    ----------
    r_d_ohm : float
        Each side's load, ohm.
    g_m_s : float
        The transconductance of every device on one side together, S.
    gamma, temperature_k : float

    Returns
    -------
    float

    Examples
    --------
    >>> round(loaded_pairs_noise_v2_per_hz(100.0, 10e-3, gamma=1.0) ** 0.5 * 1e9, 4)
    2.5743
    """
    r = float(r_d_ohm)
    return 8.0 * BOLTZMANN * float(temperature_k) * (r + float(gamma) * float(g_m_s) * r * r)


def switched_pair_noise_a2_per_hz(tail_a, steer, v_star_v, *, law: str = "square", gamma: float = 2.0 / 3.0, tail_v_star_v: float = 0.2,
                                  temperature_k: float = 300.0) -> np.ndarray:
    """A differential pair's noise in its differential output current while it is steered, one-sided, A^2/Hz.

    With the tail I split into I (1 + m) / 2 and I (1 - m) / 2, m the steering, the two devices' transconductances are g_1 and g_2. A device's
    channel noise 4 k T gamma g sees its own source joined to the other's: the part that reaches the difference makes, for the two,
    4 k T gamma 4 g_1 g_2 / (g_1 + g_2), 8 k T gamma g at balance and none once one side is off. The tail source's 4 k T gamma g_tail,
    g_tail = 2 I / V*_tail, divides between the sides as their transconductances do, and leaves ((g_1 - g_2) / (g_1 + g_2))^2 of itself in the
    difference, none at balance and the whole when steered. By the square law g_1 and g_2 go as the square roots of the two currents, sqrt(1 +-
    m) I / V*; by tanh as the currents, (1 +- m) I / V*.

    Parameters
    ----------
    tail_a : array_like
        I, A, 0 or more.
    steer : array_like
        m, the differential current over I, from -1 to 1.
    v_star_v : array_like
        V* of a device at balance, I / g_m, V.
    law : {"square", "tanh"}, default "square"
    gamma, tail_v_star_v, temperature_k : float

    Returns
    -------
    numpy.ndarray

    Examples
    --------
    At balance the pair's own, 8 k T gamma g_m; steered, the tail's, whole:

    >>> s = switched_pair_noise_a2_per_hz(1e-3, np.array([0.0, 1.0]), 0.2, gamma=1.0, tail_v_star_v=0.2)
    >>> (s / (4 * 1.380649e-23 * 300.0 * 1e-3 / 0.2)).round(9).tolist()
    [2.0, 2.0]
    """
    i, m = np.asarray(tail_a, dtype=float), np.clip(np.asarray(steer, dtype=float), -1.0, 1.0)
    g1, g2 = (np.sqrt(1 + m), np.sqrt(1 - m)) if law == "square" else (1 + m, 1 - m)
    with np.errstate(divide="ignore", invalid="ignore"):
        own = np.where(i > 0, i / np.asarray(v_star_v, dtype=float), 0.0) * 4 * g1 * g2 / (g1 + g2)
    split = ((g1 - g2) / (g1 + g2)) ** 2
    return 4.0 * BOLTZMANN * float(temperature_k) * gamma * (own + 2 * i / float(tail_v_star_v) * split)


class TiaNetworkNoise(NamedTuple):
    """A circuit TIA's noise behind a network (:func:`tia_network_noise`), per frequency and source.

    Attributes
    ----------
    input_a2_per_hz : dict of str to numpy.ndarray
        Each source's density referred to the photodiode's current, A^2/Hz: its node current over abs(H)^2.
    output_v2_per_hz : dict of str to numpy.ndarray
        Each source's density at the loop's output, V^2/Hz.
    z_ohm : numpy.ndarray
        The transimpedance from the photodiode's current, A H / (Y_s + Y_in), V/A.
    """

    input_a2_per_hz: dict
    output_v2_per_hz: dict
    z_ohm: np.ndarray


def tia_network_noise(circuit, f_hz, norton, *, front_end_temperature_k: float = 0.0) -> TiaNetworkNoise:
    """A circuit TIA's noise with the network before its pin as its exact Norton equivalent: every source is the node
    current of :func:`tia_pin_noise` with Z_s = 1 / Y_s (e_n through abs(Y_s + j w C_in + Y_F), i_n and R_F's 4 k T / R_F), at the
    output through A / (Y_s + Y_in), and referred to the photodiode's current through abs(H): the input-referred density is the node
    current over abs(H)^2, each exact per frequency.

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        Referred to its pin.
    f_hz : array_like
    norton : Norton
        Y_s and H on ``f_hz`` (:func:`~linkelf.core.signal.analog.network.norton_at_port`).
    front_end_temperature_k : float, default 0
        The network's own thermal noise (its coils', lines' and the photodiode's shunt resistance) at this temperature, as the
        source ``"front_end"``, the node current 4 k T Re(Y_s) (Twiss's theorem); 0: left out.

    Returns
    -------
    TiaNetworkNoise

    Examples
    --------
    With the photodiode's 60 fF at the pin (H = 1), the input-referred noise is the loop's own:

    >>> from linkelf.core.signal.analog.network import Norton
    >>> from linkelf.core.signal.analog.tia_circuit import ShuntFeedbackTia
    >>> t = ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=0.0, c_in_f=40e-15, e_n_v_per_rthz=0.58e-9)
    >>> f = np.array([1e9, 30e9])
    >>> n = tia_network_noise(t, f, Norton(2j * np.pi * f * 60e-15, np.ones(2)))
    >>> r325 = tia_noise(ShuntFeedbackTia(400.0, 8.0, 45e9, c_pd_f=60e-15, c_in_f=40e-15, e_n_v_per_rthz=0.58e-9), f)
    >>> bool(np.allclose(sum(n.input_a2_per_hz.values()), r325.input_a2_per_hz, rtol=1e-12))
    True
    """
    f = np.asarray(f_hz, dtype=float)
    y_s, h = np.asarray(norton.y_s, dtype=complex), np.asarray(norton.h, dtype=complex)
    with np.errstate(divide="ignore", invalid="ignore"):
        z_s = np.where(y_s == 0, np.inf, 1.0 / np.where(y_s == 0, 1.0, y_s))
    pin = tia_pin_noise(circuit, f, z_s, front_end_temperature_k=front_end_temperature_k)
    z2 = np.abs(circuit.pin_transimpedance(f)) ** 2 * np.abs(pin.share) ** 2
    h2 = np.abs(h) ** 2
    node = dict(pin.node)
    if front_end_temperature_k > 0:
        node["front_end"] = np.asarray(pin.front_end, dtype=float)
    return TiaNetworkNoise({k: v / h2 for k, v in node.items()}, {k: v * z2 for k, v in node.items()},
                           circuit.network_transimpedance(f, norton))


# ------------------------------------------------------------------ a receive front end's noise, source by source

class FrontEndNoise(NamedTuple):
    """A receive front end's noise at its output, source by source (:func:`front_end_noise`).

    Attributes
    ----------
    parts_v2 : dict
        Each source's output noise power, V^2: the TIA's (``feedback_resistor``, ``input_current``, ``input_voltage`` (its e_n through
        the node's admittance), ``output_stage``), the network's own thermal noise (``front_end``), the stages' after the loop
        (``stages``) and the photodiode's dark current's shot noise (``dark_current``).
    z_dc_ohm : float
        The whole DC transimpedance, from the photodiode's current to the output, ohm.
    bandwidth_hz : float
        The whole response's -3 dB point, Hz.
    """

    parts_v2: dict
    z_dc_ohm: float
    bandwidth_hz: float

    @property
    def total_v2(self) -> float:
        return float(sum(self.parts_v2.values()))

    @property
    def input_rms_a(self) -> float:
        """The output's RMS over the DC transimpedance: the noise referred to the photodiode's current, A."""
        return math.sqrt(self.total_v2) / self.z_dc_ohm

    @property
    def averaged_a_per_rthz(self) -> float:
        """:attr:`input_rms_a` over sqrt(:attr:`bandwidth_hz`), the averaged input-referred density, A/sqrt(Hz)."""
        return self.input_rms_a / math.sqrt(self.bandwidth_hz)

    def optical_rms_w(self, responsivity_a_per_w: float) -> float:
        """:attr:`input_rms_a` over the responsivity: the noise referred to the optical input, W."""
        return self.input_rms_a / float(responsivity_a_per_w)

    def shares(self) -> dict:
        """Each source's share of the output noise power."""
        t = self.total_v2
        return {k: v / t for k, v in self.parts_v2.items()}


def _front_grid(bandwidth_hz: float, points: int) -> np.ndarray:
    lin = np.linspace(bandwidth_hz * 1e-4, 4.0 * bandwidth_hz, int(points))
    geo = np.geomspace(4.0 * bandwidth_hz, 400.0 * bandwidth_hz, max(int(points) // 2, 16))[1:]
    return np.concatenate([lin, geo])


def front_end_noise(circuit, post, source, *, bandwidth_hz: float, temperature_k: float = 300.0, dark_current_a: float = 0.0,
                    points: int = 4001) -> FrontEndNoise:
    """A receive front end's output noise source by source: a circuit TIA (its pin-referred form) on the network before its pin, the
    stages after its loop, and the photodiode's dark current.

    Each source's density at the output is integrated by the trapezoid rule on a linear grid to four times ``bandwidth_hz`` and a
    geometric one to 400 times it, with the tail beyond taken as falling as 1/f^2 (every source is behind the loop's two poles); the
    whole response's -3 dB point is read on the same grid. The TIA's sources come from :func:`tia_network_noise` with the network's
    own thermal noise (``front_end``, 4 k T Re(Y_s)); the stages' own noise from their :meth:`noise_parts`; the dark current's shot
    noise 2 q I_d through the whole transimpedance.

    Parameters
    ----------
    circuit : ShuntFeedbackTia
        Referred to its pin (``c_pd_f`` 0).
    post : OutputBuffer, GainStages or None
    source : NortonSource
        The network before the pin (:func:`~linkelf.blocks.network.network_norton`).
    bandwidth_hz : float
        The scale of the grid (the system level's bandwidth).
    temperature_k : float, default 300
        The network's temperature.
    dark_current_a : float, default 0
    points : int, default 4001

    Returns
    -------
    FrontEndNoise

    Examples
    --------
    >>> from linkelf.core.signal.analog.network import Norton
    >>> from linkelf.core.signal.analog.tia_circuit import NortonSource, ShuntFeedbackTia
    >>> c = ShuntFeedbackTia.from_response(500.0, c_t_f=100e-15, c_pd_f=40e-15, bandwidth_hz=35e9, q=2 ** -0.5,
    ...                                    e_n_v_per_rthz=1e-9).at_pin()
    >>> src = NortonSource(lambda f: Norton(2j * np.pi * np.asarray(f) * 40e-15, np.ones(np.shape(f))), capacitance_f=40e-15)
    >>> n = front_end_noise(c, None, src, bandwidth_hz=35e9)
    >>> sorted(k for k, v in n.parts_v2.items() if v > 0), round(n.bandwidth_hz / 1e9, 2)
    (['feedback_resistor', 'input_voltage'], 35.0)
    """
    from linkelf.core.operators.filters import zpk_response

    f = _front_grid(float(bandwidth_hz), points)
    norton = source.norton(f)
    net = tia_network_noise(circuit, f, norton, front_end_temperature_k=float(temperature_k))
    g = np.ones(f.shape, dtype=complex) if post is None else np.asarray(post.response(f), dtype=complex)
    g2 = np.abs(g) ** 2

    def integral(density) -> float:
        d = np.asarray(density, dtype=float)
        return float(np.trapezoid(d, f) + d[-1] * f[-1])

    parts = {k: integral(v * g2) for k, v in net.output_v2_per_hz.items()}
    if post is not None:
        dens = np.zeros(f.shape)
        for e2, z in post.noise_parts():
            dens = dens + e2 * np.abs(zpk_response(f, z)) ** 2
        parts["stages"] = integral(dens)
    z = np.asarray(net.z_ohm, dtype=complex) * g
    parts["dark_current"] = integral(2 * ELEMENTARY_CHARGE_C * float(dark_current_a) * np.abs(z) ** 2)
    m = np.abs(z) / abs(z[0])
    k = int(np.argmax(m < 2 ** -0.5))
    bw = float(np.interp(2 ** -0.5, [m[k], m[k - 1]], [f[k], f[k - 1]])) if k > 0 else float("nan")
    return FrontEndNoise(parts, float(abs(z[0])), bw)


def driver_junction_noise_v2(c_junction_f: float, temperature_k: float = 300.0) -> float:
    """The thermal noise across a modulator's junction driven by a switching driver, V^2: k T / C_j.

    The driver's switch, on, is a resistance; with the crossing's series resistances and every capacitance it is a passive RC network
    in equilibrium, whose noise on each capacitance is k T / C whatever the resistances (equipartition). The switch's channel noise
    coefficient (gamma, above 1 in short channels) raises the switch's share by up to that factor; at a few hundred uV RMS across a
    junction swung by volts it is some 70 dB below the signal, so the circuit's figure reports it and no run draws it.

    Parameters
    ----------
    c_junction_f : float
        The junction's capacitance, F, above 0.
    temperature_k : float, default 300

    Examples
    --------
    >>> round(float(np.sqrt(driver_junction_noise_v2(15e-15))) * 1e3, 4)
    0.5255
    """
    if not float(c_junction_f) > 0:
        raise ValueError(f"the junction's capacitance is above 0, not {c_junction_f!r}")
    return BOLTZMANN * float(temperature_k) / float(c_junction_f)

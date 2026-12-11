"""Electrical device noise: VGA, transmitter SNR, ADC quantization, calibration noise.
"""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from linkelf.core.noise import declarations as NS

__all__ = ["vga_noise", "tx_noise_rms_v", "injected_noise_flat", "injected_noise_highpass", "QuantizationNoise",
           "quantization_noise"]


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

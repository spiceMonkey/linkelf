"""Noise declarations a profile places: the standard's definitions, or physical sources.

A standard profile reproduces its standard's noise definitions; a design profile declares the noise
where it physically is. Both are sets of :class:`~linkelf.core.noise.declarations.NoiseDeclaration`, which the
time-domain engine realizes (:func:`linkelf.blocks.noise.place_noise`); there is no engine mode.

- **Annex 93A** (:func:`annex_93a_noise`): the transmitter noise sigma_TX of Eq. (93A-30) (referred to
  the equalized cursor) at the slicer with unity shaping; the receiver noise eta_0 shaped by the
  declared filter H_r H_ctf (Eq. (93A-35), no Rx FFE in the annex) and injected at the slicer.
- **Annex 178A** (:func:`annex_178a_noise`): the transmitter noise per symbol at the transmitter's
  output (SNR_TX referred to the peak level, 178A since D1.3 comment #511) and eta_0 at the receiver
  input through H_r, both carried through the chain like the signal; they reach the slicer as 178A's
  S_tn and S_rn.
- **Physical** (:func:`physical_noise`): the same physical placements with any further sources a
  design declares (AC common-mode noise, a calibration injection, a TIA's input noise).
- **Jitter** (:func:`clock_jitter`): random, dual-Dirac, duty-cycle, bounded uncorrelated and periodic
  jitter, and a frequency offset, at a clock point.

:func:`standard_noise` picks the definitions from the annex (:func:`linkelf.core.methods.infer_annex`,
the same inference as the procedures).
"""

from __future__ import annotations

import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.noise import jitter as JT
from linkelf.core.methods import annex_methods

__all__ = ["tx_noise_93a30_v", "annex_93a_noise", "annex_178a_noise", "physical_noise", "clock_jitter",
           "standard_noise"]


def tx_noise_93a30_v(cursor_v, snr_tx_db) -> float:
    """sigma_TX of IEEE 802.3 Eq. (93A-30): the transmitter noise at the slicer, h(0) 10^(-SNR_TX / 20).

    Parameters
    ----------
    cursor_v : float
        The equalized pulse's cursor h(0) at the full swing, (L - 1) A_s / R_LM by 93A.1.6 c).
    snr_tx_db : float

    Examples
    --------
    >>> round(tx_noise_93a30_v(0.3, 32.5), 9)
    0.007114121
    """
    return float(cursor_v) * 10 ** (-float(snr_tx_db) / 20)


def annex_93a_noise(*, tx_sigma_v, eta0_v2_per_hz, f_hz, rx_filter, extra=(), rx_note="") -> tuple:
    """The Annex 93A noise definitions, slicer-referred.

    Parameters
    ----------
    tx_sigma_v : float
        sigma_TX (Eq. (93A-30), :func:`tx_noise_93a30_v`).
    eta0_v2_per_hz : float
        One-sided receiver input noise density eta_0 in V^2/Hz (Table 93A-1 gives V^2/GHz: divide by 1e9).
    f_hz : array_like
        Frequencies ``rx_filter`` is given on (the channel grid).
    rx_filter : array_like
        H_r(f) H_ctf(f) of the evaluated setting on ``f_hz`` (Eq. (93A-35)).
    extra : sequence of NoiseDeclaration
        Further slicer-referred sources (AC common-mode noise, the Rx-calibration noise sigma_ne).
    rx_note : str
        Recorded on the receiver source (e.g. what ``rx_filter`` includes).

    Returns
    -------
    tuple of NoiseDeclaration

    Examples
    --------
    >>> f = np.linspace(0, 50e9, 6)
    >>> d = annex_93a_noise(tx_sigma_v=1e-3, eta0_v2_per_hz=8.2e-18, f_hz=f, rx_filter=np.ones(6))
    >>> [(x.source_id, x.node.label(), x.shaping if isinstance(x.shaping, str) else x.shaping.name) for x in d]
    [('tx_noise', 'slicer', 'unity'), ('rx_eta0', 'slicer', 'H_r H_ctf')]
    """
    tx = NS.NoiseDeclaration("tx_noise", "voltage", NS.RmsAtNode(float(tx_sigma_v)), NS.Node.slicer(), "unity",
                             block="tx", note="Annex 93A: sigma_TX of Eq. (93A-30), referred to the equalized cursor")
    rx = NS.NoiseDeclaration("rx_eta0", "voltage", NS.FlatDensity(float(eta0_v2_per_hz)), NS.Node.slicer(),
                             NS.DeclaredFilter((np.asarray(f_hz, dtype=float), np.asarray(rx_filter)), "H_r H_ctf"),
                             block="rx", note="Annex 93A: eta_0 through H_r H_ctf, Eq. (93A-35)" +
                             (f"; {rx_note}" if rx_note else ""))
    return (tx, rx, *extra)


def annex_178a_noise(*, tx_rms_v, eta0_psd_v2_per_hz, f_hz, tx_block="tx", rx_node=NS.Node("ctle", "input"),
                     tx_slicer_rms_v=None, rx_slicer_rms_v=None, extra=()) -> tuple:
    """The Annex 178A noise definitions, at their physical points and shaped by the chain.

    Parameters
    ----------
    tx_rms_v : float
        Transmitter noise RMS per symbol at its output (SNR_TX against the peak level,
        :func:`linkelf.core.noise.devices.tx_noise_rms_v`), held for the UI after the Tx FFE (178A-21, 178A-22 of IEEE P802.3dj D3.3, a draft).
    eta0_psd_v2_per_hz : array_like
        Receiver noise density at the receiver input on ``f_hz``: eta_0 |H_r|^2 (178A-19).
    f_hz : array_like
    tx_block : str, default "tx"
    rx_node : Node, default the CTLE's input
        Where eta_0 joins (after H_r, before the CTLE).
    tx_slicer_rms_v, rx_slicer_rms_v : float, optional
        S_tn and S_rn as the statistical engine evaluates them (for slicer-level comparisons).
    extra : sequence of NoiseDeclaration

    Returns
    -------
    tuple of NoiseDeclaration
    """
    tx = NS.NoiseDeclaration("tx_noise", "voltage", NS.RmsAtNode(float(tx_rms_v)), NS.Node(tx_block, "output"),
                             "chain", block=tx_block, per_ui=True, slicer_rms_v=tx_slicer_rms_v,
                             note="Annex 178A: Tx noise per symbol at the Tx output (S_tn, 178A-21, 178A-22)")
    rx = NS.NoiseDeclaration("rx_eta0", "voltage", NS.Psd(np.asarray(f_hz, dtype=float),
                                                           np.asarray(eta0_psd_v2_per_hz, dtype=float)),
                             rx_node, "chain", block="rx", slicer_rms_v=rx_slicer_rms_v,
                             note="Annex 178A: eta_0 at the receiver input through H_r (S_rn, 178A-19)")
    return (tx, rx, *extra)


def physical_noise(*, tx_rms_v, rx_sources, tx_block="tx", rx_node=NS.Node("ctle", "input"), f_hz) -> tuple:
    """Physical (design) placement: Tx noise per symbol at the transmitter's output, and every receiver
    source given as a density at ``rx_node`` (``rx_sources``: {source_id: psd on f_hz}), shaped by the chain.

    Examples
    --------
    >>> f = np.linspace(0, 1e9, 3)
    >>> d = physical_noise(tx_rms_v=1e-3, rx_sources={"rx_eta0": np.full(3, 1e-18)}, f_hz=f)
    >>> [(x.source_id, x.node.label(), x.per_ui) for x in d]
    [('tx_noise', 'tx.output', True), ('rx_eta0', 'ctle.input', False)]
    """
    tx = NS.NoiseDeclaration("tx_noise", "voltage", NS.RmsAtNode(float(tx_rms_v)), NS.Node(tx_block, "output"),
                             "chain", block=tx_block, per_ui=True, note="Tx noise per symbol at the Tx output")
    f = np.asarray(f_hz, dtype=float)
    rx = tuple(NS.NoiseDeclaration(k, "voltage", NS.Psd(f, np.asarray(v, dtype=float)), rx_node, "chain", block="rx")
               for k, v in rx_sources.items())
    return (tx, *rx)


def clock_jitter(block: str, *, rj_ui=0.0, dd_ui=0.0, dcd_ui=0.0, buj=None, pj=(), freq_offset_ppm=0.0, ssc=None) -> tuple:
    """Jitter at the clock of ``block``: random (Gaussian rms, white per UI), dual-Dirac, duty-cycle
    distortion (peak to peak), bounded uncorrelated, periodic tones, a frequency offset and spread spectrum.

    Parameters
    ----------
    block : str
    rj_ui, dd_ui, dcd_ui : float
    buj : BoundedJitter or float, optional
        A bound alone means uniform draws (:class:`~linkelf.core.noise.jitter.BoundedJitter`).
    pj : sequence of (amplitude_ui, f_hz[, phase_rad])
    freq_offset_ppm : float
        A receiver clock's offset against the transmitter's (a sampler only).
    ssc : SpreadSpectrum, optional
        Spread-spectrum clocking, :class:`~linkelf.core.noise.jitter.SpreadSpectrum` (a sampler only, as the offset).

    Examples
    --------
    >>> [d.source_id for d in clock_jitter("tx", rj_ui=0.01, dd_ui=0.02, dcd_ui=0.01, buj=0.02, pj=[(0.1, 1e6)])]
    ['tx.rj', 'tx.dd', 'tx.dcd', 'tx.buj', 'tx.pj']
    """
    out = []
    node = NS.Node(block, "clock")

    def add(suffix, level):
        out.append(NS.NoiseDeclaration(f"{block}.{suffix}", "timing", level, node, "unity", block=block))

    if rj_ui:
        add("rj", NS.RmsAtNode(float(rj_ui)))
    if dd_ui:
        add("dd", JT.DualDirac(float(dd_ui)))
    if dcd_ui:
        add("dcd", JT.DutyCycle(float(dcd_ui)))
    if buj:
        add("buj", buj if isinstance(buj, JT.BoundedJitter) else JT.BoundedJitter(float(buj)))
    if len(pj):
        add("pj", JT.PeriodicJitter(tuple(pj)))
    if freq_offset_ppm:
        add("ppm", JT.FrequencyOffset(float(freq_offset_ppm)))
    if ssc is not None:
        if not isinstance(ssc, JT.SpreadSpectrum):
            raise TypeError(f"ssc must be a SpreadSpectrum, not {type(ssc).__name__}")
        add("ssc", ssc)
    return tuple(out)


def standard_noise(annex: str, *, slicer: dict, physical: dict) -> tuple:
    """The standard's noise declarations for ``annex``: :func:`annex_93a_noise` (``slicer`` keywords) for
    Annex 93A (with or without 802.3ck), :func:`annex_178a_noise` (``physical`` keywords) for 178A.

    Examples
    --------
    >>> f = np.linspace(0, 1e9, 3)
    >>> s = dict(tx_sigma_v=1e-3, eta0_v2_per_hz=1e-18, f_hz=f, rx_filter=np.ones(3))
    >>> p = dict(tx_rms_v=1e-3, eta0_psd_v2_per_hz=np.full(3, 1e-18), f_hz=f)
    >>> [d.node.label() for d in standard_noise("93A+ck", slicer=s, physical=p)]
    ['slicer', 'slicer']
    >>> [d.node.label() for d in standard_noise("178A", slicer=s, physical=p)]
    ['tx.output', 'ctle.input']
    """
    if annex_methods(annex).noise_placement == "slicer":
        return annex_93a_noise(**slicer)
    return annex_178a_noise(**physical)

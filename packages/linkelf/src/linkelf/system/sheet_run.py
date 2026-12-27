"""A config sheet's link run at the settings its blocks hold, with the sheet's own noise, in either engine.

A link :func:`~linkelf.system.reference.reference_link` builds from a config sheet holds the sheet's transmitter, channel, packages and
receiver, and its transmitter's jitter; the sheet's transmitter noise (``SNR_TX``) and receiver noise (``eta_0``) are no values of a
block: a sheet states them as definitions its annex applies. An engine given the configured link alone runs it without them.
:func:`run_sheet_link` runs it with them, and makes no search:

- **the statistical engine** walks the link's blocks with the sheet's parameters and what the sheet's own run settles first (its annex's
  methods and noise placement, the switches toward the annex's text, its ADC chain, its target error ratio and level mismatch). At the
  settings a search of the sheet found, it gives that search's margin, to the bit on a link with no crosstalk; a crosstalk path is read at
  its worst phase of the walked pulse, some thousandths of a dB from the search's;
- **the time-domain engine** runs the link with the same noise placed as the annex defines it (:mod:`linkelf.profiles.noise`). By Annex 93A of IEEE Std 802.3-2022 both are defined at the slicer: sigma_TX of Equation (93A-30) and
  sigma_N of Equation (93A-35), as the statistical engine reads them at these settings. By Annex 178A of IEEE P802.3dj D3.3 (a draft) they
  enter where they are: the transmitter's per symbol at its output, ``eta_0`` through the receiver's filter H_r at the input of the block
  after the channel (178A-19, 178A-21, 178A-22). What else of the sheet the link's blocks do not hold is not in the count, and the result
  says so: the level mismatch R_LM (the transmitter's levels are equally spaced), the quantization noise of N_qb and the sequence detector.

**An edited link.** A link the sheet does not describe any more (a block added, taken out or changed:
:func:`~linkelf.system.lower.lower` refuses it, naming the block) runs with its blocks' own sources and the sheet's two noises placed
at their physical points, in both engines, a transmitter given its own noise keeping that; so is a link given noise of its own
beside the sheet's. The result's warnings say so.

A link configured without a whole sheet has nothing to add: it is refused, and an engine's own ``run`` takes it.
"""

from __future__ import annotations

import dataclasses

import numpy as np

from linkelf.blocks import AdcQuantizer, Ctle, MlseDetector, NoiseAdder, RxFilter, Sampler, SymbolFFE, Vga
from linkelf.core.noise.declarations import NoiseDeclaration, Node, RmsAtNode
from linkelf.core.noise.devices import tx_noise_rms_v
from linkelf.engines.base import Result
from linkelf.engines.statistical._records import truth, vec
from linkelf.engines.statistical.chain import rx_filters
from linkelf.engines.statistical.noise import eta0_density_shape
from linkelf.io.com_config import ConfigError
from linkelf.profiles.noise import annex_178a_noise
from linkelf.system.config import ConfiguredLink, configure
from linkelf.system.lower import lower
from linkelf.system.reference import sheet_parameters
from linkelf.system.run import run_system

__all__ = ["run_sheet_link", "walk_sheet_link"]

#: the receiver noise's grid: to this many times the signaling rate, in this many points
_F_MAX_BAUD, _F_POINTS = 16.0, 16385
#: what a run of an edited link says of its noise
_EDITED = ("the link's blocks are not all those its sheet describes, so the sheet's transmitter and receiver noise are placed where they enter "
           "the link, beside its blocks' own sources (a transmitter given its own noise keeps that instead of the sheet's), and not by the "
           "annex's definitions at the slicer")
#: the source ids of the two noises
_IDS = ("tx_noise", "rx_eta0")


def _case(conf: ConfiguredLink) -> int:
    """The sheet's package case the link holds, from 0."""
    return next((int(b.package_case) for n in conf.link.through if (b := conf.link.blocks[n]) is not None and hasattr(b, "package_case")), 0)


def _snr_tx_db(par, case: int) -> float | None:
    """The sheet's SNR_TX of the case, as its run picks it."""
    if par.tx.snr_tx_db is None:
        return None
    values = vec(par.tx.snr_tx_db)
    at = int(par.package.tx_die_row) - 1 if truth(par.package.worst_case_port_z or 0) else case
    return float(values[min(at, values.size - 1)])


def _physical(conf: ConfiguredLink, par) -> tuple:
    """The sheet's two noises where they enter the link (module notes)."""
    link = conf.link
    tx = link.blocks[link.through[0]]
    filtered = [i for i, n in enumerate(link.through) if getattr(link.blocks[n], "rx_filter", None) is not None]
    receiver = [i for i, n in enumerate(link.through) if isinstance(link.blocks[n], (RxFilter, Ctle, Vga, Sampler))]
    if not filtered and not receiver:
        raise ValueError("a sheet's receiver noise enters at the receiver's input, and this link holds no receiver")
    at = filtered[-1] + 1 if filtered else receiver[0]                                         # another channel: the first receiver block
    at = next((i for i in range(at, len(link.through)) if not isinstance(link.blocks[link.through[i]], NoiseAdder)), len(link.through))
    if at >= len(link.through):
        raise ValueError("a sheet's receiver noise enters after its channel, and this link ends there")
    f = np.linspace(0.0, _F_MAX_BAUD / tx.timebase.ui_s, _F_POINTS)
    shape = eta0_density_shape(par, f)
    if filtered:                                                                               # H_r: the channel block's, or the sheet's
        shape = shape * np.abs(link.blocks[link.through[filtered[-1]]].rx_filter.response(f)) ** 2
    elif not any(isinstance(link.blocks[n], RxFilter) for n in link.through):
        shape = shape * np.abs(rx_filters(par, f)) ** 2
    snr = _snr_tx_db(par, _case(conf))
    reference = "signal" if truth(par.tx.snr_tx_on_signal or 0) else "peak"
    rms = 0.0 if snr is None else float(tx_noise_rms_v(tx.amplitude_v, snr, tx.n_levels, reference))
    eta0 = float(par.noise.eta_0_v2_per_ghz or 0.0) / 1e9                                      # V^2/GHz to V^2/Hz
    placed = annex_178a_noise(tx_rms_v=rms, eta0_psd_v2_per_hz=eta0 * shape, f_hz=f, tx_block=link.through[0], rx_node=Node(link.through[at], "input"))
    return placed[1:] if _own_tx_noise(link) else placed


def _own_tx_noise(link) -> bool:
    """Whether the transmitter was given a noise of its own, which it keeps."""
    tx = link.blocks[link.through[0]]
    return tx.snr_tx_db is not None or tx.noise_rms_v is not None


def _placed_beside(conf: ConfiguredLink, noise) -> ConfiguredLink:
    """The link with ``noise`` placed, each adder under a name no block holds (a link may hold noise at the same node)."""
    names = {}
    for d in noise:
        label = d.node.label()
        name = f"noise@{label}"
        names[label] = name if name not in conf.link.blocks else f"sheet_{name}"
    return configure(conf.link, conf.profile, noise=noise, noise_options={"names": names})


def _has_rx_ffe(link) -> bool:
    return any(isinstance(link.blocks[n], SymbolFFE) for n in link.through[1:])


def _saying(result, *texts: str):
    """The result with ``texts`` after its warnings."""
    prov = result.provenance
    return dataclasses.replace(result, provenance=dataclasses.replace(prov, warnings=(*prov.warnings, *(t for t in texts if t))))


def _left_out(conf: ConfiguredLink, par, *, counted: bool, rlm: bool) -> list:
    """What of the sheet a run does not hold, in words: its quantizer (N_qb), its sequence detector and its level mismatch."""
    blocks = [conf.link.blocks[n] for n in conf.link.through]
    out = []
    if not counted and float(par.rx.n_qb or 0) != 0 and not any(isinstance(b, AdcQuantizer) for b in blocks):
        out.append(f"the sheet's quantization noise, N_qb {float(par.rx.n_qb):g} bits, is not in this run, whose link holds no ADC")
    if not counted and truth(par.rx.mlse or 0) and not any(isinstance(b, MlseDetector) for b in blocks):
        out.append("the sheet's sequence detector is not in this run, whose decisions are the link's own")
    if rlm and float(par.signal.rlm or 1.0) != 1.0 and blocks[0].levels is None:
        out.append(f"the sheet's level mismatch, R_LM {float(par.signal.rlm):g}, is not in this run: the transmitter's levels are equally "
                   "spaced")
    return out


def _settled(conf: ConfiguredLink) -> tuple:
    """``(conf, par, options, why)``: the link to walk, the sheet's parameters, the walk's options that count the sheet's noise, and, for a
    link its sheet's run refuses, what the result says of its noise (module notes)."""
    from linkelf.engines.statistical.flow import _run_parameters

    try:
        sheet = None if conf.profile is None else sheet_parameters(conf.profile)
    except ConfigError:                                                     # a profile that is no whole sheet
        sheet = None
    if sheet is None:
        raise ValueError("a link configured with a whole config sheet is needed here: run this one with the engine's own run")
    adders = [b for b in conf.link.blocks.values() if isinstance(b, NoiseAdder)]
    if any(s.source_id in _IDS for b in adders for s in b.noise):
        raise ValueError("this link holds the sheet's noise already, as a run placed it: run it with run_system, or give the link from before")
    edited = _EDITED
    try:
        if not conf.reference_options or adders or _own_tx_noise(conf.link):       # no channel of the sheet's, or noise beside the sheet's
            raise NotImplementedError
        par, methods = _run_parameters(lower(conf, workers=1))
    except NotImplementedError:                                            # an edited link: a block added, missing or changed
        par = None
    except ValueError as e:                                                # a profile the sheet's own run cannot take
        par, edited = None, ("the sheet's own run does not take this link and profile (" + str(e).splitlines()[0] + "), so the sheet's transmitter "
                             "and receiver noise are placed where they enter the link, and not by the annex's definitions at the slicer")
    if par is None:
        options = {"placement": "physical"} if _has_rx_ffe(conf.link) else {}
        return _placed_beside(conf, _physical(conf, sheet)), sheet, options, edited
    par.run.snr_tx_db = _snr_tx_db(par, _case(conf))
    return conf, par, {"par": par, "placement": methods.noise_placement}, ""


def walk_sheet_link(conf: ConfiguredLink, **options):
    """The statistical engine's walk of a config sheet's link at the settings its blocks hold, with the sheet's own noise (module notes):
    what :func:`run_sheet_link` reads its figures from, with the pulse, the PDF and the noise terms.

    Parameters
    ----------
    conf : ConfiguredLink
    **options
        :func:`~linkelf.engines.statistical.walk.walk`'s others.

    Returns
    -------
    WalkResult

    Raises
    ------
    ValueError
        A link with no whole sheet, or one that holds the sheet's noise already.
    """
    from linkelf.engines.statistical.walk import walk

    link, par, counted, why = _settled(conf)
    walked = walk(link, **{**counted, **options})
    said = (why, *_left_out(conf, par, counted=False, rlm=True)) if why else ()
    return dataclasses.replace(walked, warnings=(*walked.warnings, *said)) if said else walked


def run_sheet_link(conf: ConfiguredLink, engine, *, stimulus=None, n_symbols: int | None = None, **options) -> Result:
    """Run a config sheet's link at the settings its blocks hold, with the sheet's own noise (module notes).

    Parameters
    ----------
    conf : ConfiguredLink
        A link configured with a profile that holds a whole sheet (:func:`~linkelf.profiles.catalog.catalog_profile`).
    engine : StatisticalEngine or TimeDomainEngine
    stimulus, n_symbols
        A time-domain run's, both required there and refused in the statistical engine.
    **options
        A time-domain run's others (``seed``, ``mode``, ...), or a walk's (``xt_phases``, ``span_ui``, ...).

    Returns
    -------
    Result
        The engine's own: the statistical engine's walk (``margin_db`` at the sheet's target error ratio, ``A_s``, ``A_ni``, the noise terms
        in ``budget``), or :func:`~linkelf.system.run.run_system`'s count.

    Raises
    ------
    ValueError
        A link with no whole sheet, one that holds the sheet's noise already, an edited one with no receiver, or a stimulus and a count given to, or kept from, the wrong engine.
    NotImplementedError
        What the engine refuses of the link itself.

    Examples
    --------
    >>> from linkelf.blocks import Link, PamTransmitter
    >>> from linkelf.core.types import TimeBase
    >>> from linkelf.engines.statistical.engine import StatisticalEngine
    >>> link = Link.chain(PamTransmitter("tx", TimeBase(ui_s=1e-11, samples_per_ui=32)))
    >>> run_sheet_link(configure(link), StatisticalEngine())
    Traceback (most recent call last):
    ValueError: a link configured with a whole config sheet is needed here: run this one with the engine's own run
    """
    td = engine.name == "time_domain"
    if any((x is not None) != td for x in (stimulus, n_symbols)):
        raise ValueError("a time-domain run takes stimulus and n_symbols, and a statistical one neither")
    link, par, counted, why = _settled(conf)
    if not td:
        return _saying(engine.run(link, **{**counted, **options}), why, *_left_out(conf, par, counted=not why, rlm=bool(why)))
    if not why:
        if counted["placement"] == "physical":
            noise = _physical(conf, par)
        else:
            from linkelf.engines.statistical.engine import StatisticalEngine

            terms = StatisticalEngine().run(link, **counted).budget
            noise = tuple(NoiseDeclaration(name, "voltage", RmsAtNode(float(terms[key])), Node.slicer(), "unity", block=block, note=note)
                          for name, key, block, note in (
                              ("tx_noise", "sigma_TX", conf.link.through[0], "Annex 93A: sigma_TX of Eq. (93A-30), at these settings"),
                              ("rx_eta0", "sigma_N", "rx", "Annex 93A: sigma_N of Eq. (93A-35), eta_0 through H_r H_ctf, at these settings")))
        link = _placed_beside(conf, noise)
    result = run_system(link, engine, stimulus=stimulus, n_symbols=n_symbols, **options)
    return _saying(result, why, *_left_out(conf, par, counted=False, rlm=True))

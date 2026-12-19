"""Symbol sources of a time-domain run: the stimulus of the through path and of each aggressor.

Patterns (a :class:`~linkelf.core.types.Stimulus`):

- ``"PRBS<n>"`` (n in 7, 9, 11, 13, 15, 23, 31): NRZ bits, or for PAM4 Gray-coded bit pairs;
  ``"PRBS<n>Q"`` is the PAM4 form. ``start_state`` (an int, LFSR bits) sets the start; aggressors get a random nonzero
  start from their own seed. Drawn from the register's last stage (:func:`~linkelf.core.signal.sources.symbols.lfsr_chunk`),
  unless the stimulus asks for IEEE 802.3's convention;
- ``"PRBS13Q"`` and ``"PRBS31Q"`` with ``convention="802.3"``: IEEE 802.3's PAM4 test patterns of 802.3-2022 120.5.11.2.1
  and 120.5.11.2.2 (:func:`~linkelf.core.signal.sources.symbols.prbs13q`, :func:`~linkelf.core.signal.sources.symbols.prbs31q`),
  from the clauses' worked-example seeds; ``start_state`` gives other stages S0 to S(m-1), bit i being S_i;
- ``"SSPRQ"``: the short stress pattern random quaternary of 802.3-2022 120.5.11.2.3
  (:func:`~linkelf.core.signal.sources.symbols.ssprq`), 65,535 symbols repeated, the pattern of TDECQ (121.8.5.3, 180.9.6);
  ``start_state`` is the symbol of its period to start at (default 0), and aggressors start at a random one;
- ``"SQUARE_WAVE"``: the square wave test pattern of 802.3-2022 120.5.11.2.4 (PAM4: eight threes, eight zeros) or 120.5.11.1.3
  (NRZ: eight ones, eight zeros) (:func:`~linkelf.core.signal.sources.symbols.square_wave`), 16 symbols repeated, a pattern of the
  transition time, the wavelength and RIN of the 2022 optical clauses; ``start_state`` as SSPRQ's;
- ``"SSPR"``: the NRZ short stress pattern random of OIF-CEI-04.0 Annex 2.D.2 (:func:`~linkelf.core.signal.sources.symbols.sspr`),
  32,762 bits repeated, two-level runs only; ``start_state`` as SSPRQ's (the annex's 32,768-bit option is ``"symbols"`` given
  ``sspr(long=True)``);
- ``"random"``: independent, uniform symbols, seeded (keyed blocks, so any read sizes give the same
  sequence), as the statistical engine assumes;
- ``"symbols"``: the given sequence, repeated; an aggressor sends it from a random symbol of its own.
"""

from __future__ import annotations

import re
from functools import lru_cache
from typing import NamedTuple

import numpy as np

from linkelf.core.noise.streams import iid_noise_new, noise_read
from linkelf.core.signal.sources.stimulus import PRBS_TAPS, prbs_symbols_new, prbs_symbols_read
from linkelf.core.signal.sources.symbols import (PRBS13_TAPS, PRBS13Q_SEED, PRBS31_TAPS, SQUARE_WAVE_RUN, gray_symbols,
                                                 lfsr_feedback_bits, prbs13q, square_wave, sspr, ssprq)
from linkelf.core.types import Stimulus

__all__ = ["SymbolSource", "symbol_source_new", "symbol_source_read", "pattern_period"]

#: the PAM4 patterns IEEE 802.3's convention draws: (feedback taps, inverted output, period in symbols)
_IEEE = {"PRBS13Q": (PRBS13_TAPS, False, 8191), "PRBS31Q": (PRBS31_TAPS, True, (1 << 31) - 1)}


class SymbolSource(NamedTuple):
    """Where a time-domain run's symbols come from, read a chunk at a time by :func:`symbol_source_read`.

    Attributes
    ----------
    kind : {"symbols", "random", "ieee", "prbs"}
        A stored period read round and round (a pattern such as SSPRQ or PRBS13Q, or given symbols), independent random
        symbols, an IEEE 802.3 PAM4 PRBS generator, or a PRBS generator.
    stream : object
        The kind's state: the stored symbols, the random stream, the generator's register with its taps and inversion, or the
        PRBS stream.
    position : int
        Where the next read starts: for a stored period, the index of its next symbol (modulo the period), from the start the
        stimulus or an aggressor's draw gave; for the others, the symbols read so far. Every read advances it.
    """

    kind: str
    stream: object
    position: int


@lru_cache(maxsize=1)
def _ssprq() -> np.ndarray:
    period = ssprq()
    period.setflags(write=False)
    return period


@lru_cache(maxsize=1)
def _sspr() -> np.ndarray:
    period = sspr()
    period.setflags(write=False)
    return period


def pattern_period(stimulus: Stimulus) -> int | None:
    """The number of symbols after which the stimulus repeats, or None when it does not (``"random"``).

    Examples
    --------
    >>> pattern_period(Stimulus("SSPRQ")), pattern_period(Stimulus("PRBS13Q", convention="802.3")), pattern_period(Stimulus("SQUARE_WAVE"))
    (65535, 8191, 16)
    >>> pattern_period(Stimulus("SSPR")), pattern_period(Stimulus("random")) is None
    (32762, True)
    """
    pat = stimulus.pattern.upper()
    if pat == "SSPRQ":
        return _ssprq().size
    if pat == "SSPR":
        return _sspr().size
    if pat == "SQUARE_WAVE":
        return 2 * SQUARE_WAVE_RUN
    if pat == "SYMBOLS":
        return int(np.size(stimulus.symbols))
    if pat == "RANDOM":
        return None
    if stimulus.convention == "802.3" and pat in _IEEE:
        return _IEEE[pat][2]
    m = re.fullmatch(r"PRBS(\d+)(Q?)", pat)
    if not m or int(m.group(1)) not in PRBS_TAPS:
        raise ValueError(f"unknown pattern {stimulus.pattern!r}")
    return (1 << int(m.group(1))) - 1


def _ieee_source(pat: str, stimulus: Stimulus, n_levels: int, rng: np.random.Generator, aggressor: bool) -> SymbolSource:
    """IEEE 802.3's PRBS13Q or PRBS31Q: the register's stages carried from read to read."""
    if n_levels != 4:
        raise ValueError(f"{stimulus.pattern} is a PAM4 pattern; the run has {n_levels} levels")
    taps, invert, _ = _IEEE[pat]
    order = int(np.max(taps))
    if aggressor:
        state = int(rng.integers(1, 1 << order))
    elif stimulus.start_state is None:
        state = None
    else:
        state = int(stimulus.start_state)
    if state is not None and not 0 < state < (1 << order):
        raise ValueError(f"start_state must be a nonzero {order}-bit value")
    if state is None:
        seed = PRBS13Q_SEED if pat == "PRBS13Q" else np.ones(order, dtype=int)
    else:
        seed = np.array([(state >> i) & 1 for i in range(order)])
    if pat == "PRBS13Q":                                        # a short period: generated once, then repeated
        return SymbolSource("symbols", prbs13q(8191, seed_bits=seed), 0)
    return SymbolSource("ieee", (np.asarray(seed, dtype=int), tuple(int(t) for t in taps), invert), 0)


def symbol_source_new(stimulus: Stimulus, n_levels: int, rng: np.random.Generator, *, aggressor=False):
    """The symbol source of one path; ``rng`` seeds it (random symbols, an aggressor's PRBS start)."""
    pat = stimulus.pattern.upper()
    if stimulus.convention is not None and pat not in (*_IEEE, "SSPRQ", "SQUARE_WAVE", "SSPR"):
        raise ValueError(f'convention "{stimulus.convention}" draws PRBS13Q, PRBS31Q and SSPRQ, and takes the square wave and SSPR, '
                         f'not {stimulus.pattern!r}')
    if pat == "SYMBOLS":
        sym = np.asarray(stimulus.symbols, dtype=np.int64).ravel()
        if sym.size == 0 or sym.min() < 0 or sym.max() >= n_levels:
            raise ValueError(f"given symbols must be in 0 .. {n_levels - 1}")
        # an aggressor sends the same sequence from a start of its own, as with every other pattern: from the
        # victim's start it sent the victim's own symbols, crosstalk as coherent ISI
        return SymbolSource("symbols", sym, int(rng.integers(0, sym.size)) if aggressor else 0)
    if pat == "SSPRQ":
        if n_levels != 4:
            raise ValueError(f"SSPRQ is a PAM4 pattern; the run has {n_levels} levels")
        period = _ssprq()
        if aggressor:
            start = int(rng.integers(0, period.size))
        else:
            start = 0 if stimulus.start_state is None else int(stimulus.start_state)
            if not 0 <= start < period.size:
                raise ValueError(f"start_state of SSPRQ is the symbol of its period to start at, 0 to {period.size - 1}")
        return SymbolSource("symbols", period, start)
    if pat == "SSPR":
        if n_levels != 2:
            raise ValueError(f"SSPR is an NRZ pattern; the run has {n_levels} levels")
        period = _sspr()
        if aggressor:
            start = int(rng.integers(0, period.size))
        else:
            start = 0 if stimulus.start_state is None else int(stimulus.start_state)
            if not 0 <= start < period.size:
                raise ValueError(f"start_state of SSPR is the bit of its period to start at, 0 to {period.size - 1}")
        return SymbolSource("symbols", period, start)
    if pat == "SQUARE_WAVE":
        if n_levels not in (2, 4):
            raise ValueError(f"the square wave is an NRZ or PAM4 pattern; the run has {n_levels} levels")
        period = square_wave(n_levels=n_levels)
        if aggressor:
            start = int(rng.integers(0, period.size))
        else:
            start = 0 if stimulus.start_state is None else int(stimulus.start_state)
            if not 0 <= start < period.size:
                raise ValueError(f"start_state of the square wave is the symbol of its period to start at, 0 to {period.size - 1}")
        return SymbolSource("symbols", period, start)
    if stimulus.convention == "802.3":
        return _ieee_source(pat, stimulus, n_levels, rng, aggressor)
    if pat == "RANDOM":
        return SymbolSource("random", iid_noise_new(np.arange(n_levels, dtype=float), np.ones(n_levels), rng), 0)
    m = re.fullmatch(r"PRBS(\d+)(Q?)", pat)
    if not m or int(m.group(1)) not in PRBS_TAPS:
        raise ValueError(f"unknown pattern {stimulus.pattern!r}: PRBS<n>[Q] (n in {sorted(PRBS_TAPS)}), SSPRQ, SSPR, SQUARE_WAVE, "
                         "'random' or 'symbols'")
    order, quaternary = int(m.group(1)), bool(m.group(2))
    if quaternary and n_levels != 4:
        raise ValueError(f"{stimulus.pattern} is a PAM4 pattern; the run has {n_levels} levels")
    if n_levels not in (2, 4):
        raise ValueError("PRBS patterns are NRZ or PAM4; use 'random' or 'symbols' for other modulations")
    if aggressor or stimulus.start_state is None:
        state = int(rng.integers(1, 1 << order)) if aggressor else (1 << order) - 1
    else:
        state = int(stimulus.start_state)
    if not 0 < state < (1 << order):
        raise ValueError(f"start_state must be a nonzero {order}-bit value")
    seed = [(state >> i) & 1 for i in range(order)]
    return SymbolSource("prbs", prbs_symbols_new(order, n_levels, seed), 0)


def symbol_source_read(src: SymbolSource, n: int):
    """The next ``n`` symbols (int64) and the advanced source."""
    if src.kind == "symbols":
        idx = (src.position + np.arange(n)) % src.stream.size
        return src._replace(position=src.position + n), src.stream[idx]
    if src.kind == "random":
        stream, x = noise_read(src.stream, n)
        return src._replace(stream=stream, position=src.position + n), x.astype(np.int64)
    if src.kind == "ieee":
        stages, taps, invert = src.stream
        got = lfsr_feedback_bits(stages, taps, 2 * int(n), invert=invert)
        return src._replace(stream=(got.state_bits, taps, invert), position=src.position + n), gray_symbols(got.bits).astype(np.int64)
    r = prbs_symbols_read(src.stream, n)
    return src._replace(stream=r.stream, position=src.position + n), r.symbols.astype(np.int64)

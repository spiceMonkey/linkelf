"""Touchstone files: N-port S-parameters, reference-impedance change, port order, mixed mode.

:func:`read_touchstone` reads a Touchstone 1.x ``.sNp`` file (RI, MA or DB; Hz to GHz) into
``s[f, i, j]`` (frequency first, ports 0-based) and can renormalize it to another reference
impedance; :func:`write_touchstone` is its inverse, an N-port network written in any of the formats and
units the reader reads. The other functions work on such arrays: :func:`reorder_ports`,
:func:`limit_frequency_range` (cut at a maximum frequency), :func:`mixed_mode` (single-ended to
differential and common mode, with optional per-port delays), :func:`detect_port_order` (find
which ports form the through paths of a 4-port), :func:`resolve_port_order` (a given order, as indices or
named pins, checked) and :func:`port_order_doubt` (a given order against the data).
"""

from __future__ import annotations

import re
from collections.abc import Mapping
from pathlib import Path
from typing import NamedTuple

import numpy as np

__all__ = ["Touchstone", "MixedMode", "LANE_PINS", "read_touchstone", "write_touchstone", "renormalize", "reorder_ports",
           "resolve_port_order", "port_order_given", "port_order_doubt", "limit_frequency_range", "mixed_mode",
           "detect_port_order"]

_UNITS = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9}

#: the pins of one lane, in the order everything downstream of a port order expects them
LANE_PINS = ("in+", "in-", "out+", "out-")


class Touchstone(NamedTuple):
    s: np.ndarray  #: S-parameters, shape (n_freq, n_ports, n_ports), complex
    f_hz: np.ndarray  #: frequencies in Hz, shape (n_freq,)
    z_ref_ohm: float  #: reference impedance of ``s``


class MixedMode(NamedTuple):
    """Mixed-mode S-parameters, each of shape (n_freq, n_pairs, n_pairs)."""

    sdd: np.ndarray  #: differential response to a differential stimulus
    sdc: np.ndarray  #: differential response to a common-mode stimulus
    scc: np.ndarray  #: common-mode response to a common-mode stimulus
    scd: np.ndarray  #: common-mode response to a differential stimulus


def _option_line(tokens: list[str]) -> tuple[float, str, float]:
    """Frequency multiplier, data format and reference impedance of a ``#`` line (defaults GHz MA 50)."""
    unit, fmt, z0 = 1e9, "ma", 50.0
    toks = [t.lower() for t in tokens]
    k = 0
    while k < len(toks):
        t = toks[k]
        if t in _UNITS:
            unit = _UNITS[t]
        elif t in ("ri", "ma", "db"):
            fmt = t
        elif t == "r":
            k += 1
            z0 = float(toks[k])
        elif t != "s":
            raise ValueError(f"unsupported Touchstone option {tokens[k]!r} (only S-parameters in RI, MA or DB)")
        k += 1
    return unit, fmt, z0


def read_touchstone(path: str | Path, z_ref_ohm: float | None = None) -> Touchstone:
    """Read a Touchstone 1.x S-parameter file.

    Parameters
    ----------
    path : str or Path
        A ``.sNp`` file; the number of ports comes from the extension.
    z_ref_ohm : float, optional
        Reference impedance of the result; the file's own when not given (see :func:`renormalize`).

    Returns
    -------
    Touchstone
        ``s`` (n_freq, n_ports, n_ports), ``f_hz`` and ``z_ref_ohm``.

    Raises
    ------
    ValueError
        Not a Touchstone 1.x S-parameter file, or ports with different reference impedances.

    Notes
    -----
    ``!`` starts a comment; data may wrap over any number of lines. A 2-port file lists
    S11 S21 S12 S22 per frequency (Touchstone 1.x), larger files row by row.

    See Also
    --------
    write_touchstone

    Examples
    --------
    >>> import tempfile, os
    >>> d = tempfile.mkdtemp()
    >>> p = Path(d) / "line.s2p"
    >>> _ = p.write_text("! a matched line\\n# GHz S MA R 50\\n1 0 0 0.5 -90 0.5 -90 0 0\\n")
    >>> t = read_touchstone(p)
    >>> t.f_hz.tolist(), round(float(t.s[0, 1, 0].imag), 12)
    ([1000000000.0], -0.5)
    """
    path = Path(path)
    m = re.fullmatch(r"\.s(\d+)p", path.suffix, flags=re.IGNORECASE)
    if not m:
        raise ValueError(f"{path.name}: not a .sNp Touchstone file name")
    n = int(m.group(1))
    option, data = None, []
    for line in path.read_text(encoding="latin-1").splitlines():
        line = line.split("!", 1)[0].strip()
        if not line:
            continue
        if option is None:
            if line.startswith("#"):
                option = _option_line(line[1:].split())
            continue
        if line.startswith("["):
            raise ValueError(f"{path.name}: Touchstone 2.0 keywords are not supported ({line.split()[0]})")
        data.append(line)
    if option is None:
        raise ValueError(f"{path.name}: no option line ('#')")
    unit, fmt, z0 = option
    values = np.array(" ".join(data).split(), dtype=float)
    width = 2 * n * n + 1
    if values.size % width:
        raise ValueError(f"{path.name}: {values.size} numbers do not form rows of {width}")
    rows = values.reshape(-1, width)
    f_hz = rows[:, 0] * unit
    a, b = rows[:, 1::2], rows[:, 2::2]
    if fmt == "ri":
        s = a + b * 1j
    else:
        mag = a if fmt == "ma" else 10.0 ** (a / 20)
        rad = b * np.pi / 180
        s = mag * np.cos(rad) + mag * np.sin(rad) * 1j
    s = s.reshape(-1, n, n)
    if n == 2:
        s = s.transpose(0, 2, 1)
    s = np.ascontiguousarray(s)
    if z_ref_ohm is not None and z_ref_ohm != z0:
        return Touchstone(renormalize(s, z0, z_ref_ohm), f_hz, float(z_ref_ohm))
    return Touchstone(s, f_hz, float(z0))


_UNIT_NAMES = {"hz": "Hz", "khz": "kHz", "mhz": "MHz", "ghz": "GHz"}


def _short(x: float) -> str:
    """``x`` in ``g`` form where that reads back as ``x``, else its shortest exact form."""
    text = f"{x:g}"
    return text if float(text) == x else repr(float(x))


def write_touchstone(path: str | Path, s, f_hz, z_ref_ohm: float = 50.0, *, fmt: str = "ri", unit: str = "hz",
                     comments=(), digits: int = 17, one_line: bool = False) -> Path:
    """Write an N-port network as a Touchstone 1.x S-parameter file, the inverse of :func:`read_touchstone`.

    Parameters
    ----------
    path : str or Path
        A ``.sNp`` file name whose N is the number of ports, as the reader takes it.
    s : array_like
        S-parameters, shape (n_freq, n_ports, n_ports), ``s[f, i, j]`` the response at port i to a wave into port j,
        ports 0-based (as :func:`read_touchstone` gives them).
    f_hz : array_like
        Frequencies in Hz, shape (n_freq,), increasing.
    z_ref_ohm : float, default 50
        The reference impedance of ``s``, equal on all ports; the file's option line names it.
    fmt : {"ri", "ma", "db"}, default "ri"
        Each S-parameter as its real and imaginary parts, as a magnitude and an angle in degrees, or as a magnitude in dB
        (20 log10) and an angle in degrees.
    unit : {"hz", "khz", "mhz", "ghz"}, default "hz"
        The frequencies' unit in the file.
    comments : str or sequence of str, optional
        Lines written before the option line, each after ``!``.
    digits : int, default 17
        Significant digits of every number. 17 makes a double read back as itself.
    one_line : bool, default False
        Every number of a frequency on one line. By default the layout of Touchstone 1.x: one line per frequency for one
        and two ports, and for more each row of the matrix on lines of its own, at most four pairs a line. The reader
        reads both.

    Returns
    -------
    Path
        ``path``.

    Raises
    ------
    ValueError
        ``s`` is not square per frequency, ``f_hz`` has another length or does not increase, the file name's N is not
        the number of ports, the reference impedance is not positive, or the format or unit is not one the reader reads.

    Notes
    -----
    A two-port file lists S11 S21 S12 S22 per frequency, as Touchstone 1.x has it; larger files row by row, S11 S12 ...
    S1N, then S21 and on. In RI at 17 digits a network reads back bit for bit; in MA and DB the conversion to polar form
    and back costs a few units in the last place, and fewer digits round to them. A zero magnitude in DB is written
    ``-inf``, which :func:`read_touchstone` reads back as zero (other tools may not).

    See Also
    --------
    read_touchstone

    Examples
    --------
    >>> import tempfile
    >>> s = np.zeros((2, 2, 2), complex)
    >>> s[:, 1, 0] = s[:, 0, 1] = 0.5 - 0.5j                     # a matched line, S21 = S12
    >>> p = write_touchstone(Path(tempfile.mkdtemp()) / "line.s2p", s, [1e9, 2e9], comments="a matched line")
    >>> print(p.read_text())
    ! a matched line
    # Hz S RI R 50
    1000000000 0 0 0.5 -0.5 0.5 -0.5 0 0
    2000000000 0 0 0.5 -0.5 0.5 -0.5 0 0
    <BLANKLINE>
    >>> t = read_touchstone(p)
    >>> bool(np.array_equal(t.s, s)), t.f_hz.tolist(), t.z_ref_ohm
    (True, [1000000000.0, 2000000000.0], 50.0)
    """
    path = Path(path)
    s = np.asarray(s, dtype=complex)
    f_hz = np.asarray(f_hz, dtype=float)
    if s.ndim != 3 or s.shape[1] != s.shape[2]:
        raise ValueError(f"S-parameters of shape (n_freq, n_ports, n_ports), not {s.shape}")
    n = s.shape[1]
    if f_hz.ndim != 1 or f_hz.size != s.shape[0]:
        raise ValueError(f"{f_hz.size} frequencies for {s.shape[0]} matrices")
    if f_hz.size > 1 and not np.all(np.diff(f_hz) > 0):
        raise ValueError("the frequencies do not increase")
    m = re.fullmatch(r"\.s(\d+)p", path.suffix, flags=re.IGNORECASE)
    if not m or int(m.group(1)) != n:
        raise ValueError(f"{path.name}: a {n}-port network is written to a .s{n}p file, which the reader takes it from")
    if not float(z_ref_ohm) > 0:
        raise ValueError(f"the reference impedance is {z_ref_ohm} ohm; it is positive")
    fmt, unit = str(fmt).lower(), str(unit).lower()
    if fmt not in ("ri", "ma", "db"):
        raise ValueError(f"format {fmt!r}: the reader reads 'ri', 'ma' and 'db'")
    if unit not in _UNITS:
        raise ValueError(f"unit {unit!r}: the reader reads {sorted(_UNITS)}")
    cells = s.transpose(0, 2, 1) if n == 2 else s                    # S11 S21 S12 S22 for a two-port
    cells = cells.reshape(s.shape[0], n * n)
    if fmt == "ri":
        a, b = cells.real, cells.imag
    else:
        mag = np.abs(cells)
        with np.errstate(divide="ignore"):
            a = mag if fmt == "ma" else 20 * np.log10(mag)
        b = np.degrees(np.angle(cells))
    number = f".{int(digits)}g"
    lines = []
    for text in ([comments] if isinstance(comments, str) else comments):
        lines.extend(f"! {line}" for line in str(text).splitlines() or [""])
    lines.append(f"# {_UNIT_NAMES[unit]} S {fmt.upper()} R {_short(float(z_ref_ohm))}")
    pairs_per_line = n * n if one_line or n <= 2 else 4
    for k, fk in enumerate(f_hz / _UNITS[unit]):
        pairs = [f"{x:{number}} {y:{number}}" for x, y in zip(a[k], b[k])]
        rows = [pairs] if one_line or n <= 2 else [pairs[i: i + n] for i in range(0, n * n, n)]
        chunks = [row[j: j + pairs_per_line] for row in rows for j in range(0, len(row), pairs_per_line)]
        lines.append(f"{fk:{number}} " + " ".join(chunks[0]))
        lines.extend(" ".join(chunk) for chunk in chunks[1:])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")          # the same bytes on every platform
    return path


def renormalize(s, z_from_ohm: float, z_to_ohm: float) -> np.ndarray:
    """S-parameters for another (real, equal on all ports) reference impedance.

    Parameters
    ----------
    s : array_like
        Shape (..., n, n).
    z_from_ohm, z_to_ohm : float
        Present and new reference impedance.

    Returns
    -------
    numpy.ndarray
        ``(I - rho S)^-1 (S - rho I)`` with ``rho = (z_to - z_from) / (z_to + z_from)``.

    Examples
    --------
    >>> s = renormalize(np.zeros((1, 1, 1)), 50.0, 100.0)  # a 50-ohm match seen from 100 ohm
    >>> round(float(s[0, 0, 0].real), 12)
    -0.333333333333
    """
    s = np.asarray(s, dtype=complex)
    rho = (z_to_ohm - z_from_ohm) / (z_to_ohm + z_from_ohm)
    eye = np.eye(s.shape[-1])
    return np.linalg.solve(eye - rho * s, s - rho * eye)


def reorder_ports(s, order) -> np.ndarray:
    """``s`` with its ports in a new order: new port k is old port ``order[k]`` (0-based).

    An order shorter than the file picks those ports. What is picked is the sub-matrix, which is the network
    with every other port terminated in the reference.
    """
    order = np.asarray(order, dtype=int)
    return np.asarray(s)[..., order, :][..., :, order]


def port_order_given(port_order) -> bool:
    """Whether ``port_order`` says anything: None or an empty sequence leave it to detection."""
    return isinstance(port_order, Mapping) or (port_order is not None and np.size(port_order) > 0)


def resolve_port_order(port_order, n_ports: int, pins=LANE_PINS, *, where: str = "") -> np.ndarray:
    """A port order as 0-based indices in the order of ``pins``, or a clear error.

    Parameters
    ----------
    port_order : sequence of int, or mapping from pin name to int
        The file's ports, 0-based: a sequence in the order of ``pins``, or named, for example
        ``{"in+": 0, "in-": 1, "out+": 2, "out-": 3}``.
    n_ports : int
        The ports of the file. It may be more than ``pins``: the order then picks a lane out of a larger file.
    pins : sequence of str, default LANE_PINS
        The pins the order must name.
    where : str, optional
        What to name in an error, usually the file.

    Returns
    -------
    numpy.ndarray
        0-based port indices for :func:`reorder_ports`.

    Raises
    ------
    ValueError
        Other pins than ``pins``, another number of ports, a port that is not a whole number, is used twice, or
        is not in the file.

    Examples
    --------
    >>> resolve_port_order({"in-": 5, "in+": 4, "out-": 7, "out+": 6}, 8).tolist()
    [4, 5, 6, 7]
    >>> resolve_port_order((0, 2, 1, 3), 4).tolist()
    [0, 2, 1, 3]
    >>> resolve_port_order((1, 2, 3, 4), 4)
    Traceback (most recent call last):
    ValueError: port order [1, 2, 3, 4]: port 4 is not among the 4 ports 0 to 3: ports count from 0
    """
    prefix = f"{where}: " if where else ""
    if isinstance(port_order, Mapping):
        if set(port_order) != set(pins):
            raise ValueError(f"{prefix}port order names the pins {sorted(map(str, port_order))}, not {list(pins)}")
        values = [port_order[p] for p in pins]
    else:
        values = np.ravel(port_order).tolist()
        if len(values) != len(pins):
            raise ValueError(f"{prefix}port order {values} has {len(values)} ports, not the {len(pins)} of {list(pins)}")
    try:
        whole = all(float(v) == int(v) for v in values)
    except (TypeError, ValueError):
        whole = False
    if not whole:
        raise ValueError(f"{prefix}port order {values}: ports are whole numbers, counted from 0")
    order = [int(v) for v in values]
    for v in order:
        if not 0 <= v < n_ports:
            raise ValueError(f"{prefix}port order {order}: port {v} is not among the {n_ports} ports 0 to "
                             f"{n_ports - 1}: ports count from 0")
    if len(set(order)) != len(order):
        raise ValueError(f"{prefix}port order {order} uses a port twice")
    return np.array(order)


def limit_frequency_range(s, f_hz, f_max_hz: float) -> tuple[np.ndarray, np.ndarray, bool]:
    """Cut a frequency response after the first point at or above ``f_max_hz``.

    Parameters
    ----------
    s : array_like
        Shape (n_freq, ...).
    f_hz : array_like
        Increasing frequencies, shape (n_freq,).
    f_max_hz : float

    Returns
    -------
    s, f_hz : numpy.ndarray
        Up to and including the first frequency >= ``f_max_hz``; everything when none is.
    limited : bool
        Whether a frequency reached ``f_max_hz``.

    Examples
    --------
    >>> _, f, limited = limit_frequency_range(np.zeros(4), [0.0, 1e9, 2e9, 3e9], 1.5e9)
    >>> f.tolist(), limited
    ([0.0, 1000000000.0, 2000000000.0], True)
    """
    s, f_hz = np.asarray(s), np.asarray(f_hz)
    hit = np.flatnonzero(f_hz >= f_max_hz)
    if hit.size == 0:
        return s, f_hz, False
    return s[: hit[0] + 1], f_hz[: hit[0] + 1], True


def mixed_mode(s, f_hz=None, port_delay_s=None) -> MixedMode:
    """Mixed-mode S-parameters of single-ended ports taken in pairs (0, 1), (2, 3), ...

    Parameters
    ----------
    s : array_like
        Single-ended S-parameters, shape (n_freq, n, n) with n even; in each pair the first port is
        the positive leg.
    f_hz : array_like, optional
        Frequencies, needed only with ``port_delay_s``.
    port_delay_s : array_like, optional
        Extra delay of each single-ended port in s (skew); ``S_ij`` is multiplied by
        ``exp(-2j pi f (delay_i + delay_j))``.

    Returns
    -------
    MixedMode
        Each part has shape (n_freq, n/2, n/2); for a 4-port with pairs (in, out) ``sdd[:, 1, 0]``
        is the differential through response.

    Notes
    -----
    Computed as ``T S T / 2`` with ``T`` the sum/difference matrix of each pair, which is exact
    in the additions, so a symmetric pair gives exactly zero mode conversion.

    Examples
    --------
    >>> s = np.array([[[0.0, 0.5], [0.5, 0.0]]])  # a 2-port seen as one pair
    >>> mm = mixed_mode(s)
    >>> [complex(x[0, 0, 0]) for x in (mm.sdd, mm.scc, mm.sdc)]
    [(-0.5+0j), (0.5+0j), 0j]
    """
    s = np.asarray(s, dtype=complex)
    n = s.shape[-1]
    if n % 2:
        raise ValueError("mixed_mode needs an even number of ports")
    if port_delay_s is not None:
        tau = np.asarray(port_delay_s, dtype=float)
        f = np.asarray(f_hz, dtype=float)[:, None, None]
        s = s * np.exp(-2j * np.pi * f * (tau[:, None] + tau[None, :]))
    t = np.kron(np.eye(n // 2), np.array([[1.0, 1.0], [1.0, -1.0]]))
    d = t @ s @ t / 2  # rows/columns: common 0, differential 0, common 1, ...
    c, df = slice(0, n, 2), slice(1, n, 2)
    return MixedMode(d[:, df, df], d[:, df, c], d[:, c, c], d[:, c, df])


def detect_port_order(s, f_hz, flip_victim: bool = False) -> np.ndarray:
    """Port order that makes a 4-port read (in+, in-, out+, out-), from its through paths.

    Parameters
    ----------
    s : array_like
        Single-ended S-parameters, shape (n_freq, 4, 4).
    f_hz : array_like
        Frequencies, shape (n_freq,).
    flip_victim : bool, default False
        Swap the input and output sides.

    Returns
    -------
    numpy.ndarray
        0-based port indices for :func:`reorder_ports`.

    Raises
    ------
    ValueError
        Not a 4-port, a through path below 0.1 at the first frequency, or ambiguous connections.

    Notes
    -----
    At the first frequency the strongest transmission from each port gives the through pairs;
    port 0 and its partner become in+ and out+. Which of the two remaining ports is on port 0's
    side follows from phase delay: the far side has the larger mean delay over the middle half of
    the band, and is used only when it is more than twice the other; otherwise the lower port
    number is taken as in-.

    Examples
    --------
    >>> f = np.linspace(1e8, 1e10, 50)
    >>> thru = 0.9 * np.exp(-2j * np.pi * f * 1e-10)  # ports 0->1 and 2->3
    >>> s = np.zeros((50, 4, 4), complex)
    >>> s[:, 1, 0] = s[:, 0, 1] = s[:, 3, 2] = s[:, 2, 3] = thru
    >>> detect_port_order(s, f).tolist()
    [0, 2, 1, 3]
    """
    s = np.asarray(s)
    if s.ndim != 3 or s.shape[1:] != (4, 4):
        raise ValueError("detect_port_order works on 4-port S-parameters only")
    raw = np.abs(s[0])
    low = raw - np.diag(np.diag(raw))
    upper = np.maximum(np.triu(low), np.tril(low).T)
    low = upper + np.triu(upper).T
    connected = np.argmax(low, axis=0)
    if np.any(low[connected, np.arange(4)] < 0.1):
        raise ValueError("Unable to determine port connections: Low Energy")
    if np.any(connected[connected] != np.arange(4)):
        raise ValueError("Unable to determine port connections: Ambiguous connections")
    rest = sorted({1, 2, 3} - {int(connected[0])})
    order = np.array([0, rest[0], int(connected[0]), rest[1]])
    if connected[order[1]] != order[3]:
        raise ValueError("Unable to determine port connections: Ambiguous connections")

    def path_from_port0(p):
        return s[:, p, 0] if raw[p, 0] > raw[0, p] else s[:, 0, p]

    f = np.asarray(f_hz, dtype=float).ravel()
    v1, v2 = path_from_port0(order[1]), path_from_port0(order[3])
    if f[0] == 0:
        v1, v2, f = v1[1:], v2[1:], f[1:]
    lo, hi = int(np.floor(f.size / 4 + 0.5)), int(np.floor(f.size * 3 / 4 + 0.5))
    if 1 <= lo <= hi <= f.size:
        with np.errstate(all="ignore"):
            d1, d2 = (np.mean((-np.unwrap(np.angle(v)) / (2 * np.pi * f))[lo - 1: hi]) for v in (v1, v2))
        if max(d1, d2) > 2 * min(d1, d2) and d1 > d2:  # port order[1] is on the far side
            order[[1, 3]] = order[[3, 1]]
    return order[[2, 3, 0, 1]] if flip_victim else order


def port_order_doubt(s, f_hz) -> np.ndarray | None:
    """What :func:`detect_port_order` thinks of 4-port data already put in the order (in+, in-, out+, out-).

    Parameters
    ----------
    s : array_like
        Shape (n_freq, 4, 4), in the order to check.
    f_hz : array_like
        Frequencies, shape (n_freq,).

    Returns
    -------
    numpy.ndarray or None
        None when detection finds the same through paths, or cannot say (a crosstalk file has no through path to
        find). Otherwise the order detection would use, as indices into ``s``.

    Notes
    -----
    This checks which pins connect and which share a side. It cannot see a swap of in+ with in- and of out+ with
    out- together, which is the same pair, nor which side is the input. On the 85 channel files of the test set
    it says nothing about any of the 42 through channels in either of those variants, and
    detection cannot judge the 43 crosstalk channels.

    Examples
    --------
    >>> f = np.linspace(1e8, 1e10, 50)
    >>> s = np.zeros((50, 4, 4), complex)
    >>> s[:, 2, 0] = s[:, 0, 2] = s[:, 3, 1] = s[:, 1, 3] = 0.9 * np.exp(-2j * np.pi * f * 1e-10)
    >>> port_order_doubt(s, f) is None
    True
    >>> port_order_doubt(reorder_ports(s, [0, 2, 1, 3]), f).tolist()
    [0, 2, 1, 3]
    """
    try:
        found = detect_port_order(s, f_hz)
    except ValueError:
        return None
    return None if found.tolist() == [0, 1, 2, 3] else found

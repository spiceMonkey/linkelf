"""COM channel inputs: the channel file list, S-parameter channels and pulse-response files.

A COM run takes a victim THRU channel followed by FEXT and NEXT aggressors, either as Touchstone files
(frequency domain) or as pulse-response CSV files (the ``TD`` keyword of the COM command line):

- :func:`channel_file_set` names and classifies the files (THRU, FEXT, NEXT, NOISE).
- :func:`read_channel_sparameters` reads one Touchstone channel, limited to a maximum frequency,
  as mixed-mode S-parameters.
- :func:`check_frequency_axes` checks a channel set's frequency axes: steps within 1 Hz of uniform,
  no step above the recommended one, and crosstalk axes equal to the THRU's.
- :func:`read_pulse_response_file` reads one pulse-response CSV, with leading zeros added and the
  step and impulse responses derived from it.

The package and board models a channel gets are channel models, not file reading, and are not part of
this module (:mod:`linkelf.core.signal.analog.channel`).
"""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.io.pulse_csv import read_pulse_csv
from linkelf.warn import LinkElfWarning
from linkelf.io.touchstone import (MixedMode, detect_port_order, limit_frequency_range, mixed_mode, port_order_given,
                                   read_touchstone, reorder_ports, resolve_port_order)

__all__ = ["channel_file_set", "ChannelSparameters", "read_channel_sparameters", "check_frequency_axes",
           "PulseResponseFile", "step_from_pulse", "read_pulse_response_file"]


def channel_file_set(files, n_fext: int, n_next: int, runtag: str = "", noise: bool = False) -> list[dict]:
    """The channel files of a COM run, in order, with their roles.

    Parameters
    ----------
    files : sequence of str
        THRU file, then ``n_fext`` FEXT files, ``n_next`` NEXT files and, with ``noise``, one noise
        channel. A name without a directory is taken from the previous file's directory.
    n_fext, n_next : int
        Numbers of FEXT and NEXT files.
    runtag : str, default ""
        Prefix of each channel's display name.
    noise : bool, default False
        A noise channel follows the NEXT files (the ``PSDRXCAL`` control of the ``OP`` record).

    Returns
    -------
    list of dict
        One per channel: ``filename`` (with directory), ``ext`` (with the dot), ``base`` (display
        name ``"<runtag> <directory name>--<file stem>"``) and ``type`` (``"THRU"``, ``"FEXT"``,
        ``"NEXT"`` or ``"NOISE"``).

    Raises
    ------
    ValueError
        Fewer files than the counts need.

    Examples
    --------
    >>> chans = channel_file_set(["dir/kr_THRU.s4p", "kr_FEXT1.s4p"], 1, 0, runtag="KR_")
    >>> [(c["filename"], c["type"], c["base"]) for c in chans]
    [('dir/kr_THRU.s4p', 'THRU', 'KR_ dir--kr_THRU'), ('dir/kr_FEXT1.s4p', 'FEXT', 'KR_ dir--kr_FEXT1')]
    """
    files = [str(f) for f in files]
    roles = ["THRU"] + ["FEXT"] * int(n_fext) + ["NEXT"] * int(n_next) + (["NOISE"] if noise else [])
    if len(files) < len(roles):
        raise ValueError(f"{len(roles)} channel files needed (THRU, {n_fext} FEXT, {n_next} NEXT"
                         f"{', noise' if noise else ''}), {len(files)} given")
    out, directory = [], ""
    for k, role in enumerate(roles):
        name = files[k].replace("\\", "/")
        cut = name.rfind("/")
        directory = name[:cut] if cut >= 0 else directory
        leaf = name[cut + 1:]
        dot = leaf.rfind(".")
        stem, ext = (leaf[:dot], leaf[dot:]) if dot >= 0 else (leaf, "")
        out.append({"filename": f"{directory}/{leaf}" if directory else leaf, "ext": ext,
                    "base": f"{runtag} {directory.rsplit('/', 1)[-1]}--{stem}", "type": role})
    return out


class ChannelSparameters(NamedTuple):
    f_hz: np.ndarray  #: frequencies in Hz (after the limit)
    s: np.ndarray  #: single-ended S-parameters in the chosen port order, (n_freq, n, n)
    mixed: MixedMode  #: mixed-mode S-parameters, each (n_freq, n/2, n/2)
    port_order: np.ndarray  #: 0-based port order used
    limited: bool  #: whether the data reached ``f_max_hz`` and was cut there


def read_channel_sparameters(path: str | Path, z_ref_ohm: float, f_max_hz: float, port_order=None,
                             port_delay_s=None) -> ChannelSparameters:
    """One channel from a Touchstone file, cut at a maximum frequency, as mixed-mode S-parameters.

    Parameters
    ----------
    path : str or Path
        ``.s2p`` (one pair: return loss only), ``.s4p`` (two pairs: in and out), or a larger ``.sNp`` file with a
        ``port_order`` that picks one lane out of it, with the other ports terminated in ``z_ref_ohm``.
    z_ref_ohm : float
        Reference impedance (single-ended) to renormalize to.
    f_max_hz : float
        Keep frequencies up to the first one at or above this (see
        :func:`~linkelf.io.touchstone.limit_frequency_range`).
    port_order : sequence of int or dict, optional
        0-based order making the ports (in+, in-, out+, out-), or the same as a mapping from those pin names to
        ports (:func:`~linkelf.io.touchstone.resolve_port_order`). When not given it is detected on a 4-port with
        :func:`~linkelf.io.touchstone.detect_port_order`, and a larger file is refused. A 2-port is used as is.
    port_delay_s : sequence of float, optional
        Per-port skew in s, in the new port order (see :func:`~linkelf.io.touchstone.mixed_mode`).

    Returns
    -------
    ChannelSparameters
        ``port_order`` holds the order used, whichever way it came.

    Raises
    ------
    ValueError
        An inconsistent order, or a file of other than 2 or 4 ports with no order to pick a lane by.
    """
    t = read_touchstone(path, z_ref_ohm)
    n = t.s.shape[-1]
    name = Path(path).name
    if n == 2:
        order = np.array([0, 1])
    elif n >= 4 and port_order_given(port_order):
        order = resolve_port_order(port_order, n, where=name)
    elif n == 4:
        order = detect_port_order(t.s, t.f_hz)
    elif n > 4:
        raise ValueError(f"{name}: a {n}-port file needs a port_order saying which four ports are the lane")
    else:
        raise ValueError(f"{name}: channels are 2-port or 4-port files, not {n}-port")
    s, f, limited = limit_frequency_range(reorder_ports(t.s, order), t.f_hz, f_max_hz)
    delay = None if port_delay_s is None or not np.any(port_delay_s) else port_delay_s
    return ChannelSparameters(f, s, mixed_mode(s, f, delay), order, limited)


def check_frequency_axes(f_hz_list, max_step_hz: float, names=None) -> None:
    """Check the frequency axes of a channel set (THRU first).

    Steps may differ by up to 1 Hz (numerical artefacts). A non-uniform axis or a step larger than
    ``max_step_hz`` (by more than 1 Hz) gives a warning; a crosstalk channel whose axis differs
    from the THRU's (in length, or by more than 1 Hz anywhere) is an error.

    Parameters
    ----------
    f_hz_list : sequence of array_like
        One frequency axis per channel, THRU first.
    max_step_hz : float
        Recommended largest step.
    names : sequence of str, optional
        Channel names for the messages.

    Raises
    ------
    ValueError
        A crosstalk axis differs from the THRU's.
    """
    names = list(names) if names is not None else [f"channel {k}" for k in range(len(f_hz_list))]
    thru = np.asarray(f_hz_list[0], dtype=float)
    for k, f in enumerate(f_hz_list):
        f = np.asarray(f, dtype=float)
        step = np.diff(f)
        if step.size and step.max() - step.min() > 1:
            warnings.warn(f"In {names[k]}: non-uniform frequency steps: min={step.min() / 1e9:.3g} GHz, "
                          f"max={step.max() / 1e9:.3g} GHz", LinkElfWarning, stacklevel=2)
        if step.size and step.max() - max_step_hz > 1:
            warnings.warn(f"In {names[k]}: frequency step, {step.max() / 1e9:.2g} GHz, is larger than the "
                          f"recommended {max_step_hz / 1e9:.2g} GHz", LinkElfWarning, stacklevel=2)
        if k > 0:
            if f.size != thru.size:
                raise ValueError(f'Crosstalk file "{names[k]}" has different number of frequency points')
            if np.max(np.abs(f - thru), initial=0.0) > 1:
                raise ValueError(f'Crosstalk file "{names[k]}" has a different frequency axis')


class PulseResponseFile(NamedTuple):
    t_s: np.ndarray  #: time axis in s, starting at 0
    pulse: np.ndarray  #: pulse response with the leading zeros
    impulse: np.ndarray  #: first difference of the step response (first sample repeated)


def step_from_pulse(pulse, samples_per_ui: int) -> np.ndarray:
    """Step response from a pulse response: the sum of the pulse shifted by whole UIs.

    ``step[n] = sum_k pulse[n - k M]`` over ``0 <= k < len(pulse) // M`` with ``n - k M >= 0``.

    Parameters
    ----------
    pulse : array_like
        Pulse response, M samples per UI.
    samples_per_ui : int
        M.

    Returns
    -------
    numpy.ndarray
        Same length as ``pulse``.

    Examples
    --------
    >>> step_from_pulse([0.0, 1.0, 0.5, 0.25, 0.0, 0.0], 2).tolist()
    [0.0, 1.0, 0.5, 1.25, 0.5, 1.25]
    """
    p = np.asarray(pulse, dtype=float)
    m, n = int(samples_per_ui), p.size
    n_ui = n // m
    padded = np.zeros(-(-n // m) * m)
    padded[:n] = p
    step = np.cumsum(padded.reshape(-1, m), axis=0).reshape(-1)[:n]
    tail = np.arange(n_ui * m, n)  # beyond the last whole UI the sum has only n // M terms
    step[tail] -= p[tail - n_ui * m]
    return step


def read_pulse_response_file(path: str | Path, samples_per_ui: int, leading_ui: int = 3) -> PulseResponseFile:
    """A pulse response from a two-column CSV file (``t, v``), the time-domain input of a COM run.

    Parameters
    ----------
    path : str or Path
        CSV with time in s and voltage, sampled at ``samples_per_ui`` per UI.
    samples_per_ui : int
        Samples per UI of the file.
    leading_ui : int, default 3
        UIs of zeros put in front, so that precursors have room.

    Returns
    -------
    PulseResponseFile
        Time axis (the file's times shifted by the added samples), the padded pulse and its impulse
        response (difference of :func:`step_from_pulse`).
    """
    t, v = read_pulse_csv(path)
    lead = leading_ui * int(samples_per_ui)
    pulse = np.concatenate([np.zeros(lead), v])
    dt = t[1] - t[0]
    t_s = np.concatenate([np.arange(lead) * dt, t + lead * dt])
    step = step_from_pulse(pulse, samples_per_ui)
    impulse = np.empty_like(step)
    impulse[1:] = np.diff(step)
    impulse[0] = impulse[1]
    return PulseResponseFile(t_s, pulse, impulse)

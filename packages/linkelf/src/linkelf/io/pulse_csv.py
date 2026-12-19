"""COM time-domain input files: pulse responses as two-column CSV ``t, v`` (no header).

A COM run with the ``'TD'`` keyword takes one file per channel: numeric rows ``[t, v]``,
lowercase ``.csv`` extension, sampled at the record's ``sample_dt``.
Values are written with 17 significant digits, so a round trip is exact.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

__all__ = ["write_pulse_csv", "read_pulse_csv"]


def write_pulse_csv(path: str | Path, t, v) -> Path:
    path = Path(path)
    if path.suffix != ".csv":
        raise ValueError("COM reads time-domain files only with a lowercase .csv extension")
    t, v = np.ravel(np.asarray(t, float)), np.ravel(np.asarray(v, float))
    if t.shape != v.shape:
        raise ValueError(f"t and v differ in length: {t.size} vs {v.size}")
    with open(path, "w", encoding="ascii", newline="\n") as fh:             # savetxt on a path opens it in text mode: CRLF on Windows
        np.savetxt(fh, np.column_stack([t, v]), fmt="%.17g", delimiter=",")
    return path


def read_pulse_csv(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    a = np.loadtxt(path, delimiter=",", ndmin=2)
    return a[:, 0], a[:, 1]

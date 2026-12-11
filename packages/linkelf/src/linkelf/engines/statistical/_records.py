"""Small helpers of records and arrays shared by the statistical engine's modules (private).

The channel data and a search's working values are flat records of named values, each a
:class:`~linkelf.engines.statistical.records.Rec` (a ``dict`` whose entries can also be read and written as attributes); these
helpers read and copy them.
"""

from __future__ import annotations

import numpy as np

from linkelf._reference import ComQuirks
from linkelf.core.methods import TextSwitches
from linkelf.core.parameters import fvec, truth, vec

__all__ = ["vec", "fvec", "truth", "empty", "is_empty", "entry", "rec_copy", "quirks", "annex178a"]


def rec_copy(x):
    """A shallow copy of a record, or of every record in a list."""
    from linkelf.engines.statistical.records import Rec   # not at the top: a name Rec here would be an alias

    if isinstance(x, list):
        return [Rec(c) for c in x]
    return Rec(x)


def empty() -> np.ndarray:
    """An empty array, shape (0, 0): the value of an unset record field."""
    return np.zeros((0, 0))


def is_empty(x) -> bool:
    return x is None or (not isinstance(x, (dict, str)) and np.size(x) == 0)


def entry(table, index_1based) -> float:
    """``table(index)`` with a 1-based index, as the records count."""
    return vec(table)[int(index_1based) - 1]


_NO_QUIRKS = ComQuirks()


def quirks(par) -> ComQuirks:
    """The run's verification switches (every switch off when unset)."""
    q = None if par is None else par.run._quirks
    return _NO_QUIRKS if q is None else q


_UNSET = TextSwitches.none()


def annex178a(par) -> TextSwitches:
    """The run's switches toward the text of Annex 178A, ``par.run.text_switches``: every switch off when unset, the reference
    form, which a run whose annex is not 178A takes (the engine sets the field only when a
    switch is on; a 178A run in clean mode sets every switch on)."""
    a = None if par is None else par.run.text_switches
    return _UNSET if a is None else a

"""The profile contract.

A profile is declarative data, not code. Two kinds, and a run may use both:

- a **standard profile** (IEEE 802.3dj, 802.3ck, OIF CEI): parameter values, limits, search
  settings and requirements, typically read from a COM config sheet
  (:func:`linkelf.profiles.standard.standard_profile`, :mod:`linkelf.profiles.catalog`);
- a **design profile**: the actual circuit's values and limits (ADC resolution, tap ranges) and the
  noise it declares (:func:`linkelf.profiles.design.design_profile`).

Rules (architecture page, "profiles"):

- a profile narrows or replaces what it applies to: values are replaced, limits on the same name
  combine to their overlap, and an empty overlap is a conflict, reported, never silently resolved;
- a standard may change one step of an engine's procedure (as OIF has done for COM); that is a
  :class:`ProcedureOverride`, explicit and recorded in every result that used it. Where the standards
  differ, a profile names its annex, which selects a default bundle of named methods,
  and may choose another method for one procedure with a :class:`ProcedureOverride` that has a
  ``method``.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field, replace
from typing import Literal, Mapping

import numpy as np

__all__ = ["Parameter", "ProcedureOverride", "Profile", "ProfileConflict"]


class ProfileConflict(ValueError):
    """Two profiles set limits on the same name that do not overlap (or a profile contradicts a run)."""


def _equal(a, b) -> bool:
    """Whether two values are the same: text as text, numbers and arrays element by element (NaN equal to NaN), sequences, mappings
    and dataclasses (a noise declaration, a spectrum) member by member, anything else as it compares.

    Examples
    --------
    >>> from linkelf.core.noise import declarations as NS
    >>> f = np.array([0.0, 1e9])
    >>> one = NS.NoiseDeclaration("rx", "voltage", NS.Psd(f, np.array([1e-18, 1e-18])), NS.Node("ctle", "input"), "chain")
    >>> two = NS.NoiseDeclaration("rx", "voltage", NS.Psd(f, np.array([1e-18, 2e-18])), NS.Node("ctle", "input"), "chain")
    >>> _equal((one,), (one,)), _equal((one,), (two,))
    (True, False)
    """
    if a is b:
        return True
    if isinstance(a, str) or isinstance(b, str):
        return isinstance(a, str) and isinstance(b, str) and a == b
    if dataclasses.is_dataclass(a) and not isinstance(a, type):
        return (type(a) is type(b) and
                all(_equal(getattr(a, f.name), getattr(b, f.name)) for f in dataclasses.fields(a)))
    if isinstance(a, Mapping):
        return isinstance(b, Mapping) and a.keys() == b.keys() and all(_equal(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)) and any(isinstance(x, (str, Mapping)) or dataclasses.is_dataclass(x)
                                                                              for x in (*a, *b)):
        return len(a) == len(b) and all(_equal(x, y) for x, y in zip(a, b))
    try:
        x, y = np.asarray(a), np.asarray(b)
        if x.dtype != object and y.dtype != object:
            return bool(np.array_equal(x, y, equal_nan=x.dtype.kind in "fc" and y.dtype.kind in "fc"))
    except (TypeError, ValueError):
        pass
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_equal(x, y) for x, y in zip(a, b))
    try:
        return bool(a == b)
    except (TypeError, ValueError):                        # a value holding arrays compares element by element
        return False


def _changes(old, new) -> bool:
    """Whether ``new`` gives another value than ``old``: arrays element by element, text as text, a noise declaration (or any value
    that holds arrays) member by member (:func:`_equal`)."""
    if old is None:
        return True
    a, b = old.value, new.value
    if isinstance(a, str) or isinstance(b, str):
        return not (isinstance(a, str) and isinstance(b, str) and a == b)
    try:
        return not np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True)
    except (TypeError, ValueError):                        # values that are not numbers compare member by member
        return not _equal(a, b)


def _replaced(old, new) -> str:
    """One line of :attr:`Profile.replaced`."""
    was = "not there before" if old is None else f"was {old.value!r}"
    return f"profile value: {new.name} = {new.value!r} ({was}; {new.source})"


@dataclass(frozen=True)
class Parameter:
    """One named value of a profile.

    Attributes
    ----------
    name : str
        The name (for parameters read from a COM config sheet: the sheet's own spelling).
    value : object
        The value as given (a COM sheet keeps text such as ``'[-20:1:0]'`` as text).
    unit : str
    source : str
        Where it came from: a sheet and cell, a clause and table, a datasheet.
    """

    name: str
    value: object
    unit: str = ""
    source: str = ""


@dataclass(frozen=True)
class ProcedureOverride:
    """A change to one step of an engine's procedure, kept and reported in every result that used it.

    Attributes
    ----------
    step : str
        The procedure it changes. For a named method one of :data:`linkelf.core.methods.PROCEDURES`
        (``"fom_xtalk"``, ``"dfe_bank_placement"``, ``"noise_placement"``); otherwise a described step
        such as ``"statistical.fom"``.
    description : str
        Why.
    source : str
        Where it comes from (a clause, a contribution, a run override).
    method : str
        The named method chosen for ``step`` in place of the annex's default (see
        :func:`linkelf.profiles.standard.profile_methods`). Empty: a described change only.
    """

    step: str
    description: str
    source: str = ""
    method: str = ""


@dataclass(frozen=True)
class Profile:
    """A standard or design profile: parameters, limits and procedure overrides.

    Attributes
    ----------
    name : str
    kind : {"standard", "design"}
    parameters : mapping of str to Parameter
    limits : mapping of str to (float, float)
        Closed ranges on named values (a tap range, a CTLE gain range, ADC bits).
    overrides : tuple of ProcedureOverride
    replaced : tuple of str
        What :meth:`apply` replaced or added, one line each, which a run records.
    builder : str
        The builder of a design that is built by code rather than from its values alone (an end-to-end reference design): its name,
        which :func:`~linkelf.system.build.build_link` looks up, or ``"package.module:attribute"``. Empty for a profile that only
        narrows a link (every standard's, most designs'). A profile names its builder as data; it never holds or imports code.

    Examples
    --------
    >>> std = Profile("std", "standard", limits={"g_DC": (-20.0, 0.0)})
    >>> design = Profile("rx", "design", {"N_qb": Parameter("N_qb", 6, "bit", "datasheet")},
    ...                  limits={"g_DC": (-12.0, 2.0)})
    >>> both = std.apply(design)
    >>> both.name, both.limits["g_DC"], both.value("N_qb")
    ('std+rx', (-12.0, 0.0), 6)
    """

    name: str
    kind: Literal["standard", "design"]
    parameters: Mapping[str, Parameter] = field(default_factory=dict)
    limits: Mapping[str, tuple[float, float]] = field(default_factory=dict)
    overrides: tuple[ProcedureOverride, ...] = ()
    replaced: tuple[str, ...] = ()
    builder: str = ""

    def value(self, name: str):
        """The value of parameter ``name`` (KeyError when absent)."""
        return self.parameters[name].value

    def apply(self, other: "Profile") -> "Profile":
        """Return this profile narrowed or replaced by ``other`` (``other`` wins on values).

        Values are replaced, limits on the same name combine to their overlap, procedure overrides are
        kept in order (``other``'s last, so a later method choice wins), and ``other``'s builder wins where it names one. What was
        replaced or added is listed in :attr:`replaced`. Raises :class:`ProfileConflict` when two limits do not overlap."""
        params = dict(self.parameters)
        params.update(other.parameters)
        replaced = tuple(_replaced(self.parameters.get(k), p) for k, p in other.parameters.items() if _changes(self.parameters.get(k), p))
        limits = dict(self.limits)
        for key, (lo, hi) in other.limits.items():
            if key in limits:
                lo0, hi0 = limits[key]
                lo, hi = max(lo, lo0), min(hi, hi0)
                if lo > hi:
                    raise ProfileConflict(
                        f"{key}: {self.name} allows {limits[key]}, {other.name} allows {other.limits[key]}")
            limits[key] = (lo, hi)
        return replace(self, name=f"{self.name}+{other.name}", parameters=params, limits=limits,
                       overrides=self.overrides + other.overrides, replaced=self.replaced + other.replaced + replaced,
                       builder=other.builder or self.builder)

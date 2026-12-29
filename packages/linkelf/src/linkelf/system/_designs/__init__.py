"""The builders the design profiles carry, private: no public name of :mod:`linkelf.system` names a design.

A design profile names its builder (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`): one of :data:`BUILDERS` by its
name, or ``"package.module:attribute"``, a :class:`Builder` of a package outside this one. :func:`builder_of` finds it, and the
generic calls reach the design through it: :func:`~linkelf.system.build.build_link` builds its link, the profile's own receiver
search runs in :func:`~linkelf.system.run.run_system`, and :mod:`~linkelf.system.link_analysis` takes how its
receiver follows a change of power, and the settings its search finds. The profiles never import this package: a profile is data,
and the builders run the engines, which only :mod:`linkelf.system` may import beside the profiles.
"""

from __future__ import annotations

import importlib
from dataclasses import dataclass, field
from typing import Callable, Mapping

__all__: list[str] = []

#: the builders of the package's design profiles, by the name a profile gives (the module that defines its ``BUILDER``)
BUILDERS = {"pam4_pluggable": "linkelf.system._designs.pam4_pluggable",
            "nrz_reference": "linkelf.system._designs.nrz_reference",
            "nrz_optical_reference": "linkelf.system._designs.nrz_optical_reference",
            "siph_pluggable": "linkelf.system._designs.siph_pluggable",
            "mrm_cpo_nrz": "linkelf.system._designs.mrm_cpo_nrz",
            "cpx_400g": "linkelf.system._designs.cpx_400g",
            "vcsel_npo": "linkelf.system._designs.vcsel_npo", "micro_led_npo": "linkelf.system._designs.micro_led_npo"}


@dataclass(frozen=True)
class Builder:
    """What a design profile's builder gives the generic calls.

    Attributes
    ----------
    name : str
    build : callable
        ``build(profile, *, corner, part, **variant) -> Link``; ``corner`` one of :attr:`corners` (or None where there are none),
        ``part`` one of :attr:`parts`, the variants those of :attr:`variants` for the part.
    corners : tuple of str
        The corners the design is built at, its default first; empty: none.
    parts : tuple of str
        What it builds, ``"link"`` first: the link end to end, and for a design with a transmitter's test its ``"transmitter"``.
    variants : mapping
        ``{part: {variant: default}}``: what else the builder takes, with its default.
    run : callable
        ``run(conf, engine, profile, *, settings, **options) -> SystemResult``: the design's run against its target, its receiver
        searched by the profile's own search when ``settings`` is None.
    run_options : tuple of str
        The options ``run`` takes beside ``settings``.
    settings : callable, optional
        ``settings(conf, profile) -> dict``: the settings the profile's search finds, which the clock recovery's analyses take.
    count_at_power : callable, optional
        ``count_at_power(conf, settings, profile, engine, x_db, n_symbols, seed) -> Count``: the time domain's count of errors
        with the received power moved by ``x_db`` (dB, 10 log10 of the power's ratio), the receiver following as the design's does,
        over ``n_symbols`` symbols; ``conf`` the configured link and ``settings`` those its run ran at (a design with
        a curve runs in the time domain, so its sensitivity is counted).
    tdecq_profile : str
        The TDECQ profile the design's transmitter is judged against; empty: none.
    tdec_profile : str
        The TDEC profile (NRZ) the design's transmitter is judged against, whose limit its receiver sensitivity is read against too;
        empty: none.
    solves : callable, optional
        ``solves(profile, part) -> str``: why building ``part`` at the profile solves a circuit at length (minutes), in words; empty
        where it takes stored sizes. None: a build never does.
    tdecq_setup : callable, optional
        ``tdecq_setup(profile) -> Profile``: the TDECQ profile an exploration's transmitter is read through where no standard's test
        fits its rate (:attr:`tdecq_profile` empty): it judges no limit.
    rebuilt_with : tuple of str, optional
        ``run`` builds its link again from the profile and takes these variants alone from the link it is given: an edit of that
        link, or another of its variants, is not in what it runs. None: it runs the link it is given.
    run_settings : tuple of str, optional
        The settings a run may be given and still judge the design against its target; it leaves any other out. Empty: none. None: any
        of its link's.
    reading : bool
        The design's target is judged by its run's own reading, bit by bit (``values["reading"]``), not by the straight line of Q
        through counted points, which leaves out the noise that grows with the light.
    verdict_of : callable, optional
        ``verdict_of(margin_db) -> str``: with :attr:`reading`, the verdict the reading's margin gives, where the run's own verdict is
        its count's alone. None: the run's verdict is the reading's already.
    """

    name: str
    build: Callable
    corners: tuple = ()
    parts: tuple = ("link",)
    variants: Mapping[str, Mapping[str, object]] = field(default_factory=dict)
    run: Callable | None = None
    run_options: tuple = ()
    settings: Callable | None = None
    count_at_power: Callable | None = None
    tdecq_profile: str = ""
    tdec_profile: str = ""
    solves: Callable | None = None
    tdecq_setup: Callable | None = None
    rebuilt_with: tuple | None = None
    run_settings: tuple | None = None
    reading: bool = False
    verdict_of: Callable | None = None


def builder_of(profile) -> Builder | None:
    """The builder ``profile`` carries, or None (no profile, or one that names none).

    Raises
    ------
    ValueError
        A name that is neither one of :data:`BUILDERS` nor ``"module:attribute"`` of a :class:`Builder`.
    """
    name = getattr(profile, "builder", "") if profile is not None else ""
    if not name:
        return None
    module, _, attr = (BUILDERS[name], "", "BUILDER") if name in BUILDERS else str(name).partition(":")
    if not attr:
        raise ValueError(f"{profile.name}: its builder {name!r} is not one of {sorted(BUILDERS)} nor 'module:attribute'")
    found = getattr(importlib.import_module(module), attr or "BUILDER", None)
    if not isinstance(found, Builder):
        raise ValueError(f"{profile.name}: its builder {name!r} is not a Builder")
    return found

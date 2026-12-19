"""One call builds the link a profile describes: :func:`build_link`.

A profile is data (:class:`~linkelf.profiles.base.Profile`); what it describes is built here in one of three ways:

- **a standard's sheet** (a profile of kind ``"standard"`` holding a whole sheet, :func:`~linkelf.profiles.catalog.catalog_profile`):
  its reference link on the channel files given (:func:`~linkelf.system.reference.reference_link`), its variants ``channels``
  (required), ``package_case`` and ``ports``;
- **a design built by code** (a profile that names a builder, :attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`): the
  reference designs, each from its profile's values, at a corner where it has them, and as a part where it has more than one (the
  pluggables' ``"transmitter"``, the link TDECQ judges); its variants are the builder's own, which
  :func:`build_options` lists;
- **a link held as data** (a profile with a ``link_spec`` parameter, :meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>`'s
  plain form): the link it holds, built again (:meth:`Link.from_spec <linkelf.blocks.link.Link.from_spec>`).

The link is then configured with the same profile (:func:`~linkelf.system.config.configure`), which places its noise, and run
(:func:`~linkelf.system.run.run_system`): a design's run is its own against its target, its receiver found by its profile's search.

Examples
--------
>>> from linkelf.profiles.nrz_reference import nrz_reference_profile
>>> p = nrz_reference_profile()
>>> link = build_link(p, crosstalk=False)
>>> link.through, link.aggressors
(('tx', 'channel', 'ctle', 'sampler', 'dfe'), [])
>>> build_options(p)["variants"]["link"]["package_case"]
2
>>> build_link(p, lenght_mm=500)
Traceback (most recent call last):
ValueError: nrz-25g-reference: build_link takes for its link ['channels', 'crosstalk', 'interpolator', 'length_mm', 'package_case'], not ['lenght_mm']
"""

from __future__ import annotations

from linkelf.blocks.link import Link
from linkelf.profiles.base import Profile

__all__ = ["build_link", "build_options"]

#: the variants a standard's sheet takes, with their defaults (``channels`` has none: it is required)
_SHEET = {"channels": None, "package_case": 1, "ports": 2}


def build_options(profile: Profile) -> dict:
    """What :func:`build_link` takes for ``profile``: ``{"kind", "corners", "parts", "variants"}``.

    ``kind`` is ``"sheet"``, ``"design"`` or ``"link_spec"``; ``corners`` the corners it is built at, its default first (empty:
    none); ``parts`` what it builds, ``"link"`` first; ``variants`` ``{part: {variant: default}}``.

    Raises
    ------
    ValueError
        A profile that describes no link: neither a standard's sheet, nor a builder, nor a ``link_spec``.
    """
    from linkelf.system._designs import builder_of

    design = builder_of(profile)
    if design is not None:
        return {"kind": "design", "corners": tuple(design.corners), "parts": tuple(design.parts),
                "variants": {k: dict(v) for k, v in design.variants.items()}}
    if "link_spec" in profile.parameters:
        return {"kind": "link_spec", "corners": (), "parts": ("link",), "variants": {"link": {}}}
    if profile.kind == "standard":
        return {"kind": "sheet", "corners": (), "parts": ("link",), "variants": {"link": dict(_SHEET)}}
    raise ValueError(f"{profile.name}: the profile describes no link (it is no standard's sheet, names no builder and holds no "
                     f"link_spec); build its link from blocks and configure it with the profile")


def build_link(profile: Profile, *, corner: str | None = None, part: str | None = None, **variant) -> Link:
    """The link ``profile`` describes (module notes).

    Parameters
    ----------
    profile : Profile
        A standard's sheet, a design that names its builder, or a profile holding a ``link_spec``.
    corner : str, optional
        A corner of the design (:func:`build_options`' ``corners``: the 100G PAM4 pluggable's ``"nominal"``, ``"cold"`` and
        ``"hot"``; the 200G silicon-photonics pluggable's ``"nominal"``, ``"low_laser"``, ``"low_efficiency"`` and
        ``"slow_junction"``; the micro-ring co-packaged NRZ link's ``"nominal"``, ``"lock_red"``, ``"lock_blue"`` and ``"hot_k"``).
        Default its first; refused where it has none.
    part : str, optional
        What to build (:func:`build_options`' ``parts``): ``"link"``, the default, end to end; ``"transmitter"`` the design's
        transmitter alone, as its transmitter's test takes it (the pluggables', for :func:`~linkelf.system.tdecq.run_tdecq`; the
        micro-ring link's, to TP2 for its TDEC).
    **variant
        What else the builder takes for the part, by name (:func:`build_options`' ``variants``). A standard's sheet takes
        ``channels`` (a :class:`~linkelf.system.reference.ChannelFiles`), ``package_case`` and ``ports``; the NRZ reference link
        ``package_case``, ``channels`` (Touchstone files in place of its synthetic backplane), ``length_mm`` and ``crosstalk`` (of
        the synthetic channel) and ``interpolator`` (``"illustrative"``, or a
        :class:`~linkelf.core.signal.ams.phase_interpolator.PhaseInterpolator`); the optical NRZ reference link ``interpolator``;
        the 100G PAM4 pluggable's link ``tx_jitter``, ``laser_noise`` and ``ctle_index``, its transmitter ``samples_per_ui``
        (default the profile's TDECQ grid), ``level_table`` and ``tx_jitter``; the 200G silicon-photonics pluggable's the same, and
        its link's ``dispersion`` (``"min"`` or ``"max"``: its TDECQ profile's compliance channel at the lane's wavelength over the
        fiber's length; None, the fiber's own); the micro-ring co-packaged NRZ link's ``dispersion`` (the plant's extremes over
        its length), ``neighbours`` (the group's other three lanes), ``neighbour_shot_noise`` (their photocurrent's shot noise in
        the photodiode), ``bus_rings`` (their modulator rings on the victim's light, on their own data), ``tx_jitter``, ``laser_noise`` and ``thermal`` (the ring's self-heating), its transmitter the last three
        and ``samples_per_ui`` (default its TDEC grid; the link's rate is its profile's ``M``).

    Returns
    -------
    Link
        At the profile's values; configure it with the same profile (:func:`~linkelf.system.config.configure`).

    Raises
    ------
    ValueError
        A profile that describes no link; a corner or part it does not have; a variant its builder does not take (the message lists
        those it takes); a standard's sheet with no ``channels``.
    ProfileConflict
        A profile whose values do not build its link (each builder says which).
    """
    options = build_options(profile)
    parts = options["parts"]
    part = parts[0] if part is None else str(part)
    if part not in parts:
        raise ValueError(f"{profile.name}: build_link builds {list(parts)}, not {part!r}")
    corners = options["corners"]
    if corner is not None and corner not in corners:
        raise ValueError(f"{profile.name}: build_link takes the corners {list(corners)}, not {corner!r}" if corners else
                         f"{profile.name}: the profile has no corners, so no corner {corner!r}")
    taken = options["variants"].get(part, {})
    unknown = sorted(set(variant) - set(taken))
    if unknown:
        raise ValueError(f"{profile.name}: build_link takes for its {part} {sorted(taken)}, not {unknown}")
    kind = options["kind"]
    if kind == "design":
        from linkelf.system._designs import builder_of

        kw = {"corner": corners[0] if corner is None else corner} if corners else {}
        return builder_of(profile).build(profile, part=part, **kw, **variant)
    if kind == "link_spec":
        return Link.from_spec(profile.value("link_spec"))
    from linkelf.system.reference import reference_link

    given = {**_SHEET, **variant}
    if given["channels"] is None:
        raise ValueError(f"{profile.name}: a standard's sheet builds its reference link on channel files; give channels=ChannelFiles(...)")
    return reference_link(profile, given["channels"], package_case=int(given["package_case"]), ports=int(given["ports"]))

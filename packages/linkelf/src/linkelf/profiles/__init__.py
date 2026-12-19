"""Profiles: standard and design data applied to the engines.

- :mod:`linkelf.profiles.base`: the contract (:class:`Profile`, :class:`Parameter`,
  :class:`ProcedureOverride`, :class:`ProfileConflict`).
- :mod:`linkelf.profiles.standard`: standard profiles from COM config sheets, and the methods a profile selects
  of those of the annexes (:mod:`linkelf.core.methods`).
- :mod:`linkelf.profiles.catalog`: the named standard profiles (802.3-2022 Annex 93A, 802.3ck,
  802.3dj).
- :mod:`linkelf.profiles.com_tables`: the COM parameter tables of the electrical PMD clauses (162, 163, 178, 179), each config
  sheet against its table, a profile from a table, and the pass threshold's verdict.
- :mod:`linkelf.profiles.design`: design profiles (a circuit's values, limits and noise).
- :mod:`linkelf.profiles.noise`: the noise declarations a profile places.
- :mod:`linkelf.profiles.clock_components`: illustrative clock components (a reference oscillator, an LC VCO, buffer stages, a
  supply and regulators) for the PLL and clock-path models of :mod:`linkelf.core.noise`.
"""

from linkelf.profiles.base import Parameter, ProcedureOverride, Profile, ProfileConflict
from linkelf.profiles.catalog import catalog, catalog_profile
from linkelf.profiles.design import design_profile, illustrative_design
from linkelf.profiles.standard import profile_methods, standard_profile

__all__ = ["Parameter", "ProcedureOverride", "Profile", "ProfileConflict", "catalog", "catalog_profile",
           "design_profile", "illustrative_design", "profile_methods", "standard_profile"]

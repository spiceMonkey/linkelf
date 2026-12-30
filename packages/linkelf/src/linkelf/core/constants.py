"""Physical constants: their one home (rule 10).

The SI values, each exact by definition since 2019 but the vacuum permittivity and the electron's mass, which are measured
(CODATA 2018). Every other module of linkelf reads them from here; a module that offered a constant before keeps its name for it. The
device tables' package (:mod:`linkelf.devices`) imports nothing of linkelf, so it states its own, and a test holds the two equal.

Examples
--------
>>> round(BOLTZMANN_J_PER_K * 300.0 / ELEMENTARY_CHARGE_C * 1e3, 3)             # k T / q at 300 K, mV
25.852
"""

from __future__ import annotations

__all__ = ["BOLTZMANN_EV_PER_K", "BOLTZMANN_J_PER_K", "ELECTRON_MASS_KG", "ELEMENTARY_CHARGE_C", "PLANCK_J_S", "SPEED_OF_LIGHT_M_S",
           "VACUUM_PERMITTIVITY_F_PER_M"]

#: Boltzmann's constant, J/K (exact)
BOLTZMANN_J_PER_K = 1.380_649e-23
#: Boltzmann's constant in eV/K, k / q to ten digits: k T / q in volts at T
BOLTZMANN_EV_PER_K = 8.617_333_262e-5
#: the elementary charge, C (exact)
ELEMENTARY_CHARGE_C = 1.602_176_634e-19
#: Planck's constant, J s (exact)
PLANCK_J_S = 6.626_070_15e-34
#: the speed of light in vacuum, m/s (exact)
SPEED_OF_LIGHT_M_S = 299_792_458.0
#: the vacuum permittivity, F/m
VACUUM_PERMITTIVITY_F_PER_M = 8.854_187_8128e-12
#: the electron's rest mass, kg
ELECTRON_MASS_KG = 9.109_383_7015e-31

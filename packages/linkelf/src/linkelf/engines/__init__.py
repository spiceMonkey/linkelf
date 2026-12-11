"""Engines: the statistical engine (the channel operating margin of Annex 93A) and the time-domain engine.

The entry is :func:`~linkelf.system.run.run_system`: it runs a link that :func:`~linkelf.system.config.configure` configured on
either engine, at the settings its blocks hold, or with an optimizer that chooses them; a link built from a whole config sheet
reaches the statistical engine through :func:`~linkelf.system.lower.lower`. The statistical engine is
:mod:`linkelf.engines.statistical`: its :meth:`~linkelf.engines.statistical.engine.StatisticalEngine.run` walks a configured link
at its settings, or runs a sheet's :class:`~linkelf.engines.statistical.setup.SheetSetup` with an optimizer. The time-domain engine
is :mod:`linkelf.engines.timedomain`, and it runs a configured link. Both are an :class:`~linkelf.engines.base.Engine`.
"""

from linkelf.engines.base import (SOLVERS, Engine, EngineOptions, Mode, Objective, Optimizer, Provenance, Result, Solver,
                                  SolverRegistry, Solvers)
from linkelf.engines.space import Axis, Constraint, SettingSpace, SpaceConflict

__all__ = ["Axis", "Constraint", "Engine", "EngineOptions", "Mode", "Objective", "Optimizer", "Provenance", "Result", "SOLVERS",
           "SettingSpace", "Solver", "SolverRegistry", "Solvers", "SpaceConflict"]

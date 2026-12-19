"""The clock recovery models: a superclass with the engines' contract, one class per architecture.

- :mod:`~linkelf.blocks.clock.base`: :class:`ClockRecovery`, the superclass the engines read (its wiring, its live process view,
  its detector alone, its model at the lock, its large-signal bounds and its lock report), with the contract's types:
  :class:`PhaseDetector` (the detector as a component), :class:`LockModel` (the loop's model at its lock), :class:`JitterTerm` (one
  term of the clock's own jitter, of its own kind) and :class:`LockReport` (whether, when and how a live loop locked);
- :mod:`~linkelf.blocks.clock.digital`: :class:`DigitalCdr`, the digital phase-interpolator clock recovery (Stonick's DPLL-based
  CDR, ISSCC 2011 tutorial T5): a bang-bang or Mueller-Muller detector, a digital proportional-plus-integral filter and a phase
  interpolator.

No engine, analysis or system builder names a concrete class.
"""

from linkelf.blocks.clock.base import (ClockRecovery, JitterTerm, LockedClock, LockedClockWarning, LockModel, LockReport, PhaseDetector,
                                       ReferenceClock)
from linkelf.blocks.clock.digital import DigitalCdr

__all__ = ["ClockRecovery", "DigitalCdr", "PhaseDetector", "LockModel", "JitterTerm", "LockReport", "ReferenceClock", "LockedClock",
           "LockedClockWarning"]

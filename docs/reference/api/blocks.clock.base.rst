linkelf.blocks.clock.base
=========================

.. automodule:: linkelf.blocks.clock.base
   :no-members:

.. currentmodule:: linkelf.blocks.clock.base

.. autosummary::
   :toctree: generated

   ClockRecovery
   PhaseDetector
   LockModel
   JitterTerm
   LockReport
   ReferenceClock
   LockedClock
   LockedClockWarning

Constants
---------

.. autodata:: JITTER_TERM_KINDS

.. autodata:: LOCK_BAND_FLOOR_UI

.. autodata:: LOCK_BAND_MAX_UI

.. autodata:: LOCK_BAND_SIGMAS

.. autodata:: SETTLING_TIME_CONSTANTS

.. autodata:: SLIP_UI

.. autodata:: CLOCK_MODES

.. autodata:: LOCK_FROM

.. autodata:: LOCKED_GAIN_SHARE

Methods
-------

.. autosummary::
   :toctree: generated

   ClockRecovery.loop_design
   ClockRecovery.design_gain
   ClockRecovery.lock_model
   ClockRecovery.settling_ui
   ClockRecovery.lock_report
   ClockRecovery.clock_terms
   ClockRecovery.edge_timing
   ClockRecovery.slew_bound_ui_per_ui
   ClockRecovery.frequency_range_ppm
   ClockRecovery.lock_model_omits
   ClockRecovery.locked_state
   PhaseDetector.output
   LockModel.transfer
   LockModel.error_transfer
   ReferenceClock.sources
   ReferenceClock.tones
   ReferenceClock.terms
   ReferenceClock.stream

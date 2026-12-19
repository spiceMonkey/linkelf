linkelf.engines.adapters
========================

.. automodule:: linkelf.engines.adapters
   :no-members:

.. currentmodule:: linkelf.engines.adapters

.. autosummary::
   :toctree: generated

   Adapter
   Wired
   EqualizerAdaptation
   CtleAdaptation
   GainControl
   DpdAdaptation
   ADAPT_MODES
   ADAPT_ERRORS
   GAIN_MODES
   SOLVE_ON
   settle_adaptation
   limit_warning

Constants
---------

.. autodata:: DPD_SETTINGS

Methods
-------

.. autosummary::
   :toctree: generated

   Adapter.interval_ui
   Adapter.knobs
   Adapter.settings
   Adapter.with_settings
   Adapter.probes
   Adapter.init_state
   Adapter.step
   Adapter.wire
   Adapter.report
   Adapter.outcome
   CtleAdaptation.bind
   DpdAdaptation.bind
   EqualizerAdaptation.bind
   EqualizerAdaptation.fixed_taps
   EqualizerAdaptation.solve_pulse
   EqualizerAdaptation.limit_violations
   GainControl.fixed_gain_db

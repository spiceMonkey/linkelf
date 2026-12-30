linkelf.blocks.analog
=====================

.. automodule:: linkelf.blocks.analog
   :no-members:

.. currentmodule:: linkelf.blocks.analog

.. autosummary::
   :toctree: generated

   Tia
   TiaNoiseDoubleCountWarning
   TxDriver
   SwitchingDriver
   LaserDriver
   DriverFfe
   StatedDriverFfe
   CtleStage
   Ctle
   CtleNoiseDoubleCountWarning
   CtleNonlinearityDoubleCountWarning
   CtleOverloadWarning
   StatedFigures
   TxFrontEndDoubleCountWarning

Constants
---------

.. autodata:: CTLE_DISCRETIZATIONS

.. autodata:: TIA_DISCRETIZATIONS

Methods
-------

.. autosummary::
   :toctree: generated

   Ctle.with_setting
   Ctle.from_source_degenerated
   Ctle.from_response
   Ctle.from_passive_rc
   Ctle.with_circuit
   Ctle.figures
   Ctle.curve_from_input
   Ctle.large_signal_path
   Ctle.with_loading
   Tia.at_source
   Tia.block_noise
   Tia.from_response
   Tia.from_shunt_feedback
   Tia.z_t
   Tia.z_t_sampled
   Tia.with_circuit
   Tia.figures
   Tia.from_network
   DriverFfe.from_post_tap
   DriverFfe.realized_taps
   DriverFfe.tap_basis
   DriverFfe.with_circuit
   DriverFfe.without_circuit
   DriverFfe.figures
   SwitchingDriver.figures
   SwitchingDriver.rails
   SwitchingDriver.small_signal
   LaserDriver.figures
   LaserDriver.laser_port
   LaserDriver.noise_declarations
   LaserDriver.rails

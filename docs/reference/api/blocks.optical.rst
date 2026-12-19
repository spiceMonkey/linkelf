linkelf.blocks.optical
======================

.. automodule:: linkelf.blocks.optical
   :no-members:

.. currentmodule:: linkelf.blocks.optical

.. autosummary::
   :toctree: generated

   OpticalNoise
   CwLaser
   Coupler
   OpticalAttenuator
   SingleModeFiber
   MachZehnder
   Eml
   Photodetector
   ReflectionPair
   Reflections
   PmFiber
   MicroRing
   LumpedElectrode
   TravellingWaveElectrode
   DepletionMachZehnder
   FrontEndDoubleCountWarning
   RingFilter

Methods
-------

.. autosummary::
   :toctree: generated

   SingleModeFiber.fir_at
   SingleModeFiber.n_taps_at
   SingleModeFiber.dispersion_at
   SingleModeFiber.jones_matrix
   Coupler.jones_matrix
   Reflections.delays_samples
   Reflections.phases_rad
   PmFiber.jones_matrix
   PmFiber.slow_axis_taps
   PmFiber.delay_samples
   MicroRing.rates
   MicroRing.figures
   MicroRing.detuning_at
   MicroRing.steady_transmission
   MicroRing.small_signal_response
   LumpedElectrode.leg_impedance
   LumpedElectrode.reflection
   LumpedElectrode.impedance
   LumpedElectrode.response
   LumpedElectrode.electrical_filter
   TravellingWaveElectrode.leg_impedance
   TravellingWaveElectrode.reflection
   TravellingWaveElectrode.impedance
   TravellingWaveElectrode.response
   TravellingWaveElectrode.electrical_filter
   TravellingWaveElectrode.propagation
   TravellingWaveElectrode.termination_impedance
   TravellingWaveElectrode.termination_reflection
   TravellingWaveElectrode.line_two_port
   TravellingWaveElectrode.line_impedance
   Photodetector.analog_transit
   Photodetector.noise_declarations
   Photodetector.output_circuit
   Photodetector.response
   Photodetector.square_law
   SingleModeFiber.delay_samples_at
   MachZehnder.transmission
   CwLaser.noise_declarations
   Eml.noise_declarations
   Eml.transmission
   Eml.at_corner
   DepletionMachZehnder.transmission
   DepletionMachZehnder.junction_voltages
   MicroRing.shift_slope_at
   MicroRing.loss_at
   MicroRing.thermal_shift_hz_per_w
   RingFilter.detuning
   RingFilter.rates
   RingFilter.transmission
   RingFilter.isolation_db

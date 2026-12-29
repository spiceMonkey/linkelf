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
   MultimodeFiber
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
   Vcsel
   VcselNoiseDoubleCountWarning
   MicroLed
   ImagingFiber

Methods
-------

.. autosummary::
   :toctree: generated

   MultimodeFiber.fir_at
   MultimodeFiber.group_fir_at
   MultimodeFiber.dispersion_at
   MultimodeFiber.delay_samples_at
   MultimodeFiber.intensity_response
   MultimodeFiber.sums_powers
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
   Vcsel.port
   Vcsel.bias_point
   Vcsel.small_signal_response
   Vcsel.bandwidth_hz
   Vcsel.steady_field
   Vcsel.noise_declarations
   MicroLed.port
   MicroLed.bias_point
   MicroLed.small_signal_response
   MicroLed.bandwidth_hz
   MicroLed.steady_field
   MicroLed.sums_powers
   ImagingFiber.fir_at
   ImagingFiber.intensity_response
   ImagingFiber.loss_db
   ImagingFiber.sums_powers
   DepletionMachZehnder.transmission
   DepletionMachZehnder.junction_voltages
   MicroRing.shift_slope_at
   MicroRing.loss_at
   MicroRing.thermal_shift_hz_per_w
   RingFilter.detuning
   RingFilter.rates
   RingFilter.transmission
   RingFilter.isolation_db

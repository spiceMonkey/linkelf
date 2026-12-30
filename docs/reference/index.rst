LinkElf reference manual
========================

LinkElf is a high-speed link simulator: links built from blocks, configured by the standards' and a design's profiles, run by a
statistical engine and a time-domain engine on one description of the link, the statistical engine benchmarked against the IEEE
802.3 COM reference code, and judged against a standard's requirements (the profiles shipped are the IEEE 802.3 PMDs at 100 Gb/s
and 200 Gb/s per lane). New here?
Start with the :doc:`introduction <introduction>`, what LinkElf is for and its ideas in plain words, then the
:doc:`tutorials <tutorials/index>`, seven lessons in order. The :doc:`user guide <guide/index>` has installing, the main objects,
and one page per workflow.

The rest of the manual is the reference. The block pages describe each block of a link as a whole. The :doc:`circuit model library
<circuits/index>` gives each circuit topology's schematic and its equations between the system level and the circuit, both ways,
each checked. The function pages describe the
functions and classes of ``linkelf``, one module a page: each gives the syntax, description, input and output arguments, the clause
and equation of the standard it implements where there is one, and examples with results and plots that are executed when this
manual is built.

With default parameters a function follows the standard it cites (IEEE 802.3 Annex 93A as amended by
802.3ck, and the draft Annex 178A), and where the text leaves a step open the page says what LinkElf does.

.. toctree::
   :maxdepth: 1
   :caption: Introduction

   introduction

.. toctree::
   :maxdepth: 2
   :caption: Tutorials

   tutorials/index

.. toctree::
   :maxdepth: 2
   :caption: User guide

   guide/index

.. toctree::
   :maxdepth: 2
   :caption: Building blocks

   blocks/index

.. toctree::
   :maxdepth: 2
   :caption: Circuit model library

   circuits/index

.. toctree::
   :maxdepth: 2
   :caption: Functions: the package's warnings

   api/warn

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, top modules

   api/core.constants
   api/core.methods
   api/core.parameters
   api/core.types

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, operators

   api/core.operators.convolution
   api/core.operators.distributions
   api/core.operators.filters
   api/core.operators.lut
   api/core.operators.numeric
   api/core.operators.sampled_filters
   api/core.operators.transfer_curves
   api/core.operators.transforms
   api/core.operators.volterra

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, signal: sources

   api/core.signal.sources.stimulus
   api/core.signal.sources.symbols

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, signal: analog

   api/core.signal.analog.channel
   api/core.signal.analog.circuit_contract
   api/core.signal.analog.ctle_circuit
   api/core.signal.analog.ctle_contract
   api/core.signal.analog.decision_circuit
   api/core.signal.analog.driver_circuit
   api/core.signal.analog.driver_contract
   api/core.signal.analog.driver_ffe_circuit
   api/core.signal.analog.driver_ffe_contract
   api/core.signal.analog.esd_circuit
   api/core.signal.analog.esd_contract
   api/core.signal.analog.filters
   api/core.signal.analog.gain_stage
   api/core.signal.analog.interpolator_circuit
   api/core.signal.analog.interpolator_contract
   api/core.signal.analog.laser_driver_circuit
   api/core.signal.analog.laser_driver_contract
   api/core.signal.analog.line_law
   api/core.signal.analog.network
   api/core.signal.analog.rx_ffe_circuit
   api/core.signal.analog.rx_ffe_contract
   api/core.signal.analog.sparams
   api/core.signal.analog.summer_circuit
   api/core.signal.analog.summer_contract
   api/core.signal.analog.tia_circuit
   api/core.signal.analog.tia_contract
   api/core.signal.analog.vga
   api/core.signal.analog.circuit_model_library.amplifier
   api/core.signal.analog.circuit_model_library.ctle
   api/core.signal.analog.circuit_model_library.driver
   api/core.signal.analog.circuit_model_library.entry
   api/core.signal.analog.circuit_model_library.esd
   api/core.signal.analog.circuit_model_library.interpolator
   api/core.signal.analog.circuit_model_library.laser_driver
   api/core.signal.analog.circuit_model_library.latch
   api/core.signal.analog.circuit_model_library.modulator
   api/core.signal.analog.circuit_model_library.peaking
   api/core.signal.analog.circuit_model_library.photodiode
   api/core.signal.analog.circuit_model_library.registry
   api/core.signal.analog.circuit_model_library.rx_ffe
   api/core.signal.analog.circuit_model_library.summer
   api/core.signal.analog.circuit_model_library.tia
   api/core.signal.analog.circuit_model_library.tia_input
   api/core.signal.analog.circuit_model_library.vocabulary

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, signal: AMS

   api/core.signal.ams.adc
   api/core.signal.ams.analog_dfe
   api/core.signal.ams.analog_ffe
   api/core.signal.ams.converter
   api/core.signal.ams.driver_ffe
   api/core.signal.ams.phase_interpolator
   api/core.signal.ams.sampler
   api/core.signal.ams.tap_dac

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, signal: DSP

   api/core.signal.dsp.adapt
   api/core.signal.dsp.agc
   api/core.signal.dsp.basis
   api/core.signal.dsp.cdr
   api/core.signal.dsp.detection
   api/core.signal.dsp.dpd
   api/core.signal.dsp.mapper
   api/core.signal.dsp.precoding
   api/core.signal.dsp.taps
   api/core.signal.dsp.viterbi

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, signal: optical

   api/core.signal.optical.depletion
   api/core.signal.optical.electrodes
   api/core.signal.optical.fiber
   api/core.signal.optical.field
   api/core.signal.optical.imaging_fiber
   api/core.signal.optical.laser
   api/core.signal.optical.lateral_photodiode
   api/core.signal.optical.micro_led
   api/core.signal.optical.microring
   api/core.signal.optical.modulators
   api/core.signal.optical.multimode
   api/core.signal.optical.photodetector
   api/core.signal.optical.pin_photodiode
   api/core.signal.optical.pmd
   api/core.signal.optical.polarization
   api/core.signal.optical.reflections
   api/core.signal.optical.vcsel
   api/core.signal.optical.waveguide_photodiode

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, noise

   api/core.noise.clock_distribution
   api/core.noise.declarations
   api/core.noise.devices
   api/core.noise.jitter
   api/core.noise.phase_noise
   api/core.noise.pll
   api/core.noise.streams
   api/core.noise.supply
   api/core.noise.optical.laser
   api/core.noise.optical.mpi
   api/core.noise.optical.shot
   api/core.noise.optical.thermal_light
   api/core.noise.optical.vcsel

.. toctree::
   :maxdepth: 2
   :caption: Functions: core, analysis

   api/core.analysis.bb_detector
   api/core.analysis.budget
   api/core.analysis.channel_fom
   api/core.analysis.clipping
   api/core.analysis.clock_path
   api/core.analysis.clock_recovery
   api/core.analysis.error_ratio
   api/core.analysis.eye
   api/core.analysis.eye_opening
   api/core.analysis.fixture_differences
   api/core.analysis.jitter_to_voltage
   api/core.analysis.jtol
   api/core.analysis.loss_fits
   api/core.analysis.margin
   api/core.analysis.measure
   api/core.analysis.mlse
   api/core.analysis.patterns
   api/core.analysis.residual_isi
   api/core.analysis.sensitivity
   api/core.analysis.slicer_noise
   api/core.analysis.tdr
   api/core.analysis.termination_mismatch
   api/core.analysis.transition_time
   api/core.analysis.tx_characterization
   api/core.analysis.tx_equalizer
   api/core.analysis.tx_voltage
   api/core.analysis.interference_tolerance
   api/core.analysis.optical.excursion
   api/core.analysis.optical.measure
   api/core.analysis.optical.signal_checks
   api/core.analysis.optical.tdec
   api/core.analysis.optical.tdecq
   api/core.analysis.optical.transmitter_functional
   api/core.analysis.converter_test
   api/core.analysis.sampling

.. toctree::
   :maxdepth: 2
   :caption: Functions: device tables

   api/devices.loader
   api/devices.table
   api/devices.checks
   api/devices.vocabulary

.. toctree::
   :maxdepth: 2
   :caption: Functions: I/O

   api/io.com_channels
   api/io.com_config
   api/io.com_params
   api/io.pulse_csv
   api/io.touchstone
   api/io.xlsx

.. toctree::
   :maxdepth: 2
   :caption: Functions: blocks

   api/blocks.analog
   api/blocks.analog_dfe
   api/blocks.base
   api/blocks.channel
   api/blocks.equalizer
   api/blocks.fir
   api/blocks.gain
   api/blocks.linear
   api/blocks.link
   api/blocks.network
   api/blocks.noise
   api/blocks.optical
   api/blocks.paths
   api/blocks.receiver
   api/blocks.spec
   api/blocks.stages
   api/blocks.transmitter
   api/blocks.tx_dsp
   api/blocks.clock.base
   api/blocks.clock.digital

.. toctree::
   :maxdepth: 2
   :caption: Functions: engines

   api/engines.adapters
   api/engines.base
   api/engines.space
   api/engines.statistical.candidate
   api/engines.statistical.chain
   api/engines.statistical.channels
   api/engines.statistical.engine
   api/engines.statistical.evaluate
   api/engines.statistical.eye
   api/engines.statistical.flow
   api/engines.statistical.min_mse
   api/engines.statistical.noise
   api/engines.statistical.objective
   api/engines.statistical.records
   api/engines.statistical.report
   api/engines.statistical.search
   api/engines.statistical.setup
   api/engines.statistical.solvers
   api/engines.statistical.walk
   api/engines.timedomain.engine
   api/engines.timedomain.error_propagation
   api/engines.timedomain.jtol
   api/engines.timedomain.objective
   api/engines.timedomain.s_curve
   api/engines.timedomain.solvers
   api/engines.timedomain.symbols

.. toctree::
   :maxdepth: 2
   :caption: Functions: profiles and system

   api/profiles.base
   api/profiles.c2m
   api/profiles.cable_assemblies
   api/profiles.catalog
   api/profiles.com_tables
   api/profiles.compliance
   api/profiles.design
   api/profiles.electrical_limits
   api/profiles.error_ratio
   api/profiles.jtol
   api/profiles.noise
   api/profiles.optical_cabling
   api/profiles.rx_interference
   api/profiles.rx_jitter_amplitude
   api/profiles.standard
   api/profiles.stressed_rx
   api/profiles.tdec
   api/profiles.tdecq
   api/profiles.tx_characterization
   api/system.adapt
   api/system.port_checks
   api/system.cable_assemblies
   api/system.stressed_input
   api/system.compliance
   api/system.config
   api/system.electrical_checks
   api/system.eye_opening
   api/system.functional_test
   api/system.lower
   api/system.sheet_run
   api/system.optical_channel
   api/system.optical_tx
   api/system.reference
   api/system.run
   api/system.rx_sensitivity
   api/system.stressed_rx
   api/system.rx_interference
   api/system.rx_jitter_tolerance
   api/system.rx_amplitude_tolerance
   api/system.table
   api/system.tdec
   api/system.tdecq
   api/system.tx_characterization
   api/system.tx_equalizer
   api/system.tx_voltage
   api/profiles.clock_components
   api/profiles.cpx_400g
   api/profiles.laser_noise
   api/profiles.micro_led
   api/profiles.micro_led_npo
   api/profiles.mrm_cpo_nrz
   api/profiles.multimode_fiber
   api/profiles.nrz_reference
   api/profiles.pam4_pluggable
   api/profiles.photodiode
   api/profiles.siph_pluggable
   api/profiles.vcsel
   api/profiles.vcsel_npo
   api/system.build
   api/system.link_analysis
   api/system.realize
   api/system.receiver_power

.. toctree::
   :maxdepth: 2
   :caption: Functions: plots

   api/viz.budget
   api/viz.curves
   api/viz.eye
   api/viz.observe
   api/viz.taps
   api/viz.theme

.. toctree::
   :maxdepth: 2
   :caption: Functions: the MCP server

   api/mcp_server.analyses
   api/mcp_server.checks
   api/mcp_server.circuits
   api/mcp_server.cli
   api/mcp_server.jobs
   api/mcp_server.judging
   api/mcp_server.library
   api/mcp_server.plots
   api/mcp_server.prompts
   api/mcp_server.resources
   api/mcp_server.results
   api/mcp_server.searches
   api/mcp_server.server
   api/mcp_server.store
   api/mcp_server.sweeps
   api/mcp_server.tools
   api/mcp_server.views

.. toctree::
   :maxdepth: 1
   :caption: Examples

   auto_examples/index

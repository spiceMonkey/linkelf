"""Blocks: the components of a link (channel, CTLE, FFE, DFE, ADC, ...).

Every block is a :class:`Block`: it declares its settings, its observables, its signal kinds and its ordered stages, and
offers a linear view, a process view or S-parameters. See :mod:`linkelf.blocks.base`, "Block contract".

- :mod:`~linkelf.blocks.base`: :class:`Block`, :class:`Knob`, :class:`Probe`;
- :mod:`~linkelf.blocks.stages`: :class:`Stage` and its kinds :class:`Filter`, :class:`TransferCurve`, :class:`Source`,
  :class:`Decision`;
- :mod:`~linkelf.blocks.link`: :class:`Link`, which holds blocks as editable data;
- :mod:`~linkelf.blocks.paths`: a link's paths to the decision, their pulses and the noise carried along them, which both engines read;
- :mod:`~linkelf.blocks.channel`: :class:`Channel` and :class:`PackagedChannel`, the channel of Annex 93A as one section per path;

- :mod:`~linkelf.blocks.transmitter`: :class:`PamTransmitter`, the reference transmitter (level table, Tx FFE, memoryless DPD, DAC,
  Tx noise, Tx jitter, edge), :class:`TxDac`, and :class:`JitterDoubleCountWarning`, which a clock built with a dual-Dirac beside
  the mechanisms it lumps gives;
- :mod:`~linkelf.blocks.tx_dsp`: the transmit DSP's blocks: :class:`PamMapper` (the level table), :class:`TxFfe`
  (the FFE, or the DPD FFE as a 2D LUT) and :class:`MemorylessDpd` (the memoryless DPD, a 1D LUT), and :class:`TxPrecoder` (the
  1/(1+D) mod 4 precoder of P802.3dj D3.3 176.7.1.2);
- :mod:`~linkelf.blocks.linear`: :class:`ConvolutionFIR` (channel), :class:`RationalFilter`
  (CTLE, receiver filters), :class:`SampleDelay`;
- :mod:`~linkelf.blocks.network`: S-parameter blocks, which cascade as a network, under the superclass
  :class:`Network`: :class:`S2pNetwork`, :class:`S4pNetwork`, :class:`TouchstoneNetwork`, :class:`PackageNetwork`,
  :class:`BoardNetwork`, :class:`RlgcLine` (a line from its per-length RLGC law), :class:`EsdNetwork` (a pad's ESD network from its
  specification over a topology contract) with :func:`network_norton` (a source through pieces as its exact Norton equivalent), the passive parts :class:`SeriesImpedance`, :class:`ShuntAdmittance` and their helpers, the
  terminations :class:`TxPort`, :class:`RxPort`, and :func:`network_section` and :class:`NetworkSection`, which cascade them
  and convert once; the pieces (:class:`PackageNetwork`, :class:`BoardNetwork`, :class:`ConnectorNetwork` and the lumped parts)
  each either its parametric model or its S-parameters from data, ``sparams=``, several cascaded in order, each file a
  :class:`TouchstoneFile` entry, and :func:`touchstone_checks`, what the data hold against what a run needs;
- :mod:`~linkelf.blocks.noise`: :class:`NoiseAdder` and :func:`place_noise` (noise declarations realized in a
  link), and :class:`SineInterferer` (a sinusoidal amplitude interferer);
- :mod:`~linkelf.blocks.receiver`: :class:`Sampler`, :class:`AdcQuantizer`, :class:`SymbolFFE`,
  :class:`MlseDetector`, :class:`DecisionFeedback`, :class:`RxPrecodingDecoder` (the (1+D) mod 4 decoder after the decision), and
  :class:`AnalogFfe` (an FFE in the continuous-time path before the sampler, a tapped delay line at its system level);
- :mod:`~linkelf.blocks.analog_dfe`: :class:`AnalogDfe`, a decision feedback whose feedback is an analog summer's, at its system level:
  the feedback's timing and settling, a loop-unrolled first tap, the tap DAC, the summer's noise and range, and
  the edge samples it gives a clock recovery;
- ``linkelf.blocks.clock``: the clock recovery models, loop blocks off the through path: the superclass
  :class:`ClockRecovery` (:mod:`~linkelf.blocks.clock.base`), the contract every engine reads, and :class:`DigitalCdr`
  (:mod:`~linkelf.blocks.clock.digital`), the digital phase-interpolator loop (``detector="bb"`` or ``"mm"``), in a live, locked or
  stated mode, with :class:`ReferenceClock` (the clock its interpolator takes) and :class:`LockedClockWarning`;
- :mod:`~linkelf.blocks.gain`: :class:`Vga`;
- :mod:`~linkelf.blocks.analog`: basic analog blocks, first versions: :class:`Tia` (also from its shunt-feedback circuit), :class:`TxDriver` (with its own noise), :class:`SwitchingDriver` (a
  switching driver of two levels as its circuit), :class:`LaserDriver` (what drives a directly modulated laser, as its circuit), :class:`DriverFfe` (the Tx FFE in the driver, at its system level), :class:`Ctle` (also from its circuit); and
  :class:`TiaNoiseDoubleCountWarning`, :class:`CtleNoiseDoubleCountWarning` and :class:`TxFrontEndDoubleCountWarning`, where a TIA's, a
  CTLE's or a transmitter's front end's noise may be counted twice, and
  :class:`CtleNonlinearityDoubleCountWarning`, a CTLE's compression given at two levels;
  :class:`CtleOverloadWarning`, a CTLE's input past its input 1 dB point in a design's run; :class:`StatedFigures`,
  what a block stated before its circuit was attached, kept for comparison;
- :mod:`~linkelf.blocks.optical`: optical blocks, on the field: :class:`CwLaser`, :class:`Coupler`,
  :class:`OpticalAttenuator`, :class:`SingleModeFiber`, :class:`MultimodeFiber`, :class:`MachZehnder`, :class:`DepletionMachZehnder`, :class:`Eml`, :class:`Vcsel`, :class:`MicroLed`, :class:`ImagingFiber`,
  :class:`Photodetector`, and
  :class:`Reflections` with its :class:`ReflectionPair`, :class:`PmFiber`, :class:`MicroRing`, and the modulators'
  electrical ports, where a driver's network section ends: :class:`LumpedElectrode`, :class:`TravellingWaveElectrode`;
  :class:`RingFilter`, an add-drop ring;
- :mod:`~linkelf.blocks.equalizer`: the equalizer contract, :class:`TapEqualizer`, which every block that applies
  taps speaks (:class:`TxFfe`, :class:`SymbolFFE`, :class:`DecisionFeedback` and the mixed-signal equalizers): its role, the taps
  its hardware realizes, what each tap does at the decision (its basis, for the solve) and the level it runs at;
- :mod:`~linkelf.blocks.fir`: :class:`FIRBlock`, the minimal example of the contract.
"""

from linkelf.blocks.analog_dfe import AnalogDfe
from linkelf.blocks.analog import (Ctle, CtleNoiseDoubleCountWarning, CtleNonlinearityDoubleCountWarning, CtleOverloadWarning, CtleStage,
                                   DriverFfe, LaserDriver, StatedFigures, SwitchingDriver, Tia, TiaNoiseDoubleCountWarning, TxDriver,
                                   TxFrontEndDoubleCountWarning)
from linkelf.blocks.base import Block, FourPort, Knob, LinearView, OnePort, Probe, ProcessResult, TwoPort, block_types
from linkelf.blocks.channel import Channel, PackagedChannel, Crosstalk, RxFilter
from linkelf.blocks.equalizer import TapEqualizer
from linkelf.blocks.fir import FIRBlock
from linkelf.blocks.gain import Vga
from linkelf.blocks.linear import AcCoupling, ConvolutionFIR, RationalFilter, SampleDelay, SlowCorner
from linkelf.blocks.link import AggressorPath, Link, LinkError, NetworkSpan, SettingRoute
from linkelf.blocks.network import (BoardNetwork, ConnectorNetwork, EsdNetwork, FrontEndBeyondDataWarning, GaussianEdge, ModeTransfers, Network,
                                      NetworkGroup, NetworkResponse,
                                      NetworkSection, PackageNetwork, RlgcLine, RxPort, S2pNetwork, S4pNetwork, SeriesImpedance,
                                      ShuntAdmittance, SparamsOption, TouchstoneFile,
                                      TouchstoneNetwork, TxPort, ac_cap, network_section, network_norton, series_c, series_l, series_r,
                                      shunt_c, shunt_l, shunt_r, touchstone_checks)
from linkelf.blocks.noise import NoiseAdder, PlacedNoise, SineInterferer, place_noise
from linkelf.blocks.optical import (Coupler, CwLaser, DepletionMachZehnder, Eml, FrontEndDoubleCountWarning, ImagingFiber, LumpedElectrode,
                                      MachZehnder, MicroLed, MicroRing, MultimodeFiber,
                                      OpticalAttenuator, OpticalNoise, Photodetector, PmFiber, ReflectionPair, Reflections,
                                      RingFilter, SingleModeFiber, TravellingWaveElectrode, Vcsel, VcselNoiseDoubleCountWarning)
from linkelf.blocks.paths import NoiseSpectra, noise_autocorrelation, noise_spectra, path_stages
from linkelf.blocks.receiver import AdcQuantizer, AnalogFfe, DecisionFeedback, MlseDetector, RxPrecodingDecoder, Sampler, SymbolFFE
from linkelf.blocks.clock import ClockRecovery, DigitalCdr, LockedClockWarning, ReferenceClock
from linkelf.blocks.stages import Decision, Filter, Source, Stage, TransferCurve
from linkelf.blocks.transmitter import JitterDoubleCountWarning, PamTransmitter, TxDac
from linkelf.blocks.tx_dsp import MemorylessDpd, PamMapper, TxFfe, TxPrecoder

__all__ = ["AcCoupling", "SlowCorner", "Block", "Knob", "Probe", "block_types", "Stage", "Filter", "TransferCurve", "Source", "Decision", "Network",
           "Channel", "PackagedChannel", "Crosstalk", "RxFilter", "TwoPort", "FourPort", "OnePort", "LinearView", "ProcessResult", "FIRBlock", "Link", "LinkError", "AggressorPath",
           "SettingRoute", "PamTransmitter", "TxDac", "JitterDoubleCountWarning", "PamMapper", "TxFfe", "MemorylessDpd", "TxPrecoder", "ConvolutionFIR", "RationalFilter",
           "SampleDelay", "NoiseAdder", "SineInterferer",
           "PlacedNoise", "place_noise", "NoiseSpectra", "noise_autocorrelation", "noise_spectra", "path_stages",
           "TapEqualizer", "Sampler", "AdcQuantizer", "SymbolFFE", "MlseDetector", "ClockRecovery", "DigitalCdr", "ReferenceClock",
           "LockedClockWarning", "DecisionFeedback", "AnalogDfe", "RxPrecodingDecoder", "Vga",
           "Tia", "TiaNoiseDoubleCountWarning", "TxDriver", "SwitchingDriver", "LaserDriver", "DriverFfe", "TxFrontEndDoubleCountWarning", "Ctle", "CtleStage", "CtleNoiseDoubleCountWarning",
           "CtleNonlinearityDoubleCountWarning", "CtleOverloadWarning", "StatedFigures",
           "S2pNetwork", "S4pNetwork", "TouchstoneNetwork", "PackageNetwork", "BoardNetwork", "NetworkGroup", "SeriesImpedance",
           "ShuntAdmittance", "GaussianEdge",
           "series_r", "series_l", "series_c", "shunt_r", "shunt_l", "shunt_c", "ac_cap", "TxPort", "RxPort", "NetworkResponse",
           "ModeTransfers", "NetworkSection", "NetworkSpan", "network_section", "SparamsOption", "TouchstoneFile", "ConnectorNetwork",
           "touchstone_checks", "FrontEndBeyondDataWarning", "RlgcLine", "EsdNetwork", "network_norton",
           "OpticalNoise", "CwLaser", "Coupler", "OpticalAttenuator", "SingleModeFiber", "MultimodeFiber", "MachZehnder", "Eml", "Vcsel", "VcselNoiseDoubleCountWarning", "MicroLed", "ImagingFiber",
           "Photodetector",
           "ReflectionPair", "Reflections", "PmFiber", "MicroRing", "LumpedElectrode", "TravellingWaveElectrode", "DepletionMachZehnder",
           "FrontEndDoubleCountWarning", "RingFilter", "AnalogFfe"]

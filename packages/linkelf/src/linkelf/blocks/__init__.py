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
  :class:`BoardNetwork`, the passive parts :class:`SeriesImpedance`, :class:`ShuntAdmittance` and their helpers, the
  terminations :class:`TxPort`, :class:`RxPort`, and :func:`network_section` and :class:`NetworkSection`, which cascade them
  and convert once;
- :mod:`~linkelf.blocks.noise`: :class:`NoiseAdder` and :func:`place_noise` (noise declarations realized in a
  link), and :class:`SineInterferer` (a sinusoidal amplitude interferer);
- :mod:`~linkelf.blocks.receiver`: :class:`Sampler`, :class:`AdcQuantizer`, :class:`SymbolFFE`,
  :class:`MlseDetector`, :class:`DecisionFeedback`, the loop block :class:`ClockRecovery`, and :class:`RxPrecodingDecoder` (the
  (1+D) mod 4 decoder after the decision);
- :mod:`~linkelf.blocks.gain`: :class:`Vga`;
- :mod:`~linkelf.blocks.analog`: basic analog blocks, first versions: :class:`Tia`, :class:`TxDriver`, :class:`Ctle`;
- :mod:`~linkelf.blocks.optical`: optical blocks, on the field: :class:`CwLaser`, :class:`Coupler`,
  :class:`OpticalAttenuator`, :class:`SingleModeFiber`, :class:`MachZehnder`, :class:`Eml`, :class:`Photodetector`, and
  :class:`Reflections` with its :class:`ReflectionPair`, :class:`PmFiber`, :class:`MicroRing`, and the modulators'
  electrical ports, where a driver's network section ends: :class:`LumpedElectrode`, :class:`TravellingWaveElectrode`;
- :mod:`~linkelf.blocks.fir`: :class:`FIRBlock`, the minimal example of the contract.
"""

from linkelf.blocks.analog import Ctle, CtleStage, Tia, TxDriver
from linkelf.blocks.base import Block, FourPort, Knob, LinearView, OnePort, Probe, ProcessResult, TwoPort, block_types
from linkelf.blocks.channel import Channel, PackagedChannel, Crosstalk, RxFilter
from linkelf.blocks.fir import FIRBlock
from linkelf.blocks.gain import Vga
from linkelf.blocks.linear import AcCoupling, ConvolutionFIR, RationalFilter, SampleDelay, SlowCorner
from linkelf.blocks.link import AggressorPath, Link, LinkError, NetworkSpan, SettingRoute
from linkelf.blocks.network import (BoardNetwork, GaussianEdge, ModeTransfers, Network, NetworkGroup, NetworkResponse,
                                      NetworkSection, PackageNetwork, RxPort, S2pNetwork, S4pNetwork, SeriesImpedance,
                                      ShuntAdmittance, SparamsOption,
                                      TouchstoneNetwork, TxPort, ac_cap, network_section, series_c, series_l, series_r,
                                      shunt_c, shunt_l, shunt_r)
from linkelf.blocks.noise import NoiseAdder, PlacedNoise, SineInterferer, place_noise
from linkelf.blocks.optical import (Coupler, CwLaser, Eml, LumpedElectrode, MachZehnder, MicroRing, OpticalAttenuator, OpticalNoise,
                                      Photodetector, PmFiber, ReflectionPair, Reflections, SingleModeFiber, TravellingWaveElectrode)
from linkelf.blocks.paths import NoiseSpectra, noise_autocorrelation, noise_spectra, path_stages
from linkelf.blocks.receiver import (AdcQuantizer, ClockRecovery, DecisionFeedback, MlseDetector, RxPrecodingDecoder, Sampler,
                                       SymbolFFE)
from linkelf.blocks.stages import Decision, Filter, Source, Stage, TransferCurve
from linkelf.blocks.transmitter import JitterDoubleCountWarning, PamTransmitter, TxDac
from linkelf.blocks.tx_dsp import MemorylessDpd, PamMapper, TxFfe, TxPrecoder

__all__ = ["AcCoupling", "SlowCorner", "Block", "Knob", "Probe", "block_types", "Stage", "Filter", "TransferCurve", "Source", "Decision", "Network",
           "Channel", "PackagedChannel", "Crosstalk", "RxFilter", "TwoPort", "FourPort", "OnePort", "LinearView", "ProcessResult", "FIRBlock", "Link", "LinkError", "AggressorPath",
           "SettingRoute", "PamTransmitter", "TxDac", "JitterDoubleCountWarning", "PamMapper", "TxFfe", "MemorylessDpd", "TxPrecoder", "ConvolutionFIR", "RationalFilter",
           "SampleDelay", "NoiseAdder", "SineInterferer",
           "PlacedNoise", "place_noise", "NoiseSpectra", "noise_autocorrelation", "noise_spectra", "path_stages",
           "Sampler", "AdcQuantizer", "SymbolFFE", "MlseDetector", "ClockRecovery", "DecisionFeedback", "RxPrecodingDecoder", "Vga",
           "Tia", "TxDriver", "Ctle", "CtleStage",
           "S2pNetwork", "S4pNetwork", "TouchstoneNetwork", "PackageNetwork", "BoardNetwork", "NetworkGroup", "SeriesImpedance",
           "ShuntAdmittance", "GaussianEdge",
           "series_r", "series_l", "series_c", "shunt_r", "shunt_l", "shunt_c", "ac_cap", "TxPort", "RxPort", "NetworkResponse",
           "ModeTransfers", "NetworkSection", "NetworkSpan", "network_section", "SparamsOption",
           "OpticalNoise", "CwLaser", "Coupler", "OpticalAttenuator", "SingleModeFiber", "MachZehnder", "Eml", "Photodetector",
           "ReflectionPair", "Reflections", "PmFiber", "MicroRing", "LumpedElectrode", "TravellingWaveElectrode"]

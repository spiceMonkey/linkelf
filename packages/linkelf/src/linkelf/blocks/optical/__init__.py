"""Optical blocks: lasers, couplers, fibers, reflections, modulators and a photodetector.

The optical signal is the complex envelope of the field in sqrt(W) with its carrier: a ``"field"``
:class:`~linkelf.core.types.Chunk`, with the sign convention of :mod:`linkelf.core.signal.optical.field` (the real field is
Re{E exp(+j 2 pi nu_0 t)}, so a positive offset frequency is above the carrier). Each block declares its domains, V, A or
field, and a link checks every connection by them (:class:`~linkelf.blocks.link.Link`).

- :class:`CwLaser`: a source; its field feeds an external modulator's second input through a side chain;
- :class:`Coupler`: the coupling interface between a laser and a modulator, with its coupling and polarization loss;
- :class:`OpticalAttenuator`: a loss;
- :class:`SingleModeFiber`: loss and chromatic dispersion, a complex filter carried across chunks;
- :class:`MultimodeFiber`: a graded-index multimode fiber: loss, chromatic dispersion on the field, then its mode groups' powers, each with
  its delay;
- :class:`ImagingFiber`: an imaging fiber's core for a light-emitting diode's light: loss, and every colour's and angle's own delay, on the power;
- :class:`MachZehnder`: an external modulator, drive (V) in and carrier (field) in, field out: filter, curve, filter;
- :class:`DepletionMachZehnder`: a silicon Mach-Zehnder of two PN-junction phase shifters in series push-pull, its curve from the
  junction's law;
- :class:`Eml`: a laser and an electro-absorption modulator in one block;
- :class:`Vcsel`: a directly modulated laser, drive current or voltage in, field out: its carriers, photons, heat and junction solved in
  time;
- :class:`MicroLed`: a micro light-emitting diode, drive current or voltage in, light with no phase out: its carriers and its junction solved in
  time;
- :class:`Photodetector`: a PIN photodiode, field in, current (A) out, into the :class:`~linkelf.blocks.analog.Tia`;
- :class:`Reflections`: pairs of reflections (:class:`ReflectionPair`) and the multipath interference they cause, delayed
  copies of the field from a buffer carried across chunks;
- :class:`PmFiber`: polarization-maintaining fiber, a Jones matrix on two components;
- :class:`MicroRing`: a micro-ring modulator, drive and carrier in, the coupled-mode equation in time;
- :class:`RingFilter`: an add-drop ring, a demultiplexer's filter, its drop or through port;
- :class:`LumpedElectrode`, :class:`TravellingWaveElectrode`: a modulator's electrical port, where a driver's network section
  ends, given to the modulator as its ``input_port``.

**Two sources.** An external modulator takes its carrier on a second input, ``"carrier"``, fed by a side
chain that starts with a :class:`CwLaser`::

    Link.chain(PamTransmitter(...), TxDriver(...), MachZehnder("mzm", ...), SingleModeFiber(...), Photodetector(...), Tia(...), ...,
               feeds={"mzm.carrier": [CwLaser("laser", ...), Coupler("cpl", ...)]})

An :class:`Eml` holds its own laser and takes the drive alone; a :class:`Vcsel` is the laser, and its drive is its current, or the
waveform of the driver's port it is solved with.

**The driver and the modulator.** A modulator's drive comes straight in behind its electrode's pole (the voltage
form, ``bandwidth_hz``), or through a network, as the receive side's photodiode reaches the TIA: the driver is a Thevenin
:class:`~linkelf.blocks.network.TxPort` (R and C, or a measured file) into a section of network blocks (a bond wire, a package)
that ends in the modulator's electrical port, its ``input_port``. The section is the transfer from the driver's waveform to the
voltage at the port, with the reflections between them, and the modulator runs its electrode's response on that voltage::

    Link.chain(PamTransmitter(...), TxPort("drv", r_ohm=25.0), series_l("bond", 0.3e-9), PackageNetwork(...),
               MachZehnder("mzm", ..., input_port=TravellingWaveElectrode("tw", length_m=3e-3, z_line_ohm=35.0, ...)), ...)

A measured response of driver and modulator characterized together stays a form of its own (``eo_s21``).

**Polarization.** A field has one component, shape (n,), or two, shape (2, n). A block that treats them
differently says so in ``polarization_dependent``: a :class:`Coupler` given a Jones matrix, a :class:`MachZehnder` or a
:class:`MicroRing` that modulates the TE component only, a :class:`PmFiber`, a :class:`Reflections` with a Jones matrix on a
copy. When a link holds one, :func:`~linkelf.system.config.configure` sets its sources to two components, otherwise to one.
Every other block applies the same transfer to each component, and the photodetector adds the power of all of them.

**Noise.** Each optical block declares its noise once, in a :class:`~linkelf.blocks.stages.Source` stage, as an
:class:`OpticalNoise`, and its own code realizes it: the laser's relative intensity noise and phase noise,
the photodetector's shot noise, which follows the signal sample by sample. Random streams come from the generator the
engine gives each block, spawned from the run's seed, so a run is reproducible from (seed, link) and does not depend on
how it is cut into chunks.

**Stages.** The modulators and the photodetector supply their physical :class:`~linkelf.blocks.stages.TransferCurve`: the
Mach-Zehnder's and the electro-absorption transmission, the square law; a micro-ring declares the transmission a still drive
settles to, its resonator, a filter that moves with the drive, holding the code and the memory. The passive blocks' curves are
linear on the field. None of these curves can be replaced (``curve_slot``), since each is the device's physics.
The statistical engine refuses a link with them: an optical link runs in the time-domain engine, which runs each
block's filter and then its curve on the signal and its noise.

**Observables.** Every optical block observes ``"power_w"``: the optical power at its optical port, summed over the
components, per sample (at its output; the photodetector's at its input, the power it receives). A run keeps it when a
:class:`~linkelf.blocks.base.Probe` asks, ``Probe("mzm", "power_w")``, and works it out only then. The transmitter's
quantities, OMA, extinction ratio, average power, the optical eye and RIN referred to OMA, are read from it by
:mod:`linkelf.core.analysis.optical.measure`.

Not modelled here: edge-emitting directly modulated lasers, APDs, optical amplifiers.
"""

from linkelf.blocks.optical.common import OpticalNoise
from linkelf.blocks.optical.electrodes import LumpedElectrode, TravellingWaveElectrode
from linkelf.blocks.optical.sources import CwLaser, Eml
from linkelf.blocks.optical.micro_led import MicroLed
from linkelf.blocks.optical.vcsel import Vcsel, VcselNoiseDoubleCountWarning
from linkelf.blocks.optical.modulators import DepletionMachZehnder, MachZehnder, MicroRing
from linkelf.blocks.optical.passive import Coupler, OpticalAttenuator, ReflectionPair, Reflections, RingFilter
from linkelf.blocks.optical.fiber import ImagingFiber, MultimodeFiber, PmFiber, SingleModeFiber
from linkelf.blocks.optical.detection import FrontEndDoubleCountWarning, Photodetector

__all__ = ["OpticalNoise", "CwLaser", "Coupler", "OpticalAttenuator", "SingleModeFiber", "MultimodeFiber", "MachZehnder", "Eml", "Photodetector",
           "ReflectionPair", "Reflections", "PmFiber", "MicroRing", "LumpedElectrode", "TravellingWaveElectrode", "DepletionMachZehnder",
           "FrontEndDoubleCountWarning", "RingFilter", "Vcsel", "VcselNoiseDoubleCountWarning", "MicroLed", "ImagingFiber"]

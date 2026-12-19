"""The micro-ring co-packaged NRZ reference design's builder (Part C): a lane of an optical compute interconnect of the OCI
type, its ring modulator on an external laser's light, NRZ at 53.125 GBd over 500 m of single-mode fiber to a drop ring, a photodiode,
the circuit TIA and a receiver with a digital bang-bang clock recovery, built from its profile
(:func:`~linkelf.profiles.mrm_cpo_nrz.mrm_cpo_nrz_profile`, which names this builder) and run in the time-domain engine, judged against
the OCI's bit error ratio target, 2.4e-4.

Private: the public calls are :func:`~linkelf.system.build.build_link` (the link, or its transmitter to TP2), :func:`~linkelf.system.run.run_system`
(which runs :data:`BUILDER`'s search and report for a link configured with the profile) and
:func:`~linkelf.system.link_analysis.optical_sensitivity` (the receiver sensitivity and the power margin, through
:func:`_count_at_power`).

**Why the time domain**. The ring's resonance moves with the drive, so its transmission is not linear in it, and the
photodiode squares the field: the statistical engine refuses the link, naming those blocks, and the design runs in the time-domain
engine, which runs each block's filter and its curve on the signal and its noise, closes the clock recovery's loop and counts the
errors.

**The link** (:func:`mrm_cpo_nrz_link`), its through path the victim's lane, group A's 1310.28 nm:

- ``tx``: a :class:`~linkelf.blocks.transmitter.PamTransmitter` of two levels, its random jitter in edge mode (the
  jitter goes on the transmitter, so the CMOS driver is not a block that takes symbols), its swing the one
  that puts ``driver_swing_vpp`` across the junction at DC through the section (its DC transfer, 2 into the open junction); then
  ``driver``, the driver's output resistance ``driver_ohm`` as the section's source port, with no pole of its own: the driver's
  edges are taken as the pad's and the bond's RC make them (an assumption). With ``tx_driver_model`` ``"circuit"`` the
  ``driver`` is a :class:`~linkelf.blocks.analog.SwitchingDriver` of :func:`driver_circuit`, its switches and inner nodes before the
  section, on the victim's lane and on each neighbour's (a neighbour that runs by response, :func:`_ring_by_response`, takes its
  linear part: its port, rungs, pre-driver pole and mean delay), its loading the section the link holds (:func:`drive_load`);
- ``tx_pad`` (the pad's and the bond's capacitance to ground, ``pad_c_f`` + ``bond_c_f``) and ``tx_bond`` (the bond's inductance),
  each its Touchstone files where the profile gives them, into the ring's electrode, a
  :class:`~linkelf.blocks.LumpedElectrode` of the junction's series resistance and capacitance;
- ``ring``: a :class:`~linkelf.blocks.MicroRing` of the profile's loaded Q, its depth from its intrinsic Q and its coupling
  (over-coupled), the abrupt junction's square-root law with its slope at the bias, the loss moving
  with the resonance by q, and its one-pole thermal state, balanced at the operating point's mean
  absorbed power, as a heater's lock holds the mean; its carrier the external laser source ``els`` through ``els_patch``,
  ``els_split`` and ``els_route`` (the profile's 11.72 dB). The resonance, hot, sits ``ring_detuning_hw`` half-widths red of the
  laser at the bias, moved red by the lock's residual ``lock_offset_pm`` (the corners);
- ``tx_path``, the transmit bus, band splitter, output coupler and pigtail (2.8 dB), and ``tx_mpi``, the module's own reflections,
  to TP2; ``fiber``, 500 m of single-mode fiber (its own dispersion at the lane's wavelength, or the plant's extremes,
  ``dispersion``), ``plant``, the plant's loss, and ``plant_mpi``, its reflections, to TP3; ``rx_path``, the receive pigtail,
  coupler, splitter-rotator and band splitter, and ``rx_mpi``, the receiving module's reflections (the three: below), then
  ``demux``, the drop ring (a :class:`~linkelf.blocks.RingFilter` on its resonance, the victim's carrier, every order of its free
  spectral range), and ``rx_waveguide`` to the photodiode;
- ``pd`` with its equivalent circuit as its output port ``pd_out``, the receive crossing (:func:`_rx_crossing`:
  ``pd_bond`` under the ``"recorded"`` crossing; under ``"2p5d"`` the photonic die's trace ``rx_pic_trace``, its pad, a microbump and
  landing, the receive line ``rx_rdl``, the other landing and microbump, the ESD network ``rx_esd`` and the electronic die's trace
  ``rx_eic_trace``; under ``"3d"`` the trace, the pad, the bond, the ESD network ``rx_eic`` and the trace; the traces distributed
  lines) and the circuit TIA ``tia``, built from its response and its loading over the shunt-feedback topology,
  its noise its circuit's, calibrated to ``tia_noise_a_per_rthz``; ``ac``, the TIA's offset loop as an AC coupling, so the slicer sits at the photocurrent's average;
- ``ctle`` (its DC gains ``g_DC``, peaking 0 to 5.3 dB in the link's band), ``sampler`` with edge samples, its clock's random jitter
  and frequency offset, its offset wrapping modulo one UI as a phase rotator's does (a loop that runs away slips cycles,
  each counted, and does not freeze at a clip), and ``dfe``, the slicer with its comparators (interleaved groups, each offset drawn and
  trimmed, a minimum overdrive), no DFE taps by default, its threshold at the average (0 V after the coupling);
- ``cdr``, a :class:`~linkelf.blocks.DigitalCdr` with a bang-bang detector on the slicer's decisions, its gains from the profile's
  corner and damping, its update, latency and interpolator the profile's; the loop and the slicer train on the symbols sent over the
  AC coupling's first eight time constants, and every count starts after the training and 20,000 UI more.

**The pads' ESD networks**. Under the ``"2p5d"`` and ``"3d"`` crossings each pad of the electronic die carries its
clamp in a network that hides its capacitance, an :class:`~linkelf.blocks.EsdNetwork` built from the pad's specification
(the clamp's capacitance its protection needs, ``eic_esd_c_f`` or ``hb_esd_c_f``, the pad's own, the termination it is designed
against and the response, ``esd_damping``) over the topology the profile names, ``tx_esd_topology`` and ``rx_esd_topology``
(``"tcoil"``, the transmit pad's default: a bridged T-coil, the clamp at its centre tap; ``"distributed"``, the receive pad's default
at both crossings: the clamp in ``esd_sections`` parts along coils; ``"peaking"``; or ``"lumped"``, the clamp a
capacitance at the pad, the crossing before the decision to the bit), its coils of ``esd_coil_q`` at ``esd_coil_q_f_hz``. On the
interposer the clamp is one part on both crossings, 20 fF, and so is the microbump with its landing, 12 fF. On
the transmit side the network is designed against the driver's output resistance, its core at the network's port 1: at the system
level the stated ``driver_ohm``; with the driver as its circuit (``tx_driver_model`` ``"circuit"``) a bridged T-coil
is co-optimized with the driver (the ringing at the junction's root cause: the T-coil had been solved for a
lumped source, the circuit's r_out and c_out, where the driver is a ladder): its damping, the capacitance it compensates and the
resistance it is designed against, with the driver's width, so the junction's step through the driver's own switch-level ladder meets
the edge (``driver_edge_s``: 12.3 ps on the interposer, 10 ps bonded unless given) and, seen through the OCI's reference receiver,
settles within 1 % by 2 UI at the least energy
(:func:`_tx_cooptimize`); the peaking coil and the distributed line at the
fixed point where the circuit sized on that network gives back its own output resistance and drains, counted with the clamp's
(:func:`driver_circuit`); on the victim's lane, the neighbours' and the bus rings'
alike; on the receive side against the TIA's input resistance, R_F / (1 + A0), which
depends on the network before it, so the two are solved to a fixed point (:func:`_rx_front`), the core's capacitance counted at
the T-coil's centre tap with the clamp's (the sum rule that matches a published 112 Gb/s TIA's coils). The photodiode and the ring
carry no ESD network: an optical device's pad on the photonic die takes no clamp. Under the ``"recorded"`` crossing nothing
changes. The transmit front end (driver, network, crossing, ring) is not co-designed: it becomes a realization group when the
driver has its circuit level.

**The TIA behind the crossing** (``tia_build``): ``"rebuilt"``, its circuit solved from its response
(``tia_z_t_ohm``, ``tia_bandwidth_hz``, ``tia_q``, the buffer's pole) on the exact network before its pin, the photodiode's port
and the crossing as their Norton equivalent at each frequency
(:meth:`Tia.from_network <linkelf.blocks.analog.Tia.from_network>`), not a capacitance; ``"summed"``, the same response at the
node's capacitance summed (:func:`rx_node_capacitance`), the earlier build, kept for comparison; ``"designed"``, the
design's circuit as built for its quoted source.

**The neighbours** (``neighbours``, default True): the group's other three wavelengths, each its own transmitter, ring and laser, at
its own offset from the victim (+399, -401 and -800 GHz), through the same transmit losses, fiber and plant, then the victim's drop
ring at that offset and a copy of the photodiode (:func:`neighbour_copy`: its responsivity and transit term, the shot noise of its
own photocurrent, no dark current and no port, the diode's one dark current and C_PD being the victim's block's),
joined before ``pd_out`` as current: the neighbours' light lands on the same photodiode, so their photocurrents add, with their
shot noise, and a field sum would beat their carriers together. Their mean current through the drop ring is the closed form the
record checks. The
neighbours' rings hold no thermal state (each held at its balance): they reach the victim only through the drop ring's leak, some
22 dB down, and the thermal state's loop, run sample by sample, would more than double the run's time.

**The transmit bus's neighbour rings** (``bus_rings``, default True with the neighbours): the victim's
light passes the other three lanes' modulator rings on the transmit bus before its own, each a through-port at its own offset from
the victim's carrier (+399, -401 and -800 GHz) and driven by that neighbour's own data, the same symbols as its aggressor path
(:meth:`Link.add_feed <linkelf.blocks.link.Link.add_feed>` with ``symbols_of``), so the imprint they leave on the victim's light
and their own light leaked through the drop ring carry one sequence. Each is a side chain into the one before it, the laser's
feed last: ``ring.carrier`` <- ``a1_bus_tx``, ``a1_bus_ring``; ``a1_bus_ring.carrier`` <- the second's; and so on. A copy runs
the neighbour's transmitter quiet (no random jitter: the imprint is some 66 dB below the victim's OMA) and its ring, no thermal
state. With the bus rings the neighbours' own rings and their copies take the drive's network (the driver's port, the section and
the electrode) as one measured response (``eo_s21``, :func:`_ring_by_response`), the same H(f) as the section's, so a copy and the
neighbour's own ring run one FIR and the imprint and the leaked light keep one timing (as sections, on the neighbour's path only,
they would not). Their mean transmission (:func:`_bus_tails`, 0.049 dB at nominal) comes off the flat ``tx_bus_loss_db``, so the
mean power at TP2 is counted once, and the victim's ring takes that much less light, its thermal state's mean absorbed power
scaled with it (the lock holds its set point). The neighbours' own light passes the other rings in the flat loss, as before.
With ``neighbours=False`` the bus rings go too (no neighbour sends data) and the flat loss is whole: that link is the one before
the decision. The imprint each leaves is its two levels' transmission ratio, 0.0001, 0.0020 and 0.0004 dB.

**The reflections** (``reflections``, default True), on the victim's lane, each a :class:`~linkelf.blocks.Reflections`
block of the field's delayed copies, so the photodiode turns the laser's phase noise into intensity noise where a copy is late
and beats with the signal where it is not:

- ``plant_mpi``, after the plant's loss: a pair for every two of the plant's points, the transmitter's reflectance at its end of the
  fiber (``tx_reflectance_db``, the OCI's Tx_data_Ref, -19 dB), the plant's two connections at 80 m and 330 m
  (``plant_connection_positions_m``, an assumption, uneven so that their round trips are apart) of ``connection_reflectance_db``
  (-35 dB, an assumption: the OCI states no connector's reflectance), and the receiver's (``rx_reflectance_db``, Rx_Ref, -19 dB) at
  its far end, each copy taking the loss between its points twice, the fiber's own (``plant_fiber_loss_db_per_km``) and the
  connections' between (the main pair 2 x 2.5 dB). The main pair's round trip, 4.9 us, is fifteen of the laser's coherence
  times, 1 / (pi 1 MHz), so its copy is incoherent: an intensity noise of variance 2 R1 R2 P_s P_d, a Lorentzian two linewidths
  wide (Gimlett and Cheung), most of it below the TIA's offset loop's corner; the connections' pairs, shorter, are incoherent too.
  The plant's ``mpi_penalty_db`` is then no loss: the multipath is counted once, as these copies.
- ``tx_mpi`` and ``rx_mpi``: each module's own pair, its edge coupler and its pigtail connector (``module_reflectance_db`` each,
  -22 dB, an assumption: two equal reflections whose powers add to the OCI's -19 dB), ``pigtail_length_m`` apart, a round trip of
  4.9 ns, so coherent: a slow offset set by the pair's phase, within +-2 sqrt(R1 R2) of the power, and a beat of the field with
  itself 260 UI earlier, which no DFE tap reaches. The phase is each pigtail's own (``module_reflection_phase_rad``, "carrier"):
  the two pigtails are of one length, so the two pairs' copies arrive together and in phase. The corner ``mpi_worst_phase`` sets
  both to the phase that closes the eye the most (the record's sweep).
- The points' own (1 - R) losses are in the losses already taken (``through_loss=False``). The run's first round trip holds no copy
  (no light before the run), so every count waits for the longest round trip as well as the training (:func:`_count`); the
  S-curve and the slicer's fitted levels are read inside the first round trip, without the plant's copies.
- The RIN test at TP2 (:func:`mrm_cpo_nrz_transmitter` with ``rin_test``): the OCI measures RIN_OMA with 21.4 dB of return loss
  (Table 2-2, note 6), so a reflector of that return loss ``rin_test_reflector_m`` past the transmitter (an assumption), a pair with
  the transmitter's own reflectance, coherent; :func:`tp2_figures` reads RIN_OMA at the reflector's phases and keeps the worst.
- The external laser's own feedback is in its RIN: the OCI gives its RIN at its largest optical return loss (Table 2-6, note 3, a
  tolerance of -26 dB), so no light reflected to the laser is modelled.

With ``reflections=False`` the link is the one before the decision: no copies, the multipath penalty a loss.

**The receiver's search** (:func:`_search`), the loop out: every CTLE setting whose peaking is within ``ctle_peaking_max_db`` counted at
one stressed point, where the setting nearest -3 dB of DC gain counts the target, 2.4e-4 (the received power lowered by the plant's
attenuators, every lane's), each with the sampler at the peak of the link's small-signal pulse and the slicer's levels fitted
(:func:`~linkelf.system._designs.nrz_optical_reference._fit`), on the same symbols and noise (one seed); the setting with the fewest
errors kept, a tie to the lower peaking. Every count with the loop out holds the sampler's clock still (:func:`_still`: no frequency
offset, which with no loop would walk the instant off the eye). Then the loop: its lock and its detector's gain from the time
domain's S-curve with the loop open, the loop set to them.

**The receiver's clock** runs at the transmitter's rate in the design's counts (``rx_clock_offset_ppm`` 0, an assumption): a
locked second-order loop holds a drift with no static phase error, so the counts at one rate stand for a loop that has acquired the
frequency. The loop's integral starts at 0, so the proportional path takes a step of drift first, and a step near the loop's slew
bound (:class:`~linkelf.blocks.clock.base.LockModel`'s ``slew_ui_per_ui``, an upper estimate of its lock-in range) slips cycles
before the loop locks. The loop's coefficients are set to the detector's gain at the design's lock (its S-curve), so the bound
falls as that gain rises. With the design's default receiver the gain is about 4.5 per UI on 2.5D and 10.4 on 3D: the 4 MHz loop's
bound is 106 ppm on 2.5D and 60 ppm on 3D, the 8 MHz loop's 211 and 120 ppm. The profile's variants ``drift_50_ppm`` (the design's
loop) and ``drift_100_ppm_8_mhz`` (a loop of 8 MHz) run a drift, their counts after the pull-in (:data:`PULL_IN_UI`, 120,000 UI).
The
sampler's offset wraps modulo one UI, as a phase rotator's does: a loop that runs away slips whole cycles, each
counted in the run's loop report and warned of, and does not freeze at a clip.

**What the drift runs show** (the beside it, each variant at the design point and at the nominal sensitivity's power, on 2.5D and 3D):

- On 2.5D both drifts pull in with no slip: the 4 MHz loop locks a 50 ppm step in 18,100 to 18,600 UI, the 8 MHz loop a 100 ppm
  step in 11,400 to 11,500 UI.
- On 3D both drifts are past 0.8 of their bound. Each slips during the pull-in at the design power, one cycle at 50 ppm and two
  at 100 ppm, then locks, by 76,400 UI at most, 43,600 UI before the step at 120,000 UI.
- Every count after the pull-in matches the same point with no drift. At the sensitivity's power the counts are 152 and 147
  errors in 624,993 bits on 2.5D and 156 and 156 on 3D, against 150 and 149 with no drift.
- A slip during acquisition does not move the bit alignment: the sampler samples UI k within UI k as its offset wraps, so each
  decision stays paired with its own symbol, and a slip costs only the errors of the instants near the crossing. It
  does not stand for a slip in service.
- At the sensitivity's power the detector's gain falls to 0.78 of the design's on 2.5D (1.24 dB down) and 0.35 on 3D (6.37 dB
  down). The 4 MHz loop's bandwidth falls with it, to 3.3 and 1.85 MHz (peaking 1.5 and 2.7 dB). A sign detector's slew bound
  does not depend on its gain.

**A count at a lowered power** (:func:`count_lowered`; the sensitivity's trials through
:func:`_count_at_power`): the loop pulls in at the design power, then every lane's plant attenuator steps the power down within the
run (:class:`~linkelf.blocks.OpticalAttenuator`'s ``step_ui``) and the slicer's levels step with it at the same UI
(:class:`~linkelf.blocks.DecisionFeedback`'s ``levels_step_ui``),
and the count starts after the step, the reflections' round trip, the AC coupling's settling and 20,000 UI, and
the loop's settling at a quarter of its detector's gain (:func:`stepped`). The step comes after the pull-in: with a drift at
:data:`PULL_IN_UI` (120,000 UI) at least, or 20,000 UI after a lock a run at the design power showed (:func:`step_ui`), and a count
whose loop locked only at or after the step is refused. The loop keeps the design's coefficients: the detector's gain
falls with the eye's noise, so the loop's bandwidth falls at the lowered power (:func:`loop_at_power` measures it). A count whose
loop did not hold warns with its report (:func:`loop_said`). Before the decision, a count at a lowered power started from an empty integrator at
that power with the loop tuned at another, and the sampler's offset clipped at +-0.75 UI held a slipped phase: the 4 MHz loop's
50 ppm and the 8 MHz loop's 100 ppm then counted the same errors at the sensitivity's power, a pull-in that was the run's, not the
receiver's.

**The lanes' powers**: :func:`with_lane_powers` moves each named lane's received power at TP3 by its own plant
attenuator (past the attenuator's loss, by the lane's laser), the victim's lane ``""`` and the neighbours ``"a1_"`` to ``"a3_"`` (a
neighbour's ring on the victim's transmit bus carries the victim's light and is the victim's lane). The profile's
``aggressor_offset_db`` (0) puts every neighbour above the victim by its value; the variant ``unequal_lanes`` at 3 dB, the OCI's
largest difference between two lanes' received OMA in service.

**The stressed receiver test** (the OCI's own conditions only): the OCI's Table 2-4,
a stressed eye closure (SEC) of 3.4 dB and each aggressor at -3.2 dBm OMA, at TP3, the stressed receiver sensitivity read at BER
2.4e-4 on PRBS31 against Table 2-3's -6.2 dBm OMA. :func:`calibrate_srs_signal` makes the stressed signal, an NRZ source at the
OCI's least extinction ratio through a fourth-order Bessel-Thomson filter and Gaussian noise, its SEC (TDEC at TP3 through the
OCI's reference receiver, :func:`srs_sec`) set to 3.4 dB on the mean over :data:`SRS_SEEDS`, 2.5 dB of it from the filter
(``srs_isi_sec_db``, an assumption: the OCI states no share); :func:`mrm_cpo_nrz_srs_link` puts it on the victim's lane at TP3 with
the neighbours' own transmitters at the aggressor OMA and the design's receiver after; :func:`stressed_sensitivity` finds the
victim's OMA at 2.4e-4 as the sensitivity is found, bracketed by counts on both sides of the target, the victim's power stepped
down after the loop acquires at the SRS limit, and judges it by counts at the limit lengthened until they decide (``"met"``,
``"not met"`` or ``"inconclusive at this length"`` at 8,000,000 bits). The loop is the design's (its ``pd_gain`` the design point's,
as the record tool passes it; the stressed eye's own detector gain is measured and reported beside). The receiver is the design's
default (the CTLE and the DFE) with the current photodiode, ESD and TIA front end.

What IEEE 802.3's NRZ stressed receiver test (95.8.8) has and this one, the OCI's reading, does not add:

- no sinusoidal jitter: IEEE 95.8.8 adds it to the stressed signal; the OCI names none;
- no sinusoidal interference: IEEE 95.8.8 adds interferers to the stress; the OCI names none;
- no limiting amplifier: IEEE 95.8.8's stressed signal passes a limiter; the OCI names none;
- no final low-pass filter after the noise: IEEE 95.8.8 filters the stress last; here the noise is flat to ``srs_noise_band_hz``
  after the ISI filter and the SEC is measured through the OCI's reference receiver;
- no J2 or J4 targets: IEEE 95.8.8 states the stressed eye's jitter; the OCI states its SEC alone;
- the ISI share an assumption: IEEE 95.8.8's recipe sets the filter's closure first; the OCI states no share;
- the device under test's own transmitters idle during the count: the neighbours are the design's transmitters at the aggressor
  OMA, the victim's own transmit lanes do not run.

What it shows (the record above): on 2.5D the stressed sensitivity is -6.11 dBm OMA (-6.45 to -5.92), at the limit,
its counts at -6.2 dBm lengthened to 8,000,000 bits reading 2.26e-4 with the target still inside their interval: "inconclusive at
this length"; on 3D -10.28 dBm (-10.54 to -9.59), met by 4.08 dB. The stressed eye's detector gain is 0.76 of the design's on 2.5D
and 0.48 on 3D. The unstressed sensitivity's own verdict at the OCI's limit (max(-8.2, TDEC - 9.6) dBm, the crossing's TDEC):
not met on 2.5D (-7.46 dBm against -7.78; 5.4e-4 counted at the limit), met on 3D (-12.58 dBm against -8.2; 0 errors there).

**The clock, live and stated.** Live (the default): the loop runs. Stated (:func:`stated`): the sampler at a fixed phase, the live
run's mean, with the live run's measured phase RMS stated as its random jitter and no frequency offset, the pluggables' mode.

**The report** (:func:`_run`): the count at the design point (a closed-loop run of PRBS31, its errors, bits, ratio, 99 % interval
and statement), the verdict against 2.4e-4, the COM-style margin (the slicer's, at 1e-4), the lock and wander, and ``power``: the
levels in closed form at the ring, TP2, TP3 and the photodiode (:func:`mrm_cpo_nrz_power_budget`), ``rx`` the receiver's input,
TP3, so :func:`~linkelf.system.link_analysis.optical_sensitivity` gives the sensitivity there, the photodiode's beside it.

**What is not modelled**: the lock's dynamics (a static set point, its residual the corners); the transmit bus's passive parts
other than the neighbour rings (taken as the bus's loss); the neighbours' own light through the other rings (in the flat loss);
of the reflections, light reflected back through the ring and forward again (a double pass through the
modulator), the neighbours' own reflections (their beats with their own light land some 400 GHz from the victim's carrier, where the
drop ring rejects them), the reflections on the laser's path to the modulator (the source's -26 dB and the engine's input's: 0.5 %
of the power at most if coherent), copies of copies (of order R^2) and the dispersion of a copy's extra fiber; the host side, a
separate retimed link. Three rows are on by name and inert in a default run: ``ctle_circuit_noise`` and
``ctle_circuit_compression``, since the CTLE is at its system level (``ctle_topology`` None) with no circuit to draw noise or compress,
and the TIA's ``circuit_compression``, since its topology has no large-signal law (the TIA is linear at every power).
"""

from __future__ import annotations

import dataclasses
import math
import re
import time
import warnings
from typing import Mapping

import numpy as np

from linkelf.blocks import (AnalogDfe, AnalogFfe, Coupler, CwLaser, DecisionFeedback, DigitalCdr, DriverFfe, EsdNetwork, Link,
                            LumpedElectrode,
                            MicroRing, OpticalAttenuator, PamTransmitter, Photodetector, RationalFilter, ReflectionPair, Reflections,
                            RingFilter, RlgcLine, Sampler, SeriesImpedance, ShuntAdmittance, SingleModeFiber, SwitchingDriver, Tia,
                            TxPort, series_l, network_norton, shunt_c)
from linkelf.blocks.analog import Ctle, CtleOverloadWarning, CtleStage
from linkelf.blocks.transmitter import JitterDoubleCountWarning
from linkelf.blocks.base import Probe
from linkelf.blocks.linear import AcCoupling, SlowCorner
from linkelf.core.noise import jitter as NJ
from linkelf.engines._jitter_account import runs_already_tracked
from linkelf.core.operators import distributions as P
from linkelf.core.signal.ams.tap_dac import tap_dac
from linkelf.core.signal.dsp.cdr import loop_gains
from linkelf.core.signal.optical.field import SPEED_OF_LIGHT_M_S
from linkelf.core.signal.optical.microring import (ring_absorbed_fraction, ring_rates_from_q, ring_through_transmission)
from linkelf.core.types import Response, Stimulus, TimeBase
from linkelf.profiles.base import Profile, ProfileConflict
from linkelf.profiles import mrm_cpo_nrz as _M
from linkelf.profiles.mrm_cpo_nrz import CORNERS, els_rin_profile, mrm_cpo_nrz_profile, ring_input_w
from linkelf.system.config import ConfiguredLink, at_settings
from linkelf.system._designs import Builder
from linkelf.system._designs import _counted as C
from linkelf.system._designs import _devices
from linkelf.system._designs import pam4_pluggable as _P
from linkelf.system._designs._ctle import at_circuit_level
from linkelf.system._designs.nrz_optical_reference import _count as _shared_count
from linkelf.system._designs.nrz_optical_reference import (TRAIN_TIME_CONSTANTS, _fit, _ranked, _replaced, _small_signal_pulse,
                                                              _train_ui)
from linkelf.system._designs.nrz_reference import CDR, _at, _without_loop
from linkelf.system.run import SystemResult
from linkelf.warn import LinkElfWarning
from linkelf.core.signal.analog.tia_circuit import AmplifierBeyondProcessWarning

__all__: list[str] = []

#: the package's crossings (module notes): the interposer's, the hybrid bond's, and the records' own
INTEGRATIONS = ("2p5d", "3d", "recorded")
#: what each mixed-signal equalizer may be (no circuit level for them)
EQUALIZER_MODELS = ("off", "ideal", "system")
#: the TIA behind the crossing
TIA_BUILDS = ("codesigned", "rebuilt", "summed", "designed")
#: the photodiode's devices under a co-designed front end
PD_TOPOLOGIES = ("si_contacted_ge_pin", "lateral_ge_pin", "vertical_ge_pin", "fixed")
#: the anchored photodiode's capacitance corners (the photodiode survey of 2026-12-15)
PD_C_CORNERS = ("nominal", "low", "high")
#: the pads' ESD networks, by the profile's names
ESD_TOPOLOGIES = ("tcoil", "peaking", "distributed", "lumped")

#: the AC coupling's load, ohm
AC_LOAD_OHM = 50.0
#: the receiver search's stressed point: the extra optical loss at which the CTLE setting whose DC gain is nearest this counts the
#: target (module notes)
STRESS_REFERENCE_DB = -3.0
STRESS_RULE = ("the extra optical loss (every lane's plant attenuator) at which the CTLE setting whose DC gain is nearest -3 dB counts "
               "the target, 2.4e-4; every candidate's receiver solved there and its errors counted on the same symbols and noise, each "
               "run meant to be long enough that the best holds at least 100 errors")
#: the search's and the S-curve's seed (common to every candidate), the S-curve's offsets and its UIs read at each
_SEARCH_SEED = 11
_S_CURVE_OFFSETS, _S_CURVE_UI = tuple(np.round(np.linspace(-0.2, 0.2, 11), 6)), 20_000
#: the time domain's default run: symbols counted, and the symbols after the training before the count
_TD_SYMBOLS, _TD_AFTER_TRAINING = 2_000_000, 20_000
#: the plant's dispersion: None the fiber's own at the lane's wavelength, or the profile's two extremes
DISPERSIONS = (None, "min", "max")
#: the blocks of the light's path that the received power moves through (one per lane, the victim's first)
PLANT = "plant"


def _profile(profile, corner: str = "nominal") -> Profile:
    """The profile at a corner: its values with the corner's (:data:`~linkelf.profiles.mrm_cpo_nrz.CORNERS`) in their place."""
    p = mrm_cpo_nrz_profile() if profile is None else profile
    if corner not in CORNERS:
        raise ValueError(f"not a corner of the micro-ring design: {corner!r}; they are {sorted(CORNERS)}")
    change = CORNERS[corner]
    if not change:
        return p
    params = dict(p.parameters)
    for k, v in change.items():
        params[k] = dataclasses.replace(params[k], value=v, source=f"design: changed from the reference design (the {corner} corner)")
    return dataclasses.replace(p, parameters=params)


def _num(p: Profile, name: str) -> float:
    return float(p.value(name))


def _timebase(p: Profile, samples_per_ui: int | None = None) -> TimeBase:
    m = int(_num(p, "M")) if samples_per_ui is None else int(samples_per_ui)
    return TimeBase(ui_s=1.0 / (_num(p, "f_b") * 1e9), samples_per_ui=m)


def _hz(wavelength_nm: float) -> float:
    return SPEED_OF_LIGHT_M_S / (float(wavelength_nm) * 1e-9)


def _hz_per_pm(wavelength_nm: float) -> float:
    return SPEED_OF_LIGHT_M_S / (float(wavelength_nm) * 1e-9) ** 2 * 1e-12


def _wavelengths(p: Profile) -> tuple[float, tuple]:
    """The victim's wavelength and the group's others, nm."""
    own = _num(p, "els_wavelength_nm")
    others = tuple(float(w) for w in p.value("group_wavelengths_nm") if not math.isclose(float(w), own, abs_tol=1e-9))
    return own, others


# ------------------------------------------------------------------ the ring's operating point, in closed form

def ring_operating_point(profile: Profile | None = None, wavelength_nm: float | None = None) -> dict:
    """The ring's static operating point in closed form (module notes): its rates from the loaded and intrinsic Q, the resonance at the
    bias, the two levels' moves on the abrupt junction's law, their through transmissions and the absorbed fraction.

    Returns
    -------
    dict
        ``resonance_hz`` (the laser's carrier), ``half_width_hz`` (f / (2 Q_L)), ``extinction_ratio_db`` (the notch's depth from
        Q_L and Q_i), ``rates`` (at the resonance's frequency at 0 V, as the block reads its Q), ``slope_hz_per_v`` (the shift's slope at the bias, negative: red with reverse bias),
        ``detuning_bias_hz`` (f_res - f_laser at the bias, hot, with the lock's residual), ``detuning_zero_hz`` (at 0 V, the block's
        ``detuning_hz``), ``junction_v`` (the two levels' reverse voltages), ``offsets_hz`` (their moves from the bias),
        ``transmission`` (|t|^2 of each level, low first), ``absorbed`` (the mean absorbed fraction of the bus's power),
        ``ring_input_w``, ``mean_absorbed_w``, ``levels_w`` (the light past the ring, W).

    Examples
    --------
    >>> o = ring_operating_point()
    >>> round(o["extinction_ratio_db"], 4), round(o["half_width_hz"] / 1e9, 3), round(o["detuning_bias_hz"] / o["half_width_hz"], 6)
    (19.0849, 28.6, -0.6)
    """
    p = mrm_cpo_nrz_profile() if profile is None else profile
    lam = _num(p, "els_wavelength_nm") if wavelength_nm is None else float(wavelength_nm)
    f0 = _hz(lam)
    q_l, q_i = _num(p, "ring_q_loaded"), _num(p, "ring_q_intrinsic")
    depth = abs(2.0 * q_l / q_i - 1.0)
    if not 0.0 < depth < 1.0:
        raise ProfileConflict(f"{p.name}: ring_q_loaded {q_l:g} and ring_q_intrinsic {q_i:g} give no ring (Q_L below Q_i, and not at "
                              "critical coupling)")
    er = float(-20.0 * math.log10(depth))
    w = f0 / (2.0 * q_l)
    slope = -_num(p, "ring_shift_pm_per_v") * _hz_per_pm(lam)
    bias, vbi = _num(p, "ring_bias_v"), _num(p, "ring_built_in_v")
    coord = lambda v: 2.0 * np.sqrt(vbi + bias) * (np.sqrt(vbi + np.asarray(v, dtype=float)) - np.sqrt(vbi + bias))   # noqa: E731
    d_bias = -_num(p, "ring_detuning_hw") * w - _num(p, "lock_offset_pm") * _hz_per_pm(lam)
    # the rates at the resonance's own frequency at 0 V, as the block reads its Q (the half-width above is the laser's: 1e-4 apart)
    rates = ring_rates_from_q(q_l, er, f0 + float(d_bias + slope * coord(0.0)), coupling=str(p.value("ring_coupling")))
    swing = _num(p, "driver_swing_vpp")
    v = bias + np.array([-0.5, 0.5]) * swing
    if v[0] < -vbi:
        raise ProfileConflict(f"{p.name}: the drive takes the junction {v[0]:g} V reverse, past its built-in voltage forward")
    off = slope * coord(v)
    q = _num(p, "ring_loss_shift_ratio")
    t = np.abs(ring_through_transmission(d_bias + off, rates, loss_per_s=rates.loss_per_s + q * 2 * np.pi * off)) ** 2
    a = float(ring_absorbed_fraction(d_bias, rates, level_offsets_hz=tuple(off), loss_shift_ratio=q))
    p_in = ring_input_w(p)
    return {"resonance_hz": f0, "half_width_hz": w, "extinction_ratio_db": er, "rates": rates, "slope_hz_per_v": slope,
            "detuning_bias_hz": float(d_bias), "detuning_zero_hz": float(d_bias + slope * coord(0.0)), "junction_v": tuple(v),
            "offsets_hz": tuple(float(x) for x in off), "transmission": tuple(float(x) for x in t), "absorbed": a,
            "ring_input_w": p_in, "mean_absorbed_w": p_in * a, "levels_w": tuple(float(p_in * x) for x in t)}


def _losses(p: Profile, *, reflections: bool = True) -> dict:
    """The light's losses past the ring, dB: to TP2, the plant to TP3, and the receiver to the photodiode with the drop ring's peak;
    the plant's multipath penalty a loss only where the link holds no reflections."""
    from linkelf.profiles.mrm_cpo_nrz import demux_drop_loss_db

    tx = sum(_num(p, k) for k in ("tx_bus_loss_db", "bidi_tx_loss_db", "out_coupler_loss_db", "tx_pigtail_loss_db"))
    plant = _num(p, "plant_loss_db") + (0.0 if reflections else _num(p, "mpi_penalty_db"))
    rx_in = sum(_num(p, k) for k in ("rx_pigtail_loss_db", "in_coupler_loss_db", "psr_loss_db", "bidi_rx_loss_db"))
    return {"tx_db": tx, "plant_db": plant, "rx_in_db": rx_in, "drop_db": demux_drop_loss_db(p), "rx_waveguide_db": _num(p, "rx_waveguide_loss_db")}


def mrm_cpo_nrz_power_budget(profile: Profile | None = None, *, reflections: bool = True) -> dict:
    """The design's levels in closed form (module notes): the ring's two levels (:func:`ring_operating_point`), then each loss, at
    TP2, TP3 and the photodiode, with the photocurrents; ``reflections``, the link's (the plant's multipath penalty a
    loss only without them).

    Returns
    -------
    dict
        ``ring``: the operating point; ``loss_db``: the losses; per point ``ring_out``, ``tp2``, ``tp3``, ``pd``: ``*_w`` (the two
        levels, low first), ``*_avg_dbm``, ``*_oma_dbm``; ``extinction_ratio_db``; ``rx_avg_dbm`` and ``rx_oma_dbm`` the receiver's
        input, TP3's; ``current_a`` the photocurrents of the two levels with the dark current.

    Examples
    --------
    At TP2 the OMA is 0.21 dB above the -3.92 dBm of a ring whose loss is held fixed (q 0); the average is the same:

    >>> b = mrm_cpo_nrz_power_budget()
    >>> round(b["tp2_oma_dbm"], 2), round(b["tp2_avg_dbm"], 2), round(b["tp3_oma_dbm"], 2), round(b["loss_db"]["tx_db"], 2)
    (-3.71, -3.38, -6.21, 2.8)
    >>> round(mrm_cpo_nrz_power_budget(reflections=False)["tp3_oma_dbm"], 2)          # the multipath penalty a loss
    -6.41
    >>> round(mrm_cpo_nrz_power_budget(mrm_cpo_nrz_profile(ring_loss_shift_ratio=0.0))["tp2_oma_dbm"], 2)
    -3.92
    """
    p = mrm_cpo_nrz_profile() if profile is None else profile
    o = ring_operating_point(p)
    loss = _losses(p, reflections=reflections)
    out = {"ring": o, "loss_db": loss, "extinction_ratio_db": float(10 * np.log10(o["transmission"][1] / o["transmission"][0]))}
    w = np.asarray(o["levels_w"])
    for name, db in (("ring_out", 0.0), ("tp2", loss["tx_db"]), ("tp3", loss["plant_db"]),
                     ("pd", loss["rx_in_db"] + loss["drop_db"] + loss["rx_waveguide_db"])):
        w = w * 10.0 ** (-db / 10.0)
        out[f"{name}_w"] = w
        out[f"{name}_avg_dbm"] = float(10 * np.log10(w.mean() * 1e3))
        out[f"{name}_oma_dbm"] = float(10 * np.log10((w[1] - w[0]) * 1e3))
    out["rx_avg_dbm"], out["rx_oma_dbm"] = out["tp3_avg_dbm"], out["tp3_oma_dbm"]
    out["current_a"] = _num(p, "pd_responsivity_a_per_w") * out["pd_w"] + _num(p, "pd_dark_current_a")
    return out


# ------------------------------------------------------------------ the blocks

def _laser_feed(p: Profile, tb: TimeBase, prefix: str, wavelength_nm: float, *, noise: bool = True) -> list:
    """The external laser source of one wavelength and its path to the ring (the profile's 11.72 dB)."""
    ways = _num(p, "split_ways")
    laser = CwLaser(f"{prefix}els", tb, power_dbm=_num(p, "els_power_dbm"), wavelength_nm=float(wavelength_nm),
                    linewidth_hz=_num(p, "els_linewidth_hz"), rin_db_per_hz=els_rin_profile(p))
    return [laser if noise else laser.quiet(),
            Coupler(f"{prefix}els_patch", loss_db=_num(p, "pmf_loss_db") + _num(p, "laser_coupler_loss_db") + _num(p, "per_loss_db")),
            Coupler(f"{prefix}els_split", loss_db=10.0 * math.log10(ways) + _num(p, "split_excess_db")),
            Coupler(f"{prefix}els_route", loss_db=_num(p, "route_in_loss_db") + _num(p, "els_attenuation_db"))]


def _electrode(p: Profile, name: str, *, half: bool = False) -> LumpedElectrode:
    """The ring's junction; ``half``, a push-pull drive's half-circuit per leg: R_j / 2 and 2 C_j, so the two legs in
    series hold the junction, R_j and C_j, and its pole R_j C_j is the same."""
    k = 0.5 if half else 1.0
    return LumpedElectrode(name, r_series_ohm=k * _num(p, "junction_r_ohm"), c_junction_f=_num(p, "junction_c_f") / k)


def _choice(p: Profile, name: str, allowed: tuple, default: str) -> str:
    v = p.value(name) if name in p.parameters else default
    if v not in allowed:
        raise ProfileConflict(f"{p.name}: {name} is one of {allowed}, not {v!r}")
    return str(v)


def _integration(p: Profile) -> str:
    """The profile's ``integration`` (module notes); the S-parameter files are the recorded crossing's pieces, refused beside another."""
    kind = _choice(p, "integration", INTEGRATIONS, "recorded")
    if kind != "recorded":
        given = [k for k in ("tx_pad", "tx_bond", "pd_bond") if _P._files(p, k) is not None]
        if given:
            raise ProfileConflict(f"{p.name}: the files of {given} are the recorded crossing's pieces; integration {kind!r} builds its "
                                  "own crossing from its rows")
    return kind


def equalizer_models(p: Profile) -> dict:
    """The three mixed-signal equalizers' models, ``{"tx_ffe", "rx_ffe", "rx_dfe"}`` each ``"off"``, ``"ideal"`` or ``"system"``,
    checked: ``"circuit"`` is refused, and the DFE's model and its tap count agree (none is the slicer
    alone, ``"off"``, unless the model is ``"system"``, which needs a tap; ``"off"`` with taps is refused)."""
    out = {}
    for key in ("tx_ffe", "rx_ffe", "rx_dfe"):
        v = p.value(f"{key}_model") if f"{key}_model" in p.parameters else ("ideal" if key == "rx_dfe" else "off")
        if v == "circuit":
            raise ProfileConflict(f"{p.name}: {key}_model 'circuit': no circuit is modelled for the mixed-signal equalizers ("
                                  "their system level only; the TIA and the CTLE carry the circuits)")
        if v not in EQUALIZER_MODELS:
            raise ProfileConflict(f"{p.name}: {key}_model is one of {EQUALIZER_MODELS}, not {v!r}")
        out[key] = str(v)
    n = int(_num(p, "dfe_taps"))
    if (out["rx_dfe"] == "off" and n) or (out["rx_dfe"] == "system" and not n):
        raise ProfileConflict(f"{p.name}: rx_dfe_model {out['rx_dfe']!r} with dfe_taps {n}: an analog DFE needs a tap, and a DFE "
                              "that is off has none")
    if not n:
        out["rx_dfe"] = "off"
    return out


def _bump(p: Profile, name: str) -> SeriesImpedance:
    """A microbump's series part, its resistance and inductance, one leg's."""
    return SeriesImpedance(name, r_ohm=_num(p, "ubump_r_ohm"), l_h=_num(p, "ubump_l_h"), per_leg=True)


def _rx_num(p: Profile, name: str) -> float:
    """The receive crossing's own row for the shared row ``name`` (``rx_<name>``, the receive line's, so the transmit
    line keeps ``name``); where the profile holds none, or it is None, the shared row."""
    v = p.value("rx_" + name) if "rx_" + name in p.parameters else None
    return _num(p, name) if v is None else float(v)


def _rdl(p: Profile, name: str, length_mm: float | None = None, *, receive: bool = False) -> RlgcLine:
    """The interposer's redistribution line, distributed, one leg's, ``length_mm`` long (None: ``rdl_length_mm``);
    ``receive``, the receive crossing's line, each per-length row its ``rx_rdl_`` row where it gives one (:func:`_rx_num`, line H1), the loss tangent the oxide's, shared."""
    num = (lambda k: _rx_num(p, k)) if receive else (lambda k: _num(p, k))
    length = num("rdl_length_mm") if length_mm is None else float(length_mm)
    return RlgcLine(name, length, num("rdl_r_dc_ohm_per_mm"), num("rdl_l_h_per_mm"), num("rdl_c_f_per_mm"),
                    skin_corner_hz=num("rdl_skin_corner_hz"), tan_delta=_num(p, "rdl_tan_delta"), per_leg=True)


#: the on-chip traces' corners (``rx_trace_corner``): each length's row suffix, and the law's rows
TRACE_CORNERS = {"nominal": ("", ("trace_c_f_per_mm", "trace_l_h_per_mm", "trace_r_dc_ohm_per_mm")),
                 "low": ("_min", ("trace_c_min_f_per_mm", "trace_l_max_h_per_mm", "trace_r_dc_max_ohm_per_mm")),
                 "high": ("_max", ("trace_c_max_f_per_mm", "trace_l_min_h_per_mm", "trace_r_dc_min_ohm_per_mm"))}
#: the receive crossing's two on-chip traces, each block's name and its die's length row's stem
RX_TRACES = (("rx_pic_trace", "pic_trace"), ("rx_eic_trace", "eic_trace"))


def rx_trace_rows(profile: Profile | None = None) -> dict:
    """The receive crossing's on-chip traces at the profile's ``rx_trace_corner`` (module notes), by block name: each
    trace's length row and its value, m, and the law's rows and values, ``{name: {"length_row", "length_m", "c_row", "c_f_per_mm",
    "l_row", "l_h_per_mm", "r_row", "r_dc_ohm_per_mm"}}``; empty under the ``"recorded"`` crossing, which holds none. A profile with no
    trace rows holds no traces (the crossing before the decision).

    Examples
    --------
    >>> t = rx_trace_rows(mrm_cpo_nrz_profile(integration="2p5d"))
    >>> [(n, v["length_row"], round(v["length_m"] * 1e6, 1)) for n, v in t.items()]
    [('rx_pic_trace', 'pic_trace_2p5d_m', 50.0), ('rx_eic_trace', 'eic_trace_2p5d_m', 50.0)]
    >>> t = rx_trace_rows(mrm_cpo_nrz_profile(integration="3d", rx_trace_corner="high"))
    >>> [(v["length_row"], v["c_row"]) for v in t.values()]
    [('pic_trace_3d_max_m', 'trace_c_max_f_per_mm'), ('eic_trace_3d_max_m', 'trace_c_max_f_per_mm')]
    """
    p = _profile(profile)
    kind = _integration(p)
    if kind == "recorded" or "rx_trace_corner" not in p.parameters:
        return {}
    corner = _choice(p, "rx_trace_corner", tuple(TRACE_CORNERS), "nominal")
    suffix, (c_row, l_row, r_row) = TRACE_CORNERS[corner]
    out = {}
    for name, stem in RX_TRACES:
        row = f"{stem}_{kind}{suffix}_m"
        out[name] = {"length_row": row, "length_m": _num(p, row), "c_row": c_row, "c_f_per_mm": _num(p, c_row), "l_row": l_row,
                     "l_h_per_mm": _num(p, l_row), "r_row": r_row, "r_dc_ohm_per_mm": _num(p, r_row)}
    return out


def _traces(p: Profile) -> dict:
    """The receive crossing's on-chip traces as blocks: each a distributed line (:class:`~linkelf.blocks.RlgcLine`,
    one leg's) of :func:`rx_trace_rows`' length and law, the skin corner ``trace_skin_corner_hz`` and the loss tangent
    ``trace_tan_delta``; a trace of length 0 is no block, so the crossing is the one without it to the bit."""
    out = {}
    for name, t in rx_trace_rows(p).items():
        if t["length_m"] < 0:
            raise ProfileConflict(f"{p.name}: {t['length_row']} is a trace's length, 0 or more, not {t['length_m']!r}")
        if t["length_m"] > 0:
            out[name] = RlgcLine(name, t["length_m"] * 1e3, t["r_dc_ohm_per_mm"], t["l_h_per_mm"], t["c_f_per_mm"],
                                 skin_corner_hz=_num(p, "trace_skin_corner_hz"), tan_delta=_num(p, "trace_tan_delta"), per_leg=True)
    return out


def _esd(p: Profile, side: str, name: str, *, c_esd_f: float, c_pad_f: float, termination_ohm: float, c_core_f: float = 0.0,
         damping: float | None = None) -> EsdNetwork:
    """A pad's ESD network (module notes), one leg's: ``side`` ``"tx"`` (its core, the driver, at port 1) or ``"rx"``
    (the TIA at port 2), its topology the profile's ``<side>_esd_topology``, its damping ``damping`` (None: the row
    ``esd_damping``; a transmit T-coil co-optimized with its driver its own)."""
    topology = _choice(p, f"{side}_esd_topology", ESD_TOPOLOGIES, "tcoil")
    device = {} if topology == "lumped" else {"coil_q": _num(p, "esd_coil_q"), "coil_q_f_hz": _num(p, "esd_coil_q_f_hz")}
    return EsdNetwork(name, c_esd_f, termination_ohm, c_pad_f=c_pad_f, c_core_f=c_core_f, topology=topology,
                      damping=_num(p, "esd_damping") if damping is None else float(damping), sections=int(_num(p, "esd_sections")),
                      device=device, core_port=1 if side == "tx" else 2)


def _tx_termination(p: Profile) -> tuple:
    """``(termination_ohm, c_core_f)`` or ``(termination_ohm, c_core_f, damping)``: what the transmit pad's ESD network is designed
    against (module notes): at the system level the stated ``driver_ohm`` and no core capacitance; with the driver as its circuit a
    bridged T-coil's three design inputs as co-optimized with it (:func:`_tx_cooptimize`), another network with coils the
    circuit's output resistance and its drains' capacitance at their fixed point (:func:`driver_circuit`): the termination the
    circuit was sized behind, so the link's section is that load to the bit; behind a lumped clamp, which no termination moves, the
    stated ``driver_ohm`` (the network as it was to the bit)."""
    if _choice(p, "tx_esd_topology", ESD_TOPOLOGIES, "tcoil") == "lumped" or driver_circuit(p) is None:
        return _num(p, "driver_ohm"), 0.0
    return _driver_termination(p)


def _section(p: Profile, prefix: str, termination: tuple | None = None) -> list:
    """The pieces from the driver to the junction, one leg's (a single-ended drive), by the profile's ``integration`` (module
    notes): ``"recorded"`` the pad's and the bond's capacitance, then the bond's inductance, each its files where the profile gives
    them; ``"2p5d"`` the electronic die's ESD network with its pad (:func:`_esd`), a microbump, its landing pad, the redistribution line, the other
    landing pad and microbump, the photonic die's pad; ``"3d"`` the ESD and pad, the hybrid bond, the bond's and the other pad's
    capacitance. ``termination``, ``(termination_ohm, c_core_f)`` the transmit pad's network is designed against, or with a third
    value its damping (None there: ``esd_damping``) (None: :func:`_tx_termination`, the driver's)."""
    kind = _integration(p)
    if kind == "recorded":
        pad, bond = _P._files(p, "tx_pad"), _P._files(p, "tx_bond")
        return [ShuntAdmittance(f"{prefix}tx_pad", sparams=pad, per_leg=True) if pad is not None
                else shunt_c(f"{prefix}tx_pad", _num(p, "pad_c_f") + _num(p, "bond_c_f"), per_leg=True),
                SeriesImpedance(f"{prefix}tx_bond", sparams=bond, per_leg=True) if bond is not None
                else series_l(f"{prefix}tx_bond", _num(p, "bond_l_h"), per_leg=True)]
    term = _tx_termination(p) if termination is None else termination
    r_term, c_core = float(term[0]), float(term[1])
    zeta = float(term[2]) if len(term) > 2 and term[2] is not None else None
    if kind == "2p5d":
        land = _num(p, "ubump_c_f")
        return [_esd(p, "tx", f"{prefix}tx_eic", c_esd_f=_num(p, "eic_esd_c_f"), c_pad_f=_num(p, "eic_pad_c_f"),
                     termination_ohm=r_term, c_core_f=c_core, damping=zeta), _bump(p, f"{prefix}tx_bump_e"),
                shunt_c(f"{prefix}tx_land_e", land, per_leg=True), _rdl(p, f"{prefix}tx_rdl"), shunt_c(f"{prefix}tx_land_p", land, per_leg=True),
                _bump(p, f"{prefix}tx_bump_p"), shunt_c(f"{prefix}tx_pic_pad", _num(p, "pic_pad_c_f"), per_leg=True)]
    if kind == "3d":
        pad = _num(p, "hb_pad_c_f")
        return [_esd(p, "tx", f"{prefix}tx_eic", c_esd_f=_num(p, "hb_esd_c_f"), c_pad_f=pad, termination_ohm=r_term, c_core_f=c_core,
                     damping=zeta),
                series_l(f"{prefix}tx_bond", _num(p, "hb_bond_l_h"), per_leg=True),
                shunt_c(f"{prefix}tx_pic", _num(p, "hb_bond_c_f") + pad, per_leg=True)]


#: the resistance a receive crossing's ESD network is designed against where only its capacitance is read (its shunt capacitance
#: holds no resistance): a stand-in, so that a count of the node's capacitance reads no row it does not use (the rows
#: ``rx_front_rows`` records)
_CAPACITANCE_ONLY_OHM = 50.0


def _rx_crossing(p: Profile, termination_ohm: float | None = None) -> list:
    """The pieces from the photodiode's port to the TIA's pin, one leg's (module notes): ``"recorded"`` the bond's inductance (its
    files where given); ``"2p5d"`` the photonic die's trace and pad, a microbump, its landing pad, the redistribution line, the other
    landing pad and microbump, the electronic die's ESD and its trace to the TIA; ``"3d"`` the photonic trace and pad, the hybrid bond,
    the bond's capacitance and the ESD, and the electronic trace. The receive line takes its own rows where the profile gives them
    (:func:`_rx_num`, the ``rx_rdl_`` rows); the bump and the clamp are the transmit crossing's; the
    traces are distributed lines (:func:`_traces`), none where its length is 0. The TIA's own input capacitance (``tia_c_in_f``)
    holds its pad, so no second pad is added at its end (each capacitance once). The ESD network (:func:`_esd`) is
    designed against ``termination_ohm``, the TIA's input resistance (None: :data:`_CAPACITANCE_ONLY_OHM`, a stand-in where only the
    network's capacitance is read, which no resistance moves, so no row is read for it)."""
    kind = _integration(p)
    r_term = _CAPACITANCE_ONLY_OHM if termination_ohm is None else float(termination_ohm)
    if kind in ("2p5d", "3d"):
        tr = _traces(p)
        pic, eic = [tr[n] for n in ("rx_pic_trace",) if n in tr], [tr[n] for n in ("rx_eic_trace",) if n in tr]
    if kind == "2p5d":
        land = _num(p, "ubump_c_f")
        return [*pic, shunt_c("rx_pic_pad", _num(p, "pic_pad_c_f"), per_leg=True), _bump(p, "rx_bump_p"),
                shunt_c("rx_land_p", land, per_leg=True), _rdl(p, "rx_rdl", receive=True), shunt_c("rx_land_e", land, per_leg=True),
                _bump(p, "rx_bump_e"), _esd(p, "rx", "rx_esd", c_esd_f=_num(p, "eic_esd_c_f"), c_pad_f=0.0, termination_ohm=r_term,
                                            c_core_f=_num(p, "tia_c_in_f")), *eic]
    if kind == "3d":
        return [*pic, shunt_c("rx_pic", _num(p, "hb_pad_c_f"), per_leg=True), series_l("rx_bond", _num(p, "hb_bond_l_h"), per_leg=True),
                _esd(p, "rx", "rx_eic", c_esd_f=_num(p, "hb_esd_c_f"), c_pad_f=_num(p, "hb_bond_c_f"), termination_ohm=r_term,
                     c_core_f=_num(p, "tia_c_in_f")), *eic]
    bond = _P._files(p, "pd_bond")
    return [SeriesImpedance("pd_bond", sparams=bond, per_leg=True) if bond is not None
            else series_l("pd_bond", _num(p, "pd_bond_l_h"), per_leg=True)]


def rx_node_capacitance(profile: Profile | None = None) -> dict:
    """The capacitance at the TIA's summing node lumped, F, each counted once: the photodiode's own, the crossing's
    shunt parts (an ESD network's clamp and pad) and its line's C' times its length, and the TIA's input with its pad; ``source_f``
    the photodiode and the crossing, ``total_f`` with the TIA's input. It is the load's low-frequency limit only: the
    line is distributed, so the load the TIA's pin sees rises with frequency to the crossing's first resonance
    (:func:`rx_pin_load`, the network's Im Y_s / omega). It is the loading of the ``"summed"`` build, today's design derived
    against this lumped figure; the other builds are solved on the exact network.

    Examples
    --------
    At the published 2.5D packages' rows with the two traces:

    >>> c = rx_node_capacitance()
    >>> round(c["source_f"] * 1e15, 2), round(c["total_f"] * 1e15, 2)
    (117.45, 137.45)
    >>> round(rx_node_capacitance(mrm_cpo_nrz_profile(integration="3d"))["total_f"] * 1e15, 2)
    42.6
    """
    p = _profile(profile)
    kind = _integration(p)
    pd = _num(p, "pd_port_c_f") if kind == "recorded" else _num(p, "pd_c_f")
    crossing = 0.0
    for b in _rx_crossing(p):
        if isinstance(b, ShuntAdmittance):
            crossing += float(b.c_f)
        elif isinstance(b, EsdNetwork):
            crossing += float(b.shunt_capacitance_f)
        elif isinstance(b, RlgcLine):
            crossing += float(b.c_f_per_mm) * float(b.length_mm)
    tia = _num(p, "tia_c_in_f")
    return {"integration": kind, "photodiode_f": pd, "crossing_f": crossing, "tia_input_f": tia, "source_f": pd + crossing,
            "total_f": pd + crossing + tia}


#: the frequencies :func:`rx_pin_load` reads the load at besides its first resonance, Hz: a low-frequency point (the DC limit, where
#: the photodiode's shunt resistance still holds Re Y_s), 10 GHz and the NRZ link's Nyquist frequency
PIN_LOAD_F_HZ = (1e6, 10e9, 26.5625e9)


def rx_pin_load(profile: Profile | None = None, front: Mapping | None = None, *, f_hz=PIN_LOAD_F_HZ, f_max_hz: float = 200e9) -> dict:
    """The load the TIA's pin sees from the network before it: the photodiode's port and the crossing reduced to
    their Norton equivalent at each frequency (:func:`~linkelf.blocks.network.network_norton`, each piece by its own two-port, the
    line distributed), read as an effective capacitance C_eff(f) = Im Y_s(f) / omega and a conductance Re Y_s(f), with the current
    gain H(f) from the photodiode's current, at ``f_hz`` and at the crossing's first resonance (the lowest frequency up to
    ``f_max_hz`` where Im Y_s changes sign: falling, a series resonance, |Y_s| near its largest; rising, a parallel one, near its
    least). The front end is
    the build's own (``tia_build``; ``front``: a realized co-designed front end, :func:`rx_front_at_values`); ``ledger_f``, the node
    ledger's lumped sum (:func:`rx_node_ledger`), is the load's low-frequency limit.

    Returns
    -------
    dict
        ``f_hz``, ``c_eff_f``, ``g_s_s`` (Re Y_s), ``h`` (complex), each per frequency; ``resonance_hz``, ``resonance_kind``
        (``"series"`` or ``"parallel"``, None where there is none up to ``f_max_hz``), ``resonance_y_s``, ``resonance_h``;
        ``ledger_f`` (the photodiode and the crossing, the TIA's input apart).

    Examples
    --------
    The 2.5D crossing with the photodiode by its figures (15 fF) and a lumped clamp: 117.45 fF at DC, rising with frequency:

    >>> ld = rx_pin_load(mrm_cpo_nrz_profile(integration="2p5d", tia_build="rebuilt", rx_esd_topology="lumped", pd_topology="fixed"))
    >>> [round(c * 1e15, 1) for c in ld["c_eff_f"]], round(ld["resonance_hz"] / 1e9, 1), ld["resonance_kind"]
    ([117.4, 121.7, 158.1], 47.1, 'series')
    """
    from scipy.optimize import brentq

    from linkelf.blocks.network import network_norton

    p = _profile(profile)
    tb = _timebase(p)
    if front is not None:
        pd_blocks, crossing = front["pd_blocks"], front["crossing"]
    else:
        pd_blocks = _photodiode(p, tb)
        with warnings.catch_warnings():        # the crossing is read, not the TIA the build would warn of
            warnings.simplefilter("ignore", AmplifierBeyondProcessWarning)
            crossing = _rx_front(p, tb)[0]
    node = network_norton([*pd_blocks[2:], *crossing], pd_blocks[1])
    f = np.asarray(f_hz, dtype=float)
    nn = node.norton(f)
    out = {"f_hz": f.tolist(), "c_eff_f": (nn.y_s.imag / (2 * np.pi * f)).tolist(), "g_s_s": nn.y_s.real.tolist(),
           "h": [complex(x) for x in nn.h]}
    grid = np.geomspace(1e9, float(f_max_hz), 4001)
    im = node.norton(grid).y_s.imag
    flip = np.flatnonzero(np.sign(im[1:]) != np.sign(im[:-1]))
    out.update(resonance_hz=None, resonance_kind=None, resonance_y_s=None, resonance_h=None)
    if len(flip):
        k = int(flip[0])
        f_r = float(brentq(lambda x: float(np.sign(node.norton(np.array([x])).y_s.imag[0])), grid[k], grid[k + 1], xtol=1e3))
        near = node.norton(np.array([f_r]))
        # falling through 0, the capacitive load turning inductive: a series resonance (Y_s at its largest, damped by the loss);
        # rising, a parallel one
        out.update(resonance_hz=f_r, resonance_kind="series" if im[k] > 0 else "parallel", resonance_y_s=complex(near.y_s[0]),
                   resonance_h=complex(near.h[0]))
    led = rx_node_ledger(p, front)
    out["ledger_f"] = float(led["source_f"])
    return out


def rx_node_ledger(profile: Profile | None = None, front: Mapping | None = None) -> dict:
    """Every capacitance at the TIA's node, each once, by part, F, its low-frequency limit (the line is distributed,
    its load at the pin rising with frequency; :func:`rx_pin_load` gives it) (a waveguide photodiode's node is
    pad-limited): the photodiode's junction and its contacts (``pd_f``, its figure ``pd_c_f``, where it is ``"fixed"`` or the TIA's
    build is not ``"codesigned"``, which take the photodiode by its figures), each piece
    of the crossing by name (the pads and lands, the line's C' times its length, an ESD network's clamp and pad; a bump or bond in
    series, 0), and the TIA's input, its pad and its devices' gate. ``front``: a realized front end
    (:func:`rx_front_at_values`, :func:`rx_front_codesign`), whose photodiode, ESD network and TIA it counts; else the profile's
    rows. ``parts`` in signal order, ``source_f`` all but the TIA's, ``total_f`` with it.

    Examples
    --------
    >>> led = rx_node_ledger(mrm_cpo_nrz_profile(integration="3d", tia_build="rebuilt"))
    >>> list(led["parts"])
    ['pd_f', 'rx_pic_trace', 'rx_pic', 'rx_bond', 'rx_eic_clamp', 'rx_eic_pad', 'rx_eic_trace', 'tia_input_f']
    >>> [round(v * 1e15, 2) for v in led["parts"].values()]
    [15.0, 0.75, 1.0, 0.0, 5.0, 0.1, 0.75, 20.0]
    """
    p = _profile(profile)
    parts: dict = {}
    codesigned = _integration(p) != "recorded" and _choice(p, "tia_build", TIA_BUILDS, "codesigned") == "codesigned"
    device = front.get("pd_device") if front is not None else (_pd_seed(p, _timebase(p)) if codesigned else None)
    if device is None:
        parts["pd_f"] = _num(p, "pd_port_c_f") if _integration(p) == "recorded" else _num(p, "pd_c_f")
    else:
        parts["pd_junction_f"] = float(device.c_junction_f)
        parts["pd_contact_f"] = float(device.c_contact_f)
    front_values = dict((front or {}).get("values") or {})
    for b in _rx_crossing(p):
        if isinstance(b, ShuntAdmittance):
            parts[b.name] = float(b.c_f)
        elif isinstance(b, RlgcLine):
            ln = _line_at(p, b, front_values.get(b.name) or {})
            parts[b.name] = float(ln.c_f_per_mm) * float(ln.length_mm)
        elif isinstance(b, EsdNetwork):
            e = _esd_at(b, front_values.get(b.name) or {})
            parts[b.name + "_clamp"] = float(e.c_esd_f)
            parts[b.name + "_pad"] = float(e.c_pad_f)
        else:
            parts[b.name] = 0.0
    tia = (front or {}).get("tia") or {}
    if tia.get("c_tia_f"):
        parts["tia_pad_f"] = float(tia["c_tia_f"]) - float(tia["c_gg_f"])
        parts["tia_gate_f"] = float(tia["c_gg_f"])
    else:
        parts["tia_input_f"] = _num(p, "tia_c_in_f")
    tia_keys = ("tia_pad_f", "tia_gate_f", "tia_input_f")
    source = sum(v for k, v in parts.items() if k not in tia_keys)
    return {"integration": _integration(p), "parts": parts, "source_f": source, "total_f": sum(parts.values())}


def _photodiode(p: Profile, tb: TimeBase) -> list:
    """The photodiode and its port. Under the recorded crossing, its port carries ``pd_port_c_f`` (its bond and pad
    in it); under another, ``pd_c_f``, its own, the crossing giving the rest, and its transit term the one ``pd_bandwidth_hz`` gives
    with ``pd_port_c_f`` (the diode is the same diode). Under a co-designed front end the device of ``pd_topology``:
    at its rows where its geometry is held (``pd_geometry_free`` False), else at the receive group's solved values."""
    if _integration(p) != "recorded" and _choice(p, "tia_build", TIA_BUILDS, "codesigned") == "codesigned":
        device = _pd_seed(p, tb)
        if device is None or not bool(p.value("pd_geometry_free")):
            return _pd_blocks(p, tb, device)
        return _codesigned_blocks(p, tb)["pd"]
    return _fixed_photodiode(p, tb)


def _fixed_photodiode(p: Profile, tb: TimeBase) -> list:
    """The photodiode by its figures (no device): :func:`_photodiode`'s earlier build."""
    blocks = _P._photodiode(p, tb)
    if _integration(p) == "recorded":
        return blocks
    from linkelf.core.signal.optical.photodetector import transit_bandwidth_hz

    pd = blocks[0]
    tau = float(transit_bandwidth_hz(form="pole", transit_time_s=1.0)) / float(pd.transit_hz)
    own = Photodetector("pd", tb, responsivity_a_per_w=_num(p, "pd_responsivity_a_per_w"), dark_current_a=_num(p, "pd_dark_current_a"),
                        shot_noise=True, c_pd_f=_num(p, "pd_c_f"), r_sh_ohm=_num(p, "pd_port_r_ohm"), transit_time_s=tau,
                        transit_form="pole")
    return [own, *own.output_circuit("pd_out")]


def _summed_tia(p: Profile, tb: TimeBase, designed: Tia) -> Tia:
    """The TIA from its response at the node's capacitance summed (:func:`rx_node_capacitance`), the earlier build."""
    c = rx_node_capacitance(p)
    ratio = p.value("tia_buffer_pole_ratio")
    return Tia.from_response("tia", tb, r_t_ohm=_num(p, "tia_z_t_ohm"), c_t_f=c["total_f"], c_pd_f=c["source_f"],
                             bandwidth_hz=_num(p, "tia_bandwidth_hz"), q=_num(p, "tia_q"), port="tia_in",
                             buffer_gain=_num(p, "tia_buffer_gain"), e_n_v_per_rthz=float(designed.circuit.e_n_v_per_rthz),
                             i_n_a_per_rthz=_num(p, "tia_i_n_a_per_rthz"),
                             buffer_pole_ratio=None if ratio is None else _num(p, "tia_buffer_pole_ratio"))


def _rebuilt_tia(p: Profile, tb: TimeBase, designed: Tia, crossing: list) -> Tia:
    """The TIA solved from its response on the exact network before its pin: the photodiode's port and ``crossing``
    as their Norton equivalent at each frequency, its amplifier within ``tia_a0_max`` and ``tia_gbp_max_hz``; the solve's residual
    against the target's shape is reported, not refused (the TIA alone)."""
    port = _photodiode(p, tb)[1]
    ratio = p.value("tia_buffer_pole_ratio")
    return Tia.from_network("tia", tb, r_t_ohm=_num(p, "tia_z_t_ohm"), node=network_norton(crossing, port), c_in_f=_num(p, "tia_c_in_f"),
                            bandwidth_hz=_num(p, "tia_bandwidth_hz"), q=_num(p, "tia_q"), port="tia_in",
                            buffer_gain=_num(p, "tia_buffer_gain"), e_n_v_per_rthz=float(designed.circuit.e_n_v_per_rthz),
                            i_n_a_per_rthz=_num(p, "tia_i_n_a_per_rthz"), a0_range=(1.01, _num(p, "tia_a0_max")),
                            gbp_hz=_num(p, "tia_gbp_max_hz"),
                            buffer_pole_ratio=None if ratio is None else _num(p, "tia_buffer_pole_ratio"))


#: the receive front end's fixed point: the ESD network's termination, the TIA's input resistance, to this relative step
_FRONT_RTOL = 1e-9


def _warn_beyond_die(p: Profile, tia: Tia) -> Tia:
    """Warn where a TIA's core asks for a gain-bandwidth A0 f_A past the die's f_T (a one-pole core beyond f_T is not
    a circuit); the TIA as it is."""
    c, die = tia.circuit, die_figures(p)
    gbp, f_t = float(c.a0) * float(c.f_a_hz), float(die.f_t_hz)
    if gbp > f_t:
        warnings.warn(f"{p.name}: the TIA's core takes A0 f_A = {gbp:.4g} Hz, past the die's f_T = {f_t:.4g} Hz (and f_T / "
                      f"gamma_cap = {f_t / max(float(die.gamma_cap), 1e-300):.4g} Hz, where no device gives it): its response "
                      "alone sets it, not a circuit of the die; tia_build 'codesigned' sizes it from the die",
                      AmplifierBeyondProcessWarning, stacklevel=3)
    return tia


def _front_fixed_point(p: Profile, r0: float, tia_of) -> tuple[list, Tia]:
    """The crossing and the TIA where the ESD network's termination is the TIA's input resistance: Brent's method on
    R_in(TIA on the crossing designed against r) - r, bracketed from ``r0`` by steps of 1.25 either way, to a relative step of 1e-9;
    ``tia_of(crossing)`` the TIA on a crossing."""
    from scipy.optimize import brentq

    def mismatch(r):
        return float(tia_of(_rx_crossing(p, r)).circuit.input_resistance_ohm) - r

    g0 = mismatch(r0)
    lo = hi = r0
    for _ in range(24):
        lo, hi = (lo / 1.25, r0) if g0 < 0 else (r0, hi * 1.25)
        other = lo if g0 < 0 else hi
        if mismatch(other) * g0 <= 0:
            break
        if g0 >= 0:
            lo = hi
        else:
            hi = lo
    else:
        raise ProfileConflict(f"{p.name}: no termination near {r0:.6g} ohm is the TIA's input resistance behind the receive ESD "
                              "network")
    r = float(brentq(mismatch, lo, hi, xtol=_FRONT_RTOL * r0, rtol=_FRONT_RTOL))
    crossing = _rx_crossing(p, r)
    return crossing, tia_of(crossing)


def _rx_front(p: Profile, tb: TimeBase) -> tuple[list, Tia]:
    """The crossing and the TIA behind it (module notes): the TIA by ``tia_build``, the receive ESD network designed against the
    TIA's input resistance, R_F / (1 + A0). Where the TIA is solved on the network (``"rebuilt"``) the two depend on each other, so
    the termination is taken where they agree (:func:`_front_fixed_point`, from the summed build's resistance); a lumped network
    does not depend on it, so it is built once."""
    designed = _P._tia(p, tb)
    kind = _integration(p)
    build = "designed" if kind == "recorded" else _choice(p, "tia_build", TIA_BUILDS, "codesigned")
    if build == "codesigned":
        blocks = _codesigned_blocks(p, tb)
        return blocks["crossing"], blocks["tia"]
    if build == "designed":
        return _rx_crossing(p, designed.circuit.input_resistance_ohm), designed
    tia = _summed_tia(p, tb, designed)
    if build == "summed":
        return _rx_crossing(p, tia.circuit.input_resistance_ohm), tia
    r0 = float(tia.circuit.input_resistance_ohm)
    crossing = _rx_crossing(p, r0)
    if all(not isinstance(b, EsdNetwork) or b.lumped_capacitance_f is not None for b in crossing):
        return crossing, _warn_beyond_die(p, _rebuilt_tia(p, tb, designed, crossing))
    crossing, tia = _front_fixed_point(p, r0, lambda c: _rebuilt_tia(p, tb, designed, c))
    return crossing, _warn_beyond_die(p, tia)


# ------------------------------------------------------------------ the receive front end co-designed

_CODESIGN_CACHE: dict = {}
_CODESIGN_CACHE_SIZE = 64


def _profile_key(p: Profile) -> tuple:
    return (p.name, tuple(sorted((k, repr(p.value(k))) for k in p.parameters)), _devices.key(p))


def die_figures(profile: Profile | None = None):
    """The receiver die's device figures from the device table the design names for its TIA (``tia_device_table``, else ``rx_device_table``, the design's ``oci_design_rx``, :mod:`~linkelf.system._designs._devices`), at the
    stages' class (``"core"``), the design's bias ``die_v_star_v`` and its chosen supply ``die_vdd_v`` (checked between the class's
    ``v_dd`` and ``v_max``) and the receive side's temperature.

    Raises
    ------
    MissingFigureError
        A figure the named table's class lacks.
    ProfileConflict
        ``die_vdd_v`` outside the class's supply."""
    from linkelf.core.signal.analog.gain_stage import DeviceFigures, GainStage

    p = _profile(profile)
    c = _devices.choice(p, "tia")
    cls = GainStage.DEVICE_CLASS
    vdd = _devices.check_supply(c, cls, _num(p, "die_vdd_v"), "die_vdd_v")
    return DeviceFigures.from_table(c.table, cls, v_star_v=_num(p, "die_v_star_v"), vdd_v=vdd, temperature_k=c.temperature_k)


def _pd_seed(p: Profile, tb: TimeBase):
    """The photodiode's device at its rows: a silicon-contacted lateral germanium PIN anchored on a measured device
    (``pd_topology`` ``"si_contacted_ge_pin"``, the default: the ``pd_anchor_`` rows, at ``pd_length_m``, its capacitance the
    corner ``pd_c_corner`` names over the anchor's length), a lateral one by its geometry (``"lateral_ge_pin"``) or a vertical one,
    its capacitance the junction's and its contacts', its pads the crossing's; None where ``pd_topology`` is ``"fixed"`` (the
    photodiode by its figures)."""
    from linkelf.core.signal.optical.waveguide_photodiode import LateralGePin, SiContactedGePin, VerticalGePin

    form = _choice(p, "pd_topology", PD_TOPOLOGIES, "si_contacted_ge_pin")
    if form == "fixed":
        return None
    own, _ = _wavelengths(p)
    if form == "si_contacted_ge_pin":
        corner = _choice(p, "pd_c_corner", PD_C_CORNERS, "nominal")
        c = _num(p, {"nominal": "pd_anchor_c_f", "low": "pd_c_low_f", "high": "pd_c_high_f"}[corner])
        anchor = SiContactedGePin.from_measured(
            length_m=_num(p, "pd_anchor_length_m"), width_m=_num(p, "pd_anchor_width_m"), c_f=_num(p, "pd_anchor_c_f"),
            r_s_ohm=_num(p, "pd_anchor_r_s_ohm"), responsivity_a_per_w=_num(p, "pd_anchor_responsivity_a_per_w"),
            bandwidth_hz=_num(p, "pd_anchor_bandwidth_hz"), dark_current_a=_num(p, "pd_anchor_dark_current_a"),
            wavelength_m=_num(p, "pd_anchor_wavelength_m"), c_contact_per_m=_num(p, "pd_c_contact_per_m"),
            quantum_efficiency=_num(p, "pd_quantum_efficiency"))
        # the corner's capacitance over the anchor's length, the transit term the anchor's; at the link's own wavelength (the
        # absorption held across the few nm between them)
        return dataclasses.replace(anchor, length_m=_num(p, "pd_length_m"), c_per_m=c / _num(p, "pd_anchor_length_m"),
                                   wavelength_m=own * 1e-9)
    common = dict(wavelength_m=own * 1e-9, quantum_efficiency=_num(p, "pd_quantum_efficiency"),
                  v_e_m_per_s=_num(p, "pd_v_sat_e_m_per_s"), v_h_m_per_s=_num(p, "pd_v_sat_h_m_per_s"),
                  c_contact_f=_num(p, "pd_c_contact_f"), sheet_ohm_sq=_num(p, "pd_contact_sheet_ohm_sq"),
                  contact_gap_m=_num(p, "pd_contact_gap_m"), dark_a_per_m2=_num(p, "pd_dark_a_per_m2"))
    if form == "lateral_ge_pin":
        return LateralGePin(_num(p, "pd_length_m"), _num(p, "pd_intrinsic_width_m"), _num(p, "pd_ge_height_m"),
                            absorption_per_m=_num(p, "pd_absorption_per_m"), **common)
    return VerticalGePin(_num(p, "pd_length_m"), _num(p, "pd_vertical_width_m"), _num(p, "pd_intrinsic_thickness_m"),
                         absorption_per_m=_num(p, "pd_vertical_absorption_per_m"), **common)


def _pd_bounds(p: Profile, device) -> dict:
    """The photodiode's free geometry's bounds from the profile, by form."""
    from linkelf.core.signal.optical.waveguide_photodiode import LateralGePin, VerticalGePin

    out = {"length_m": (_num(p, "pd_length_min_m"), _num(p, "pd_length_max_m"), "pd_length_min_m, pd_length_max_m")}
    if not isinstance(device, (LateralGePin, VerticalGePin)):     # an anchored device: its cross-section the measured one's
        return out
    if isinstance(device, LateralGePin):
        out["intrinsic_width_m"] = (_num(p, "pd_width_min_m"), _num(p, "pd_width_max_m"), "pd_width_min_m, pd_width_max_m")
    else:
        out["width_m"] = (_num(p, "pd_vertical_width_min_m"), _num(p, "pd_vertical_width_max_m"),
                          "pd_vertical_width_min_m, pd_vertical_width_max_m")
    return out


def _pd_blocks(p: Profile, tb: TimeBase, device) -> list:
    """The photodiode's block and output circuit: the device's, or the design's photodiode by its figures where there is none."""
    if device is None:
        return _fixed_photodiode(p, tb)
    pd = device.photodetector("pd", tb, r_sh_ohm=_num(p, "pd_port_r_ohm"))
    return [pd, *pd.output_circuit("pd_out")]


def _esd_at(block: EsdNetwork, values: Mapping) -> EsdNetwork:
    """``block`` with its free variables at ``values`` (its closed form's inputs: ``damping``, ``c_design_f`` the capacitance a
    T-coil compensates, ``r_design_ohm`` the resistance it is designed against, ``sections``)."""
    v = dict(values or {})
    if not v:
        return block
    change = {}
    if "damping" in v:
        change["damping"] = float(v["damping"])
    if "r_design_ohm" in v:
        change["termination_ohm"] = float(v["r_design_ohm"])
    if "c_design_f" in v:
        change["c_core_f"] = max(float(v["c_design_f"]) - float(block.c_esd_f), 0.0)
    if "sections" in v:
        change["sections"] = int(v["sections"])
    return dataclasses.replace(block, **change)


def _line_at(p: Profile, block: RlgcLine, values: Mapping) -> RlgcLine:
    """``block`` at the width ``values`` names (``{"width_m": w}``): its per-length law the field calculation's at
    that width (:func:`~linkelf.profiles.mrm_cpo_nrz.rdl_width_law`); with none, ``block`` (the ``rdl_`` rows')."""
    v = dict(values or {})
    if "width_m" not in v:
        return block
    law = _M.rdl_width_law().realize(_num(p, "rdl_width_m"), v)
    return dataclasses.replace(block, r_dc_ohm_per_mm=law["r_dc_ohm_per_mm"], skin_corner_hz=law["skin_corner_hz"],
                               l_h_per_mm=law["l_h_per_mm"], c_f_per_mm=law["c_f_per_mm"], tan_delta=law["tan_delta"])


def _pd_probe_c_f(crossing: list) -> float:
    """The capacitance a photodiode by its geometry is specified with, its bandwidth into 50 ohm as it is probed on the wafer: the
    photonic die's pad (the crossing's first shunt capacitance) and the trace from the photodiode to it, C' times its length;
    0 where the crossing holds neither."""
    pad = next((b for b in crossing if isinstance(b, ShuntAdmittance)), None)
    trace = next((b for b in crossing if b.name == "rx_pic_trace"), None)
    return (0.0 if pad is None else float(pad.c_f)) + (0.0 if trace is None else float(trace.c_f_per_mm) * float(trace.length_mm))


def _crossing_at(p: Profile, crossing0: list, values: Mapping) -> list:
    """The crossing's pieces at the group's ``values`` (by member): an ESD network's (:func:`_esd_at`) and a line's
    (:func:`_line_at`) where they are members, the rest as they are."""
    out = []
    for b in crossing0:
        v = (values or {}).get(b.name) or {}
        out.append(_esd_at(b, v) if isinstance(b, EsdNetwork) else _line_at(p, b, v) if isinstance(b, RlgcLine) else b)
    return out


def _multistage(p: Profile, designed: Tia, *, power_bound: bool = True, r_t_ohm: float | None = None):
    """The TIA's system level over its die: its input capacitance free from ``tia_c_in_min_f`` to
    ``tia_c_in_max_f``, seeded at ``tia_c_in_f``, ``tia_c_fixed_f`` of it its pad and wiring; its core's noise from the die's
    ``omega_T`` and ``gamma_n`` (its table's, :func:`die_figures`) with published TIAs' excess ``tia_noise_excess``, over the whole
    input."""
    from linkelf.core.signal.analog.tia_circuit import MultiStageTia

    die = die_figures(p)
    return MultiStageTia(_num(p, "tia_z_t_ohm") if r_t_ohm is None else float(r_t_ohm), _num(p, "tia_bandwidth_hz"), _num(p, "tia_q"),
                         die, c_fixed_f=_num(p, "tia_c_fixed_f"), c_in_f=_num(p, "tia_c_in_f"),
                         noise_excess=_num(p, "tia_noise_excess"),
                         stages=int(_num(p, "tia_stages")), post_gain=_num(p, "tia_buffer_gain"),
                         stage_pole_ratio=_num(p, "tia_stage_pole_ratio"), stage_topology=str(p.value("tia_stage_topology")),
                         c_out_f=_num(p, "tia_load_c_f"), c_wire_f=_num(p, "tia_c_wire_f"), c_rf_par_f=_num(p, "tia_c_rf_par_f"),
                         i_n_a_per_rthz=_num(p, "tia_i_n_a_per_rthz"),
                         c_in_range=(_num(p, "tia_c_in_min_f"), _num(p, "tia_c_in_max_f")),
                         post_gain_max=_num(p, "tia_post_gain_max"),
                         power_max_w=_num(p, "tia_power_max_w") if power_bound else math.inf,
                         shape_tolerance_db=_num(p, "tia_shape_tolerance_db"), stages_max=int(_num(p, "tia_stages_max")),
                         pole_ratio_range=(_num(p, "tia_stage_pole_ratio_min"), _num(p, "tia_stage_pole_ratio_max")))


def _receive_group(p: Profile, tb: TimeBase, *, power_bound: bool = True, r_t_ohm: float | None = None) -> dict:
    """The receive front end's group, set up: its declaration, each member's free variables, the evaluation."""
    from linkelf.blocks.network import network_norton
    from linkelf.core.noise.devices import front_end_noise
    from linkelf.core.signal.optical.waveguide_photodiode import SiContactedGePin
    from linkelf.system.realize import Evaluation, Group, declare_groups

    designed = _P._tia(p, tb)
    device = _pd_seed(p, tb)
    summed = _summed_tia(p, tb, designed)
    crossing0 = _rx_crossing(p, summed.circuit.input_resistance_ohm)
    esd_i = next(i for i, b in enumerate(crossing0) if isinstance(b, EsdNetwork))
    esd0 = crossing0[esd_i]
    tia_spec = _multistage(p, designed, power_bound=power_bound, r_t_ohm=r_t_ohm)
    own, _ = _wavelengths(p)
    plant_end = _plant(p, tb, "", own, None)[-1].name
    pd_blocks0 = _pd_blocks(p, tb, device)
    order = (plant_end, *(b.name for b in pd_blocks0), *(b.name for b in crossing0), "tia", "ac")
    rows = [Group.from_row(r) for r in p.value("rx_groups")]
    group = declare_groups(rows, order)[0]
    esd_bounds = {"damping": (_num(p, "esd_damping_min"), _num(p, "esd_damping_max"), "esd_damping_min, esd_damping_max"),
                  "sections": (int(_num(p, "esd_sections")),) * 2}
    free_pd = device is not None and bool(p.value("pd_geometry_free"))
    variables = {"pd": device.free_variables(_pd_bounds(p, device)) if free_pd else (),
                 esd0.name: esd0.circuit.free_variables(esd_bounds), "tia": tia_spec.free_variables()}
    line0 = next((b for b in crossing0 if isinstance(b, RlgcLine) and b.name == "rx_rdl"), None)
    if line0 is not None and line0.name in group.members:     # the line a member: its strip's width free
        variables[line0.name] = _M.rdl_width_law().free_variables(
            _num(p, "rdl_width_m"), (_num(p, "rdl_width_min_m"), _num(p, "rdl_width_max_m"), "rdl_width_min_m, rdl_width_max_m"))
    variables = {k: v for k, v in variables.items() if k in group.members}
    bw = _num(p, "tia_bandwidth_hz")
    # the photodiode's own specification, its bandwidth into 50 ohm with the photonic die's pad and its trace to it
    c_extra = _pd_probe_c_f(crossing0)
    r_sh = _num(p, "pd_port_r_ohm")

    def front(values: Mapping, points: int = 2001) -> tuple:
        dev = device if device is None else device.realize(values.get("pd", {}))
        pd_blocks = _pd_blocks(p, tb, dev)
        crossing = _crossing_at(p, crossing0, values)
        node = network_norton([*pd_blocks[2:], *crossing], pd_blocks[1])
        r = tia_spec.realize(values.get("tia", {}), node)
        noise = front_end_noise(r.circuit, r.post, node, bandwidth_hz=bw, dark_current_a=float(pd_blocks[0].dark_current_a),
                                points=points)
        return dev, pd_blocks, crossing, node, r, noise

    def evaluate(values: Mapping) -> Evaluation:
        dev, pd_blocks, crossing, node, r, noise = front(values)
        resp = float(pd_blocks[0].responsivity_a_per_w)
        misses = [("tia", why, amount) for why, amount in tia_spec.violations(r)]
        if dev is not None and not isinstance(dev, SiContactedGePin):
            # a device by its geometry trades its transit against its capacitance, so it meets the system level's bandwidth; an
            # anchored one's transit is its measured cross-section's, its bandwidth what it is
            pd_bw = dev.bandwidth_hz(c_extra_f=c_extra, r_sh_ohm=r_sh)
            if pd_bw < _num(p, "pd_bandwidth_hz") * (1 - 1e-9):
                misses.append(("pd", f"its bandwidth into 50 ohm is {pd_bw:.6g} Hz, below pd_bandwidth_hz", 1 - pd_bw / _num(p, "pd_bandwidth_hz")))
        esd = next(b for b in crossing if isinstance(b, EsdNetwork))
        return Evaluation(noise.optical_rms_w(resp), tuple(misses), {"pd": dev, esd0.name: esd.circuit, "tia": r},
                          {"averaged_a_per_rthz": noise.averaged_a_per_rthz, "responsivity_a_per_w": resp})

    # the TIA's own starts: its feasible region is small where the node is heavy (2.5D), so a grid over its chain and core
    starts = []
    if "tia" in variables:
        names = {v.name: v for v in variables["tia"]}
        n_hi = int(names["stages"].high) if "stages" in names else int(tia_spec.stages)
        for n in range(max(int(tia_spec.stages), 1) if "stages" not in names else 1, n_hi + 1):
            for pg in np.geomspace(2.0, names["post_gain"].high, 5) if "post_gain" in names else (tia_spec.post_gain,):
                for c in np.geomspace(names["c_in_f"].low, names["c_in_f"].high, 6):
                    starts.append({"tia": {"c_in_f": float(c), "post_gain": float(pg), **({"stages": n} if "stages" in names else {})}})
    pd_len = next((v for v in variables.get("pd", ()) if v.name == "length_m"), None)
    if pd_len is not None:              # and the photodiode's length across its range with each: its responsivity against its load
        starts = [{**s, "pd": {"length_m": float(x)}} for s in (starts or [{}])
                  for x in np.geomspace(pd_len.low, pd_len.high, 3)]
    if line0 is not None and line0.name in variables:     # and the line's width at its seed and a decade either side, within bounds
        (wv,) = variables[line0.name]
        widths = sorted({min(max(x, wv.low), wv.high) for x in (wv.value / 4, wv.value, wv.value * 3)})
        starts = [{**s, line0.name: {"width_m": float(x)}} for s in (starts or [{}]) for x in widths]
    return {"group": group, "variables": variables, "evaluate": evaluate, "front": front, "esd_name": esd0.name,
            "tia_spec": tia_spec, "device": device, "starts": tuple(starts),
            "start_points": CODESIGN_START_POINTS.get(_integration(p), 256)}


def _report(p: Profile, tb: TimeBase, g: dict, values: dict, real=None) -> dict:
    """Every figure of the front end at ``values`` (by member): the circuit, the noise on a dense grid, the photodiode's, the
    network's."""
    vals = {m: dict(values.get(m) or {}) for m in g["group"].members}
    dev, pd_blocks, crossing, node, r, noise = g["front"](vals, points=8001)
    esd = next(b for b in crossing if isinstance(b, EsdNetwork))
    return {"values": vals, "realization": real, "noise": noise, "tia": dict(r.figures), "tia_realization": r,
            "pd": None if dev is None else {n: v for n, v, _ in dev.figures()}, "pd_device": dev, "pd_blocks": pd_blocks,
            "responsivity_a_per_w": float(pd_blocks[0].responsivity_a_per_w), "crossing": crossing,
            "esd": {n: v for n, v, _ in esd.circuit.values()} if hasattr(esd.circuit, "values") else {}, "esd_name": esd.name,
            "shape_residual_db": float(r.fit.residual_rms_db), "group": g["group"],
            "violations": tuple(g["tia_spec"].violations(r))}


def rx_front_codesign(profile: Profile | None = None, *, power_bound: bool = True, r_t_ohm: float | None = None,
                      seeds: tuple = ()) -> dict:
    """The receive front end co-designed: the group of ``rx_groups`` solved for its objective by
    :func:`~linkelf.system.realize.realize_group`, each member meeting its own system level, returned with every figure the record
    reports. It always solves; a link is built at the values ``rx_front_values`` holds for its integration (the best design found
    at the profile's own rows, which one solve need not reach: see that row), or solves where that row holds none.

    Parameters
    ----------
    profile : Profile, optional
    power_bound : bool, default True
        The TIA's devices held within ``tia_power_max_w``; False, the optimum without it.
    r_t_ohm : float, optional
        The whole transimpedance in place of ``tia_z_t_ohm`` (the record's study of what it costs).
    seeds : tuple of mapping, default ()
        Points for every stage's fresh solve to search from as well, each ``{member: {variable: value}}``, on their own budget
        of searches beside the group's own starts (:func:`~linkelf.system.realize.realize_group`'s ``seeds``): a held member's
        entries are dropped, a variable the group does not free is ignored, and each value is clipped into its variable's bounds
        (the solutions of other designs of the same crossing, so a basin one found is tried by the rest).

    Returns
    -------
    dict
        ``values`` (by member), ``realization`` (the pass's), ``noise`` (:class:`~linkelf.core.noise.devices.FrontEndNoise` on a
        dense grid), ``tia`` (its figures), ``pd`` (its figures, None where fixed), ``esd`` (its element values) and the rest.

    Raises
    ------
    GroupRefused
        A member misses its system level at the solved point.
    """
    p = _profile(profile)
    seeds = tuple(seeds or ())
    key = ("solve", _profile_key(p), bool(power_bound), r_t_ohm, repr([sorted((m, sorted(v.items())) for m, v in x.items())
                                                                       for x in seeds]))
    if key in _CODESIGN_CACHE:
        return _CODESIGN_CACHE[key]
    tb = _timebase(p)
    g = _receive_group(p, tb, power_bound=power_bound, r_t_ohm=r_t_ohm)
    real = _staged_solve(g, seeds)
    out = _report(p, tb, g, real.values, real)
    _remember(key, out)
    return out


#: the members a co-design releases one at a time, each stage the better of a fresh solve and one on from the last (:func:`_staged_solve`)
STAGED_MEMBERS = ("pd", "rx_rdl")

#: the points of the Sobol spread each fresh solve ranks beside its seeds and starts, by integration: 512
#: on the bonded crossing, whose solve takes minutes so the ranking's few hundred more evaluations are cheap; 256 elsewhere
CODESIGN_START_POINTS = {"3d": 512, "2p5d": 256}


def _staged_solve(g: dict, seeds: tuple = ()):
    """The group solved in stages so that releasing a member never ends worse than holding it, nor than solving with it free from
    the start: first with every member of :data:`STAGED_MEMBERS` that has free variables held at its rows (the ESD network and the
    TIA alone, the ladder's rung c), then releasing them one at a time (the photodiode, rung d; the line, rung e). Each stage is the
    better of two solves at its freedom: a fresh one from the group's own starts (held members' entries dropped, repeats removed,
    so the first stage is the held rung's own solve) and a run on from the last stage's point (one Powell search from it, with its
    polish). The last stage is the group's; ``evaluations`` counts every solve's and ``searches`` holds every solve's searches, each
    kind prefixed with its stage and solve (``"held:fresh:start"``, ``"pd:on:polish"``: the members released so far, ``held`` for
    none). Where every solve of a stage is refused it is skipped; where the last one is, the last stage's point stands, or the
    fresh solve's refusal is raised. The caller's ``seeds`` go to every fresh solve as :func:`~linkelf.system.realize.realize_group`'s
    seeds, on their own budget of searches beside the group's own starts, a held member's entries dropped; the fresh solves rank
    ``g["start_points"]`` Sobol points (:data:`CODESIGN_START_POINTS`)."""
    from linkelf.system.realize import GroupRefused, realize_group

    staged = [m for m in STAGED_MEMBERS if g["variables"].get(m)]
    best, count, refusal, searches = None, 0, None, []
    for k in range(len(staged) + 1):
        hold = set(staged[k:])
        label = "+".join(staged[:k]) or "held"
        free = {m: v for m, v in g["variables"].items() if m not in hold}
        def own(points) -> list:                        # held members' entries dropped, repeats removed
            out, seen = [], set()
            for st in points:
                q = {m: dict(v) for m, v in st.items() if m not in hold}
                key = repr(sorted((m, sorted(v.items())) for m, v in q.items()))
                if key not in seen:
                    seen.add(key)
                    out.append(q)
            return out

        starts, stage_seeds = own(g["starts"]), own(seeds)
        runs = []
        try:
            runs.append(("fresh", realize_group(g["group"], free, g["evaluate"], starts=tuple(starts), seeds=tuple(stage_seeds),
                                                start_points=int(g.get("start_points", 256)))))
        except GroupRefused as exc:
            refusal = exc
        if best is not None:
            try:
                runs.append(("on", realize_group(g["group"], free, g["evaluate"], starts=(best.values,), start_points=1, restarts=1)))
            except GroupRefused:
                pass
        count += sum(int(r.evaluations) for _, r in runs)
        searches += [x._replace(kind=f"{label}:{run}:{x.kind}") for run, r in runs for x in r.searches]
        runs = [r for _, r in runs]
        if runs:
            r = min(runs, key=lambda x: float(x.evaluation.objective))
            if best is None or float(r.evaluation.objective) <= float(best.evaluation.objective):
                best = r
    if best is None:
        raise refusal
    return best._replace(evaluations=count, searches=tuple(searches))


def _remember(key, out) -> None:
    if len(_CODESIGN_CACHE) >= _CODESIGN_CACHE_SIZE:
        _CODESIGN_CACHE.pop(next(iter(_CODESIGN_CACHE)))
    _CODESIGN_CACHE[key] = out


def rx_front_at_values(profile: Profile | None = None, values: Mapping | None = None) -> dict:
    """The receive front end realized at ``values`` (by member; default: ``rx_front_values`` for the profile's integration), each
    member's values those of its own free variables (a member whose topology has none takes none: a lumped clamp, a photodiode by
    its figures), with the figures :func:`rx_front_codesign` reports.

    Raises
    ------
    GroupRefused
        A member misses its system level at those values, or no circuit gives them.
    ProfileConflict
        ``values`` absent: the row holds none for the integration, or the rows its values were found at (``rx_front_rows``) differ
        from the profile's and ``rx_front_stale`` is not ``"keep"`` (:func:`rx_front_stale_rows`).
    """
    from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse
    from linkelf.system.realize import GroupRefused

    p = _profile(profile)
    if values is None:
        values = (p.value("rx_front_values") or {}).get(_integration(p))
        if values is None:
            raise ProfileConflict(f"{p.name}: rx_front_values holds no values for the {_integration(p)} integration")
        changed = rx_front_stale_rows(p)
        if changed and _stale_rule(p) != "keep":
            raise _stale_conflict(p, values, changed, "rx_front_at_values realizes stored values only")
    key = ("at", _profile_key(p), repr(sorted((m, sorted(dict(v).items())) for m, v in dict(values).items())))
    if key in _CODESIGN_CACHE:
        return _CODESIGN_CACHE[key]
    tb = _timebase(p)
    g = _receive_group(p, tb)
    own = {m: {v.name for v in g["variables"].get(m, ())} for m in g["group"].members}
    vals = {m: {k: x for k, x in dict(values.get(m) or {}).items() if k in own[m]} for m in g["group"].members}
    try:
        ev = g["evaluate"](vals)
    except (UnrealizableResponse, ValueError) as exc:
        raise GroupRefused(f"group {g['group'].name!r}: no circuit at {p.name}'s rx_front_values: {exc} (rx_front_codesign solves "
                           "the group again; set the row to its values, or to None to solve on every build)", (), vals) from exc
    if ev.violations:
        reasons = tuple((m, r) for m, r, _ in ev.violations)
        raise GroupRefused(f"group {g['group'].name!r}: at {p.name}'s rx_front_values a member misses its specification: "
                           + "; ".join(f"{m}: {r}" for m, r in reasons), reasons, vals)
    out = _report(p, tb, g, vals)
    _remember(key, out)
    return out


def _front_point(p: Profile) -> dict:
    """The front end the link is built with: at ``rx_front_values`` where they name exactly this profile's free variables, member by
    member, and the rows the group reads are those they were found at (``rx_front_rows``); solved where the row holds none for the
    integration or its values name other variables (a member's topology changed: a lumped clamp, a photodiode by its figures or
    held at its geometry). Where a row the group reads differs, ``rx_front_stale`` decides: ``"refuse"`` raises
    :class:`~linkelf.profiles.base.ProfileConflict` naming the rows and the stale values, ``"solve"`` solves the group again at
    these rows, ``"keep"`` keeps the stored sizes (a taped-out design at a corner or on another plant)."""
    stored = p.value("rx_front_values")
    values = None if stored is None else stored.get(_integration(p))
    if values is None or not _values_fit(p, values):
        return rx_front_codesign(p)
    changed = rx_front_stale_rows(p)
    if changed:
        rule = _stale_rule(p)
        if rule == "solve":
            return rx_front_codesign(p)
        if rule == "refuse":
            raise _stale_conflict(p, values, changed, "the link is not built at them")
    return rx_front_at_values(p)


#: what a build does where the rows the receive group reads differ from those ``rx_front_values`` were found at
STALE_RULES = ("refuse", "solve", "keep")


def _stale_rule(p: Profile) -> str:
    rule = p.value("rx_front_stale") if "rx_front_stale" in p.parameters else "refuse"
    if rule not in STALE_RULES:
        raise ProfileConflict(f"{p.name}: rx_front_stale is one of {STALE_RULES}, not {rule!r}")
    return rule


def _stale_conflict(p: Profile, values: Mapping, changed: tuple, what: str) -> ProfileConflict:
    sizes = "; ".join(f"{m} " + ", ".join(f"{k} {float(x):.6g}" for k, x in dict(v).items()) for m, v in dict(values).items())
    return ProfileConflict(
        f"{p.name}: rx_front_values for the {_integration(p)} integration were found at other rows than this profile's: "
        f"{', '.join(changed)} changed (each read by the receive group's solve), so the stored sizes ({sizes}) are stale here and "
        f"{what}. Set rx_front_stale to 'solve' to solve the group again at these rows, to 'keep' to keep the stored sizes (a "
        "taped-out design at a corner or on another plant), or rx_front_values to None")


def _canonical(v) -> str:
    """A row's value written the same way wherever it is read: floats by their shortest repr, mappings by sorted key, sequences and
    arrays as tuples."""
    if isinstance(v, Mapping):
        return "{" + ",".join(f"{_canonical(k)}:{_canonical(x)}" for k, x in sorted(v.items(), key=lambda kv: repr(kv[0]))) + "}"
    if isinstance(v, np.ndarray):
        return _canonical(v.tolist())
    if isinstance(v, (list, tuple)):
        return "(" + ",".join(_canonical(x) for x in v) + ")"
    if isinstance(v, (bool, str, type(None))):
        return repr(v)
    if isinstance(v, (int, float, np.integer, np.floating)):
        return repr(float(v)) if isinstance(v, (float, np.floating)) else repr(int(v))
    return repr(v)


def _row_digest(v) -> str:
    import hashlib

    return hashlib.sha256(_canonical(v).encode()).hexdigest()[:10]


def rx_front_rows(profile: Profile | None = None) -> dict:
    """The rows the receive front end's group solve reads at ``profile``, each with a digest of its value: what ``rx_front_rows``
    holds beside ``rx_front_values`` for an integration. The rows are found by reading them: the
    group's declaration, its members' free variables and bounds, their specifications, its objective and one evaluation (at the
    stored values where they fit), every row any of them reads; the optical plant's are left out (read only for the name of its
    last block: the objective is the noise referred to the optical input). ``{name: digest}``, sorted by name."""
    p = _profile(profile)

    class _Read(dict):
        def __init__(self, *a):
            super().__init__(*a)
            self.read, self.on = set(), True

        def __getitem__(self, k):
            if self.on:
                self.read.add(k)
            return super().__getitem__(k)

        def get(self, k, default=None):
            if self.on:
                self.read.add(k)
            return super().get(k, default)

        def __contains__(self, k):
            if self.on:
                self.read.add(k)
            return super().__contains__(k)

    seen = _Read(p.parameters)
    q = dataclasses.replace(p, parameters=seen)
    plant = globals()["_plant"]

    def quiet_plant(*a, **kw):
        seen.on = False
        try:
            return plant(*a, **kw)
        finally:
            seen.on = True

    globals()["_plant"] = quiet_plant
    try:
        g = _receive_group(q, _timebase(q))
        stored = (p.value("rx_front_values") or {}).get(_integration(p))
        if stored is not None and _values_fit(p, stored):
            own = {m: {v.name for v in g["variables"].get(m, ())} for m in g["group"].members}
            g["evaluate"]({m: {k: x for k, x in dict(stored.get(m) or {}).items() if k in own[m]} for m in g["group"].members})
    finally:
        globals()["_plant"] = plant
    eff = _front_device_rows(p)
    skip = set(_devices.table_rows(p, "tia"))
    names = sorted({n for n in seen.read if n in p.parameters and not n.startswith("rx_front_") and n not in skip} | set(eff))
    return {n: _row_digest(eff[n] if n in eff else p.value(n)) for n in names}


def _front_device_rows(p: Profile) -> dict:
    """``{row: value}``: what the receive group reads of its die where a row does not say it: the TIA's figures by
    the names of the ``die_*`` rows they were (:data:`~linkelf.system._designs._devices.RECORDED_ROWS`, the
    names ``rx_front_rows`` holds them by) as the TIA's device table gives them (a table that holds the rows' own figures, the
    design's ``oci_design_rx``, is no change; any other is), and the receive side's temperature (``rx_temperature_k``, the row, the
    table's provenance or 300 K)."""
    out = dict(_devices.equivalent_rows(p, "tia"))
    if "rx_temperature_k" in p.parameters:
        out["rx_temperature_k"] = _devices.choice(p, "tia").temperature_k
    return out


def rx_front_stale_rows(profile: Profile | None = None) -> tuple:
    """The rows the receive group reads whose values differ from those ``rx_front_values`` were found at (``rx_front_rows`` for the
    profile's integration; a row it names that the profile no longer holds counts as changed), sorted; empty where they agree or
    ``rx_front_rows`` records none for the integration (values given with no record of their rows are taken as given)."""
    p = _profile(profile)
    rows = (p.value("rx_front_rows") if "rx_front_rows" in p.parameters else None) or {}
    want = rows.get(_integration(p))
    if not want:
        return ()
    eff = _front_device_rows(p)
    return tuple(sorted(n for n, d in dict(want).items()
                        if n not in eff and (n not in p.parameters or _row_digest(p.value(n)) != d)
                        or n in eff and _row_digest(eff[n]) != d))


def _values_fit(p: Profile, values: Mapping) -> bool:
    """Whether ``values`` name, member by member, exactly the receive group's free variables at ``p``."""
    g = _receive_group(p, _timebase(p))
    own = {m: {v.name for v in g["variables"].get(m, ())} for m in g["group"].members}
    return all(set(dict(values.get(m) or {})) == own[m] for m in own) and set(values) <= set(own)


def _codesigned_blocks(p: Profile, tb: TimeBase) -> dict:
    """The receive front end's blocks at the co-designed values on ``tb``: ``pd`` (the photodiode and its output circuit),
    ``crossing``, ``tia``."""
    real = _front_point(p)
    device = real["pd_device"]
    pd_blocks = _pd_blocks(p, tb, device)
    crossing0 = _rx_crossing(p, _summed_tia(p, tb, _P._tia(p, tb)).circuit.input_resistance_ohm)
    crossing = _crossing_at(p, crossing0, real["values"])
    r = real["tia_realization"]
    tia = Tia._from_circuit("tia", tb, r.circuit, port="tia_in", buffer=r.post)
    return {"pd": pd_blocks, "crossing": crossing, "tia": tia}


def _rx_tia(p: Profile, tb: TimeBase) -> Tia:
    """The TIA behind the crossing (:func:`_rx_front`)."""
    return _rx_front(p, tb)[1]


def _driver_ffe(p: Profile, tb: TimeBase, name: str) -> DriverFfe | None:
    """A lane's Tx FFE in its driver: None when off; its taps at their through (the main 1, the rest 0) until the joint
    solve sets them; at ``"system"`` the profile's skew, tap jitter, pole and segments."""
    model = equalizer_models(p)["tx_ffe"]
    if model == "off":
        return None
    n = int(_num(p, "tx_ffe_taps"))
    taps = (1.0,) + (0.0,) * (n - 1)
    if model == "ideal":
        return DriverFfe(name, tb, taps=taps)
    seg = p.value("tx_ffe_segments")
    pole = p.value("tx_ffe_pole_hz")
    return DriverFfe(name, tb, taps=taps, tap_skew_ui=tuple(float(x) for x in np.ravel(p.value("tx_ffe_tap_skew_ui"))),
                     tap_jitter_rms_ui=_num(p, "tx_ffe_tap_jitter_rms_ui"), pole_hz=None if pole is None else float(pole),
                     segments=None if seg is None else int(seg))


def _rx_ffe(p: Profile, tb: TimeBase) -> AnalogFfe | None:
    """The analog Rx FFE before the sampler: None when off; its taps at the cursor alone until
    the solve sets them; at ``"system"`` the profile's cells, tap DAC and summer."""
    model = equalizer_models(p)["rx_ffe"]
    if model == "off":
        return None
    n, cursor = int(_num(p, "rx_ffe_taps")), int(_num(p, "rx_ffe_cursor"))
    taps = tuple(1.0 if i == cursor else 0.0 for i in range(n))
    if model == "ideal":
        return AnalogFfe("rx_ffe", tb, taps=taps, cursor=cursor)
    return AnalogFfe("rx_ffe", tb, taps=taps, cursor=cursor, cell_bandwidth_hz=_num(p, "rx_ffe_cell_bandwidth_hz"),
                     cell_loss_db=_num(p, "rx_ffe_cell_loss_db"), cell_delay_error_ui=_num(p, "rx_ffe_cell_delay_error_ui"),
                     tap_dac=tap_dac(int(_num(p, "rx_ffe_tap_bits")), _num(p, "rx_ffe_tap_full_scale")),
                     summer_bandwidth_hz=_num(p, "rx_ffe_summer_bandwidth_hz"),
                     summer_noise_v_per_rthz=_num(p, "rx_ffe_summer_noise_v_per_rthz"))


def _dfe(p: Profile, tb: TimeBase, levels_v, train: int):
    """The slicer with its comparators and the DFE's taps (``dfe_taps``): the DSP DFE when off or ideal, the analog
    DFE's summer at ``"system"``."""
    model = equalizer_models(p)["rx_dfe"]
    n_taps = int(_num(p, "dfe_taps"))
    common = dict(taps=(0.0,) * n_taps, thresholds_v=(0.0,), train_ui=train, slicer_interleave=int(_num(p, "slicer_interleave")),
                  slicer_offset_rms_v=_num(p, "slicer_offset_rms_v"), slicer_trim_lsb_v=_num(p, "slicer_trim_lsb_v"),
                  min_overdrive_v=_num(p, "min_overdrive_v"))
    if model != "system":
        return DecisionFeedback("dfe", levels_v, tb, **common)
    unrolled = bool(p.value("rx_dfe_unrolled"))
    return AnalogDfe("dfe", levels_v, tb, **common, feedback_delay_ui=_num(p, "rx_dfe_feedback_delay_ui"),
                     summer_tau_ui=_num(p, "rx_dfe_summer_tau_ui"), unrolled=unrolled,
                     tap_bits=int(_num(p, "rx_dfe_tap_bits")), tap_full_scale=_num(p, "rx_dfe_tap_full_scale"),
                     summer_noise_rms_v=_num(p, "rx_dfe_summer_noise_rms_v"))


def _ring(p: Profile, tb: TimeBase, name: str, wavelength_nm: float, *, thermal: bool = True, input_scale: float = 1.0,
          half: bool = False) -> MicroRing:
    """The modulator ring; ``input_scale`` the share of the laser's light that reaches it (the bus rings before it), which scales its
    thermal state's mean absorbed power."""
    o = ring_operating_point(p, wavelength_nm)
    heat = ({"thermal_tau_s": _num(p, "ring_thermal_tau_s"), "self_heating_pm_per_mw": _num(p, "ring_self_heating_pm_per_mw"),
             "mean_absorbed_w": o["mean_absorbed_w"] * input_scale if input_scale != 1.0 else o["mean_absorbed_w"]} if thermal else {})
    return MicroRing(name, tb, q_loaded=_num(p, "ring_q_loaded"), extinction_ratio_db=o["extinction_ratio_db"],
                     coupling=str(p.value("ring_coupling")), detuning_hz=o["detuning_zero_hz"], resonance_shift_hz_per_v=o["slope_hz_per_v"],
                     bias_v=_num(p, "ring_bias_v"), shift_law=str(p.value("ring_shift_law")), built_in_v=_num(p, "ring_built_in_v"),
                     loss_shift_ratio=_num(p, "ring_loss_shift_ratio"), input_port=_electrode(p, f"{name}_junction", half=half),
                     **heat)


def _drive_network(p: Profile, prefix: str, drive=None) -> tuple:
    """``(port, pieces)``: the drive's source port and what it puts before the section; at the system level (``drive`` None) the
    port of ``driver_ohm``; for the driver as its circuit its output port (its first switch and node) and its further
    switches and inner nodes, the rungs a :class:`~linkelf.blocks.analog.SwitchingDriver` puts before the section."""
    if drive is None:
        return TxPort(f"{prefix}driver", r_ohm=_num(p, "driver_ohm")), []
    r, c, rungs = drive.drive_ladder()
    return (TxPort(f"{prefix}driver_out", r_ohm=float(r), c_f=float(c)),
            [b for j, (rr, cc) in enumerate(rungs, start=1) for b in (SeriesImpedance(f"{prefix}driver_switch_{j}", r_ohm=rr, per_leg=True),
                                                                     shunt_c(f"{prefix}driver_node_{j}", cc, per_leg=True))])


def _dc_transfer(p: Profile, drive=None) -> float:
    """The section's DC transfer from the driver's waveform to the junction (2 into the open junction from a source whose waveform is
    its voltage into a matched load); ``drive``, the driver as its circuit (:func:`_drive_network`)."""
    port, pieces = _drive_network(p, "", drive)
    return _P._dc_transfer([*pieces, *_section(p, "")], port, _electrode(p, "junction", half=_push_pull(p, drive)), p)


def _bus_tails(p: Profile) -> dict:
    """The transmit bus's neighbour rings at the victim's carrier in closed form: each ring's through transmission at
    its two junction levels (low drive first) with the resonance moved by its offset from the victim's carrier, their mean (the
    neighbours' symbols equally likely), the product of the means, and that product's loss in dB, which the flat bus loss gives up.

    The offsets are ``f_k - f_victim``, the ring's resonance offset from its own carrier, ``detuning_hz``, being ``f_res - f_k``.
    """
    own, others = _wavelengths(p)
    tb = _timebase(p, None)
    v = np.array([-0.5, 0.5]) * _num(p, "driver_swing_vpp")
    rows = []
    for lam in others:
        r = _ring(p, tb, "bus", lam, thermal=False)
        off = _hz(lam) - _hz(own)
        t = np.abs(dataclasses.replace(r, detuning_hz=r.detuning_hz + off).steady_transmission(v, carrier_hz=_hz(own))) ** 2
        rows.append((float(off), (float(t[0]), float(t[1]))))
    means = tuple(0.5 * (lo + hi) for _, (lo, hi) in rows)
    product = float(np.prod(means))
    return {"wavelengths_nm": others, "offsets_hz": tuple(o for o, _ in rows), "transmission": tuple(t for _, t in rows),
            "mean": means, "imprint_db": tuple(float(10 * np.log10(hi / lo)) for _, (lo, hi) in rows), "mean_product": product,
            "loss_db": float(-10 * np.log10(product))}


def _ring_by_response(p: Profile, tb: TimeBase, name: str, wavelength_nm: float, *, thermal: bool = False, drive=None) -> MicroRing:
    """The lane's modulator ring with its drive's network to the junction (the driver's port, the section and the electrode) as its
    measured response (``eo_s21``), so the ring takes the transmitter's waveform with no section before it: a neighbour's own ring and
    its copy on the bus run one FIR, so the copy's imprint and the neighbour's leaked light keep one timing. The
    response is given on the grid the block's FIR is made on (0 to fs / 2 at 10 MHz), so it is not moved: moved from a coarser
    table, its impulse response would repeat at the table's period and the FIR would read the repeat as ringing before t = 0.

    ``drive``, the driver as its circuit: the lane drives as the victim does, from the circuit's output port and rungs
    (:func:`_drive_network`), with the circuit's linear part before them, the pre-driver's last stage as one pole and the halves' mean
    delay (half the rise-fall skew, as :class:`~linkelf.blocks.analog.SwitchingDriver` runs it); its rails, a limit the transmitter's
    two levels never reach, and the halves' skew apart are not in a response."""
    from linkelf.blocks.optical.electrodes import FIR_STEP_HZ, _fft_grid

    r = _ring(p, tb, name, wavelength_nm, thermal=thermal, half=_push_pull(p, drive))
    electrode = r.input_port
    f = _fft_grid(tb, FIR_STEP_HZ)
    port, pieces = _drive_network(p, f"{name}_", drive)
    h = _P._section_h([*pieces, *_section(p, f"{name}_")], port, electrode, f, p) * electrode.response(f)
    if drive is not None:
        ls = drive.large_signal()
        h = h * np.exp(-1j * np.pi * f * abs(float(ls.skew_s))) / (1.0 + 2j * np.pi * f * float(ls.tau_s))
    return dataclasses.replace(r, input_port=None, eo_s21=Response("frequency", np.asarray(h, dtype=complex), f_hz=f))


def _bus_ring(p: Profile, tb: TimeBase, name: str, wavelength_nm: float, victim_nm: float, *, drive=None) -> MicroRing:
    """A neighbour's modulator ring as a through-port on the victim's light: its own lane's ring
    (:func:`_ring_by_response`, no thermal state, ``drive`` its driver's circuit or None) with its resonance moved by its carrier's
    offset from the victim's."""
    r = _ring_by_response(p, tb, name, wavelength_nm, drive=drive)
    return dataclasses.replace(r, detuning_hz=r.detuning_hz + _hz(wavelength_nm) - _hz(victim_nm))


#: the driver models a profile's ``tx_driver_model`` names
DRIVER_MODELS = ("system", "circuit")
#: the RDL's sections in the drive's ladder (:func:`drive_load`): the line's distributed RC by twenty lumped ones
RDL_LADDER_SECTIONS = 20
#: the rows that choose the driver's device table and temperature
_DRIVER_TABLE_ROWS = ("driver_device_table", "tx_device_table", "tx_temperature_k")
#: the rows a driver's circuit is built from (with :data:`_DRIVER_TABLE_ROWS` and the named tables' digests): its cache's key
#: (:func:`driver_circuit`); the transmit pad's network's rows and the crossing's files with them (a cache keyed
#: without them gave one pad's circuit for another's, and a file a crossing refuses could find a circuit cached without it)
_DRIVER_ROWS = ("tx_driver_model", "tx_driver_topology", "tx_driver_side", "driver_sizing", "driver_swing_vpp", "driver_edge_s",
                "f_b", "driver_fanout", "driver_c0_f", "driver_pn_mismatch", "driver_n_max", "driver_ohm", "tx_ffe_model", "integration",
                "junction_r_ohm", "junction_c_f", "eic_esd_c_f", "eic_pad_c_f", "ubump_c_f", "ubump_r_ohm", "ubump_l_h", "rdl_length_mm",
                "rdl_r_dc_ohm_per_mm", "rdl_l_h_per_mm", "rdl_c_f_per_mm", "rdl_skin_corner_hz", "rdl_tan_delta", "pic_pad_c_f",
                "hb_esd_c_f", "hb_pad_c_f", "hb_bond_c_f", "hb_bond_l_h", "tx_esd_topology", "esd_damping", "esd_sections", "esd_coil_q",
                "esd_coil_q_f_hz", "tx_pad_sparams", "tx_bond_sparams", "pd_bond_sparams")
_DRIVER_CACHE: dict = {}


def _row_names(p: Profile) -> tuple:
    return tuple(p.parameters)


def drive_load(profile: Profile | None = None, *, half: bool | None = None, termination: tuple | None = None):
    """The loading the driver's pin sees, a :class:`~linkelf.core.signal.analog.driver_contract.DriveLoad`
    built from the section the link holds (:func:`_section`) and its junction (:func:`ladder_of_section`): ``"2p5d"`` the electronic
    die's ESD and pad, a microbump's resistance and inductance, the landing pad, the redistribution line as twenty lumped sections
    with its skin effect and loss tangent, the other landing pad and microbump, the photonic die's pad; ``"3d"`` the ESD and pad,
    the hybrid bond's inductance, the bond's and the other pad's capacitance; then the junction's series resistance and capacitance.
    ``half`` (default: the profile's topology is a push-pull): a side's half-circuit, the junction's R_j / 2 and 2 C_j. The recorded
    crossing is refused: its ``bond_c_f`` holds the driver's own output. ``termination``: ``(termination_ohm, c_core_f)`` the
    transmit pad's network is designed against, or with a third value its damping (:func:`_section`); None, the driver's
    (:func:`_tx_termination`: with the circuit on, the load it is sized on)."""
    p = mrm_cpo_nrz_profile() if profile is None else profile
    kind = _integration(p)
    if half is None:
        half = str(p.value("tx_driver_topology")) == "push-pull"
    if kind == "recorded":
        raise ProfileConflict(f"{p.name}: the driver as its circuit takes the '2p5d' or '3d' crossing: the recorded crossing's bond_c_f "
                              "holds the driver's own output, which the circuit's drains would count again")
    return ladder_of_section(_section(p, "", termination), _electrode(p, "junction", half=bool(half)), name=kind)


def _esd_ladder(block: EsdNetwork) -> list:
    """An ESD network's elements as a driver's ladder holds them, in order from the link's upstream port: ``("c", C)`` a shunt
    capacitance at the node, ``("b", R, L)`` a series branch to a new node. The circuit's elements run from its pad (port 1) to its
    core (port 2); a transmitter's network (``core_port`` 1, the driver at its core) is read from port 2 back. A lumped clamp is
    its capacitance; a series-peaking network the clamp with the pad, then its coil; a distributed one the pad, then each section's
    coil and clamp part; a bridged T-coil the pad, then the T-coil as one branch, ``("t", L_near, L_far, k, C_B, C_X, R_near,
    R_far)`` (:class:`~linkelf.core.signal.analog.driver_contract.TCoilBranch`: its coupled coils, its bridge and the clamp at its
    centre tap, exact). Another circuit class is refused with its name.

    Raises
    ------
    ProfileConflict
    """
    from linkelf.core.signal.analog.esd_circuit import BridgedTCoilEsd, DistributedEsd, LumpedEsd, SeriesPeakingEsd

    cir = block.circuit
    if isinstance(cir, LumpedEsd):
        out = [("c", float(cir.c_f))]
    elif isinstance(cir, SeriesPeakingEsd):
        out = [("c", float(cir.c_a_f)), ("b", float(cir.r_ohm), float(cir.l_h))]
    elif isinstance(cir, DistributedEsd):
        out = [("c", float(cir.loading.c_pad_f))]
        for _ in range(int(cir.sections)):
            out += [("b", float(cir.r_section_ohm), float(cir.l_section_h)), ("c", float(cir.c_section_f))]
    elif isinstance(cir, BridgedTCoilEsd):
        out = [("c", float(cir.loading.c_pad_f)), ("t", float(cir.l1_h), float(cir.l2_h), float(cir.k), float(cir.c_b_f),
                                                    float(cir.c_x_f), float(cir.r1_ohm), float(cir.r2_ohm))]
    else:
        raise ProfileConflict(f"{block.name}: a {type(cir).__name__} has no ladder form for the driver's loading: with "
                              "tx_driver_model 'circuit' set tx_esd_topology to one of 'tcoil', 'lumped', 'peaking' or 'distributed'")
    if int(block.core_port) != 1:
        return out
    # read from the core's port back: the order reversed, and a T-coil's near and far coils swapped
    return [(k, v[1], v[0], v[2], v[3], v[4], v[6], v[5]) if k == "t" else (k, *v) for k, *v in out[::-1]]


def ladder_of_section(section: list, electrode: LumpedElectrode, *, name: str = "", line_sections: int = RDL_LADDER_SECTIONS):
    """A section's blocks and the junction behind them as the ladder a driver's pin sees, one leg's
    (:class:`~linkelf.core.signal.analog.driver_contract.DriveLoad`): a shunt capacitance adds to its node, a series resistance and
    inductance is a branch to a new node, a line (:class:`~linkelf.blocks.network.RlgcLine`) ``line_sections`` lumped sections of its
    per-length law, its skin corner on each branch and its loss tangent on its share of each node, half a section's capacitance at
    each end; the junction's series resistance a branch to its capacitance. A part per pair (``per_leg`` False) is taken per leg
    (half its series values, twice its shunt ones). An ESD network (one leg's) is its circuit's elements in order from the driver
    (:func:`_esd_ladder`): a lumped clamp, a series-peaking coil, a distributed line of clamps, or a bridged T-coil as one branch of
    the ladder (its coupled coils, bridge and centre tap exact). A piece with no ladder form (a file, a table, a
    shunt resistance or a series capacitance) is refused with its name.

    Raises
    ------
    ProfileConflict
    """
    from linkelf.core.signal.analog.driver_contract import DriveLoad, TCoilBranch

    c, g, r, l, sk, tc = [0.0], [0.0], [], [], [], []   # g: each node's capacitance times its loss tangent; tc: each branch's T-coil

    def branch(rr, ll, fd=0.0, tcoil=None):
        r.append(float(rr))
        l.append(float(ll))
        sk.append(float(fd))
        tc.append(tcoil)
        c.append(0.0)
        g.append(0.0)

    for b in section:
        if getattr(b, "sparams", None) is not None or getattr(b, "table", None) is not None:
            raise ProfileConflict(f"{b.name}: a measured piece has no ladder form for the driver's loading")
        leg = bool(getattr(b, "per_leg", False))
        if isinstance(b, ShuntAdmittance):
            if np.isfinite(b.r_ohm) or np.isfinite(b.l_h):
                raise ProfileConflict(f"{b.name}: a shunt resistance or inductance has no place in the driver's ladder")
            c[-1] += float(b.c_f) * (1.0 if leg else 2.0)
        elif isinstance(b, SeriesImpedance):
            if np.isfinite(b.c_f):
                raise ProfileConflict(f"{b.name}: a series capacitance has no place in the driver's ladder")
            k = 1.0 if leg else 0.5
            branch(k * float(b.r_ohm), k * float(b.l_h))
        elif isinstance(b, RlgcLine):
            k = 1.0 if leg else 0.5
            n = int(line_sections)
            rr, ll = k * b.length_mm * b.r_dc_ohm_per_mm / n, k * b.length_mm * b.l_h_per_mm / n
            cc = b.length_mm * b.c_f_per_mm / n / k
            fd = 0.0 if b.skin_corner_hz is None else float(b.skin_corner_hz)
            for _ in range(n):
                c[-1] += cc / 2
                g[-1] += cc / 2 * float(b.tan_delta)
                branch(rr, ll, fd)
                c[-1] += cc / 2
                g[-1] += cc / 2 * float(b.tan_delta)
        elif isinstance(b, EsdNetwork):
            for kind, *v in _esd_ladder(b):
                if kind == "c":
                    c[-1] += v[0]
                elif kind == "t":
                    t = TCoilBranch(*v)
                    branch(t.r_near_ohm + t.r_far_ohm, 0.0, 0.0, t)
                else:
                    branch(*v)
        else:
            raise ProfileConflict(f"{b.name}: a {type(b).__name__} has no ladder form for the driver's loading")
    branch(float(electrode.r_series_ohm), 0.0)
    c[-1] += float(electrode.c_junction_f)
    tan = [gg / cc if cc > 0 else 0.0 for gg, cc in zip(g, c)]
    return DriveLoad(tuple(c), tuple(r), tuple(l), name, tuple(sk), tuple(tan), tuple(tc) if any(tc) else ()).check()


def _device(p: Profile, which: str):
    """The device class ``"core"`` or ``"thick"`` from the device table the design names for its driver (``driver_device_table``, else ``tx_device_table``, the design's ``oci_design_tx``: its own working figures, the rows
    ``dev_core_*`` and ``dev_thick_*``)."""
    return _devices.device_class(p, which)


def driver_circuit(profile: Profile | None = None):
    """The driver as its circuit, or None at the system level (``tx_driver_model`` ``"system"``, the default): the
    profile's ``tx_driver_topology`` (and a push-pull's ``tx_driver_side``) built from its response, the swing ``driver_swing_vpp``
    across the junction, the edge ``driver_edge_s`` (12.3 ps on the 2.5D crossing and 10 ps on the 3D one unless given, where the
    least-energy driver at 12.3 ps misses TDEC at TP2; the profile's notes) and the bit rate, on its loading (:func:`drive_load`),
    with the device class it takes (``"thick"`` for a thick-oxide inverter or its sides, ``"core"`` else), ``driver_fanout``,
    ``driver_c0_f``, ``driver_pn_mismatch`` and ``driver_n_max``; the system level's ``driver_ohm`` kept beside its output
    resistance. The transmit pad's network is designed with the circuit (:func:`_tx_termination`): a lumped clamp, which no termination moves, sized once; a bridged T-coil (the pad's default) co-optimized with the
    driver's width against the driver's own switch-level ladder, so the junction's step meets the edge and, seen through the OCI's
    reference receiver, settles within 1 % by 2 UI at the least energy (:func:`_tx_cooptimize`; its
    report :func:`driver_network_report`), from the circuit sized behind the T-coil designed against ``driver_ohm`` (or, where that
    refuses, sized for twice the edge as the search's seed); the other networks with coils at the fixed point, Brent's method on
    r_out(circuit sized on the network designed against r) - r from the circuit sized against ``driver_ohm``, to a relative step of
    1e-9, the drains' capacitance r_out c_out / r (a topology's r_out c_out is its width's constant).

    Raises
    ------
    ProfileConflict
        An unknown model or topology, the recorded crossing, or a Tx FFE (a switching driver of this step drives two levels; a
        driver's FFE is a segmented one, not built); behind a bridged T-coil, no T-coil within its bounds and no width meets the edge
        with the step settled (the least settling error found named, and the sizing's own refusal where it refused).
    UnrealizableResponse
        No circuit of the topology gives the response on the loading: the binding limit named.
    """
    from linkelf.core.signal.analog.driver_circuit import DRIVER_TOPOLOGIES, SIZINGS
    from linkelf.core.signal.analog.driver_contract import DriverResponse

    p = mrm_cpo_nrz_profile() if profile is None else profile
    model = _choice(p, "tx_driver_model", DRIVER_MODELS, "system")
    if model == "system":
        return None
    key = _driver_key(p)
    if key not in _DRIVER_CACHE:
        _DRIVER_CACHE[key] = _driver_circuit(p, DRIVER_TOPOLOGIES, SIZINGS, DriverResponse)
    return _DRIVER_CACHE[key][0]


def _driver_termination(p: Profile) -> tuple:
    """``(termination_ohm, c_core_f)`` the transmit pad's network was designed against where the driver's circuit was sized
    (:func:`driver_circuit`; a network with coils other than a T-coil at its fixed point, within 1e-6 of the circuit's own r_out
    and c_out), or ``(r_design_ohm, c_core_f, damping)`` a T-coil co-optimized with the driver (:func:`_tx_cooptimize`)."""
    driver_circuit(p)
    return _DRIVER_CACHE[_driver_key(p)][1]


def driver_network_report(profile: Profile | None = None) -> dict | None:
    """The transmit network's co-optimization (:func:`_tx_cooptimize`) where the driver is its circuit behind a bridged
    T-coil: the solution taken (its energy per bit, width, output resistance and capacitance, the edge at the junction, the
    settling error through the OCI's reference receiver, and the junction's own beside it with its sharpest ringing,
    the T-coil's design inputs and its coils, coupling, bridge and clamp), the other local solutions, the bounds and the tolerance;
    None at the system level and behind another pad network."""
    p = mrm_cpo_nrz_profile() if profile is None else profile
    if driver_circuit(p) is None:
        return None
    return _DRIVER_CACHE[_driver_key(p)][2]


def _driver_key(p: Profile) -> tuple:
    """The driver cache's key (:data:`_DRIVER_ROWS`, :data:`_DRIVER_TABLE_ROWS` and the named tables' digests)."""
    return (p.name, tuple(sorted((k, repr(p.value(k))) for k in _DRIVER_ROWS + tuple(k for k in _row_names(p)
                                                                                    if k in _DRIVER_TABLE_ROWS))), _devices.key(p))


def _driver_circuit(p, DRIVER_TOPOLOGIES, SIZINGS, DriverResponse):                     # noqa: N803 - the imports handed in
    """``(circuit, termination, report)``: :func:`driver_circuit`'s circuit, what the transmit pad's network it was sized behind was
    designed against, and the T-coil's co-optimization report (None where there is none)."""
    from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse

    model = _choice(p, "tx_driver_model", DRIVER_MODELS, "system")
    if model == "system":
        return None, (_num(p, "driver_ohm"), 0.0), None
    top = _choice(p, "tx_driver_topology", tuple(DRIVER_TOPOLOGIES), "push-pull")
    if equalizer_models(p)["tx_ffe"] != "off":
        raise ProfileConflict(f"{p.name}: the driver as its circuit drives two levels; a Tx FFE in it is a segmented driver, not built "
                              "(tx_ffe_model 'off' with tx_driver_model 'circuit')")
    side = _choice(p, "tx_driver_side", ("inverter", "stack", "thick inverter"), "stack")
    cls = DRIVER_TOPOLOGIES[top].device_class_of(side)                  # its topology's device class
    response = DriverResponse(_num(p, "driver_swing_vpp"), _num(p, "driver_edge_s"), _num(p, "f_b") * 1e9)
    options = {"fanout": _num(p, "driver_fanout"), "c0_f": _num(p, "driver_c0_f"), "pn_mismatch": _num(p, "driver_pn_mismatch"),
               "stated_r_out_ohm": _num(p, "driver_ohm"), "sizing": _choice(p, "driver_sizing", SIZINGS, "exact")}
    if top in ("stack", "push-pull"):
        options["n_max"] = int(_num(p, "driver_n_max"))
    if top == "push-pull":
        options["side"] = side
    device = _device(p, cls)

    def sized(term):
        return DRIVER_TOPOLOGIES[top].from_response(response, drive_load(p, half=top == "push-pull", termination=term), device,
                                                    **options)

    term = (_num(p, "driver_ohm"), 0.0)
    report = None
    pad = _choice(p, "tx_esd_topology", ESD_TOPOLOGIES, "tcoil")
    cooptimize = _integration(p) != "recorded" and pad == "tcoil"
    try:
        circuit = sized(term)
    except UnrealizableResponse as exc:
        if not cooptimize:
            raise
        # the search's seed: the circuit sized for twice the edge behind the same network, the edge then the profile's
        slow = DriverResponse(response.swing_v, 2.0 * response.edge_s, response.f_b_hz)
        try:
            seed = DRIVER_TOPOLOGIES[top].from_response(slow, drive_load(p, half=top == "push-pull", termination=term), device,
                                                        **options)
        except UnrealizableResponse:
            raise exc from None
        try:
            circuit, term, report = _tx_cooptimize(p, _with_edge(seed, response.edge_s), 1.0 / (_num(p, "f_b") * 1e9))
        except ProfileConflict as co:
            raise ProfileConflict(f"{co} (behind the T-coil designed against driver_ohm: {exc})") from exc
    else:
        if cooptimize:
            circuit, term, report = _tx_cooptimize(p, circuit, 1.0 / (_num(p, "f_b") * 1e9))
        elif _integration(p) != "recorded" and pad != "lumped":
            circuit, term = _tx_fixed_point(p, circuit, sized)
    t = _devices.choice(p, "driver").temperature_k
    if t == circuit.temperature_k:
        return circuit, term, report
    if top == "push-pull":
        return (dataclasses.replace(circuit, temperature_k=t, side_circuit=dataclasses.replace(circuit.side_circuit, temperature_k=t)),
                term, report)
    return dataclasses.replace(circuit, temperature_k=t), term, report


#: the transmit fixed point's relative step (:func:`_tx_fixed_point`), and the check of its result
_TX_RTOL = 1e-9
_TX_CHECK = 1e-6

#: the transmit network's co-optimization (:func:`_tx_cooptimize`, judged where the standard measures):
#: the junction's step through the OCI's reference receiver (its fourth-order Bessel-Thomson response, ``receiver_bt4_ghz``, the
#: filter TP2 reads through) settled within ``TX_SETTLE_TOL`` of its final value from ``TX_SETTLE_AFTER_UI`` past its 50 % crossing
#: (read on ``_CO_SPAN_UI`` unit intervals); the search's grid over the T-coil's three design inputs (damping, the capacitance it
#: compensates, the resistance it is designed against) and over the width, its zooms, and the step's samples while it searches (the
#: final check at the full count)
TX_SETTLE_TOL = 0.01
TX_SETTLE_AFTER_UI = 2.0
#: the junction's own ringing reported beside it (no floor): its largest part with a Q above ``TX_RING_Q_MAX``
#: (:func:`~linkelf.core.signal.analog.driver_contract.step_ringing`), unfiltered
TX_RING_Q_MAX = 1.0
_CO_SPAN_UI = 16.0
_CO_GRID = (3, 3, 7)
_CO_ZOOMS = 2
_CO_STARTS = 3
_CO_WIDTH_SPAN = 6.0
_CO_WIDTH_RATIO = 1.12
_CO_BISECT = 10
_CO_SEARCH_SAMPLES = 2 ** 12


def _with_edge(circuit, edge_s: float):
    """``circuit`` (and a push-pull's side) with its response's edge ``edge_s``, its width as it is."""
    def one(c):
        return dataclasses.replace(c, response=c.response._replace(edge_s=float(edge_s)))
    side = getattr(circuit, "side_circuit", None)
    return one(circuit) if side is None else dataclasses.replace(one(circuit), side_circuit=one(side))


def _co_side(circuit):
    """The single-ended circuit whose width the co-optimization moves: a push-pull's side, else the circuit."""
    return getattr(circuit, "side_circuit", circuit)


def _co_at(circuit, width_m: float, load):
    """``circuit`` at ``width_m`` on ``load`` (a push-pull's side at that width, both on the side's half-circuit load), its closed
    form's width on that load beside it."""
    side = _co_side(circuit)
    try:
        cf = type(side)._size(side.response, load, side.device, side.n, side.v_stage_v, side.fanout, v_bias=side.v_bias_v)
    except Exception:                                                     # noqa: BLE001 - the closed form refuses this load
        cf = None
    new = dataclasses.replace(side, width_m=float(width_m), load=load, width_closed_form_m=cf)
    return dataclasses.replace(circuit, load=load, side_circuit=new) if new is not circuit and hasattr(circuit, "side_circuit") else new


def _tx_reference_receiver():
    """The OCI's reference receiver's response H(f) (a callable of Hz): its fourth-order Bessel-Thomson at ``receiver_bt4_ghz``,
    the filter TP2's figures are read through (:func:`tp2_figures`), with that frequency, Hz."""
    from linkelf.core.operators.filters import bessel_thomson_3db_zpk, zpk_response
    from linkelf.profiles.tdec import tdec_profile

    bw = float(tdec_profile("OCI-1.0-200G-NRZ").value("receiver_bt4_ghz")) * 1e9
    zpk = bessel_thomson_3db_zpk(bw, 4)
    return (lambda f: zpk_response(f, zpk)), bw


def _co_steps(side, width_m: float, load, ui_s: float, *, samples: int | None = None) -> tuple:
    """``(t, junction, through the reference receiver)``: the side's switch-level ladder at ``width_m`` on ``load``
    (:meth:`~linkelf.core.signal.analog.driver_circuit._Stack._stack_ladder`), its pre-driver's pole before it, over
    :data:`_CO_SPAN_UI` unit intervals, its step at the junction and through :func:`_tx_reference_receiver`, each over its final
    value."""
    from linkelf.core.signal.analog.driver_contract import _FD_STEP_SAMPLES, _fd_step

    lad, r_sw = type(side)._stack_ladder(load, side.device, side.n, side.v_stage_v, float(width_m), v_bias=side.v_bias_v,
                                         swing=side.swing_v)
    t = np.linspace(0.0, _CO_SPAN_UI * ui_s, 8001 if samples else 32001)
    y, z = _fd_step(lad.check(), r_sw, t, 0.0, side.tau_pre_s, samples or _FD_STEP_SAMPLES, after=_tx_reference_receiver()[0])
    return t, y / y[-1], z / z[-1]


def _co_measure(side, width_m: float, load, ui_s: float, *, samples: int | None = None) -> tuple:
    """``(edge_20_80_s, settling)`` of the junction's step (:func:`_co_steps`): the edge the time the junction's step spends between
    20 and 80 % of its final value; the settling its settling error through the OCI's reference receiver
    (:func:`~linkelf.core.signal.analog.driver_contract.settling_error` from :data:`TX_SETTLE_AFTER_UI`) over
    :data:`TX_SETTLE_TOL`: settled at 1 or less. ``samples`` None: the full count, the edge then the circuit's own exact edge
    (:meth:`~linkelf.core.signal.analog.driver_circuit._Stack.edges_s`'s grid)."""
    from linkelf.core.signal.analog.driver_contract import settling_error, time_in_band

    t, y, z = _co_steps(side, width_m, load, ui_s, samples=samples)
    eps = settling_error(t, z, ui_s, after_ui=TX_SETTLE_AFTER_UI) / TX_SETTLE_TOL
    if samples:
        return time_in_band(t, y), eps
    edge = type(side)._exact_edge(load, side.device, side.n, side.v_stage_v, side.fanout, float(width_m), v_bias=side.v_bias_v,
                                  swing=side.swing_v)[0]
    return edge, eps


def _co_least_width(side, load, target_s: float, ui_s: float, w0: float, *, samples: int | None, start: float | None = None,
                    tried: list | None = None):
    """The narrowest width whose junction step meets the edge (at most ``target_s``) and settles (:data:`TX_SETTLE_TOL`) on ``load``,
    m, with its ``(edge, settling)``; None where no width from ``w0`` / :data:`_CO_WIDTH_SPAN` to ``w0`` times it does: up a log
    grid of ratio :data:`_CO_WIDTH_RATIO` through ``w0`` (from the grid's point at or below ``start`` where given) to the first width
    that meets both, then halving the step between it and the one before :data:`_CO_BISECT` times. ``tried``, a list: each width
    that meets the edge is added to it as ``(settling, width, edge)``, for a refusal to name the least settling found."""
    def ok(w):
        e, eps = _co_measure(side, w, load, ui_s, samples=samples)
        if tried is not None and e <= target_s:
            tried.append((eps, w, e))
        return (e <= target_s and eps <= 1.0), (e, eps)

    m = int(math.ceil(math.log(_CO_WIDTH_SPAN) / math.log(_CO_WIDTH_RATIO)))
    first = -m if start is None else max(-m, int(math.floor(math.log(float(start) / w0) / math.log(_CO_WIDTH_RATIO))))
    prev = None
    for i in range(first, m + 1):                       # the grid holds w0 itself, the width sized behind the stated driver
        w = w0 * _CO_WIDTH_RATIO ** i
        good, m = ok(w)
        if good:
            if prev is None:
                return w, m
            a, b, mb = prev, w, m
            for _ in range(_CO_BISECT):
                mid = math.sqrt(a * b)
                g, mm = ok(mid)
                a, b, mb = (a, mid, mm) if g else (mid, b, mb)
            return b, mb
        prev = w
    return None


def _tx_cooptimize(p: Profile, first, ui_s: float):
    """The driver and the transmit pad's bridged T-coil co-optimized (the ringing's root cause: the T-coil had been solved
    for a lumped source, the circuit's r_out and c_out, where the driver is a ladder). The network is solved as one: the T-coil's
    three design inputs (its damping, the capacitance it compensates and the resistance it is designed against, which
    fix its two coils, their coupling and its bridge; the clamp at its centre tap the pad's own) and the driver's width are chosen so
    the junction's step through the driver's own switch-level ladder (its output impedance, frequency dependent, as built; a
    push-pull's side on its half-circuit) meets the edge, at most ``driver_edge_s``, and, seen through the OCI's reference receiver
    (judged where the standard measures, the filter TP2 reads through), settles within :data:`TX_SETTLE_TOL` of its
    final value from :data:`TX_SETTLE_AFTER_UI` past its 50 % crossing (:func:`_co_measure`), at the least energy per bit. The
    junction's own ringing, unfiltered, is reported beside it with no floor.

    The search, deterministic: the T-coil's inputs within the bounds its own class states (:meth:`~linkelf.core.signal.analog.esd_circuit.BridgedTCoilEsd.free_variables`, about the network designed against ``first``,
    the circuit sized behind the stated ``driver_ohm``) on a grid of :data:`_CO_GRID` points (damping, capacitance, resistance on a
    log scale); at each, the narrowest width that meets both (:func:`_co_least_width`, on the step's :data:`_CO_SEARCH_SAMPLES`); the
    grid zoomed :data:`_CO_ZOOMS` times about each of its :data:`_CO_STARTS` lowest local least energies (a point no face neighbour
    beats); each such solution's width found again at the step's full count. The least energy is taken; the others are reported (several where the energy has
    several local least points, the 3D crossing's case). The ringing left is the network's: no damping is added that its parts do not
    hold.

    Returns ``(circuit, (r_design_ohm, c_core_f, damping), report)``.

    Raises
    ------
    ProfileConflict
        No T-coil within its bounds and no width meets both: the least settling error found, at its edge, named.
    """
    half = getattr(first, "topology", "") == "push-pull"
    side0 = _co_side(first)
    target = _num(p, "driver_edge_s")
    nominal = _section(p, "", (float(first.r_out_ohm), float(first.c_out_f)))[0].circuit
    c_esd = float(nominal.loading.c_esd_f)
    bounds = {v.name: (float(v.low), float(v.high)) for v in nominal.free_variables()}
    axes = (("damping", False), ("c_design_f", False), ("r_design_ohm", True))

    def coord(name, log, u):
        lo, hi = bounds[name]
        return lo * (hi / lo) ** u if log else lo + (hi - lo) * u

    def term_of(u):
        z, c, r = (coord(n, lg, x) for (n, lg), x in zip(axes, u))
        return (r, max(c - c_esd, 0.0), z)

    loads: dict = {}

    def load_of(u):
        key = tuple(round(x, 12) for x in u)
        if key not in loads:
            loads[key] = drive_load(p, half=half, termination=term_of(u))
        return loads[key]

    w0 = float(side0.width_m)
    seen: dict = {}
    tried: list = []                                    # (settling, width, edge, u) of every width that met the edge

    def least(u, samples=_CO_SEARCH_SAMPLES, start=None):
        key = (tuple(round(x, 12) for x in u), samples)
        if key not in seen:
            log: list = []
            seen[key] = _co_least_width(side0, load_of(u), target, ui_s, w0, samples=samples, start=start, tried=log)
            tried.extend((*x, u) for x in log)
        return seen[key]

    def energy(u, w):
        return float(_co_at(first, w, load_of(u)).energy_j_per_bit()["total"])

    steps = [1.0 / (n - 1) for n in _CO_GRID]
    grid = [tuple(i * st for i, st in zip(idx, steps)) for idx in np.ndindex(*_CO_GRID)]

    def cost(u, start=None):
        got = least(u, start=start)
        return math.inf if got is None else energy(u, got[0])

    costs = {u: cost(u) for u in grid}
    # the local least points of the grid (no face neighbour lower)
    def neighbours(u, st):
        for k in range(3):
            for d in (-1, 1):
                v = list(u)
                v[k] = round(v[k] + d * st[k], 12)
                if 0.0 - 1e-12 <= v[k] <= 1.0 + 1e-12:
                    yield tuple(min(max(x, 0.0), 1.0) for x in v)

    starts = [u for u in grid if np.isfinite(costs[u]) and all(costs[u] <= costs.get(v, math.inf) for v in neighbours(u, steps))]
    starts = sorted(starts, key=lambda u: (costs[u], u))[:_CO_STARTS]
    solutions = []
    for u in starts:
        st, cur = list(steps), u
        for _ in range(_CO_ZOOMS):
            st = [x / 2 for x in st]
            hint = least(cur)[0] / _CO_WIDTH_RATIO ** 4                  # a neighbour's least width is near its parent's
            pts = [tuple(min(max(c + (d - 1) * h, 0.0), 1.0) for c, d, h in zip(cur, ds, st)) for ds in np.ndindex(3, 3, 3)]
            cur = min(pts, key=lambda v: (cost(v, hint), v))
        # the search's least width found again at the step's full count, from a little below it
        full = least(cur, None, start=least(cur)[0] / _CO_WIDTH_RATIO ** 2)
        if full is not None:
            solutions.append((energy(cur, full[0]), cur, full))
    if not solutions:
        head = (f"{p.name}: no bridged T-coil within its bounds ({', '.join(f'{k} {a:.4g} to {b:.4g}' for k, (a, b) in bounds.items())}) "
                f"with a driver width from {w0 / _CO_WIDTH_SPAN * 1e6:.4g} to {w0 * _CO_WIDTH_SPAN * 1e6:.4g} um meets a "
                f"{target * 1e12:.4g} ps edge at the junction with its step through the reference receiver (Bessel-Thomson, "
                f"{_tx_reference_receiver()[1] / 1e9:.6g} GHz) settled to {100 * TX_SETTLE_TOL:g} % by {TX_SETTLE_AFTER_UI:g} UI "
                "past its crossing")
        if not tried:
            raise ProfileConflict(head + ": no width in the span meets the edge")
        eps, w, e, u = min(tried, key=lambda x: (x[0], x[1]))
        r_, c_, z_ = term_of(u)
        raise ProfileConflict(head + f": the least settling measure found is {eps:.3g} of its limit, at width {w * 1e6:.4g} um "
                              f"(edge {e * 1e12:.4g} ps), damping {z_:.4g}, {c_ + c_esd:.4g} F compensated, {r_:.4g} ohm")
    # distinct solutions: one per local least point, the same point reached twice kept once
    distinct = {}
    for e, u, full in sorted(solutions, key=lambda x: (x[0], x[1])):
        distinct.setdefault(tuple(round(x, 9) for x in u), (e, u, full))
    ranked = sorted(distinct.values(), key=lambda x: (x[0], x[1]))
    e, u, (w, (edge, eps)) = ranked[0]
    load = load_of(u)
    out = _co_at(first, w, load)

    def row(e_, u_, w_, edge_, eps_):
        from linkelf.core.signal.analog.driver_contract import settling_error, step_ringing

        r_, cc_, z_ = term_of(u_)
        t = load_of(u_).tcoils[0] if load_of(u_).tcoils else None
        c_ = _co_at(first, w_, load_of(u_))
        tt, yy, zz = _co_steps(side0, w_, load_of(u_), ui_s)
        rings = step_ringing(tt, yy, ui_s, after_ui=TX_SETTLE_AFTER_UI)
        sharp = max((x for x in rings if x[2] > TX_RING_Q_MAX), default=(0.0, math.nan, math.nan))
        return {"energy_j_per_bit": e_, "width_m": w_, "r_out_ohm": float(c_.r_out_ohm), "c_out_f": float(c_.c_out_f),
                "edge_20_80_s": edge_, "settling_error": settling_error(tt, zz, ui_s, after_ui=TX_SETTLE_AFTER_UI),
                "junction_settling_error": settling_error(tt, yy, ui_s, after_ui=TX_SETTLE_AFTER_UI),
                "settling_measure": eps_, "sharpest_ring": {"amplitude": sharp[0], "f_hz": sharp[1], "q": sharp[2]},
                "r_design_ohm": r_, "c_design_f": cc_ + c_esd, "damping": z_,
                "l_near_h": t.l_near_h if t else math.nan, "l_far_h": t.l_far_h if t else math.nan, "k": t.k if t else math.nan,
                "c_b_f": t.c_b_f if t else math.nan, "c_x_f": t.c_x_f if t else math.nan}

    report = {"chosen": row(e, u, w, edge, eps), "others": [row(e_, u_, w_, ed_, ep_) for e_, u_, (w_, (ed_, ep_)) in ranked[1:]],
              "bounds": bounds, "tolerance": TX_SETTLE_TOL, "after_ui": TX_SETTLE_AFTER_UI,
              "reference_receiver_hz": _tx_reference_receiver()[1], "ring_q_max": TX_RING_Q_MAX, "edge_target_s": target}
    return out, term_of(u), report


def _tx_fixed_point(p: Profile, first, sized):
    """The driver's circuit where the transmit pad's network is designed against its own output resistance and drains (module notes):
    Brent's method on r_out(``sized((r, K / r))``) - r, ``K`` the topology's r_out c_out (its width's constant), bracketed from
    ``first``'s r_out (the circuit sized against ``driver_ohm``) by steps of 1.25 either way, to a relative step of
    :data:`_TX_RTOL`; ``(circuit, (r, K / r))`` there, the circuit checked to give back the termination and the capacitance it was
    designed against within :data:`_TX_CHECK`.

    Raises
    ------
    ProfileConflict
        No termination near the first circuit's gives itself back, or the fixed point's circuit does not.
    """
    from scipy.optimize import brentq

    from linkelf.core.signal.analog.circuit_contract import UnrealizableResponse

    k_rc = float(first.r_out_ohm) * float(first.c_out_f)
    seen: dict = {}

    def at(r):
        if r not in seen:
            seen[r] = sized((r, k_rc / r))
        return seen[r]

    def mismatch(r):
        return float(at(r).r_out_ohm) - r

    r0 = float(first.r_out_ohm)
    try:
        g0 = mismatch(r0)
        a, b = r0, r0
        for _ in range(24):                             # out in steps of 1.25 the way the mismatch points, until it turns
            if g0 == 0:
                break
            a, b = b, b * (1.25 if g0 > 0 else 0.8)
            if mismatch(b) * g0 <= 0:
                break
        else:
            raise ProfileConflict(f"{p.name}: no termination near {r0:.6g} ohm is the driver circuit's output resistance behind the "
                                  f"transmit pad's {p.value('tx_esd_topology')!r} network designed against it")
        r = r0 if g0 == 0 else float(brentq(mismatch, min(a, b), max(a, b), xtol=_TX_RTOL * r0, rtol=_TX_RTOL))
    except UnrealizableResponse as e:
        raise ProfileConflict(f"{p.name}: the driver circuit and the transmit pad's {p.value('tx_esd_topology')!r} network designed "
                              f"against its output resistance have no fixed point near {r0:.6g} ohm: {e}") from None
    out = at(r)
    if not (abs(float(out.r_out_ohm) - r) <= _TX_CHECK * r and abs(float(out.c_out_f) - k_rc / r) <= _TX_CHECK * k_rc / r):
        raise ProfileConflict(f"{p.name}: the driver circuit at the transmit fixed point gives r_out {float(out.r_out_ohm):.9g} ohm "
                              f"and c_out {float(out.c_out_f):.9g} F, not the {r:.9g} ohm and {k_rc / r:.9g} F its pad's network was "
                              "designed against")
    return out, (r, k_rc / r)


def _push_pull(p: Profile, circuit) -> bool:
    """Whether the drive is a push-pull pair: the junction per leg then the half-circuit's (:func:`_electrode`)."""
    return circuit is not None and getattr(circuit, "topology", "") == "push-pull"


def _tx_jitter_extra(p: Profile, circuit=None) -> tuple:
    """The transmitter's jitter mechanisms past its random jitter, each from one source
    (:func:`tx_jitter_mechanisms`): the even-odd jitter ``tx_dcd_ui`` (a :class:`~linkelf.core.noise.jitter.DutyCycle`) and the
    periodic jitter ``tx_pj_ui`` at ``tx_pj_hz`` (a :class:`~linkelf.core.noise.jitter.PeriodicJitter`), stated numbers at both
    levels (with no clock path's circuit the supply's tone is not modelled, so the driver's circuit derives no periodic
    jitter; its supply sensitivity times ``tx_supply_tone_v`` is reported, :func:`tx_jitter_mechanisms`). ``circuit`` is not read:
    kept so the callers' form holds. A mechanism at 0 adds nothing, so rows at 0 leave the transmitter as it was."""
    out = []
    dcd = _num(p, "tx_dcd_ui")
    if dcd:
        out.append(NJ.DutyCycle(dcd))
    pj = _num(p, "tx_pj_ui")
    if pj:
        out.append(NJ.PeriodicJitter(((pj, _num(p, "tx_pj_hz")),)))
    return tuple(out)


def _supply_pj_ui(p: Profile, circuit) -> float:
    """The periodic jitter the driver's circuit would make from a tone on its supply, UI zero to peak: its supply sensitivity (s/V)
    times ``tx_supply_tone_v`` (V, zero to peak) over the UI. Reported, not applied."""
    return abs(float(circuit.supply_sensitivity_s_per_v)) * _num(p, "tx_supply_tone_v") * _num(p, "f_b") * 1e9


def tx_jitter_mechanisms(profile: Profile | None = None, circuit=None) -> tuple:
    """Every jitter mechanism of the design's transmitter, each once, with its source:
    ``(mechanism, value, unit, source, applied)`` rows, ``source`` one of ``"stated"`` (a profile row, named), ``"derived"``
    (the driver's circuit, ``circuit``), ``"waveform"`` (made by the network on the waveform, no figure) or ``"none"`` (not
    modelled at this level), each followed by its detail after a colon, ``applied`` whether the run draws it.

    The random jitter, the even-odd jitter and the periodic jitter are stated at both levels (the driver's circuit
    derives none of them; the serializer's clock makes the first two, and with no clock path's circuit the supply's tone is not
    modelled, so the circuit's supply sensitivity times ``tx_supply_tone_v`` is listed beside it as reported, not applied). The
    rise-fall skew (the pull-up's and the pull-down's strengths apart) is the circuit's alone: the system level's driver, a
    resistance behind an ideal step, has none. A Tx FFE's own taps (``tx_ffe_model`` ``"system"``, a driver of the system
    level) carry their jitter ``tx_ffe_tap_jitter_rms_ui`` and their skew ``tx_ffe_tap_skew_ui``, drawn on each tap; an ideal FFE's
    or none's, none. The data-dependent jitter is neither stated nor derived as a figure: the drive's network makes it on the
    waveform, at either level."""
    p = mrm_cpo_nrz_profile() if profile is None else profile
    rows = [("random (tx_rj_ui)", _num(p, "tx_rj_ui"), "UI RMS", "stated: tx_rj_ui", True),
            ("even-odd (tx_dcd_ui)", _num(p, "tx_dcd_ui"), "UI pp", "stated: tx_dcd_ui", True)]
    f = _num(p, "tx_pj_hz")
    rows.append((f"periodic at {f:g} Hz", _num(p, "tx_pj_ui"), "UI 0-pk", "stated: tx_pj_ui", True))
    if circuit is None:
        rows.append(("rise-fall skew", 0.0, "s", "none: the system level's driver has none", False))
    else:
        rows.append((f"periodic at {f:g} Hz from the supply's tone", _supply_pj_ui(p, circuit), "UI 0-pk",
                     "derived: the driver circuit's supply sensitivity times tx_supply_tone_v, reported, not applied ("
                     "no clock path's circuit, the supply's tone not modelled)", False))
        rows.append(("rise-fall skew", float(circuit.skew_s), "s", "derived: the driver circuit's pull-up and pull-down apart "
                     "(0 for a push-pull pair, whose every transition is one side's pull-up and the other's pull-down)", True))
    ffe = equalizer_models(p)["tx_ffe"]
    if ffe == "system":
        skew = tuple(float(x) for x in np.ravel(p.value("tx_ffe_tap_skew_ui")))
        rows.append(("Tx FFE tap jitter (tx_ffe_tap_jitter_rms_ui)", _num(p, "tx_ffe_tap_jitter_rms_ui"), "UI RMS",
                     "stated: tx_ffe_tap_jitter_rms_ui, each tap's own", True))
        rows.append(("Tx FFE tap skew (tx_ffe_tap_skew_ui)", max((abs(x) for x in skew), default=0.0), "UI",
                     f"stated: tx_ffe_tap_skew_ui, each tap's own, the largest of {skew!r}", True))
    else:
        rows.append(("Tx FFE tap jitter", 0.0, "UI RMS", f"none: the Tx FFE is {ffe} (its taps carry no jitter of their own)", False))
    rows.append(("data-dependent", math.nan, "", "waveform: the drive's network makes it on the waveform, at either level", True))
    rows.append(("receiver clock random (rx_clock_rj_ui)", _num(p, "rx_clock_rj_ui"), "UI RMS", "stated: rx_clock_rj_ui", True))
    return tuple({"mechanism": m, "value": v, "unit": u, "source": s, "applied": a} for m, v, u, s, a in rows)


def _transmitter(p: Profile, tb: TimeBase, prefix: str, wavelength_nm: float, *, tx_jitter: bool = True, laser_noise: bool = True,
                 thermal: bool = True, bus: dict | None = None, by_response: bool = False,
                 reflections: bool = False) -> tuple[list, list]:
    """One lane's transmitter to TP2 and its laser's feed: ``(through, feed)``; ``bus``, :func:`_bus_tails`, when the neighbour rings
    are blocks on its light (their mean off the flat bus loss, their share off the ring's input); ``by_response``, the ring takes
    its drive's network as its response (:func:`_ring_by_response`), a neighbour's lane beside its copy on the bus; ``reflections``,
    the module's own coherent pair after TP2's losses (:func:`_module_reflections`)."""
    if p.value("tx_jitter_mode") not in ("edge", "pulse"):
        raise ProfileConflict(f"{p.name}: tx_jitter_mode is 'edge' or 'pulse', not {p.value('tx_jitter_mode')!r}")
    if int(_num(p, "n_levels")) != 2:
        raise ProfileConflict(f"{p.name}: the micro-ring design is NRZ, two levels; the profile's n_levels is {p.value('n_levels')}")
    r = _num(p, "driver_ohm")
    ffe = _driver_ffe(p, tb, f"{prefix}tx_ffe")
    if ffe is not None and not tx_jitter:
        ffe = ffe.quiet()
    # the driver as its circuit on every lane, a neighbour's as the victim's: its block, or its linear part in the ring's
    # response where the lane runs by response (:func:`_ring_by_response`)
    drive = driver_circuit(p)
    circuit = drive if not by_response else None
    extra = _tx_jitter_extra(p) if tx_jitter else ()                   # stated at both levels
    # a driver's FFE retimes each tap on the clock's edge at the output, so the transmitter's jitter acts there
    amp = 0.5 if circuit is not None else 0.5 * _num(p, "driver_swing_vpp") / _dc_transfer(p, drive)
    tx = PamTransmitter(f"{prefix}tx", tb, n_levels=2, amplitude_v=amp,
                        jitter_rj_ui=_num(p, "tx_rj_ui") if tx_jitter else 0.0, jitter_mode=str(p.value("tx_jitter_mode")),
                        jitter_point="symbol" if ffe is None else "output", **({} if ffe is None else {"ffe": ffe}),
                        **({"jitter_extra": extra} if extra else {}))
    driver = TxPort(f"{prefix}driver", r_ohm=r) if circuit is None else SwitchingDriver(f"{prefix}driver", tb, circuit)
    rungs = [] if circuit is None else [b for j, (rr, cc) in enumerate(driver.rungs, start=1)        # a stack's inner switches
                                         for b in (SeriesImpedance(f"{prefix}driver_switch_{j}", r_ohm=rr, per_leg=True),
                                                   shunt_c(f"{prefix}driver_node_{j}", cc, per_leg=True))]
    losses = _losses(p, reflections=reflections)
    share, tx_db = (1.0, losses["tx_db"]) if bus is None else (bus["mean_product"], losses["tx_db"] - bus["loss_db"])
    if by_response:
        through = [tx, _ring_by_response(p, tb, f"{prefix}ring", wavelength_nm, thermal=thermal, drive=drive),
                   OpticalAttenuator(f"{prefix}tx_path", loss_db=tx_db)]
    else:
        through = [tx, driver, *rungs, *_section(p, prefix), _ring(p, tb, f"{prefix}ring", wavelength_nm, thermal=thermal, input_scale=share,
                                                          half=_push_pull(p, circuit)),
                   OpticalAttenuator(f"{prefix}tx_path", loss_db=tx_db)]
    if reflections:
        through.append(_module_reflections(p, tb, f"{prefix}tx_mpi"))
    return through, _laser_feed(p, tb, prefix, wavelength_nm, noise=laser_noise)


def _dispersion(p: Profile, which: str | None) -> dict:
    """The fiber's dispersion keywords: its own at the lane's wavelength (None), or the plant's extreme over its length."""
    if which is None:
        return {"zero_dispersion_wavelength_nm": _num(p, "fiber_zero_dispersion_wavelength_nm"),
                "zero_dispersion_slope_ps_per_nm2_km": _num(p, "fiber_zero_dispersion_slope_ps_per_nm2_km")}
    if which not in ("min", "max"):
        raise ValueError(f"dispersion is None, 'min' or 'max', not {which!r}")
    lo, hi = (float(x) for x in p.value("dispersion_ps_per_nm"))
    return {"dispersion_ps_per_nm_km": (lo if which == "min" else hi) / (_num(p, "fiber_length_m") / 1e3), "slope_ps_per_nm2_km": 0.0}


def _module_reflections(p: Profile, tb: TimeBase, name: str) -> Reflections:
    """A module's own pair: its edge coupler and its pigtail connector, ``module_reflectance_db`` each, the pigtail's
    length apart, a round trip of some 5 ns against the laser's 0.32 us coherence time, so coherent: the copy beats with the signal
    at the pair's phase (``module_reflection_phase_rad``: the pigtail's own, or a corner's), within +-2 sqrt(R1 R2) of the power.
    Its points' (1 - R) losses are in the module's coupler and pigtail losses (``through_loss=False``)."""
    r = _num(p, "module_reflectance_db")
    phase = p.value("module_reflection_phase_rad")
    return Reflections(name, tb, ReflectionPair(r, r, _num(p, "pigtail_length_m"), phase_rad=phase if isinstance(phase, str) else float(phase)),
                       through_loss=False)


def _plant_points(p: Profile) -> list[tuple[float, float]]:
    """The plant's reflection points, ``(position m, reflectance dB)``: the transmitter's at 0, the plant's connections at their
    places, the receiver's at the fiber's end."""
    length = _num(p, "fiber_length_m")
    inner = [(float(x), _num(p, "connection_reflectance_db")) for x in p.value("plant_connection_positions_m")]
    if not all(0.0 < x < length for x, _ in inner) or any(b[0] <= a[0] for a, b in zip(inner, inner[1:])):
        raise ProfileConflict(f"{p.name}: plant_connection_positions_m rise inside the fiber's 0 to {length:g} m")
    return [(0.0, _num(p, "tx_reflectance_db")), *inner, (length, _num(p, "rx_reflectance_db"))]


def _plant_reflections(p: Profile, tb: TimeBase, name: str) -> Reflections:
    """The plant's reflections: a pair for every two of its points (:func:`_plant_points`), its copy a round trip
    2 n_g d / c late, its field sqrt(R1 R2) times the loss between its points taken twice: the fiber's own
    (``plant_fiber_loss_db_per_km``) and the connections strictly between them, each the rest of the plant's loss shared evenly
    (a reflection at a connection's face does not pass its loss), so the transmitter's and the receiver's pair takes the plant's
    2.5 dB twice. Its round trip, 4.9 us at 500 m, is fifteen of the laser's coherence times (1 / (pi 1 MHz)), so its copy's carrier
    is independent of the signal's: the beat is the laser's phase noise turned into intensity noise of variance 2 R1 R2 P_s P_d, a
    Lorentzian two linewidths wide (Gimlett and Cheung). The connections' pairs are shorter, incoherent too, and their round trips
    apart. The points' (1 - R) losses are in the plant's loss."""
    points = _plant_points(p)
    length, total = _num(p, "fiber_length_m"), _num(p, "plant_loss_db")
    inner = len(points) - 2
    alpha = _num(p, "plant_fiber_loss_db_per_km") if inner else total / (length / 1e3)
    each = (total - alpha * length / 1e3) / inner if inner else 0.0
    if each < 0.0:
        raise ProfileConflict(f"{p.name}: the fiber's own loss passes the plant's {total:g} dB")
    pairs = []
    for i in range(len(points)):
        for j in range(i + 1, len(points)):
            d = points[j][0] - points[i][0]
            one_way = alpha * d / 1e3 + each * (j - i - 1)
            pairs.append(ReflectionPair(points[i][1], points[j][1], d, attenuation_db_per_km=one_way / (d / 1e3), phase_rad="carrier"))
    return Reflections(name, tb, tuple(pairs), through_loss=False)


def _plant(p: Profile, tb: TimeBase, prefix: str, wavelength_nm: float, dispersion: str | None, *, reflections: bool = True,
           reflect: bool = False) -> list:
    """The fiber and the plant's loss, TP2 to TP3; then the receiver's losses and the drop ring at the victim's carrier. ``reflect``:
    the plant's reflections after its loss and the receiving module's own pair after its losses (the victim's lane
    only); ``reflections``, whether the link holds them (the plant's multipath penalty a loss only without)."""
    losses = _losses(p, reflections=reflections)
    own, _ = _wavelengths(p)
    fsr = SPEED_OF_LIGHT_M_S / (_num(p, "ring_group_index") * 2 * math.pi * _num(p, "ring_radius_m"))
    return [SingleModeFiber(f"{prefix}fiber", tb, length_m=_num(p, "fiber_length_m"), attenuation_db_per_km=0.0, wavelength_nm=float(wavelength_nm),
                            **_dispersion(p, dispersion)),
            OpticalAttenuator(f"{prefix}{PLANT}", loss_db=losses["plant_db"]),
            *([_plant_reflections(p, tb, f"{prefix}plant_mpi")] if reflect else []),
            OpticalAttenuator(f"{prefix}rx_path", loss_db=losses["rx_in_db"]),
            *([_module_reflections(p, tb, f"{prefix}rx_mpi")] if reflect else []),
            RingFilter(f"{prefix}demux", tb, _num(p, "demux_fwhm_hz"), q_intrinsic=_num(p, "demux_q_intrinsic"), resonance_hz=_hz(own),
                       port="drop", fsr_hz=fsr),
            OpticalAttenuator(f"{prefix}rx_waveguide", loss_db=losses["rx_waveguide_db"])]


def _ctle(p: Profile, tb: TimeBase) -> Ctle:
    """The CTLE at its system level, or at the circuit level the profile's ``ctle_topology`` rows name (V*
    0.3 V), one row away."""
    g = _P._numbers_of(p, "g_DC")
    ctle = Ctle("ctle", tb, CtleStage(np.full(g.size, _num(p, "f_z") * 1e9), np.full(g.size, _num(p, "f_p1") * 1e9),
                                      np.full(g.size, _num(p, "f_p2") * 1e9), g), discretization="bilinear")
    ctle = ctle.with_settings(index=int(np.argmin(np.abs(g - STRESS_REFERENCE_DB))))
    return at_circuit_level(ctle, p) if "ctle_topology" in p.parameters else ctle


def ctle_candidates(p: Profile, ctle: Ctle) -> list[int]:
    """The CTLE's settings the search ranks: those whose peaking in the link's band is within ``ctle_peaking_max_db``."""
    limit = _num(p, "ctle_peaking_max_db")
    out = [k for k in range(ctle.n_settings) if float(ctle.with_settings(index=k).peaking_db) <= limit + 1e-9]
    if not out:
        raise ProfileConflict(f"{p.name}: no CTLE setting has a peaking within ctle_peaking_max_db {limit:g} dB")
    return out


def neighbour_copy(pd: Photodetector, name: str, *, shot_noise: bool = True) -> Photodetector:
    """A copy of the photodiode for a neighbour's light (module notes): its responsivity and its own response, the transit term its
    circuit solved from its bandwidth, the shot noise of its own photocurrent (the neighbour's leaked light is
    detected by the same junction, so its current carries its own 2 q i), no dark current (the diode's one dark current is the
    victim's block's) and no capacitance of its own (the port it joins before carries the diode's one C_PD for every lane's
    current). The transit term keeps the diode's form: the pole of a photodiode by its figures, or the uniform form of a device by
    its geometry, at the same -3 dB frequency. ``shot_noise=False``: the copy noiseless."""
    if pd.transit_hz is None:
        raise ValueError(f"{pd.name}: a copy for the neighbours takes the circuit form's transit term (c_pd_f with bandwidth_hz)")
    if pd.transit_form not in ("pole", "uniform"):
        raise ValueError(f"{pd.name}: a copy for the neighbours takes the pole or the uniform form of the transit term")
    from linkelf.core.signal.optical.photodetector import transit_bandwidth_hz

    form = str(pd.transit_form)
    tau = float(transit_bandwidth_hz(form=form, transit_time_s=1.0)) / float(pd.transit_hz)       # f = c / tau in either form
    return Photodetector(name, pd.timebase, responsivity_a_per_w=pd.responsivity_a_per_w, shot_noise=bool(shot_noise),
                         transit_time_s=tau, transit_form=form)


def mrm_cpo_nrz_link(profile: Profile | None = None, *, corner: str = "nominal", dispersion: str | None = None, neighbours: bool = True,
                     tx_jitter: bool = True, laser_noise: bool = True, thermal: bool = True, samples_per_ui: int | None = None,
                     neighbour_shot_noise: bool = True, bus_rings: bool = True, reflections: bool = True) -> Link:
    """The micro-ring co-packaged NRZ link end to end at neutral settings (module notes).

    Parameters
    ----------
    profile : Profile, optional
        Default :func:`~linkelf.profiles.mrm_cpo_nrz.mrm_cpo_nrz_profile`.
    corner : str, default "nominal"
        One of :data:`~linkelf.profiles.mrm_cpo_nrz.CORNERS`.
    dispersion : {None, "min", "max"}, default None
        The fiber's own dispersion at each lane's wavelength, or the plant's extreme.
    neighbours : bool, default True
        The group's other three lanes as aggressors at the photodiode.
    tx_jitter, laser_noise, thermal : bool, default True
        The transmitters' random jitter, the lasers' RIN and phase noise, the rings' thermal state.
    samples_per_ui : int, optional
        Default the profile's ``M``. :func:`~linkelf.system.config.configure` takes the link with a profile of the same ``M``, so
        :func:`~linkelf.system.build.build_link` offers no other: the rate is the profile's (``mrm_cpo_nrz_profile(M=16)``).
    neighbour_shot_noise : bool, default True
        The shot noise of the neighbours' photocurrent in the photodiode (:func:`neighbour_copy`); False, the link
        without them.
    bus_rings : bool, default True
        The transmit bus's neighbour rings on the victim's light, driven by the neighbours' own data (module notes),
        their mean off the flat bus loss; False, or no neighbours, the link without them (the flat loss whole).
    reflections : bool, default True
        The victim's lane's reflections (module notes): the plant's, ``plant_mpi``, and each module's own pair,
        ``tx_mpi`` and ``rx_mpi``, the plant's multipath penalty then no loss; False, the link without them.

    Returns
    -------
    Link
        The victim's lane on the through path, ``cdr`` routed to the sampler, the neighbours as aggressor paths ``a1`` to ``a3``.
    """
    p = _profile(profile, corner)
    tb = _timebase(p, samples_per_ui)
    m = tb.samples_per_ui
    own, others = _wavelengths(p)
    f_b = _num(p, "f_b") * 1e9
    bus = _bus_tails(p) if neighbours and bus_rings else None
    tx, feed = _transmitter(p, tb, "", own, tx_jitter=tx_jitter, laser_noise=laser_noise, thermal=thermal, bus=bus,
                            reflections=reflections)
    ctle = _ctle(p, tb)
    train = _train_ui(p, f_b)
    rj = _num(p, "rx_clock_rj_ui")
    ppm = _num(p, "rx_clock_offset_ppm")
    budget = mrm_cpo_nrz_power_budget(p, reflections=reflections)
    sampler = Sampler("sampler", tb, phase_samples=float(m // 2 + 2 * m), timing_input=True, edge_samples=True, max_offset_ui=0.75,
                      jitter_rj_ui=rj, jitter_extra=(NJ.FrequencyOffset(ppm),) if ppm else (), offset_wrap=True)
    pd_blocks = _photodiode(p, tb)
    h0 = 0.5 * _num(p, "tia_z_t_ohm") * float(pd_blocks[0].responsivity_a_per_w) * float(np.diff(budget["pd_w"])[0])
    dfe = _dfe(p, tb, h0 * P.pam_levels(2), train)
    rx_ffe = _rx_ffe(p, tb)
    crossing, tia = _rx_front(p, tb)
    rx = [*_plant(p, tb, "", own, dispersion, reflections=reflections, reflect=reflections), *pd_blocks, *crossing,
          tia, SlowCorner("ac", AcCoupling(1.0 / (2 * math.pi * AC_LOAD_OHM * _num(p, "ac_corner_hz")), AC_LOAD_OHM), tb),
          ctle, *([] if rx_ffe is None else [rx_ffe]), sampler, dfe]
    link = Link.chain(*tx, *rx, feeds={} if bus is not None else {"ring.carrier": feed})
    if neighbours:
        pd = link.blocks["pd"]
        into = "ring.carrier"
        for i, lam in enumerate(others):
            pre = f"a{i + 1}_"
            a_tx, a_feed = _transmitter(p, tb, pre, lam, tx_jitter=tx_jitter, laser_noise=laser_noise, thermal=False,
                                        by_response=bus is not None)
            link.add_aggressor(f"a{i + 1}", [*a_tx, *_plant(p, tb, pre, lam, dispersion, reflections=reflections), neighbour_copy(pd, f"{pre}pd", shot_noise=neighbour_shot_noise)],
                               join_before="pd_out")
            link.add_feed(f"{pre}ring.carrier", a_feed)
            if bus is not None:                       # the neighbour's ring on the victim's light, on its own data
                copy = dataclasses.replace(a_tx[0].quiet(), name=f"{pre}bus_tx")
                link.add_feed(into, [copy, _bus_ring(p, tb, f"{pre}bus_ring", lam, own, drive=driver_circuit(p))], symbols_of=f"a{i + 1}")
                into = f"{pre}bus_ring.carrier"
        if bus is not None:
            link.add_feed(into, feed)
    update, latency = int(_num(p, "cdr_update_ui")), int(_num(p, "cdr_latency_ui"))
    kp, ki = loop_gains(_num(p, "cdr_corner_hz"), f_b, update, damping=_num(p, "cdr_damping"))
    if str(p.value("cdr_detector")) != "bb":
        raise ProfileConflict(f"{p.name}: the design's clock recovery is bang-bang ('bb'), not {p.value('cdr_detector')!r}")
    mode = str(p.value("cdr_mode")) if "cdr_mode" in p.parameters else "live"
    locked = {"mode": mode, "lock_from": "measure"} if mode != "live" else {}    # the S-curve read again, its tangent
    link.blocks[CDR] = DigitalCdr(CDR, tb, kp=kp, ki=ki, detector="bb", update_ui=update, latency_ui=latency, n_levels=2,
                                  pi_steps_per_ui=_num(p, "cdr_pi_steps_per_ui"), observe="dfe",
                                  train_ui=train, **locked)
    link.add_route(CDR, "sampler", "timing", latency)
    return _lane_powers_applied(p, link)              # the neighbours' received power over the victim's (none by default)


def mrm_cpo_nrz_transmitter(profile: Profile | None = None, *, corner: str = "nominal", samples_per_ui: int | None = None,
                            tx_jitter: bool = True, laser_noise: bool = True, thermal: bool = True, reflections: bool = True,
                            rin_test: bool = False, rin_test_phase_rad: float | None = None) -> Link:
    """The victim's transmitter to TP2 alone (the external laser source, the drive, the ring and the transmit losses), on the
    profile's TDEC grid ``tdec_samples_per_ui`` unless ``samples_per_ui`` is given: what the transmitter's checks take.

    ``reflections``: the module's own pair before TP2, ``tx_mpi`` (module notes); False, the transmitter before that
    decision. ``rin_test``: past TP2, ``rin_reflector``, the OCI's RIN test's reflector (``rin_test_return_loss_db`` of return
    loss, ``rin_test_reflector_m`` away, an assumption) and the transmitter's own reflectance ``tx_reflectance_db``, a coherent
    pair, at ``rin_test_phase_rad`` (default the pair's own carrier phase)."""
    p = _profile(profile, corner)
    tb = _timebase(p, int(_num(p, "tdec_samples_per_ui")) if samples_per_ui is None else samples_per_ui)
    through, feed = _transmitter(p, tb, "", _wavelengths(p)[0], tx_jitter=tx_jitter, laser_noise=laser_noise, thermal=thermal,
                                 reflections=reflections)
    if rin_test:
        from linkelf.system.tdec import _rin_reflector

        through.append(_rin_reflector(p, tb, "carrier" if rin_test_phase_rad is None else float(rin_test_phase_rad)))
    return Link.chain(*through, feeds={"ring.carrier": feed})


# ------------------------------------------------------------------ the transmitter's figures at TP2

@runs_already_tracked                     # the OCI's transmitter measurement: its stress, already tracked
def tp2_figures(tx: Link, profile: Profile | None = None, *, periods: int = 4, rin_periods: int = 32, seed: int = 0,
                rin_links: Mapping[str, Link] | None = None) -> dict:
    """The transmitter's figures at TP2 against the OCI's rows (module notes of :mod:`linkelf.profiles.tdec`): those of
    :func:`~linkelf.system.tdec.run_tdec`, every row judged, with the design's own driver and jitter beside them. From time-domain
    captures of its light through the OCI's reference receiver (an O/E converter of 1 A/W and 1 ohm and a fourth-order
    Bessel-Thomson response at ``receiver_bt4_ghz``): TDEC on SSPR and PRBS13 (:func:`~linkelf.core.analysis.optical.tdec.tdec`),
    the row's TDEC the SSPR one and the two's difference against the OCI's 0.4 dB, the OMA, extinction ratio and average power on
    PRBS13, the transition time and the overshoot on SSPR (the overshoot judged at a hit ratio of 1e-2, an assumption: the OCI
    gives none; 1e-4 reported beside it), RIN_OMA on PRBS13 (its noise on the outer levels, Equation (180-21)'s form).

    RIN_OMA: the OCI measures it with 21.4 dB of return loss (Table 2-2, note 6). ``rin_links``, the transmitter with the test's
    reflector (:func:`mrm_cpo_nrz_transmitter` with ``rin_test``) by a label, its reflector's phase say: RIN_OMA read on each
    (``rin_oma_reflector``), the worst the row's figure, ``rin_oma_db_per_hz``, its label ``rin_oma_label``, and the figure
    with no reflector beside it (``rin_oma_no_reflector_db_per_hz``). None: the figure with no reflector, as
    before.

    ``periods`` whole periods of each pattern are captured after one period that settles the run (the AC-free optical path holds no
    slower state but the rings' thermal pole, balanced at the mean); RIN_OMA reads ``rin_periods`` of PRBS13 in histogram windows
    1 UI wide where each level's slope is least within the long runs' centres
    (:func:`~linkelf.core.analysis.optical.signal_checks.rin_xoma_windows`, P802.3dj D3.3 180.9.13's rule;
    some 30 UI a period, 60 at the ranges' whole 2 UI, so a few periods leave the noise's RMS some 0.3 to 0.4 dB loose), with
    its standard error from the periods' spread (``rin_oma_se_db``); the reading in windows 2 UI wide (the ranges' whole, the earlier reading) beside it, ``rin_oma_2ui_db_per_hz`` (and with ``rin_links`` the worst of its phases)."""
    from linkelf.system.tdec import run_tdec

    p = mrm_cpo_nrz_profile() if profile is None else profile
    out = dict(run_tdec(tx, _OCI_NAME, periods=periods, rin_periods=rin_periods, seed=seed, rin_links=rin_links).values)
    out["oci"] = judge_tp2(out)
    circuit = driver_circuit(p)                                  # the driver's level and every jitter mechanism, once
    out["tx_driver_model"] = "system" if circuit is None else "circuit"
    out["tx_jitter"] = tx_jitter_mechanisms(p, circuit)
    if circuit is not None:
        out["driver_circuit"] = {"topology": circuit.topology, "figures": circuit.figures().rows()}
    return out


def judge_tp2(figures: Mapping) -> list:
    """Each OCI transmitter row the figures reach: the row, the figure and whether it is met."""
    from linkelf.system.tdec import _judge

    return [{"quantity": c.quantity, "bound": c.bound, "limit": c.limit, "unit": c.unit, "value": c.value, "met": c.met}
            for c in _judge(figures, _oci_rows())]


# ------------------------------------------------------------------ the receiver's settings, the search and the loop

def _reflects(link: Link) -> bool:
    """Whether the link holds reflections: a :class:`~linkelf.blocks.Reflections` block."""
    return any(isinstance(b, Reflections) for b in link.blocks.values())


def _reflection_fill_ui(link: Link) -> int:
    """The UIs before every reflection's copy has arrived: the longest round trip of a
    :class:`~linkelf.blocks.Reflections` block whose copies are applied, in whole UIs; 0 with none. The run's first round trip holds no
    copy: there was no light before the run."""
    fill = 0
    for el in link.blocks.values():
        if isinstance(el, Reflections) and not el.bypass:
            applied = tuple(range(len(el.pairs))) if el.copied is None else el.copied
            if applied:
                d = el.delays_samples()
                fill = max(fill, -(-max(d[k] for k in applied) // el.timebase.samples_per_ui))
    return int(fill)


def _corner_settle_ui(link: Link) -> int:
    """The AC coupling's settling, in UI: the training's :data:`~linkelf.system._designs.nrz_optical_reference.TRAIN_TIME_CONSTANTS`
    of the slowest corner's time constant; 0 with none."""
    best = 0
    for el in link.blocks.values():
        if isinstance(el, SlowCorner) and not el.bypass:
            best = max(best, int(math.ceil(TRAIN_TIME_CONSTANTS * float(el.coupling.tau_s) / el.timebase.ui_s)))
    return best


def _reflection_settle_ui(link: Link) -> int:
    """The UIs a count waits for the reflections: the longest round trip (:func:`_reflection_fill_ui`), then the AC
    coupling's settling after the copies' arrival (:func:`_corner_settle_ui`) and 20,000 UI more; 0 with no reflection."""
    fill = _reflection_fill_ui(link)
    return fill + _corner_settle_ui(link) + _TD_AFTER_TRAINING if fill else 0


def _count_span(p: Profile, n_ui: int) -> dict:
    """A count's span against the laser's coherence time, 1 / (pi linewidth): the plant's beat is slow (its
    correlation time 1 / (2 pi linewidth)), so a count holds about as many independent states of it as it spans coherence times; the
    batch means that widen a count's interval where its errors cluster (:func:`~linkelf.core.analysis.measure.error_clustering`) are
    each ``batch_coherence_times`` long, longer than the beat's correlation, so a clustering the beat makes is in the interval."""
    from linkelf.core.analysis.measure import CLUSTERING_BATCHES

    span = float(n_ui) / (_num(p, "f_b") * 1e9)
    lw = _num(p, "els_linewidth_hz")
    tc = 1.0 / (math.pi * lw) if lw > 0 else math.inf
    return {"ui": int(n_ui), "span_us": span * 1e6, "coherence_time_us": tc * 1e6, "coherence_times": span / tc,
            "beat_correlation_times": span * 2 * math.pi * lw, "batches": CLUSTERING_BATCHES,
            "batch_coherence_times": span / tc / CLUSTERING_BATCHES}


def _count(conf: ConfiguredLink, settings: Mapping, target: float, n_symbols: int, *, seed: int, loop: bool,
           stimulus: Stimulus | None = None, record=(), settle_ui: int | None = None) -> tuple:
    """A time-domain count (:func:`~linkelf.system._designs.nrz_optical_reference._count`) that also waits for the link's reflections:
    by default after the training and 20,000 UI, or after the longest round trip, the AC coupling's settling and
    20,000 UI (:func:`_reflection_settle_ui`), the later; with no reflection, the shared count's as before. A ``settle_ui`` given
    shorter than the reflections' wait is warned of: the count then holds UIs before every copy has arrived and settled. Returns
    ``(Count, result, settle_ui)``."""
    wait = _reflection_settle_ui(conf.link)
    if wait:
        if settle_ui is None:
            blocks = conf.link.blocks
            trained = max(int(getattr(blocks.get(CDR), "train_ui", None) or 0), int(getattr(blocks.get("dfe"), "train_ui", None) or 0))
            settle_ui = max(trained + _TD_AFTER_TRAINING, wait)
        elif int(settle_ui) < wait:
            warnings.warn(f"settle_ui {int(settle_ui)} is shorter than the reflections' wait, {wait} UI (their longest round trip, the "
                          "AC coupling's settling and 20,000 UI): the count holds UIs before every copy has arrived and settled",
                          LinkElfWarning, stacklevel=2)
    return _shared_count(conf, settings, target, n_symbols, seed=seed, loop=loop, stimulus=stimulus, record=record, settle_ui=settle_ui)


def _plants(link: Link) -> list[str]:
    return [n for n in link.blocks if n == PLANT or n.endswith(f"_{PLANT}")]


def _at_power(conf: ConfiguredLink, settings: Mapping, x_db: float) -> tuple[ConfiguredLink, dict]:
    """The link with every lane's plant attenuator moved by ``-x_db`` (the received power moved by ``x_db``, every wavelength's
    together, as a test's attenuator in the fiber moves it) and the slicer's levels with the photocurrent; past the plant's own
    loss the lasers' powers rise by the rest, the rings' balance with them."""
    k = 10.0 ** (x_db / 10.0)
    s = dict(settings)
    if "dfe.levels_v" in settings:
        s["dfe.levels_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.levels_v"]))
    link = conf.link
    change: dict = {}
    rest = 0.0
    for n in _plants(link):
        loss = float(link.blocks[n].loss_db) - float(x_db)
        rest = max(rest, -loss)
        change[n] = dataclasses.replace(link.blocks[n], loss_db=max(loss, 0.0))
    if rest > 0:
        for n, b in link.blocks.items():
            if isinstance(b, CwLaser):
                change[n] = dataclasses.replace(b, power_dbm=float(b.power_dbm) + rest)
            elif isinstance(b, MicroRing) and b.mean_absorbed_w is not None:
                change[n] = dataclasses.replace(b, mean_absorbed_w=float(b.mean_absorbed_w) * 10.0 ** (rest / 10.0))
    return _replaced(conf, change), s


def _mixed(p: Profile) -> bool:
    """Whether a mixed-signal equalizer is in the link: the Tx FFE or the Rx FFE on, or the DFE at its system level."""
    m = equalizer_models(p)
    return m["tx_ffe"] != "off" or m["rx_ffe"] != "off" or m["rx_dfe"] == "system"


def _solved(conf: ConfiguredLink, p: Profile, ctle_index: int, offset_ui: float = 0.0) -> dict:
    """The receiver at a CTLE setting with the loop out: the sampler at the peak of the link's small-signal pulse, the slicer's
    levels fitted there (:func:`~linkelf.system._designs.nrz_optical_reference._fit`), its threshold at the average. With a
    mixed-signal equalizer in the link (module notes), every equalizer's taps solved first on its own basis at the pulse's peak
    moved by ``offset_ui`` (:func:`~linkelf.system._designs._mixed_signal.solve_equalizers`), the slicer's
    levels fitted with them in and the DFE's taps the solve's."""
    n_taps = int(_num(p, "dfe_taps"))
    at_g = at_settings(_without_loop(conf), {"ctle.index": int(ctle_index)})
    if not _mixed(p):
        _, phase = _small_signal_pulse(at_g)
        s = {"ctle.index": int(ctle_index), "sampler.phase_samples": float(phase), "dfe.taps": (0.0,) * n_taps}
        fit = _fit(at_g, s, n_taps, 1.0, offset_ui=float(offset_ui))
        s.update({"dfe.levels_v": fit["dfe.levels_v"], "dfe.taps": fit["dfe.taps"], "dfe.thresholds_v": (0.0,)})
        s["_fitted_centre_v"] = float(fit["dfe.thresholds_v"][0])
        return s
    from linkelf.system._designs._mixed_signal import solve_equalizers

    eq, view = solve_equalizers(conf, {"ctle.index": int(ctle_index)}, offset_ui=float(offset_ui))
    taps = eq.pop("dfe.taps", (0.0,) * n_taps)
    s = {"ctle.index": int(ctle_index), **eq, "dfe.taps": (0.0,) * n_taps}
    fit = _fit(at_g, s, n_taps, 1.0, offset_ui=float(offset_ui))
    s.update({"dfe.levels_v": fit["dfe.levels_v"], "dfe.taps": tuple(float(t) for t in np.clip(taps, -1.0, 1.0)),
              "dfe.thresholds_v": (0.0,)})
    s["_fitted_centre_v"] = float(fit["dfe.thresholds_v"][0])
    s["_equalizers"] = view
    return s


def _still(conf: ConfiguredLink) -> ConfiguredLink:
    """The link with the sampler's frequency offset (and any spread spectrum) left out: what a count with the loop out takes, since
    with no loop to track it the offset walks the sampling instant off the eye (100 ppm moves it 1 UI in 10,000)."""
    smp = conf.link.blocks["sampler"]
    still = tuple(lv for lv in smp.jitter_extra if not isinstance(lv, (NJ.FrequencyOffset, NJ.SpreadSpectrum)))
    return conf if len(still) == len(smp.jitter_extra) else _replaced(conf, {"sampler": dataclasses.replace(smp, jitter_extra=still)})


def _plain(settings: Mapping) -> dict:
    return {k: v for k, v in settings.items() if not str(k).startswith("_")}


@runs_already_tracked                     # the builder's own runs of its search, the loop out
def _search(conf: ConfiguredLink, p: Profile) -> tuple[dict, dict]:
    """The search over the CTLE's settings within the peaking limit (module notes), the loop out."""
    t0 = time.perf_counter()
    target = _num(p, "DER_0")
    ctle = conf.link.blocks["ctle"]
    gains = np.asarray(ctle.main.g_dc_db if hasattr(ctle.main, "g_dc_db") else _P._numbers_of(p, "g_DC"), dtype=float)
    indices = ctle_candidates(p, ctle)
    ref = min(indices, key=lambda k: abs(float(gains[k]) - STRESS_REFERENCE_DB))

    def solve(k, loss):
        c, _ = _at_power(_still(conf), {}, -float(loss))
        s = _solved(c, p, k)
        return c, s

    cs = C.counted_search(solve, lambda st, n: _count(st[0], _plain(st[1]), target, n, seed=_SEARCH_SEED, loop=False)[0], indices, ref,
                          target, 1, start_db=-3.0)
    rows = [{"ctle_index": int(k), "ctle_db": float(gains[k]), "peaking_db": float(ctle.with_settings(index=k).peaking_db),
             "errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval, "statement": c.text} for k, c in cs["rows"].items()]
    best = _ranked(rows)
    chosen = C.choice(cs["rows"], best["ctle_index"])
    chosen["plateau_ctle_db"] = tuple(float(gains[k]) for k in chosen.pop("plateau"))
    found = _solved(conf, p, best["ctle_index"])
    return found, {"candidates": rows, "ctle_index": best["ctle_index"], "ctle_db": best["ctle_db"], "peaking_db": best["peaking_db"],
                   "choice": chosen, "stressed": {"loss_db": cs["loss_db"], "ratio": target, "reference_ctle_db": float(gains[ref]),
                                                  "points": [{"loss_db": q["loss_db"], "via_ctle_db": float(gains[q["via"]]),
                                                              "trials": q["search"]["trials"]} for q in cs["points"]],
                                                  "n_symbols": cs["n_symbols"], "rule": STRESS_RULE},
                   "seconds": time.perf_counter() - t0}


def _with_loop(conf: ConfiguredLink, p: Profile, settings: Mapping, *, design_gain: float | None = None) -> dict:
    """The loop's lock and its detector's gain from the time domain's S-curve with the loop open, on the slicer's own decisions
    after the training and the reflections' wait (:func:`_reflection_settle_ui`; the sampler's frequency offset left out: it moves
    the loop's operating point, not the detector's curve), the loop set to them, and the slicer's levels fitted again at the
    lock.

    ``design_gain``: the design's loop kept: ``cdr.pd_gain`` set to it, not to the gain measured here, so the loop runs
    with the coefficients the design point gave it (its kp and ki scaled by the gain over ``pd_gain``), as a receiver keeps its loop
    when a test changes its input; a flatter curve then gives a lower bandwidth. The curve is still measured: its lock is the loop's
    start (``cdr.phase0_ui``) and the levels' phase, and ``_s_curve`` reports its gain beside ``loop_gain``, the one the loop runs
    with. None, the default: the loop tuned to the curve measured (the design point's own)."""
    from linkelf.engines.timedomain.s_curve import measure_s_curve

    s = dict(settings)
    at = _still(_at(conf, {**_plain(s), f"{CDR}.pd_gain": 1.0, f"{CDR}.phase0_ui": 0.0}))
    settle = max(max(int(at.link.blocks[CDR].train_ui or 0), int(at.link.blocks["dfe"].train_ui or 0)) + _TD_AFTER_TRAINING,
                 _reflection_settle_ui(at.link))                       # after the reflections have arrived
    curve = measure_s_curve(at, Stimulus("random"), settle + _S_CURVE_UI, offsets_ui=_S_CURVE_OFFSETS, skip_ui=settle, seed=_SEARCH_SEED)
    if not math.isfinite(curve.lock_ui):
        raise ProfileConflict(f"{p.name}: the bang-bang detector's S-curve has no falling crossing at the settings found")
    loop_gain = float(curve.gain) if design_gain is None else float(design_gain)
    s.update({f"{CDR}.pd_gain": loop_gain, f"{CDR}.phase0_ui": float(curve.lock_ui)})
    n_taps = int(_num(p, "dfe_taps"))
    if _mixed(p):                         # the equalizers solved again where the loop locks
        again = _solved(_at(conf, _plain(s)), p, int(s["ctle.index"]), offset_ui=float(curve.lock_ui))
        s.update({k: v for k, v in again.items() if k not in ("sampler.phase_samples", "_fitted_centre_v")})
        s["_equalizers"] = {"peak": settings.get("_equalizers"), "lock": again.get("_equalizers")}
    else:
        fit = _fit(conf, _plain(s), n_taps, 1.0, offset_ui=float(curve.lock_ui))
        s.update({"dfe.levels_v": fit["dfe.levels_v"], "dfe.taps": fit["dfe.taps"], "dfe.thresholds_v": (0.0,)})
    s["_s_curve"] = {"offsets_ui": tuple(float(v) for v in curve.offsets_ui), "mean": tuple(float(v) for v in curve.mean),
                     "lock_ui": float(curve.lock_ui), "gain": float(curve.gain)}
    if design_gain is not None:                         # the design's loop kept: the gain it runs with, beside
        s["_s_curve"]["loop_gain"] = loop_gain
    return s


def stated(conf: ConfiguredLink, settings: Mapping, lock_ui: float, phase_rms_ui: float) -> tuple[ConfiguredLink, dict]:
    """The link with its clock stated (module notes): the loop out, the sampler at a fixed phase, the live run's lock ``lock_ui``
    from where the settings put it, its random jitter the live run's measured phase RMS ``phase_rms_ui`` (which holds the clock's own
    random jitter), no frequency offset. Returns the link and the settings to count it at (the loop's left out)."""
    s = {k: v for k, v in _plain(settings).items() if k.partition(".")[0] != CDR}
    base = _without_loop(conf)
    smp = base.link.blocks["sampler"]
    m = smp.timebase.samples_per_ui
    s["sampler.phase_samples"] = float(settings.get("sampler.phase_samples", smp.phase_samples)) + float(lock_ui) * m
    s["sampler.jitter_rj_ui"] = float(phase_rms_ui)
    base = _still(base)
    return _replaced(base, {"sampler": dataclasses.replace(base.link.blocks["sampler"], edge_samples=False)}), s


# ------------------------------------------------------------------ the CTLE's input against its 1 dB point

#: the overload check's run: UIs after the settling, and its seed
OVERLOAD_UI, OVERLOAD_SEED = 20_000, 7


class _Rows:
    """A profile's rows with some changed, as :func:`~linkelf.system._designs._ctle.at_circuit_level` reads them."""

    def __init__(self, p: Profile, **changed):
        self.parameters = {**{k: p.value(k) for k in p.parameters}, **changed}

    def value(self, name):
        return self.parameters[name]


@runs_already_tracked                     # the builder's own check run, the loop out
def ctle_overload(conf: ConfiguredLink, p: Profile, settings: Mapping) -> dict:
    """The CTLE's input against its input 1 dB compression point at ``settings``: the largest swing about its
    mean at the CTLE's input in a short noisy run (:data:`OVERLOAD_UI` after the training, every noise and the neighbours in, the
    loop out), over the lowest input 1 dB point of the CTLE's circuit at the setting (at DC, f_b / 4 and f_b / 2): its own, or, at
    the system level, the circuit the profile's rows name one row away (``ctle_topology`` ``"source_degenerated"``, V*
    ``ctle_v_star_v``). ``overload`` where the ratio is 1 or more."""
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.system._designs.nrz_optical_reference import _train_ui

    at = _still(_at(_without_loop(conf), _plain(settings)))
    ctle = at.link.blocks["ctle"]
    k = int(ctle.index)
    circuit = ctle if getattr(ctle, "circuit", None) is not None else at_circuit_level(
        ctle, _Rows(p, ctle_topology=p.value("ctle_topology") or "source_degenerated"))
    f_b = _num(p, "f_b") * 1e9
    supply = _devices.ctle_device(p, type(circuit.circuit))[1]          # its device table's supply (1.0 V by its rows)
    fg = circuit.figures(supply_v=supply, tone_hz=(0.0, f_b / 4, f_b / 2 * 0.999))
    ones = {n: float(np.ravel(np.asarray(fg[n].value, dtype=float))[k]) for n in fg.names if n.startswith("input_1db_v")}
    m = int(at.link.blocks["tx"].timebase.samples_per_ui)
    settle = int(_train_ui(p, f_b))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = TimeDomainEngine().run(at, Stimulus("random"), settle + OVERLOAD_UI, record=(Probe("ctle", point="in", kind="waveform"),),
                                   seed=OVERLOAD_SEED, skip_ui=0)
    first, y = r.values["inputs"]["ctle"]
    y = np.r_[np.zeros(int(first)), np.asarray(y, dtype=float)][settle * m:]
    a = np.abs(y - np.mean(y))
    peak = float(np.max(a))
    lowest = float(min(ones.values()))
    return {"peak_in_v": peak, "p999_in_v": float(np.quantile(a, 0.999)), "input_1db_v": ones, "lowest_input_1db_v": lowest,
            "ratio": peak / lowest, "overload": bool(peak >= lowest), "ctle_index": k, "level": "circuit" if circuit is ctle else
            "system (its circuit one row away)", "topology": type(circuit.circuit).__name__, "run_ui": OVERLOAD_UI, "seed": OVERLOAD_SEED}


def overload_text(view: dict) -> str | None:
    """:class:`~linkelf.blocks.analog.CtleOverloadWarning`'s text for :func:`ctle_overload`'s ``view``, None where the CTLE is not
    overloaded."""
    if not view["overload"]:
        return None
    return (f"ctle: the largest swing at its input, {view['peak_in_v'] * 1e3:.1f} mV, reaches its circuit's lowest input 1 dB point at "
            f"setting {view['ctle_index']}, {view['lowest_input_1db_v'] * 1e3:.1f} mV (ratio {view['ratio']:.2f}; {view['level']}): "
            "the CTLE compresses, and a run at its system level reads the eye wider than it is")


# ------------------------------------------------------------------ the figures, counted

def _timing(r, settle: int) -> np.ndarray:
    t_first, timing = r.values.get("observed", {}).get("sampler", {}).get("timing", (0, np.zeros(0)))
    return np.asarray(timing, dtype=float)[max(int(settle) - int(t_first), 0):]


def _counted_run(conf, p, settings, search, stimulus, n_symbols, seed, settle_ui) -> SystemResult:
    """The design point in the time domain, the loop closed: the count, its verdict, the COM-style margin, the lock and wander."""
    s_curve = settings.pop("_s_curve", None)
    centre = settings.pop("_fitted_centre_v", None)
    target = _num(p, "DER_0")
    plain = _plain(settings)
    at = _at(conf, plain)
    c, r, settle = _count(conf, plain, target, n_symbols, seed=seed, loop=True, stimulus=stimulus,
                          record=("dfe", CDR, Probe("sampler", "timing")), settle_ui=settle_ui)
    timing = _timing(r, settle)
    x, sent = C.slicer_samples(r, settle)
    margin = C.slicer_margin(x, sent, plain["dfe.levels_v"], plain.get("dfe.thresholds_v"))
    values = {"target": target, "bit_errors": c.errors, "n_bits": c.n, "ber": c.ber, "interval": c.interval, "statement": c.text,
              "dispersion": c.dispersion, "error_ratio": c.verdict, "margin_db": margin["margin_db"], "margin": margin,
              "lock_ui": float(np.mean(timing)) if timing.size else math.nan,
              "wander_ui": float(np.std(timing)) if timing.size else math.nan,
              "power": mrm_cpo_nrz_power_budget(p, reflections=_reflects(conf.link)), "count_span": _count_span(p, c.n),
              "seconds": float(r.values.get("seconds", math.nan)), "clock": at.link.blocks[CDR].mode,
              "tx_jitter": tx_jitter_mechanisms(p, driver_circuit(p))}
    model = r.values.get("loops", {}).get(CDR, {}).get("locked")
    if model is not None:                                            # the loop's model at its lock
        values["clock_model"] = model
    if s_curve is not None:
        values["s_curve"] = s_curve
    if centre is not None:
        values["fitted_centre_v"] = centre
    values["ctle_overload"] = ctle_overload(conf, p, plain)
    text = overload_text(values["ctle_overload"])
    if text is not None:
        warnings.warn(text, CtleOverloadWarning, stacklevel=2)
    said = (*C.search_warnings(search), *(() if text is None else (text,)))
    provenance = dataclasses.replace(r.provenance, warnings=(*r.provenance.warnings, *said)) if said else r.provenance
    return SystemResult(values, {}, provenance, settings=plain, link=at, verdict=c.verdict.verdict, target=target, search=dict(search))


# ------------------------------------------------------------------ a count at a lowered power: the loop acquired first

#: the pull-in a count at a lowered power leaves the loop at the design power before the step, UI, where the sampler's clock has a
#: frequency offset: the design-point runs locked by UI 18,560 (2.5D) and 76,368 (3D, 50 ppm, after a slip during the pull-in),
#: so 120,000 leaves 43,632 UI after the latest. :func:`count_lowered` refuses a count whose loop locked
#: only at or after the step, and a caller that has seen the lock steps after it (:data:`STEP_AFTER_LOCK_UI`)
PULL_IN_UI = 120_000
#: the UIs a count at a lowered power waits after a lock it has seen at the design power before it steps
STEP_AFTER_LOCK_UI = 20_000
#: the detector's gain a step's wait allows for at the lowered power, against the design's: its loop's settling at this share of the
#: design's gain is waited for after the step (the bang-bang detector's gain fell 8.27 to 3.81 per UI, a factor 2.2, at the recorded
#: crossing's sensitivity, the completeness audit's section 2b)
STEP_GAIN_SHARE = 0.25


def _live(conf: ConfiguredLink) -> bool:
    """Whether the link's clock recovery runs live (its mode ``"live"``), so a count runs its loop's transient."""
    cdr = conf.link.blocks.get(CDR)
    return cdr is not None and str(getattr(cdr, "mode", "live")) == "live"


def _drifts(conf: ConfiguredLink) -> bool:
    """Whether the sampler's clock drifts from the transmitter's (a frequency offset or a spread spectrum in its ``jitter_extra``)."""
    smp = conf.link.blocks["sampler"]
    return any(isinstance(lv, (NJ.FrequencyOffset, NJ.SpreadSpectrum)) for lv in smp.jitter_extra)


def step_ui(conf: ConfiguredLink, lock_ui: float | None = None) -> int:
    """The UI at which a count at a lowered power steps the power down: after the loop's and the slicer's
    training and 20,000 UI, and where the sampler's clock drifts after :data:`PULL_IN_UI` as well, so that the loop has acquired the
    frequency at the design power; and where a run at the design power has shown its lock, ``lock_ui``, :data:`STEP_AFTER_LOCK_UI`
    after it at least."""
    blocks = conf.link.blocks
    trained = max(int(getattr(blocks.get(CDR), "train_ui", None) or 0), int(getattr(blocks.get("dfe"), "train_ui", None) or 0))
    seen = 0 if lock_ui is None or not math.isfinite(float(lock_ui)) else int(math.ceil(float(lock_ui))) + STEP_AFTER_LOCK_UI
    return max(trained + _TD_AFTER_TRAINING, PULL_IN_UI if _drifts(conf) else 0, seen)


def _locked_before(view: dict, at: int) -> bool:
    """Whether :func:`loop_report`'s ``view`` shows the loop locked before the step at UI ``at``: its lock report's lock
    before ``at``; or a lock at or after it that follows a slip after the step (the sampler's offset wrapped at or after ``at``), which
    is the lowered power's own result, said by :func:`loop_said`, not a pull-in the step cut short; or no lock at all, said too.
    False only where the loop locked, with no slip after the step, at or after it: it was still pulling in when the power fell."""
    lock = (view or {}).get("lock") or {}
    if not lock or not lock.get("locked") or lock.get("lock_ui") is None or int(lock["lock_ui"]) < int(at):
        return True
    return any(int(u) >= int(at) for u in view.get("wrap_ui", ()))


def _settle_after_step(link: Link) -> int:
    """The UIs a count waits after the step: the plant's reflections' longest round trip (their copies carry the
    light from before the step), the AC coupling's settling and 20,000 UI more (:func:`_reflection_settle_ui`), or with no
    reflection the AC coupling's settling and 20,000 UI; and at least the loop's settling (five time constants of its slowest pole) at
    :data:`STEP_GAIN_SHARE` of its design's detector gain."""
    wait = _reflection_settle_ui(link) or _corner_settle_ui(link) + _TD_AFTER_TRAINING
    cdr = link.blocks.get(CDR)
    if cdr is not None:
        n, _ = cdr.settling_ui(STEP_GAIN_SHARE * float(cdr.design_gain()))
        wait = max(wait, int(n))
    return int(wait)


def stepped(conf: ConfiguredLink, settings: Mapping, x_db: float, *, at_ui: int | None = None,
            lanes=None) -> tuple[ConfiguredLink, dict, int, int]:
    """The link at its design power until UI ``at_ui`` (default :func:`step_ui`), then every lane's plant attenuator stepped by
    ``-x_db`` (:class:`~linkelf.blocks.OpticalAttenuator`'s ``step_ui``), so the received power falls by ``-x_db`` dB
    within the run, every wavelength's together, as a test's attenuator moved there; the slicer's levels the design's until the step
    and the count's power's from it on (they scale as the photocurrent; :class:`~linkelf.blocks.DecisionFeedback`'s ``levels_step_ui``,
    with no DFE tap they decide nothing, and with taps the feedback is the design power's during the pull-in and the
    lowered power's after the step, as a receiver's level tracking follows the attenuator). The loop keeps the coefficients its settings give (the design's): a receiver
    acquires its clock at its operating power and keeps its loop as the power falls, so the detector's lower gain there lowers the loop's
    bandwidth as it would in hardware. ``lanes``: the lanes stepped, by prefix (:func:`lanes_of`; ``("",)`` the victim's alone, as
    the stressed receiver test moves it); None, every lane.

    Returns ``(link, settings, settle_ui, step_ui)``: the count starts at ``settle_ui``, the step plus :func:`_settle_after_step`.

    Raises
    ------
    ValueError
        ``x_db`` not below 0: a raised power is counted at it from the start (:func:`count_lowered`).
    """
    if not float(x_db) < 0.0:
        raise ValueError(f"a step lowers the received power: x_db {x_db!r} is not below 0")
    at = step_ui(conf) if at_ui is None else int(at_ui)
    k = 10.0 ** (float(x_db) / 10.0)
    s = dict(settings)
    link = conf.link
    names = _plants(link) if lanes is None else [f"{pre}{PLANT}" for pre in lanes]
    change = {n: dataclasses.replace(link.blocks[n], step_ui=at, step_db=-float(x_db)) for n in names}
    dfe = link.blocks.get("dfe")
    if dfe is not None and (lanes is None or "" in lanes):     # the victim's levels switched at the step
        lv = np.ravel(settings.get("dfe.levels_v", dfe.levels_v))
        change["dfe"] = dataclasses.replace(dfe, levels_step_ui=at, levels_after_v=tuple(float(v) * k for v in lv))
    moved = _replaced(conf, change)
    return moved, s, at + _settle_after_step(moved.link), at


def count_lowered(conf: ConfiguredLink, settings: Mapping, profile: Profile, x_db: float, n_symbols: int, *, seed: int = 1,
                  stimulus: Stimulus | None = None, record=(), lanes=None, at_ui: int | None = None) -> tuple:
    """A count with the received power moved by ``x_db`` dB: where it is lowered and the loop runs live, the
    loop pulls in at the design power and the power steps down within the run (:func:`stepped`, at ``at_ui``, default
    :func:`step_ui`), the count after the step's wait; else the link at that power from the start (:func:`_at_power`), as before.
    ``lanes``: the lanes moved (:func:`stepped`); given, a power moved from the start is each lane's own (:func:`_at_lane_power`).
    The loop keeps the coefficients ``settings`` give (the design's; nothing here measures its detector again). Returns
    ``(Count, result, settle_ui, step_ui)``, ``step_ui`` None where the power did not step.

    Raises
    ------
    ValueError
        A stepped count whose loop locked only at or after the step, with no slip after it (:func:`_locked_before`): the
        loop was still pulling in when the power fell, so the count would hold a pull-in at the lowered power. Step later
        (``at_ui``, or :func:`step_ui` with the lock a run at the design power showed).
    """
    stim = Stimulus(str(profile.value("test_pattern"))) if stimulus is None else stimulus
    target = _num(profile, "DER_0")
    if float(x_db) < 0.0 and _live(conf):
        c, s, settle, at = stepped(conf, settings, x_db, lanes=lanes, at_ui=at_ui)
        cnt, r, used = _count(c, s, target, n_symbols, seed=seed, loop=True, stimulus=stim, record=record, settle_ui=settle)
        view = loop_report(r)
        if not _locked_before(view, at):
            raise ValueError(f"{profile.name}: the clock recovery locked at UI {int(view['lock']['lock_ui'])}, not before the power "
                             f"stepped down at UI {at} ({float(x_db):+g} dB): the loop was still pulling in, so the count would hold a "
                             "pull-in at the lowered power; step later (count_lowered's at_ui, or step_ui with the lock a run at the "
                             "design power showed)")
        return cnt, r, used, at
    c, s = _at_power(conf, settings, x_db) if lanes is None else _at_lane_power(conf, settings, x_db, lanes)
    cnt, r, used = _count(c, s, target, n_symbols, seed=seed, loop=True, stimulus=stim, record=record)
    return cnt, r, used, None


def loop_at_power(conf: ConfiguredLink, settings: Mapping, x_db: float) -> dict:
    """The clock recovery's detector gain at the received power moved by ``x_db`` and its loop there: the bang-bang
    detector's S-curve measured as :func:`_with_loop` measures it at the design power (the loop open, the slicer's own decisions, the
    sampler's frequency offset left out, :func:`_at_power`'s link from the start), and the loop's model at that gain with the
    design's coefficients (``settings``' ``pd_gain``): its jitter transfer's -3 dB bandwidth, peaking and slew bound, beside the same
    at the design's gain. A receiver that keeps its loop's coefficients as the power falls runs at the lower gain, so a lower
    bandwidth and a lower slew bound (the pull-in it can hold)."""
    from linkelf.engines.timedomain.s_curve import measure_s_curve

    s = _plain(settings)
    c, sx = _at_power(conf, s, float(x_db))
    at = _still(_at(c, {**sx, f"{CDR}.pd_gain": 1.0, f"{CDR}.phase0_ui": 0.0}))
    settle = max(max(int(at.link.blocks[CDR].train_ui or 0), int(at.link.blocks["dfe"].train_ui or 0)) + _TD_AFTER_TRAINING,
                 _reflection_settle_ui(at.link))
    curve = measure_s_curve(at, Stimulus("random"), settle + _S_CURVE_UI, offsets_ui=_S_CURVE_OFFSETS, skip_ui=settle, seed=_SEARCH_SEED)
    cdr = _at(conf, s).link.blocks[CDR]
    f_b = 1.0 / cdr.timebase.ui_s
    design = float(cdr.design_gain())

    def model(g):
        m = cdr.lock_model(f_b, g)
        return {"gain": float(g), "bandwidth_hz": float(m.bandwidth_hz), "peaking_db": float(m.peaking_db), "stable": bool(m.stable),
                "slew_ui_per_ui": float(m.slew_ui_per_ui), "slew_ppm": float(m.slew_ui_per_ui) * 1e6,
                "settling_ui": int(cdr.settling_ui(g)[0])}

    gain = float(curve.gain)
    return {"x_db": float(x_db), "lock_ui": float(curve.lock_ui), "s_curve": {"offsets_ui": [float(v) for v in curve.offsets_ui],
                                                                           "mean": [float(v) for v in curve.mean]},
            "at_power": model(gain) if math.isfinite(gain) and gain > 0 else {"gain": gain},
            "at_design_gain": model(design), "gain_ratio": gain / design if design else math.nan}


def loop_report(r) -> dict:
    """What a closed-loop run's clock recovery reports: its lock report (whether it locked, when, its net slips), the
    UIs its sampling offset was clipped, the UIs at which a wrapping offset slipped (rows ``(ui, step)``), and the run's warnings that
    name the loop or the sampler; an empty dict for a run with no loop."""
    lp = (r.values.get("loops") or {}).get(CDR)
    if lp is None:
        return {}
    lock = lp.get("lock")
    slips = np.asarray(lp.get("slips_ui", np.zeros((0, 2))), dtype=np.int64).reshape(-1, 2)
    return {"lock": None if lock is None else dict(lock._asdict()), "clipped_ui": int(lp.get("clipped_ui", 0)),
            "wraps": int(slips.shape[0]), "wraps_net_ui": int(slips[:, 1].sum()) if slips.size else 0,
            "wrap_ui": [int(u) for u in slips[:, 0]], "wrap_step": [int(v) for v in slips[:, 1]],
            "warnings": [w for w in r.provenance.warnings if w.startswith(("sampler:", f"{CDR}:", f"{CDR}'s"))]}


def loop_said(view: dict, settle_ui: int) -> str | None:
    """A warning's text where :func:`loop_report`'s ``view`` shows a loop that did not hold: not locked, locked only after the count
    began at ``settle_ui``, its offset clipped, or slipped; None where it held."""
    if not view:
        return None
    lock = view.get("lock") or {}
    parts = []
    if lock and not lock.get("locked"):
        parts.append("the clock recovery did not lock")
    elif lock and lock.get("lock_ui") is not None and int(lock["lock_ui"]) > int(settle_ui):
        parts.append(f"the clock recovery locked at UI {int(lock['lock_ui'])}, after the count began at UI {int(settle_ui)}")
    if lock.get("slips"):
        parts.append(f"its lock report counts {int(lock['slips'])} slips")
    if view.get("wraps"):
        parts.append(f"the sampler's offset wrapped at {view['wraps']} UIs (net {view['wraps_net_ui']:+d} UI), the first at UI "
                     f"{view['wrap_ui'][0]}")
    if view.get("clipped_ui"):
        parts.append(f"the sampling offset was clipped in {view['clipped_ui']} UIs")
    return None if not parts else "; ".join(parts)


def _count_at_power(conf: ConfiguredLink, settings: Mapping, profile: Profile, engine, x_db: float, n_symbols: int,
                    seed: int = 1) -> C.Count:
    """The time domain's count with the received power moved by ``x_db`` (:func:`count_lowered`: every lane's plant attenuator, a
    lowered power stepped to within the run after the loop has pulled in at the design power), the slicer's
    levels with the photocurrent, the loop closed at the run's settings, on the profile's ``test_pattern`` (the OCI's sensitivity
    pattern, PRBS31). Where the loop did not hold (:func:`loop_said`: not locked, locked late, clipped or slipped) it warns with its
    report (a :class:`~linkelf.warn.LinkElfWarning`), so a sensitivity searched through it does not drop it.

    Warns
    -----
    LinkElfWarning
        The loop's report where it did not hold, naming the power."""
    c, r, settle, at = count_lowered(conf, _plain(settings), profile, x_db, n_symbols, seed=seed)
    said = loop_said(loop_report(r), settle)
    if said is not None:
        how = f"stepped down at UI {at}" if at is not None else "from the start"
        warnings.warn(f"{profile.name}: the count at {float(x_db):+.3g} dB of received power ({how}, counted from UI {settle}): {said}",
                      LinkElfWarning, stacklevel=2)
    return c


def _found(conf: ConfiguredLink, profile: Profile) -> dict:
    """The settings the profile's search finds, then the loop's lock."""
    found, _ = _search(conf, profile)
    out = _with_loop(conf, profile, found)
    return _plain(out)


def _run(conf: ConfiguredLink, engine, profile: Profile, *, settings: Mapping[str, object] | None = None,
         stimulus: Stimulus | None = None, n_symbols: int = _TD_SYMBOLS, settle_ui: int | None = None, seed: int = 1) -> SystemResult:
    """Run the micro-ring link in the time-domain engine and report against its target (module notes); the design's run of
    :func:`~linkelf.system.run.run_system`. ``settings`` None: the search finds them. ``stimulus`` default the profile's
    ``test_pattern`` (PRBS31); ``n_symbols`` its counted bits; ``settle_ui`` its bits before the count, default the training and
    20,000 more. The statistical engine refuses the link, whose curves are not linear."""
    from linkelf.engines.statistical.engine import _refuse_curved_link

    if engine.name == "statistical":
        _refuse_curved_link(conf.link)
    if engine.name != "time_domain":
        raise ValueError(f"the micro-ring co-packaged link runs in the time-domain engine, not {engine.name!r}")
    p = profile
    search: dict = {}
    if settings is None:
        found, search = _search(conf, p)
        settings = _with_loop(conf, p, found)
    elif "dfe.levels_v" not in settings:
        raise ValueError(f"{p.name}: the design's run at given settings needs the slicer's levels (dfe.levels_v), which its margin "
                         "reads: give a run's settings whole, or none for the search")
    return _counted_run(conf, p, dict(settings), search, Stimulus(str(p.value("test_pattern"))) if stimulus is None else stimulus,
                        n_symbols, seed, settle_ui)


def _build(profile: Profile, *, corner: str = "nominal", part: str = "link", dispersion: str | None = None, neighbours: bool = True,
           tx_jitter: bool = True, laser_noise: bool = True, thermal: bool = True, samples_per_ui: int | None = None,
           neighbour_shot_noise: bool = True, bus_rings: bool = True, reflections: bool = True, rin_test: bool = False) -> Link:
    """The link of :data:`BUILDER`: end to end (``part="link"``, :func:`mrm_cpo_nrz_link`), or the transmitter to TP2
    (``part="transmitter"``, :func:`mrm_cpo_nrz_transmitter`)."""
    if part == "transmitter":
        if dispersion is not None or not neighbours or not neighbour_shot_noise or not bus_rings:
            raise ValueError("the transmitter takes samples_per_ui, tx_jitter, laser_noise, thermal, reflections and rin_test")
        return mrm_cpo_nrz_transmitter(profile, corner=corner, samples_per_ui=samples_per_ui, tx_jitter=tx_jitter,
                                       laser_noise=laser_noise, thermal=thermal, reflections=reflections, rin_test=rin_test)
    return mrm_cpo_nrz_link(profile, corner=corner, dispersion=dispersion, neighbours=neighbours, tx_jitter=tx_jitter,
                            laser_noise=laser_noise, thermal=thermal, samples_per_ui=samples_per_ui,
                            neighbour_shot_noise=neighbour_shot_noise, bus_rings=bus_rings, reflections=reflections)


#: the design's builder, which its profile names (:attr:`Profile.builder <linkelf.profiles.base.Profile.builder>`)
# ------------------------------------------------------------------ the lanes' powers

#: a neighbour lane's blocks: named with its prefix, ``a1_`` to ``a3_``; its copies on the victim's transmit bus (``a1_bus_tx``,
#: ``a1_bus_ring``) carry the victim's light and are the victim's lane
_LANE = re.compile(r"^(a\d+_)(?!bus_)")


def _lane_of(name: str) -> str:
    """The lane a block's light is: ``""`` the victim's, ``"a1_"`` to ``"a3_"`` a neighbour's."""
    m = _LANE.match(str(name))
    return m.group(1) if m else ""


def lanes_of(link: Link) -> tuple[str, ...]:
    """The link's lanes, each by its prefix (the victim's ``""`` first), from their plant attenuators."""
    return tuple(sorted({_lane_of(n) for n in _plants(link)}, key=lambda k: (k != "", k)))


def with_lane_powers(link: Link, offsets: Mapping[str, float]) -> dict:
    """Each named lane's received power moved by its offset, dB (the unequal lanes): ``{prefix: offset}``, ``""`` the
    victim's lane, ``"a1_"`` to ``"a3_"`` a neighbour's. Its plant attenuator less the offset; past the attenuator's own loss its
    sources of light (its laser, or a stressed signal's E/O converter) higher by the rest and its rings' absorbed light with them,
    as :func:`_at_power` does for every lane together. Returns the changed blocks by name (for
    :func:`~linkelf.system._designs.nrz_optical_reference._replaced`).

    Raises
    ------
    ValueError
        A lane the link does not hold, or an offset that is not finite.
    """
    have = set(lanes_of(link))
    change: dict = {}
    for pre, o in offsets.items():
        if pre not in have:
            raise ValueError(f"no lane {pre!r} in the link: it has {sorted(have)}")
        if not np.isfinite(float(o)):
            raise ValueError(f"lane {pre!r}: an offset is finite, not {o!r}")
        if float(o) == 0.0:
            continue
        plant = link.blocks[f"{pre}{PLANT}"]
        loss = float(plant.loss_db) - float(o)
        rest = max(-loss, 0.0)
        change[plant.name] = dataclasses.replace(plant, loss_db=max(loss, 0.0))
        if rest > 0:
            for n, b in link.blocks.items():
                if _lane_of(n) != pre:
                    continue
                if isinstance(b, CwLaser) or (n.endswith("srs_eo") and hasattr(b, "power_dbm")):
                    change[n] = dataclasses.replace(b, power_dbm=float(b.power_dbm) + rest)
                elif isinstance(b, MicroRing) and b.mean_absorbed_w is not None:
                    change[n] = dataclasses.replace(b, mean_absorbed_w=float(b.mean_absorbed_w) * 10.0 ** (rest / 10.0))
    return change


def _aggressor_offsets(p: Profile, link: Link) -> dict:
    """The profile's ``aggressor_offset_db`` on every neighbour lane of the link (empty with none, or with an offset of 0)."""
    o = float(_num(p, "aggressor_offset_db")) if "aggressor_offset_db" in p.parameters else 0.0
    return {} if o == 0.0 else {pre: o for pre in lanes_of(link) if pre}


def _lane_powers_applied(p: Profile, link: Link) -> Link:
    """The built link with the profile's lane offsets (``aggressor_offset_db``) applied; the link itself where there are none."""
    offsets = _aggressor_offsets(p, link)
    if not offsets:
        return link
    out = dict(link.blocks)
    out.update(with_lane_powers(link, offsets))
    return dataclasses.replace(link, blocks=out, aggressors=list(link.aggressors), routes=list(link.routes))


def _at_lane_power(conf: ConfiguredLink, settings: Mapping, x_db: float, lanes) -> tuple[ConfiguredLink, dict]:
    """The link with the named lanes' received power moved by ``x_db`` from the start (:func:`with_lane_powers`) and the slicer's
    levels with the victim's photocurrent where the victim's lane is among them."""
    s = dict(settings)
    if "" in lanes and "dfe.levels_v" in settings:
        k = 10.0 ** (float(x_db) / 10.0)
        s["dfe.levels_v"] = tuple(float(v) * k for v in np.ravel(settings["dfe.levels_v"]))
    return _replaced(conf, with_lane_powers(conf.link, {pre: float(x_db) for pre in lanes})), s


# ------------------------------------------------------------------ the OCI's stressed receiver test

#: the OCI's stressed receiver rows (:mod:`linkelf.profiles.tdec`): the limit, the stressed eye closure, the aggressors' OMA
_OCI_NAME = "OCI-1.0-200G-NRZ"
#: the stressed signal's blocks, in order (its pattern generator the victim's transmitter, ``tx``, as the design's solves read it),
#: then its attenuator to TP3 (the victim's lane's plant)
SRS_SOURCE = ("tx", "srs_lpf", "srs_noise", "srs_eo")
#: the calibration's captures: the pattern (the OCI's TDEC pattern, SSPR), its whole periods after one that settles, and the seed
SRS_PATTERN, SRS_PERIODS, SRS_SEED = "SSPR", 3, 0
#: the seeds whose SECs' mean the noise is calibrated on: one seed's SEC spread 3.38 to 3.44 dB over seeds 0 to 3, wider
#: than the 0.02 dB tolerance, so the tolerance holds the mean, and each seed's SEC is reported beside it
SRS_SEEDS = (0, 1, 2, 3)
#: the calibration's search: at most this many measurements per step, and the low-pass filter's search range over f_b
SRS_MAX_EVALS, SRS_LPF_RANGE = 24, (0.1, 2.0)


def _oci_rows() -> Profile:
    from linkelf.profiles.tdec import tdec_profile

    return tdec_profile(_OCI_NAME)


def _oci_extinction_min_db() -> float:
    """The OCI's least extinction ratio (Table 2-2, 3.5 dB): the stressed signal's, as a stressed receiver test sets it."""
    for lim in _oci_rows().value("transmitter_limits"):
        if lim["quantity"] == "extinction_ratio_db" and lim["bound"] == "min":
            return float(lim["value"])
    raise ProfileConflict(f"{_OCI_NAME}: no least extinction ratio among its transmitter's rows")


def srs_source(p: Profile, tb: TimeBase, signal: Mapping, *, noise: bool = True) -> list:
    """The stressed signal's source, the conformance signal of the OCI's stressed receiver test up to TP3 before
    its attenuator: an NRZ pattern generator, ``tx``, at the drive ``signal["drive"]`` (its levels +-drive), a fourth-order Bessel-Thomson
    low-pass filter of 3 dB bandwidth ``signal["lpf_hz"]`` (its ISI), Gaussian noise of RMS ``signal["noise_rms_v"]`` flat on the
    drive to ``signal["noise_band_hz"]``, and a linear E/O converter, power 0.5 (1 + v) of its laser's ``signal["power_dbm"]`` at
    the victim's wavelength (so its extinction ratio is (1 + drive) / (1 - drive)), with no chirp, no laser noise and no jitter (the
    OCI states none for the test)."""
    from linkelf.blocks import NoiseAdder
    from linkelf.blocks.optical import Eml
    from linkelf.core.operators.filters import bessel_thomson_3db_zpk
    from linkelf.core.types import NoiseSource
    from linkelf.system.stressed_rx import _linear_eo

    own, _ = _wavelengths(p)
    band = float(signal["noise_band_hz"])
    f = np.linspace(0.0, 0.5 / tb.dt_s, 2049)
    sigma = float(signal["noise_rms_v"])
    psd = np.where(f <= band, sigma ** 2 / band, 0.0)
    return [PamTransmitter("tx", tb, n_levels=2, amplitude_v=float(signal["drive"])),
            RationalFilter("srs_lpf", bessel_thomson_3db_zpk(float(signal["lpf_hz"]), 4), tb),
            NoiseAdder("srs_noise", (NoiseSource.voltage("srs.gaussian", f_hz=f, psd_v2_per_hz=psd),), tb, kind="waveform",
                       bypass=not (noise and sigma > 0)),
            Eml("srs_eo", tb, curve=_linear_eo, power_dbm=float(signal.get("power_dbm", 0.0)), wavelength_nm=float(own))]


def srs_sec(p: Profile, signal: Mapping, *, noise: bool = True, seed: int = SRS_SEED, periods: int = SRS_PERIODS) -> dict:
    """The stressed signal's eye closure, SEC, at TP3: its light through the OCI's reference receiver (an O/E of
    1 A/W and 1 ohm, a fourth-order Bessel-Thomson response at ``receiver_bt4_ghz``, 26.5625 GHz), ``periods`` whole periods of
    SSPR after one that settles, read by TDEC's method at the OCI's 2.4e-4 (:func:`~linkelf.core.analysis.optical.tdec.tdec`;
    single-mode, so its multimode terms 0, as IEEE 802.3 95.8.8.2 reads SEC: TDEC's measurement on the stressed signal). Returns
    ``sec_db``, the OMA (W and dBm, read on the capture's long runs), the average power and the extinction ratio."""
    from linkelf.core.analysis.optical.tdec import tdec
    from linkelf.core.analysis.optical.tdecq import capture
    from linkelf.core.operators.filters import bessel_thomson_3db_zpk
    from linkelf.engines.timedomain import TimeDomainEngine
    from linkelf.engines.timedomain.symbols import pattern_period
    from linkelf.profiles.tdec import tdec_method
    from linkelf.system.config import configure

    oci = _oci_rows()
    tb = _timebase(p)
    m = tb.samples_per_ui
    bw = float(oci.value("receiver_bt4_ghz")) * 1e9
    ref = [Photodetector("ref_pd", tb, responsivity_a_per_w=1.0, shot_noise=False), Tia("ref_oe", tb, z_t_ohm=1.0),
           RationalFilter("ref_bt4", bessel_thomson_3db_zpk(bw, 4), tb)]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        conf = configure(Link.chain(*srs_source(p, tb, signal, noise=noise), *ref))
    n = pattern_period(Stimulus(SRS_PATTERN))
    r = TimeDomainEngine().run(conf, Stimulus(SRS_PATTERN), n * (int(periods) + 1), record=("ref_bt4",), seed=int(seed), skip_ui=0)
    x0, y = r.values["outputs"]["ref_bt4"]
    sym = np.asarray(r.values["symbols"], dtype=int)
    y = np.asarray(y, dtype=float)
    held = int(periods)
    k0 = -(-(int(x0) + n * m) // (n * m)) * n                   # the first symbol of a whole period after the first period
    while k0 * m - int(x0) + held * n * m > y.size:
        held -= 1
    if held < 1:
        raise ValueError(f"the stressed signal's run holds no whole period of {SRS_PATTERN} after the first")
    y = y[k0 * m - int(x0): k0 * m - int(x0) + held * n * m]
    c = capture(y, m, sym[k0: k0 + n])
    res = tdec(c, tdec_method(oci))
    p1, p0 = float(res.p_ave) + float(res.oma) / 2, float(res.p_ave) - float(res.oma) / 2
    return {"sec_db": float(res.tdec_db), "oma_w": float(res.oma), "oma_dbm": float(10 * np.log10(float(res.oma) * 1e3)),
            "p_ave_dbm": float(10 * np.log10(float(res.p_ave) * 1e3)),
            "extinction_ratio_db": float(10 * np.log10(p1 / p0)) if p0 > 0 else math.inf, "periods": held,
            "pattern": SRS_PATTERN, "receiver_bt4_hz": bw}


def stress_to(sec_of, target_db: float, lo: float, hi: float, *, tol_db: float, rising: bool, max_evals: int = SRS_MAX_EVALS) -> dict:
    """The stress x in [``lo``, ``hi``] at which ``sec_of(x)`` (an eye closure, dB) is ``target_db`` within ``tol_db``: bisection on
    log x (the noise's RMS and the filter's bandwidth are scales), ``rising`` whether the closure grows with x (the noise) or falls
    (the filter's bandwidth). Returns ``x``, ``sec_db``, ``evals`` (every ``(x, sec_db)`` measured) and ``converged``.

    Raises
    ------
    ValueError
        A range not above 0, or one whose ends do not hold the target between them (the closure at each end named).

    Examples
    --------
    >>> r = stress_to(lambda x: 10 * x, 3.4, 0.01, 1.0, tol_db=0.01, rising=True)
    >>> abs(r["sec_db"] - 3.4) <= 0.01, r["converged"]
    (True, True)
    """
    if not 0 < float(lo) < float(hi):
        raise ValueError(f"a stress's range is above 0 and rising: {lo!r} to {hi!r}")
    evals = []

    def at(x):
        v = float(sec_of(float(x)))
        evals.append((float(x), v))
        return v

    a, b = float(lo), float(hi)
    fa, fb = at(a), at(b)
    sign = 1.0 if rising else -1.0
    if not (sign * (fa - target_db) <= 0 <= sign * (fb - target_db)):
        raise ValueError(f"the eye closure does not reach {target_db:g} dB within the stress's range: {fa:.4g} dB at {a:.4g}, "
                         f"{fb:.4g} dB at {b:.4g}")
    for x, v in ((a, fa), (b, fb)):
        if abs(v - target_db) <= tol_db:
            return {"x": x, "sec_db": v, "evals": evals, "converged": True}
    while len(evals) < int(max_evals):
        mid = math.sqrt(a * b)
        v = at(mid)
        if abs(v - target_db) <= tol_db:
            return {"x": mid, "sec_db": v, "evals": evals, "converged": True}
        if sign * (v - target_db) < 0:
            a = mid
        else:
            b = mid
    x, v = min(evals, key=lambda e: abs(e[1] - target_db))
    return {"x": x, "sec_db": v, "evals": evals, "converged": False}


def calibrate_srs_signal(profile: Profile | None = None, *, corner: str = "nominal", seeds: tuple = SRS_SEEDS,
                         periods: int = SRS_PERIODS) -> dict:
    """The stressed signal of the OCI's stressed receiver test, calibrated (the OCI's Table 2-4 gives its
    SEC, 3.4 dB, and no recipe, so the steps follow IEEE 802.3's NRZ test, 95.8.8.2, in paraphrase, with this profile's numbers, and
    only as far as the OCI's own conditions go):

    1. the extinction ratio at the OCI's least (3.5 dB, Table 2-2), from the linear E/O's drive in closed form, d = (r - 1) / (r + 1);
    2. the noise off, the low-pass filter's bandwidth that puts the SEC at ``srs_isi_sec_db`` (2.5 dB, an assumption: the OCI states
       no share of the closure for the filter), within ``srs_sec_tolerance_db`` (:func:`stress_to`; SSPR is a fixed pattern, so with
       no noise one seed is every seed);
    3. the noise's RMS that then puts the mean of the SECs on ``seeds`` (:data:`SRS_SEEDS`) at the OCI's 3.4 dB, within the
       tolerance (one seed's SEC spreads wider than the tolerance, so the tolerance holds the mean).

    Each SEC by :func:`srs_sec` on the same symbols and noise per seed, so the closure, and the mean, are monotone in each stress.
    Returns the signal (``drive``, ``lpf_hz``, ``noise_rms_v``, ``noise_band_hz``, ``power_dbm``) with its measured ``sec_db`` (the
    mean), ``sec_seeds_db`` (each seed's), ``sec_isi_db``, extinction ratio and OMA at the converter's output (``oma_dbm``, the first
    seed's), the targets, every measurement, and ``met`` (the mean within the tolerance).

    Raises
    ------
    ValueError
        A stress whose range does not reach its target (:func:`stress_to`).
    """
    t0 = time.perf_counter()
    p = _profile(profile, corner)
    oci = _oci_rows()
    target, isi = float(oci.value("srs_sec_db")), _num(p, "srs_isi_sec_db")
    tol = _num(p, "srs_sec_tolerance_db")
    r = 10.0 ** (_oci_extinction_min_db() / 10.0)
    d = (r - 1.0) / (r + 1.0)
    f_b = _num(p, "f_b") * 1e9
    seeds = tuple(int(sd) for sd in seeds)
    if not seeds:
        raise ValueError("the stressed signal's calibration needs at least one seed")
    base = {"drive": d, "lpf_hz": f_b, "noise_rms_v": 0.0, "noise_band_hz": _num(p, "srs_noise_band_hz"), "power_dbm": 0.0}
    sec = lambda sig, seed=seeds[0], **kw: srs_sec(p, sig, seed=seed, periods=periods, **kw)      # noqa: E731
    mean = lambda sig: float(np.mean([sec(sig, seed=sd)["sec_db"] for sd in seeds]))            # noqa: E731
    lpf = stress_to(lambda f: sec({**base, "lpf_hz": f}, noise=False)["sec_db"], isi, SRS_LPF_RANGE[0] * f_b, SRS_LPF_RANGE[1] * f_b,
                    tol_db=tol, rising=False)
    base["lpf_hz"] = lpf["x"]
    noise = stress_to(lambda v: mean({**base, "noise_rms_v": v}), target, 1e-4 * d, 0.5 * d, tol_db=tol, rising=True)
    base["noise_rms_v"] = noise["x"]
    each = {sd: sec(base, seed=sd) for sd in seeds}
    final = each[seeds[0]]
    sec_db = float(np.mean([e["sec_db"] for e in each.values()]))
    return {**base, "sec_db": sec_db, "sec_seeds_db": {int(sd): float(e["sec_db"]) for sd, e in each.items()},
            "sec_isi_db": lpf["sec_db"], "extinction_ratio_db": final["extinction_ratio_db"],
            "oma_dbm": final["oma_dbm"], "p_ave_dbm": final["p_ave_dbm"], "target_sec_db": target, "target_isi_db": isi,
            "tolerance_db": tol, "extinction_target_db": _oci_extinction_min_db(),
            "met": bool(abs(sec_db - target) <= tol), "lpf_evals": lpf["evals"], "noise_evals": noise["evals"],
            "converged": bool(lpf["converged"] and noise["converged"]), "pattern": SRS_PATTERN, "periods": int(periods),
            "seeds": list(seeds), "receiver_bt4_hz": final["receiver_bt4_hz"], "seconds": time.perf_counter() - t0}


def mrm_cpo_nrz_srs_link(profile: Profile | None = None, signal: Mapping | None = None, *, corner: str = "nominal",
                         **build) -> Link:
    """The design's receiver under the OCI's stressed receiver test: the victim's lane up to TP3 replaced by the
    stressed signal (:func:`srs_source`, calibrated by :func:`calibrate_srs_signal` when ``signal`` is None) and its attenuator, the
    victim's ``plant``, set so its OMA at TP3 is the OCI's SRS limit (-6.2 dBm); the neighbours' lanes the design's own transmitters,
    each at the OCI's aggressor OMA at TP3 (-3.2 dBm, 3 dB above the victim's limit; their closed-form OMA at TP3 from
    :func:`mrm_cpo_nrz_power_budget` moved by :func:`with_lane_powers`); the receiver the design's, everything from TP3 on. The
    victim's transmit bus (its neighbours' rings on its light) goes with its transmitter: the stressed signal is a test source's.

    ``build``: :func:`mrm_cpo_nrz_link`'s keywords (``neighbours`` stays True: the test runs every lane).

    Raises
    ------
    ValueError
        ``neighbours=False`` (the OCI's test runs the aggressors).
    """
    p = _profile(profile, corner)
    if not build.get("neighbours", True):
        raise ValueError("the OCI's stressed receiver test runs every lane: neighbours=False is not this test")
    sig = calibrate_srs_signal(p) if signal is None else dict(signal)
    oci = _oci_rows()
    base = mrm_cpo_nrz_link(p, corner=corner, **build)
    tb = base.blocks["sampler"].timebase
    cut = base.through.index("plant_mpi" if "plant_mpi" in base.through else PLANT) + 1
    gone = set(base.through[:cut])
    feeds = dict(base.feeds)
    moved = True
    while moved:                                      # every side chain into a block that is gone, and the chains into those
        moved = False
        for key in list(feeds):
            if key.partition(".")[0] in gone:
                gone |= set(feeds.pop(key))
                moved = True
    src = srs_source(p, tb, sig)
    voa = OpticalAttenuator(PLANT, loss_db=float(sig["oma_dbm"]) - float(oci.value("srs_oma_dbm")))
    if voa.loss_db < 0:
        src[-1] = dataclasses.replace(src[-1], power_dbm=float(src[-1].power_dbm) - voa.loss_db)
        voa = OpticalAttenuator(PLANT, loss_db=0.0)
    blocks = {b.name: b for b in (*src, voa)}
    blocks.update({n: b for n, b in base.blocks.items() if n not in gone})
    link = Link(blocks=blocks, through=(*(b.name for b in src), PLANT, *base.through[cut:]), aggressors=list(base.aggressors),
                routes=list(base.routes), feeds=feeds, feed_symbols={k: v for k, v in base.feed_symbols.items() if k in feeds},
                adapters=dict(base.adapters))
    tp3 = mrm_cpo_nrz_power_budget(p, reflections=build.get("reflections", True))["tp3_oma_dbm"]
    now = tp3 + float(_num(p, "aggressor_offset_db")) if "aggressor_offset_db" in p.parameters else tp3
    offset = float(oci.value("srs_aggressor_oma_dbm")) - now
    out = dict(link.blocks)
    out.update(with_lane_powers(link, {pre: offset for pre in lanes_of(link) if pre}))
    return dataclasses.replace(link, blocks=out, aggressors=list(link.aggressors), routes=list(link.routes))


def srs_count(conf: ConfiguredLink, settings: Mapping, profile: Profile, x_db: float, n_symbols: int, *, seed: int = 1,
              record=()) -> tuple:
    """A count of the stressed receiver test with the victim's received OMA moved by ``x_db`` from the SRS limit, the neighbours
    held at the aggressor OMA (:func:`count_lowered` on the victim's lane alone). Returns ``(Count, result, settle_ui, step_ui)``."""
    return count_lowered(conf, settings, profile, x_db, n_symbols, seed=seed, record=record, lanes=("",))


def _at_limit_counts(count, goal: float, n0: int, cap: int) -> dict:
    """:func:`~linkelf.system._designs._counted.limit_verdict` on ``count(n)`` (a ``(Count, result, settle_ui, step_ui)`` at the
    limit), each count's loop kept beside it (``loops``: its report, its lock and phase RMS, the run's warnings)."""
    from linkelf.system._designs import _counted as C

    seen = []

    def one(n):
        c, r, settle, at = count(int(n))
        view = loop_report(r)
        t = _timing(r, settle)
        seen.append({"n": int(c.n), "statement": c.text, "step_ui": at, "settle_ui": int(settle), "loop": view,
                     "loop_said": loop_said(view, settle), "lock_ui": float(np.mean(t)) if t.size else None,
                     "phase_rms_ui": float(np.std(t)) if t.size else None, "run_warnings": list(r.provenance.warnings)})
        return c

    v = C.limit_verdict(one, goal, start_n=int(n0), cap_n=int(cap))
    return {**v, "loops": seen}


def sensitivity_verdict(conf: ConfiguredLink, settings: Mapping, profile: Profile, tdec_db: float, *, start_n: int = _TD_SYMBOLS,
                        cap_n: int | None = None) -> dict:
    """The receiver sensitivity's verdict against the OCI's limit: the limit max(-8.2, TDEC - 9.6) dBm OMA at TP3
    (Table 2-3's row, ``tdec_db`` the TDEC of the transmitter it is measured with), the received power moved there from the design's
    TP3 OMA (:func:`count_lowered`: stepped down within the run after the loop's pull-in where it is lowered), and counts at it
    lengthened until their 99 % interval decides (:func:`~linkelf.system._designs._counted.limit_verdict`: ``"met"``, ``"not met"``
    or ``"inconclusive at this length"``, from ``start_n`` bits up to ``cap_n``, default
    :data:`~linkelf.system._designs._counted.VERDICT_CAP_BITS`). Returns the verdict's figures with ``limit_dbm``, ``x_db``,
    ``tp3_oma_dbm`` (the design's), ``rule`` and ``loops``."""
    from linkelf.system._designs import _counted as C

    row = _oci_rows().value("rx_sensitivity_oma_max")
    limit = max(float(row["constant_dbm"]), float(tdec_db) + float(row["offset_db"]))
    tp3 = float(mrm_cpo_nrz_power_budget(profile, reflections=_reflects(conf.link))["tp3_oma_dbm"])
    x = limit - tp3
    goal = _num(profile, "DER_0")
    v = _at_limit_counts(lambda n: count_lowered(conf, _plain(settings), profile, x, n, record=(Probe("sampler", "timing"),)), goal,
                         start_n, C.VERDICT_CAP_BITS if cap_n is None else cap_n)
    return {**v, "limit_dbm": limit, "limit_rule": row["expression"] + " dBm OMA at TP3 (the OCI's Table 2-3)", "tdec_db": float(tdec_db),
            "x_db": x, "tp3_oma_dbm": tp3}


def stressed_sensitivity(conf: ConfiguredLink, settings: Mapping, profile: Profile, *, start_db: float = 0.0,
                         verdict_n: int = _TD_SYMBOLS, verdict_cap_n: int | None = None) -> dict:
    """The stressed receiver sensitivity, SRS (the OCI's own reading): the victim's
    received OMA at which the stressed receiver test's count is the target (``DER_0``, 2.4e-4), found as the sensitivity is
    (:func:`~linkelf.system._designs._counted.power_search`: each trial long enough for 100 errors at the target, a secant on Q
    against the received power, the interval rule), bracketed (trials whose 99 % intervals lie wholly
    on both sides of the target about the answer, which is read between them, never beyond), every trial a count of
    :func:`srs_count` (the loop acquiring at the SRS limit and the victim's power stepped down within the run where it is lowered) with the loop that ``settings`` give it (the design's, as the record tool passes them; nothing here
    tunes it again). Judged against the OCI's limit (-6.2 dBm OMA, Table 2-3) by counts at the limit (the victim at -6.2 dBm OMA)
    lengthened until their 99 % interval decides (:func:`~linkelf.system._designs._counted.limit_verdict`, from ``verdict_n`` bits
    to ``verdict_cap_n``, default :data:`~linkelf.system._designs._counted.VERDICT_CAP_BITS`): ``"met"``, ``"not met"`` or
    ``"inconclusive at this length"``. Where a trial's loop did not hold it warns (:func:`loop_said`).

    Returns ``srs_oma_dbm`` and its interval, ``limit_dbm``, ``verdict`` (its counts in ``at_limit``), ``met`` (the verdict
    ``"met"``), ``margin_db`` (the limit less the SRS) and its interval, ``aggressor_oma_dbm``, ``trials``, ``bracketed``,
    ``converged``, ``target``.

    Raises
    ------
    ValueError
        A link that is not the stressed receiver test's (no stressed signal, :data:`SRS_SOURCE`, on its through path; no neighbour
        lane), settings without the slicer's levels, or a target too deep to count (below
        :data:`~linkelf.system._designs._counted.COUNT_FLOOR`: the OCI's is 2.4e-4).

    Warns
    -----
    LinkElfWarning
        A trial whose clock recovery did not hold, naming the power."""
    from linkelf.system._designs import _counted as C

    oci = _oci_rows()
    limit = float(oci.value("srs_oma_dbm"))
    goal = _num(profile, "DER_0")
    if tuple(conf.link.through[:len(SRS_SOURCE)]) != SRS_SOURCE or not any(lanes_of(conf.link)[1:]):
        raise ValueError(f"{profile.name}: not the stressed receiver test's link: its through path starts {conf.link.through[:4]}, "
                         f"its lanes {lanes_of(conf.link)}; build it with mrm_cpo_nrz_srs_link")
    if "dfe.levels_v" not in settings:
        raise ValueError(f"{profile.name}: the stressed receiver test's counts need the slicer's levels (dfe.levels_v), which move with "
                         "the victim's photocurrent: give a solved receiver's settings")
    if goal < C.COUNT_FLOOR:
        raise ValueError(f"{profile.name}: the target {goal:g} is too deep to count (below {C.COUNT_FLOOR:g}); the stressed receiver "
                         "test is read at a counted ratio (the OCI's 2.4e-4)")
    seen = []

    def count(x):
        c, r, settle, at = srs_count(conf, _plain(settings), profile, x, C.symbols_for(goal, 1))
        view = loop_report(r)
        said = loop_said(view, settle)
        seen.append({"x_db": float(x), "step_ui": at, "settle_ui": int(settle), "loop": view, "loop_said": said})
        if said is not None:
            warnings.warn(f"{profile.name}: the stressed receiver test's count at {limit + float(x):.3g} dBm OMA: {said}", LinkElfWarning,
                          stacklevel=2)
        return c

    s = C.power_search(count, goal, start_db=float(start_db), bracket=True)
    x = s["x_db"]
    lo, hi = s["x_interval_db"]
    srs = limit + x
    v = _at_limit_counts(lambda n: srs_count(conf, _plain(settings), profile, 0.0, n, record=(Probe("sampler", "timing"),)), goal,
                         verdict_n, C.VERDICT_CAP_BITS if verdict_cap_n is None else verdict_cap_n)
    return {"srs_oma_dbm": srs, "srs_oma_interval_dbm": (limit + lo, limit + hi), "limit_dbm": limit, "verdict": v["verdict"],
            "met": v["verdict"] == "met", "at_limit": v, "margin_db": limit - srs, "margin_interval_db": (-hi, -lo),
            "aggressor_oma_dbm": float(oci.value("srs_aggressor_oma_dbm")), "trials": s["trials"], "loops": seen,
            "bracketed": s["bracketed"], "converged": s["converged"], "seconds": s["seconds"], "target": goal}


BUILDER = Builder("mrm_cpo_nrz", _build, corners=tuple(CORNERS), parts=("link", "transmitter"),
                  variants={"link": {"dispersion": None, "neighbours": True, "tx_jitter": True, "laser_noise": True, "thermal": True,
                                     "neighbour_shot_noise": True, "bus_rings": True, "reflections": True},
                            "transmitter": {"samples_per_ui": None, "tx_jitter": True, "laser_noise": True, "thermal": True,
                                            "reflections": True, "rin_test": False}},
                  run=_run, run_options=("stimulus", "n_symbols", "settle_ui", "seed"), settings=_found, count_at_power=_count_at_power,
                  tdec_profile=_OCI_NAME)

"""The electrical ports' and channels' return-loss, insertion-loss and signaling-rate checks, each by its clause:
builders of the system catalog beside :func:`~linkelf.system.tx_characterization.run_tx_characterization`, on the numbers of
:mod:`linkelf.profiles.electrical_limits`.

**Effective return loss** (:func:`run_erl_check`): a port's reflection, or a channel's or cable assembly's two-port, judged by
IEEE 802.3 Annex 93A.5 with the clause's ERL table and COM table values (:func:`~linkelf.profiles.electrical_limits.erl_spec`):

- the transmitter at TP2 and the receiver at TP3: 802.3ck-2022 162.9.4.8 and 162.9.5.5 (Tables 162-14 and 162-20), P802.3dj D3.3
  179.9.4.8.1 and 179.9.5.6.1 (Tables 179-10 and 179-24; a draft);
- the cable assembly at TP1 and at TP4: 162.11.3 (Tables 162-19 and 162-20), 179.11.3.1 (Tables 179-19 and 179-24);
- the channel at TP0 and at TP5: 163.10.3 (Tables 163-12 and 163-11), 178.10.3.1 (Tables 178-16 and 178-15).

The reflection is taken in the clause's reference impedance (100 ohm differential in 802.3ck-2022, 92.5 ohm in the draft); a
reflection in another reference is refused unless ``renormalize=True`` asks for it. T_fx follows the clause: its table's value
(163, 178: 0), or twice the test fixture's delay (179; the fixture's provider gives it) less 0.2 ns (162), from
``fixture_delay_s`` (read from a fixture's S-parameters, if wanted, by
:func:`~linkelf.core.analysis.fixture_differences.fixture_delay_s`) or ``t_fx_s``. Each end the clause names is judged; a channel or
cable assembly whose COM is greater than 4 dB is waived from the limit where the clause says so (162.11.3 and Table 162-18,
178.10.3.1 and Table 178-13, 179.11.3.1 and Table 179-18), and its ERL is still reported. The ERL itself is
:func:`~linkelf.core.analysis.tdr.reflection_erl`, 93A.5 whole, the statistical engine's own steps.

**Insertion loss** (:func:`run_insertion_loss_check`): a channel's or cable assembly's s21 in the clause's reference, against each
limit of :func:`~linkelf.profiles.electrical_limits.insertion_loss_limits`:

- requirements (normative, judged in :attr:`InsertionLossCheck.passed`): 162.11.2, the cable assembly's loss at 26.56 GHz at most
  19.75 dB and at least 11 dB (Table 162-18), and at every frequency from 0.05 GHz to 40 GHz at least Equation (162-19); 179.11.2,
  the cable assembly's fitted loss (Annex 93A.3, from 0.01 GHz to 67 GHz in steps of at most 0.01 GHz) at 53.125 GHz at most 19,
  24, 29 or 34 dB by class CA-A to CA-D and at least 16 dB (Table 179-18, a draft);
- recommendations (reported in :attr:`InsertionLossCheck.recommendations_met`, never a failure): 163.10.2, the channel's loss at
  26.56 GHz at most 28 dB (Table 163-10) and at every frequency from 0.01 GHz to 40 GHz at most Equation (163-5); 178.10.2, the
  channel's loss from TP0d to TP5d (both device packages included: the caller cascades them) at most 40 dB at 53.125 GHz; and, on
  the further paths ``device=`` asks for, 802.3ck-2022 Annex 162A's for the CR PMDs: the host from TP0 to TP2 or TP3 to
  TP5 with the test fixture at most Equation (162A-3) from 0.01 GHz to 50 GHz (``"host"``), and the channel from TP0 to TP5 at most
  28.5 dB at 26.56 GHz (Table 162A-1, ``"channel"``).

A loss at one frequency is read between the measured points linearly in dB
(:func:`~linkelf.core.analysis.channel_fom.loss_db_at`), a curve is held at every measured frequency in its range, and the fitted
loss is :func:`~linkelf.core.analysis.loss_fits.fitted_insertion_loss`. The measurement must reach each frequency the clause
names: nothing is extrapolated.

**Signaling rate** (:func:`check_signaling_rate`): a run's baud and frequency offset against the clause's range, nominal +- ppm:
the transmitter's (162.9.4, 163.9.2, 178.9.2.1, 179.9.4.1: +-50 ppm) and the receiver's, the range over which the receiver must
meet its requirements (162.9.5.1, 163.9.3.1: +-100 ppm; 178.9.3.2, 179.9.5.1: +-50 ppm). In a time-domain link the transmitter's
rate is its time base's 1 / UI; a receiver sampler's frequency offset is the drift of its clock against that signal, so the
signaling rate the receiver sees, against a receiver clock at the nominal rate, is the link's baud offset by that ppm.

**The transmitter test fixture** (:func:`run_fixture_check`): the fixture from TP0 to TP0v of 802.3ck-2022
163.9.2.1 and P802.3dj D3.3 178.9.2.2, from its S-parameters in the clause's reference, against
:func:`~linkelf.profiles.electrical_limits.fixture_spec`:

- its insertion loss at 26.56 GHz between 1.7 dB and 5 dB (163.9.2.1.1), or at 53.125 GHz between 3.4 dB and 8.5 dB (178.9.2.2.1;
  the draft's recommendation that it be as low as feasible is reported, never judged), read as a loss at one frequency is above;
- the magnitude of its insertion loss deviation at most 0.2 dB over 0.05 GHz to 26.56 GHz (163) or 67 GHz (178): the deviation of
  Annex 93A.4, Equation (93A-55), the measured loss less its fit by 93A.3 over that band
  (:func:`~linkelf.core.analysis.loss_fits.fitted_insertion_loss`). Both subclauses bound the magnitude over a band, which reads as
  every frequency of it, and name T_t, f_b and f_r, which only the figure of merit FOM_ILD of Equation (93A-56) with the weights of
  Equation (93A-57) uses: the reading is open (``reading`` None in the profile). The check gives both, the largest magnitude and
  FOM_ILD (:func:`~linkelf.core.analysis.channel_fom.mean_weighted_rms` of the deviation with
  :func:`~linkelf.core.analysis.channel_fom.icn_power_weight`), and judges what both readings agree on; FOM_ILD is never above the
  largest magnitude (each weight is at most 1), so a fixture within the bound at every frequency passes under both, one with
  FOM_ILD above it fails under both, and one between is not proven until the reading is chosen (``reading=``, or the profile's);
- its ERL at TP0v by 93A.5 with Table 163-6 (or 178-7) and, for what those tables do not give, the clause's COM table: the ERL
  path of :func:`run_erl_check` on the fixture's two-port with its TP0v port (port 2 by default: port 1 at TP0), its TP0 side in
  the reference; at least 15 dB.

The fixture's common-mode to common-mode return loss (163.9.2.1.3, 178.9.2.2.3) is not judged: common-mode treatment is deferred.
The fixture must be measured on a uniform grid that reaches the frequencies the clause names, in the clause's
reference (or ``renormalize=True``).

**Clause 162's test fixtures**: 802.3ck-2022 Annex 162B specifies the TP2 or TP3 test fixture (162B.2, the
host compliance board, which every transmitter measurement at TP2 and receiver measurement at TP3 is made with, and the C2M hosts'
at TP1a and TP4a, 162B.1) and the cable assembly test fixture (162B.3, at both ends of the cable assembly measurements) in a mated
state (162B.4). :func:`run_fixture_check` judges the mated fixtures' two-port, port 1 at the TP2 or TP3 test fixture's test
connector and port 2 at the cable assembly test fixture's:

- its insertion loss at every measured frequency from 0.01 GHz to 50 GHz at most Equation (162B-3) and at least Equation (162B-4),
  the tightest point reported (162B.4.1);
- FOM_ILD (Equations (93A-56) and (93A-57) with f_b 53.125 GHz, T_t 8.5 ps, f_r 0.75 f_b; the fit over 0.05 GHz to 40 GHz) at most
  0.15 dB: the text bounds FOM_ILD itself, so the deviation reads one way (``reading`` ``"fom_ild"``, and no other is taken);
- its ERL by 93A.5 with Table 162B-1 (T_fx 0: the whole fixture; DER_0 1e-5) and, for what that table does not give, Table 162-20,
  at least 10.3 dB at both test connectors: 162B.4.2 names no end, so both are judged (LinkElf's reading, the profile's ``ends``
  source).

Each fixture's reference insertion loss has no limit (162B.2.1 and 162B.3.1: an actual fixture's difference from it is accounted for
in the measurements; the mated fixtures' Equation (162B-5), 6.6 dB at 26.56 GHz by 162B.1, lies between their limits): the difference
is reported by frequency and at 26.56 GHz (:func:`fixture_reference_difference`, :class:`ReferenceDifference`, and in
:attr:`FixtureCheck.references`), never judged. The mated fixtures' common-mode conversion and return losses (162B.4.3 to 162B.4.5)
are not covered, and their integrated crosstalk noise (162B.4.6) waits for text: its methods, 110B.1.3.6 and
Equations (92-44) to (92-48) of IEEE Std 802.3-2022, are not covered by LinkElf. The limits of both are profile data, not judged.

**Annex 179B's test fixtures**: P802.3dj D3.3 Annex 179B specifies the test fixtures of the draft's Clause 179
and of Annex 176D's hosts and modules (179B.1; 176D.6.2: the HCB is 179B.2's TP2 or TP3 test fixture, the MCB 179B.3's cable
assembly test fixture) in a mated state (179B.4), as Annex 162B does. :func:`run_fixture_check` with the profile of Clause 179 or of
the 176D host or module judges the mated fixtures' two-port in the 92.5 ohm reference of 179B.1.1:

- its insertion loss at every measured frequency from 0.01 GHz to 67 GHz at most Equation (179B-3) and at least Equation (179B-4);
- FOM_ILD (f_b 106.25 GHz, T_t 5 ps, f_r 0.55 f_b; the fit over 0.05 GHz to 67 GHz in steps of 0.01 GHz) at most 0.15 dB: the text
  bounds FOM_ILD itself, one reading;
- its ERL by 93A.5 with Table 179B-1 (DER_0 2e-5, N 1600) and Table 179-24 for the rest, with the reference impedance 179B.4.2.1 sets
  (92.5 ohm), at both test connectors and twice: at least 10.3 dB with T_fx 0.15 ns and at least 9 dB with T_fx 0
  (:attr:`FixtureCheck.further_erl`).

The references, Equations (179B-1), (179B-2) and (179B-5), are reported at 53.125 GHz and never judged. Given the TP2 or TP3 fixture
alone (``boards={"tp2_tp3": ...}``), the cable assembly fixture's loss is also reported as 179B.3.1 derives it, the mated pair's
loss less the TP2 or TP3 fixture's (:attr:`ReferenceDifference.derived`). The modal return losses and ERL, SCMR_CH and the
common-mode conversion (179B.4.2.2, 179B.4.2.3, 179B.4.3) are not covered; the integrated crosstalk noise (179B.4.4) waits
for Equations (92-44) to (92-48).

Inputs: a reflection or two-port is a complex array (one differential port) with ``f_hz``, an
:class:`~linkelf.core.signal.analog.sparams.S2p` (a differential two-port) with ``f_hz``, a network block of a link
(:class:`~linkelf.blocks.network.TouchstoneNetwork`, :class:`~linkelf.blocks.network.S2pNetwork`, ...), or a Touchstone file: a
``.s4p`` (four single-ended pins, ``port_order`` (in+, in-, out+, out-) or detected), a ``.s2p`` as ``s2p_as`` states it
(``"pair"``: the two pins of one differential port, a one-port reflection; ``"differential"``: a differential two-port) or a
``.s1p`` (one differential port). Arrays and S2p are in a single-ended reference ``z0_ohm`` (default 50 ohm, a differential
100 ohm); a block or a file states its own.

**The chip-to-chip annexes** run on the same checks with their profiles: 802.3ck-2022 Annex 120F (the channel's ERL at
TP0 and at TP5 by 120F.4.3, at least 9.7 dB; the recommended loss of 120F.4.2, 20 dB at 26.56 GHz and Equation (120F-2); the
transmitter's +-50 ppm and the receiver's +-100 ppm, +-50 ppm for the draft's 800GAUI-8 and 1.6TAUI-16, ``interface=``; the test
fixture of 163.9.2.1, by 120F.2) and P802.3dj D3.3 Annex 176C (the channel's ERL by 176C.7.3.1, at least 9.7 dB, waived above a COM
of 4 dB; the recommended 32 dB at 53.125 GHz from TP0d to TP5d; +-50 ppm; the test fixture of 178.9.2.2). Annex 120F's channel ERL
takes DER_0 by the COM table's case (``choices=``, P802.3dj D3.3's change to Table 120F-8).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import NamedTuple

import numpy as np

from linkelf.blocks.network import Network
from linkelf.core.analysis.channel_fom import icn_power_weight, loss_db_at, mean_weighted_rms
from linkelf.core.analysis.loss_fits import FittedLoss, fitted_insertion_loss, loss_limit_db
from linkelf.core.analysis.tdr import (ERL_RESPONSE_RULES, ReflectionErl, one_port_renormalized, reflection_erl,
                                       renormalized_reflection)
from linkelf.core.signal.analog.channel import reverse_s2p
from linkelf.core.signal.analog.sparams import S2p
from linkelf.io.com_channels import read_channel_sparameters
from linkelf.io.touchstone import limit_frequency_range, read_touchstone, renormalize as renormalize_n_port
from linkelf.profiles.base import ProfileConflict
from linkelf.profiles.electrical_limits import (DEVIATION_READINGS, DeviationLimit, ErlSpec, FixtureSpec, LossLimit, RateRange, ReferenceLoss,
                                                electrical_limits_profile, erl_spec, fixture_spec, insertion_loss_limits,
                                                signaling_rate_range)

__all__ = ["RATE_GUARD_PPM", "MeasuredPorts", "ErlEnd", "ErlCheck", "LossRow", "InsertionLossCheck", "RateCheck", "measured_ports",
           "erl_t_fx_s", "run_erl_check", "run_insertion_loss_check", "check_signaling_rate", "T_T_F_T", "LIMIT_GUARD_DB", "DeviationRow", "FixtureCheck",
           "fixture_deviation", "run_fixture_check", "ReferenceDifference", "fixture_reference_difference"]

#: a rate this close to a range's edge, in ppm, is on it: floating-point rounding of a baud given in Hz, far below anything measured
RATE_GUARD_PPM = 1e-6


# ------------------------------------------------------------------ the input: a reflection or a two-port, in the clause's reference

class MeasuredPorts(NamedTuple):
    """A device's or channel's differential ports as the checks take them (:func:`measured_ports`).

    ``f_hz``; ``two_port`` (S2p, port 1 the first test point) or ``one_port`` (the reflection of one differential port), the
    other None, both in the single-ended reference ``z0_ohm``; ``z_t_ohm``, the clause's; ``given_z0_ohm``, the input's (a file of
    single-ended pins is renormalized pin by pin as it is read, so its ``z0_ohm`` is already ``z_t_ohm``); ``what``, the input
    in words. :meth:`reflection` and :meth:`transmission` give the data in ``z_t_ohm``."""

    f_hz: np.ndarray
    two_port: S2p | None
    one_port: np.ndarray | None
    z0_ohm: float
    z_t_ohm: float
    given_z0_ohm: float
    what: str

    @property
    def renormalized(self) -> bool:
        """Whether the input is judged in another reference than its own."""
        return not math.isclose(self.given_z0_ohm, self.z_t_ohm)

    def reflection(self, port=None) -> np.ndarray:
        """The reflection at ``port`` (1 or 2 of the two-port; None for the one-port) in ``z_t_ohm``: the two-port renormalized
        at both ports and its s_ii taken (:func:`~linkelf.core.analysis.tdr.renormalized_reflection`), or the one-port
        renormalized (:func:`~linkelf.core.analysis.tdr.one_port_renormalized`), as the statistical engine takes a channel's."""
        if port is None:
            if self.one_port is None:
                raise ValueError("a two-port: say which port")
            if math.isclose(self.z0_ohm, self.z_t_ohm):
                return self.one_port
            return one_port_renormalized(self.one_port, 2 * self.z0_ohm, 2 * self.z_t_ohm)
        if self.two_port is None:
            raise ValueError("a one-port reflection has no port to choose")
        s = self.two_port if int(port) == 1 else reverse_s2p(self.two_port)
        return renormalized_reflection(s, 2 * self.z0_ohm, 2 * self.z_t_ohm)

    def transmission(self) -> np.ndarray:
        """s21 of the two-port in ``z_t_ohm`` (both ports renormalized, :func:`~linkelf.io.touchstone.renormalize`)."""
        if self.two_port is None:
            raise ValueError("a one-port reflection has no transmission")
        if math.isclose(self.z0_ohm, self.z_t_ohm):
            return np.asarray(self.two_port.s21)
        s = self.two_port
        m = np.empty((np.size(s.s11), 2, 2), dtype=complex)
        m[:, 0, 0], m[:, 0, 1], m[:, 1, 0], m[:, 1, 1] = s
        return renormalize_n_port(m, 2 * self.z0_ohm, 2 * self.z_t_ohm)[:, 1, 0]


def _cut(f, arrays, f_max_hz):
    if f_max_hz is None:
        return f, arrays
    idx = np.arange(f.size)
    _, fc, _ = limit_frequency_range(idx, f, float(f_max_hz))
    n = fc.size
    return fc, [None if a is None else np.asarray(a)[:n] for a in arrays]


def _mismatch(given, z_t, what):
    return ValueError(f"{what} is in a single-ended reference of {given:g} ohm (differential {2 * given:g} ohm); the clause judges it "
                      f"in {z_t:g} ohm (differential {2 * z_t:g} ohm): give it there, or ask renormalize=True")


def _from_file(path: Path, z_t, renormalize, s2p_as, port_order, f_max_hz):
    suffix = path.suffix.lower()
    t = read_touchstone(path)
    n = t.s.shape[-1]
    if suffix == ".s2p" and s2p_as not in ("pair", "differential"):
        raise ValueError(f"{path.name}: say what the .s2p's two ports are: s2p_as='pair' (the two pins of one differential port, a "
                         "one-port reflection) or s2p_as='differential' (a differential two-port)")
    single_ended = n >= 4 or (n == 2 and s2p_as == "pair")
    if single_ended:
        given = float(t.z_ref_ohm)
        if not math.isclose(given, z_t) and not renormalize:
            raise _mismatch(given, z_t, path.name)
        z_read = z_t if renormalize else given
        c = read_channel_sparameters(path, z_read, np.inf if f_max_hz is None else float(f_max_hz), port_order)
        sdd = c.mixed.sdd
        if n == 2:
            return MeasuredPorts(c.f_hz, None, sdd[:, 0, 0], z_read, z_t, given, f"{path.name} (a pair: one differential port)")
        return MeasuredPorts(c.f_hz, S2p(sdd[:, 0, 0], sdd[:, 0, 1], sdd[:, 1, 0], sdd[:, 1, 1]), None, z_read, z_t, given,
                             f"{path.name} (four pins, port order {c.port_order.tolist()})")
    given = float(t.z_ref_ohm) / 2                            # a differential file's reference is the differential one
    f, s = t.f_hz, t.s
    if n == 1:
        f, (rl,) = _cut(f, [s[:, 0, 0]], f_max_hz)
        return _differential(f, None, rl, given, z_t, renormalize, f"{path.name} (one differential port)")
    if n == 2:
        f, parts = _cut(f, [s[:, 0, 0], s[:, 0, 1], s[:, 1, 0], s[:, 1, 1]], f_max_hz)
        return _differential(f, S2p(*parts), None, given, z_t, renormalize, f"{path.name} (a differential two-port)")
    raise ValueError(f"{path.name}: a .s1p, .s2p or .s4p (or a larger file with a port_order), not a {n}-port")


def _differential(f, two_port, one_port, z0, z_t, renormalize, what):
    if not math.isclose(z0, z_t) and not renormalize:
        raise _mismatch(z0, z_t, what)
    two = None if two_port is None else S2p(*(np.asarray(x) for x in two_port))
    one = None if one_port is None else np.asarray(one_port)
    return MeasuredPorts(np.asarray(f, dtype=float), two, one, float(z0), float(z_t), float(z0), what)


def measured_ports(data, z_t_ohm, *, f_hz=None, z0_ohm=None, renormalize=False, s2p_as=None, port_order=None,
                   f_max_hz=None) -> MeasuredPorts:
    """A reflection or a two-port, in the single-ended reference ``z_t_ohm`` the clause judges it in.

    Parameters
    ----------
    data : array_like, S2p, Network, str or Path
        A complex reflection of one differential port on ``f_hz``; an S2p (a differential two-port) on ``f_hz``; a network block
        (its two-port view, on its measured frequencies or ``f_hz``); or a Touchstone file (``.s4p``, ``.s2p`` with ``s2p_as``,
        ``.s1p``).
    z_t_ohm : float
        The clause's single-ended reference (half its differential one).
    f_hz : array_like, optional
        The frequencies of an array or S2p (required), or where to take a computed block's two-port.
    z0_ohm : float, optional
        The single-ended reference of an array or S2p; default 50 ohm. A block or a file states its own, and this is refused
        with one.
    renormalize : bool, default False
        Take an input in another reference to ``z_t_ohm`` (a file of single-ended pins renormalized pin by pin, then made
        differential; differential data renormalized as a differential port or two-port); without it such an input is refused.
    s2p_as : {"pair", "differential"}, optional
        What a ``.s2p`` file's two ports are (required with one).
    port_order : sequence of int or mapping, optional
        A ``.s4p``'s (or larger file's) pins (in+, in-, out+, out-), 0-based; detected for a ``.s4p`` when not given
        (:func:`~linkelf.io.com_channels.read_channel_sparameters`).
    f_max_hz : float, optional
        Keep the data up to the first frequency at or above this (:func:`~linkelf.io.touchstone.limit_frequency_range`).

    Returns
    -------
    MeasuredPorts

    Raises
    ------
    ValueError
        An input in another reference without ``renormalize``; an array or S2p without ``f_hz``, or not on it; a ``.s2p``
        without ``s2p_as``; ``z0_ohm`` with a block or a file; a computed block without ``f_hz``.

    Examples
    --------
    >>> f = np.array([1e9, 2e9, 3e9])
    >>> p = measured_ports(np.zeros(3, dtype=complex), 50.0, f_hz=f)          # a matched port at 100 ohm
    >>> p.reflection().tolist(), p.z0_ohm, p.renormalized
    ([0j, 0j, 0j], 50.0, False)
    >>> q = measured_ports(np.zeros(3, dtype=complex), 46.25, f_hz=f, renormalize=True)    # seen from 92.5 ohm
    >>> round(float(q.reflection()[0].real), 6), q.z_t_ohm, q.given_z0_ohm, q.renormalized
    (0.038961, 46.25, 50.0, True)
    """
    z_t = float(z_t_ohm)
    if isinstance(data, (str, Path)):
        if z0_ohm is not None:
            raise ValueError("a Touchstone file states its own reference: z0_ohm is for an array or an S2p")
        return _from_file(Path(data), z_t, renormalize, s2p_as, port_order, f_max_hz)
    if isinstance(data, Network):
        if z0_ohm is not None:
            raise ValueError(f"the block {data.name!r} states its own reference: z0_ohm is for an array or an S2p")
        f = data.measured_f_hz if f_hz is None else f_hz
        if f is None:
            raise ValueError(f"the block {data.name!r} is computed: give f_hz, where to take its two-port")
        f = np.asarray(f, dtype=float).ravel()
        f, parts = _cut(f, list(data.two_port(f)), f_max_hz)
        return _differential(f, S2p(*parts), None, float(getattr(data, "z0_ohm", 50.0)), z_t, renormalize, f"the block {data.name!r}")
    if f_hz is None:
        raise ValueError("an array or an S2p needs its frequencies: give f_hz")
    f = np.asarray(f_hz, dtype=float).ravel()
    z0 = 50.0 if z0_ohm is None else float(z0_ohm)
    if isinstance(data, S2p) or (isinstance(data, tuple) and len(data) == 4):
        parts = [np.asarray(x).ravel() for x in data]
        if any(x.size != f.size for x in parts):
            raise ValueError(f"the two-port's S-parameters are not on the {f.size} frequencies given")
        f, parts = _cut(f, parts, f_max_hz)
        return _differential(f, S2p(*parts), None, z0, z_t, renormalize, "a differential two-port")
    rl = np.asarray(data).ravel()
    if rl.size != f.size:
        raise ValueError(f"a reflection on the frequencies given: {rl.size} values on {f.size} frequencies")
    f, (rl,) = _cut(f, [rl], f_max_hz)
    return _differential(f, None, rl, z0, z_t, renormalize, "a differential reflection")


# ------------------------------------------------------------------ ERL

def erl_t_fx_s(spec: ErlSpec, *, t_fx_s=None, fixture_delay_s=None) -> tuple:
    """T_fx at each of a spec's test points, by its clause's rule.

    ``"table"``: the table's value (163, 178: 0), and nothing may be given. ``"fixture"``: twice the test fixture's delay, less
    the spec's constant (0.2 ns in Clause 162, 0 in the draft's 179), from ``fixture_delay_s``, or T_fx itself from ``t_fx_s``
    (as a fixture's provider gives it). ``"given"`` (a spec made by hand): ``t_fx_s``. A delay or T_fx is one number for every
    end or one per end.

    Raises
    ------
    ValueError
        A value given where the table fixes T_fx; both or neither given where the rule needs one; not one per end; a negative
        or non-finite T_fx or delay.

    Examples
    --------
    >>> from linkelf.profiles.electrical_limits import erl_spec
    >>> [round(x * 1e12, 6) for x in erl_t_fx_s(erl_spec("802.3ck-2022-162-CR", "cable_assembly"), fixture_delay_s=(0.5e-9, 0.6e-9))]
    [800.0, 1000.0]
    >>> erl_t_fx_s(erl_spec("802.3ck-2022-163-KR", "channel"))
    (0.0, 0.0)
    """
    n = len(spec.test_points)

    def per_end(x, what):
        v = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
        if v.size == 1:
            v = np.repeat(v, n)
        if v.size != n:
            raise ValueError(f"{what}: one value, or one per test point ({', '.join(spec.test_points)}); not {v.size}")
        if not np.all(np.isfinite(v)) or np.any(v < 0):
            raise ValueError(f"{what} is finite and at least 0, not {v.tolist()}")
        return v

    if spec.t_fx_rule == "table":
        if t_fx_s is not None or fixture_delay_s is not None:
            raise ValueError(f"{spec.profile}: the clause fixes T_fx at {spec.settings.t_fx_s * 1e9:g} ns ({spec.sources.get('t_fx', '')}); "
                             "give no T_fx or fixture delay")
        return (float(spec.settings.t_fx_s),) * n
    if spec.t_fx_rule == "fixture":
        if (t_fx_s is None) == (fixture_delay_s is None):
            raise ValueError(f"{spec.profile}: T_fx is twice the test fixture's delay"
                             + (f" less {spec.t_fx_less_s * 1e9:g} ns" if spec.t_fx_less_s else "")
                             + " (" + spec.sources.get("t_fx", "") + "): give fixture_delay_s, or T_fx itself as t_fx_s, one of them")
        if t_fx_s is not None:
            return tuple(float(x) for x in per_end(t_fx_s, "t_fx_s"))
        t = 2.0 * per_end(fixture_delay_s, "fixture_delay_s") - spec.t_fx_less_s
        if np.any(t < 0):
            raise ValueError(f"{spec.profile}: twice the fixture delay less {spec.t_fx_less_s * 1e9:g} ns is negative "
                             f"({(t * 1e9).tolist()} ns): a fixture this short is not the clause's")
        return tuple(float(x) for x in t)
    if t_fx_s is None or fixture_delay_s is not None:
        raise ValueError(f"{spec.profile}: a spec made by hand takes T_fx as t_fx_s")
    return tuple(float(x) for x in per_end(t_fx_s, "t_fx_s"))


@dataclass(frozen=True)
class ErlEnd:
    """The ERL at one test point: ``test_point``; ``port`` (of the two-port; None for a one-port); ``t_fx_s``; ``erl`` (the
    :class:`~linkelf.core.analysis.tdr.ReflectionErl`); ``erl_db``; ``limit_db``; ``margin_db`` (ERL less the limit, positive
    inside); ``passed``."""

    test_point: str
    port: int | None
    t_fx_s: float
    erl: ReflectionErl
    erl_db: float
    limit_db: float
    margin_db: float
    passed: bool


@dataclass(frozen=True)
class ErlCheck:
    """What :func:`run_erl_check` finds.

    Attributes
    ----------
    spec : ErlSpec
    ends : tuple of ErlEnd
        One per test point the clause names, in its order.
    ports : MeasuredPorts
        The input as judged.
    waiver_margin_db : float or None
        The COM given for the waiver.
    exempt : bool or None
        True: the clause waives the limit (COM greater than its threshold); False: it has a waiver and the COM given does not
        reach it; None: no waiver, or no COM given.
    """

    spec: ErlSpec
    ends: tuple
    ports: MeasuredPorts
    waiver_margin_db: float | None
    exempt: bool | None

    @property
    def erl_db(self) -> float:
        """The least ERL over the ends."""
        return float(min(e.erl_db for e in self.ends))

    @property
    def passed(self) -> bool:
        """Every end at or above the limit, or the limit waived."""
        return True if self.exempt else all(e.passed for e in self.ends)


def _resolve_spec(profile, device, choices=None) -> ErlSpec:
    if isinstance(profile, ErlSpec):
        if device is not None and device != profile.device:
            raise ProfileConflict(f"the spec is the {profile.device}'s, not the {device}'s")
        if choices:
            raise ProfileConflict("a spec's choices are made when it is built (linkelf.profiles.electrical_limits.erl_spec)")
        return profile
    if device is None:
        raise ProfileConflict("say whose ERL: device, one of the profile's (linkelf.profiles.electrical_limits.erl_devices)")
    return erl_spec(profile, device, choices=choices)


def run_erl_check(reflection, profile, device=None, *, f_hz=None, z0_ohm=None, renormalize=False, port=None, s2p_as=None,
                  port_order=None, f_max_hz=None, t_fx_s=None, fixture_delay_s=None, waiver_margin_db=None,
                  rules=ERL_RESPONSE_RULES, choices=None) -> ErlCheck:
    """A port's, channel's or cable assembly's ERL by its clause, with the limit and the verdict.

    Parameters
    ----------
    reflection : array_like, S2p, Network, str or Path
        As :func:`measured_ports`: one differential port's reflection (a transmitter or receiver), or a two-port: a channel or
        cable assembly (port 1 at its first test point, TP0 or TP1; port 2 at the second, TP5 or TP4), or a device seen through a
        two-port with ``port`` naming the test point's side.
    profile : Profile, str or ErlSpec
        An electrical limits profile (:mod:`linkelf.profiles.electrical_limits`), or a spec (:class:`ErlSpec`) itself.
    device : str, optional
        ``"transmitter"``, ``"receiver"``, ``"channel"`` or ``"cable_assembly"``, as the profile has it (not with a spec).
    f_hz, z0_ohm, renormalize, s2p_as, port_order, f_max_hz
        As :func:`measured_ports`.
    port : {1, 2}, optional
        For a transmitter or receiver given as a two-port: the port at its test point.
    t_fx_s, fixture_delay_s : float or sequence of float, optional
        As :func:`erl_t_fx_s`.
    waiver_margin_db : float, optional
        The COM of the channel or cable assembly, for the clause's waiver.
    rules : ResponseRules, default ERL_RESPONSE_RULES
        How the filtered reflection leaves its grid for the time domain (:func:`~linkelf.core.analysis.tdr.reflection_erl`): by
        default the data as given, extended by the usual rules, the tail kept to 1e-5 of its peak. A config sheet's own (zero
        padding beyond its frequency limit, for one; :func:`~linkelf.system.reference.sheet_rules`) gives the statistical
        engine's ERL on that sheet; 93A.5 has no such step.
    choices : mapping, optional
        Where the clause's DER_0 is a choice of its COM table (802.3ck-2022 Annex 120F's ``der_case``, by P802.3dj D3.3's change to
        Table 120F-8): as :func:`~linkelf.profiles.electrical_limits.erl_spec`.

    Returns
    -------
    ErlCheck

    Raises
    ------
    ValueError, ProfileConflict
        As :func:`measured_ports` and :func:`erl_t_fx_s`; a device the profile has no ERL table for; a one-port where the clause
        judges both ends; a two-port for one test point without ``port``, or a ``port`` for two ends.

    Examples
    --------
    A matched cable assembly has no reflection: the largest ERL the method gives, infinite, at both ends:

    >>> f = np.arange(0, 4001) * 10e6
    >>> z = np.zeros(f.size, dtype=complex)
    >>> c = run_erl_check(S2p(z, z + 1, z + 1, z), "802.3ck-2022-162-CR", "cable_assembly", f_hz=f, fixture_delay_s=0.3e-9)
    >>> [(e.test_point, e.erl_db, round(e.t_fx_s * 1e9, 6)) for e in c.ends], c.passed
    ([('TP1', inf, 0.4), ('TP4', inf, 0.4)], True)
    """
    spec = _resolve_spec(profile, device, choices)
    ports = measured_ports(reflection, spec.settings.z_t_ohm, f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, s2p_as=s2p_as,
                           port_order=port_order, f_max_hz=f_max_hz)
    n = len(spec.test_points)
    if n == 2:
        if ports.two_port is None:
            raise ValueError(f"{spec.profile}: the {spec.device}'s ERL is judged at {spec.test_points[0]} and at {spec.test_points[1]} "
                             "(both ends): give its two-port")
        if port is not None:
            raise ValueError(f"{spec.profile}: the {spec.device} is judged at both ends; port is for one test point")
        sides = (1, 2)
    elif ports.two_port is not None:
        if port not in (1, 2):
            raise ValueError(f"{spec.profile}: the {spec.device} is judged at {spec.test_points[0]}: say which port of the two-port is "
                             "there (port=1 or 2)")
        sides = (int(port),)
    else:
        if port is not None:
            raise ValueError("a one-port reflection has no port to choose")
        sides = (None,)
    tfx = erl_t_fx_s(spec, t_fx_s=t_fx_s, fixture_delay_s=fixture_delay_s)
    ends = []
    for tp, side, t in zip(spec.test_points, sides, tfx):
        r = reflection_erl(ports.reflection(side), ports.f_hz, spec.settings._replace(t_fx_s=t), rules=rules)
        margin = float(r.erl_db - spec.limit_db)
        ends.append(ErlEnd(tp, side, t, r, float(r.erl_db), spec.limit_db, margin, bool(margin >= 0)))
    exempt = None
    if spec.com_exemption_db is not None and waiver_margin_db is not None:
        exempt = bool(float(waiver_margin_db) > spec.com_exemption_db)
    return ErlCheck(spec, tuple(ends), ports, None if waiver_margin_db is None else float(waiver_margin_db), exempt)


# ------------------------------------------------------------------ insertion loss

@dataclass(frozen=True)
class LossRow:
    """One insertion-loss limit applied: ``limit`` (the :class:`~linkelf.profiles.electrical_limits.LossLimit`); ``value_db``,
    the loss (measured, or fitted) where the limit is tightest; ``limit_db`` there; ``f_hz`` there; ``margin_db`` (positive inside);
    ``passed``; ``fit`` (the :class:`~linkelf.core.analysis.loss_fits.FittedLoss` of a fitted limit, else None)."""

    limit: LossLimit
    value_db: float
    limit_db: float
    f_hz: float
    margin_db: float
    passed: bool
    fit: FittedLoss | None = None

    @property
    def normative(self) -> bool:
        return self.limit.normative


@dataclass(frozen=True)
class InsertionLossCheck:
    """What :func:`run_insertion_loss_check` finds: ``profile``; ``path`` (the clause's test points); ``rows``; ``f_hz`` and
    ``il_db``, the loss judged; ``cable_class``; ``ports``."""

    profile: str
    path: str
    rows: tuple
    f_hz: np.ndarray
    il_db: np.ndarray
    cable_class: str | None
    ports: MeasuredPorts

    @property
    def passed(self) -> bool | None:
        """Every requirement met (None: the clause sets none, only recommendations)."""
        flags = [r.passed for r in self.rows if r.normative]
        return None if not flags else all(flags)

    @property
    def recommendations_met(self) -> bool | None:
        """Every recommendation met (None: the clause recommends nothing)."""
        flags = [r.passed for r in self.rows if not r.normative]
        return None if not flags else all(flags)


def _margin(bound, value, limit):
    return (limit - value) if bound == "max" else (value - limit)


def _covers(f, lo_hz, hi_hz, what):
    step = float(np.min(np.diff(f))) if f.size > 1 else 0.0
    tol = 1e-3 * step
    if f.size < 2 or f[0] > lo_hz + tol or f[-1] < hi_hz - tol:
        raise ValueError(f"{what} needs the loss from {lo_hz / 1e9:g} GHz to {hi_hz / 1e9:g} GHz; the measurement covers "
                         f"{f[0] / 1e9:g} GHz to {f[-1] / 1e9:g} GHz")


def run_insertion_loss_check(channel, profile, *, f_hz=None, z0_ohm=None, renormalize=False, s2p_as=None, port_order=None,
                             f_max_hz=None, cable_class=None, device: str | None = None) -> InsertionLossCheck:
    """A channel's or cable assembly's insertion loss against its clause's limits, requirements and recommendations apart.

    The loss is -20 log10 |s21| of the differential two-port in the clause's reference. Per limit
    (:func:`~linkelf.profiles.electrical_limits.insertion_loss_limits`): at one frequency, the loss read there linearly in dB
    between the measured points; a curve, the loss at every measured frequency in the curve's range against it, the tightest
    reported; a fitted loss, Annex 93A.3 over the clause's band (:func:`~linkelf.core.analysis.loss_fits.fitted_insertion_loss`)
    at the frequency. Which are requirements (normative) and which recommendations is the module's list; a recommendation is
    reported in :attr:`InsertionLossCheck.recommendations_met` and never fails the check.

    Parameters
    ----------
    channel : S2p, Network, str or Path
        The channel or cable assembly as its clause's path names it (port 1 at TP0 or TP1; for Clause 178, from TP0d to TP5d,
        with the device packages: the caller cascades them).
    profile : Profile or str
        An electrical limits profile.
    f_hz, z0_ohm, renormalize, s2p_as, port_order, f_max_hz
        As :func:`measured_ports`.
    cable_class : str, optional
        The cable assembly class where a limit depends on it (Clause 179: ``"CA-A"`` to ``"CA-D"``).
    device : str, optional
        The path whose limits are checked, where the profile recommends a loss for further paths
        (:func:`~linkelf.profiles.electrical_limits.insertion_loss_devices`; Clause 162's Annex 162A, ``"host"`` from TP0 to
        TP2 or TP3 to TP5 with the test fixture, ``"channel"`` from TP0 to TP5); default the profile's own channel or cable assembly.

    Returns
    -------
    InsertionLossCheck

    Raises
    ------
    ValueError, ProfileConflict
        As :func:`measured_ports`; a one-port; a measurement that does not reach a frequency the clause names (nothing is
        extrapolated); a class-dependent limit with no class, or one the clause does not have.

    Examples
    --------
    A flat 15 dB loss, 10 MHz to 40 GHz: Equation (162-19)'s minimum is 11.02 dB at 26.56 GHz and 15.7 dB at 40 GHz, so the cable
    meets the 19.75 dB maximum and the 11 dB minimum at 26.56 GHz but not the curve at its top:

    >>> f = np.arange(1, 4001) * 10e6
    >>> s21 = np.full(f.size, 10 ** (-15 / 20) + 0j)
    >>> c = run_insertion_loss_check(S2p(0 * s21, s21, s21, 0 * s21), "802.3ck-2022-162-CR", f_hz=f)
    >>> [(r.limit.name, r.passed) for r in c.rows], c.passed
    ([('il_26p56_max', True), ('il_26p56_min', True), ('il_min_curve', False)], False)
    """
    p = electrical_limits_profile(profile) if isinstance(profile, str) else profile
    limits = insertion_loss_limits(p, device=device)
    z_t = float(p.value("reference_impedance_ohm")) / 2
    ports = measured_ports(channel, z_t, f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, s2p_as=s2p_as, port_order=port_order,
                           f_max_hz=f_max_hz)
    if ports.two_port is None:
        raise ValueError(f"{p.name}: the insertion loss is a two-port's: give the {limits[0].device.replace('_', ' ')}'s S-parameters")
    f = ports.f_hz
    s21 = ports.transmission()
    with np.errstate(divide="ignore"):
        il = -20 * np.log10(np.abs(s21))
    rows = []
    for lim in limits:
        if lim.kind == "at_frequency":
            _covers(f, lim.f_hz, lim.f_hz, f"{lim.name} ({lim.source})")
            value = float(loss_db_at(f, s21, lim.f_hz))
            limit_db = lim.limit_for(cable_class)
            m = _margin(lim.bound, value, limit_db)
            rows.append(LossRow(lim, value, limit_db, float(lim.f_hz), float(m), bool(m >= 0)))
        elif lim.kind == "curve":
            lo, hi = lim.segments[0].f_lo_ghz * 1e9, lim.segments[-1].f_hi_ghz * 1e9
            _covers(f, lo, hi, f"{lim.name} ({lim.source})")
            curve = loss_limit_db(f / 1e9, lim.segments)
            inside = np.isfinite(curve)
            m_all = _margin(lim.bound, il[inside], curve[inside])
            k = int(np.argmin(m_all))
            rows.append(LossRow(lim, float(il[inside][k]), float(curve[inside][k]), float(f[inside][k]), float(m_all[k]),
                                bool(m_all[k] >= 0)))
        else:
            f_min, f_max, step = lim.fit
            fit = fitted_insertion_loss(f, il, f_min, f_max, step)
            value = float(fit.at(lim.f_hz))
            limit_db = lim.limit_for(cable_class)
            m = _margin(lim.bound, value, limit_db)
            rows.append(LossRow(lim, value, limit_db, float(lim.f_hz), float(m), bool(m >= 0), fit))
    return InsertionLossCheck(p.name, limits[0].path, tuple(rows), f, il, cable_class, ports)


# ------------------------------------------------------------------ signaling rate

@dataclass(frozen=True)
class RateCheck:
    """A signaling rate against a clause's range: ``range`` (the :class:`~linkelf.profiles.electrical_limits.RateRange`);
    ``baud_hz`` and ``offset_ppm`` as given; ``rate_hz`` = baud (1 + offset 1e-6); ``deviation_ppm`` from the nominal rate;
    ``margin_ppm`` (the tolerance less |deviation|, positive inside); ``passed``."""

    range: RateRange
    baud_hz: float
    offset_ppm: float
    rate_hz: float
    deviation_ppm: float
    margin_ppm: float
    passed: bool


def check_signaling_rate(profile, side: str, baud_hz, *, offset_ppm=0.0, interface: str | None = None) -> RateCheck:
    """A run's signaling rate against the clause's range for the transmitter or the receiver.

    The rate is ``baud_hz`` offset by ``offset_ppm`` (positive: faster), and it passes when it lies within the nominal rate +- the
    tolerance, both edges included (a deviation within :data:`RATE_GUARD_PPM` of an edge is on it). For the receiver the range is
    the one over which it must meet its requirements: a rate inside it is a condition the clause asks the receiver to work at.

    Parameters
    ----------
    profile : Profile or str
        An electrical limits profile.
    side : {"transmitter", "receiver"}
    baud_hz : float
        The run's baud (a time-domain link's 1 / UI).
    offset_ppm : float, default 0
        A frequency offset of the rate from ``baud_hz``, in ppm.
    interface : str, optional
        The interface whose range is checked, where the clause gives one per interface (802.3ck-2022 Annex 120F's receiver, as
        P802.3dj D3.3 changes Table 120F-4: +-50 ppm for 800GAUI-8 and 1.6TAUI-16 C2C); refused elsewhere when the profile has no
        such interface.

    Returns
    -------
    RateCheck

    Raises
    ------
    ValueError, ProfileConflict
        A side the profile does not have; a baud that is not positive and finite; an offset that is not finite; a range that depends on
        the interface with none given.

    Examples
    --------
    >>> c = check_signaling_rate("802.3ck-2022-162-CR", "transmitter", 53.125e9, offset_ppm=50)
    >>> c.passed, c.deviation_ppm, c.margin_ppm
    (True, 50.0, 0.0)
    >>> check_signaling_rate("802.3ck-2022-162-CR", "transmitter", 53.125e9, offset_ppm=51).passed
    False
    >>> check_signaling_rate("802.3ck-2022-162-CR", "receiver", 53.125e9, offset_ppm=-100).passed      # the receiver's +-100 ppm
    True
    >>> [check_signaling_rate("802.3ck-2022-120F-C2C", "receiver", 53.125e9, offset_ppm=-80, interface=i).passed
    ...  for i in ("100GAUI-1 C2C", "800GAUI-8 C2C")]
    [True, False]
    """
    r = signaling_rate_range(profile, side, interface)
    baud, off = float(baud_hz), float(offset_ppm)
    if not (math.isfinite(baud) and baud > 0) or not math.isfinite(off):
        raise ValueError(f"a baud is positive and finite and an offset finite; not {baud_hz!r}, {offset_ppm!r}")
    ratio = baud / r.nominal_hz
    deviation = (baud - r.nominal_hz) / r.nominal_hz * 1e6 + off * ratio
    margin = r.tolerance_ppm - abs(deviation)
    return RateCheck(r, baud, off, baud * (1 + off * 1e-6), float(deviation), float(margin), bool(margin >= -RATE_GUARD_PPM))


# ------------------------------------------------------------------ the transmitter test fixture

#: T_t f_t of IEEE 802.3 Annex 93A.4: the transmit filter's 3 dB frequency f_t is this over the 20 % to 80 % time T_t
T_T_F_T = 0.2365

#: a fixture's loss or deviation this close to a limit, in dB, is on it: the floating-point rounding of a loss turned to dB and back,
#: far below anything measured (the limits' ends belong to them)
LIMIT_GUARD_DB = 1e-9


@dataclass(frozen=True)
class DeviationRow:
    """A fixture's insertion loss deviation against its bound (:func:`fixture_deviation`).

    Attributes
    ----------
    limit : DeviationLimit
    fit : FittedLoss
        Annex 93A.3's fit over the band.
    ild_db : numpy.ndarray
        ILD(f) = IL(f) - IL_fitted(f) on the fit's frequencies, Equation (93A-55).
    max_abs_db, f_hz : float
        The largest magnitude, and where.
    fom_ild_db : float
        FOM_ILD, Equation (93A-56) with the weights of Equation (93A-57).
    reading : str or None
        The reading judged by (one of :data:`~linkelf.profiles.electrical_limits.DEVIATION_READINGS`), or None: both.
    passed_by : mapping of str to bool
        Per reading, whether the bound holds.
    passed : bool
        The bound holds by the reading judged, or, judged by both, by the stricter one (the magnitude at every frequency).
    proven : bool
        False where both readings are judged and they disagree: not proven until the reading is chosen.
    """

    limit: DeviationLimit
    fit: FittedLoss
    ild_db: np.ndarray
    max_abs_db: float
    f_hz: float
    fom_ild_db: float
    reading: str | None
    passed_by: dict
    passed: bool
    proven: bool

    def margin_db(self, reading: str) -> float:
        """The bound less the reading's value (positive inside)."""
        return float(self.limit.max_db - (self.max_abs_db if reading == "per_frequency" else self.fom_ild_db))


def fixture_deviation(f_hz, il_db, limit: DeviationLimit, *, reading: str | None = None) -> DeviationRow:
    """A measured insertion loss's deviation from its fit (Annex 93A.4) against a bound, by one reading or by both.

    Parameters
    ----------
    f_hz, il_db : array_like
        The loss (dB, positive) on uniform frequencies that cover the bound's band.
    limit : DeviationLimit
    reading : {"per_frequency", "fom_ild"}, optional
        Judge by this reading; default the limit's, and with none, by both (what they agree on, :class:`DeviationRow`).

    Examples
    --------
    A loss of exactly the fit's form has no deviation; a ripple of 0.3 dB on it is above the bound at some frequencies (its largest
    deviation from the fit 0.32 dB), while its FOM_ILD, the ripple's weighted RMS, is about 0.17 dB: the readings disagree, so the
    bound is not proven:

    >>> from linkelf.core.analysis.loss_fits import loss_basis
    >>> from linkelf.profiles.electrical_limits import fixture_spec
    >>> lim = fixture_spec("802.3ck-2022-163-KR").deviation
    >>> f = np.arange(0, 4001) * 10e6
    >>> il = loss_basis(f / 1e9) @ [0.0, 0.3, 0.05, 0.0]
    >>> d = fixture_deviation(f, il, lim)
    >>> round(d.max_abs_db, 9), d.passed, d.proven
    (0.0, True, True)
    >>> r = fixture_deviation(f, il + 0.3 * np.sin(2 * np.pi * f / 0.5e9), lim)
    >>> round(r.max_abs_db, 2), round(r.fom_ild_db, 2), r.passed_by, r.proven
    (0.32, 0.17, {'per_frequency': False, 'fom_ild': True}, False)
    """
    if reading is not None and reading not in DEVIATION_READINGS:
        raise ValueError(f"a deviation's reading is one of {DEVIATION_READINGS}, not {reading!r}")
    fit = fitted_insertion_loss(f_hz, il_db, limit.f_min_hz, limit.f_max_hz, limit.max_step_hz)
    ild = fit.il_db - fit.fitted_db
    k = int(np.argmax(np.abs(ild)))
    weight = icn_power_weight(fit.f_hz, limit.f_b_hz, T_T_F_T / limit.t_t_s, limit.f_r_hz)
    fom = float(mean_weighted_rms(ild, weight))
    values = {"per_frequency": float(abs(ild[k])), "fom_ild": fom}
    passed_by = {r: bool(v <= limit.max_db + LIMIT_GUARD_DB) for r, v in values.items()}
    chosen = limit.reading if reading is None else reading
    if chosen is not None:
        passed, proven = passed_by[chosen], True
    else:
        passed, proven = passed_by["per_frequency"], passed_by["per_frequency"] == passed_by["fom_ild"]
    return DeviationRow(limit, fit, ild, values["per_frequency"], float(fit.f_hz[k]), fom, chosen, passed_by, bool(passed), bool(proven))


@dataclass(frozen=True)
class ReferenceDifference:
    """A test fixture's insertion loss against its reference insertion loss (:func:`fixture_reference_difference`): reported, never
    judged. 802.3ck-2022 162B.2.1 and 162B.3.1 (P802.3dj D3.3 179B.2.1 and 179B.3.1) give each fixture a reference with no limit, an
    actual fixture's difference from it to be accounted for in the measurements; 162B.4.1 (179B.4.1) gives the mated fixtures a
    reference between their limits. The class has no verdict, by design.

    Attributes
    ----------
    reference : ReferenceLoss
    f_hz : numpy.ndarray
        The measured frequencies within the reference's range.
    il_db, reference_db, difference_db : numpy.ndarray
        On them: the measured loss, the reference, and the measured less the reference (positive: more loss than the reference).
    at_hz : float
        The reference's frequency (26.56 GHz for Annex 162B, 53.125 GHz for Annex 179B).
    measured_at_db, reference_at_db : float
        There: the measured loss (read between the measured points linearly in dB, as a loss at one frequency is) and the reference.
    what : str
        The input, in words.
    derived : str
        Empty for a fixture measured alone; else how its loss was derived (179B.3.1: the cable assembly test fixture's as the mated
        pair's loss less the TP2 or TP3 test fixture's, each read in dB on the same frequencies).
    """

    reference: ReferenceLoss
    f_hz: np.ndarray
    il_db: np.ndarray
    reference_db: np.ndarray
    difference_db: np.ndarray
    at_hz: float
    measured_at_db: float
    reference_at_db: float
    what: str = ""
    derived: str = ""

    @property
    def board(self) -> str:
        return self.reference.board

    @property
    def difference_at_db(self) -> float:
        """The measured loss less the reference at :attr:`at_hz`."""
        return float(self.measured_at_db - self.reference_at_db)

    @property
    def largest(self) -> tuple[float, float]:
        """``(difference_db, f_hz)`` where the difference's magnitude is largest."""
        k = int(np.argmax(np.abs(self.difference_db)))
        return float(self.difference_db[k]), float(self.f_hz[k])


def _reference_difference(ports: MeasuredPorts, ref: ReferenceLoss) -> ReferenceDifference:
    if ports.two_port is None:
        raise ValueError(f"the {ref.board} test fixture's reference is an insertion loss: give its two-port, not a reflection")
    f = ports.f_hz
    s21 = ports.transmission()
    with np.errstate(divide="ignore"):
        il = -20 * np.log10(np.abs(s21))
    _covers(f, ref.at_hz, ref.at_hz, f"the {ref.what} at {ref.at_hz / 1e9:g} GHz ({ref.sources.get('curve', '')})")
    curve = ref.loss_db(f)
    inside = np.isfinite(curve)
    return ReferenceDifference(ref, f[inside], il[inside], curve[inside], il[inside] - curve[inside], float(ref.at_hz),
                               float(loss_db_at(f, s21, ref.at_hz)), float(ref.loss_db(ref.at_hz)), ports.what)


def _derived_difference(mated: MeasuredPorts, tp2_tp3: MeasuredPorts, ref: ReferenceLoss) -> ReferenceDifference:
    """The cable assembly test fixture's loss as P802.3dj D3.3 179B.3.1 derives it, the mated pair's less the TP2 or TP3 test
    fixture's, against its reference: each loss read in dB on the mated pair's frequencies (the TP2 or TP3 fixture's measurement
    must hold the same ones) and at the reference's frequency as a loss at one frequency is."""
    f = mated.f_hz
    if tp2_tp3.f_hz.shape != f.shape or not np.allclose(tp2_tp3.f_hz, f, rtol=0, atol=1.0):
        raise ValueError("179B.3.1 derives the cable assembly test fixture's loss as the mated pair's less the TP2 or TP3 fixture's: "
                         "measure the TP2 or TP3 fixture on the mated pair's frequencies")
    _covers(f, ref.at_hz, ref.at_hz, f"the {ref.what} at {ref.at_hz / 1e9:g} GHz ({ref.sources.get('curve', '')})")
    a, b = mated.transmission(), tp2_tp3.transmission()
    with np.errstate(divide="ignore", invalid="ignore"):
        il = -20 * np.log10(np.abs(a)) + 20 * np.log10(np.abs(b))
    curve = ref.loss_db(f)
    inside = np.isfinite(curve)
    at = float(loss_db_at(f, a, ref.at_hz) - loss_db_at(f, b, ref.at_hz))
    return ReferenceDifference(ref, f[inside], il[inside], curve[inside], il[inside] - curve[inside], float(ref.at_hz), at,
                               float(ref.loss_db(ref.at_hz)), f"{mated.what} less {tp2_tp3.what}",
                               ref.sources.get("derived", "the mated pair's loss less the TP2 or TP3 test fixture's"))


def fixture_reference_difference(board_fixture, profile, board: str, *, f_hz=None, z0_ohm=None, renormalize=False, s2p_as=None,
                                 port_order=None, f_max_hz=None) -> ReferenceDifference:
    """A test fixture's insertion loss against its clause's reference insertion loss, by frequency and at the reference's frequency:
    reported, never judged (:class:`ReferenceDifference`).

    802.3ck-2022 Annex 162B: the TP2 or TP3 test fixture (``board="tp2_tp3"``, 162B.2.1, Equation (162B-1)), the cable assembly test
    fixture (``"cable_assembly"``, 162B.3.1, Equation (162B-2)) or the two mated (``"mated"``, 162B.4.1, Equation (162B-5); 6.6 dB at
    26.56 GHz by 162B.1). The first two are references with no limit: the effects of an actual fixture's difference from them are to
    be accounted for in the measurements made through it, so the difference is a number for that accounting, not a verdict. P802.3dj
    D3.3 Annex 179B (Clause 179, and Annex 176D's HCB and MCB): Equations (179B-1), (179B-2) and (179B-5), at 53.125 GHz, with no
    limit either (179B.2.1, 179B.3.1).

    Parameters
    ----------
    board_fixture : S2p, Network, str or Path
        The fixture's two-port, as :func:`measured_ports` takes it.
    profile : Profile or str
        An electrical limits profile whose test fixtures have references (``"802.3ck-2022-162-CR"``, ``"P802.3dj-D3.3-179-CR"``, the
        176D host's and module's).
    board : {"tp2_tp3", "cable_assembly", "mated"}
    f_hz, z0_ohm, renormalize, s2p_as, port_order, f_max_hz
        As :func:`measured_ports`.

    Returns
    -------
    ReferenceDifference

    Raises
    ------
    ProfileConflict
        A profile with no test fixture limits, or no reference for ``board``.
    ValueError
        As :func:`measured_ports`; a one-port; a measurement that does not reach the reference's frequency.

    Examples
    --------
    A fixture whose loss is the reference of Equation (162B-1) exactly differs from it by nothing; 1 dB more everywhere, by 1 dB:

    >>> from linkelf.profiles.electrical_limits import fixture_reference
    >>> f = np.arange(1, 5001) * 10e6
    >>> il = fixture_reference("802.3ck-2022-162-CR", "tp2_tp3").loss_db(f)
    >>> s21 = 10 ** (-il / 20) + 0j
    >>> d = fixture_reference_difference(S2p(0 * s21, s21, s21, 0 * s21), "802.3ck-2022-162-CR", "tp2_tp3", f_hz=f)
    >>> round(d.reference_at_db, 4), round(d.difference_at_db, 9), hasattr(d, "passed")
    (2.5088, 0.0, False)
    >>> s21 = 10 ** (-(il + 1) / 20) + 0j
    >>> round(fixture_reference_difference(S2p(0 * s21, s21, s21, 0 * s21), "802.3ck-2022-162-CR", "tp2_tp3", f_hz=f).difference_at_db, 9)
    1.0
    """
    spec = fixture_spec(profile)
    ref = spec.reference(board)
    ports = measured_ports(board_fixture, spec.z_t_ohm, f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, s2p_as=s2p_as,
                           port_order=port_order, f_max_hz=f_max_hz)
    return _reference_difference(ports, ref)


@dataclass(frozen=True)
class FixtureCheck:
    """What :func:`run_fixture_check` finds.

    Attributes
    ----------
    spec : FixtureSpec
    loss : tuple of LossRow
        The insertion loss at its frequency, or against its curve over the curve's band (the tightest point), each limit.
    deviation : DeviationRow
    erl : ErlCheck
        At TP0v, or at both test connectors of mated fixtures.
    ports : MeasuredPorts
        The fixture as judged.
    port : int or None
        Its port at TP0v; None for mated fixtures, judged at both ends.
    reading_given : bool
        Whether the deviation's reading was chosen by the caller (``reading=``), not the profile.
    references : tuple of ReferenceDifference
        Each fixture's difference from its reference insertion loss (Annexes 162B and 179B: the mated fixtures', each board given, and
        for 179B the cable assembly fixture's as 179B.3.1 derives it), reported and never judged: the verdict does not read them.
    further_erl : tuple of ErlCheck
        The ERL computed again by :attr:`FixtureSpec.further_erl` (179B.4.2.1: T_fx 0, at least 9 dB), each judged as :attr:`erl` is.
    """

    spec: FixtureSpec
    loss: tuple
    deviation: DeviationRow
    erl: ErlCheck
    ports: MeasuredPorts
    port: int | None
    reading_given: bool = False
    references: tuple = ()
    further_erl: tuple = ()

    @property
    def profile(self) -> str:
        return self.spec.profile

    @property
    def verdict(self) -> str:
        """``"fail"`` when a limit fails, proven; ``"not proven"`` when only the deviation's open reading decides; else ``"pass"``."""
        if (not all(r.passed for r in self.loss) or not self.erl.passed or not all(x.passed for x in self.further_erl)
                or (not self.deviation.passed and self.deviation.proven)):
            return "fail"
        return "pass" if self.deviation.proven else "not proven"

    @property
    def passed(self) -> bool | None:
        """True for a pass, False for a fail, None when not proven."""
        v = self.verdict
        return True if v == "pass" else (False if v == "fail" else None)


def run_fixture_check(fixture, profile, *, f_hz=None, z0_ohm=None, renormalize=False, s2p_as=None, port_order=None, f_max_hz=None,
                      port: int | None = None, reading: str | None = None, rules=ERL_RESPONSE_RULES, boards=None) -> FixtureCheck:
    """A transmitter test fixture's insertion loss, insertion loss deviation and ERL at TP0v by its clause (802.3ck-2022 163.9.2.1;
    P802.3dj D3.3 178.9.2.2), or the mated test fixtures of Annex 162B (162B.4; Clause 162) or of Annex 179B (179B.4; the draft's
    Clause 179, and Annex 176D's compliance boards by 176D.6.2), with the verdict (the module's notes).

    Parameters
    ----------
    fixture : S2p, Network, str or Path
        The fixture's two-port, port 1 at TP0 and port 2 at TP0v (as :func:`measured_ports` takes it; a computed network block,
        such as the trace model of Annex 163B, with ``f_hz``). For mated test fixtures their two-port, port 1 at the TP2 or TP3 test
        fixture's (the HCB's) test connector and port 2 at the cable assembly test fixture's (the MCB's).
    profile : Profile or str
        An electrical limits profile with test fixture limits (:func:`~linkelf.profiles.electrical_limits.fixture_spec`).
    f_hz, z0_ohm, renormalize, s2p_as, port_order, f_max_hz
        As :func:`measured_ports`.
    port : {1, 2}, optional
        The fixture's port at TP0v (default 2). Not for mated fixtures, whose ERL is judged at both test connectors.
    reading : {"per_frequency", "fom_ild"}, optional
        How the deviation's bound is read; default the profile's (open: both, :func:`fixture_deviation`). A reading given is the
        caller's, recorded in :attr:`FixtureCheck.reading_given`; where the clause fixes the reading (162B.4.1 and 179B.4.1: FOM_ILD),
        no other is taken.
    rules : ResponseRules, default ERL_RESPONSE_RULES
        As :func:`run_erl_check`'s.
    boards : mapping, optional
        For a clause whose fixtures have references (Annexes 162B and 179B): each fixture measured alone, by board (``"tp2_tp3"``,
        ``"cable_assembly"``), its two-port read with the same keywords as ``fixture``; its difference from its reference is reported
        in :attr:`FixtureCheck.references` (:func:`fixture_reference_difference`), never judged. The mated fixtures' own difference
        from Equation (162B-5) or (179B-5) is always reported. For Annex 179B, the TP2 or TP3 fixture given without the cable assembly
        fixture also reports the cable assembly fixture's loss as 179B.3.1 derives it, the mated pair's less the TP2 or TP3 fixture's
        (measured on the mated pair's frequencies).

    Returns
    -------
    FixtureCheck

    Raises
    ------
    ProfileConflict
        A profile with no test fixture limits; a board with no reference.
    ValueError
        As :func:`measured_ports` (another reference impedance without ``renormalize``); a one-port; frequencies that are not
        uniform, or that do not reach the frequencies and band the clause names (nothing is extrapolated); a port other than 1 or 2,
        or a port for mated fixtures; a reading other than the one the clause fixes; ``"mated"`` among ``boards``.

    Examples
    --------
    The example fixture of Annex 163B, the trace model of 71 mm: 2.8 dB of loss at 26.56 GHz, a smooth loss, and matched to the
    reference (no reflection: the largest ERL the method gives):

    >>> from linkelf.system.tx_characterization import example_fixture
    >>> c = run_fixture_check(example_fixture(), "802.3ck-2022-163-KR", f_hz=np.arange(0, 8001) * 10e6)
    >>> [round(r.value_db, 2) for r in c.loss], round(c.deviation.max_abs_db, 3), c.erl.ends[0].test_point, c.erl.erl_db, c.verdict
    ([2.79, 2.79], 0.0, 'TP0v', inf, 'pass')

    Clause 162's mated test fixtures, matched, with the loss of the reference of Equation (162B-5): within Equations (162B-3) and
    (162B-4), a FOM_ILD of almost nothing, the ERL infinite at both test connectors, and no difference from the reference at
    26.56 GHz (reported, not judged):

    >>> from linkelf.profiles.electrical_limits import fixture_reference
    >>> f = np.arange(0, 8001) * 10e6
    >>> s21 = 10 ** (-np.nan_to_num(fixture_reference("802.3ck-2022-162-CR", "mated").loss_db(f)) / 20) + 0j
    >>> m = run_fixture_check(S2p(0 * s21, s21, s21, 0 * s21), "802.3ck-2022-162-CR", f_hz=f)
    >>> [(r.limit.bound, r.passed) for r in m.loss], m.deviation.reading, [e.erl_db for e in m.erl.ends], m.verdict
    ([('max', True), ('min', True)], 'fom_ild', [inf, inf], 'pass')
    >>> [(d.board, round(d.reference_at_db, 3), round(d.difference_at_db, 9)) for d in m.references]
    [('mated', 6.604, 0.0)]

    Annex 179B's mated test fixtures (the draft's Clause 179), matched in 92.5 ohm, with the loss of Equation (179B-5): the ERL judged
    twice at each test connector, with T_fx 0.15 ns against 10.3 dB and with T_fx 0 against 9 dB:

    >>> b = fixture_reference("P802.3dj-D3.3-179-CR", "mated")
    >>> s21 = 10 ** (-np.nan_to_num(b.loss_db(f)) / 20) + 0j
    >>> c = run_fixture_check(S2p(0 * s21, s21, s21, 0 * s21), "P802.3dj-D3.3-179-CR", f_hz=f, z0_ohm=46.25)
    >>> [(e.limit_db, round(e.t_fx_s * 1e9, 9)) for x in (c.erl, *c.further_erl) for e in x.ends], c.verdict
    ([(10.3, 0.15), (10.3, 0.15), (9.0, 0.0), (9.0, 0.0)], 'pass')
    """
    spec = fixture_spec(profile)
    if spec.mated:
        if port is not None:
            raise ValueError(f"{spec.profile}: the mated test fixtures' ERL is judged at both test connectors ({', '.join(spec.erl.test_points)}); "
                             "port is for a fixture judged at one")
    else:
        port = 2 if port is None else port
        if port not in (1, 2):
            raise ValueError(f"the fixture's TP0v is port 1 or 2 of its two-port, not {port!r}")
    if reading is not None and spec.deviation.reading is not None and reading != spec.deviation.reading:
        raise ValueError(f"{spec.profile}: the clause fixes the deviation's reading as {spec.deviation.reading!r} "
                         f"({spec.deviation.sources.get('reading', '')}): give no other")
    boards = dict(boards or {})
    if "mated" in boards:
        raise ValueError("the mated test fixtures are the fixture checked: boards are the fixtures measured alone ('tp2_tp3', "
                         "'cable_assembly')")
    board_refs = [spec.reference(b) for b in boards]            # refuses a board with no reference before anything is measured
    ports = measured_ports(fixture, spec.z_t_ohm, f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, s2p_as=s2p_as, port_order=port_order,
                           f_max_hz=f_max_hz)
    if ports.two_port is None:
        raise ValueError(f"{spec.profile}: a test fixture is a two-port ({spec.path}): give its S-parameters, not a reflection")
    f = ports.f_hz
    step = np.diff(f)
    if f.size < 3 or not np.all(step > 0) or np.max(np.abs(step - step[0])) > 1e-6 * step[0] + 1.0:
        raise ValueError(f"{spec.profile}: the test fixture's frequencies are not uniform: measure it on a uniform grid (Annex 93A.3 "
                         "fits, and 93A.5 transforms, uniformly spaced frequencies)")
    s21 = ports.transmission()
    with np.errstate(divide="ignore"):
        il = -20 * np.log10(np.abs(s21))
    rows = []
    for lim in spec.loss:
        if lim.kind == "curve":                          # the mated fixtures (162B, 179B): every measured frequency of the band
            lo, hi = lim.segments[0].f_lo_ghz * 1e9, lim.segments[-1].f_hi_ghz * 1e9
            _covers(f, lo, hi, f"{lim.name} ({lim.source})")
            curve = loss_limit_db(f / 1e9, lim.segments)
            inside = np.isfinite(curve)
            m_all = _margin(lim.bound, il[inside], curve[inside])
            k = int(np.argmin(m_all))
            rows.append(LossRow(lim, float(il[inside][k]), float(curve[inside][k]), float(f[inside][k]), float(m_all[k]),
                                bool(m_all[k] >= -LIMIT_GUARD_DB)))
            continue
        _covers(f, lim.f_hz, lim.f_hz, f"{lim.name} ({lim.source})")
        value = float(loss_db_at(f, s21, lim.f_hz))
        limit_db = float(lim.value_db)
        m = _margin(lim.bound, value, limit_db)
        rows.append(LossRow(lim, value, limit_db, float(lim.f_hz), float(m), bool(m >= -LIMIT_GUARD_DB)))
    _covers(f, spec.deviation.f_min_hz, spec.deviation.f_max_hz, f"the insertion loss deviation ({spec.deviation.sources['limit']})")
    dev = fixture_deviation(f, il, spec.deviation, reading=reading)
    erl_kw = dict(f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, port=port, s2p_as=s2p_as, port_order=port_order,
                  f_max_hz=f_max_hz, rules=rules)
    erl = run_erl_check(fixture, spec.erl, **erl_kw)
    further = tuple(run_erl_check(fixture, x, **erl_kw) for x in spec.further_erl)
    refs = []
    if spec.mated and any(r.board == "mated" for r in spec.references):
        refs.append(_reference_difference(ports, spec.reference("mated")))
    alone = {}
    for (b, data), ref in zip(boards.items(), board_refs):
        alone[b] = measured_ports(data, spec.z_t_ohm, f_hz=f_hz, z0_ohm=z0_ohm, renormalize=renormalize, s2p_as=s2p_as,
                                  port_order=port_order, f_max_hz=f_max_hz)
        refs.append(_reference_difference(alone[b], ref))
    derived = [r for r in spec.references if r.derived_from_mated and r.board not in alone]
    if spec.mated and "tp2_tp3" in alone:                      # 179B.3.1: the cable assembly fixture's loss from the mated pair's
        refs += [_derived_difference(ports, alone["tp2_tp3"], r) for r in derived]
    return FixtureCheck(spec, tuple(rows), dev, erl, ports, None if port is None else int(port), reading is not None, tuple(refs),
                        further)

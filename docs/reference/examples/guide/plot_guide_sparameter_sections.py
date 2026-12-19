"""
A design's pieces as S-parameter files
======================================

The user guide's page on S-parameter files (:doc:`/guide/sparameter_sections`). A piece of a link's electrical chain, a package, a
board trace, a connector or a bond wire, is either its parametric model or its S-parameters from data: the same class, given its
values or ``sparams=``. A design profile names a piece's files as ``<piece>_sparams``, and the rest of the
link stays parametric.

The example writes three files as a user's tools would hand them over, here from LinkElf's own models so that it needs no download:
a 150 mm differential trace as a four-port, its ports in the order (in+, out+, in-, out-), its second leg 10 ps late (a skew a glass
weave can give a long trace); a connector as a differential two-port; and a package as a differential two-port. Each is on a vendor's
grid, 10 MHz to 100 GHz in steps of 10 MHz. It builds the package both ways and checks the files, then gives the three to the
100G PAM4 pluggable's receive side (:func:`~linkelf.profiles.pam4_pluggable.pam4_pluggable_profile`), where each piece is turned
round, and compares the link's samples at the decision and its count of errors with the parametric link's. The pluggable's curves
are not linear, so it runs in the time domain (:doc:`/guide/time_domain`). To run in about a minute the example takes each link at
its built receiver (the CTLE at its default setting, the receiver solved for the link as :func:`~linkelf.system.build.build_link`
builds it) and leaves out the transmitter's jitter and the laser's noise.

Left: the differential through path of the trace, the parametric board's and the file's with its skew. Right: the samples at the
decision for each symbol sent, the parametric link's and the files', each over its own outer level (each link's receiver is solved
for it, its gain and levels its own), with each link's thresholds.
"""

import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import BoardNetwork, ConnectorNetwork, PackageNetwork, TouchstoneFile, touchstone_checks
from linkelf.core.analysis.measure import clustered_interval, count_dispersion
from linkelf.core.types import Stimulus
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.io.touchstone import write_touchstone
from linkelf.profiles.pam4_pluggable import pam4_pluggable_profile
from linkelf.system import build_link, configure
from linkelf.viz.theme import PALETTE, REFERENCE_COLOR, style

profile = pam4_pluggable_profile()
v = profile.value
folder = Path(tempfile.mkdtemp())
f = 10e6 * np.arange(1, 10_001)                                              # a vendor's grid: 10 MHz to 100 GHz, 10 MHz steps


def as_matrix(two):
    """A two-port's S-parameters as the (n, 2, 2) array a Touchstone file holds."""
    return np.stack([np.stack([two.s11, two.s12], -1), np.stack([two.s21, two.s22], -1)], -2)


# The trace: each leg the design's board at 50 ohm single ended, the second leg 10 ps late; ports (in+, out+, in-, out-).
leg = BoardNetwork("leg", v("host_board_length_mm"), v("host_board_z_ohm"), list(v("host_board_gamma")),
                   v("host_board_tau_ns_per_mm")).two_port(f)
s = np.zeros((f.size, 4, 4), complex)
for (i, o), late_s in (((0, 1), 0.0), ((2, 3), 10e-12)):
    turn = np.exp(-2j * np.pi * f * late_s)
    s[:, i, i], s[:, o, o] = leg.s11, leg.s22
    s[:, o, i], s[:, i, o] = leg.s21 * turn, leg.s12 * turn
trace = write_touchstone(folder / "trace.s4p", s, f, 50.0)
# The connector and the package, differential two-ports in 100 ohm, each given from its SerDes side.
connector = write_touchstone(folder / "connector.s2p", as_matrix(ConnectorNetwork("c", 0.2e-9, v("host_connector_c_f")).two_port(f)),
                             f, 100.0)
package = write_touchstone(folder / "package.s2p", as_matrix(PackageNetwork(
    "p", v("host_package_length_mm"), v("host_package_z_ohm"), list(v("host_package_gamma")), v("host_package_tau_ns_per_mm"),
    c_pad_f=v("host_package_c_pad_f")).two_port(f)), f, 100.0)

# %%
# One piece both ways: the host's package by its parametric model and from its file. The file holds the model's own values to
# 17 digits in the reference the piece reads a differential two-port in (2 x 50 ohm), so the two are equal on the file's grid. A
# piece from data has no knobs but ``bypass``; its parametric model or its data, never both.
model = PackageNetwork("host_rx_pkg", v("host_package_length_mm"), v("host_package_z_ohm"), list(v("host_package_gamma")),
                       v("host_package_tau_ns_per_mm"), c_pad_f=v("host_package_c_pad_f"))
data = PackageNetwork("host_rx_pkg", sparams=[package])
print("package, model and file equal on the file's grid:", np.array_equal(model.two_port(f).s21, data.two_port(f).s21))
print("knobs:", sorted(model.knobs()), "and from data", sorted(data.knobs()))

# %%
# The four-port's port order is not the one LinkElf reads, (in+, in-, out+, out-), so its entry gives it: the file's port for each
# of those in turn. :func:`~linkelf.blocks.network.touchstone_checks` says what it finds in a piece's files: their span, their lowest
# frequency, their reference, their port order, their passivity and their phase step (given a time base, also their span against
# the run's). This file is passive, in the piece's reference and fine enough for its delay, so it says only that it starts above DC.
board = BoardNetwork("host_rx_board", sparams=TouchstoneFile(trace, port_order=(0, 2, 1, 3)))
for said in touchstone_checks(board):
    print(" -", said)

# %%
# The link with its receive side's host package, board and connector from the files, each turned round on the link as the
# design's receive pieces are (``flip``), the rest of the link parametric, beside the reference design's link, each run in the time
# domain on the same symbols and noise after its AC coupling settles (eight of its time constants). A run's provenance names each
# piece's model, and its warnings what the files' grid leaves to the section's rules.
files = {"host_rx_package_sparams": [package], "host_rx_board_sparams": [{"path": trace, "port_order": (0, 2, 1, 3)}],
         "host_rx_connector_sparams": [connector]}
settle = max(20_000, int(8 / (2 * np.pi * v("ac_corner_hz")) * v("f_b") * 1e9))
runs, links = {}, {}
for label, p in (("parametric", profile), ("files", pam4_pluggable_profile(**files))):
    links[label] = configure(build_link(p, tx_jitter=False, laser_noise=False), p)
    runs[label] = TimeDomainEngine().run(links[label], Stimulus("random"), 200_000 + settle, seed=1, skip_ui=settle, record=("dfe",))
    e = runs[label].values["errors"]
    lo, hi = clustered_interval(e.bit_errors, e.n_bits, count_dispersion(runs[label].values), 0.99)
    print(f"{label}: " + (f"{e.bit_errors} errors in {e.n_bits:,} bits, BER {e.ber:.2g} (99 %: {lo:.2g} to {hi:.2g})" if e.bit_errors
                          else f"0 errors in {e.n_bits:,} bits, BER below {hi:.2g} at 99 %"))
for what, how in runs["files"].provenance.methods:
    if what.startswith(("model of host_rx", "modes of")):
        print(f" - {what}: {how}")

with style():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4.0))
    dd = board.two_port(f)
    ax.plot(f / 1e9, 20 * np.log10(np.abs(leg.s21)), color=PALETTE[0], lw=1.5, label="parametric board")
    ax.plot(f / 1e9, 20 * np.log10(np.abs(dd.s21)), color=PALETTE[1], lw=1.2, ls="--", label="trace.s4p, 10 ps skew")
    ax.axvline(53.125 / 2, color=REFERENCE_COLOR, lw=0.8, ls=":")
    ax.set(xlabel="frequency (GHz)", ylabel="|Sdd21| (dB)", title="the trace's differential through path", ylim=(-40, 1))
    ax.legend(fontsize=7)
    for (label, run), ls in zip(runs.items(), ("-", "--")):
        start, x = run.values["outputs"]["dfe"]
        k = start + np.arange(x.size)
        sent = run.values["symbols"][k - run.values["delay_ui"]]
        keep = k >= run.values["counted_from_ui"]
        dfe = links[label].link.blocks["dfe"]
        lv = np.asarray(dfe.levels_v, dtype=float)
        for j in range(lv.size):
            bx.hist(x[keep & (sent == j)] / lv[-1], bins=80, histtype="step", log=True, color=PALETTE[j], lw=1.2, ls=ls,
                    label=label if j == 0 else None)
        for th in (dfe.thresholds_v if dfe.thresholds_v is not None else (lv[1:] + lv[:-1]) / 2):
            bx.axvline(float(th) / lv[-1], color=REFERENCE_COLOR, lw=0.8, ls=":" if ls == "-" else "-.")
    bx.set(xlabel="slicer input over the run's outer level", ylabel="samples",
           title="each level at the decision, time domain")
    bx.legend(fontsize=7)
    fig.tight_layout()
    plt.show()

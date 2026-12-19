"""
Noise declarations: one source, standard or physical placement
==============================================================

A noise source is a declaration (quantity, level or spectrum, shaping, node, input- or
output-referred), and the time-domain engine realizes it where it is declared. Here the receiver noise
eta_0 is declared twice: as Annex 93A defines it (Eq. (93A-35): eta_0 through the declared filter
H_r H_ctf, at the slicer) and physically (``eta_0 |H_r|^2`` at the CTLE input, shaped by the chain). Both
give the same RMS at the slicer; the physical one is coloured from UI to UI as the CTLE shapes it, the
slicer-referred one is white per UI. A TIA's input noise in pA/sqrt(Hz) is referred to its output in
nV/sqrt(Hz) through Z_T. Uses :mod:`linkelf.core.noise.declarations`, :func:`linkelf.blocks.noise.place_noise`
and :mod:`linkelf.profiles.noise`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.noise import declarations as NS
from linkelf.core.signal.analog.filters import ctle_zpk, rx_lowpass
from linkelf.core.operators.filters import zpk_response
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.noise.streams import psd_estimate
from linkelf.core.types import Stimulus, TimeBase
from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, PamTransmitter, RationalFilter, Sampler
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles import noise as PN
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

fb, m = 53.125e9, 16
tb = TimeBase(ui_s=1 / fb, samples_per_ui=m)
f = np.linspace(0, fb * m / 2, (1 << 14) + 1)
eta0 = 8.2e-9 / 1e9                                                    # V^2/Hz, one-sided
ctle = ctle_zpk(10e9, 26e9, 53e9, -6.0)
h_r = rx_lowpass(f, 0.75 * fb)
h_ctf = zpk_response(f, ctle)


def link():
    tx = PamTransmitter("tx", tb)
    return Link.chain(tx, ConvolutionFIR("channel", np.r_[np.zeros(3), 0.0], tb),
                      RationalFilter("ctle", [ctle], tb), Sampler("sampler", tb, phase_samples=8 + tx.delay_samples),
                      DecisionFeedback("dfe", pam_levels(4), tb))


standard = PN.annex_93a_noise(tx_sigma_v=0.0, eta0_v2_per_hz=eta0, f_hz=f, rx_filter=h_r * h_ctf)[1:]
physical = PN.annex_178a_noise(tx_rms_v=0.0, eta0_psd_v2_per_hz=eta0 * np.abs(h_r) ** 2, f_hz=f)[1:]
prof = Profile("example", "standard", {"n_levels": Parameter("n_levels", 4)})
out = {}
for name, decls in (("93A: at the slicer, declared filter H_r H_ctf", standard),
                    ("physical: CTLE input, shaped by the chain", physical)):
    r = TimeDomainEngine().run(configure(link(), prof, noise=decls), Stimulus("random"), 1 << 17, seed=4,
                               record=("sampler", "noise@slicer") if decls is standard else ("sampler",))
    z = r.values["outputs"]["noise@slicer" if decls is standard else "sampler"][1][2048:]
    out[name] = z
    print(f"{name}: rms at the slicer {np.std(z) * 1e3:.4f} mV")
print(f"93A-35 integral: {NS.slicer_rms(standard[0], f, f[-1]) * 1e3:.4f} mV")

zt = NS.Transfer(lambda fh: 2e3 / (1 + 1j * fh / 30e9), "current", "voltage")
i_in = NS.NoiseDeclaration("tia", "current", NS.FlatDensity((12e-12) ** 2), NS.Node("tia", "input"),
                           referred="input")
v_out = NS.refer(i_in, zt, f, 60e9)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 3.2))
for (name, z), c in zip(out.items(), ("#2a78d6", "#eb6834")):
    fu, pu = psd_estimate(z, fb, 256)
    a1.semilogy(fu / 1e9, pu, color=c, label=name)
a1.set_xlabel("Frequency (GHz), sampled at the UI rate")
a1.set_ylabel("PSD at the slicer (V^2/Hz)")
a1.legend(fontsize=7)
band = f <= 60e9
a2.plot(f[band] / 1e9, np.sqrt(v_out.level.psd[band]) / 1e-9, color="#2a78d6")
a2.set_xlabel("Frequency (GHz)")
a2.set_ylabel("TIA output noise (nV/sqrt(Hz))")
a2.set_title("12 pA/sqrt(Hz) through Z_T = 2 kOhm, 30 GHz pole", fontsize=8)
fig.tight_layout()
plt.show()

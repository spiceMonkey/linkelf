"""
Equalizer and CTLE adaptation: adapters that drive settings
==============================================================

The FFE, the DFE and the CTLE hold their current values and take updates. What moves them is a loop
block off the through path: :class:`linkelf.engines.adapters.EqualizerAdaptation` and
:class:`linkelf.engines.adapters.CtleAdaptation`, joined by routes, with the modes Off, Fixed and Live. A
Live loop runs in the engine's closed-loop mode: updates at absolute symbol indices, each with a declared latency, so
the chunk size stays a performance choice.

Here a PAM4 link starts with cursor-only taps. Plain LMS reaches the error of the taps solved from the known pulse,
and a pulse fit gets there in a few updates. Then a Mueller-Mueller CDR joins, and the pre-cursor tap decides whether
the phase stays: solved taps leave a small pre-cursor at every phase, so the detector has no zero left. An anchor
tap gives it one. Last, a slow loop walks a CTLE to the setting a static sweep prefers.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.operators.distributions import pam_levels
from linkelf.core.signal.dsp.adapt import pulse_at_phase, solve_taps
from linkelf.core.signal.dsp.cdr import loop_gains, mm_lock_point, mm_pd_gain
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.blocks import (DigitalCdr, ConvolutionFIR, Ctle, CtleStage, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler,
                            SymbolFFE)
from linkelf.engines.adapters import CtleAdaptation, EqualizerAdaptation
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.profiles.base import Parameter, Profile
from linkelf.system import configure

F_B, M, NL = 26.5625e9, 16, 4
tb = TimeBase(ui_s=1 / F_B, samples_per_ui=M)
profile = Profile("pam4", "design", {"n_levels": Parameter("n_levels", NL)})
sigma = 0.02
noise = NoiseSource.voltage("rx", f_hz=[0, 1 / tb.dt_s / 2], psd_v2_per_hz=[2 * sigma**2 * tb.dt_s] * 2)
n_ffe, cursor, n_dfe = 5, 1, 2


def channel(tau):
    n = np.arange(int(70 * tau))
    h = (n / tau) ** 2 * np.exp(-n / tau)
    return h / h.sum()


tx = PamTransmitter("tx", tb, n_levels=NL)
ch = ConvolutionFIR("channel", channel(6.0), tb, 256)
pulse = np.convolve(tx.symbol_response(), ch.taps)
peak = int(np.argmax(pulse))
level = float(pulse[peak])
p = pulse_at_phase(pulse, M, peak, 24, 6)
solved = solve_taps(p, 6, n_ffe, cursor, n_dfe, level, NL, noise_var_v2=sigma**2)
print("solved FFE", solved.ffe.round(3).tolist(), "DFE", solved.dfe.round(3).tolist())


def link(rule, ffe0, dfe0, timing=False, **kw):
    lk = Link.chain(tx, ch, NoiseAdder("noise", (noise,), tb, n_fft=256),
                    Sampler("sampler", tb, phase_samples=float(peak), timing_input=timing, max_offset_ui=0.9),
                    SymbolFFE("ffe", ffe0, tb, cursor=cursor, taps_input=True),
                    DecisionFeedback("dfe", level * pam_levels(NL), tb, taps=tuple(dfe0), taps_input=True))
    latency = kw.get("latency_ui", 1)
    lk.adapters["adapt"] = EqualizerAdaptation("adapt", tb, mode="live", rule=rule, **kw)
    lk.add_route("adapt", "ffe", "taps", latency)
    lk.add_route("adapt", "dfe", "taps", latency)
    return lk


def run(lk, n, **kw):
    return TimeDomainEngine().run(configure(lk, profile), Stimulus("random"), n, mode="closed_loop", seed=3, skip_ui=n // 2, **kw)


# %%
# LMS and the pulse fit from a cursor-only start
start, stop = np.eye(n_ffe)[cursor], np.zeros(n_dfe)
lms = run(link("lms", start, stop, mu_ffe=0.5, update_ui=16), 100000).values["loops"]["adapt"]["updates"]
fit = run(link("fit", start, stop, update_ui=2048, latency_ui=64), 30000).values["loops"]["adapt"]["updates"]

fig, ax = plt.subplots(figsize=(6.4, 3.2))
bins = np.unique(np.geomspace(1, lms.shape[0] + 1, 30).astype(int)) - 1
ax.loglog([lms[a: z, 0].mean() for a, z in zip(bins[:-1], bins[1:])], [lms[a: z, 1].mean() for a, z in zip(bins[:-1], bins[1:])],
          color="#2a78d6", label="Plain LMS, one update per 16 UI")
ax.loglog(fit[:, 0], fit[:, 1], "o-", markersize=4, color="#eb6834", label="Pulse fit, one update per 2,048 UI")
ax.set_xlabel("Symbol index (UI)")
ax.set_ylabel("Mean square error at the slicer (V²)")
ax.legend()
fig.tight_layout()
plt.show()

# %%
# A live CDR: floating taps have no Mueller-Mueller lock point, and the default anchor gives one
up = np.zeros(M * n_ffe)
up[::M] = solved.ffe
eq = np.convolve(pulse, up)
lock = mm_lock_point(eq, M, peak + cursor * M, solved.dfe[0] * level)
kp, ki = loop_gains(F_B / 2000, F_B, 16, damping=1.0)
fig, ax = plt.subplots(figsize=(6.4, 3.2))
for name, kw, color in (("Every tap floating", dict(anchor_taps=()), "#2a78d6"), ("The default, the tap before the cursor anchored", {}, "#eb6834")):
    lk = link("fit", solved.ffe, solved.dfe, timing=True, update_ui=1024, latency_ui=256, **kw)
    lk.blocks["cdr"] = DigitalCdr("cdr", tb, kp=kp, ki=ki, update_ui=16, latency_ui=64, n_levels=NL, phase0_ui=(lock - peak - cursor * M) / M,
                                       pd_gain=mm_pd_gain(eq, int(round(lock)), M, NL))
    lk.add_route("cdr", "sampler", "timing", 64)
    rows = run(lk, 200000).values["loops"]["cdr"]["updates"]
    ax.plot(rows[::32, 0], rows[::32, 2], color=color, label=name)
ax.set_xlabel("Symbol index (UI)")
ax.set_ylabel("CDR phase (UI)")
ax.legend()
fig.tight_layout()
plt.show()

# %%
# A CTLE walked by the slicer's error, far slower than the equalizers
table = tuple(-float(g) for g in range(0, 13, 2))


def ctle_link(mode, index, **kw):
    ctle = Ctle("ctle", tb, CtleStage(F_B / 4, F_B / 2, F_B, table), index=index if mode == "live" else 0, setting_input=True)
    tx = PamTransmitter("tx", tb, n_levels=NL)
    lk = Link.chain(tx, ConvolutionFIR("channel", channel(9.0), tb, 256), ctle,
                    NoiseAdder("noise", (NoiseSource.voltage("rx", f_hz=[0, 1 / tb.dt_s / 2], psd_v2_per_hz=[2 * 0.01**2 * tb.dt_s] * 2),), tb, n_fft=256),
                    Sampler("sampler", tb, phase_samples=19.0 + tx.delay_samples), SymbolFFE("ffe", [1.0], tb, taps_input=True),
                    DecisionFeedback("dfe", 0.3 * pam_levels(NL), tb, taps=(0.0, 0.0), taps_input=True))
    lk.adapters["adapt"] = EqualizerAdaptation("adapt", tb, mode="live", rule="fit", update_ui=2048, latency_ui=64, error="known")
    lk.add_route("adapt", "ffe", "taps", 64)
    lk.add_route("adapt", "dfe", "taps", 64)
    lk.adapters["loop"] = CtleAdaptation("loop", tb, mode=mode, index=None if mode == "live" else index, **kw)
    lk.add_route("loop", "ctle", "setting", 256)
    return lk


sweep = []
for i in range(len(table)):
    rows = run(ctle_link("fixed", i), 30000).values["loops"]["adapt"]["updates"]
    sweep.append(rows[rows[:, 0] > 12000, 1].mean())
best = int(np.argmin(sweep))
u = 20480
rows = run(ctle_link("live", 6, update_ui=u, freeze_ui=14 * u), 18 * u).values["loops"]["loop"]["updates"]
print("the sweep prefers setting", best, "; the loop, frozen at the end, holds", int(rows[-1, 2]))

fig, ax = plt.subplots(figsize=(6.4, 3.0))
ax.step(np.r_[0, rows[:, 0]], np.r_[6, rows[:, 2]], where="post", color="#2a78d6", label="Setting, frozen at 14 intervals")
ax.axhline(best, color="#52514e", linestyle="--", linewidth=1.0, label="The sweep's setting")
ax.set_yticks(range(len(table)))
ax.set_xlabel("Symbol index (UI)")
ax.set_ylabel("CTLE setting")
ax.legend()
fig.tight_layout()
plt.show()

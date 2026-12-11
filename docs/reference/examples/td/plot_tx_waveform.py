"""
Transmitter waveform: PRBS13Q, Tx FFE and a Gaussian edge
=========================================================

A PAM4 PRBS13Q stream at 106.25 GBd on a grid of 32 samples per UI, through a 3-tap Tx FFE and the
Gaussian transition filter of IEEE 802.3 eq. 93A-46 (T_r = 4 ps). The stream is made in chunks of
100 symbols; the result is the same as one call. Uses
:func:`linkelf.core.signal.sources.stimulus.prbs_symbols_new`, :func:`linkelf.core.signal.sources.stimulus.symbol_levels`,
:func:`linkelf.core.signal.sources.stimulus.edge_filter` and :func:`linkelf.core.signal.sources.stimulus.tx_waveform_chunk`.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.core.signal.sources.stimulus import (edge_filter, prbs_symbols_new, prbs_symbols_read, symbol_levels,
                                                  tx_waveform_chunk, tx_waveform_new)

f_baud, m = 106.25e9, 32
dt = 1 / f_baud / m
edge = edge_filter("gaussian", 4e-12, dt)
tx = tx_waveform_new(m, ffe_taps=[-0.08, 0.76, -0.16], edge=edge)
symbols = prbs_symbols_new(13, 4)

waves = []
for _ in range(10):                                   # 10 chunks of 100 symbols
    symbols, s = prbs_symbols_read(symbols, 100)
    w, tx = tx_waveform_chunk(tx, symbol_levels(s, 4))
    waves.append(w)
wave = np.concatenate(waves)

one_call = tx_waveform_chunk(tx_waveform_new(m, ffe_taps=[-0.08, 0.76, -0.16], edge=edge),
                             symbol_levels(prbs_symbols_read(prbs_symbols_new(13, 4), 1000).symbols, 4)).waveform
print(f"edge taps: {edge.taps.size}, delay {edge.delay_samples:.0f} samples")
print(f"chunks vs one call: max |difference| = {np.max(np.abs(wave - one_call)):.1e}")

t_ui = (np.arange(wave.size) - edge.delay_samples) / m - 1      # FFE cursor delay 1 UI, edge delay removed
fig, ax = plt.subplots(figsize=(7, 3.5))
ax.plot(t_ui, wave, color="#2a78d6")
ax.set_xlim(200, 230)
ax.set_xlabel("Time (UI)")
ax.set_ylabel("Level")
ax.set_title("PAM4 PRBS13Q, Tx FFE [-0.08, 0.76, -0.16], Gaussian edge 4 ps")
ax.grid(True, alpha=0.3)
plt.show()

"""
CTLE family: its peaking, with the DC gain g_DC beside it
=========================================================

The IEEE 802.3 CTLE (eq. 93A-22) for DC gains g_DC from 0 to -12 dB, with the zero at 10.625 GHz and
poles at 26.5625 and 53.125 GHz (a 106.25 GBd PAM4 link). A setting is named by its peaking, the height of its response's peak over
DC, read by the block (:attr:`linkelf.blocks.analog.Ctle.peaking_db`), with the standard's g_DC beside it. The two are different
numbers: here the zero lies below the first pole, so the response rises by f_p1 / f_z, 8 dB, before the second pole turns it down,
and even the flattest setting has 4.80 dB of peaking (g_DC 0 dB); the CTLE's page shows the form whose peaking is less than
:math:`|g_{DC}|`. The curves use :func:`linkelf.core.signal.analog.filters.ctle_zpk` and
:func:`linkelf.core.operators.filters.zpk_response`, the block's own.
"""

import matplotlib.pyplot as plt
import numpy as np

from linkelf.blocks import Ctle, CtleStage
from linkelf.core.operators.filters import zpk_response
from linkelf.core.signal.analog.filters import ctle_zpk
from linkelf.core.types import TimeBase

gains = (0, -3, -6, -9, -12)
ctle = Ctle("ctle", TimeBase(ui_s=1 / 106.25e9, samples_per_ui=16), CtleStage(10.625e9, 26.5625e9, 53.125e9, gains))
f_hz = np.linspace(1e6, 80e9, 800)
fig, ax = plt.subplots(figsize=(7, 4))
for i, g_db in enumerate(gains):
    h = zpk_response(f_hz, ctle_zpk(10.625e9, 26.5625e9, 53.125e9, g_db))
    db = 20 * np.log10(np.abs(h))
    peaking = ctle.with_setting(index=i).peaking_db
    ax.plot(f_hz / 1e9, db, label=f"{peaking:.2f} dB of peaking (g_DC {g_db} dB)")
    print(f"{peaking:5.2f} dB of peaking (g_DC {g_db:3d} dB), the peak at {f_hz[db.argmax()] / 1e9:4.1f} GHz")
ax.set_xlabel("Frequency (GHz)")
ax.set_ylabel("|H| (dB)")
ax.set_title("CTLE, f_z = 10.625 GHz, f_p1 = 26.5625 GHz, f_p2 = 53.125 GHz")
ax.grid(True, alpha=0.3)
ax.legend()
plt.show()

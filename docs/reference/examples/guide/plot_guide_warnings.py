"""
Warnings: one class to filter, and their look on a terminal
===========================================================

The user guide's page on warnings (:doc:`/guide/warnings`). LinkElf warns in two ways. Building a block or a link, or reading a
file, in a way worth a second look raises a Python warning, of a class under :class:`~linkelf.warn.LinkElfWarning`. A run says
what it left out, and where a model does not hold, in its result's ``provenance.warnings``, a tuple of texts. This example gets
one of each from a small link, filters the first kind, and prints the second kind in the look a terminal gives the first: bold
and amber.
"""

import os
import warnings

from linkelf.blocks import BoardNetwork, DecisionFeedback, Link, PamTransmitter, Sampler
from linkelf.core.noise.jitter import DutyCycle, FrequencyOffset
from linkelf.core.operators.distributions import pam_levels
from linkelf.core.types import TimeBase
from linkelf.engines.statistical.engine import StatisticalEngine
from linkelf.profiles.design import design_profile
from linkelf.system import configure, run_system
from linkelf.warn import LinkElfWarning, disable_warning_style, enable_warning_style, style_warning

M = 16
tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=M)


def transmitter():
    """A transmitter with its jitter at two levels: a lumped dual-Dirac, and a duty-cycle distortion that it may already hold."""
    return PamTransmitter("tx", tb, n_levels=4, amplitude_v=0.4, jitter_dd_ui=0.02, jitter_extra=(DutyCycle(0.01),))


# %%
# A Python warning of the package. Building this transmitter warns that the same jitter may be counted twice. The warning's class
# is its own, and under the package's base class and Python's ``UserWarning``.

with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always")
    tx = transmitter()
said = caught[0]
print(f"{said.category.__name__}: {said.message}")
print("a LinkElfWarning:", issubclass(said.category, LinkElfWarning), " a UserWarning:", issubclass(said.category, UserWarning))

# %%
# One filter reaches every warning of the package: here they are errors, so a script stops at the first; ``"ignore"`` in the same
# place silences them.

with warnings.catch_warnings():
    warnings.simplefilter("error", LinkElfWarning)
    try:
        transmitter()
    except LinkElfWarning as stopped:
        print("stopped at:", type(stopped).__name__)

# %%
# A run's own warnings are not Python warnings: they are part of the result. This sampler carries a frequency offset on a link with
# no clock recovery, so the walk says that nothing follows the drift.

trace = BoardNetwork("trace", 120.0, 100.0, [0.0, 3.8206e-4, 9.5909e-5], 5.79e-3)
arrives = tx.delay_samples + round(trace.length_mm * trace.tau_ns_per_mm * 1e-9 / tb.dt_s) + M
sampler = Sampler("sampler", tb, phase_samples=float(arrives), jitter_extra=(FrequencyOffset(100.0),))
link = Link.chain(tx, trace, sampler, DecisionFeedback("dfe", pam_levels(4), tb))
# The link has no clock recovery, so the walk also raises an UntrackedJitterWarning for the transmitter's jitter: it counts all of it.
result = run_system(configure(link, design_profile("pam4", values={"n_levels": 4})), StatisticalEngine())
for text in result.provenance.warnings:
    print(f"warning: {text}")

# %%
# On a terminal Python's own display shows the package's warnings bold and in amber, and every other warning as before.
# :func:`~linkelf.warn.style_warning` gives a text the same look, for the warnings one's own code prints. It adds the codes only
# where the stream takes colour. This page is not a terminal, so the example sets the package's switch, ``LINKELF_COLOR``, which
# decides before the stream does (a notebook can set it the same way), and prints the codes themselves: ``\x1b[1;33m`` starts
# bold yellow and ``\x1b[0m`` ends it.

text = f"warning: {result.provenance.warnings[0][:57]}..."
before = os.environ.get("LINKELF_COLOR")
os.environ["LINKELF_COLOR"] = "1"                   # always: as a terminal gets it
print(repr(style_warning(text)))
os.environ["LINKELF_COLOR"] = "0"                   # never: plain text, on a terminal too
print(repr(style_warning(text)))

# %%
# The pair of functions turns the styling off and on for the process, whatever the stream and the environment say.

os.environ["LINKELF_COLOR"] = "1"
disable_warning_style()
print(repr(style_warning("warning: said")))
enable_warning_style()
print(repr(style_warning("warning: said")))
if before is None:
    del os.environ["LINKELF_COLOR"]
else:
    os.environ["LINKELF_COLOR"] = before

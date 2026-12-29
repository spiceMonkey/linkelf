<p align="center">
  <img src="docs/reference/_static/brand/linkelf-mark.svg" alt="LinkElf's symbol" width="220">
</p>

<h1 align="center">LinkElf</h1>

LinkElf, the link evaluation framework, is a Python package for the architecture of high-speed serial links, electrical and optical
(intensity modulation, direct detection), modelled down to their building blocks. Standards and designs are data, as profiles: it
ships the profiles of the IEEE 802.3 PMDs at 100 Gb/s and 200 Gb/s per lane, and other standards and rates are added the same way.
The package, its import and its install are `linkelf`.

It was built to do both kinds of link analysis in one framework, on one description of a link: statistical analysis, which reaches
the low error ratios a link is judged at, and time-domain analysis, which runs what a probability cannot hold. Their accuracy is
anchored on COM: the IEEE 802.3 COM reference code is the benchmark both engines are measured against. And it is meant to be
driven directly by engineers and by AI agents alike: it is plain Python, links and standards are data, every result carries its
provenance, and a run that cannot do what it is asked refuses and says why.

**Overview slides:** [`docs/reference/linkelf_overview_slides.pdf`](docs/reference/linkelf_overview_slides.pdf), an introductory
deck: the architecture, the system, circuit and device layers, a CTLE built from its response, a micro-ring link judged against its
specification, circuit and photonic co-design, clock and equalizer loops running live, the same receiver with its circuit models, two
PAM4 pluggables, an exploration at 400 Gb/s per lane, a micro-VCSEL and a micro-LED lane, and the agentic flow.

## What it does

- **Links from blocks.** Transmitters and transmit DSP, S-parameter networks, CTLE, TIA, VGA, ADC, FFE, DFE, MLSE and clock
  recovery; lasers, modulators, fiber, reflections and photodiodes. A link is data: built in a few lines, changed by name, written to
  JSON and read back.
- **Pieces from measured data.** A package, a board trace, a connector or a bond wire is its parametric model or its S-parameters
  from Touchstone files (`sparams=`), cascaded with the parametric pieces around it and checked (span, reference, port order,
  passivity, phase step); see `docs/reference/guide/sparameter_sections.rst`.
- **Standards and designs as profiles.** A standard's values (from its tables or a COM config sheet) and a design's own values are
  data profiles: `build_link` builds the link a profile describes, and `configure` applies its values to a link.
- **Two engines on the same configured link.** Each block declares its stages once, and both engines read that declaration.
  - The statistical engine takes the link's pulse, the spectra of its noise and its jitter to the distribution of the noise and
    interference at the slicer, and from it the bathtub, the eye and the error ratio at any target, down to the 1e-12 and below a
    link is judged at, which no count of symbols reaches. It takes a linear link by the method of IEEE 802.3 Annexes 93A and 178A,
    fast enough to search the link's settings; a link whose curves are not all linear (a modulator, a photodiode) it refuses,
    naming the curved blocks, and the time domain runs it.
  - The time-domain engine runs symbols through the same blocks and adds what a distribution cannot hold: closed loops that lock,
    adapt and train (clock recovery, adaptation of the equalizers and the gain), the DFE's error propagation, nonlinear parts run
    as they are (each block's filter, then its curve, on the signal and its noise), and the jitter measured at the sampling
    instants. It counts the errors, and judges every link with a curve, the optical designs among them.
- **PMD compliance.** The requirement lists of 30 PMDs (10 electrical, 20 optical) of IEEE 802.3 Clauses and Annexes 120D, 120F,
  120G, 121, 122, 124, 140, 151, 162, 163, 176C, 176D and 178 to 183, the last eight from the P802.3dj draft; builders that judge
  each requirement (a channel's COM row among them, where the clause sets its requirement in it, measured by the engine's slicer
  margin on the clause's sheet), and one call, `check_compliance`, that runs a PMD's listed tests and gives its compliance report
  as JSON and as an HTML page.
- **Reference designs.** An NRZ link at 25.78125 Gb/s, an optical NRZ link at 64 GBd, a 100G PAM4 pluggable (an EML calibrated
  to the literature, judged by TDECQ and end to end), a 200G PAM4 silicon-photonics pluggable (a depletion Mach-Zehnder modulator
  on a junction-loaded electrode, judged as an 800GBASE-DR4 lane), a micro-ring co-packaged NRZ link at 53.125 GBd (one of four
  wavelengths, its neighbours built too, its transmitter judged by TDEC), and an exploration at 400 Gb/s per lane (212.5 GBd PAM4 over
  500 m on a thin-film lithium niobate modulator; no standard exists at that rate, so it is judged for no compliance), and two lanes
  of near-package parallel links over multimode fiber, also explorations: a 1060 nm micro-VCSEL at 32 Gb/s NRZ over 50 m, and a
  micro-LED at 4 Gb/s NRZ over 10 m, with and without a light FEC. Each is a profile whose values carry their sources, built by
  `build_link` and run by `run_system`, the electrical link in both engines and the seven optical designs in the time domain,
  their figures counted with their intervals (the two parallel lanes' read bit by bit), and read by the generic analyses
  (`optical_sensitivity`, `link_jitter_transfer`, `link_jitter_tolerance`).
- **Driven by an AI assistant.** An MCP server, `linkelf-mcp` (the extra `mcp`), lets an assistant such as Claude Code build
  links, run them as jobs in the engine each link takes, each with its estimated time and memory first, and read the results
  with their provenance, on the user's own machine; see the user guide's page "Using LinkElf from an AI assistant"
  (`docs/reference/guide/mcp_server.rst`).

## The benchmark

- COM is the calibration point. With the reference code's forms of a few steps put back for the benchmark alone, the statistical
  engine reproduces the IEEE 802.3 COM reference code on all 104 recorded cases (183 package cases, every reported field; the
  largest difference 1.9e-12 dB). LinkElf follows the standard's text; its figure is the slicer margin at the detector error ratio,
  and a user who holds a COM figure compares the two themselves.
- The two engines against each other, where both can count: on 15 cases, 90 of 90 checks of the time domain's counts against the
  statistical engine's distributions pass (the pulse, the distribution, the error ratio at four points).

Each block's page in the manual says how the block was validated and what it leaves out.

## Install and first run

Python 3.11 to 3.13 (developed on 3.13). With [uv](https://docs.astral.sh/uv/), from the repository's root, `uv sync --all-groups`;
with pip, `pip install packages/linkelf/` in an environment of your own, or without a clone
`pip install "linkelf @ git+https://github.com/spiceMonkey/linkelf#subdirectory=packages/linkelf"`. Then, saved to a file and run with `uv run --no-sync python`
(or that environment's `python`), a short channel with the receiver's noise, in both engines: the statistical engine's bit error ratio
beside the time domain's count of errors.

```python
import numpy as np
from linkelf.blocks import ConvolutionFIR, DecisionFeedback, Link, NoiseAdder, PamTransmitter, Sampler
from linkelf.core.analysis.measure import binomial_interval
from linkelf.core.types import NoiseSource, Stimulus, TimeBase
from linkelf.engines.statistical.walk import walk
from linkelf.engines.timedomain import TimeDomainEngine
from linkelf.system import configure, run_system
from linkelf.system.link_analysis import walk_ber

tb = TimeBase(ui_s=1 / 53.125e9, samples_per_ui=16)
tx = PamTransmitter("tx", tb, n_levels=2, amplitude_v=0.4)
h = np.diff(1 - np.exp(-np.arange(161) / 12.0))                      # the channel: a short RC
psd = 2 * 0.06 ** 2 * tb.dt_s                                         # the receiver's noise: 60 mV RMS, white
noise = NoiseAdder("rx_noise", (NoiseSource.voltage("rx", f_hz=[0.0, 0.5 / tb.dt_s], psd_v2_per_hz=[psd, psd]),), tb)
link = Link.chain(tx, ConvolutionFIR("channel", h, tb), noise, Sampler("sampler", tb, phase_samples=tx.delay_samples + 16),
                  DecisionFeedback("dfe", [-1.0, 1.0], tb))
conf = configure(link)
print(f"statistical engine: BER {walk_ber(walk(conf)):.2e} at the sampling instant")
errors = run_system(conf, TimeDomainEngine(), stimulus=Stimulus("random"), n_symbols=200_000, seed=1).values["errors"]
low, high = binomial_interval(errors.bit_errors, errors.n_bits, 0.99)
print(f"time domain: {errors.bit_errors} errors in {errors.n_bits:,} bits, 99 % interval {low:.2e} to {high:.2e}")
```

It prints:

```text
statistical engine: BER 9.94e-04 at the sampling instant
time domain: 194 errors in 198,999 bits, 99 % interval 8.04e-04 to 1.17e-03
```

The statistical engine's ratio lies inside the count's interval. With less noise it reads ratios no count can reach; the second
tutorial shows both.

## Learning it

The manual is in `docs/reference/`. Build it with

```
uv run --no-sync --group docs sphinx-build -W -b html docs/reference docs/reference/_build/html
```

and open `docs/reference/_build/html/index.html`. It begins with:

- the introduction (`docs/reference/introduction.rst`): why LinkElf exists, its ideas in plain words, which engine to use for
  what, and what it does not do yet;
- the tutorials (`docs/reference/tutorials/index.rst`): seven lessons in order, from a standard's reference link read by the
  statistical engine to a design of one's own, each a script that runs when the manual is built and downloads as a notebook (the
  scripts are in `docs/reference/examples/tutorials/`);
- the user guide (`docs/reference/guide/`): installing, the main objects, and one page per task.

Then come a page per block (`docs/reference/blocks/`), a page per module of functions, and the gallery of executed examples
(`docs/reference/examples/`).

## Layout

```
packages/linkelf/   the framework: core (signal, noise, analysis), blocks, engines, profiles, system, io, viz
docs/reference/     the manual: introduction, tutorials, user guide, block pages, function reference, executed examples
```

## How it is checked

Every change is checked before it is merged: a test suite of known answers, invariants and round trips; the two engines against
each other on the same links; the reference runs; a regression gate that holds every value of every reference run, so a value
moves only by a recorded decision; and a frozen record of the engines' public API. These checks are kept by the maintainers and are
not part of this repository. The manual runs every tutorial and example each time it is built.

Not built yet: common-mode signals and requirements, and the MDI's mechanical requirements.

## Licence and standards

LinkElf is released under the BSD 3-Clause License (`LICENSE`). Contributions are welcome under the same licence; see
`CONTRIBUTING.rst`.

LinkElf is an independent project. It is not affiliated with, sponsored or endorsed by the IEEE or its 802.3 working group; IEEE
is a registered trademark of The Institute of Electrical and Electronics Engineers, Incorporated. LinkElf cites the standards by
clause and equation and paraphrases them; it does not reproduce their text, and checking a clause needs a copy of the standard.
Values taken from IEEE P802.3dj, a draft, are cited to the draft and may change before the standard is approved.

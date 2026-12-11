Contributing to LinkElf
=======================

Thank you for helping. LinkElf is a framework for the architecture of high-speed serial links; its manual (``docs/reference/``)
explains the models, and its introduction and tutorials are the best place to start.

Setting up
----------

LinkElf uses Python 3.13 and `uv <https://docs.astral.sh/uv/>`_::

    uv sync --all-groups

The manual builds with::

    uv run --no-sync --group docs sphinx-build -W -b html docs/reference docs/reference/_build/html

and runs every tutorial and example on the way, so a change that breaks one shows there. The project's test suite and regression
gate are kept by the maintainers, who run them on every pull request before it is merged.

What a change brings with it
----------------------------

- **Evidence with the code.** A pull request shows its change working: a short script, or an example for the manual, and for a
  new or changed function its known answers (a closed form, a hand calculation), invariants or round trips. The maintainers add
  them to the test suite.
- **The standard first.** Defaults follow the text of IEEE 802.3. A docstring cites the clause and equation it implements.
  Standards text is paraphrased, never copied, since it is IEEE's copyright; do not paste it into code, docs, issues or pull
  requests. Where the text leaves a choice open, say which choice the code makes and why.
- **Profiles name parameters, not settings of the tools.** A standard or a design is data (a profile) that reaches a run through
  ``configure``; no engine imports ``linkelf.profiles`` or ``linkelf.system``.
- **The engines' public API is frozen.** A change to it (a name, a default, a field, a documented error or warning) is deliberate:
  the pull request says so and why.
- **Docs follow the code.** Docstrings use the numpydoc format; the manual's pages and examples that a change touches are updated
  in the same pull request, and the manual builds with ``-W`` (no warnings).
- **Portable habits.** ``pathlib`` for paths, multiprocessing that is safe under the spawn start method, no shell-only scripts.

Sign-off
--------

LinkElf uses the `Developer Certificate of Origin 1.1 <https://developercertificate.org/>`_. Each commit carries a sign-off line,
which ``git commit -s`` adds::

    Signed-off-by: Your Name <your.address@example.com>

By signing off you certify that you wrote the change, or have the right to submit it, under the project's licence.

Licence
-------

LinkElf is released under the BSD 3-Clause License (``LICENSE``); contributions are accepted under the same licence.

Reporting a problem
-------------------

Open an issue with the smallest script that shows it, what you expected and what you got, and the versions of Python and
LinkElf. If a clause of a standard is involved, cite it by number; do not quote its text.

LinkElf is an independent project, not affiliated with, sponsored or endorsed by the IEEE.

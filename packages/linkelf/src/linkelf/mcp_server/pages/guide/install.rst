Installing and building the manual
==================================

LinkElf is the Python package ``linkelf``, under ``packages/linkelf/``, in a `uv <https://docs.astral.sh/uv/>`_ workspace. It takes
Python 3.11 to 3.13 (developed and tested on 3.13), on macOS, Windows and Linux.

Installing
----------

From the repository's root:

.. code-block:: console

   uv sync --all-groups

This makes ``.venv`` with ``linkelf`` and the workspace's dependency groups, among them ``docs`` (Sphinx, numpydoc, sphinx-gallery,
the theme, matplotlib), which builds this manual. A plain ``uv sync`` leaves the groups out. After that, run everything with
``uv run --no-sync``, which uses the environment as it stands:

.. code-block:: console

   uv run --no-sync python -c "from importlib.metadata import version; print(version('linkelf'))"

``requirements.txt`` holds the same exact pins as ``uv.lock``, for an environment that does not use uv. The package alone, with pip:

.. code-block:: console

   pip install ./packages/linkelf

or, without a clone, straight from the repository:

.. code-block:: console

   pip install "linkelf @ git+https://github.com/spiceMonkey/linkelf#subdirectory=packages/linkelf"

The extras are ``viz`` (matplotlib, for the plots) and ``mcp`` (the server for AI assistants, :doc:`mcp_server`): ``linkelf[mcp]`` in
place of ``linkelf``.

**On x86** (Windows and Linux), set ``OPENBLAS_NUM_THREADS=1`` in the environment before a sheet's runs. NumPy's convolution hands each
output bin to the BLAS by itself, and OpenBLAS starts its threads for every one of them once the shorter distribution passes about
10,000 bins: a convolution of 26,000 bins by 133,000 took 5.3 s on an x86 Windows machine as installed and 0.6 s with one thread. A
link of blocks convolves its large distributions by FFT and does not need it.

Building this manual
--------------------

The function pages come from the numpydoc docstrings of ``linkelf``, and the examples in ``docs/reference/examples/`` run while the
manual builds (sphinx-gallery), so every number and plot in them is the code's own:

.. code-block:: console

   uv run --no-sync --group docs sphinx-build -W -b html docs/reference docs/reference/_build/html

``-W`` makes a warning an error. The examples build their own data and read nothing outside the repository. A build from clean
first removes what a build writes, ``docs/reference/_build``, ``docs/reference/auto_examples``, ``docs/reference/gen_modules`` and
``docs/reference/api/generated`` (the pages autosummary writes, git-ignored); a later build runs only the examples that changed.
Autosummary writes a page for each name it finds and never deletes one, so in a checkout that has lived through a name's removal its
old page stays and fails to import under ``-W``: removing ``api/generated`` with the rest clears it. From the repository's root (on
Windows, ``rmdir /s /q`` each folder):

.. code-block:: console

   rm -rf docs/reference/_build docs/reference/auto_examples docs/reference/gen_modules docs/reference/api/generated
   uv run --no-sync --group docs sphinx-build -W -b html docs/reference docs/reference/_build/html

The pages under ``docs/reference/api/`` list each module's public names and are kept in step with the package; a pull request that
adds or removes a public name says so, and the maintainers bring the pages up to date (``CONTRIBUTING.rst``).

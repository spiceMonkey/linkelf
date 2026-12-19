"""Worker side of a search on a process pool (private; see :func:`search.optimize`, Notes).

Process-pool entry points live at module level so they pickle under the "spawn" start method (macOS, Windows and Linux
alike). The search's inputs, the optimizer among them, reach the workers once, by a temporary file: the parent pickles them
once into a new file (:func:`inputs_file`), closed before the pool starts, and each worker's initializer loads it
(:func:`init_from_file`), so the workers read the inputs side by side instead of the parent pickling them into each
worker's start-up pipe in turn. The file is the size of the inputs (about 0.2 GB on the largest sheets) and exists only
while the search runs. Each worker rebuilds the evaluator, the space, the objective and the solvers from the inputs
(:func:`init`), and the optimizer prepares what its tasks share (``prepare_worker``). Each task then goes to the
optimizer's ``run_task``, and what it returns goes back to the optimizer in the parent, which decides from it.
"""

from __future__ import annotations

import contextlib
import os
import pickle
import shutil
import tempfile
import warnings

from linkelf.warn import LinkElfRuntimeWarning

#: environment of every search worker: one BLAS / OpenMP thread each, and no nested pools
WORKER_ENV = {"OMP_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
              "MKL_NUM_THREADS": "1", "LINKELF_WORKERS": "1"}

#: the name of the inputs file in its search's own temporary directory (:func:`inputs_file`)
INPUTS_FILE_NAME = "inputs.pickle"

_STATE: dict = {}


@contextlib.contextmanager
def worker_environment():
    """Context: ``WORKER_ENV`` set in this process's environment, which spawned children inherit when
    they start (before they import NumPy); the previous values are restored on exit."""
    saved = {k: os.environ.get(k) for k in WORKER_ENV}
    os.environ.update(WORKER_ENV)
    try:
        yield
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


@contextlib.contextmanager
def inputs_file(inputs):
    """Context: the path of a new file that holds ``inputs`` (a search's inputs, for :func:`init_from_file`), pickled once
    at the highest protocol and closed before the path is given.

    The file is the only one in a new temporary directory (``tempfile.mkdtemp``: readable by this user only, and made
    atomically under a name no other directory has), so no two searches share a file, in one process or in several, even
    with the same inputs. The file and its directory are removed on exit, also when the body raises; a removal that fails
    leaves them with a ``RuntimeWarning`` rather than replacing the search's own outcome.
    """
    folder = tempfile.mkdtemp(prefix=f"linkelf_search_{os.getpid()}_")
    try:
        path = os.path.join(folder, INPUTS_FILE_NAME)
        with open(path, "wb") as f:
            pickle.dump(inputs, f, protocol=pickle.HIGHEST_PROTOCOL)
        yield path
    finally:
        try:
            shutil.rmtree(folder)
        except OSError as e:
            warnings.warn(f"a search's inputs file was not removed ({folder}): {e}", LinkElfRuntimeWarning, stacklevel=3)


def init(payload, digest):
    """Pool initializer: prepare the search once per worker, from its inputs (``chans, par, sigma_bn, do_c2m, search``).
    ``digest``: the parent's space; a worker that rebuilds another one stops, since its tasks would be other tasks."""
    os.environ.update(WORKER_ENV)
    from linkelf.engines.statistical import search as S

    search, ev, space, objective, solvers = S._on_sheet(*payload)
    if space.digest() != digest:
        raise RuntimeError("a worker built another setting space than its parent")
    _STATE.update(search=search, work=search.prepare_worker(ev, space, objective, solvers))


def init_from_file(path, digest):
    """Pool initializer: :func:`init` on the inputs loaded from ``path``, a file :func:`inputs_file` wrote; the worker is
    left as :func:`init` leaves it from the same inputs, and stops in the same way when it rebuilds another space than
    ``digest``."""
    with open(path, "rb") as f:
        payload = pickle.load(f)
    init(payload, digest)


def run(task):
    """One task, as the optimizer defines it: what its ``run_task`` returns for the parent."""
    return _STATE["search"].run_task(_STATE["work"], task)

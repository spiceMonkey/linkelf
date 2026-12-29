"""Runs as jobs: a queue that knows each run's memory, a worker process for each job, and records that outlive the call and a
restart of the server.

A run of an engine takes from a second to tens of minutes, and a long time-domain count several GB, so ``run`` never runs in the
call: it writes a job and returns its id and its estimate at once, and a worker process runs it.

**The record.** Each job is a folder of the workspace, ``jobs/<job>/``, its record ``job.json``: the analysis and the engine, the link's
handle and the digest of its record, the arguments, the memory class and the estimate with its basis, the state (``queued``,
``running``, ``finished``, ``failed`` or ``cancelled``), the worker's process id, when it was queued, started and ended, how long it
ran and the most memory it held, the error of a failed job, and where its result is. Only the server writes ``job.json``; the worker
writes beside it its phase (``phase.json``), its outcome (``outcome.json``), its result (:mod:`~linkelf.mcp_server.results`) and its
log (``worker.log``: the worker's standard output and error, which must not reach the server's, the protocol's channel).

**The queue** (:class:`JobQueue`) starts the jobs in the order they were queued, each when its memory class fits: at most one heavy
job at a time (:data:`MEMORY_GB`), at most :attr:`QueueSettings.max_light` light ones, and the classes of the running jobs within the
memory budget given when the server starts (``--memory-gb``; default :func:`default_memory_gb`, 60 % of the machine's memory). A light
job may start before a heavy job queued earlier only while that heavy job waits for another heavy job, never while it waits for memory
the light jobs hold, so a heavy job is never starved. A job whose class alone exceeds the budget is refused when it is asked for.

**The memory classes** (:data:`MEMORY_GB`) are the most memory a job of the class is taken to hold: a heavy job 9.5 GB (a time-domain
count of more than :data:`~linkelf.mcp_server.analyses.TD_HEAVY_SYMBOLS` symbols, whose memory grows with its length; the
micro-ring link's counts, sensitivity and jitter transfer, and its transmitter's TDEC above 64 samples per
UI), a light job 3 GB (the other optical designs' time-domain runs with their searches, the electrical NRZ reference link's runs, one
walk of a sheet's link). Each analysis says which class a run of it is, with the memory measured
(:mod:`~linkelf.mcp_server.analyses`). The queue holds each job to its class: every :data:`MEMORY_CHECK_S` it reads the resident
memory of each running job's process group (:func:`group_memory_gb`), and stops a job that holds more than its class, failing it with
what it held, so that a run that does not fit its class cannot take the machine's memory from the others.

**A run's own memory** (:class:`MemoryNeed`): what it is estimated to hold, from the runs of its kind on this machine or the package's
table (:data:`~linkelf.mcp_server.analyses.MEMORY`), and what to change for it to hold less. Before a job is queued it is held against
the class's limit (over it the job would be stopped, so it is refused) and against the memory the machine has free
(:func:`available_memory_gb`; short of it the job is queued only with ``accept_cost``, as at the cost gate). A job that fails for its
memory, stopped by the queue, by Python's ``MemoryError`` or by the system, says what it held, its limit, its estimate, what the
machine had free, and what to change (:meth:`JobQueue._memory_words`).

**The worker** is a process of its own, started by the "spawn" method on every platform, so a run never blocks the server. On a POSIX
system it leads a process group of its own, which the processes it starts (an engine's pool, Python's resource tracker) join, so
:meth:`JobQueue.cancel` stops it and every process it started by the group (an engine's pool workers outlive their parent's kill
otherwise); on Windows ``taskkill /T`` stops the tree. It holds a lock on its job's ``lock`` file while it lives, which tells a
restarted server whether it still runs. Before it reads its job it installs the server's guard for every thread of its process
(:meth:`Workspace.guard_process <linkelf.mcp_server.store.Workspace.guard_process>`): reads only in the allowed folders, the
workspace and the code, writes only in the workspace (its temporary files in its job's folder), no network. The engines' pools inside
a job take the worker count the queue sets (``--processes``, through ``LINKELF_WORKERS`` and the run's ``workers``); the pools' own
processes run the engine's code on what the worker hands them and install no guard of their own.

**A restart.** Each server holds a lock of its own while it runs (``jobs/.servers/<token>.lock``) and names it in each job it queues. A
server that starts marks failed, with the reason, every queued or running job of a server that no longer runs: a job whose worker
finished before its server stopped keeps its result (its outcome is read), a worker still running is stopped first. A server that
stops (its client closes it) stops its running jobs and marks them failed, and its queued ones too, with the reason; a server on the
same workspace that still runs keeps its own.

**The cost gate.** A job whose estimate is above the threshold given when the server starts (``--cost-gate-minutes``, ten by
default), or that has no estimate, is queued only when it is asked for with ``accept_cost=true``; the refusal gives the estimate, its
basis and how to accept it.

**Results** are kept until the user deletes a job's folder or the size cap (``--results-gb``, 2 GB by default) removes the oldest:
when the jobs' folders together pass it, ended jobs are removed oldest end first, never a queued or running one nor the one that has
just ended, and each removal is noted in ``jobs/removed.jsonl``.

**Timings measured on this machine** (``timings.jsonl`` in the workspace): each finished job adds its estimate's key, its units and
how long it ran, from which later estimates of the same key are taken (:mod:`~linkelf.mcp_server.analyses`).
"""

from __future__ import annotations

import atexit
import contextlib
import json
import math
import multiprocessing
import multiprocessing.util  # noqa: F401  its exit handler (which joins live children) registered before the queue's, so runs after it
import os
import re
import secrets
import shutil
import signal
import statistics
import sys
import tempfile
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

from linkelf.mcp_server.store import Workspace, _shared

__all__ = ["JOB_FORMAT", "STATES", "MEMORY_GB", "MAX_LIGHT", "COST_GATE_MINUTES", "RESULTS_GB", "JobError", "UnknownJob", "CostRefused",
           "Estimate", "MemoryNeed", "Analysis", "JobContext", "QueueSettings", "JobQueue", "machine_memory_gb", "available_memory_gb", "default_memory_gb",
           "default_processes", "queue_for", "kill_group", "group_alive", "group_memory_gb", "MEMORY_CHECK_S"]

#: the version of a job record's layout
JOB_FORMAT = 1
#: a job's states, in the order it passes them; the last three are its end
STATES = ("queued", "running", "finished", "failed", "cancelled")
_ENDED = ("finished", "failed", "cancelled")
#: the most memory a job of each class is taken to hold, GB (module notes: measured, rounded up)
MEMORY_GB = {"light": 3.0, "heavy": 9.5}
#: light jobs running at once, at most
MAX_LIGHT = 3
#: the cost gate's threshold, minutes, by default
COST_GATE_MINUTES = 10.0
#: the results' size cap, GB, by default
RESULTS_GB = 2.0
#: the share of the machine's memory the budget takes by default
BUDGET_SHARE = 0.6
#: the budget when the machine's memory cannot be read, GB
FALLBACK_BUDGET_GB = 8.0
#: how often the queue looks at its jobs, s
POLL_S = 0.2
#: how long a stopped worker's process group may take to go, s
STOP_WAIT_S = 10.0
#: how often the queue reads the running jobs' memory, s
MEMORY_CHECK_S = 1.0
_JOB_ID = "job-"


class JobError(Exception):
    """A job tool's refusal: the message says what was wrong and how to put it right."""


class UnknownJob(JobError):
    """A job this workspace does not hold."""


class CostRefused(JobError):
    """A run above the cost gate's threshold (or with no estimate) asked for without ``accept_cost``."""


@dataclass(frozen=True)
class Estimate:
    """How long a job is expected to take, and from what.

    Attributes
    ----------
    seconds : float or None
        None when nothing gives a basis.
    basis : str
        Where the figure comes from, in words: timings measured on this machine and kept in the workspace, or the package's table
        of timings measured when this version was built, with the analysis, the link and the units it scales by.
    key : str
        What the timings are kept under: the analysis, the engine and the kind of link.
    units : float
        What the time scales with (symbols, frequencies, one run), in ``unit``.
    unit : str
    """

    seconds: float | None
    basis: str
    key: str = ""
    units: float = 1.0
    unit: str = "run"

    def as_json(self) -> dict:
        return {"seconds": self.seconds, "minutes": None if self.seconds is None else self.seconds / 60.0, "basis": self.basis,
                "key": self.key, "units": self.units, "unit": self.unit}


#: what to change where an analysis names nothing of its own
ANY_ADVICE = "run its Python (the snippet, in its job's job.json) outside the server, on a machine with more memory"


@dataclass(frozen=True)
class MemoryNeed:
    """The most memory a job is expected to hold, and from what.

    Attributes
    ----------
    gb : float or None
        None when nothing gives a basis.
    basis : str
        Where the figure comes from, in words, as :attr:`Estimate.basis`.
    advice : str
        What to change for the run to hold less.
    """

    gb: float | None = None
    basis: str = "nothing measured of this kind of run"
    advice: str = ANY_ADVICE

    def as_json(self) -> dict:
        return {"estimate_gb": self.gb, "basis": self.basis, "advice": self.advice}


@dataclass(frozen=True)
class Analysis:
    """A kind of job: its name and what its worker runs.

    Attributes
    ----------
    name : str
    title : str
    execute : callable
        ``execute(context)``, run in the worker under the guard: it runs the job and writes its result through ``context``
        (:class:`JobContext`). A module-level function, so the worker, a process of its own, can import it.
    """

    name: str
    title: str
    execute: Callable


@dataclass
class JobContext:
    """What a job's worker hands its analysis.

    Attributes
    ----------
    folder : Path
        The job's folder.
    record : dict
        Its ``job.json``.
    workspace : Workspace
    workers : int
        The processes the engines' pools inside the job may take.
    """

    folder: Path
    record: dict
    workspace: Workspace
    workers: int

    @property
    def arguments(self) -> dict:
        return dict(self.record.get("arguments") or {})

    def phase(self, text: str) -> None:
        """Say where the job is (``job_status`` reads it)."""
        _write_json(self.folder / "phase.json", {"phase": text, "at": time.time()})


@dataclass(frozen=True)
class QueueSettings:
    """What the server is started with (``linkelf-mcp`` options).

    Attributes
    ----------
    memory_gb : float
        The memory budget of the running jobs' classes (``--memory-gb``).
    cost_gate_minutes : float
        Above it a run needs ``accept_cost`` (``--cost-gate-minutes``).
    processes : int
        The worker count the engines' pools inside a job take (``--processes``).
    results_gb : float
        The results' size cap (``--results-gb``).
    max_light : int
        Light jobs at once, at most.
    """

    memory_gb: float
    cost_gate_minutes: float = COST_GATE_MINUTES
    processes: int = 1
    results_gb: float = RESULTS_GB
    max_light: int = MAX_LIGHT

    @classmethod
    def default(cls, **given) -> "QueueSettings":
        """The defaults, with ``given`` (None leaves a default)."""
        base = {"memory_gb": default_memory_gb(), "processes": default_processes()}
        return cls(**{**base, **{k: v for k, v in given.items() if v is not None}})

    def check(self) -> "QueueSettings":
        """Itself, once its values are possible.

        Raises
        ------
        ValueError
            A budget, a threshold, a cap or a count that is not positive.
        """
        for name in ("memory_gb", "results_gb"):
            if not (getattr(self, name) > 0 and math.isfinite(getattr(self, name))):
                raise ValueError(f"{name} must be a positive number of GB, not {getattr(self, name)!r}")
        if not (self.cost_gate_minutes >= 0 and math.isfinite(self.cost_gate_minutes)):
            raise ValueError(f"cost_gate_minutes must be 0 or more, not {self.cost_gate_minutes!r}")
        if int(self.processes) < 1 or int(self.max_light) < 1:
            raise ValueError("processes and max_light must be at least 1")
        return self


def machine_memory_gb() -> float | None:
    """The machine's physical memory, GB, or None where it cannot be read (POSIX ``sysconf``; Windows ``GlobalMemoryStatusEx``)."""
    with contextlib.suppress(AttributeError, OSError, ValueError):
        return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / 2**30
    return _windows_memory_gb()[0]


def _windows_memory_gb() -> tuple:
    """``(physical, available)`` memory, GB, from ``GlobalMemoryStatusEx``; Nones off Windows."""
    if not sys.platform.startswith("win"):
        return None, None
    import ctypes

    class _Status(ctypes.Structure):
        _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong), ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong), ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong), ("sullAvailExtendedVirtual", ctypes.c_ulonglong)]

    status = _Status()
    status.dwLength = ctypes.sizeof(_Status)
    if not ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status)):
        return None, None
    return status.ullTotalPhys / 2**30, status.ullAvailPhys / 2**30


def available_memory_gb() -> float | None:
    """The memory the machine can give a new process without putting another's away, GB: free, speculative and inactive pages on macOS
    (``vm_stat``), ``MemAvailable`` on Linux, the available physical memory on Windows; None where it cannot be read."""
    if sys.platform.startswith("win"):
        return _windows_memory_gb()[1]
    import subprocess

    command = ["vm_stat"] if sys.platform == "darwin" else ["cat", "/proc/meminfo"]
    try:
        out = subprocess.run(command, capture_output=True, text=True, check=False, timeout=10).stdout
    except (OSError, subprocess.SubprocessError):
        return None
    return _available_from(out)


def _available_from(text: str) -> float | None:
    """:func:`available_memory_gb` read from ``vm_stat``'s text or ``/proc/meminfo``'s."""
    m = re.search(r"^MemAvailable:\s+(\d+) kB", text, re.M)
    if m:
        return int(m.group(1)) / 2**20
    page = re.search(r"page size of (\d+) bytes", text)
    counts = [re.search(rf"^Pages {name}:\s+(\d+)", text, re.M) for name in ("free", "speculative", "inactive")]
    if page is None or counts[0] is None:
        return None
    return sum(int(c.group(1)) for c in counts if c) * int(page.group(1)) / 2**30


def default_memory_gb() -> float:
    """The budget when none is given: :data:`BUDGET_SHARE` of :func:`machine_memory_gb` (9.6 GB on a 16 GB machine: one heavy job
    alone, or three light ones), or :data:`FALLBACK_BUDGET_GB` where the machine's memory cannot be read."""
    total = machine_memory_gb()
    return round(BUDGET_SHARE * total, 1) if total else FALLBACK_BUDGET_GB


def default_processes() -> int:
    """The worker count a job's engine pools take when none is given: half the machine's processors, at least 1 and at most 4."""
    return max(1, min(4, (os.cpu_count() or 2) // 2))


# ------------------------------------------------------------------ files

def _write_json(path: Path, value) -> None:
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=True, allow_nan=False, indent=1), encoding="ascii", newline="\n")
    _shared(lambda: os.replace(tmp, path))


def _read_json(path: Path):
    try:
        return json.loads(_shared(lambda: path.read_text(encoding="ascii")))
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def _iso(t: float | None) -> str | None:
    return None if t is None else time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))


def _size(folder: Path) -> int:
    total = 0
    for p in folder.rglob("*"):
        with contextlib.suppress(OSError):
            if p.is_file() and not p.is_symlink():
                total += p.stat().st_size
    return total


# ------------------------------------------------------------------ locks: is a process still there?

def _hold(path: Path):
    """Lock ``path`` for as long as this process lives (the returned descriptor is kept open); raises BlockingIOError when held."""
    fd = os.open(path, os.O_RDWR | os.O_CREAT, 0o600)
    try:
        if sys.platform.startswith("win"):
            import msvcrt

            msvcrt.locking(fd, msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        os.close(fd)
        raise
    return fd


def _free(path: Path) -> bool:
    """Whether no process holds the lock on ``path`` (a missing file is free)."""
    if not path.exists():
        return True
    try:
        fd = _hold(path)
    except OSError:
        return False
    with contextlib.suppress(OSError):
        if sys.platform.startswith("win"):
            import msvcrt

            msvcrt.locking(fd, msvcrt.LK_UNLCK, 1)
        os.close(fd)
    return True


# ------------------------------------------------------------------ process groups

def kill_group(pid: int) -> None:
    """Stop the process ``pid`` and every process it started: its process group on POSIX (a worker leads its own), its tree on
    Windows (``taskkill /T /F``)."""
    if sys.platform.startswith("win"):
        import subprocess

        subprocess.run(["taskkill", "/PID", str(int(pid)), "/T", "/F"], capture_output=True, check=False)
        return
    try:
        os.killpg(int(pid), signal.SIGKILL)
    except ProcessLookupError:
        with contextlib.suppress(ProcessLookupError):         # started, and not yet the leader of its group
            os.kill(int(pid), signal.SIGKILL)
    except PermissionError:
        pass


def group_alive(pid: int) -> bool:
    """Whether any process of the group ``pid`` leads is still there (POSIX); on Windows whether the process is."""
    if sys.platform.startswith("win"):
        import subprocess

        out = subprocess.run(["tasklist", "/FI", f"PID eq {int(pid)}", "/NH"], capture_output=True, text=True, check=False).stdout
        return str(int(pid)) in out
    try:
        os.killpg(int(pid), 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def group_memory_gb() -> dict:
    """``{process group: resident memory, GB}`` of every process group on the machine (POSIX ``ps``); empty where it cannot be read
    (Windows)."""
    if sys.platform.startswith("win"):
        return {}
    import subprocess

    try:
        out = subprocess.run(["ps", "-axo", "pgid=,rss="], capture_output=True, text=True, check=False, timeout=10).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    sizes: dict = {}
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0].isdigit() and parts[1].isdigit():
            sizes[int(parts[0])] = sizes.get(int(parts[0]), 0.0) + int(parts[1]) / 2**20       # ps gives kilobytes
    return sizes


def _wait_group(pid: int, timeout: float = STOP_WAIT_S) -> bool:
    """Wait for the group to go; True when it has."""
    end = time.monotonic() + timeout
    while group_alive(pid):
        if time.monotonic() > end:
            return False
        time.sleep(0.05)
    return True


# ------------------------------------------------------------------ the worker

def _peak_memory_gb() -> float | None:
    try:
        import resource
    except ImportError:
        return None
    scale = 1.0 if sys.platform == "darwin" else 1024.0          # bytes on macOS, kilobytes elsewhere
    peak = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    return round(peak * scale / 2**30, 3)


def _worker_main(folder: str, analysis: Analysis, root: str, allowed: tuple, workers: int) -> None:
    """A job's worker process (module notes): lead a process group, hold the job's lock, keep its output in its log, install the
    guard, run the analysis and write the outcome."""
    if hasattr(os, "setsid"):
        with contextlib.suppress(OSError):
            os.setsid()
    job = Path(folder)
    log = open(job / "worker.log", "a", encoding="utf-8", newline="\n", buffering=1)  # noqa: SIM115  kept open for the process's life
    for stream in (sys.stdout, sys.stderr):
        with contextlib.suppress(AttributeError, OSError, ValueError):
            stream.flush()
    os.dup2(log.fileno(), 1)
    os.dup2(log.fileno(), 2)
    sys.stdout = sys.stderr = log
    lock = _hold(job / "lock")                                                     # noqa: F841  held until the process ends
    scratch = job / "tmp"
    scratch.mkdir(exist_ok=True)
    mpl = Path(root) / "matplotlib"                                                # its font cache, built once for every job
    mpl.mkdir(exist_ok=True)
    os.environ.update({"TMPDIR": str(scratch), "TEMP": str(scratch), "TMP": str(scratch), "LINKELF_WORKERS": str(int(workers)),
                       "MPLCONFIGDIR": str(mpl), "MPLBACKEND": "Agg"})
    tempfile.tempdir = str(scratch)
    t0 = time.time()
    outcome = {"state": "failed", "error": "", "started": t0}
    try:
        ws = Workspace(root, allowed)
        with ws.guard_process():
            record = _read_json(job / "job.json")
            ctx = JobContext(job, record, ws, int(workers))
            ctx.phase("starting")
            analysis.execute(ctx)
        outcome["state"] = "finished"
    except BaseException as e:                                                     # noqa: BLE001  said in the outcome
        import traceback

        traceback.print_exc()
        outcome["error"] = f"{type(e).__name__}: {e}" if str(e) else type(e).__name__
        outcome["out_of_memory"] = isinstance(e, MemoryError)
    outcome.update(ended=time.time(), seconds=time.time() - t0, peak_memory_gb=_peak_memory_gb())
    with contextlib.suppress(OSError):
        shutil.rmtree(scratch, ignore_errors=True)
    _write_json(job / "outcome.json", outcome)
    log.flush()


# ------------------------------------------------------------------ the queue

_QUEUES: dict = {}
_QUEUES_LOCK = threading.Lock()


def queue_for(workspace: Workspace, settings: QueueSettings | None = None) -> "JobQueue":
    """The queue of ``workspace`` in this process, made (and started) on first use with ``settings`` or the defaults.

    Raises
    ------
    ValueError
        Settings given for a workspace whose queue runs with others.
    """
    key = str(workspace.root)
    with _QUEUES_LOCK:
        q = _QUEUES.get(key)
        if q is None or q.closed:
            q = _QUEUES[key] = JobQueue(workspace, settings)
        elif settings is not None and settings != q.settings:
            raise ValueError(f"the queue of {workspace.root} already runs with {q.settings}")
        return q


class JobQueue:
    """The jobs of a workspace: their records, the order and memory they start in, their workers (module notes).

    Parameters
    ----------
    workspace : Workspace
    settings : QueueSettings, optional
        Default :meth:`QueueSettings.default`.
    start : bool, default True
        Start the thread that starts and ends jobs. Without it :meth:`pump` does that when called.
    """

    def __init__(self, workspace: Workspace, settings: QueueSettings | None = None, *, start: bool = True):
        self.workspace = workspace
        self.settings = (settings or QueueSettings.default()).check()
        self.folder = workspace.root / "jobs"
        self.folder.mkdir(exist_ok=True)
        if self.folder.resolve() != self.folder:
            raise ValueError(f"{self.folder} is a link out of the workspace {workspace.root}")
        servers = self.folder / ".servers"
        servers.mkdir(exist_ok=True)
        self.token = secrets.token_hex(6)
        self._server_lock = _hold(servers / f"{self.token}.lock")
        self._lock = threading.RLock()
        self._procs: dict = {}
        self._analyses: dict = {}
        self._stop = threading.Event()
        self._thread = None
        self._last_scan = time.monotonic()
        self._last_memory = 0.0
        self._held: dict = {}                                    # the most memory each running job has been seen to hold, GB
        self._free: float | None = None                          # what the machine had free at the last look, GB
        self.closed = False
        self.recovered = self._recover()
        atexit.register(self.shutdown)
        if start:
            self.start()

    # records ----------------------------------------------------------------
    def _job_folder(self, job: str) -> Path:
        if not isinstance(job, str) or not job.startswith(_JOB_ID) or not all(c in "0123456789abcdef" for c in job[len(_JOB_ID):]) \
                or len(job) != len(_JOB_ID) + 16:
            raise UnknownJob(f"{job!r} is not a job id (they read job-<16 hex digits>): run gives one")
        return self.folder / job

    def get(self, job: str) -> dict:
        """The record of ``job``.

        Raises
        ------
        UnknownJob
            Not a job id, or one this workspace does not hold (or whose result the size cap removed, which it says).
        """
        folder = self._job_folder(job)
        rec = _read_json(folder / "job.json")
        if rec is None:
            removed = self._removed().get(job)
            if removed:
                raise UnknownJob(f"{job}'s folder was removed on {removed['at']} ({removed['why']}): run it again")
            raise UnknownJob(f"this workspace ({self.workspace.root}) holds no job {job}: a job of another workspace, or one whose "
                             "folder was deleted, is unknown here; run it again")
        return rec

    def records(self) -> list[dict]:
        """Every job's record, in the order queued."""
        out = []
        for p in self.folder.glob(f"{_JOB_ID}*/job.json"):
            rec = _read_json(p)
            if rec is not None:
                out.append(rec)
        return sorted(out, key=lambda r: (r.get("queued_t") or 0.0, r["job"]))

    def _put(self, rec: dict) -> dict:
        _write_json(self.folder / rec["job"] / "job.json", rec)
        return rec

    def _removed(self) -> dict:
        out = {}
        path = self.folder / "removed.jsonl"
        if path.exists():
            for line in path.read_text(encoding="ascii").splitlines():
                with contextlib.suppress(json.JSONDecodeError, KeyError):
                    r = json.loads(line)
                    out[r["job"]] = r
        return out

    # asking -----------------------------------------------------------------
    def check_cost(self, estimate: Estimate, accept_cost: bool) -> None:
        """Refuse a run above the threshold, or with no estimate, unless its cost is accepted (module notes).

        Raises
        ------
        CostRefused
            With the estimate, its basis and how to accept it.
        """
        gate = self.settings.cost_gate_minutes
        if accept_cost:
            return
        if estimate.seconds is None:
            raise CostRefused(f"no estimate of this run's time ({estimate.basis}): the server starts a run it cannot estimate only "
                              "when it is asked again with accept_cost=true; tell the user first")
        if estimate.seconds > gate * 60.0:
            raise CostRefused(f"this run is estimated at {estimate.seconds / 60.0:.1f} min ({estimate.basis}), above the server's "
                              f"threshold of {gate:g} min: ask the user, then call again with accept_cost=true to start it")

    def memory_report(self, memory_class: str, need: MemoryNeed) -> dict:
        """What a job of ``memory_class`` and ``need`` meets before it starts: its estimate and basis, the class's limit, the budget and
        the machine's free memory, GB, ``fits`` (whether the queue would take it), ``short`` (whether it wants ``accept_cost`` for want
        of free memory), ``problem`` in words (empty when there is none) and ``advice``."""
        limit, budget, free = MEMORY_GB[memory_class], self.settings.memory_gb, available_memory_gb()
        fits, short, problem = True, False, ""
        if limit > budget:
            fits = False
            problem = (f"a {memory_class} job is taken to hold {limit:g} GB, more than the server's memory budget of {budget:g} GB: start "
                       "the server with a larger --memory-gb, if the machine has it")
        elif need.gb is not None and need.gb > limit:
            fits = False
            problem = (f"this run is estimated to hold {need.gb:.3g} GB ({need.basis}), more than a {memory_class} job's {limit:g} GB, "
                       f"past which the server stops it: {need.advice}")
        elif need.gb is not None and free is not None and need.gb > free:
            short = True
            problem = (f"this run is estimated to hold {need.gb:.3g} GB ({need.basis}) and the machine has {free:.3g} GB free: it would run "
                       f"slowly, or be stopped by the system. Close other programs, or {need.advice}")
        return {**need.as_json(), "limit_gb": limit, "budget_gb": budget, "free_gb": None if free is None else round(free, 2), "fits": fits,
                "short": short, "problem": problem}

    def check_memory(self, memory_class: str, need: MemoryNeed, accept_cost: bool) -> dict:
        """:meth:`memory_report`, once the job may be queued.

        Raises
        ------
        JobError
            A class the budget cannot hold, or a run estimated over its class's limit: refused whatever is accepted.
        CostRefused
            A run estimated over the machine's free memory, asked for without ``accept_cost``.
        """
        report = self.memory_report(memory_class, need)
        if not report["fits"]:
            raise JobError(report["problem"])
        if report["short"] and not accept_cost:
            raise CostRefused(f"{report['problem']}. Ask the user, then call again with accept_cost=true to start it all the same")
        return report

    def submit(self, analysis: Analysis, *, arguments: dict, memory_class: str, estimate: Estimate, accept_cost: bool = False,
               engine: str | None = None, link: str | None = None, link_digest: str | None = None, plan: dict | None = None,
               memory_why: str = "", need: MemoryNeed | None = None, extra: dict | None = None) -> dict:
        """Queue a job and give its record (the queue starts it when its class fits).

        Raises
        ------
        CostRefused
            :meth:`check_cost`'s refusal, or :meth:`check_memory`'s.
        JobError
            A memory class the budget cannot hold, a run estimated over its class's limit, or an unknown class.
        """
        if memory_class not in MEMORY_GB:
            raise JobError(f"no memory class {memory_class!r}; the classes are {sorted(MEMORY_GB)}")
        need = need or MemoryNeed()
        self.check_memory(memory_class, need, accept_cost)
        self.check_cost(estimate, accept_cost)
        now = time.time()
        job = _JOB_ID + secrets.token_hex(8)
        folder = self.folder / job
        folder.mkdir()
        rec = {"format": JOB_FORMAT, "job": job, "analysis": analysis.name, "title": analysis.title, "engine": engine, "link": link,
               "link_digest": link_digest, "arguments": arguments, "plan": plan or {}, "memory_class": memory_class,
               "memory_why": memory_why, "memory_gb": MEMORY_GB[memory_class], "memory": need.as_json(),
               "estimate": estimate.as_json(),
               "accept_cost": bool(accept_cost), "state": "queued", "server": self.token, "workers": int(self.settings.processes),
               "queued_t": now, "queued_at": _iso(now), "started_t": None, "started_at": None, "ended_t": None, "ended_at": None,
               "pid": None, "seconds": None, "peak_memory_gb": None, "error": "", "result": None, **(extra or {})}
        with self._lock:
            self._put(rec)
            self._analyses[job] = analysis
        return rec

    # running ----------------------------------------------------------------
    def start(self) -> None:
        """Start the thread that starts and ends jobs (:meth:`pump` every :data:`POLL_S`)."""
        if self._thread is None:
            self._thread = threading.Thread(target=self._loop, name="linkelf-mcp-jobs", daemon=True)
            self._thread.start()

    def _loop(self) -> None:
        while not self._stop.wait(POLL_S):
            try:
                self.pump()
            except Exception as e:                                                  # noqa: BLE001  keep serving; say it on stderr
                print(f"linkelf-mcp: the job queue: {type(e).__name__}: {e}", file=sys.stderr)

    def pump(self) -> None:
        """End the jobs whose workers have ended, and start the queued jobs that fit (module notes)."""
        with self._lock:
            if self.closed:
                return
            self._bound_memory()
            self._reap()
            self._start_fitting()
            if time.monotonic() - self._last_scan > 5.0:
                self._last_scan = time.monotonic()
                self._recover()

    def _bound_memory(self) -> None:
        """Stop a running job whose worker and the processes it started hold more memory together than its class is taken to hold
        (module notes), and mark it failed with what it held: the budget holds only if each job keeps to its class."""
        if time.monotonic() - self._last_memory < MEMORY_CHECK_S:
            return
        self._last_memory = time.monotonic()
        running = [r for r in self._running() if r.get("pid")]
        if not running:
            return
        sizes, self._free = group_memory_gb(), available_memory_gb()
        for rec in running:
            held, limit = sizes.get(int(rec["pid"]), 0.0), float(rec["memory_gb"])
            self._held[rec["job"]] = max(held, self._held.get(rec["job"], 0.0))
            if held <= limit:
                continue
            kill_group(int(rec["pid"]))
            p = self._procs.pop(rec["job"], None)
            if p is not None:
                p.join(timeout=STOP_WAIT_S)
            _wait_group(int(rec["pid"]))
            now = time.time()
            self._held.pop(rec["job"], None)
            rec.update(state="failed", ended_t=now, ended_at=_iso(now), seconds=now - (rec.get("started_t") or now),
                       peak_memory_gb=round(held, 3),
                       error=f"stopped: its worker and the processes it started held {held:.2f} GB, more than a {rec['memory_class']} "
                             f"job's {limit:g} GB, which the queue's memory budget counts on; this run does not fit its class" + self._memory_words(rec))
            self._put(rec)

    def _memory_words(self, rec: dict, held: float | None = None, lead: str = "What to change") -> str:
        """What the message of a job that failed for its memory ends on: what it held of its limit (``held`` given), its estimate, what the
        machine had free when the queue last looked, and what to change."""
        memory, said = rec.get("memory") or {}, []
        if held:
            said.append(f"it had held {held:.2f} GB of a {rec['memory_class']} job's {rec['memory_gb']:g} GB")
        if memory.get("estimate_gb") is not None:
            said.append(f"it was estimated at {memory['estimate_gb']:.3g} GB")
        if self._free is not None:
            said.append(f"the machine had {self._free:.3g} GB free")
        return ("; " + ", ".join(said) if said else "") + f". {lead}: {memory.get('advice') or ANY_ADVICE}"

    def _running(self) -> list[dict]:
        return [r for r in self.records() if r["state"] == "running" and r.get("server") == self.token]

    def _start_fitting(self) -> None:
        running = self._running()
        used = sum(MEMORY_GB[r["memory_class"]] for r in running)
        heavy = sum(r["memory_class"] == "heavy" for r in running)
        light = len(running) - heavy
        heavy_waits_for_memory = False
        for rec in self.records():
            if rec["state"] != "queued" or rec.get("server") != self.token:
                continue
            cls = rec["memory_class"]
            fits = used + MEMORY_GB[cls] <= self.settings.memory_gb + 1e-9
            if cls == "heavy":
                if heavy or not fits:
                    heavy_waits_for_memory = heavy_waits_for_memory or not heavy
                    continue
            else:
                if light >= self.settings.max_light or not fits or heavy_waits_for_memory:
                    continue
            if self._launch(rec):
                used += MEMORY_GB[cls]
                heavy += cls == "heavy"
                light += cls == "light"

    def _launch(self, rec: dict) -> bool:
        analysis = self._analyses.get(rec["job"])
        if analysis is None:
            rec.update(state="failed", error="the server that queued it no longer knows its analysis", ended_t=time.time())
            rec["ended_at"] = _iso(rec["ended_t"])
            self._put(rec)
            return False
        ctx = multiprocessing.get_context("spawn")
        p = ctx.Process(target=_worker_main, name=f"linkelf-{rec['job']}",
                        args=(str(self.folder / rec["job"]), analysis, str(self.workspace.root),
                              tuple(str(a) for a in self.workspace.allowed), int(rec["workers"])))
        p.start()
        now = time.time()
        rec.update(state="running", pid=p.pid, started_t=now, started_at=_iso(now))
        self._put(rec)
        self._procs[rec["job"]] = p
        return True

    def _reap(self) -> None:
        for job, p in list(self._procs.items()):
            if p.is_alive():
                continue
            p.join(timeout=1.0)
            del self._procs[job]
            rec = _read_json(self.folder / job / "job.json")
            if rec is None or rec["state"] in _ENDED:
                continue                                       # cancelled (its record says so), or its folder removed
            self._end(rec, p.exitcode)

    def _end(self, rec: dict, exitcode=None, reason: str = "") -> None:
        """Fold a job's outcome into its record: finished or failed (with ``reason`` when the worker left none)."""
        folder = self.folder / rec["job"]
        outcome = _read_json(folder / "outcome.json")
        now, held = time.time(), self._held.pop(rec["job"], None)
        if outcome is not None:
            rec.update(state=outcome["state"], error=outcome.get("error", ""), seconds=outcome.get("seconds"),
                       peak_memory_gb=outcome.get("peak_memory_gb"), ended_t=outcome.get("ended", now))
            if outcome.get("out_of_memory"):
                rec["error"] = f"out of memory: {rec['error']}" + self._memory_words(rec, rec["peak_memory_gb"] or held)
            if reason and outcome["state"] == "finished":
                rec["note"] = f"{reason}; its worker had finished, so its result is kept"
        else:
            rec.update(state="failed", ended_t=now, peak_memory_gb=None if not held else round(held, 3), error=reason or (
                f"the worker ended (exit code {exitcode}) without writing its outcome: it was stopped from outside, or ran out of "
                "memory; its log is worker.log in the job's folder" + self._memory_words(rec, held, "If it was memory")))
            if rec.get("started_t"):
                rec["seconds"] = now - rec["started_t"]
        rec["ended_at"] = _iso(rec["ended_t"])
        if rec["state"] == "finished":
            rec["result"] = "result.json" if (folder / "result.json").exists() else None
            self._timing(rec)
        self._put(rec)
        self._cap(keep=rec["job"])

    def _timing(self, rec: dict) -> None:
        est = rec.get("estimate") or {}
        if not est.get("key") or rec.get("seconds") is None:
            return
        line = {"key": est["key"], "units": est.get("units", 1.0), "seconds": rec["seconds"], "peak_memory_gb": rec.get("peak_memory_gb"),
                "at": rec.get("ended_at")}
        with open(self.workspace.root / "timings.jsonl", "a", encoding="ascii", newline="\n") as f:
            f.write(json.dumps(line, allow_nan=False) + "\n")

    def measured(self, key: str, last: int = 5) -> list[tuple[float, float]]:
        """``(units, seconds)`` of the last ``last`` finished jobs of ``key`` on this machine (``timings.jsonl``)."""
        path = self.workspace.root / "timings.jsonl"
        if not path.exists():
            return []
        rows = []
        for line in path.read_text(encoding="ascii").splitlines():
            with contextlib.suppress(json.JSONDecodeError, KeyError, TypeError):
                r = json.loads(line)
                if r["key"] == key and r["seconds"] is not None:
                    rows.append((float(r["units"]), float(r["seconds"])))
        return rows[-last:]

    def measured_memory(self, key: str, last: int = 5) -> tuple[float, int] | None:
        """``(GB, runs)``: the most memory the last ``last`` finished jobs of ``key`` held on this machine, or None."""
        path = self.workspace.root / "timings.jsonl"
        if not key or not path.exists():
            return None
        rows = []
        for line in path.read_text(encoding="ascii").splitlines():
            with contextlib.suppress(json.JSONDecodeError, KeyError, TypeError):
                r = json.loads(line)
                if r["key"] == key and r["peak_memory_gb"] is not None:
                    rows.append(float(r["peak_memory_gb"]))
        return (max(rows[-last:]), len(rows[-last:])) if rows else None

    def measured_rate(self, key: str) -> tuple[float, int] | None:
        """``(seconds per unit, runs)``: the median over :meth:`measured`, or None."""
        rows = [s / u for u, s in self.measured(key) if u > 0]
        return (statistics.median(rows), len(rows)) if rows else None

    # the size cap -----------------------------------------------------------
    def _cap(self, keep: str) -> None:
        cap = self.settings.results_gb * 2**30
        if _size(self.folder) <= cap:
            return
        ended = sorted((r for r in self.records() if r["state"] in _ENDED and r["job"] != keep), key=lambda r: r.get("ended_t") or 0.0)
        for r in ended:
            if _size(self.folder) <= cap:
                break
            shutil.rmtree(self.folder / r["job"], ignore_errors=True)
            with open(self.folder / "removed.jsonl", "a", encoding="ascii", newline="\n") as f:
                f.write(json.dumps({"job": r["job"], "at": _iso(time.time()),
                                    "why": f"the results' size cap of {self.settings.results_gb:g} GB removes the oldest first"}) + "\n")

    # cancel -----------------------------------------------------------------
    def cancel(self, job: str) -> dict:
        """Stop ``job``: a queued one is not started, a running one's worker and every process it started are stopped (module notes).

        Returns
        -------
        dict
            ``{"job", "was", "state", "stopped"}``: its state before, after, and what was stopped, in words.

        Raises
        ------
        UnknownJob
        JobError
            A job that has already ended, or a worker that did not go.
        """
        with self._lock:
            rec = self.get(job)
            was = rec["state"]
            if was in _ENDED:
                raise JobError(f"{job} has already ended ({was}); nothing to cancel")
            stopped = "it had not started"
            if was == "running":
                pid = int(rec["pid"])
                kill_group(pid)
                p = self._procs.pop(job, None)
                if p is not None:
                    p.join(timeout=STOP_WAIT_S)
                if not _wait_group(pid):
                    raise JobError(f"{job}'s worker (process {pid}) or a process it started is still there after {STOP_WAIT_S:g} s")
                stopped = f"its worker (process {pid}) and every process it started (its process group): none is left"
            now = time.time()
            rec.update(state="cancelled", ended_t=now, ended_at=_iso(now), error="cancelled when asked (cancel_job)")
            if rec.get("started_t"):
                rec["seconds"] = now - rec["started_t"]
            self._put(rec)
            return {"job": job, "was": was, "state": "cancelled", "stopped": stopped}

    # restart and stop -------------------------------------------------------
    def _recover(self) -> list[str]:
        """Mark failed, with the reason, the queued and running jobs of a server that no longer runs (module notes)."""
        done = []
        for rec in self.records():
            if rec["state"] not in ("queued", "running") or rec.get("server") == self.token:
                continue
            if not _free(self.folder / ".servers" / f"{rec.get('server')}.lock"):
                continue                                       # its server still runs: its jobs are its own
            if rec["state"] == "queued":
                now = time.time()
                rec.update(state="failed", ended_t=now, ended_at=_iso(now),
                           error="interrupted: the server that queued it stopped before it started; run it again")
                self._put(rec)
            else:
                folder = self.folder / rec["job"]
                reason = "interrupted: the server that ran it stopped while it ran (a restart, or its client closed it)"
                if rec.get("pid") and not _free(folder / "lock"):
                    kill_group(int(rec["pid"]))
                    _wait_group(int(rec["pid"]))
                    reason += "; its worker, still running, was stopped when the server started again"
                self._end(rec, reason=reason + "; run it again")
            done.append(rec["job"])
        return done

    def shutdown(self, reason: str = "the server stopped") -> None:
        """Stop the thread, stop this server's running jobs and mark them and its queued ones failed with ``reason``."""
        with self._lock:
            if self.closed:
                return
            self.closed = True
            self._stop.set()
            for rec in self.records():
                if rec.get("server") != self.token or rec["state"] not in ("queued", "running"):
                    continue
                now = time.time()
                if rec["state"] == "running":
                    kill_group(int(rec["pid"]))
                    p = self._procs.pop(rec["job"], None)
                    if p is not None:
                        p.join(timeout=STOP_WAIT_S)
                    _wait_group(int(rec["pid"]))
                    if (self.folder / rec["job"] / "outcome.json").exists():
                        self._end(rec, reason=f"{reason} as it ended")
                        continue
                    rec.update(state="failed", error=f"interrupted: {reason} while it ran; run it again")
                    rec["seconds"] = now - (rec.get("started_t") or now)
                else:
                    rec.update(state="failed", error=f"interrupted: {reason} before it started; run it again")
                rec.update(ended_t=now, ended_at=_iso(now))
                self._put(rec)
            with contextlib.suppress(OSError):
                os.close(self._server_lock)
        with contextlib.suppress(ValueError):
            atexit.unregister(self.shutdown)
        with _QUEUES_LOCK:
            if _QUEUES.get(str(self.workspace.root)) is self:
                del _QUEUES[str(self.workspace.root)]

    # reading ----------------------------------------------------------------
    def status(self, job: str) -> dict:
        """``job``'s record with its phase, its elapsed time against its estimate, and the jobs ahead of a queued one."""
        rec = self.get(job)
        phase = _read_json(self.folder / job / "phase.json") or {}
        now = time.time()
        start, end = rec.get("started_t"), rec.get("ended_t")
        elapsed = None if start is None else (end or now) - start
        ahead = 0
        if rec["state"] == "queued":
            ahead = sum(1 for r in self.records() if r["state"] in ("queued", "running") and (r.get("queued_t") or 0) < rec["queued_t"])
        if rec["state"] == "running" and self._held.get(job):
            rec = {**rec, "peak_memory_gb": round(self._held[job], 3)}                     # the most the queue has read so far
        return {**rec, "phase": phase.get("phase", "") if rec["state"] == "running" else
                ("waiting for its memory class to fit" if rec["state"] == "queued" else rec["state"]),
                "elapsed_s": elapsed, "ahead": ahead}

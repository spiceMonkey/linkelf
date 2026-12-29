"""Durable handles: links by their content, channels by their files.

The protocol keeps no session (revision 2026-07-28), so whatever the server holds between two calls is a handle the assistant passes
back. A Python link cannot travel as JSON, so the server keeps it on disk, in a workspace folder, and the handle survives a reconnect
and a restart of the server.

**A link's handle** is ``link-`` and the first 24 hexadecimal digits of the SHA-256 of its record's canonical JSON. The record holds:

- ``link``: :meth:`Link.to_spec <linkelf.blocks.link.Link.to_spec>`, everything :meth:`Link.from_spec
  <linkelf.blocks.link.Link.from_spec>` needs to build the link again (its blocks with their settings, its paths, its routes and
  adapters, and its ``edits``, which say whether it is still the link its profile describes);
- ``profile``: which profile configures it, by family and name, with what the profile was made from: a standard's config sheet (its
  path and SHA-256) and whether its values are the sheet's or the clause's table, or a design's values given in place of its own
  (its overrides); None for a link of blocks alone;
- ``base``: how the link was first made (a standard's reference link on a channel, a design's builder with its options, or blocks
  given one by one), which a swap of the channel or of the profile makes again;
- ``files``: every file the link reads when it is built again, each with its SHA-256, so a file that changed since is found
  (:class:`FileChanged`) rather than read silently.

What the record leaves out is what does not change the link: the edits that led to it (kept beside it as its ``history``, not hashed,
so the same link reached two ways has one handle) and any summary the tools give.

**The canonical form** (:func:`canonical_json`) is JSON with every object's keys sorted, no spaces, ASCII only, and no NaN or
infinity (a spec writes those as tagged text). A float is written by Python's ``repr``, the shortest decimal that reads back to the
same binary64 value, so one value has one spelling on every platform and in every process, and a value that differs in its last bit
has another. Lists keep their order: a spec's lists are ordered data (the blocks in the order a run numbers their noise streams, the
path from transmitter to receiver). The same record therefore gives the same handle in any process and after any restart, and a link
that differs by one setting gives another.

**A channel's handle** is ``chan-`` and the same digest of its files: each one's role (through, far-end or near-end crosstalk), its
path and its SHA-256. Nothing is copied: a link made from it reads the files where they are.

**Paths.** The server reads only inside the folders it was started with (:class:`Workspace`, ``--allow``); a path is resolved first,
symbolic links and ``..`` included, and refused when what it points to is outside them (:class:`PathRefused`). A link built again
from its record is held to the same rule, so a workspace kept from a session with other folders cannot widen what is read. The
server writes only inside its workspace, and refuses a workspace folder that is a link out of it.

**The guard.** A tool names files directly (a channel's, a sheet) and through what it builds: a block named by its type may read a
file its fields name (a ``TouchstoneNetwork``'s ``path``, a CTLE's ``sparams``). So while a tool runs (:meth:`Workspace.guard`),
every file the process opens is held to the same folders by an audit hook of Python's (:func:`sys.addaudithook`): a read inside the
allowed folders, the workspace, the package or the Python installation that runs it, a write inside the workspace, Python's own
bytecode cache for a module a tool imports, and nothing else, whatever code opens it; and the network is refused. A file a link reads when it is built again from its spec is found the same
way and recorded with its digest, whether its block holds its path as a path or as text.

Examples
--------
>>> canonical_json({"b": 1.0, "a": [0.1, 2]})
'{"a":[0.1,2],"b":1.0}'
>>> digest({"a": [0.1, 2], "b": 1.0}) == digest({"b": 1.0, "a": [0.1, 2]})
True
"""

from __future__ import annotations

import contextlib
import contextvars
import hashlib
import json
import os
import re
import site
import sys
import threading
import time
from pathlib import Path
from typing import Callable, Iterable

__all__ = ["RECORD_FORMAT", "HANDLE_DIGITS", "StoreError", "UnknownHandle", "PathRefused", "NetworkRefused", "FileChanged",
           "canonical_json", "digest", "file_sha256", "default_workspace", "spec_paths", "Workspace"]

#: the version of a stored record's layout; a record of another is refused with a word on what to do
RECORD_FORMAT = 1
#: hexadecimal digits of the SHA-256 a handle keeps (96 bits)
HANDLE_DIGITS = 24

_LINK = re.compile(rf"^link-[0-9a-f]{{{HANDLE_DIGITS}}}$")
_CHANNEL = re.compile(rf"^chan-[0-9a-f]{{{HANDLE_DIGITS}}}$")
_PACKAGE = Path(__file__).resolve().parents[1]                    # linkelf itself: its own data files are always readable
_WINDOWS = os.name == "nt"
_SHARED_WAIT_S = 5.0                                             # how long a file another process holds open is tried again


class StoreError(Exception):
    """What the store refuses; the message says what to do instead."""


class UnknownHandle(StoreError):
    """A handle this workspace does not hold, or one that is not a handle."""


class PathRefused(StoreError):
    """A path outside the folders the server may read, or a write outside its workspace."""


class FileChanged(StoreError):
    """A file a link or a channel reads is not the file it was made from."""


class NetworkRefused(StoreError):
    """A tool reached for the network, which the server never does."""


# ------------------------------------------------------------------ the guard (module notes)

_GUARD: contextvars.ContextVar = contextvars.ContextVar("linkelf_mcp_guard", default=None)
_PROCESS: list = []                                            # a job's worker process: its guard, for every thread of it
_HOOK = threading.Lock()
_HOOKED: list = []
_WRITE = os.O_WRONLY | os.O_RDWR | os.O_APPEND | os.O_CREAT | os.O_TRUNC
_BYTECODE = re.compile(r"\.pyc(\.\d+)?$")                      # a module's bytecode, or the temporary file Python writes it through
_NETWORK = frozenset({"socket.connect", "socket.getaddrinfo", "socket.gethostbyname", "socket.gethostbyaddr", "socket.sendto",
                      "socket.sendmsg", "urllib.Request"})


def _python_dirs() -> tuple[Path, ...]:
    """The Python installation that runs the server: its prefixes and site-packages, resolved."""
    dirs = {sys.prefix, sys.base_prefix, sys.exec_prefix, sys.base_exec_prefix, *site.getsitepackages()}
    with contextlib.suppress(AttributeError):
        dirs.add(site.getusersitepackages())
    return tuple(sorted({Path(d).resolve() for d in dirs if d}))


class _Watch:
    """What one tool call may open, and the allowed folders' files it read."""

    def __init__(self, ws: "Workspace"):
        self.ws = ws
        self.read: list[Path] = []

    def open(self, args) -> None:
        path, mode, flags = (tuple(args) + (None, None))[:3]
        if not isinstance(path, (str, bytes, os.PathLike)):
            return                                            # a file descriptor: opened before, held to this when it was
        p = Path(os.fsdecode(path))
        real = (p if p.is_absolute() else Path.cwd() / p).resolve()
        writing = bool(flags & _WRITE) if isinstance(flags, int) else any(c in str(mode or "") for c in "wax+")
        if self._bytecode(real):
            return                                            # Python's bytecode cache, for a module a tool imports
        if writing:
            if not real.is_relative_to(self.ws.root):
                raise PathRefused(f"a tool tried to write {real}, outside the workspace {self.ws.root}: the server writes only there")
            return
        if any(real.is_relative_to(a) for a in self.ws.allowed):
            self.read.append(real)
            return
        if real == Path(os.devnull) or real.is_relative_to(self.ws.root) or self._code(real):
            return
        raise PathRefused(f"a tool tried to read {real}, outside the folders this server may read; they are {self.ws._where()}")

    def _code(self, real: Path) -> bool:
        """Inside the package or the Python installation that runs the server."""
        return real.is_relative_to(_PACKAGE) or any(real.is_relative_to(d) for d in self.ws._python)

    def _bytecode(self, real: Path) -> bool:
        """A module's compiled bytecode (or the temporary file Python writes it through): in a ``__pycache__`` of the code, or under
        Python's ``pycache_prefix`` when one is set."""
        if not _BYTECODE.search(real.name):
            return False
        prefix = sys.pycache_prefix
        return (real.parent.name == "__pycache__" and self._code(real)) or bool(prefix and real.is_relative_to(Path(prefix).resolve()))


def _audit(event: str, args) -> None:
    watch = _GUARD.get()
    if watch is None:
        if not _PROCESS:
            return
        watch = _PROCESS[0]
    if event == "open":
        watch.open(args)
    elif event in _NETWORK:
        raise NetworkRefused(f"a tool reached for the network ({event}): the server never does")


def _install_hook() -> None:
    with _HOOK:
        if not _HOOKED:
            sys.addaudithook(_audit)
            _HOOKED.append(True)


def canonical_json(value) -> str:
    """The canonical JSON of a record: keys sorted, no spaces, ASCII, floats by ``repr`` (module notes).

    Raises
    ------
    ValueError
        A NaN or an infinity, which JSON lacks (a spec writes them as tagged text).
    TypeError
        A value that is not JSON: a record holds only dicts, lists, strings, numbers, booleans and None.
    """
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def digest(value) -> str:
    """The SHA-256 of :func:`canonical_json`, in hexadecimal."""
    return hashlib.sha256(canonical_json(value).encode("ascii")).hexdigest()


def file_sha256(path: str | Path) -> str:
    """The SHA-256 of a file's bytes, in hexadecimal."""
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def default_workspace() -> Path:
    """The per-user folder the server keeps its records in when it is given none.

    ``~/Library/Application Support/linkelf-mcp`` on macOS, ``%LOCALAPPDATA%\\linkelf-mcp`` on Windows, and
    ``$XDG_DATA_HOME/linkelf-mcp`` (default ``~/.local/share/linkelf-mcp``) elsewhere.
    """
    home = Path.home()
    if sys.platform == "darwin":
        return home / "Library" / "Application Support" / "linkelf-mcp"
    if sys.platform.startswith("win"):
        base = os.environ.get("LOCALAPPDATA")
        return (Path(base) if base else home / "AppData" / "Local") / "linkelf-mcp"
    base = os.environ.get("XDG_DATA_HOME")
    return (Path(base) if base else home / ".local" / "share") / "linkelf-mcp"


def spec_paths(value) -> list[str]:
    """Every path a link spec holds (its ``{"__path__": ...}`` entries), each once, sorted.

    Examples
    --------
    >>> spec_paths({"blocks": [{"fields": {"file": {"__path__": "/x/a.s4p"}}}, {"__path__": "/x/a.s4p"}]})
    ['/x/a.s4p']
    """
    found: set[str] = set()

    def walk(x):
        if isinstance(x, dict):
            if set(x) == {"__path__"} and isinstance(x["__path__"], str):
                found.add(x["__path__"])
                return
            for v in x.values():
                walk(v)
        elif isinstance(x, list):
            for v in x:
                walk(v)

    walk(value)
    return sorted(found)


def _shared(action: Callable):
    """What ``action`` returns: a read or a replacement of a file that another process or thread may hold open at that moment.

    Windows refuses to replace a file while anyone has it open, and to open one that is being replaced (``PermissionError``); each
    lasts as long as a small file takes to read. There the action is tried again until it passes, for :data:`_SHARED_WAIT_S` seconds
    at most, and the last refusal is raised. Elsewhere neither is refused, and a ``PermissionError`` is raised at once.
    """
    until = time.monotonic() + _SHARED_WAIT_S
    while True:
        try:
            return action()
        except PermissionError:
            if not _WINDOWS or time.monotonic() >= until:
                raise
        time.sleep(0.005)


class Workspace:
    """Where the server keeps its records, and the folders it may read.

    Parameters
    ----------
    root : str or Path, optional
        The workspace folder, made if absent. Default :func:`default_workspace`.
    allow : iterable of str or Path
        The folders a tool may read files from (channel files, config sheets), each an existing folder. None by default: a tool that
        reads a file then refuses, saying how to start the server with one.

    Raises
    ------
    ValueError
        An allowed folder that does not exist or is not a folder.

    Examples
    --------
    >>> import tempfile
    >>> with tempfile.TemporaryDirectory() as d:
    ...     ws = Workspace(Path(d) / "ws")
    ...     h = ws.put("links", {"format": RECORD_FORMAT, "x": 1.5})
    ...     h == ws.put("links", {"x": 1.5, "format": RECORD_FORMAT}), ws.get("links", h)["record"]["x"]
    (True, 1.5)
    """

    def __init__(self, root: str | Path | None = None, allow: Iterable[str | Path] = ()):
        root = default_workspace() if root is None else Path(root).expanduser()
        root.mkdir(parents=True, exist_ok=True)
        self.root = root.resolve()
        allowed = []
        for a in allow:
            p = Path(a).expanduser()
            if not p.is_dir():
                raise ValueError(f"--allow {a}: no such folder")
            allowed.append(p.resolve())
        self.allowed = tuple(dict.fromkeys(allowed))
        self._python = _python_dirs()

    @contextlib.contextmanager
    def guard(self):
        """While inside, every file this thread opens is held to the folders (module notes), and the network is refused; gives the
        list that the allowed folders' files read are added to.

        Raises
        ------
        PathRefused, NetworkRefused
            From the ``open`` or the call that reached outside, inside the block.
        """
        _install_hook()
        watch = _Watch(self)
        token = _GUARD.set(watch)
        try:
            yield watch.read
        finally:
            _GUARD.reset(token)

    @contextlib.contextmanager
    def guard_process(self):
        """As :meth:`guard`, for every thread of this process while inside: what a job's worker process installs before it builds
        its link (:mod:`~linkelf.mcp_server.jobs`), since a worker is a process of its own and inherits no hook from the server's.

        Raises
        ------
        PathRefused, NetworkRefused
            As :meth:`guard`.
        """
        _install_hook()
        watch = _Watch(self)
        _PROCESS[:] = [watch]
        try:
            yield watch.read
        finally:
            _PROCESS.clear()

    # reading files
    def _inside(self, real: Path) -> bool:
        return real.is_relative_to(_PACKAGE) or any(real.is_relative_to(a) for a in self.allowed)

    def _where(self) -> str:
        if not self.allowed:
            return "none: start the server with --allow <folder> for each folder it may read"
        return ", ".join(str(a) for a in self.allowed)

    def readable(self, path: str | Path, what: str = "file") -> Path:
        """``path`` resolved, when it is an existing file inside an allowed folder.

        Parameters
        ----------
        path : str or Path
            An absolute path (``~`` is the user's home).
        what : str
            What the file is, for the message.

        Raises
        ------
        PathRefused
            A relative path, a path that resolves (symbolic links and ``..`` first) outside every allowed folder, a missing file, or
            a folder.
        """
        p = Path(path).expanduser()
        if not p.is_absolute():
            raise PathRefused(f"the {what} {path!r} is a relative path: give it whole, from the root of the disk")
        try:
            real = p.resolve(strict=True)
        except (FileNotFoundError, NotADirectoryError):
            raise PathRefused(f"the {what} {path} does not exist") from None
        except (OSError, RuntimeError) as e:                  # a loop of symbolic links
            raise PathRefused(f"the {what} {path} cannot be resolved: {e}") from None
        if not self._inside(real):
            via = "" if real == p else f" (it resolves to {real})"
            raise PathRefused(f"the {what} {path}{via} is outside the folders this server may read; they are {self._where()}")
        if not real.is_file():
            raise PathRefused(f"the {what} {path} is not a file")
        return real

    def checked_files(self, files: Iterable[dict]) -> None:
        """Hold each ``{"path", "sha256"}`` to the allowed folders and to its digest; a file that is a design's device table says so
        (``"what": "device table"``), for what to do once it has changed.

        Raises
        ------
        PathRefused
            As :meth:`readable`.
        FileChanged
            A file whose bytes are no longer those it was recorded with.
        """
        for f in files:
            real = self.readable(f["path"])
            if file_sha256(real) != f["sha256"]:
                if f.get("what") == "device table":
                    raise FileChanged(f"{f['path']}, a design's device table, changed since it was recorded: make the link again with "
                                      "create_link and the same design_values, which reads the table as it is now, or put the recorded "
                                      "table back")
                raise FileChanged(f"{f['path']} changed since it was recorded: load it again (load_channel, or create_link with "
                                  "the sheet) and make the link again")

    # records
    def _folder(self, kind: str) -> Path:
        if kind not in ("links", "channels"):
            raise ValueError(f"no record kind {kind!r}")
        folder = self.root / kind
        folder.mkdir(exist_ok=True)
        if folder.resolve() != folder:
            raise PathRefused(f"{folder} is a link out of the workspace {self.root}: the server writes only inside it")
        return folder

    @staticmethod
    def handle(kind: str, record: dict) -> str:
        """The handle of ``record``: ``link-`` or ``chan-`` and :data:`HANDLE_DIGITS` digits of its :func:`digest`."""
        return ("link-" if kind == "links" else "chan-") + digest(record)[:HANDLE_DIGITS]

    def put(self, kind: str, record: dict, **beside) -> str:
        """Keep ``record`` (``kind`` ``"links"`` or ``"channels"``) and give its handle; a record already kept is left as it is.

        Parameters
        ----------
        kind : {"links", "channels"}
        record : dict
            Plain JSON; its :func:`digest` is the handle.
        **beside
            Kept with the record, outside its digest (a link's ``history``, a channel's ``summary``): what the first record of a
            handle was kept with stays.
        """
        h = self.handle(kind, record)
        folder = self._folder(kind)
        target = folder / f"{h}.json"
        if target.exists():
            return h
        tmp = folder / f".{h}.{os.getpid()}.tmp"
        tmp.write_text(json.dumps({"handle": h, "record": record, **beside}, ensure_ascii=True, allow_nan=False),
                       encoding="ascii", newline="\n")
        _shared(lambda: os.replace(tmp, target))
        return h

    def get(self, kind: str, handle: str) -> dict:
        """What :meth:`put` kept under ``handle``: ``{"handle", "record", ...}``.

        Raises
        ------
        UnknownHandle
            Not a handle of this kind, or one this workspace does not hold, or a kept record that no longer matches its handle.
        """
        pattern, tool = (_LINK, "create_link") if kind == "links" else (_CHANNEL, "load_channel")
        noun = "link" if kind == "links" else "channel"
        if not isinstance(handle, str) or not pattern.fullmatch(handle):
            raise UnknownHandle(f"{handle!r} is not a {noun} handle (they read {'link' if kind == 'links' else 'chan'}-<24 hex "
                                f"digits>): make the {noun} with {tool}")
        path = self._folder(kind) / f"{handle}.json"
        if not path.is_file():
            raise UnknownHandle(f"this workspace ({self.root}) holds no {noun} {handle}: a handle of another workspace, or of one "
                                f"since cleared, is unknown here; make the {noun} again with {tool}")
        kept = json.loads(path.read_text(encoding="ascii"))
        record = kept.get("record")
        if not isinstance(record, dict) or self.handle(kind, record) != handle:
            raise UnknownHandle(f"the record of {handle} no longer matches its handle (changed on disk): make the {noun} again "
                                f"with {tool}")
        if record.get("format") != RECORD_FORMAT:
            raise UnknownHandle(f"{handle} was kept in record format {record.get('format')!r}; this server reads "
                                f"{RECORD_FORMAT}: make the {noun} again with {tool}")
        return kept

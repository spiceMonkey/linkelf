"""The package's warnings: their base class, and how a terminal shows them.

Every warning LinkElf raises through Python's :mod:`warnings` is a :class:`LinkElfWarning`, so one filter reaches them all::

    import warnings
    from linkelf.warn import LinkElfWarning

    warnings.simplefilter("error", LinkElfWarning)        # stop at the first one
    warnings.simplefilter("ignore", LinkElfWarning)       # or hear none

On a terminal they are printed **bold and in amber**, so that they stand out from a run's other output; every other warning is
printed as Python prints it. ``import linkelf`` sets this up (:func:`enable_warning_style`): a thin wrapper around
:func:`warnings.showwarning`, the hook Python documents for this. The wrapper writes nothing itself. For a
:class:`LinkElfWarning` bound for a stream that takes colour it hands the hook it wrapped a stand-in for the stream, which adds
the colour to what is written; for anything else it hands on exactly what it was given. So the text, the filters, ``-W``,
:func:`warnings.catch_warnings`, ``pytest.warns`` and a notebook's capture work as before, and so does a
:func:`warnings.formatwarning` of one's own. A :func:`warnings.showwarning` of one's own is left in charge of every warning,
LinkElf's too: one set before ``import linkelf`` is wrapped and always called with what it would have been given, and one set
after replaces the wrapper, as Python has it.

Colour is used when the stream is a terminal, and plain text otherwise (a pipe, a file, a notebook). The environment decides
first, in this order:

- ``LINKELF_COLOR=0`` (or ``false``, ``no``, ``off``, ``never``): never; ``LINKELF_COLOR=1`` (or ``true``, ``yes``, ``on``,
  ``always``): always, whatever the stream;
- ``NO_COLOR`` set to anything but an empty text: never (https://no-color.org);
- ``FORCE_COLOR`` set to anything but an empty text, ``0`` or ``false``: always;
- ``TERM=dumb``: never;
- then the stream: a terminal, and on Windows a console with virtual-terminal processing on (one without it gets plain text;
  the console's mode is read, never changed).

:func:`disable_warning_style` turns the styling off for the process and :func:`enable_warning_style` turns it on again.

Not every warning of a run is a Python warning: what a run left out, or where a model does not hold, is said in the result's
``provenance.warnings``, a tuple of texts, and nothing prints those unless one's own code does. :func:`style_warning` gives a
text the same look::

    import sys
    from linkelf.warn import style_warning

    for text in result.provenance.warnings:
        print(style_warning(f"warning: {text}"), file=sys.stderr)

Two limits, both Python's own for a replaced :func:`warnings.showwarning`: while the wrapper is in place a ``ResourceWarning``
is shown without the line on where its object was allocated (``tracemalloc``), and a :func:`warnings.catch_warnings` block that
``import linkelf`` runs inside takes the wrapper off again when it ends (call :func:`enable_warning_style` after it).
"""

from __future__ import annotations

import os
import sys
import warnings

__all__ = ["LinkElfWarning", "LinkElfRuntimeWarning", "LevelDoubleCountWarning", "NotFromCircuitWarning", "TableRangeWarning",
           "enable_warning_style", "disable_warning_style", "style_warning"]


try:
    LinkElfWarning                  # kept when the module is reloaded, so that the classes derived from it stay its subclasses
except NameError:
    class LinkElfWarning(UserWarning):
        """The base class of every warning LinkElf raises: filter on it to reach them all, and see the module's
        notes for how a terminal shows them.

        A :class:`UserWarning`, so a filter on that still matches. The package's own classes derive from it
        (:class:`~linkelf.blocks.transmitter.JitterDoubleCountWarning`,
        :class:`~linkelf.core.noise.declarations.NoiseDeclarationWarning`,
        :class:`~linkelf.core.analysis.optical.tdecq.TdecqNotConvergedWarning`,
        :class:`~linkelf.system.compliance.ComplianceInputWarning`,
        :class:`~linkelf.system.rx_interference.UnprofiledDeviceWarning`, :class:`~linkelf.blocks.paths.PulseSpanWarning`,
        :class:`~linkelf.engines.statistical.walk.EdgeJitterSlopeWarning`,
        :class:`~linkelf.blocks.noise.BlockNoiseNotTakenWarning`,
        :class:`~linkelf.core.signal.optical.depletion.PhaseTableRangeWarning`,
        :class:`~linkelf.core.noise.pll.PllModelWarning`, :class:`~linkelf.core.noise.jitter.JitterNotTakenWarning`,
        :class:`~linkelf.core.noise.jitter.UntrackedJitterWarning`, :class:`~linkelf.core.noise.jitter.JitterBandWarning`,
        :class:`~linkelf.core.noise.streams.StreamRampWarning`,
        :class:`~linkelf.core.noise.optical.laser.RinDoubleCountWarning`,
        :class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`,
        :class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning`,
        :class:`~linkelf.core.noise.optical.laser.FrequencyNoiseBandWarning`, :class:`TableRangeWarning`, the kind of the four
        named for a table's range, :class:`LinkElfRuntimeWarning`); a warning
        with no class of its own is raised as this one.

        Examples
        --------
        >>> import warnings
        >>> with warnings.catch_warnings(record=True) as caught:
        ...     warnings.simplefilter("always")
        ...     warnings.warn("a file read in another reference", LinkElfWarning)
        >>> [(w.category.__name__, str(w.message)) for w in caught]
        [('LinkElfWarning', 'a file read in another reference')]
        >>> issubclass(LinkElfWarning, UserWarning)
        True
        """

    class LinkElfRuntimeWarning(LinkElfWarning, RuntimeWarning):
        """A :class:`LinkElfWarning` that is a :class:`RuntimeWarning` too: something a run met and went on from (a temporary file
        it could not remove), so a filter on either class matches.

        Examples
        --------
        >>> issubclass(LinkElfRuntimeWarning, RuntimeWarning), issubclass(LinkElfRuntimeWarning, LinkElfWarning)
        (True, True)
        """

try:
    LevelDoubleCountWarning         # kept when the module is reloaded, as LinkElfWarning is
except NameError:
    class LevelDoubleCountWarning(LinkElfWarning):
        """A block's property given twice on one block, so that it may be counted twice:
        the shared base of every family's double-count warning
        (:class:`~linkelf.blocks.analog.CtleNoiseDoubleCountWarning`, :class:`~linkelf.blocks.analog.TiaNoiseDoubleCountWarning`,
        :class:`~linkelf.blocks.analog.CtleNonlinearityDoubleCountWarning`, :class:`~linkelf.blocks.analog.TxFrontEndDoubleCountWarning`),
        so that one filter reaches them all.

        It is raised for a figure added beside the circuit by another path (a stated noise form added after a circuit is attached, a
        curve beside a circuit's own large-signal law), or two system-level forms of one property. A stated figure that
        ``with_circuit`` moved to the comparison, where the circuit models that property, is not drawn, so it raises none. A warning
        only; nothing is refused and no value changes.

        Examples
        --------
        >>> issubclass(LevelDoubleCountWarning, LinkElfWarning)
        True
        """

    class TableRangeWarning(LinkElfWarning):
        """A table was read beyond its ends where that matters: the part beyond holds, or would hold, more than a tenth of the result
        (rule 4).

        The rule: beyond its ends a table's end value is held. The warnings of single tables are kinds of this one, so that one filter
        reaches them all: :class:`~linkelf.core.signal.optical.depletion.PhaseTableRangeWarning` (a measured arm; it warns of any
        excursion), :class:`~linkelf.core.noise.optical.laser.RinTableRangeWarning`,
        :class:`~linkelf.core.noise.optical.laser.FrequencyNoiseTableRangeWarning` and
        :class:`~linkelf.blocks.network.FrontEndBeyondDataWarning`. Raised as itself by an electro-absorption modulator whose drive
        spends more than a tenth of a run beyond its curve's voltages, and for a table of a declared noise that ends inside the band:
        that one is not held, it falls to 0 above its last point, and the text says so.

        Examples
        --------
        >>> issubclass(TableRangeWarning, LinkElfWarning)
        True
        """

    class NotFromCircuitWarning(LinkElfWarning):
        """A block with a circuit runs a property from its system level, because the circuit's topology does not model it:
        a stated curve on a circuit with no large-signal law (a CTLE pair with no tail current, a passive network, a
        TIA's loop), a stated noise on a circuit with none.

        Raised once, when the block is built, naming the block, the property and the stated figure used with its source; only with the
        circuit's switch for that property on (``circuit_noise``, ``circuit_compression``): with it off the system level is the
        user's choice, and the block is the same, to the bit, as the one with no circuit for that property. Not a double
        count: the figure used is the system level's alone. A warning only.

        Examples
        --------
        >>> issubclass(NotFromCircuitWarning, LinkElfWarning)
        True
        """


def _warn_outside(message: str, category: type, *, stacklevel: int, skip_file_prefixes: tuple) -> None:
    """:func:`warnings.warn` with its ``skip_file_prefixes``, on every Python the package runs on: the argument came with
    Python 3.12, and on 3.11 the same walk is made here.

    The frames whose file starts with one of ``skip_file_prefixes`` are not counted, so the warning names the line outside the
    package that built the block. This function's own frame is one of the package's, so it changes nothing.

    Parameters
    ----------
    message : str
        The warning's text.
    category : type
        Its class.
    stacklevel : int
        One more than the number of frames counted outward, at least 2, as :func:`warnings.warn` takes it.
    skip_file_prefixes : tuple of str
        The starts of the paths that are not counted; the package's own folder is one of them.
    """
    if sys.version_info >= (3, 12):
        warnings.warn(message, category, stacklevel=stacklevel, skip_file_prefixes=skip_file_prefixes)
        return
    frame = sys._getframe()
    for _ in range(max(2, stacklevel) - 1):
        frame = frame.f_back
        while frame is not None and (frame.f_code.co_filename.startswith(skip_file_prefixes)
                                     or ("importlib" in frame.f_code.co_filename and "_bootstrap" in frame.f_code.co_filename)):
            frame = frame.f_back
        if frame is None:
            break
    names, file, line = ((sys.__dict__, "sys", 1) if frame is None
                         else (frame.f_globals, frame.f_code.co_filename, frame.f_lineno))
    warnings.warn_explicit(message, category, file, line, module=names.get("__name__", "<string>"),
                           registry=names.setdefault("__warningregistry__", {}))


#: bold and yellow, which a terminal's theme shows as amber or yellow against its own background; and the reset
_STYLE, _RESET = "\x1b[1;33m", "\x1b[0m"
#: the values of ``LINKELF_COLOR`` that mean never and always
_NEVER, _ALWAYS = ("0", "false", "no", "off", "never"), ("1", "true", "yes", "on", "always")
#: whether the styling is on (:func:`enable_warning_style`, :func:`disable_warning_style`); kept when the module is reloaded
_enabled = globals().get("_enabled", False)
#: this load of the module: a wrapper an earlier load set is replaced by this one's, not wrapped
_LOAD = object()


def _paint(text: str) -> str:
    """``text`` bold and in colour, line by line: each line's own characters between the codes, its line ending after them, and
    an empty line left as it is.

    Examples
    --------
    >>> _paint("a.py:3: LinkElfWarning: said\\n  the line\\n")
    '\\x1b[1;33ma.py:3: LinkElfWarning: said\\x1b[0m\\n\\x1b[1;33m  the line\\x1b[0m\\n'
    >>> _paint("\\n"), _paint("")
    ('\\n', '')
    """
    out = []
    for line in text.splitlines(keepends=True):
        body = line.rstrip("\r\n")
        out.append(f"{_STYLE}{body}{_RESET}{line[len(body):]}" if body else line)
    return "".join(out)


def _console_takes_ansi(stream) -> bool:
    """Whether a terminal stream takes ANSI codes: always but on Windows, where the stream's console must have virtual-terminal
    processing on (its mode is read with the standard library and not changed; a console that cannot be asked takes none)."""
    if os.name != "nt":
        return True
    try:
        import ctypes
        import msvcrt

        mode = ctypes.c_uint32()
        handle = ctypes.c_void_p(msvcrt.get_osfhandle(stream.fileno()))
        if not ctypes.windll.kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
            return False
        return bool(mode.value & 0x0004)                # ENABLE_VIRTUAL_TERMINAL_PROCESSING
    except Exception:
        return False


def _takes_color(stream) -> bool:
    """Whether what is written to ``stream`` is styled: the environment first, then the stream (the module's notes give the
    order)."""
    own = os.environ.get("LINKELF_COLOR", "").strip().lower()
    if own in _NEVER:
        return False
    if own in _ALWAYS:
        return True
    if os.environ.get("NO_COLOR"):
        return False
    if os.environ.get("FORCE_COLOR", "").strip().lower() not in ("", "0", "false"):
        return True
    if os.environ.get("TERM") == "dumb":
        return False
    try:
        return bool(stream.isatty()) and _console_takes_ansi(stream)
    except Exception:
        return False


class _Styled:
    """A stream's stand-in for one warning: what is written to it goes to the stream bold and in colour; the rest is the
    stream's own."""

    __slots__ = ("_stream",)

    def __init__(self, stream):
        self._stream = stream

    def write(self, text):
        return self._stream.write(_paint(text))

    def __getattr__(self, name):
        if name == "_stream":                           # not yet set (a copy being made): no stream to ask
            raise AttributeError(name)
        return getattr(self._stream, name)


def _is_pythons(hook) -> bool:
    """Whether ``hook`` is the :func:`warnings.showwarning` Python came with, not one somebody set."""
    return getattr(hook, "__module__", None) in ("warnings", "_py_warnings") and getattr(hook, "__name__", None) == "showwarning"


def _is_ours(hook) -> bool:
    return getattr(hook, "_linkelf_wrapper", False) is True


def _wrapper(previous):
    """The :func:`warnings.showwarning` the package sets: ``previous``, the hook it found, called with what it was given, but for
    a :class:`LinkElfWarning` bound for a stream that takes colour, where the stream is replaced by its styled stand-in. Only
    Python's own hook is handed a stand-in: one somebody set is called as it would have been."""

    def showwarning(message, category, filename, lineno, file=None, line=None):
        if _enabled and _is_pythons(previous) and (isinstance(message, LinkElfWarning)
                                                   or (isinstance(category, type) and issubclass(category, LinkElfWarning))):
            stream = sys.stderr if file is None else file
            if stream is not None and not isinstance(stream, _Styled) and _takes_color(stream):
                file = _Styled(stream)
        return previous(message, category, filename, lineno, file, line)

    showwarning._linkelf_wrapper = True
    showwarning._linkelf_previous = previous
    showwarning._linkelf_load = _LOAD
    return showwarning


def enable_warning_style() -> None:
    """Turn the styling of the package's warnings on: bold and amber where the stream takes colour (the module's notes say
    when), plain text elsewhere. ``import linkelf`` calls it.

    It wraps :func:`warnings.showwarning` once: called again, or after a reload of the package, it leaves one wrapper in place,
    and it puts the wrapper back where something took it off (a :func:`warnings.catch_warnings` block that ended). Every other
    warning, and every hook somebody set, is left as it was.

    Examples
    --------
    >>> import warnings
    >>> enable_warning_style(); enable_warning_style()
    >>> warnings.showwarning._linkelf_previous is warnings.showwarning
    False
    >>> hasattr(warnings.showwarning._linkelf_previous, "_linkelf_wrapper")           # one wrapper, however often it is asked for
    False
    """
    global _enabled
    _enabled = True
    current = warnings.showwarning
    if _is_ours(current):
        if getattr(current, "_linkelf_load", None) is _LOAD:
            return
        current = current._linkelf_previous             # a wrapper an earlier load of this module set: replaced, not wrapped
    warnings.showwarning = _wrapper(current)


def disable_warning_style() -> None:
    """Turn the styling off for this process: the package's warnings are printed as Python prints any other, and
    :func:`style_warning` returns its text unchanged. The wrapper is taken off :func:`warnings.showwarning` where it is still the
    hook in place; under a hook set over it, it stays and hands everything on untouched.

    Examples
    --------
    >>> import warnings
    >>> disable_warning_style()
    >>> hasattr(warnings.showwarning, "_linkelf_wrapper"), style_warning("warning: said", file=None) == "warning: said"
    (False, True)
    >>> enable_warning_style()
    """
    global _enabled
    _enabled = False
    current = warnings.showwarning
    if _is_ours(current):
        warnings.showwarning = current._linkelf_previous


def style_warning(text: str, file=None) -> str:
    """``text`` as the package's warnings are shown on ``file``: bold and amber where the stream takes colour, unchanged
    elsewhere or when the styling is off.

    For the warnings that are not Python warnings, a result's ``provenance.warnings`` among them, which one's own code prints.

    Parameters
    ----------
    text : str
        What is to be printed; each of its lines is styled on its own.
    file : stream, optional
        The stream it is bound for, default ``sys.stderr``: a terminal takes colour, a pipe or a file does not, and the
        environment decides first (``LINKELF_COLOR``, ``NO_COLOR``, ``FORCE_COLOR``; the module's notes).

    Returns
    -------
    str
        The text, with the codes for bold and amber around each line where the stream takes them.

    Examples
    --------
    >>> import io
    >>> style_warning("warning: no decisions left to count", file=io.StringIO())      # not a terminal: as given
    'warning: no decisions left to count'
    """
    stream = sys.stderr if file is None else file
    if not _enabled or stream is None or not _takes_color(stream):
        return text
    return _paint(text)

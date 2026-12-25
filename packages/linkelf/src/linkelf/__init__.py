"""LinkElf: high-speed link architecture workbench."""

from linkelf.warn import enable_warning_style as _enable_warning_style

__all__: list[str] = []

#: the package's version, the one ``pyproject.toml`` gives
__version__ = "0.0.1"

_enable_warning_style()             # the package's warnings bold and in colour on a terminal (linkelf.warn)

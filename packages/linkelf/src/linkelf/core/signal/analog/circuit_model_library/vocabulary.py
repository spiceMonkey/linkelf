"""The circuit model library's one vocabulary of device figures and shared symbols.

A device figure is a number a technology gives a circuit (LinkElf names no process node; a user or a separate
technology tool supplies the figures as plain numbers). Every entry names the figures it needs by the names here, with the conditions
to extract each at for its topology (:class:`~linkelf.core.signal.analog.circuit_model_library.entry.DeviceUse`), so the list a technology
tool fills is one list across the library.

**Where the figures live.** :class:`DeviceFigure`, :data:`DEVICE_FIGURES` and the physical constants are defined in
:mod:`linkelf.devices.vocabulary`, the package of device tables, which stands alone: it imports nothing of LinkElf,
and the circuits import it. This module re-exports them, the same objects, so every name it gave before is still here; its own are
:class:`Quantity`, :data:`SHARED_SYMBOLS` and :data:`CONSTANTS`. The two gammas (``rho_dd`` and ``gamma_n``) and the capacitance
ratios are set out there.
"""

from __future__ import annotations

from dataclasses import dataclass

from linkelf.devices.vocabulary import (BOLTZMANN_J_PER_K, DEVICE_FIGURES, ELECTRON_CHARGE_C, PLANCK_J_S,
                                       SPEED_OF_LIGHT_M_PER_S, DeviceFigure)

__all__ = ["Quantity", "DeviceFigure", "DEVICE_FIGURES", "SHARED_SYMBOLS", "BOLTZMANN_J_PER_K", "ELECTRON_CHARGE_C", "PLANCK_J_S",
           "SPEED_OF_LIGHT_M_PER_S", "CONSTANTS"]


@dataclass(frozen=True)
class Quantity:
    """A named quantity of an entry: a system parameter, a circuit parameter, a free variable or a derived quantity.

    Attributes
    ----------
    name : str
        The name its expressions use (a Python identifier).
    symbol : str
        Its LaTeX.
    unit : str
        Its unit, ``""`` for a ratio.
    meaning : str
        What it is, in one line.

    Examples
    --------
    >>> Quantity("R_D", "R_D", "ohm", "each side's load resistor").unit
    'ohm'
    """

    name: str
    symbol: str
    unit: str
    meaning: str

    def __post_init__(self):
        if not self.name.isidentifier():
            raise ValueError(f"a quantity's name is an identifier, not {self.name!r}")


#: the symbols every entry's expressions may use: physical constants, the temperature and the frequency variables
SHARED_SYMBOLS = (
    Quantity("k_B", r"k_B", "J/K", "Boltzmann's constant, 1.380649e-23"),
    Quantity("q_e", r"q", "C", "the elementary charge, 1.602176634e-19"),
    Quantity("h_P", r"h", "J s", "Planck's constant, 6.62607015e-34"),
    Quantity("c_0", r"c", "m/s", "the speed of light in vacuum, 299792458"),
    Quantity("T", r"T", "K", "the temperature"),
    Quantity("s", r"s", "rad/s", "the complex frequency, j omega on the frequency axis"),
    Quantity("omega", r"\omega", "rad/s", "the angular frequency, 2 pi f"),
    Quantity("f", r"f", "Hz", "the frequency"),
    Quantity("t", r"t", "s", "time"),
)

#: the physical constants' values, by their shared symbols' names: what an expression reads for them
CONSTANTS = {"k_B": BOLTZMANN_J_PER_K, "q_e": ELECTRON_CHARGE_C, "h_P": PLANCK_J_S, "c_0": SPEED_OF_LIGHT_M_PER_S}

"""The circuit model library's entry format: one entry per circuit topology, its equations as checked expressions.

An entry (:class:`CircuitEntry`) holds what a circuit topology is and how it maps to the system level: its schematic (a function that
draws it), its small-signal model, the system parameters it realizes and its circuit parameters, the device figures it needs from a
technology with the conditions to extract them at (:mod:`~linkelf.core.signal.analog.circuit_model_library.vocabulary`, the list a separate
technology tool fills), its free variables (the choices a co-design pass may move), every equation both
ways with its symbols, its noise sources, power and limits, its approximations, the tests that verify each equation, and its sources.

**One source for an equation's text and its numbers.** Each equation (:class:`Relation`) is written once, as an expression in a
small subset of Python's syntax (:class:`Expr`: numbers, the symbols' names, ``+ - * / **``, comparisons and a few functions). The
same parsed expression gives its value (:meth:`Expr.evaluate`, which the tests compare with an independent nodal solve) and its LaTeX
(:meth:`Expr.latex`, which the manual's pages show), so the equation a page shows is the one the tests check. A refusal
(:class:`Limit`) is a condition written the same way, true where no circuit of the topology exists.

**Status.** ``"built"``: a class or function of the package implements the topology and the entry's equations are checked against it
and against an independent solve. ``"reference"``: documented and numerically verified against an independent solve, with no class yet.

The registry that collects every family's entries is :mod:`~linkelf.core.signal.analog.circuit_model_library.registry`. No engine imports
the library.
"""

from __future__ import annotations

import ast
import math
from dataclasses import dataclass
from typing import Callable

import numpy as np

from linkelf.core.signal.analog.circuit_model_library.vocabulary import DEVICE_FIGURES, SHARED_SYMBOLS, Quantity

__all__ = ["STATUSES", "FAMILIES", "RELATION_KINDS", "DeviceUse", "FreeChoice", "Relation", "Limit", "Reference", "CircuitEntry",
           "Expr", "EXPRESSION_FUNCTIONS", "smallest_positive_root", "dotted_name"]

#: an entry's status: ``"built"`` (a class or function implements it, verified), ``"reference"`` (documented and verified, no class)
STATUSES = ("built", "reference")

#: the families an entry belongs to, by key, with the title the manual gives each (a new family is added here, not in the generator)
FAMILIES = {
    "ctle": "CTLE",
    "tia": "Transimpedance amplifier",
    "amplifier": "Amplifier stage",
    "peaking": "Peaking network",
    "esd": "ESD network",
    "photodiode": "Photodiode",
    "modulator": "Modulator port",
    "latch": "Latch and comparator",
    "driver": "Driver",
    "summer": "Equalizer summer",
    "interpolator": "Phase interpolator",
    "rx_ffe": "Receive FFE",
}

#: what a relation gives, in the order an entry's page lists them
RELATION_KINDS = {
    "system_to_circuit": "From the system level to the circuit (the from-response design)",
    "circuit_to_system": "From the circuit to the system level (its response)",
    "loading": "The loading it presents and needs",
    "noise": "Noise: each source and its input-referred form",
    "power": "Power and bias",
    "large_signal": "Large-signal law",
    "timing": "Timing",
    "mismatch": "Mismatch",
}


def smallest_positive_root(*coefficients):
    """The smallest real root above 0 of the polynomial with ``coefficients``, highest power first (leading zeros dropped); ``nan``
    when it has none. An expression's function, shown on a page as the root it names.

    Examples
    --------
    >>> smallest_positive_root(1.0, -3.0, 2.0)         # x^2 - 3 x + 2 = (x - 1)(x - 2)
    1.0
    >>> math.isnan(smallest_positive_root(1.0, 0.0, 1.0))
    True
    """
    c = [complex(x) for x in coefficients]
    while len(c) > 1 and c[0] == 0:
        c.pop(0)
    if any(abs(x.imag) > 0 for x in c):
        raise ValueError("smallest_positive_root takes real coefficients")
    roots = np.roots([x.real for x in c]) if len(c) > 1 else np.zeros(0)
    scale = max(1.0, float(np.max(np.abs(roots)))) if roots.size else 1.0
    real = [float(r.real) for r in roots if abs(r.imag) <= 1e-9 * scale and r.real > 0]
    return min(real) if real else math.nan


def _par(*z):
    """Impedances in parallel: 1 / sum(1 / z)."""
    return 1.0 / sum(1.0 / np.asarray(x) for x in z)


#: the functions an expression may call, each with its value and its LaTeX form (``{0}``, ``{1}``: the arguments' LaTeX)
EXPRESSION_FUNCTIONS = {
    "sqrt": (lambda x: np.sqrt(x), r"\sqrt{{{0}}}"),
    "exp": (lambda x: np.exp(x), r"e^{{{0}}}"),
    "log": (lambda x: np.log(x), r"\ln\left({0}\right)"),
    "log10": (lambda x: np.log10(x), r"\log_{{10}}\left({0}\right)"),
    "abs": (lambda x: np.abs(x), r"\left|{0}\right|"),
    "real": (lambda x: np.real(x), r"\operatorname{{Re}}\left\{{{0}\right\}}"),
    "imag": (lambda x: np.imag(x), r"\operatorname{{Im}}\left\{{{0}\right\}}"),
    "atan": (lambda x: np.arctan(x), r"\tan^{{-1}}\left({0}\right)"),
    "tanh": (lambda x: np.tanh(x), r"\tanh\left({0}\right)"),
    "ceil": (lambda x: np.ceil(x), r"\left\lceil {0} \right\rceil"),
    "min": (lambda *x: np.minimum.reduce(np.broadcast_arrays(*x)), r"\min\left({args}\right)"),
    "max": (lambda *x: np.maximum.reduce(np.broadcast_arrays(*x)), r"\max\left({args}\right)"),
    "par": (_par, r"{par}"),
    "smallest_positive_root": (smallest_positive_root, r"\operatorname{{root}}_{{+}}\left[{poly}\right]"),
}

#: names every expression may use beyond an entry's own symbols, with their value and LaTeX
_CONSTANTS = {"pi": (math.pi, r"\pi"), "j": (1j, r"j")}

_PRECEDENCE = {ast.Add: 1, ast.Sub: 1, ast.Mult: 2, ast.Div: 2, ast.Pow: 4}
_ALLOWED_NODES = (ast.Expression, ast.BinOp, ast.UnaryOp, ast.Call, ast.Name, ast.Constant, ast.Load, ast.Compare, ast.BoolOp,
                  ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.USub, ast.UAdd, ast.Lt, ast.LtE, ast.Gt, ast.GtE, ast.Eq,
                  ast.NotEq, ast.And, ast.Or)
_COMPARE = {ast.Lt: ("<", np.less), ast.LtE: (r"\leq", np.less_equal), ast.Gt: (">", np.greater), ast.GtE: (r"\geq", np.greater_equal),
            ast.Eq: ("=", np.equal), ast.NotEq: (r"\neq", np.not_equal)}


class Expr:
    """An equation's right-hand side or a limit's condition, written once: its value and its LaTeX come from the same parse.

    The text is a Python expression of numbers, names, ``+ - * / **``, a unary minus, comparisons, ``and``/``or`` and the calls of
    :data:`EXPRESSION_FUNCTIONS`; ``pi`` and ``j`` (the imaginary unit) are known everywhere. Anything else is refused when parsed.

    Parameters
    ----------
    text : str

    Raises
    ------
    ValueError
        Text that is not such an expression.

    Examples
    --------
    >>> e = Expr("g_m * R_D / (1 + g_m * R_S / 2)")
    >>> round(float(e.evaluate({"g_m": 0.02, "R_D": 250.0, "R_S": 200.0})), 6)
    1.666667
    >>> e.latex({"g_m": "g_m", "R_D": "R_D", "R_S": "R_S"})
    '\\\\frac{g_m R_D}{1 + \\\\frac{g_m R_S}{2}}'
    >>> sorted(e.names)
    ['R_D', 'R_S', 'g_m']
    """

    def __init__(self, text: str):
        self.text = str(text)
        try:
            tree = ast.parse(self.text.strip(), mode="eval")
        except SyntaxError as e:
            raise ValueError(f"not an expression: {self.text!r} ({e.msg})") from None
        for node in ast.walk(tree):
            if not isinstance(node, _ALLOWED_NODES):
                raise ValueError(f"{self.text!r}: {type(node).__name__} is not allowed in an expression")
            if isinstance(node, ast.Call):
                if not isinstance(node.func, ast.Name) or node.func.id not in EXPRESSION_FUNCTIONS or node.keywords:
                    raise ValueError(f"{self.text!r}: only the calls {sorted(EXPRESSION_FUNCTIONS)} are allowed, with plain arguments")
            if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)) or isinstance(node, ast.Constant) \
                    and isinstance(node.value, bool):
                raise ValueError(f"{self.text!r}: a constant is a number, not {node.value!r}")
        self.tree = tree.body
        called = {n.func.id for n in ast.walk(tree) if isinstance(n, ast.Call)}
        self.names = frozenset(n.id for n in ast.walk(tree) if isinstance(n, ast.Name)) - called - set(_CONSTANTS)

    def __repr__(self) -> str:
        return f"Expr({self.text!r})"

    def __eq__(self, other) -> bool:
        return isinstance(other, Expr) and ast.dump(self.tree) == ast.dump(other.tree)

    def __hash__(self) -> int:
        return hash(ast.dump(self.tree))

    # ------------------------------------------------------------------ value

    def evaluate(self, values: dict):
        """Its value with ``values`` (each name a number or an array, complex allowed); comparisons give booleans.

        Raises
        ------
        KeyError
            A name with no value.
        """
        return self._value(self.tree, values)

    def _value(self, node, values):
        if isinstance(node, ast.Constant):
            return node.value
        if isinstance(node, ast.Name):
            if node.id in _CONSTANTS:
                return _CONSTANTS[node.id][0]
            if node.id not in values:
                raise KeyError(f"{node.id} has no value (in {self.text!r})")
            return values[node.id]
        if isinstance(node, ast.UnaryOp):
            v = self._value(node.operand, values)
            return -v if isinstance(node.op, ast.USub) else v
        if isinstance(node, ast.BinOp):
            a, b = self._value(node.left, values), self._value(node.right, values)
            if isinstance(node.op, ast.Add):
                return a + b
            if isinstance(node.op, ast.Sub):
                return a - b
            if isinstance(node.op, ast.Mult):
                return a * b
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                if isinstance(node.op, ast.Div):
                    return np.true_divide(a, b)                  # a value past a limit reads inf or nan, not an exception
                return np.power(a, b) if isinstance(a, np.ndarray) or isinstance(b, np.ndarray) else a ** b
        if isinstance(node, ast.Call):
            args = [self._value(a, values) for a in node.args]
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                return EXPRESSION_FUNCTIONS[node.func.id][0](*args)
        if isinstance(node, ast.Compare):
            left, out = self._value(node.left, values), True
            for op, right_node in zip(node.ops, node.comparators):
                right = self._value(right_node, values)
                out = np.logical_and(out, _COMPARE[type(op)][1](left, right))
                left = right
            return out
        if isinstance(node, ast.BoolOp):
            parts = [self._value(v, values) for v in node.values]
            return np.logical_and.reduce(parts) if isinstance(node.op, ast.And) else np.logical_or.reduce(parts)
        raise ValueError(f"{type(node).__name__} in {self.text!r}")                     # pragma: no cover (refused when parsed)

    # ------------------------------------------------------------------ LaTeX

    def latex(self, symbols: dict) -> str:
        """Its LaTeX, each name written as ``symbols`` gives it.

        Raises
        ------
        KeyError
            A name ``symbols`` does not hold.
        """
        return self._latex(self.tree, symbols)

    def _latex(self, node, symbols) -> str:
        if isinstance(node, ast.Constant):
            return _number(node.value)
        if isinstance(node, ast.Name):
            if node.id in _CONSTANTS:
                return _CONSTANTS[node.id][1]
            if node.id not in symbols:
                raise KeyError(f"{node.id} has no symbol (in {self.text!r})")
            return symbols[node.id]
        if isinstance(node, ast.UnaryOp):
            inner = self._latex(node.operand, symbols)
            if isinstance(node.op, ast.UAdd):
                return inner
            return f"-{_wrap(inner)}" if _is_sum(node.operand) else f"-{inner}"
        if isinstance(node, ast.BinOp):
            op = type(node.op)
            if op is ast.Div:
                return rf"\frac{{{self._latex(node.left, symbols)}}}{{{self._latex(node.right, symbols)}}}"
            if op is ast.Pow:
                base = self._latex(node.left, symbols)
                if not _is_atom(node.left):
                    base = _wrap(base)
                elif isinstance(node.left, ast.Name) and ("_" in symbols.get(node.left.id, "") or "^" in symbols.get(node.left.id, "")):
                    base = "{" + base + "}"
                return f"{base}^{{{self._latex(node.right, symbols)}}}"
            left, right = self._latex(node.left, symbols), self._latex(node.right, symbols)
            starts_negative = _is_neg(_leftmost(node.right))
            if op is ast.Add:
                return f"{left} + {_wrap(right) if starts_negative else right}"
            if op is ast.Sub:
                return f"{left} - {_wrap(right) if _is_sum(node.right) or starts_negative else right}"
            # multiplication: a sum is wrapped; two numbers, or a number after something, take a dot
            left = _wrap(left) if _is_sum(node.left) or _is_neg(node.left) and not _is_first(node, node.left) else left
            right = _wrap(right) if _is_sum(node.right) or _is_neg(node.right) else right
            dot = isinstance(node.right, ast.Constant) or (isinstance(node.right, ast.BinOp) and isinstance(_leftmost(node.right), ast.Constant))
            return f"{left} \\cdot {right}" if dot else f"{left} {right}"
        if isinstance(node, ast.Call):
            name = node.func.id
            args = [self._latex(a, symbols) for a in node.args]
            form = EXPRESSION_FUNCTIONS[name][1]
            if name == "par":
                return r" \parallel ".join(_wrap(a) if _is_sum(n) else a for a, n in zip(args, node.args))
            if name == "smallest_positive_root":
                n = len(args) - 1
                terms = []
                for k, a in enumerate(args):
                    power = n - k
                    x = "" if power == 0 else ("x" if power == 1 else f"x^{{{power}}}")
                    coef = _wrap(a) if _is_sum(node.args[k]) or _is_neg(node.args[k]) and k else a
                    terms.append(f"{coef} {x}".strip())
                return form.format(poly=" + ".join(terms))
            if name in ("min", "max"):
                return form.format(args=", ".join(args))
            return form.format(*args)
        if isinstance(node, ast.Compare):
            parts = [self._latex(node.left, symbols)]
            for op, right in zip(node.ops, node.comparators):
                parts += [_COMPARE[type(op)][0], self._latex(right, symbols)]
            return " ".join(parts)
        if isinstance(node, ast.BoolOp):
            joiner = r" \quad\mathrm{and}\quad " if isinstance(node.op, ast.And) else r" \quad\mathrm{or}\quad "
            return joiner.join(_wrap(self._latex(v, symbols)) for v in node.values)
        raise ValueError(f"{type(node).__name__} in {self.text!r}")                     # pragma: no cover


def _number(v) -> str:
    if isinstance(v, int) or float(v).is_integer() and abs(v) < 1e6:
        return str(int(v))
    text = f"{v:.12g}"
    if "e" in text:
        mant, exp = text.split("e")
        return rf"{mant} \times 10^{{{int(exp)}}}"
    return text


def _wrap(text: str) -> str:
    return rf"\left({text}\right)"


def _is_sum(node) -> bool:
    return isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub))


def _is_neg(node) -> bool:
    return isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub)


def _is_first(parent, child) -> bool:
    return parent.left is child


def _is_atom(node) -> bool:
    return isinstance(node, (ast.Name, ast.Constant)) or isinstance(node, ast.Call)


def _leftmost(node):
    """The first factor of a product: what a reader meets first after the operator before it."""
    while isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
        node = node.left
    return node


# ------------------------------------------------------------------ the entry's parts

@dataclass(frozen=True)
class DeviceUse:
    """A device figure an entry needs from a technology: its name in the vocabulary
    (:data:`~linkelf.core.signal.analog.circuit_model_library.vocabulary.DEVICE_FIGURES`, which gives its symbol, unit and meaning) and the
    conditions to extract it at for this topology.

    Attributes
    ----------
    name : str
    conditions : str
        Where it is read: for example "small-signal, at the input device's V* and channel length".
    role : str, default ""
        Which device of the topology it belongs to, where it has several ("M1, the input device").
    """

    name: str
    conditions: str
    role: str = ""


@dataclass(frozen=True)
class FreeChoice:
    """A choice the response and the loading leave open, which a co-design pass may move: a name the entry declares
    (a circuit parameter or a device figure) and what moving it trades. Its page's words only; the realization's bounded variable is
    the circuit contract's :class:`~linkelf.core.signal.analog.circuit_contract.FreeVariable` (this class was named the same).

    Attributes
    ----------
    name : str
    trade : str
    """

    name: str
    trade: str


@dataclass(frozen=True)
class Relation:
    """One equation of an entry, ``lhs = rhs``.

    Attributes
    ----------
    key : str
        Unique in its entry.
    kind : str
        One of :data:`RELATION_KINDS`.
    lhs : str
        The name it defines (an entry's quantity or a vocabulary figure).
    rhs : str
        The expression (:class:`Expr`).
    meaning : str
        What it says, in one line.
    implemented_by : str, default ""
        The member of the implementing class or function that computes the same thing, where one does ("SourceDegeneratedCtle.from_response").
    note : str, default ""
        Its approximation or convention, where it has one.
    """

    key: str
    kind: str
    lhs: str
    rhs: str
    meaning: str
    implemented_by: str = ""
    note: str = ""

    def __post_init__(self):
        if self.kind not in RELATION_KINDS:
            raise ValueError(f"{self.key}: a relation's kind is one of {tuple(RELATION_KINDS)}, not {self.kind!r}")
        if not self.lhs.isidentifier():
            raise ValueError(f"{self.key}: a relation defines a name, not {self.lhs!r}")
        Expr(self.rhs)                                                     # refused here when it is not an expression

    @property
    def expr(self) -> Expr:
        """Its right-hand side, parsed."""
        return Expr(self.rhs)

    def evaluate(self, values: dict):
        """The right-hand side's value with ``values``."""
        return self.expr.evaluate(values)


@dataclass(frozen=True)
class Limit:
    """A refusal: where no circuit of the topology gives the response, the condition true there.

    Attributes
    ----------
    key : str
    condition : str
        An expression (:class:`Expr`), true where the response is refused.
    reason : str
        Why, as a refusal would say it.
    implemented_by : str, default ""
        Where the implementing class refuses the same (a built entry).
    """

    key: str
    condition: str
    reason: str
    implemented_by: str = ""

    def __post_init__(self):
        Expr(self.condition)

    @property
    def expr(self) -> Expr:
        return Expr(self.condition)

    def holds(self, values: dict):
        """Whether the response is refused with ``values``."""
        return self.expr.evaluate(values)


@dataclass(frozen=True)
class Reference:
    """A source of an entry: a citation a reader can find, where in it, and its id in the project's reference library where saved.

    Attributes
    ----------
    citation : str
    locator : str, default ""
        Pages, slides, equations.
    library_id : str, default ""
        Its id in the reference library's index (``reference/literature/index.json``), where it is saved.
    """

    citation: str
    locator: str = ""
    library_id: str = ""


@dataclass(frozen=True)
class CircuitEntry:
    """One circuit topology of the library (module notes).

    Attributes
    ----------
    key : str
        ``"<family>.<topology>"``, unique.
    name : str
        Its name.
    family : str
        One of :data:`FAMILIES`.
    status : str
        One of :data:`STATUSES`.
    implementation : class, function or None
        What implements it in the package (``"built"``); None for a ``"reference"`` entry.
    summary : str
        What it is and where it is used.
    schematic : callable
        ``schematic(schemdraw)``: draws it with the ``schemdraw`` module given (the docs' dependency, never the package's) and returns
        the drawing; its element labels are its circuit parameters' symbols.
    small_signal : str
        Its small-signal model, in words.
    system_parameters, circuit_parameters, derived : tuple of Quantity
        What the system level gives (its loading among them); the circuit's values; the intermediate quantities its equations name.
    device_figures : tuple of DeviceUse
        What it needs from a technology, with the conditions to extract each at.
    free_variables : tuple of FreeChoice
        The choices the response and the loading leave open, a co-design pass's variables.
    relations : tuple of Relation
    limits : tuple of Limit
    approximations : tuple of str
        Its approximations and conventions.
    findings : tuple of str
        Where the implementing code or its docstring and this entry's derivation part, or an equation no test checks (a built entry).
    references : tuple of Reference
    composite : bool, default False
        A composition of other topologies (a cascade): it derives no circuit from a response of its own.
    choose : str, default ""
        Among its family's topologies, what this one is chosen for and what it costs, in one sentence or two.
    """

    key: str
    name: str
    family: str
    status: str
    implementation: object
    summary: str
    schematic: Callable
    small_signal: str
    system_parameters: tuple = ()
    circuit_parameters: tuple = ()
    derived: tuple = ()
    device_figures: tuple = ()
    free_variables: tuple = ()
    relations: tuple = ()
    limits: tuple = ()
    approximations: tuple = ()
    findings: tuple = ()
    references: tuple = ()
    composite: bool = False
    choose: str = ""

    def __post_init__(self):
        if self.family not in FAMILIES:
            raise ValueError(f"{self.key}: the family is one of {tuple(FAMILIES)}, not {self.family!r}")
        if self.status not in STATUSES:
            raise ValueError(f"{self.key}: the status is one of {STATUSES}, not {self.status!r}")
        if not self.key.startswith(self.family + "."):
            raise ValueError(f"{self.key}: an entry's key is '<family>.<topology>', its family {self.family!r}")
        for name in ("system_parameters", "circuit_parameters", "free_variables", "derived", "device_figures", "relations", "limits",
                     "approximations", "findings", "references"):
            object.__setattr__(self, name, tuple(getattr(self, name)))
        keys = [r.key for r in self.relations] + [lim.key for lim in self.limits]
        twice = sorted({k for k in keys if keys.count(k) > 1})
        if twice:
            raise ValueError(f"{self.key}: relation and limit keys {twice} appear twice")

    # ------------------------------------------------------------------ reading it

    def quantities(self) -> tuple:
        """Every quantity it declares, in order: system, circuit, derived."""
        return self.system_parameters + self.circuit_parameters + self.derived

    def symbols(self) -> dict:
        """Each name its expressions may use, with its LaTeX: its quantities, its device figures and the shared symbols
        (:data:`~linkelf.core.signal.analog.circuit_model_library.vocabulary.SHARED_SYMBOLS`)."""
        out = {q.name: q.symbol for q in SHARED_SYMBOLS}
        out.update({d.name: DEVICE_FIGURES[d.name].symbol for d in self.device_figures if d.name in DEVICE_FIGURES})
        out.update({q.name: q.symbol for q in self.quantities()})
        return out

    def relation(self, key: str) -> Relation:
        """The relation of that key.

        Raises
        ------
        KeyError
        """
        for r in self.relations:
            if r.key == key:
                return r
        raise KeyError(f"{self.key} has no relation {key!r}")

    def limit(self, key: str) -> Limit:
        """The limit of that key.

        Raises
        ------
        KeyError
        """
        for lim in self.limits:
            if lim.key == key:
                return lim
        raise KeyError(f"{self.key} has no limit {key!r}")

    def of_kind(self, kind: str) -> tuple:
        """Its relations of one kind, in order."""
        return tuple(r for r in self.relations if r.kind == kind)

    def evaluate(self, values: dict, kinds=None, keys=None) -> dict:
        """Its relations evaluated in order, each result joining the values the next ones read: those of ``kinds`` (one kind or
        several), or those of ``keys`` in the order given; every relation when neither is given.

        Returns
        -------
        dict
            ``values`` with every result added (a new dict).

        Raises
        ------
        KeyError
            A name with no value, or a key it does not hold.
        """
        out = dict(values)
        if keys is not None:
            chosen = [self.relation(k) for k in keys]
        else:
            want = None if kinds is None else ({kinds} if isinstance(kinds, str) else set(kinds))
            chosen = [r for r in self.relations if want is None or r.kind in want]
        for r in chosen:
            out[r.lhs] = r.evaluate(out)
        return out

    def refusals(self, values: dict) -> tuple:
        """The keys of its limits that hold with ``values``: none for a response a circuit of the topology gives."""
        return tuple(lim.key for lim in self.limits if bool(np.all(lim.holds(values))))

    def latex(self, relation: Relation) -> str:
        """A relation as ``lhs = rhs`` in LaTeX."""
        sym = self.symbols()
        return f"{sym[relation.lhs]} = {relation.expr.latex(sym)}"


def dotted_name(obj) -> str:
    """``module.qualname`` of a class or a function; ``""`` for None."""
    if obj is None:
        return ""
    return f"{obj.__module__}.{obj.__qualname__}"

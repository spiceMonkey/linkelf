"""Drawing helpers the circuit model library's schematics share. Each takes the ``schemdraw`` module as an argument, so the
package never imports it (it is a dependency of the manual's build only)."""

from __future__ import annotations


def drawing(sd):
    """A new drawing in the library's style."""
    d = sd.Drawing(show=False)
    d.config(fontsize=11, unit=2.0, lw=1.2)
    return d


def nmos(sd, d, *, gate=None, drain=None, source=None, gate_side="left", label=None):
    """An n-channel device placed by one terminal, its gate on ``gate_side``; drain above, source below. Returns the element."""
    f = sd.elements.NFet(bulk=False).right()          # its own direction, not the one the element before it left
    if gate_side == "left":
        f = f.reverse()
    for anchor, at in (("gate", gate), ("drain", drain), ("source", source)):
        if at is not None:
            f = f.anchor(anchor).at(at)
            break
    if label:
        f = f.label(label, loc="right" if gate_side == "left" else "left", ofst=(0.0, 0.0))
    return d.add(f)


def pmos(sd, d, *, gate=None, drain=None, source=None, gate_side="left", label=None):
    """A p-channel device placed by one terminal, its gate on ``gate_side``; source above, drain below. Returns the element."""
    f = sd.elements.PFet(bulk=False).right()          # its own direction, not the one the element before it left
    if gate_side == "left":
        f = f.reverse()
    for anchor, at in (("gate", gate), ("drain", drain), ("source", source)):
        if at is not None:
            f = f.anchor(anchor).at(at)
            break
    if label:
        f = f.label(label, loc="right" if gate_side == "left" else "left", ofst=(0.0, 0.0))
    return d.add(f)


def wire(sd, d, *points):
    """Straight lines through ``points``."""
    for a, b in zip(points, points[1:]):
        d.add(sd.elements.Line().at(a).to(b))


def two(sd, d, kind, a, b, label=None, loc=None, **kw):
    """A two-terminal element of ``kind`` (an element class's name) from ``a`` to ``b``, labelled."""
    el = getattr(sd.elements, kind)(**kw).endpoints(a, b)
    if label:
        el = el.label(label, loc=loc) if loc else el.label(label)
    return d.add(el)


def ground(sd, d, at):
    d.add(sd.elements.Ground().at(at))


def supply(sd, d, at, label=None):
    el = sd.elements.Vdd().at(at)
    d.add(el.label(label) if label else el)


def port(sd, d, at, label, loc="left"):
    """An open terminal at ``at``."""
    d.add(sd.elements.Dot(open=True).at(at).label(label, loc=loc))


def dot(sd, d, at):
    d.add(sd.elements.Dot().at(at))


def text(sd, d, at, label, **kw):
    d.add(sd.elements.Label().at(at).label(label, **kw))


def box(sd, d, lower_left, upper_right, label=None):
    """A rectangle drawn from four lines, ``label`` at its middle: a block of a diagram."""
    (x0, y0), (x1, y1) = lower_left, upper_right
    wire(sd, d, (x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0))
    if label:
        text(sd, d, ((x0 + x1) / 2, (y0 + y1) / 2), label)

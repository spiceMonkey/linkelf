"""Whether each engine would run a configured link, read before any run (``check_link``).

It reads a :class:`~linkelf.system.config.ConfiguredLink`, resolved settings and options with no profile in them, as an engine does,
and asks each engine's own checks: so, like the engines, it imports no profile.

- **the statistical engine**: on a sheet's link (one a whole COM config sheet configured, ``reference_options``), what
  :func:`~linkelf.system.lower.lower` refuses of it, since the engine runs it as the sheet's setup; on any other link,
  :func:`~linkelf.engines.statistical.walk.walk_refusal`, the message its run would raise, and the path it takes: the walk through
  the pulse, or the pattern walk where a curve of the link is not linear (:func:`~linkelf.engines.statistical.patterns.by_patterns`);
- **the time-domain engine**: :meth:`Link.check <linkelf.blocks.link.Link.check>` on the link with its network sections built as a
  run builds them (:meth:`~linkelf.blocks.link.Link.with_sections` with the run's truncation), in the mode its routes need
  (``"closed_loop"`` when the link has routes, else ``"open_loop"``).

What only the numbers show, a sampling instant outside the pulse say, is not read here: a run says it.
"""

from __future__ import annotations

from linkelf.blocks import LinkError

__all__ = ["engine_checks"]


def engine_checks(conf, engines=("statistical", "time_domain")) -> dict:
    """Why each engine would refuse ``conf`` (module notes).

    Parameters
    ----------
    conf : ConfiguredLink
    engines : sequence of {"statistical", "time_domain"}

    Returns
    -------
    dict
        Per engine ``{"runs", "problems"}``, with ``"path"`` (``"sheet"``, ``"walk"`` or ``"patterns"``) for the statistical engine and
        ``"mode"`` for the time domain; ``problems`` the engine's own messages, empty when it would run.
    """
    out = {}
    if "statistical" in engines:
        if conf.reference_options:
            from linkelf.system import lower

            path = "sheet"
            try:
                lower(conf)
                problems = []
            except (ValueError, NotImplementedError) as e:
                problems = [str(e)]
        else:
            from linkelf.engines.statistical.patterns import by_patterns
            from linkelf.engines.statistical.walk import walk_refusal

            path = "patterns" if by_patterns(conf.link) else "walk"
            why = walk_refusal(conf)
            problems = [why] if why else []
        out["statistical"] = {"runs": not problems, "path": path, "problems": problems}
    if "time_domain" in engines:
        mode = "closed_loop" if conf.link.routes else "open_loop"
        try:
            conf.link.with_sections(rules=conf.engine.section_rules).check("time_domain", mode)
            problems = []
        except (LinkError, ValueError, NotImplementedError) as e:
            problems = [str(e)]
        out["time_domain"] = {"runs": not problems, "mode": mode, "problems": problems}
    return out

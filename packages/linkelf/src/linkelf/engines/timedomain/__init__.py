"""The time-domain engine: a link's process views run chunk by chunk (open-loop mode).

- :mod:`~linkelf.engines.timedomain.engine`: :class:`TimeDomainEngine`;
- :mod:`~linkelf.engines.timedomain.symbols`: the symbol sources of the through path and aggressors;
- :mod:`~linkelf.engines.timedomain.solvers`: the reference equalizers by name, which act on a capture of a run;
- :mod:`~linkelf.engines.timedomain.objective`: what a search of runs minimizes, the bit error ratio or TDECQ;
- :mod:`~linkelf.engines.timedomain.jtol`: jitter-tolerance runs;
- :mod:`~linkelf.engines.timedomain.s_curve`: a phase detector's S-curve, gain and lock point, loop open.
"""

from linkelf.engines.timedomain.engine import VALIDATED_AGAINST, TimeDomainEngine

__all__ = ["TimeDomainEngine", "VALIDATED_AGAINST"]

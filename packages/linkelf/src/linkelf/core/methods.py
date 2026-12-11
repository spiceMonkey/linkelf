"""The method a statistical run follows: the annex a parameter set follows, the procedures that annex selects, and
the switches toward the text of the receiver method with an Rx FFE (:class:`TextSwitches`).

The annexes' names (93A, 93A+ck, 178A) are values a profile gives, cited where each procedure is defined; the names of this module
describe what the procedures and switches do.

Where the standards differ, LinkElf's engines take a named method, selected by the profile's annex:

=========  ============================  ==========================  ==============================
annex      FOM crosstalk (#2)            DFE floating banks (#4)     noise placement
=========  ============================  ==========================  ==============================
93A        worst phase (93A-33, 93A-34)  contiguous (text silent)    at the slicer (93A-30, 93A-35)
93A+ck     worst phase                   ck greedy (93A.1.6.1)       at the slicer
178A       spectral (MMSE FOM: n/a)      contiguous (n/a)            physical points (178A-19, -21, -22)
=========  ============================  ==========================  ==============================

The annex is the default bundle; a profile names its annex and may choose another method for one
procedure (:data:`PROCEDURES`, :data:`METHODS`) with a
:class:`~linkelf.profiles.base.ProcedureOverride` that has a ``method``
(:func:`linkelf.profiles.standard.profile_methods`, :meth:`AnnexMethods.with_method`). Without a
profile the statistical engine infers the annex from the sheet's parameters (:func:`infer_annex`): an Rx FFE
(MMSE or not) means Annex 178A; DFE floating-tap groups (N_bg > 0) without one mean Annex 93A as
amended by 802.3ck; otherwise Annex 93A. The annex and methods used are recorded in the result's
provenance. Equation numbers of Annex 178A are those of IEEE P802.3dj D3.3 (a draft).

**Where the statistical engine and the text of Annex 178A differ** (read subclause by subclause against
P802.3dj D3.3): each difference is a switch of :class:`TextSwitches`, registered in :data:`TEXT_SWITCHES` with its
subclause, the reference form (the engine's before the reading, that of the reference implementation it was checked
against) and the text's. On, a switch follows the text there; off, the reference form.

What a run takes (:func:`text_switches_default`): a run whose annex is ``"178A"`` follows the text for all eight,
:class:`TextSwitches`'s defaults (for seven, for the eighth, the joint placement
of the Rx FFE's floating tap groups, ``rx_ffe_banks_joint``). A run whose annex is not ``"178A"`` takes every switch
off (:meth:`TextSwitches.none`). A run asks for any other mix with
``text_switches`` of :func:`~linkelf.engines.statistical.setup.sheet_setup` or :func:`~linkelf.system.lower.lower`
(:func:`as_text_switches`), which is then taken as it is. The minimum-MSE choice of the transmitter's equalizer (178A.1.8) is
not a switch but an optimizer a run asks for: :class:`~linkelf.engines.statistical.min_mse.MinimumMseSearch`.
"""

from __future__ import annotations

from dataclasses import dataclass, fields, replace
from typing import NamedTuple

import numpy as np

__all__ = ["ANNEXES", "PROCEDURES", "METHODS", "AnnexMethods", "infer_annex", "annex_methods", "TextSwitch",
           "TEXT_SWITCHES", "TextSwitches", "as_text_switches", "text_switches_default"]

#: the annexes a profile can name
ANNEXES = ("93A", "93A+ck", "178A")

#: the procedures whose method a profile chooses (the fields of :class:`AnnexMethods` besides ``annex``)
PROCEDURES = ("fom_xtalk", "dfe_bank_placement", "noise_placement")

#: the named methods of each procedure
METHODS = {"fom_xtalk": ("worst_phase", "spectral"),
           "dfe_bank_placement": ("contiguous", "ck_greedy"),
           "noise_placement": ("slicer", "physical")}


def _truth(x) -> bool:
    a = np.asarray(x)
    return bool(a.size) and bool(np.all(a != 0)) if a.dtype != object else bool(x)


@dataclass(frozen=True)
class AnnexMethods:
    """The procedures an annex selects.

    ``fom_xtalk``: ``"worst_phase"`` (93A-33/34) or ``"spectral"`` (the frequency-domain ICN integral, 178A);
    ``dfe_bank_placement``: ``"contiguous"`` or ``"ck_greedy"`` (:func:`linkelf.core.signal.dsp.taps.floating_dfe`);
    ``noise_placement``: ``"slicer"`` (93A's definitions) or ``"physical"`` (178A's)."""

    annex: str
    fom_xtalk: str
    dfe_bank_placement: str
    noise_placement: str

    def with_method(self, procedure: str, method: str) -> "AnnexMethods":
        """These methods with ``procedure`` done by ``method`` (the annex stays as named).

        Examples
        --------
        >>> annex_methods("178A").with_method("noise_placement", "slicer").noise_placement
        'slicer'
        """
        if procedure not in PROCEDURES:
            raise ValueError(f"procedure must be one of {PROCEDURES}, not {procedure!r}")
        if method not in METHODS[procedure]:
            raise ValueError(f"{procedure} must be one of {METHODS[procedure]}, not {method!r}")
        return replace(self, **{procedure: method})

    def as_dict(self) -> dict:
        """``{procedure: method}`` for :data:`PROCEDURES`.

        Examples
        --------
        >>> annex_methods("93A").as_dict()
        {'fom_xtalk': 'worst_phase', 'dfe_bank_placement': 'contiguous', 'noise_placement': 'slicer'}
        """
        return {p: getattr(self, p) for p in PROCEDURES}


def infer_annex(par) -> str:
    """The annex a run's parameters follow: ``"178A"``, ``"93A+ck"`` or ``"93A"``.

    Parameters
    ----------
    par : linkelf.core.parameters.Parameters

    Returns
    -------
    str
        ``"178A"`` with an Rx FFE (``par.ffe.use``, MMSE or not); ``"93A+ck"`` with DFE floating-tap
        groups (``par.dfe.n_bg`` > 0) and no Rx FFE; ``"93A"`` otherwise.

    Examples
    --------
    >>> from linkelf.core.parameters import Parameters
    >>> par = Parameters()
    >>> par.dfe.n_bg, par.ffe.use = 0, 1
    >>> infer_annex(par)
    '178A'
    >>> par.dfe.n_bg, par.ffe.use = 3, 0
    >>> infer_annex(par)
    '93A+ck'
    >>> par.dfe.n_bg = 0
    >>> infer_annex(par)
    '93A'
    """
    if _truth(0 if par.ffe.use is None else par.ffe.use) or _truth(0 if par.run.rx_ffe_with_mmse is None else par.run.rx_ffe_with_mmse):
        return "178A"
    n_bg = np.asarray(0 if par.dfe.n_bg is None else par.dfe.n_bg, dtype=float)
    if n_bg.size and float(np.max(n_bg)) > 0:
        return "93A+ck"
    return "93A"


def annex_methods(annex) -> AnnexMethods:
    """The methods ``annex`` selects (see the module table).

    ``annex`` may also be an :class:`AnnexMethods` already (returned as is), so a caller that takes an
    annex also takes a profile's resolved methods (:func:`linkelf.profiles.standard.profile_methods`).

    Examples
    --------
    >>> annex_methods("93A+ck").dfe_bank_placement, annex_methods("93A").fom_xtalk
    ('ck_greedy', 'worst_phase')
    >>> m = annex_methods("178A").with_method("noise_placement", "slicer")
    >>> annex_methods(m) is m
    True
    """
    if isinstance(annex, AnnexMethods):
        return annex
    if annex == "93A":
        return AnnexMethods("93A", "worst_phase", "contiguous", "slicer")
    if annex == "93A+ck":
        return AnnexMethods("93A+ck", "worst_phase", "ck_greedy", "slicer")
    if annex == "178A":
        return AnnexMethods("178A", "spectral", "contiguous", "physical")
    raise ValueError(f"annex must be one of {ANNEXES}, not {annex!r}")


# ------------------------------------------------------------------ Annex 178A: where the engine and the text differ

class TextSwitch(NamedTuple):
    """One difference between the statistical engine and the text of Annex 178A (IEEE P802.3dj D3.3, a draft)."""

    subclause: str  #: where the text says it, with its equations
    today: str  #: the reference form: what the engine does with the switch off
    text: str  #: what the text says, which the engine does with the switch on
    quirk: str  #: the id of the reference form


#: the switches of :class:`TextSwitches`, by field name, each with its subclause, the reference form, the text's (paraphrased) and
#: the reference form's id
TEXT_SWITCHES = {
    "clip_probability_halved": TextSwitch(
        "178A.1.7.6, Equation (178A-29); 178A.1.9.3",
        "the quantization clipping amplitude is where the lower tail of the noisy signal reaches P_qc",
        "the clipping amplitude V_qc is where the cumulative distribution of the noisy signal at -V_qc is P_qc / 2",
        "a178-clip-probability-full-pqc"),
    "clip_noise_dual_dirac": TextSwitch(
        "178A.1.7.6, Equation (178A-31)",
        "the Gaussian noise of the clipping amplitude holds the random jitter's part of S_jn only",
        "sigma_ga holds S_jn whole: the dual-Dirac jitter and the random jitter, Equation (178A-24)",
        "a178-clip-noise-random-jitter"),
    "final_clip_from_input_noise": TextSwitch(
        "178A.1.9.3, Equations (178A-43), (178A-44); 178A.1.7.6, Equation (178A-30)",
        "the step of the final quantization noise comes from the signal at the quantizer convolved with the whole interference "
        "and noise at the output of the feed-forward filter (residual ISI, crosstalk, jitter, Gaussian noise)",
        "the step comes from the signal convolved with p_n, the noise at the input of the discrete-time equalizer: each "
        "crosstalk path's interference there, the dual-Dirac jitter there and a Gaussian of sigma_gn (S_rn, S_tn, the random "
        "jitter's S_jn and S_in), never the victim's residual ISI",
        "a178-final-clip-after-ffe"),
    "isi_with_solved_dfe": TextSwitch(
        "178A.1.9.3, Equation (178A-42); 178A.1.10.3, Equation (178A-56)",
        "the residual ISI subtracts the equalized pulse's post-cursors, each clipped to its feedback limit",
        "the residual ISI subtracts the feedback coefficients b_lim the minimum-MSE solve of 178A.1.8.1 gave",
        "a178-isi-clipped-cursors"),
    "rx_ffe_banks_joint": TextSwitch(
        "178A.1.8.1",
        "the floating tap groups are placed one at a time, each where the figure of merit is highest",
        "the floating tap indices are those that minimize the mean-squared error, every group together, contiguous within a "
        "group and overlapping no fixed tap or other group",
        "a178-rxffe-banks-greedy"),
    "mlse_added_gaussian_noise": TextSwitch(
        "178A.1.10.1, Equations (178A-52), (178A-53)",
        "the noise with the added receiver noise is the interference and noise PDF scaled by Delta COM_an",
        "the added noise is Gaussian, g_an S_rn |H_rxffe|^2, added to sigma_G, with g_an the value that raises the noise and "
        "interference amplitude at DER_0 by Delta COM_an",
        "a178-mlse-scaled-pdf"),
    "mlse_whatever_der": TextSwitch(
        "178A.1.10, Equation (178A-49)",
        "the sequence detector's gain is taken only where the DFE's detector error ratio at A_s is at most DER_CDR",
        "the modification of COM_DFE is computed whatever the DFE's error ratio, then floored at COM_DFE",
        "a178-mlse-der-gate"),
    "mlse_one_feedback_tap": TextSwitch(
        "178A.1.10",
        "with a sequence detector, COM_DFE has the parameter set's number of feedback taps",
        "COM_DFE is computed with N_b set to 1",
        "a178-mlse-nb"),
}


@dataclass(frozen=True)
class TextSwitches:
    """Switches of the statistical engine toward the text of Annex 178A (IEEE P802.3dj D3.3, a draft).

    On, a switch follows the text there; off, it keeps the reference form, the engine's before the reading
    (:data:`TEXT_SWITCHES` gives the subclause and both forms). The defaults are what a run whose annex is ``"178A"``
    takes in clean mode: every switch the text's way (for seven, which defaulted to False before it, for ``rx_ffe_banks_joint``, which defaulted to False until then), so the defaults equal
    :meth:`all`. :meth:`none` is every switch off, which a run of any other annex takes (:func:`text_switches_default`); :meth:`all` is every switch on. A run takes them as ``text_switches`` (:func:`as_text_switches`); the statistical engine reads
    them from ``par.run.text_switches``, set only when one is on (unset, every switch is off).

    Examples
    --------
    >>> TextSwitches().applied() == tuple(TEXT_SWITCHES), TextSwitches() == TextSwitches.all()
    (True, True)
    >>> TextSwitches(rx_ffe_banks_joint=False).rx_ffe_banks_joint, TextSwitches.none().any()
    (False, False)
    >>> TextSwitches.only(["clip_probability_halved"]).applied()
    ('clip_probability_halved',)
    >>> len(TextSwitches.all().applied()) == len(TEXT_SWITCHES)
    True
    """

    clip_probability_halved: bool = True  #: 178A.1.7.6, 178A-29 (default the text's)
    clip_noise_dual_dirac: bool = True  #: 178A-31 (default the text's)
    final_clip_from_input_noise: bool = True  #: 178A.1.9.3, 178A-43, 178A-44 (default the text's)
    isi_with_solved_dfe: bool = True  #: 178A-42 (default the text's)
    rx_ffe_banks_joint: bool = True  #: 178A.1.8.1 (default the text's; the reference form until then)
    mlse_added_gaussian_noise: bool = True  #: 178A.1.10.1, 178A-52, 178A-53 (default the text's)
    mlse_whatever_der: bool = True  #: 178A.1.10, 178A-49 (default the text's)
    mlse_one_feedback_tap: bool = True  #: 178A.1.10 (default the text's)

    @classmethod
    def all(cls) -> "TextSwitches":
        """Every switch the text's way, the joint placement included."""
        return cls(**{f.name: True for f in fields(cls)})

    @classmethod
    def none(cls) -> "TextSwitches":
        """Every switch off: the reference form of each, the engine's before the reading."""
        return cls(**{f.name: False for f in fields(cls)})

    @classmethod
    def only(cls, names) -> "TextSwitches":
        """The switches ``names`` the text's way, every other off.

        Raises
        ------
        ValueError
            A name that is not a switch.
        """
        names = tuple(names)
        unknown = [n for n in names if n not in TEXT_SWITCHES]
        if unknown:
            raise ValueError(f"not switches of TextSwitches: {unknown}; they are {tuple(TEXT_SWITCHES)}")
        return replace(cls.none(), **{n: True for n in names})

    def applied(self) -> tuple[str, ...]:
        """The names of the switches that are on, in the order of :data:`TEXT_SWITCHES`."""
        return tuple(n for n in TEXT_SWITCHES if getattr(self, n))

    def any(self) -> bool:
        """Whether any switch is on."""
        return bool(self.applied())


def as_text_switches(x) -> TextSwitches | None:
    """A run's ``text_switches`` as :class:`TextSwitches`: ``"all"``, an iterable of switch names (those on, every other off), or one
    already. None stays None: the run's default, which depends on its annex (:func:`text_switches_default`).

    Examples
    --------
    >>> as_text_switches(None) is None, as_text_switches("all").rx_ffe_banks_joint
    (True, True)
    >>> as_text_switches(["mlse_whatever_der"]).applied()
    ('mlse_whatever_der',)
    >>> as_text_switches([]).any()
    False
    >>> as_text_switches("nothing")
    Traceback (most recent call last):
    ValueError: text_switches must be None, "all", switch names or a TextSwitches, not 'nothing'
    """
    if x is None or isinstance(x, TextSwitches):
        return x
    if isinstance(x, str):
        if x == "all":
            return TextSwitches.all()
        raise ValueError(f'text_switches must be None, "all", switch names or a TextSwitches, not {x!r}')
    return TextSwitches.only(x)


def text_switches_default(annex, reference=()) -> TextSwitches:
    """The switches a run takes when it names none: for annex ``"178A"`` :class:`TextSwitches`'s defaults
    (every switch the text's way, the joint placement of the floating Rx FFE groups included) with each switch named in
    ``reference`` at its reference form; for any other annex every switch off (:meth:`TextSwitches.none`).

    Parameters
    ----------
    annex : str or AnnexMethods
        The run's annex (:data:`ANNEXES`), or its methods.
    reference : iterable of str
        Switches whose reference form the run takes (none by default).

    Returns
    -------
    TextSwitches

    Raises
    ------
    ValueError
        An annex that is not one of :data:`ANNEXES`, or a name that is not a switch.

    Examples
    --------
    >>> text_switches_default("178A") == TextSwitches(), text_switches_default("93A+ck") == TextSwitches.none()
    (True, True)
    >>> text_switches_default("178A", reference=["mlse_whatever_der"]).mlse_whatever_der
    False
    >>> text_switches_default("178A").rx_ffe_banks_joint, text_switches_default("178A", reference=["rx_ffe_banks_joint"]).rx_ffe_banks_joint
    (True, False)
    """
    name = annex.annex if isinstance(annex, AnnexMethods) else annex
    if name not in ANNEXES:
        raise ValueError(f"annex must be one of {ANNEXES}, not {annex!r}")
    reference = tuple(reference)
    unknown = [n for n in reference if n not in TEXT_SWITCHES]
    if unknown:
        raise ValueError(f"not switches of TextSwitches: {unknown}; they are {tuple(TEXT_SWITCHES)}")
    if name != "178A":
        return TextSwitches.none()
    return replace(TextSwitches(), **{n: False for n in reference})

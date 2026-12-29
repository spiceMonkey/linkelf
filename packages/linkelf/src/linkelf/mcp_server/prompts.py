"""The server's prompts: the workflows a user starts by name, each a message that tells the assistant which tools to call and in what
order.

A prompt is the protocol's portable form of know-how: every client that shows prompts shows these (Claude Code as slash commands). Each
is a :class:`PromptSpec`, its arguments text, as the protocol has them; :func:`get_prompt` fills one in. A prompt says what to do, what
to ask the user for, and how to report; it holds no figure of its own, and names the guide page that explains the workflow
(``linkelf://guide/<page>``). Like the tools, the prompts need no MCP SDK to be read or tested.
"""

from __future__ import annotations

from dataclasses import dataclass

from linkelf.mcp_server.library import ToolError

__all__ = ["PromptSpec", "PROMPTS", "PROMPT_NAMES", "get_prompt"]


@dataclass(frozen=True)
class PromptSpec:
    """One prompt.

    Attributes
    ----------
    name, title, description : str
    arguments : tuple of (str, str, bool)
        Each argument's name, what it is, and whether it is required.
    text : str
        The message, ``{argument}`` where an argument goes.
    missing : dict
        What stands for an argument left out.
    """

    name: str
    title: str
    description: str
    arguments: tuple
    text: str
    missing: dict


_REPORT = ("Report every figure as simulated, give the result's warnings as they are, and say what was not run. Start a run above the "
           "server's threshold only once I have agreed to its estimate. Wait for each job with job_status and wait_s until it has ended.")

PROMPTS = (
    PromptSpec(
        "judge_channel", "Judge a channel against a PMD",
        "Read a channel's Touchstone files and report what a PMD's clause requires of it: its loss, its ERL and, with the clause's config "
        "sheet, the clause's channel row.",
        (("pmd", "The PMD, as pmd/802.3ck-KR (list_profiles family='pmd' gives them)", True),
         ("thru", "The through channel's .s4p file, its whole path", True),
         ("crosstalk", "The crosstalk files, far-end and near-end, their whole paths", False),
         ("sheet", "The clause's config sheet, its whole path", False)),
        "Judge my channel against {pmd}.\n"
        "Through file: {thru}\nCrosstalk files: {crosstalk}\nConfig sheet: {sheet}\n\n"
        "1. Read the PMD's channel rows with describe_profile {pmd}.\n"
        "2. load_channel with the files, its loss read at half the clause's signaling rate (nyquist_ghz).\n"
        "3. judge_pmd with the channel as subject, estimate_only=true first: it names the tests that will run and what the others lack. "
        "Where it refuses the files' reference impedance, ask me before you renormalize them.\n"
        "4. With a config sheet: create_link from='reference' on the sheet's profile and the channel, and give it as the subject's sheet for "
        "the clause's own channel row; that search is long, so tell me its estimate.\n"
        "5. Give me the rows with their measured values, limits and margins, the ones that fail first, and the verdict in the report's words. "
        "The channel's rows alone do not make the PMD compliant: the transmitter's and receiver's rows are not run.\n\n" + _REPORT,
        {"crosstalk": "none given: ask me whether there are any", "sheet": "none given"}),
    PromptSpec(
        "design_receiver", "Choose a receiver's settings for a link",
        "Search a link's receiver settings, check the settings found in the other engine and say what limits the link.",
        (("link", "The link: a handle (link-...), a reference design (design/nrz-25g-reference), or a description of it", True),
         ("target", "The bit error ratio to reach", False)),
        "Choose the receiver settings for this link: {link}\nTarget bit error ratio: {target}\n\n"
        "1. Make or describe the link, and check_link: a link with a curve that is not linear runs in the time domain only.\n"
        "2. A reference design's run searches its receiver itself: run analysis='ber'. For a link of blocks, choose the knobs to search from "
        "describe_link (the CTLE's index, the sampling phase, the taps) and say which you left out; then optimize. For a link on a config "
        "sheet, optimize with no knobs searches all its sheet permits.\n"
        "3. Run the link found in the time domain too, where it counts enough errors to say anything, and compare the two.\n"
        "4. Read the noise budget: name the largest terms, and vary the one that matters with sweep to show what it costs.\n"
        "5. Tell me the settings, the bit error ratio against the target, and what limits the link.\n\n" + _REPORT,
        {"target": "the design's own, or ask me"}),
    PromptSpec(
        "compare_engines", "Compare the two engines at one point",
        "Run a linear link in the statistical engine and in the time domain at the same settings, and say whether they agree within the "
        "count's interval.",
        (("link", "The link: a handle (link-...) or a reference design (design/nrz-25g-reference)", True),
         ("n_symbols", "How many symbols to count in the time domain", False)),
        "Compare LinkElf's two engines on this link: {link}\nSymbols to count: {n_symbols}\n\n"
        "1. check_link: both engines must run it. A link with a curve that is not linear runs in the time domain only; say so and stop.\n"
        "2. run analysis='ber' in the statistical engine.\n"
        "3. Choose the count: some 100 errors need about 100 / BER bits. Where the bit error ratio is too low for a count to see an error, say "
        "that the count can only bound it, and offer a harder point (more loss, more noise) where both can be read.\n"
        "4. run the time domain at the same settings (settings_from=<the first job> on a reference design).\n"
        "5. compare_results, and say whether the statistical figure lies in the count's 99 % interval.\n\n" + _REPORT,
        {"n_symbols": "choose it from the first run's bit error ratio"}),
    PromptSpec(
        "optical_margin", "An optical link's sensitivity and power margin",
        "The receiver sensitivity and power margin of an optical reference design, with its transmitter's test, at the design point or over a "
        "condition.",
        (("design", "The design, as design/pam4-100g-pluggable (list_profiles family='design' gives them)", True),
         ("condition", "What to vary, if anything: fiber length, a corner", False)),
        "Give me the receiver sensitivity and power margin of {design}.\nWhat to vary: {condition}\n\n"
        "1. create_link from='profile', and a second link of its transmitter alone (options {{'part': 'transmitter'}}).\n"
        "2. run analysis='sensitivity' with engine='time_domain' on the link, and tdecq (PAM4) or tdec (NRZ) on the transmitter. A design for "
        "exploration may have no such run or no transmitter alone: the refusal names what gives its margin instead (analysis='ber', or a "
        "sweep of it).\n"
        "3. To vary a condition, sweep it (vary='design_value' or 'option'); each point searches the receiver again, so its estimate comes "
        "first and I decide.\n"
        "4. Lead with the bit error ratio against its target, the received OMA, the sensitivity (OMA at the target), the power margin and the "
        "transmitter's TDECQ or TDEC against its limit. Say where a figure is an extrapolation and not a count.\n\n" + _REPORT,
        {"condition": "nothing: the design point"}),
    PromptSpec(
        "bathtub", "A bathtub",
        "How far a link's sampling phase and its slicer level may move before the bit error ratio passes a target, with the plots.",
        (("link", "The link: a handle (link-...) or a reference design (design/nrz-25g-reference)", True),
         ("target", "The bit error ratio to read the opening at", False)),
        "Draw me the bathtub of this link: {link}\nRead its opening at: {target}\n\n"
        "1. describe_link for its sampler, its samples per UI, and its routes: whether a clock recovery times the sampler. check_link for the "
        "engines that run it: a linear link's distribution at the slicer comes from the statistical engine.\n"
        "2. run analysis='ber', and plot kind='bathtub': the bathtub in voltage at the slicer.\n"
        "3. Where a clock recovery times the sampler, the loop sets the phase and a sweep of it shows nothing: give the eye's width at the "
        "target (eye_width_ui) and plot kind='eye' where the result has them.\n"
        "4. Where none does, sweep analysis='ber', vary='setting', name='<sampler>.phase_samples', values across one UI about the phase the "
        "link holds, fine near the edges; plot kind='sweep', and read the phases where the ratio crosses the target between the points of "
        "the table.\n"
        "5. Give me the opening in UI and in volts, and say that the receiver's other settings were held.\n\n" + _REPORT,
        {"target": "the design's target, or 1e-12"}),
)

#: the prompts' names, in the order of :data:`PROMPTS`
PROMPT_NAMES = tuple(p.name for p in PROMPTS)


def get_prompt(name: str, arguments: dict | None = None) -> tuple[PromptSpec, str]:
    """``(prompt, message)``: the prompt ``name`` with its arguments filled in.

    Raises
    ------
    ToolError
        No such prompt, an argument it does not take, or a required one left out.

    Examples
    --------
    >>> spec, text = get_prompt("bathtub", {"link": "design/nrz-25g-reference"})
    >>> text.splitlines()[0], text.splitlines()[1]
    ('Draw me the bathtub of this link: design/nrz-25g-reference', "Read its opening at: the design's target, or 1e-12")
    """
    spec = next((p for p in PROMPTS if p.name == name), None)
    if spec is None:
        raise ToolError(f"no prompt {name!r}; the prompts are {list(PROMPT_NAMES)}")
    given = {k: str(v).strip() for k, v in (arguments or {}).items() if v is not None and str(v).strip()}
    names = [a for a, _, _ in spec.arguments]
    unknown = sorted(set(given) - set(names))
    if unknown:
        raise ToolError(f"{name} takes the arguments {names}, not {unknown}")
    lacking = [a for a, _, required in spec.arguments if required and a not in given]
    if lacking:
        raise ToolError(f"{name} needs {lacking}")
    return spec, spec.text.format(**{**spec.missing, **given})

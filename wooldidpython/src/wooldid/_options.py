"""Option normalisation: the checks and defaults applied before estimation.

:func:`finalize_options` applies every rule the Stata command applies to its
options before it builds the sample, in the command's own order, which decides
the error a call with several mistakes reports.  A few of those rules read the
data (the sign of the outcome under ``poisson`` and of the weights, the contents
of a ``lattice()`` or ``cfxlattice()`` variable); they run at their place in that
order when a :class:`ValidationData` is given, and are skipped otherwise (a
replication, whose observed run has already passed them).
"""

from __future__ import annotations

import re
from types import SimpleNamespace
from typing import Any, Callable, Dict, List, Optional, Sequence, Union

import numpy as np
import pandas as pd

from ._errors import WooldidError, WooldidNotImplementedError

__all__ = ["finalize_options", "markout_screen", "ValidationData", "NOT_PORTED", "stata_number", "LATTICE_TYPES"]

# options of the Stata command that this implementation refuses rather than
# silently ignores; filled in as features land
NOT_PORTED: Dict[str, str] = {
    "update": "update installs the Stata package and has no counterpart here",
}
# nofastcollapse is accepted and changes no estimate: the Stata command evaluates its effects
# on one row per cell unless it is given, and this implementation always computes them from
# every row of the estimation sample, which is what nofastcollapse asks for.  It does turn
# off the caution that comes with the collapse (``_subgroups.collapse_caution``), as in Stata

LATTICE_TYPES = (
    "all", "baseTreated", "baseTreatedPost", "baseTreatedPre", "baseTreatedRef",
    "byCohort", "byTime", "byCohortByTime", "byTreated", "byTreatedByTime", "byTtre", "byTtreByTime",
)
CONTREAT_CONTROL_TYPES = ("byTreated", "byTtre", "byCohort", "byTime", "basic", "untreatedZero")

_PERMUTE_COMPANIONS = (
    ("permreps", "permreps()"), ("permexact", "permexact"), ("permtstat", "permtstat"), ("permtci", "permtci"),
    ("permstrata", "permstrata()"), ("permprobs", "permprobs()"), ("permsave", "permsave()"),
    ("permanalyticse", "permanalyticse"), ("permabsp", "permabsp"), ("permside", "permside()"),
    ("permstepdown", "permstepdown"), ("permonsetcohorts", "permonsetcohorts"),
)

_RI_COMPANIONS = (
    ("riexact", "riexact"), ("ritstat", "ritstat"), ("ristrata", "ristrata()"),
    ("riprobs", "riprobs()"), ("risave", "risave()"), ("riabs", "riabs"), ("riside", "riside()"),
)

_NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")


def stata_number(text: str) -> Optional[float]:
    """The value of a token Stata's ``confirm number`` accepts, or None.

    A number in decimal or scientific notation with an optional sign.  A missing
    value (``.``) is not a number to ``confirm number``, and the Python spellings
    Stata does not read (``1_0``, ``inf``, ``nan``, ``0x1``) are refused.
    """
    tok = text.strip()
    if _NUMBER.fullmatch(tok):
        return float(tok)
    return None


def _refuse(text: str, rc: int = 198) -> None:
    raise WooldidError(text, rc=rc)


def _stop(o: SimpleNamespace) -> str:
    """The full stop the current Stata command's messages end with (the earlier
    interface's texts of two of them had none)."""
    return "." if getattr(o, "current_syntax", True) else ""


def _optional_module(name: str):
    """The package module ``name``, or None when it is not part of this installation."""
    import importlib

    try:
        return importlib.import_module(f"wooldid.{name}")
    except ModuleNotFoundError as exc:
        if exc.name != f"wooldid.{name}":
            raise
        return None


class ValidationData:
    """The data the parse-time screens read.

    ``if_exp``/``if_values`` give the user's condition; a screen looks at the rows
    where it equals exactly 1 (all rows without one), as the Stata command's
    ``assert ... if (exp) == 1`` does.  A screen whose expression cannot be
    evaluated fails, as a captured ``assert`` does.
    """

    def __init__(
        self,
        data: pd.DataFrame,
        y: str,
        ttre: str,
        if_exp: Optional[str] = None,
        if_values: Optional[np.ndarray] = None,
        w_exp: Optional[str] = None,
        i: Optional[str] = None,
        t: Optional[str] = None,
    ) -> None:
        self.data = data
        self.y = y
        self.ttre = ttre
        self.if_exp = if_exp
        self.if_values = if_values
        self.w_exp = w_exp
        # the cohort and time variables (read by the resampling engines' screens)
        self.i = i
        self.t = t

    def column(self, text: str) -> np.ndarray:
        """A variable the command names (the outcome, the onset, a clustering variable):
        the column of exactly that name, whatever the name."""
        from ._expr import evaluate, numeric_column

        text = text.strip()
        if text in self.data.columns:
            return numeric_column(self.data, text)
        return evaluate(text, self.data)

    def expression(self, text: str) -> np.ndarray:
        """Text standing where an expression may stand (the condition, the weight)."""
        from ._expr import evaluate, names_column, numeric_column

        text = text.strip()
        if names_column(text, self.data):
            return numeric_column(self.data, text)
        return evaluate(text, self.data)

    def rows(self) -> np.ndarray:
        """The rows where the ``if`` condition equals exactly 1."""
        if self.if_values is not None:
            return np.asarray(self.if_values, dtype=np.float64) == 1
        if self.if_exp:
            return self.expression(self.if_exp) == 1
        return np.ones(len(self.data), dtype=bool)

    def holds(self, bad: Callable[[], np.ndarray]) -> bool:
        """True when ``bad()`` (a row mask of violations) is false on every named row;
        False also when either expression cannot be evaluated (a column that cannot be
        read as numbers is refused)."""
        from ._expr import UnusableColumn

        try:
            with np.errstate(invalid="ignore"):
                return not bool(np.any(self.rows() & bad()))
        except UnusableColumn:
            raise
        except (WooldidError, ValueError, TypeError, KeyError):
            return False

    def is_numeric_variable(self, name: str) -> bool:
        """True for a column Stata would hold as a numeric variable; a column of dates
        is refused here, with a message that says so, since only a number is wanted
        where this is asked."""
        if name not in self.data.columns:
            return False
        from ._expr import dates_error, is_dates, is_numeric

        col = self.data[name]
        if is_dates(col):
            raise dates_error(name)
        return is_numeric(col)

    def abbreviation_of(self, name: str) -> List[str]:
        """The columns ``name`` would abbreviate in Stata (names it is a prefix of)."""
        return [c for c in map(str, self.data.columns) if c.startswith(name) and c != name]


def _ptpcheck(o: SimpleNamespace) -> None:
    """The pretrendpower() request screen (the Stata command's wooldid_ptpcheck)."""
    name = "pretrendtest" if o.pretrendtest else "pretrendpower"
    if o.impvalues:
        _refuse(f"Error: {name}() is not compatible with impvalues.")
    if o.current_syntax:
        # timetrends absorbs a linear trend in each cohort's path, so the trends the
        # diagnostics hypothesize cannot appear in the coefficients they read
        if o.timetrends:
            _refuse("Error: pretrendtest() is not compatible with timetrends.")
        # the families tested are those of att and att_it (ame and ame_it under contreat()),
        # read from the estimands as typed (with none typed the run defaults to att)
        if not (o.att or o.att_it) and (o.att_i or o.att_itime):
            _refuse("Error: pretrendtest() requires att or att_it.")
    if not o.esfixedbaseperiod:
        _refuse(f"Error: {name}() requires esfixedbaseperiod.")
    if o.esprelength <= 0:
        _refuse(f"Error: {name}() requires esprelength() of at least 1.")
    for level in o.pretrendpower:
        if not np.isfinite(level):
            _refuse(f"Error: {name}() power levels must be integers in (5,100).")
        if 0 < level < 1:
            _refuse(f"Error: {name}() takes power levels in percent terms (for example 80, not .8).")
        if level != int(level) or level <= 5 or level >= 100:
            _refuse(f"Error: {name}() power levels must be integers in (5,100).")


def _lattice_words(o: SimpleNamespace) -> None:
    """A lattice() of more than one word: a type and a quantile count."""
    words = o.lattice.split()
    if len(words) >= 3:
        _refuse("Error: lattice incorrectly specified; requires 2 arguments or a pre-made lattice variable" + _stop(o))
    bad_count = (
        "Error: lattice incorrectly specified; lattice() requires a valid lattice type and an integer number "
        "of quantiles, or a pre-made lattice variable."
    )
    num = stata_number(words[1])
    # a missing value is a number to Stata, and fails the integer test (mod(., 1) is missing)
    if num is None or not np.isfinite(num) or num != int(num):
        _refuse(bad_count)
    if num <= 1:
        _refuse("Error: latticenum must be > 1.")
    if words[0] not in LATTICE_TYPES:
        _refuse(f"Error: {words[0]} is not a valid lattice type.")
    o.latticetype = words[0]
    o.latticenum = int(num)
    o.latticenum_text = words[1]


def _cfxplottypes(o: SimpleNamespace) -> None:
    """Read cfxplottypes() into the plot requests: post, pre and relative periods."""
    o.cfxpost = 0
    o.cfxpre = 0
    rel: List[int] = []
    if not o.cfxplottypes.strip():
        o.cfxplottypes = "post"
    esf = bool(o.esfixedbaseperiod)
    for item in o.cfxplottypes.split():
        if item == "post":
            o.cfxpost = 1
            continue
        if item == "pre":
            # without esfixedbaseperiod or pre-periods, pre is dropped
            if esf or o.esprelength_eff > 0:
                o.cfxpre = 1
            continue
        valid = (
            "Valid cfxplottypes() entries are post, pre, and/or integers specifying relative time periods."
        )
        if stata_number(item) is None:
            _refuse(f"Error: cfxplottypes() contains an unrecognized type: {item}\n{valid}")
        if item.startswith("+"):
            item = item[1:]
        value = stata_number(item)
        if value is None or not np.isfinite(value) or value != int(value):
            _refuse(f"Error: cfxplottypes() contains a missing or non-integer type: {item}\n{valid}")
        k = int(value)
        if not esf or k != o.esrelativeto:
            if k >= 0 and (k <= o.espostlength or esf):
                rel.append(k)
            if k < 0 and (abs(k) <= o.esprelength_eff or esf):
                rel.append(k)
    seen = set()
    o.cfxrelyrlist = [k for k in rel if not (k in seen or seen.add(k))]


def _one_word_lattice(o: SimpleNamespace, data: Optional[ValidationData], repmode: bool) -> None:
    """A lattice() of one word names a variable holding the lattice bins."""
    name = o.lattice.strip()
    if data is not None and name not in data.data.columns:
        from ._syntax import _ALLOW_VARIABLE_ABBREVIATIONS, expand_varlist

        if _ALLOW_VARIABLE_ABBREVIATIONS:
            try:
                names = expand_varlist([name], data.data)
            except WooldidError:
                names = []
            if len(names) == 1:
                name = o.lattice = names[0]
    o.latticevar = name
    if data is None:
        return
    if not data.is_numeric_variable(name):
        if name.lower() in {t.lower() for t in LATTICE_TYPES}:
            _refuse(f"Error: lattice({name}) specifies a lattice type without a quantile count.")
        from ._syntax import _ALLOW_VARIABLE_ABBREVIATIONS

        if name not in data.data.columns and not _ALLOW_VARIABLE_ABBREVIATIONS:
            _abbreviation_check(data, name)
        from ._expr import string_hint

        _refuse(
            "Error: lattice() must contain either an existing numeric variable or a lattice type followed by a "
            "quantile count." + string_hint(data.data, name)
        )
    if o.safetyinput != "off" and not repmode:
        ok = data.holds(lambda: _not_count(data.column(name)))
        if not ok:
            _refuse("Error: the lattice() variable must contain only non-negative integers.", rc=411)


def _not_count(x: np.ndarray) -> np.ndarray:
    """Rows that are neither a non-negative integer nor missing."""
    with np.errstate(invalid="ignore"):
        return ~np.isnan(x) & ~((x >= 0) & (np.trunc(x) == x))


def _abbreviation_check(data: ValidationData, name: str) -> None:
    """Refuse, with an explicit message, a name that Stata would read as an
    abbreviation of a variable: this implementation needs full names."""
    cands = data.abbreviation_of(name)
    if len(cands) == 1:
        raise WooldidError(
            f"variable {name} not found; variable names cannot be abbreviated in this implementation "
            f"(write {cands[0]})",
            rc=111,
        )


def _cfxlattice(o: SimpleNamespace, data: Optional[ValidationData], repmode: bool, messages: List[str]) -> None:
    """The cfxlattice() variable's screens (under makecfxplots)."""
    if data is None:
        return
    name = o.cfxlattice.strip()
    if not data.is_numeric_variable(name):
        from ._expr import string_hint

        _refuse("Error: cfxlattice() must specify a numeric variable." + string_hint(data.data, name))
    if o.safetyinput == "off":
        return
    ttre = data.ttre

    def bad() -> np.ndarray:
        onset = data.column(ttre)
        return _not_count(data.column(name)) & ~np.isnan(onset)

    if not data.holds(bad):
        _refuse("Error: the cfxlattice() variable must contain only non-negative integers.", rc=411)
    if not repmode:
        with np.errstate(invalid="ignore"):
            n = int(np.sum(data.rows() & np.isnan(data.column(name)) & ~np.isnan(data.column(ttre))))
        if n > 0:
            messages.append(
                f"Caution: the cfxlattice() variable is missing on {n} observation(s) with a nonmissing treatment "
                "onset; all continuous treatment plots produced exclude these observations."
            )


def _file_options(o: SimpleNamespace) -> None:
    """Parse the current file option grammar, ``name[, replace]``.

    Replacement belongs to each destination.  In particular, permission to
    replace a saved draw file must not allow overwriting a plot as a side effect.
    """
    from ._syntax import OptionSpec, _convert, _strip_quotes

    for name in ("saveplots", "bootsave", "risave"):
        raw = getattr(o, name)
        setattr(o, name + "rep", "")
        if not raw:
            continue
        if not o.current_syntax:
            # The old public interface had a separate replace flag and took
            # a Stata name directly in saveplots().  Preserve that contract
            # under the historical interface.
            if name == "saveplots":
                o.saveplots = _convert(OptionSpec("saveplots", 4, "name"), raw, "saveplots")
            continue
        stem, comma, tail = raw.partition(",")
        stem, tail = _strip_quotes(stem.strip()), tail.strip()
        if not stem or tail not in ("", "replace"):
            kind = "a name" if name == "saveplots" else "a file name"
            _refuse(f"Error: {name}() should only contain {kind} and, optionally, replace.")
        if name == "saveplots":
            stem = _convert(OptionSpec("saveplots", 4, "name"), stem, "saveplots")
        setattr(o, name, stem)
        setattr(o, name + "rep", tail)


def _current_options(o: SimpleNamespace) -> None:
    """Translate current public names to the engines' private historical fields."""
    from ._syntax import OPTION_SPECS

    # Replication builders and callers of this private helper can supply an older
    # option dictionary.  Fill new fields before reading them.
    for name, spec in OPTION_SPECS.items():
        if not hasattr(o, name):
            setattr(o, name, list(spec.default) if isinstance(spec.default, list) else spec.default)
    o.current_syntax = getattr(o, "current_syntax", True)
    try:
        _file_options(o)
    except WooldidError as err:
        # the Stata command reads the file options first of all (wooldid_fnopt), before
        # the variable count and before the line verbose prints as the checks begin
        err.before_checks = True
        raise
    aliases = {
        "pretrendtest": "pretrendpower", "iteffects": "gteffects",
        "randinf": "permute", "riexact": "permexact", "ritstat": "permtstat",
        "ristrata": "permstrata", "riprobs": "permprobs", "risave": "permsave",
        "riabs": "permabsp", "riside": "permside", "bootcitype": "bootdisplay",
    }
    for name, old in aliases.items():
        value = getattr(o, name)
        if value:
            existing = getattr(o, old)
            if existing and existing != value:
                _refuse(f"Error: {name} and its deprecated alias {old} cannot be specified together.")
            setattr(o, old, value)
    if o.contreatelasticity:
        if o.contreatelasticitytype and o.contreatelasticitytype != "dyex":
            _refuse("Error: contreatelasticity conflicts with contreatelasticitytype().")
        o.contreatelasticitytype = "dyex"
    if o.current_syntax:
        o.robust = not bool(o.cluster)
        # The former optional joint-horizon table was removed.  Subgroup
        # equality tests and pretrendtest() have their own independent paths.
        o.jointtests = False
    if o.randinf:
        o.permreps = 0 if o.riexact else (100 if o.reps == -1 else o.reps)
        o.permanalyticse = not o.fastnose or o.ritstat
        o.permonsetcohorts = True
    o.woolcabs = getattr(o, "woolcabs", "")


# the translation as defined above; the historical interface's tests replace it
_CURRENT_OPTIONS = _current_options


def archived_interface() -> bool:
    """True while the historical interface's test hook is installed.

    The hook replaces :func:`_current_options` to select the pre-1.4 defaults, and
    those tests' commands use the pre-1.4 option names, which the public entry point
    otherwise refuses as the Stata command does."""
    return _current_options is not _CURRENT_OPTIONS


def variable_count_screen(n: int, current: bool = True) -> None:
    """The Stata command's refusal of a variable list that is not y i t ttre."""
    if n < 4:
        _refuse("Error: too few variables; specify y i t ttre." if current
                else "Error: command line input should feature all of y i t ttre; too few variables specified.")
    if n > 4:
        _refuse("Error: too many variables; specify only y i t ttre." if current
                else "Error: command line input should feature only y i t ttre; too many variables specified.")


def _woolcontrols(o: SimpleNamespace, data: Optional[ValidationData]) -> None:
    """The numeric varlist and optional full-spelled ``noabsorb`` suboption."""
    if not o.woolcontrols:
        return
    from ._syntax import expand_varlist

    names, comma, suboption = o.woolcontrols.partition(",")
    names, suboption = names.strip(), suboption.strip()
    if not names:
        _refuse("varlist required", rc=100)
    if suboption not in ("", "noabsorb"):
        words = suboption.split()
        unknown = words[0] if words[0] != "noabsorb" else words[1]
        _refuse(f"option {unknown} not allowed")
    if data is not None:
        variables = expand_varlist(names.split(), data.data, allow_abbreviations=True)
    else:
        variables = names.split()
        if any("." in name or "#" in name for name in variables):
            _refuse("factor-variable and time-series operators not allowed", rc=101)
    o.woolcontrols = " ".join(dict.fromkeys(variables))
    if suboption:
        o.woolcabs = suboption


def _fe_notation(typed: Optional[str], data: Optional[ValidationData], repmode: bool) -> None:
    """Refuse continuous main effects and products in ``fe()``
    (:func:`wooldid._syntax.fe_refusal`).  A replication is handed the list the
    observed run has passed and is not read again."""
    if not typed or data is None or repmode:
        return
    from ._syntax import fe_refusal

    verdict = fe_refusal(typed, data.data)
    if verdict == 1:
        _refuse(
            "Error: 'i.x##c.x2' notation not accepted for categorical-continuous interactions in fe(); "
            "please specify such interactions only using 'i.x#c.x2' type notation."
        )
    if verdict == 2:
        _refuse(
            "Error: continuous variables ('c.x') not accepted in fe() unless interacted with a categorical "
            "variable using 'i.x#c.x2' type notation; please place continuous controls in controls()."
        )
    if verdict == 3:
        _refuse(
            "Error: an interaction in fe() may include only one continuous variable. For a product such as "
            "i.g#c.x#c.z, use controls() or generate the product x*z and interact it with i.g in fe()."
        )


def _companion_screens(o: SimpleNamespace) -> None:
    """The stray-companion screens of the bootstrap options and the domains of
    ``rseed()`` and ``dots()``, which ``permute()`` shares (the Stata command's
    wooldid_bootctl, up to its exit when ``bootstrap()`` is not given)."""
    if o.rseed != "":
        seed = stata_number(o.rseed)
        if seed is None or not np.isfinite(seed) or seed != int(seed) or seed < 0 or seed > 2147483647:
            _refuse("Error: rseed() must be an integer between 0 and 2,147,483,647.")
    if o.dots != -1 and o.dots < 0:
        _refuse("Error: dots() must be a nonnegative integer.")
    if not o.bootstrap:
        stray = (
            (o.reps != (-1 if o.current_syntax else 0) and not o.randinf)
            or (o.dots != -1 and not o.permute)
            or (o.rseed != "" and not o.permute and not (o.current_syntax and o.simultaneousbands))
            or bool(o.bootdf or o.bootdisplay or o.boottstat or o.bootsave)
        )
        if stray:
            _refuse("Error: bootstrap options were specified without bootstrap()." + ("" if o.current_syntax else " "))


def markout_screen(o: SimpleNamespace, data: ValidationData) -> None:
    """The first use of the control variables after the option checks: the Stata
    command marks out rows where a variable of ``fe()``, ``controls()`` or
    ``coarsecohortcontrols()`` is missing, which refuses a string variable there, and
    a wildcard in ``coarsecohortcontrols()`` (a string option, whose words are read
    as expressions there: ``c.x*`` gives ``x* invalid name``), and a factor named
    at a list of levels (``i(1 2).g``, split at its blank into words)."""
    terms: List[tuple] = []
    for text, ccc in ((o.fe, False), (o.controls, False), (o.coarsecohortcontrols, True)):
        # fe() and controls() were checked as variable lists; only the words of
        # coarsecohortcontrols() can name nothing or hold a wildcard here
        text = text.replace("#", " ").replace("i.", " ").replace("c.", " ")
        terms += [(term, ccc) for term in text.split()]
    for term, ccc in terms:
        if term.count("(") > term.count(")"):
            # a word of i(1 2).g, which is read as an expression there
            raise WooldidError("too few ')' or ']'", rc=132)
        if ccc and "." not in term and ("*" in term or "?" in term):
            raise WooldidError(f"{term} invalid name", rc=198)
        name = term.rsplit(".", 1)[-1].strip("()")
        if ccc and "." not in term and name not in data.data.columns:
            raise WooldidError(f"{name} not found", rc=111)
        if name in data.data.columns and not data.is_numeric_variable(name):
            from ._expr import string_hint

            raise WooldidError("type mismatch" + string_hint(data.data, name), rc=109)


def finalize_options(
    opts: Dict[str, Any],
    weight_type: str | None,
    repmode: bool = False,
    data_screens: Optional[Callable[[SimpleNamespace], None]] = None,
    data: Optional[ValidationData] = None,
    nvars: Optional[int] = None,
    fe_typed: Optional[str] = None,
) -> SimpleNamespace:
    """Apply the parse-time rules and return the options as a namespace.

    A refusal carries the cautions issued before it (``WooldidError.messages``),
    which the Stata command prints before its error.

    Besides the options themselves the namespace carries what the rules derive:
    ``safetyinput`` (the user's ``safety(off)``, or empty) and ``safety`` (the
    working value, off under ``contreatwithin`` with ``contreat()``);
    ``esprelengthraw`` and ``esprelength_eff`` (raised by one when the fixed
    reference period falls inside the requested pre-period window); ``esposttrip``
    (``"no"`` after ``espostlength(-999)``); ``suppressjointtests``; the default
    estimand (``att``) and ``contreatelasticitytype`` (``dydx``); ``level`` (95
    when not given); ``latticetype``, ``latticenum`` and ``latticenum_text`` (a
    two-word ``lattice()``) or ``latticevar`` (a one-word one); ``cfxpost``,
    ``cfxpre`` and ``cfxrelyrlist`` (the plots ``cfxplottypes()`` asks for);
    and ``parse_messages``, the cautions these rules issue, in order.

    Some rules change options: ``subgroups()`` with pre-periods and no post-period
    sets ``espostlength`` to 1; ``permtci`` implies ``permtstat``; ``cfxplotnose``
    is dropped under ``permtstat`` or ``boottstat``; ``fastnose`` is dropped where
    it is ignored and set under ``permute()`` without studentization;
    ``adversarial`` is dropped when the requested window cannot support it.

    ``data``, when given, lets the rules that read the data run at their place in
    the order; ``data_screens`` is an older form of the same for the outcome and
    weight screens only.  ``nvars``, when given, is the number of variables in the
    command's variable list, refused unless it is four right after the file options
    are read, where the Stata command refuses it.  ``fe_typed`` is ``fe()`` as typed,
    which the notation rule of ``fe()`` reads (with ``data``; not in a replication).
    """
    messages: List[str] = []
    try:
        return _finalize(opts, weight_type, repmode, data_screens, data, messages, nvars, fe_typed)
    except WooldidError as err:
        err.messages = messages + list(err.messages)
        raise


def _finalize(
    opts: Dict[str, Any],
    weight_type: str | None,
    repmode: bool,
    data_screens: Optional[Callable[[SimpleNamespace], None]],
    data: Optional[ValidationData],
    messages: List[str],
    nvars: Optional[int] = None,
    fe_typed: Optional[str] = None,
) -> SimpleNamespace:
    """The body of :func:`finalize_options`; the cautions go to ``messages``."""
    o = SimpleNamespace(**opts)
    _current_options(o)
    if nvars is not None:
        variable_count_screen(nvars, o.current_syntax)
    for name, why in NOT_PORTED.items():
        value = getattr(o, name)
        if value not in (False, "", 0, None, []):
            raise WooldidNotImplementedError(f"option {name}: {why}")
    if weight_type == "iweight":
        raise WooldidError("iweights not allowed", rc=101)

    safety_user = (o.safety or "").strip()
    o.latticetype = ""
    o.latticenum = 0
    o.latticenum_text = ""
    o.latticevar = ""
    o.cfxpost = 0
    o.cfxpre = 0
    o.cfxrelyrlist = []

    if weight_type == "aweight" and o.poisson:
        _refuse("Error: poisson only accepts pweights, not aweights.")
    if o.adversarial and o.impvalues:
        _refuse("Error: adversarial is not allowed with impvalues-type inference.")
    if o.impvalues and not o.cluster:
        _refuse("Error: impvalues requires a cluster() variable.")
    if o.impvalues and len(o.cluster.split()) > 1:
        _refuse("Error: impvalues does not support multi-way clustering.")
    if o.impvalues and o.subgroups:
        _refuse("Error: impvalues is not compatible with subgroups.")
    if o.gteffects and o.contreat:
        name = "iteffects" if o.iteffects else "gteffects"
        _refuse(f"Error: {name} is not available with contreat().")
    # under impvalues the building-block table would keep the stage-1 regression's clustered
    # standard errors and degrees of freedom, under a header that names Ibragimov-Muller inference
    if o.current_syntax and o.iteffects and o.impvalues:
        _refuse("Error: iteffects is not compatible with impvalues.")
    if o.impvalues and o.makecfxplots:
        _refuse("Error: impvalues is not compatible with continuous treatment effects plots.")
    if o.pretrendpower:
        _ptpcheck(o)
    if o.impvalues and o.jointtests:
        _refuse("Error: impvalues is not compatible with the jointtests option.")
    if o.makecfxplots and not o.cfxlattice and not o.lattice:
        _refuse(
            "Error: makecfxplots requires lattice() or cfxlattice()." if o.current_syntax else
            "Error: You requested continuous treatment effects plots, but either didn't specify a cfxlattice "
            "variable or a lattice option."
        )
    if o.oostreatedcontrols < 0:
        _refuse("Error: oostreatedcontrols() may not be a negative integer.")
    if o.anticipation < 0:
        _refuse("Error: anticipation() may not be a negative integer.")
    _woolcontrols(o, data)
    _fe_notation(fe_typed, data, repmode)
    if o.contreat and o.woolcontrols and o.contreat in o.woolcontrols.split():
        _refuse(f"Error: the continuous treatment variable {o.contreat} cannot also be specified in woolcontrols().")
    for case in o.coarsecohortcontrols.split():
        if "c." not in case and "i." not in case:
            _refuse(
                "Error: Your coarse cohort controls do not all specify whether they are continuous or "
                "categorical. You must do this using i. and c. style notation for all variables."
            )
    if o.lattice.strip() and len(o.lattice.split()) != 1:
        _lattice_words(o)
    if o.contreatcontrols.strip():
        words = o.contreatcontrols.split()
        for word in words:
            if word not in CONTREAT_CONTROL_TYPES:
                _refuse(f"Error: {word} is not a valid continuous treatment control type.")
        if "untreatedZero" in o.contreatcontrols and len(words) > 1:
            _refuse("Error: untreatedZero cannot be paired with other control types" + _stop(o))
    if not o.contreatcontrols.strip() and o.contreat:
        _refuse(
            "Error: contreatcontrols type not specified; you must specify this - substantive judgement is "
            "required."
        )
    if o.contreatcontrols.strip() and not o.contreat:
        _refuse(
            "Error: contreatcontrols() requires contreat()." if o.current_syntax else
            "Error: you cannot request continuous treatment controls without specifying a continuous treatment "
            "variable."
        )
    if o.lattice.strip() and not o.contreat:
        _refuse("Error: lattice() has no effect without contreat().")
    if o.contreatelasticity and not o.contreat:
        _refuse("Error: contreatelasticity has no effect without contreat().")

    # the effective safety() value is resolved before any message keyed on it
    o.safetyinput = "off" if safety_user == "off" else ""
    o.safety = o.safetyinput
    if o.contreatwithin and o.contreat:
        o.safety = "off"
    if o.makecfxplots and (o.att_it or o.att_itime or o.att_i):
        text = (
            "Caution: interpretation of continuous treatment effects plots for estimands other than the ATT is "
            "difficult unless i-t cells (and sometimes cohorts i) are wholly contained within lattice bins."
        )
        if o.safety != "off":
            text += "\nAs such, wooldid will not produce these plots unless you specify safety(off)."
        messages.append(text)

    if o.esprelength < 0:
        _refuse("Error: cannot accept negative values of esprelength.")
    # espostlength(-999) asks for no post-treatment horizon where one would otherwise
    # be added on the user's behalf
    o.esposttrip = ""
    if o.espostlength < 0:
        if o.espostlength != -999:
            _refuse("Error: cannot accept negative values of espostlength.")
        o.espostlength = 0
        o.esposttrip = "no"
    if o.subgroups and o.esprelength > 0 and o.espostlength == 0 and o.esposttrip == "":
        o.espostlength = 1
        messages.append(
            "Caution: espostlength set to 1 due to use of subgroups in conjunction with esprelength > 0.\n"
            "Specify espostlength(-999) to override this issue."
        )

    if not o.randinf:
        stray = " ".join(label for name, label in _RI_COMPANIONS if getattr(o, name))
        if stray:
            _refuse(f"Error: {stray} require(s) the randinf() option.")
    if not o.permute:
        stray = " ".join(label for name, label in _PERMUTE_COMPANIONS if getattr(o, name) not in (False, "", 0))
        if stray:
            _refuse(f"Error: {stray} require(s) the permute() option.")
    if o.permute and o.simultaneousbands:
        name = "randinf" if o.randinf else "permute"
        _refuse(f"Error: simultaneousbands is not available under {name}().")
    # permtci's critical value comes from the permuted |t| distribution
    if o.permtci and not o.permtstat:
        o.permtstat = True
    if o.permute and o.permtstat and o.makecfxplots and o.cfxplotnose:
        o.cfxplotnose = False
        name = "ritstat" if o.randinf else "permtstat"
        messages.append(f"Caution: cfxplotnose was dropped; {name} needs the plot cells' standard errors.")
    if o.bootstrap and o.boottstat and o.makecfxplots and o.cfxplotnose:
        o.cfxplotnose = False
        messages.append("Caution: cfxplotnose was dropped; boottstat needs the plot cells' standard errors.")
    # the permutation screens (the Stata command's wooldid_permctl) run here, so their
    # refusals come before every later check and their cautions before the later ones
    if o.permute:
        from . import _permute

        _permute.validate(o, data=data, messages=messages, weight_type=weight_type, repmode=repmode)
    if o.permute and o.fastnose and (o.permtstat or o.permtci or o.permanalyticse):
        o.fastnose = False

    _companion_screens(o)
    if o.current_syntax and o.reps == -1 and (o.bootstrap or (o.randinf and not o.riexact)):
        o.reps = 100
    # the bootstrap screens (wooldid_bootctl beyond its stray-companion part) run here
    if o.bootstrap:
        validate = getattr(_optional_module("_bootstrap"), "validate", None)
        if validate is not None:
            validate(o, data=data, messages=messages, weight_type=weight_type, repmode=repmode)
    if o.bootstrap and o.fastnose and not o.boottstat:
        o.fastnose = False

    if o.poisson and data is not None and not repmode:
        yname = data.y
        if not data.holds(lambda: data.column(yname) < 0):
            _refuse(
                "Error: the outcome variable contains negative values; this is not allowed with poisson.", rc=411
            )
    if data_screens is not None and not repmode:
        data_screens(o)

    if not o.contreatelasticitytype:
        o.contreatelasticitytype = "dydx"

    o.esprelengthraw = o.esprelength
    o.esprelength_eff = o.esprelength
    if o.esfixedbaseperiod and o.esprelength > 0 and abs(o.esrelativeto) <= o.esprelength:
        o.esprelength_eff = o.esprelength + 1

    o.suppressjointtests = not o.jointtests
    if not (o.att or o.att_it or o.att_itime or o.att_i):
        o.att = True

    if o.contreatwithin and o.contreat and "byTime" in o.contreatcontrols:
        if safety_user == "off":
            messages.append(
                "Caution: contreatwithin is specified in conjunction with the byTime contreatcontrol type, a "
                "probably invalid combination."
            )
        else:
            _refuse(
                "Error: contreatwithin is specified with the byTime contreatcontrol type.\n"
                "To proceed anyway in a new estimation run, manually set safety(off) before proceeding."
            )

    if o.makecfxplots:
        _cfxplottypes(o)

    if data is not None and data.w_exp is not None and o.safetyinput != "off" and not repmode:
        wexp = data.w_exp
        if not data.holds(lambda: data.expression(wexp) < 0):
            _refuse("Error: weights must not be negative.", rc=411)

    if o.makecfxplots and not o.contreat:
        _refuse("Error: makecfxplots requires a continuous treatment.")
    if o.lattice.strip() and len(o.lattice.split()) == 1:
        _one_word_lattice(o, data, repmode)
    # read by the run, which issues the caution: the option is inert, not refused
    o.cfxlattice_inert = bool(o.cfxlattice) and not o.makecfxplots
    if o.cfxlattice_inert:
        messages.append("Caution: cfxlattice() has no effect without makecfxplots.")
    if o.cfxlattice and o.makecfxplots:
        _cfxlattice(o, data, repmode, messages)
    if o.esrelativeto != -1 and not o.esfixedbaseperiod:
        messages.append("Caution: esrelativeto() has no effect without esfixedbaseperiod.")

    # fast mode computes no variance, so what needs one is refused; under permute()
    # without studentization fast mode is the default and these are permutation quantities
    o.fastnose_ignored = False
    if o.fastnose:
        if o.impvalues:
            # the Ibragimov-Muller path asks for no regression variance on its own account
            if safety_user != "off":
                messages.append("Caution: fastnose ignored with impvalues.")
            o.fastnose = False
            o.fastnose_ignored = True
        fnperm = bool(o.permute) and not o.permtstat and not o.permanalyticse
        if o.adversarial and not fnperm:
            _refuse("Error: fastnose is not compatible with adversarial.")
        if o.jointtests and not fnperm and not o.current_syntax:
            _refuse("Error: fastnose is not compatible with jointtests.")
        if o.pretrendpower:
            name = "pretrendtest" if o.pretrendtest else "pretrendpower"
            _refuse(f"Error: fastnose is not compatible with {name}().")
        o.suppressjointtests = True
    # an adversarial test the requested window could never support is skipped, not refused
    if o.adversarial:
        pre, post = o.esprelength_eff, o.espostlength
        if pre <= 0 or post <= 0 or (o.timetrends and pre + post + 1 < 3):
            messages.append(
                "Caution: adversarial pre-trend testing was skipped; too few requested event study horizons."
            )
            o.adversarial = False
    # without studentization a permute() run is a fast (no-SE) run
    if o.permute and not o.permtstat and not o.permanalyticse:
        o.fastnose = True

    if o.contreatwithin and not o.contreat:
        _refuse(
            "Error: contreatwithin requires contreat()." if o.current_syntax else
            "Error: you cannot request contreatwithin without specifying a continuous treatment variable via "
            "contreat()."
        )
    if o.contreatelasticitytype not in ("dydx", "dyex"):
        _refuse("Error: contreatelasticitytype() must be dydx or dyex. ")
    if o.contreatpoly < 1:
        _refuse("Error: contreatpoly() must be a positive integer.")
    if safety_user not in ("", "on", "off"):
        _refuse("Error: safety() must be 'on' or 'off'.")
    if o.esfixedbaseperiod and o.esrelativeto > -1:
        _refuse("Error: esrelativeto() must be a negative integer.")
    if o.altmethod_adversarial and not o.adversarial:
        _refuse(
            "Error: altmethod_adversarial modifies the adversarial pre-trends test; specify the adversarial "
            "option as well (or remove altmethod_adversarial)."
        )

    if o.level == 0:
        o.level = 95.0
    level = float(o.level)
    if not (level >= 10 - 1e-9 and level <= 99.99 + 1e-9 and abs(level * 100 - round(level * 100)) <= 1e-9):
        _refuse("Error: level() must be between 10 and 99.99, with up to two digits after the decimal point.")
    o.level = round(level * 100) / 100.0
    # frequency weights are how a replication carries its resample; a user may not give them
    if weight_type == "fweight" and not repmode:
        _refuse("Error: wooldid does not accept fweights. Specify aweights or pweights.")
    o.parse_messages = messages
    return o

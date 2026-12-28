"""The option table and the parser for Stata-style command strings.

``wooldid("y i t ttre [aw=w] if x > 0, att cluster(id) espre(2)", data=df)`` is
parsed here into the same option values the keyword interface takes.  Option
names and their minimum abbreviations are those of the Stata command, and a
command is checked the way Stata's ``syntax`` command checks it, in its order:
the variable list, then the weight, ``if`` and ``in`` qualifiers in the order
they are written, then the options in the order of the command's option table,
and last the options the table does not know (or repeats).  The messages and
return codes are Stata's.

Wherever Stata takes a variable list, the wildcards ``*`` (any characters) and
``?`` (one character) and the range ``a-b`` (the columns from a through b) are
expanded against the data's columns, in column order (Stata's dataset order),
before anything else reads the list, with Stata's messages when nothing matches;
inside a factor-variable term they apply to each factor (``i.g#c.x*``).  A
factor-variable list is rewritten as Stata's ``syntax`` rewrites it (``##``
written out, a repeated term dropped), which fixes the order of the regression's
columns.  Unambiguous variable abbreviations, including Stata's ``~`` notation,
are expanded to full names before the regression is constructed.
"""

from __future__ import annotations

import itertools
import numbers
import re
from dataclasses import dataclass, field
from typing import Any, Dict, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np

from ._errors import WooldidError

__all__ = [
    "OPTION_SPECS",
    "ParsedCommand",
    "parse_command",
    "normalize_options",
    "split_words",
    "parse_numlist",
    "check_variables",
    "check_expression",
    "expand_varlist",
]

# name as written in the Stata syntax line: capitals mark the minimum abbreviation
_SYNTAX = """
att:flag att_it:flag att_itime:flag att_i:flag CLUSter:varlist ROBust:flag IMPvalues:flag
fe:fvvarlist COARSEcohortcontrols:string ccc_absorb:varlist CONTROLs:fvvarlist
INTERactivecontrols:varlist TIMETRENDs:flag SUBgroups:varname
CUSTOMWeightmultiplier:varname ESPRElength:int=0 ESPOSTlength:int=0 SAVEplots:string
POISson:flag OOStreatedcontrols:int=0 ANTICipation:int=0 ESFixedbaseperiod:flag
ESRelativeto:int=-1 safety:string MAKEPlots:flag NOPLOTNOTE:flag MAKECfxplots:flag SUMmarystats:flag
HISTogramcohorteffects:flag regtol:int=9 JOINTtests:flag contreat:varname
CONTREATPoly:int=1 lattice:string LATTICEIGnoreweights:flag CCNOabsorb:flag
CONTREATControls:string VERbose:flag CFXPLOTTypes:string cfxlattice:varname
makecfxplotsbysg:flag cfxplotnose:flag CONTREATELASticitytype:string
CONTREATWithin:flag replace:flag altmethod_adversarial:flag ADVersarial:flag update:flag
PRETRENDPOWer:numlist FASTnose:flag NOFASTCOLLAPSE:flag GTEffects:flag PERMute:string
PERMREPS:int=0 PERMEXact:flag PERMTStat:flag PERMTci:flag PERMSTRata:varname
PERMPRobs:asis PERMSAve:string PERMANalyticse:flag PERMABsp:flag PERMSide:string
PERMSTEPdown:flag PERMONSETcohorts:flag SIMULTaneousbands:flag BOOTstrap:string
reps:int=-1 Level:real=0 dots:int=-1 rseed:string BOOTDf:string BOOTDISPlay:string
BOOTTStat:flag BOOTSAve:string
WOOLControls:string CONTREATELASticity:flag PRETRENDtest:numlist iteffects:flag
randinf:string RIEXact:flag RITstat:flag RISTRata:varname riprobs:asis risave:string
riabs:flag riside:string BOOTCItype:string
"""

# The option table of the current Stata command, in the order of its syntax line, with
# its minimum abbreviations (a name in lower case is typed in full).  The public entry
# point reads a command with this table alone, so an option the Stata command does not
# have is refused as Stata refuses it.
_SYNTAX_CURRENT = """
att:flag att_it:flag att_itime:flag att_i:flag CLUSter:varlist IMPvalues:flag fe:fvvarlist
CONTROLs:fvvarlist WOOLControls:string TIMETRENDs:flag SUBgroups:varname ESPRElength:int=0
ESPOSTlength:int=0 SAVEplots:string POISson:flag OOStreatedcontrols:int=0 ESFixedbaseperiod:flag
ESRelativeto:int=-1 safety:string MAKEPlots:flag NOPLOTNOTE:flag MAKECfxplots:flag
SUMmarystats:flag HISTogramcohorteffects:flag regtol:int=9 contreat:varname CONTREATPoly:int=1
lattice:string LATTICEIGnoreweights:flag CCNOabsorb:flag CONTREATControls:string VERbose:flag
CFXPLOTTypes:string cfxlattice:varname makecfxplotsbysg:flag cfxplotnose:flag
CONTREATELASticity:flag CONTREATWithin:flag update:flag PRETRENDtest:numlist FASTnose:flag
NOFASTCOLLAPSE:flag iteffects:flag randinf:string RIEXact:flag RITstat:flag RISTRata:varname
riprobs:asis risave:string riabs:flag riside:string SIMULTaneousbands:flag BOOTstrap:string
reps:int=-1 level:real=0 rseed:string bootdf:string BOOTCItype:string bootsave:string
"""

# The pre-1.4 option names stay in the full table above for the historical interface,
# which the package's regression tests of the estimation engines use; the public entry
# point refuses them (see ``parse_command(current=True)``).
LEGACY_OPTIONS = frozenset({
    "robust", "coarsecohortcontrols", "ccc_absorb", "interactivecontrols",
    "customweightmultiplier", "anticipation", "jointtests",
    "contreatelasticitytype", "replace", "altmethod_adversarial", "adversarial",
    "pretrendpower", "gteffects", "permute", "permreps", "permexact", "permtstat",
    "permtci", "permstrata", "permprobs", "permsave", "permanalyticse", "permabsp",
    "permside", "permstepdown", "permonsetcohorts", "dots", "bootdisplay", "boottstat",
})
CURRENT_OPTIONS = frozenset({
    "woolcontrols", "contreatelasticity", "pretrendtest", "iteffects", "randinf",
    "riexact", "ritstat", "ristrata", "riprobs", "risave", "riabs", "riside", "bootcitype",
})

# the variable options declared ``numeric`` in the Stata syntax line (fe() and
# controls() are factor varlists, cfxlattice() a plain varname)
_NUMERIC = {
    "cluster", "ccc_absorb", "interactivecontrols", "subgroups", "customweightmultiplier", "contreat",
    "permstrata", "ristrata",
}


@dataclass(frozen=True)
class OptionSpec:
    name: str  # full lower-case name
    min_abbrev: int  # shortest accepted prefix
    kind: str  # flag, int, real, string, asis, name, varname, varlist, fvvarlist, numlist
    default: Any = None
    numeric: bool = False  # a variable option that admits numeric variables only


def _build_specs(table: str = _SYNTAX) -> Dict[str, OptionSpec]:
    specs: Dict[str, OptionSpec] = {}
    for item in table.split():
        head, _, tail = item.partition(":")
        kind, _, default = tail.partition("=")
        caps = len(head) - len(head.lstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ"))
        name = head.lower()
        min_abbrev = caps if caps > 0 else len(name)
        if kind == "flag":
            dflt: Any = False
        elif kind == "int":
            dflt = int(default)
        elif kind == "real":
            dflt = float(default)
        elif kind == "numlist":
            dflt = []
        else:
            dflt = ""
        specs[name] = OptionSpec(name, min_abbrev, kind, dflt, name in _NUMERIC)
    return specs


OPTION_SPECS: Dict[str, OptionSpec] = _build_specs()
# the current Stata command's options, in the order of its syntax line
CURRENT_SPECS: Dict[str, OptionSpec] = _build_specs(_SYNTAX_CURRENT)

# weight words Stata's syntax accepts for [aw fw pw]; iweight is recognised and refused
_WEIGHT_WORDS = {"aweight": "aweight", "fweight": "fweight", "pweight": "pweight", "iweight": "iweight"}
_INT_MAX = 2147483647
_INT_MIN = -2147483648  # Stata's integer option type takes -2^31 through 2^31 - 1
# a Stata name: a letter (any script) or an underscore, then letters, digits and
# underscores, 32 characters at most
_NAME = re.compile(r"[^\W\d]\w{0,31}")
# a column name of the same characters but of any length (a DataFrame's columns may be
# longer than Stata allows); a column named otherwise cannot be written in a variable list
_LONG_NAME = re.compile(r"[^\W\d]\w*")
_NUMBER = re.compile(r"[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?")
_MISSING = re.compile(r"\.[a-z]?")

# Private hook for the historical interface's regression tests.  Production
# calls always use Stata's unambiguous variable-name expansion.
_ALLOW_VARIABLE_ABBREVIATIONS = True


@dataclass
class ParsedCommand:
    varlist: List[str]
    if_exp: Optional[str] = None
    weight_type: Optional[str] = None
    weight_exp: Optional[str] = None
    options: Dict[str, Any] = field(default_factory=dict)
    text: str = ""
    notes: List[str] = field(default_factory=list)  # what Stata prints while parsing
    # coarsecohortcontrols() as typed, before its ranges are written out (the Stata
    # command marks out rows on the typed words, read as expressions)
    ccc_typed: str = ""
    # fe() as typed, before its factor-variable notation is written out
    fe_typed: str = ""
    # Save the values obtained while checking the command, before any rows change.
    if_values: Optional[np.ndarray] = field(default=None, repr=False, compare=False)


def split_words(text: str) -> List[str]:
    """Split on blanks outside parentheses and quotes (Stata's ``gettoken, bind``)."""
    words: List[str] = []
    depth = 0
    quote = False
    cur: List[str] = []
    for ch in text:
        if ch == '"':
            quote = not quote
        if not quote:
            if ch in "([":
                depth += 1
            elif ch in ")]":
                depth -= 1
        if ch.isspace() and depth == 0 and not quote:
            if cur:
                words.append("".join(cur))
                cur = []
        else:
            cur.append(ch)
    if cur:
        words.append("".join(cur))
    return words


def _split_top_level_comma(text: str) -> Tuple[str, str]:
    depth = 0
    quote = False
    for k, ch in enumerate(text):
        if ch == '"':
            quote = not quote
        elif not quote:
            if ch in "([":
                depth += 1
            elif ch in ")]":
                depth -= 1
            elif ch == "," and depth == 0:
                return text[:k], text[k + 1 :]
    return text, ""


def resolve_option_name(typed: str, specs: Optional[Dict[str, OptionSpec]] = None) -> Optional[OptionSpec]:
    """The option a typed (possibly abbreviated) name refers to; None if none.

    ``specs`` is the table to read (the full table when not given).  Option names
    are lower case: ``ATT`` is not ``att``."""
    if specs is not None and specs is not OPTION_SPECS:
        if typed in specs:
            return specs[typed]
        return next((s for s in specs.values() if len(typed) >= s.min_abbrev and s.name.startswith(typed)), None)
    # New full spellings must win over an older longer name with the same prefix
    # (contreatelasticity used to abbreviate contreatelasticitytype()).
    if typed in OPTION_SPECS:
        return OPTION_SPECS[typed]
    ordered = sorted(OPTION_SPECS.values(), key=lambda spec: spec.name not in CURRENT_OPTIONS)
    for spec in ordered:
        if len(typed) >= spec.min_abbrev and spec.name.startswith(typed):
            return spec
    return None


# ------------------------------------------------------------------ value conversion
def _strip_quotes(text: str) -> str:
    t = text.strip()
    if len(t) >= 4 and t.startswith('`"') and t.endswith("\"'"):
        return t[2:-2]
    if len(t) >= 2 and t.startswith('"') and t.endswith('"'):
        return t[1:-1]
    return t


def _stata_real(text: str) -> Optional[float]:
    """A number as Stata's ``real`` option type reads it (a missing value or a
    value too large to hold is missing, ``nan``); None if it is not a number."""
    tok = text.strip()
    if _MISSING.fullmatch(tok):
        return float("nan")
    if _NUMBER.fullmatch(tok):
        value = float(tok)
        return value if np.isfinite(value) else float("nan")
    return None


def _stata_integer(text: str) -> Optional[int]:
    tok = text.strip()
    if not _NUMBER.fullmatch(tok):
        return None
    value = float(tok)
    if not np.isfinite(value) or value != int(value) or not _INT_MIN <= value <= _INT_MAX:
        return None
    return int(value)


def parse_numlist(text: str, optname: str = "numlist") -> List[float]:
    """A Stata numlist: numbers separated by blanks or commas, and the ranges
    ``a/b`` (step 1, or -1 when ``b < a``), ``a(d)b`` and ``a[d]b``."""

    def bad() -> WooldidError:
        return WooldidError(f"{optname}() invalid -- invalid numlist", rc=121)

    out: List[float] = []
    for tok in text.replace(",", " ").split():
        m = re.fullmatch(r"(.+?)[(\[](.+?)[)\]](.+)", tok)
        if m:
            lo, step, hi = (_stata_real(g) for g in m.groups())
            if lo is None or step is None or hi is None or step == 0 or any(np.isnan(v) for v in (lo, step, hi)):
                raise bad()
            k = 0
            while (step > 0 and lo + k * step <= hi + 1e-12) or (step < 0 and lo + k * step >= hi - 1e-12):
                out.append(lo + k * step)
                k += 1
            continue
        if "/" in tok[1:]:
            cut = tok.index("/", 1)
            lo, hi = _stata_real(tok[:cut]), _stata_real(tok[cut + 1 :])
            if lo is None or hi is None or np.isnan(lo) or np.isnan(hi):
                raise bad()
            step = 1.0 if hi >= lo else -1.0
            v = lo
            while (step > 0 and v <= hi + 1e-12) or (step < 0 and v >= hi - 1e-12):
                out.append(v)
                v += step
            continue
        value = _stata_real(tok)
        if value is None:
            raise bad()
        out.append(value)
    _no_missing(out, optname)
    return out


def _no_missing(values: List[float], optname: str) -> None:
    if any(not np.isfinite(v) for v in values):
        raise WooldidError(f"{optname}() invalid -- invalid numlist has missing values", rc=127)


def _convert(spec: OptionSpec, raw: Optional[str], typed: str) -> Any:
    """An option's value from its text, with the refusals of Stata's ``syntax``
    (variable options are converted to their normalised text here and checked
    against the data separately)."""
    if spec.kind == "flag":
        if raw is not None:
            raise WooldidError(f"option {typed}() incorrectly specified", rc=198)
        return True
    if raw is None:
        raise WooldidError(f"option {typed} incorrectly specified", rc=198)
    if spec.kind == "int":
        value = _stata_integer(raw)
        if value is None:
            raise WooldidError(f"option {typed}() incorrectly specified", rc=198)
        return value
    if spec.kind == "real":
        value = _stata_real(raw)
        if value is None:
            raise WooldidError(f"option {typed}() incorrectly specified", rc=198)
        return value
    if spec.kind == "numlist":
        return parse_numlist(_strip_quotes(raw), spec.name)
    if spec.kind == "asis":
        return raw
    if spec.kind == "string":
        return _strip_quotes(raw)
    if spec.kind == "name":
        words = _strip_quotes(raw).split()
        if len(words) > 1:
            raise WooldidError(f"option {spec.name}():  too many names specified", rc=103)
        if words and not _NAME.fullmatch(words[0]):
            raise WooldidError(f"{words[0]} invalid name", rc=198)
        return words[0] if words else ""
    return " ".join(split_words(raw))


# ------------------------------------------------------------------ variables
def _is_numeric(col) -> bool:
    from ._expr import is_numeric

    return is_numeric(col)


class _Vars:
    """The data's variables in dataset order (the order of the columns), which is
    the order wildcards and ranges expand in."""

    def __init__(self, data, *, allow_abbreviations: Optional[bool] = None) -> None:
        self.data = data
        self.allow_abbreviations = (
            _ALLOW_VARIABLE_ABBREVIATIONS if allow_abbreviations is None else allow_abbreviations
        )
        # a column whose label is not a string (a number, a tuple) cannot be named
        self.names = [c for c in data.columns if isinstance(c, str)]
        self.pos: Dict[str, int] = {}
        for k, name in enumerate(self.names):
            self.pos.setdefault(name, k)
        # names of Stata's characters, of any length; a column named otherwise (or not by a
        # string) that a pattern or range would take is refused, not skipped
        self.valid = [c for c in self.names if _LONG_NAME.fullmatch(c)]
        self.columns = list(data.columns)
        self.odd = [c for c in self.columns if not (isinstance(c, str) and _LONG_NAME.fullmatch(c))]

    def is_string(self, name: str) -> bool:
        """True for a column that is not numeric (a pandas categorical with text
        categories among them); a column of dates is refused here, with a message that
        says so, since only a number is wanted where this is asked."""
        from ._expr import dates_error, is_dates

        col = self.data[name]
        if is_dates(col):
            raise dates_error(name)
        return not _is_numeric(col)

    def hint(self, name: str) -> str:
        """The line that follows the refusal of ``name`` as a string variable when it is
        a pandas categorical with text categories (empty otherwise)."""
        from ._expr import string_hint

        return string_hint(self.data, name)


# the variable options that only read a column by its name (a name Stata could not
# hold can stand there when it is written whole)
_CARRIED = ("cluster", "subgroups")
# the string options whose words are variable names
_NAMING_STRINGS = ("woolcontrols", "lattice", "coarsecohortcontrols")


def _whole_names(value: Any, v: _Vars, carry: bool = False, suffix: str = "", notation: bool = False) -> None:
    """A keyword's value, or an item of its list, that is exactly the name of a column
    Stata could not hold names that column: it is refused unless the option reads the
    column by its name and the name has no blank (which the words of the command would
    split), so it is never split into other names.  With ``notation`` (an option that
    cannot carry such a column) a name without a blank or comma is left to the reading of
    the list, which takes the text as notation first (``i.g``, ``c.x#c.z``, ``x1-x3``) and
    refuses the column only where that fails."""
    for item in value if isinstance(value, (list, tuple)) else [value]:
        if not isinstance(item, str):
            continue
        for name in dict.fromkeys((item, item.strip())):
            if name in v.pos and not _LONG_NAME.fullmatch(name):
                split = any(ch.isspace() for ch in name)
                if (carry and not split) or (notation and not split and "," not in name):
                    break
                raise _odd_name(name, suffix)


def check_whole_name(value: Any, data, carry: bool = False, option: Optional[str] = None) -> None:
    """:func:`_whole_names` for a variable given by keyword (``y=``, ``i=``, ...), or for
    the value of the keyword ``option`` (the command's own text is Stata's, where a blank
    separates names)."""
    if option is None:
        _whole_names(value, _Vars(data), carry, notation=not carry)
    elif OPTION_SPECS[option].kind in ("varname", "varlist", "fvvarlist"):
        carried = option in _CARRIED
        _whole_names(value, _Vars(data), carried, f"\n(error in option {option}())", notation=not carried)
    elif option == "lattice" and isinstance(value, str) and len(value.split()) > 1:
        # a lattice type and a count, which names no column
        return
    elif option in _NAMING_STRINGS:
        _whole_names(value, _Vars(data), notation=option == "woolcontrols")


_TS_OP = re.compile(r"^(?:[lfds]\d*|[lfds]\(.*\))$")
# a factor-variable operator: c, or Stata's i/b/o/n letters with levels and
# parenthesized lists (i, ib2, ibn, 2b, 2bn, io2, i(1 2), ib(last), ...)
# The outer repetition already handles multi-digit levels. Match one digit
# at a time so a failed match cannot backtrack over every split of a level.
_FACTOR_OP = re.compile(r"^(?:c|(?:[ibon]|-?\d|\([^()]*\))+)$")
_OPERATOR = re.compile(r"((?:[A-Za-z]|-?\d|\([^()]*\))+)\.(.*)$", re.S)


def _invalid(text: str, suffix: str) -> WooldidError:
    return WooldidError(f"{text} invalid name" + suffix, rc=198)


def _nothing(suffix: str) -> WooldidError:
    return WooldidError("nothing found where name expected" + suffix, rc=198)


def _odd_name(name: Any, suffix: str = "") -> WooldidError:
    """The refusal of a column whose name Stata could not hold, where the command would
    have to split it or read it as notation."""
    return WooldidError(
        f"{name!r} invalid name; rename the column to letters, digits and underscores (not starting with a digit)"
        + suffix,
        rc=198,
    )


def _match(pattern: str, v: _Vars, suffix: str = "") -> List[str]:
    """The variables a pattern matches (``*`` any characters, ``?`` exactly one), in
    dataset order."""
    rx = re.compile("".join(".*" if ch == "*" else "." if ch == "?" else re.escape(ch) for ch in pattern))
    odd = next((c for c in v.odd if rx.fullmatch(str(c))), None)
    if odd is not None:
        raise _odd_name(odd, suffix)
    return [c for c in v.valid if rx.fullmatch(c)]


def _full_name(name: str, v: _Vars, suffix: str) -> str:
    """Expand an unambiguous variable abbreviation, keeping exact-name priority (a name
    longer than Stata allows is one when a column starts with it)."""
    if not _NAME.fullmatch(name) and not (_LONG_NAME.fullmatch(name) and any(c.startswith(name) for c in v.valid)):
        raise _invalid(name, suffix)
    if name in v.pos:
        return name
    cands = [c for c in v.valid if c.startswith(name)]
    if len(cands) > 1:
        raise WooldidError(f"{name} ambiguous abbreviation" + suffix, rc=111)
    if len(cands) == 1:
        if v.allow_abbreviations:
            return cands[0]
        raise WooldidError(
            f"variable {name} not found; variable names cannot be abbreviated in this implementation "
            f"(write {cands[0]})" + suffix,
            rc=111,
        )
    raise WooldidError(f"variable {name} not found" + suffix, rc=111)


def _tilde(spec: str, v: _Vars, suffix: str, shown: str) -> str:
    """Expand Stata's one-variable ``~`` pattern; reject ambiguous matches."""
    if "*" in spec or "?" in spec:
        raise WooldidError(f"{spec}:  may not combine ~ and *-or-? notation" + suffix, rc=198)
    found = _match(spec.replace("~", "*"), v, suffix)
    if len(found) > 1:
        raise WooldidError(f"{shown} ambiguous abbreviation" + suffix, rc=111)
    if not found:
        raise WooldidError(f"variable {spec} not found" + suffix, rc=111)
    if v.allow_abbreviations:
        return found[0]
    raise WooldidError(
        f"variable {spec} not found; variable names cannot be abbreviated in this implementation "
        f"(write {found[0]})" + suffix,
        rc=111,
    )


def _endpoint(name: str, v: _Vars, suffix: str) -> str:
    if "~" in name:
        return _tilde(name, v, suffix, name)
    return _full_name(name, v, suffix)


def _spec(spec: str, v: _Vars, suffix: str, shown: Optional[str] = None) -> List[str]:
    """The variables of one specification: a name, a pattern with ``*`` or ``?``, or
    a range ``a-b`` (the variables from a through b in dataset order).  A column of
    the data named exactly as written is that column; one whose name Stata could not hold
    is read as the text's notation first, and refused where that fails."""
    if spec in v.pos:
        if _LONG_NAME.fullmatch(spec):
            return [spec]
        try:
            return _spec_text(spec, v, suffix, shown)
        except WooldidError:
            raise _odd_name(spec, suffix) from None
    return _spec_text(spec, v, suffix, shown)


def _spec_text(spec: str, v: _Vars, suffix: str, shown: Optional[str] = None) -> List[str]:
    """:func:`_spec` for text read as Stata reads it."""
    if "-" in spec:
        left, _, right = spec.partition("-")
        if not left or "*" in left or "?" in left:
            raise _invalid("-", suffix)
        if not right:
            raise _nothing(suffix)
        if "-" in right:
            raise _invalid("-", suffix)
        a = _endpoint(left, v, suffix)
        if "*" in right or "?" in right:
            raise _invalid(right, suffix)
        b = _endpoint(right, v, suffix)
        if v.pos[b] < v.pos[a]:
            raise WooldidError("variables out of order" + suffix, rc=111)
        span = v.columns[v.columns.index(a) : v.columns.index(b) + 1]
        odd = next((c for c in span if c in v.odd), None)
        if odd is not None:
            raise _odd_name(odd, suffix)
        return span
    if "~" in spec:
        return [_tilde(spec, v, suffix, shown or spec)]
    if "*" in spec or "?" in spec:
        bad = re.search(r"[^\w*?]", spec)
        if bad:
            raise _invalid(bad.group(0), suffix)
        found = _match(spec, v, suffix)
        if not found:
            raise WooldidError(f"variable {spec} not found" + suffix, rc=111)
        return found
    head = re.match(r"\w*", spec).group(0)
    if spec.startswith('"'):
        raise _invalid(spec, suffix)
    if not head:
        raise _invalid(spec[0], suffix)
    name = _full_name(head, v, suffix)
    if len(head) < len(spec):
        raise _invalid(spec[len(head)], suffix)
    return [name]


def _items(text: str) -> List[str]:
    """The words of a variable list, with quotes around a word removed and a range
    written with blanks around its hyphen (``x1 - x3``, ``x1 -x3``) joined into one
    word, as Stata's ``syntax`` reads them."""
    out: List[str] = []
    for word in split_words(text):
        word = _strip_quotes(word)
        if not word:
            continue
        if out and (out[-1].endswith("-") or word.startswith("-")):
            out[-1] += word
        else:
            out.extend(split_words(word) if " " in word else [word])
    return out


def _fe_items(text: str) -> List[str]:
    """Keep the same typed terms for expansion and the subsequent fe() check.

    Stata binds operators across spaces. A quoted list or a parenthesized list
    standing alone contains separate terms, but a factor group or c.(x z) must
    stay together until its interaction is expanded.
    """
    text = " ".join(_strip_quotes(word) for word in split_words(text))
    text = re.sub(r"\s*([#-])\s*", r"\1", text)
    text = re.sub(r"\.\s+", ".", text)
    # A closing group can abut another term, as in c.(x z)h. Keep level
    # operators such as i(1 2)bn.g attached to the rest of their prefix.
    text = re.sub(r"\)(?=[^\s#.)])", ") ", text)
    text = re.sub(r"(\w\([^()]*\)) ", r"\1", text)
    out: List[str] = []
    for item in _items(text):
        if item.startswith("(") and item.endswith(")") and item[1:-1].strip() and not _split_hash(item)[1]:
            out.extend(_fe_items(item[1:-1]))
        else:
            out.append(item)
    return out


def _plain_list(text: str, v: _Vars, suffix: str, carry: bool = False) -> List[str]:
    """A variable list without operators, wildcards and ranges expanded; a name
    given twice is kept twice, as Stata keeps it.  A column named exactly as written
    whose name Stata could not hold is that column with ``carry`` (the option only reads
    the column by its name) and refused otherwise."""
    out: List[str] = []
    for item in _items(text):
        if item in v.pos and not _LONG_NAME.fullmatch(item):
            if carry:
                out.append(item)
                continue
            # read as notation first (a range), refused where that fails
            try:
                out += _plain_item(item, v, suffix)
            except WooldidError:
                raise _odd_name(item, suffix) from None
            continue
        out += _plain_item(item, v, suffix)
    return out


def _plain_item(item: str, v: _Vars, suffix: str) -> List[str]:
    """The variables of one word of a variable list without operators."""
    if item.startswith("."):
        raise _invalid(item, suffix)
    if "." in item or "#" in item:
        raise WooldidError("factor-variable and time-series operators not allowed" + suffix, rc=101)
    return _spec(item, v, suffix)


def _split_hash(item: str) -> Tuple[List[str], List[str]]:
    """The factors of a factor-variable word and the ``#``/``##`` between them."""
    pieces: List[str] = []
    seps: List[str] = []
    depth = 0
    cur: List[str] = []
    k = 0
    while k < len(item):
        ch = item[k]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "#" and depth == 0:
            pieces.append("".join(cur))
            cur = []
            sep = "##" if item[k : k + 2] == "##" else "#"
            seps.append(sep)
            k += len(sep)
            continue
        cur.append(ch)
        k += 1
    pieces.append("".join(cur))
    return pieces, seps


def _factor(piece: str, first_of_several: bool, several: bool, v: _Vars, suffix: str) -> List[Tuple[str, str]]:
    """One factor of a term: its operator (lower case; ``i`` for a bare name inside
    an interaction, empty for a bare name alone) and the variables it names."""
    ops: List[str] = []
    body = piece
    while True:
        m = _OPERATOR.match(body)
        if not m:
            break
        ops.append(m.group(1).lower())
        body = m.group(2)
    if any(_TS_OP.match(op) for op in ops):
        raise WooldidError("time-series operators not allowed" + suffix, rc=101)
    if not body and ops:
        raise _nothing(suffix)
    if len(ops) > 1 or (ops and not _FACTOR_OP.match(ops[0])) or body.startswith("."):
        raise _invalid(piece, suffix)
    op = ops[0] if ops else ""
    if op.startswith("i(") and op.endswith(")"):
        # the levels of i(numlist) written out, as Stata writes them: i(1/3) is i(1 2 3)
        try:
            op = "i(" + " ".join(f"{x:.15g}" for x in parse_numlist(op[2:-1])) + ")"
        except WooldidError:
            pass
    if body.startswith("("):
        if not body.endswith(")"):
            raise _invalid(piece, suffix)
        inner = body[1:-1]
        if not inner.strip() and v.odd:
            raise _odd_name(v.odd[0], suffix)
        if not op and several and "." in inner:
            # (i.g i.h)#c.x supplies one interaction per factor in the group.
            return [f for part in _items(inner) for f in _factor(part, False, True, v, suffix)]
        names = _plain_list(inner, v, suffix) if inner.strip() else list(v.valid)
    else:
        if first_of_several and "-" in body:
            raise _invalid("#", suffix)
        names = _spec(body, v, suffix, shown=body.replace("~", "*"))
    if several and op == "":
        op = "i"
    if op not in ("", "c", "o"):
        for name in names:
            if v.is_string(name):
                raise WooldidError(
                    f"{name}:  string variables may not be used as factor variables" + suffix + v.hint(name), rc=109
                )
    return [(op, name) for name in names]


_LEVEL_OP = re.compile(r"^i?(-?\d+)b?$|^i(\([^()]*\))$")
_BASE_OP = re.compile(r"^(?:ib|b)(-?\d+)$|^-?(\d+)b$|^ib(n)$|^ib(\([^()]*\))$")


class _Term(NamedTuple):
    key: tuple  # the variables with their level restrictions: a term written twice has one key
    ukey: tuple  # the variables alone
    text: str
    bare: bool  # a continuous variable standing alone
    restricted: bool  # some factor names levels (2.g, i(1 2).g)
    bases: Tuple[Tuple[str, str], ...]  # (variable, base) for each factor with a base


def _op_level(op: str) -> str:
    """The levels a factor operator restricts the variable to ("" for all of them;
    "o" for the omitted operator, which Stata keeps apart)."""
    if op == "o":
        return "o"
    m = _LEVEL_OP.match(op)
    if m:
        return m.group(1) if m.group(1) is not None else m.group(2)
    if op in ("", "i", "c") or _BASE_OP.match(op):
        return ""
    # any other operator (io2, 2bn, ...) is a term of its own: kept unless repeated exactly
    return "op:" + op


def _op_base(op: str) -> Optional[str]:
    m = _BASE_OP.match(op)
    if not m:
        return None
    return next(g for g in m.groups() if g is not None)


def _term_text(term: Sequence[Tuple[str, str]]) -> _Term:
    """A term as Stata writes it: the factor variables first, then the continuous
    ones, each in the order given, a factor variable named twice kept once, and a
    continuous variable alone written bare."""
    factors: List[Tuple[str, str]] = []
    continuous: List[str] = []
    seen = set()
    for op, name in term:
        if op in ("", "c"):
            continuous.append(name)
        elif name not in seen:
            seen.add(name)
            factors.append((op, name))
    cont = tuple(sorted(continuous))
    key = (tuple(sorted((name, _op_level(op)) for op, name in factors)), cont)
    ukey = (tuple(sorted(name for _, name in factors)), cont)
    restricted = any(_op_level(op) not in ("", "o") and not _op_level(op).startswith("op:") for op, _ in factors)
    bases = tuple((name, base) for op, name in factors for base in [_op_base(op)] if base is not None)
    if len(factors) + len(continuous) == 1:
        if continuous:
            return _Term(key, ukey, continuous[0], True, False, ())
        return _Term(key, ukey, f"{factors[0][0]}.{factors[0][1]}", False, restricted, bases)
    text = "#".join([f"{op}.{name}" for op, name in factors] + [f"c.{name}" for name in continuous])
    return _Term(key, ukey, text, False, restricted, bases)


def _fv_terms(item: str, v: _Vars, suffix: str) -> List[_Term]:
    """The terms of one factor-variable word, expanded as Stata's ``syntax`` expands
    it: every combination of the variables its factors name (the first factor's
    varying slowest), and for ``##`` every subset of the factors, in the order
    a, b, a#b, c, a#c, b#c, a#b#c, a term repeated within the word kept once."""
    pieces, seps = _split_hash(item)
    if len(pieces) > 1 and pieces[0] == "":
        raise _invalid("#", suffix)
    if any(p == "" for p in pieces):
        raise _nothing(suffix)
    several = len(pieces) > 1
    factors = [_factor(p, k == 0 and several, several, v, suffix) for k, p in enumerate(pieces)]
    groups: List[List[List[Tuple[str, str]]]] = [[factors[0]]]
    for sep, fac in zip(seps, factors[1:]):
        if sep == "##":
            groups.append([fac])
        else:
            groups[-1].append(fac)
    products = [[tuple(combo) for combo in itertools.product(*group)] for group in groups]
    if len(groups) == 1:
        return [_term_text(term) for term in products[0]]
    out: List[_Term] = []
    seen = set()
    for mask in range(1, 2 ** len(groups)):
        chosen = [products[k] for k in range(len(groups)) if mask >> k & 1]
        for combo in itertools.product(*chosen):
            term = _term_text([f for part in combo for f in part])
            if term.key not in seen:
                seen.add(term.key)
                out.append(term)
    return out


def _levels(level: str) -> List[str]:
    return level.strip("()").split() if level.startswith("(") else [level]


def _merge_levels(first: _Term, second: _Term) -> _Term:
    """One factor at the levels of two terms, written as Stata writes it."""
    (name, a), = first.key[0]
    (_, b), = second.key[0]
    levels = _levels(a) + [x for x in _levels(b) if x not in _levels(a)]
    spec = "(" + " ".join(levels) + ")"
    key = (((name, spec),), ())
    return _Term(key, first.ukey, f"i{spec}.{name}", False, True, first.bases or second.bases)


def _fv_list(text: str, v: _Vars, suffix: str, *, fe: bool = False) -> str:
    """A factor-variable list as Stata's ``syntax`` returns it: wildcards and ranges
    expanded, ``##`` written out, and terms that name the same variables merged.

    A continuous variable standing alone is kept every time it is named.  Otherwise
    a term that repeats an earlier one is dropped (``i.g ib2.g`` is one term, with
    the base given); a term restricted to some levels takes the place of the same
    term over all levels, wherever the two are written (``i.g 2.g`` and ``2.g i.g``
    are ``2.g``); terms restricted to different levels are all kept (``1.g 2.g``,
    which Stata writes ``i(1 2).g``).  Two different bases for one variable are
    refused, as Stata refuses them."""
    out: List[_Term] = []
    base_of: Dict[str, str] = {}
    for item in (_fe_items(text) if fe else _items(text)):
        try:
            terms = _fv_terms(item, v, suffix)
        except WooldidError:
            # text that is not notation but names a column Stata could not hold
            if item in v.pos and not _LONG_NAME.fullmatch(item):
                raise _odd_name(item, suffix) from None
            raise
        for term in terms:
            for name, base in term.bases:
                if base_of.setdefault(name, base) != base:
                    raise WooldidError(f"{name}: factor variable base category conflict" + suffix, rc=198)
            if term.bare:
                out.append(term)
                continue
            if any(level.startswith("op:") for _, level in term.key[0]):
                if all(e.key != term.key for e in out):
                    out.append(term)
                continue
            same = [k for k, e in enumerate(out) if not e.bare and e.ukey == term.ukey]
            dup = next((k for k in same if out[k].key == term.key), None)
            if dup is not None:
                if term.bases and not out[dup].bases:
                    out[dup] = term
                continue
            if term.restricted:
                wide = next((k for k in same if not out[k].restricted), None)
                if wide is not None:
                    out[wide] = term
                    continue
                # one factor named at two sets of levels is one term over both
                # (1.g 2.g is i(1 2).g), which the Stata command's own reading of its
                # controls then cannot take (too few ')')
                single = len(term.key[0]) == 1 and not term.key[1]
                narrow = next((k for k in same if single and out[k].restricted and len(out[k].key[0]) == 1), None)
                if narrow is not None:
                    out[narrow] = _merge_levels(out[narrow], term)
                    continue
            elif any(out[k].restricted for k in same):
                continue
            out.append(term)
    return " ".join(term.text for term in out)


def fe_refusal(typed: str, data) -> int:
    """Which refusal a typed ``fe()`` list draws: 0 for none, 1 for a term written
    with ``##`` that enters a continuous variable on its own, 2 for any other term
    that does, 3 for a product of continuous variables within a group.

    ``fe()`` takes groupings (a variable alone, an interaction of factors) and slopes
    written ``i.g#c.z``.  Once the notation is written out a continuous variable left
    standing alone has lost its ``c.`` (``i.g##c.z`` is ``i.g z i.g#c.z``, ``c.z`` is
    ``z``) and would be absorbed as a grouping, one fixed effect per distinct value.
    So the list is read as typed, as the Stata command reads it: each typed term that
    carries an operator or an interaction is written out on its own, and it is refused
    when that gives a variable standing alone or an interaction with no factor in it.
    Each expanded interaction may have at most one continuous factor.
    A variable typed alone without an operator is a grouping and is not looked at, so
    the list ``i.g z i.g#c.z`` typed out is accepted.
    """
    v = _Vars(data)
    for item in _fe_items(typed):
        if "." not in item and "#" not in item:
            continue
        terms = _fv_terms(item, v, "")
        if any(not term.key[0] for term in terms):
            return 1 if "##" in item else 2
        if any(len(term.key[1]) > 1 for term in terms):
            return 3
    return 0


def _expand_option(spec: OptionSpec, value: str, v: _Vars) -> str:
    """A variable option's value with its variable list expanded and checked as
    Stata's ``syntax`` checks it, with Stata's messages."""
    if "," in value:
        what = "varname" if spec.kind == "varname" else "varlist"
        raise WooldidError(f"{spec.name}() does not contain a valid {what}", rc=198)
    suffix = f"\n(error in option {spec.name}())"
    if spec.kind == "fvvarlist":
        return _fv_list(value, v, suffix, fe=spec.name == "fe")
    names = _plain_list(value, v, suffix, carry=spec.name in _CARRIED)
    if spec.kind == "varname" and len(names) > 1:
        raise WooldidError(f"{spec.name}():  too many variables specified", rc=103)
    if spec.numeric:
        for name in names:
            if v.is_string(name):
                raise WooldidError(
                    f"string variables not allowed in option {spec.name}();\n{name} is a string variable"
                    + v.hint(name),
                    rc=109,
                )
    return " ".join(names)


def _expand_main(words: Sequence[str], v: _Vars, carry: Sequence[int] = ()) -> List[str]:
    """``varlist(numeric)``: the variable list expanded, without operators, of
    numeric variables.  A column named exactly as written whose name Stata could not
    hold is that column at the positions in ``carry`` (the outcome and the onset, which
    are only read by their names) and refused elsewhere."""
    out: List[str] = []
    for item in _items(" ".join(words)):
        if item in v.pos and not _LONG_NAME.fullmatch(item):
            if len(out) in carry:
                out.append(item)
                continue
            try:
                out += _plain_item(item, v, "")
            except WooldidError:
                raise _odd_name(item) from None
            continue
        out += _plain_item(item, v, "")
    for name in out:
        if v.is_string(name):
            raise WooldidError(
                f"string variables not allowed in varlist;\n{name} is a string variable" + v.hint(name), rc=109
            )
    return out


_CCC_RANGE = re.compile(r"^(.*[.#])?([^\W\d]\w{0,31})-([^\W\d]\w{0,31})$")


def _ccc_ranges(text: str, v: _Vars) -> str:
    """``coarsecohortcontrols()`` is a string option whose terms reach the regression
    as written, where a range in a term's last factor (``c.x1-x3``, ``i.g#c.x1-x3``)
    stands for one term per variable of the range.  Such a term is written out as
    those terms, which gives the same columns in the same order; anything else is
    left as written."""
    out: List[str] = []
    for token in text.split():
        m = _CCC_RANGE.match(token)
        if m and m.group(2) in v.pos and m.group(3) in v.pos and v.pos[m.group(2)] <= v.pos[m.group(3)]:
            prefix = m.group(1) or ""
            span = v.names[v.pos[m.group(2)] : v.pos[m.group(3)] + 1]
            out += [prefix + name for name in span if _NAME.fullmatch(name)]
        else:
            out.append(token)
    return " ".join(out)


def expand_varlist(
    words: Sequence[str], data, *, allow_abbreviations: Optional[bool] = None, carry: Sequence[int] = ()
) -> List[str]:
    """A variable list (names, wildcards ``*`` and ``?``, ranges ``a-b``) expanded
    against the data's columns, with Stata's refusals; numeric variables only."""
    return _expand_main(words, _Vars(data, allow_abbreviations=allow_abbreviations), carry)


def check_variables(data, varlist: Sequence[str], opts: Dict[str, Any]) -> List[str]:
    """The variable list and every variable option expanded and checked against the
    data, in the order of Stata's ``syntax`` (options in the order of the option
    table).  The expanded values replace the given ones in ``opts``; the expanded
    variable list is returned."""
    v = _Vars(data)
    out = _expand_main(varlist, v, carry=(0, 3))
    for name, spec in OPTION_SPECS.items():
        value = opts.get(name)
        if not value:
            continue
        if spec.kind in ("varname", "varlist", "fvvarlist"):
            opts[name] = _expand_option(spec, str(value), v)
        elif name == "coarsecohortcontrols":
            opts[name] = _ccc_ranges(str(value), v)
    return out


def check_expression(text: str, data, condition: bool = False) -> np.ndarray:
    """Check an ``if`` or weight expression and return its values. An unknown name or a
    string where a number belongs is refused where Stata's ``syntax`` refuses it.
    For an ``if`` condition (``condition``), a numeric column it names that holds an
    infinite value is refused too: Stata could not have stored it."""
    from ._expr import dates_error, evaluate, infinite_error, is_dates, names_column, numeric_column, string_hint

    text = text.strip()
    if names_column(text, data):
        col = data[text]
        if is_dates(col):
            raise dates_error(text)
        if not _is_numeric(col):
            raise WooldidError("type mismatch" + string_hint(data, text), rc=109)
        values = numeric_column(data, text)
        if condition and np.isinf(values).any():
            raise infinite_error(text)
        return values
    try:
        return evaluate(text, data, refuse_infinite=condition)
    except WooldidError as err:
        # a weight the regression commands cannot read as a variable list: Stata's text
        message = None if condition or err.rc != 198 else _weight_text(text)
        if message is None:
            raise
        raise WooldidError(message, rc=198) from None


# a word that starts with a digit but is not a number (2w, 1x2), a name followed by a
# wildcard character (w?2, w~, and w* where no operand follows the *), a name and an
# operator that ends the text (w+, w *), a name and a dot (w.x), and a word that follows a
# complete one outside parentheses (w 1)
_UNSIGNED = r"\d+\.?\d*(?:[eE][+-]?\d+)?"
_DIGIT_WORD = re.compile(r"(?<![\w.])" + _UNSIGNED + r"\w*")
_WILD_WORD = re.compile(r"(?<![\w.])[^\W\d]\w*(?:[?~]|\*(?![\w(.]))[\w?~]*")
_LAST_OPERATOR = re.compile(r"([^\W\d]\w*)\s*([-+*/^])\s*$")
_NAME_DOT = re.compile(r"\s*\(?\s*([^\W\d]\w*)\.")


def _second_word(text: str) -> Optional[str]:
    """The first word of a weight with a second word or a comma outside parentheses (where
    Stata stops: ``invalid syntax``), else None."""
    depth = 0
    for k, ch in enumerate(text):
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        elif depth == 0 and (ch == "," or (ch.isspace() and k and re.match(r"[\w.)\]]", text[k - 1])
                                           and re.match(r"\s*[\w.(]", text[k:]))):
            return text.split(None, 1)[0] if ch.isspace() else text[:k]
    return None


def _weight_text(text: str) -> Optional[str]:
    """Stata's message for a weight expression it cannot read, where the expression
    evaluator here would name another problem (None where no rule applies)."""
    first = _second_word(text)
    if first is not None:
        bad = _DIGIT_WORD.match(first)
        if bad and not re.fullmatch(_UNSIGNED, bad.group(0)):
            return f"{bad.group(0)} invalid name"
        return "invalid syntax"
    for m in _DIGIT_WORD.finditer(text):
        if not re.fullmatch(_UNSIGNED, m.group(0)):
            return f"{m.group(0)} invalid name"
    m = _WILD_WORD.search(text)
    if m:
        return f"{m.group(0)} invalid name"
    m = _LAST_OPERATOR.search(text)
    if m:
        return f"{m.group(1)}{m.group(2)} invalid name"
    m = _NAME_DOT.match(text)
    if m:
        return f"{m.group(1)}:  operator invalid"
    return None


# ------------------------------------------------------------------ the command line
def _option_tokens(text: str) -> List[Tuple[str, Optional[str]]]:
    """(typed name, text inside the parentheses or None) for each option word."""
    out: List[Tuple[str, Optional[str]]] = []
    pos = 0
    n = len(text)
    while pos < n:
        while pos < n and text[pos].isspace():
            pos += 1
        if pos >= n:
            break
        if text[pos] == ",":
            # a second comma: Stata names the word that follows it, if any
            rest = text[pos + 1 :].strip()
            if rest:
                word = re.match(r"[^\s(,]*", rest).group(0)
                raise WooldidError(f"invalid '{word}'", rc=198)
            break
        start = pos
        while pos < n and not text[pos].isspace() and text[pos] not in "(,":
            pos += 1
        typed = text[start:pos]
        raw: Optional[str] = None
        look = pos
        while look < n and text[look].isspace():
            look += 1
        if look < n and text[look] == "(":
            pos = look
            depth = 0
            quote = False
            begin = pos + 1
            while pos < n:
                ch = text[pos]
                if ch == '"':
                    quote = not quote
                elif not quote:
                    if ch == "(":
                        depth += 1
                    elif ch == ")":
                        depth -= 1
                        if depth == 0:
                            break
                pos += 1
            if pos >= n:
                if quote:
                    raise WooldidError("unmatched quote", rc=198)
                raise WooldidError(") required", rc=100)
            raw = text[begin:pos]
            pos += 1
        if typed == "" and raw is None:
            pos += 1
            continue
        out.append((typed, raw))
    return out


def _qualifiers(left: str):
    """The variable words and the qualifiers in the order written:
    (varlist, [(kind, text)]) with kind weight, if or in."""
    spans: List[Tuple[int, int]] = []
    depth = 0
    quote = False
    start = -1
    for k, ch in enumerate(left):
        if ch == '"':
            quote = not quote
        if quote:
            continue
        if ch == "[" and depth == 0:
            inner_end = left.find("]", k)
            inner = left[k + 1 : inner_end] if inner_end > k else ""
            # a weight clause starts with a word (or is empty); x[1] is a subscript
            if inner_end > k and re.match(r"^\s*([A-Za-z]\w*\b.*)?$", inner, re.S):
                spans.append((k, inner_end))
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
    events: List[Tuple[int, str, str]] = []
    pieces: List[str] = []
    last = 0
    for a, b in spans:
        pieces.append(left[last:a])
        events.append((a, "weight", left[a + 1 : b]))
        pieces.append(" " * (b - a + 1))
        last = b + 1
    pieces.append(left[last:])
    rest = "".join(pieces)
    # a quote that is never closed runs to the end of the line, as one word
    words = [(m.start(), m.group(0)) for m in re.finditer(r'"[^"]*"|"[^"]*$|\S+', rest)]
    varlist: List[str] = []
    k = 0
    while k < len(words) and words[k][1] not in ("if", "in"):
        varlist.append(words[k][1])
        k += 1
    while k < len(words):
        pos, word = words[k]
        k += 1
        body = []
        while k < len(words) and words[k][1] not in ("if", "in"):
            body.append(words[k][1])
            k += 1
        events.append((pos, word, " ".join(body)))
    events.sort(key=lambda e: e[0])
    return varlist, [(kind, text) for _, kind, text in events]


def _weight(text: str) -> Tuple[Optional[str], Optional[str], List[str]]:
    """(weight type, expression, notes) of the text inside ``[...]``."""
    if not text.strip():
        return None, None, []
    word, eq, exp = text.partition("=")
    word = word.strip()
    if not eq or not exp.strip() or not word:
        raise WooldidError("invalid syntax", rc=198)
    notes: List[str] = []
    wtype = None
    if word in ("w", "weight") or ("weight".startswith(word) and len(word) >= 2):
        wtype = "aweight"
        notes.append("(analytic weights assumed)")
    elif word == "frequency" or (len(word) >= 4 and "frequency".startswith(word)):
        wtype = "fweight"
    elif len(word) >= 4 and "cellsize".startswith(word):
        wtype = "aweight"  # Stata's synonym for aweight, abbreviated to cell at most
    else:
        for full in _WEIGHT_WORDS:
            if len(word) >= 2 and full.startswith(word):
                wtype = full
                break
    if wtype is None:
        raise WooldidError(f"{word} unknown weight type", rc=198)
    if wtype == "iweight":
        raise WooldidError("iweights not allowed", rc=101)
    return wtype, exp.strip(), notes


_OPTION_WORD = re.compile(r"[a-z_][a-z0-9_]*")


def _current_spec(word: str) -> Optional[OptionSpec]:
    """The current option a typed word names, or None."""
    return resolve_option_name(word, CURRENT_SPECS) if _OPTION_WORD.fullmatch(word) else None


def _read_current_options(tokens: List[Tuple[str, Optional[str]]], v: Optional[_Vars]) -> Dict[str, Any]:
    """The option words of a command read with the current option table, in the order
    Stata's ``syntax`` refuses them.

    First the variable-list options, in the order of the table (checked against the
    data when there is one), then the numlist options, then every word in the order
    typed: a name the table does not have, or an option given a second time, is not
    allowed; an option that takes no value given one, or a number that is not one, is
    incorrectly specified.  A word ``no`` followed by an option that is on or off
    (``nofast``, ``noverbose``) turns that option off, as typing nothing does; given
    together with the option itself it is the word refused."""
    direct = [_current_spec(typed) for typed, _ in tokens]
    first: Dict[str, int] = {}
    for k, spec in enumerate(direct):
        if spec is not None:
            first.setdefault(spec.name, k)
    values: Dict[str, Any] = {}
    for kinds in (_VARIABLE_KINDS, ("numlist",)):
        for name, spec in CURRENT_SPECS.items():
            if spec.kind not in kinds or name not in first:
                continue
            typed, raw = tokens[first[name]]
            if raw is None:
                continue  # refused in the order typed, below
            value = _convert(spec, raw, typed)
            if v is not None and value and spec.kind != "numlist":
                value = _expand_option(spec, value, v)
            values[name] = value
    out: Dict[str, Any] = {}
    # each option given so far: "" when typed itself, else the no-word that turned it off
    given: Dict[str, str] = {}
    for k, ((typed, raw), spec) in enumerate(zip(tokens, direct)):
        if spec is None and typed.startswith("no"):
            off = _current_spec(typed[2:])
            if off is not None and off.kind == "flag":
                if raw is not None:
                    raise WooldidError(f"option {typed}() incorrectly specified", rc=198)
                if off.name in given:
                    raise WooldidError(f"option {typed} not allowed", rc=198)
                given[off.name] = typed
                continue
        if spec is None:
            raise WooldidError(f"option {typed}{'()' if raw is not None else ''} not allowed", rc=198)
        if spec.name in given:
            word = given[spec.name] or typed + ("()" if raw is not None else "")
            raise WooldidError(f"option {word} not allowed", rc=198)
        given[spec.name] = ""
        value = values[spec.name] if k == first[spec.name] and spec.name in values else _convert(spec, raw, typed)
        if value in ("", []) and spec.kind != "flag":
            continue  # an empty value is an option not given
        out[spec.name] = value
    return out


def parse_command(command: str, data=None, *, current: bool = False) -> ParsedCommand:
    """Parse ``[wooldid] y i t ttre [if exp] [weight], options``.

    With ``data`` the variable names and expressions are checked against it at the
    point where Stata's ``syntax`` checks them; without, only the text is.

    ``current`` reads the options with the current Stata command's table alone
    (:data:`CURRENT_SPECS`), in the order its ``syntax`` refuses them; otherwise the
    full table, which also holds the names of the earlier interface, is read.
    """
    text = " ".join(command.strip().split("\n"))
    stripped = text.strip()
    first = stripped.split(None, 1)
    if first[:1] == ["wooldid"]:
        stripped = first[1] if len(first) > 1 else ""
    left, right = _split_top_level_comma(stripped)
    varlist, quals = _qualifiers(left)
    v = _Vars(data) if data is not None else None
    if v is not None:
        varlist = _expand_main(varlist, v, carry=(0, 3))

    out = ParsedCommand(varlist=varlist, text=stripped)
    n_weights = sum(1 for kind, _ in quals if kind == "weight")
    n_if = sum(1 for kind, _ in quals if kind == "if")
    for kind, body in quals:
        if kind == "weight":
            if n_weights > 1:
                raise WooldidError("too many weights", rc=198)
            wtype, wexp, notes = _weight(body)
            if wtype is not None:
                out.weight_type, out.weight_exp = wtype, wexp
                out.notes += notes * 2  # Stata parses the command twice and says it each time
                if data is not None:
                    check_expression(wexp, data)
        elif kind == "in":
            raise WooldidError("in range not allowed", rc=101)
        else:
            if n_if > 1 or not body.strip():
                raise WooldidError("invalid syntax", rc=198)
            out.if_exp = body.strip()
            if data is not None:
                values = check_expression(out.if_exp, data, condition=True)
                if current:
                    out.if_values = values

    tokens = _option_tokens(right)
    for typed, raw in tokens:
        spec = _current_spec(typed) if current else (
            resolve_option_name(typed) if re.fullmatch(r"[a-z_][a-z0-9_]*", typed) else None)
        if spec is not None and spec.name == "fe" and raw is not None:
            out.fe_typed = raw
            break
    if current:
        out.options = _read_current_options(tokens, v)
        return out
    matched: Dict[int, OptionSpec] = {}
    for k, (typed, raw) in enumerate(tokens):
        spec = resolve_option_name(typed) if re.fullmatch(r"[a-z_][a-z0-9_]*", typed) else None
        if spec is not None and spec.name not in {s.name for s in matched.values()}:
            matched[k] = spec
    by_spec = {spec.name: k for k, spec in matched.items()}
    for name, spec in OPTION_SPECS.items():
        if name not in by_spec:
            continue
        typed, raw = tokens[by_spec[name]]
        value = _convert(spec, raw, typed)
        if v is not None and value:
            if spec.kind in ("varname", "varlist", "fvvarlist"):
                value = _expand_option(spec, value, v)
            elif name == "coarsecohortcontrols":
                out.ccc_typed = value
                value = _ccc_ranges(value, v)
        if value in ("", []) and spec.kind != "flag":
            continue  # an empty value is an option not given
        out.options[name] = value
    for k, (typed, raw) in enumerate(tokens):
        if k not in matched:
            raise WooldidError(f"option {typed}{'()' if raw is not None else ''} not allowed", rc=198)
    return out


def _is_flag_value(value: Any) -> bool:
    """True, False, or the integers 1 and 0."""
    if isinstance(value, (bool, np.bool_)):
        return True
    return isinstance(value, (int, np.integer)) and value in (0, 1)


def _is_number(value: Any) -> bool:
    return isinstance(value, numbers.Real) and not isinstance(value, (bool, np.bool_))


def _words_of(key: str, value: Any, names: bool) -> str:
    """The text of a keyword value that Stata reads as words: a string, or a list or
    tuple of them (numbers too, unless the words are variable names)."""
    def ok(item: Any) -> bool:
        return isinstance(item, str) or (not names and _is_number(item))

    if ok(value):
        return str(value)
    if isinstance(value, (list, tuple)) and all(ok(item) for item in value):
        return " ".join(str(item) for item in value)
    if names:
        raise TypeError(f"option {key} takes variable names (a string or a list of strings)")
    raise TypeError(f"option {key} takes a string")


def _keyword_value(key: str, spec: OptionSpec, value: Any, v: Optional[_Vars]) -> Any:
    """A keyword option's value converted as the option's type reads it, with the
    refusals of Stata's ``syntax`` (and a TypeError for a Python value of a type that
    cannot stand for the option)."""
    if spec.kind == "flag":
        if not _is_flag_value(value):
            raise TypeError(f"option {key} takes True or False")
        return bool(value)
    if spec.kind == "int":
        if isinstance(value, (bool, np.bool_)):
            raise WooldidError(f"option {key}() incorrectly specified", rc=198)
        conv = _stata_integer(str(value)) if isinstance(value, str) else None
        if not isinstance(value, str):
            try:
                fv = float(value)
            except (TypeError, ValueError):
                fv = float("nan")
            conv = int(fv) if np.isfinite(fv) and fv == int(fv) and _INT_MIN <= fv <= _INT_MAX else None
        if conv is None:
            raise WooldidError(f"option {key}() incorrectly specified", rc=198)
        return conv
    if spec.kind == "real":
        if isinstance(value, str):
            conv_r = _stata_real(value)
        elif _is_number(value):
            conv_r = float(value)
        else:
            conv_r = None
        if conv_r is None:
            raise WooldidError(f"option {key}() incorrectly specified", rc=198)
        return conv_r if np.isfinite(conv_r) else float("nan")
    if spec.kind == "numlist":
        if isinstance(value, str):
            out = parse_numlist(_strip_quotes(value), key)
        elif _is_number(value):
            out = [float(value)]
        else:
            try:
                if isinstance(value, (str, bytes, dict)) or not all(_is_number(x) for x in value):
                    raise TypeError
                out = [float(x) for x in value]
            except TypeError:
                raise WooldidError(f"{key}() invalid -- invalid numlist", rc=121) from None
        _no_missing(out, key)
        return out
    if spec.kind == "asis":
        return _words_of(key, value, names=False)
    if spec.kind == "name":
        return _convert(spec, _words_of(key, value, names=False), key)
    if spec.kind == "string":
        text = _strip_quotes(_words_of(key, value, names=False))
        if v is not None and key == "coarsecohortcontrols" and text:
            text = _ccc_ranges(text, v)
        return text
    text = " ".join(split_words(_words_of(key, value, names=True)))
    if v is not None and text:
        text = _expand_option(spec, text, v)
    return text


_VARIABLE_KINDS = ("varname", "varlist", "fvvarlist")


def normalize_options(kwargs: Dict[str, Any], data=None, *, current: Optional[bool] = None) -> Dict[str, Any]:
    """Validate keyword options against the option table and fill in defaults.

    Keyword names are the full Stata option names.  Lists are accepted wherever
    Stata takes a varlist or numlist.  A value of a type that cannot stand for the
    option (a DataFrame column for a variable name, a number for a flag) is a
    TypeError.  With ``data`` the variable lists are expanded and checked.

    ``current=True`` reads the current Stata command's table alone and in the order
    its ``syntax`` refuses options: the variable-list options in the order of the
    table, then the numlist options, then the others in the order given, where a name
    the table does not have is not allowed; the result has the current semantics.
    Otherwise the full table is read in its order, an unknown name is refused after
    it, and a request naming only options of the earlier interface selects that
    interface's defaults (``current_syntax`` False).
    """
    out: Dict[str, Any] = {name: spec.default for name, spec in OPTION_SPECS.items()}
    v = _Vars(data) if data is not None else None
    if current:
        early = [k for kinds in (_VARIABLE_KINDS, ("numlist",)) for k, s in CURRENT_SPECS.items()
                 if s.kind in kinds and k in kwargs]
        for key in early + [k for k in kwargs if k not in early]:
            spec = CURRENT_SPECS.get(key)
            value = kwargs[key]
            if spec is None:
                flag = isinstance(value, (bool, np.bool_))
                raise WooldidError(f"option {key}{'' if flag else '()'} not allowed", rc=198)
            if value is not None:
                out[key] = _keyword_value(key, spec, value, v)
    else:
        for key, spec in OPTION_SPECS.items():
            if key in kwargs and kwargs[key] is not None:
                out[key] = _keyword_value(key, spec, kwargs[key], v)
        for key in kwargs:
            if key not in OPTION_SPECS:
                raise WooldidError(f"option {key} not allowed", rc=198)
    # Stata discards an empty option argument.  Use converted values here so
    # keyword aliases with "", whitespace, or [] cannot silently switch the
    # covariance/defaults to an older interface while their command-string
    # counterparts are absent.  Explicit numeric values (including 0/-1) stay
    # present for the option-domain and stray-companion checks.
    provided = set()
    for key, raw in kwargs.items():
        if raw is None:
            continue
        kind, value = OPTION_SPECS[key].kind, out[key]
        if kind == "flag" and not value:
            continue
        if kind == "numlist" and not value:
            continue
        if kind not in ("flag", "int", "real", "numlist") and not value.strip():
            continue
        provided.add(key)
    out["current_syntax"] = bool(current) or bool(provided & CURRENT_OPTIONS) or not bool(provided & LEGACY_OPTIONS)
    out["reps_given"] = "reps" in provided
    if not out["current_syntax"] and "reps" not in provided:
        out["reps"] = 0
    return out

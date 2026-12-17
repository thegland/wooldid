"""Evaluation of Stata-style expressions against a DataFrame.

Used for ``if`` conditions and weight expressions given in Stata syntax, so that
``"x > 0 & !missing(z)"`` selects the rows Stata would select.  The rules that
differ from Python are kept: a missing value compares as larger than every
number, ``&`` binds tighter than ``|`` and looser than the comparisons, and a
logical result is 0 or 1.  Stata's extended missing values ``.a`` to ``.z`` are
refused: a DataFrame holds a single missing value.

String variables and string literals take part as in Stata: they compare with
each other (``state == "CA"``), join with ``+``, pass through the string
functions listed in ``_STRING_FUNCS``, and an empty string is a missing one; mixing a
string with a number is a type mismatch (r(109)).  ``_n`` and ``_N`` are the row
number and the row count.  Unique variable-name prefixes are expanded as in
Stata, with an exact name taking priority and an ambiguous prefix refused.

A pandas categorical column is read as its category values when they are numbers,
and as a string variable when they are text (what ``pandas.read_stata`` gives for a
value-labelled variable); a refusal of such a column as a string ends with a line
that says how to read the stored values instead.  Dates and times are refused where
a number is needed; the date functions (``year()``, ``mdy()`` ...) take Stata's numeric
dates, which ``pandas.read_stata(..., convert_dates=False)`` keeps.
"""

from __future__ import annotations

import functools
import re
import warnings
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from ._errors import WooldidError

__all__ = [
    "evaluate",
    "plain_name",
    "names_column",
    "numeric_column",
    "is_numeric",
    "is_dates",
    "dates_error",
    "is_text_categorical",
    "string_hint",
    "infinite_error",
]

_TOKEN = re.compile(
    r"""
    \s*(?:
        (?P<num>(?:\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?))
      | (?P<miss>\.[a-z]?(?![\w.]))
      | (?P<str>"[^"]*"|`"(?:(?!"').)*"')
      | (?P<dotfunc>[^\W\d]\w*\.(?![a-z](?![\w.]))[^\W\d]\w*(?=\())
      | (?P<name>[^\W\d]\w*)
      | (?P<op>==|!=|~=|>=|<=|[-+*/^()<>&|!~,])
    )""",
    re.VERBOSE,
)


# what an object column may hold and still be a numeric variable (numbers, booleans and
# missing values, as a column built from Python objects often is)
_NUMERIC_OBJECTS = ("integer", "floating", "mixed-integer-float", "decimal", "boolean", "empty")

# a column name made of Stata's characters (of any length), the only kind an abbreviation reaches
_ABBREVIABLE = re.compile(r"[^\W\d]\w*")


def plain_name(text) -> bool:
    """True for a name Stata could give a variable (letters, digits and underscores, not
    starting with a digit; longer than 32 characters here), other than ``_n`` and ``_N``,
    which are always the row number and the row count.  Only such text is read as a column
    without being parsed, where an expression may stand (an ``if`` condition, a weight)."""
    return isinstance(text, str) and _ABBREVIABLE.fullmatch(text) is not None and text not in ("_n", "_N")


def names_column(text, data) -> bool:
    """True where ``text``, standing where an expression may stand (an ``if`` condition, a
    weight), is read as the column of exactly that name, without being parsed.

    A column named as Stata names variables is read so.  A column only Python can name
    (``in sample``, ``w.1``) is read so only where the text cannot be an expression on this
    data: it does not parse, or it names something that is not there.  Text that can be
    evaluated is the expression, whatever the columns are called, so a column the command
    does not otherwise use never changes what an expression means.
    """
    if not isinstance(text, str) or text in ("_n", "_N") or text not in data.columns:
        return False
    if _ABBREVIABLE.fullmatch(text) is not None:
        return True
    try:
        evaluate(text, data)
    except UnusableColumn:
        return False
    except WooldidError as err:
        # not found, unbalanced parentheses or quotes, unknown function, invalid syntax
        return err.rc in (111, 132, 133, 198)
    return False


def _is_dates_dtype(dtype) -> bool:
    """A dtype of dates or times: date-times (with or without a time zone), time spans
    or periods."""
    return (
        pd.api.types.is_datetime64_any_dtype(dtype)
        or pd.api.types.is_timedelta64_dtype(dtype)
        or isinstance(dtype, pd.PeriodDtype)
    )


def _category_kind(col: pd.Series) -> str:
    """What the categories of a categorical column are: ``"numeric"`` (numbers or
    booleans, or no categories at all), ``"dates"``, or ``"text"`` (strings, or labels
    mixed with numbers, which is what ``pandas.read_stata`` gives for a value-labelled
    variable)."""
    cats = col.cat.categories
    if len(cats) == 0 or pd.api.types.is_numeric_dtype(cats.dtype) or pd.api.types.is_bool_dtype(cats.dtype):
        return "numeric"
    if cats.dtype == object and pd.api.types.infer_dtype(cats, skipna=True) == "integer":
        # Python integers too wide for int64
        return "numeric"
    if _is_dates_dtype(cats.dtype):
        return "dates"
    return "text"


def _category_values(col: pd.Series) -> np.ndarray:
    """The value of each row of a categorical with numeric categories, as float64;
    a missing row (code -1) is ``nan``."""
    cats = col.cat.categories.to_numpy(dtype=np.float64, na_value=np.nan)
    return np.append(cats, np.nan)[col.cat.codes.to_numpy()]


def is_text_categorical(col: pd.Series) -> bool:
    """True for a categorical column whose categories are not numbers or dates; it is
    read as a string variable."""
    return isinstance(col.dtype, pd.CategoricalDtype) and _category_kind(col) == "text"


def _categorical_hint(name: str) -> str:
    """A newline and the hint that follows the refusal of a text categorical as a
    string variable."""
    return (
        f"\n(variable {name} is a pandas categorical with text categories; to use the values stored in a "
        ".dta file, read it with pandas.read_stata(..., convert_categoricals=False))"
    )


def string_hint(data: pd.DataFrame, *names: str) -> str:
    """The lines that follow the refusal of a string variable: the hint for each column
    among ``names`` that is a pandas categorical with text categories (empty when there
    is none)."""
    return "".join(
        _categorical_hint(name)
        for name in dict.fromkeys(names)
        if name in data.columns and is_text_categorical(data[name])
    )


def is_numeric(col: pd.Series) -> bool:
    """True for a column Stata would hold as a numeric variable: numbers, booleans, a
    categorical whose categories are numbers (read as those values), or an object column
    of numbers and missing values."""
    if isinstance(col.dtype, pd.CategoricalDtype):
        return _category_kind(col) == "numeric"
    if pd.api.types.is_numeric_dtype(col) or pd.api.types.is_bool_dtype(col):
        return True
    if col.dtype == object:
        kind = pd.api.types.infer_dtype(col, skipna=True)
        # Python complex numbers are numbers, refused where read (as a complex dtype is)
        return kind in _NUMERIC_OBJECTS or (kind in ("complex", "mixed") and is_complex(col))
    return False


def is_dates(col: pd.Series) -> bool:
    """True for a column of dates or times: date-times (which is what ``pandas.read_stata``
    gives for a %td, %tm or %tc variable), time spans, periods, dates kept as Python
    objects, or a categorical of any of these."""
    if isinstance(col.dtype, pd.CategoricalDtype):
        return _category_kind(col) == "dates"
    if _is_dates_dtype(col.dtype):
        return True
    return col.dtype == object and pd.api.types.infer_dtype(col, skipna=True) in (
        "datetime", "datetime64", "date", "timedelta", "timedelta64", "period", "time",
    )


def dates_error(name: str) -> WooldidError:
    """The refusal of a column of dates or times where a number is needed."""
    return WooldidError(
        f"variable {name} holds dates; wooldid needs numbers here (for example, the year or a period count)",
        rc=109,
    )


def infinite_error(name: str) -> WooldidError:
    """The refusal of a column that holds an infinite value: Stata stores no infinities
    (``DataFrame.to_stata`` refuses such a column, ``import delimited`` reads it as text),
    so the Stata command never sees one."""
    return WooldidError(
        f"Error: {name} contains infinite values, which Stata cannot store. "
        "Set them to missing (nan) to leave those observations out.",
        rc=459,
    )


class UnusableColumn(WooldidError):
    """The refusal of a column that cannot be read as numbers without changing them
    (complex numbers, or integers too wide for a double): raised wherever the column is
    read, inside a screen's own check too."""


# the largest magnitude below which a double holds every integer
_EXACT_INTEGER = 2**53


def is_complex(col: pd.Series) -> bool:
    """True for a column (or a categorical's categories) of complex numbers, Python
    complex numbers in an object column among them."""
    dtype = col.cat.categories.dtype if isinstance(col.dtype, pd.CategoricalDtype) else col.dtype
    if pd.api.types.is_complex_dtype(dtype):
        return True
    if col.dtype != object:
        return False
    kind = pd.api.types.infer_dtype(col, skipna=True)
    if kind == "mixed" and col.hasnans:
        kind = pd.api.types.infer_dtype(col.dropna(), skipna=True)
    return kind == "complex"


def wide_integers(col: pd.Series) -> bool:
    """True for a column of integers (numpy, nullable, pyarrow, Python or Decimal
    integers, or a categorical of them) some of which lie beyond 2^53 in magnitude, where
    neighbouring integers become the same double."""
    if isinstance(col.dtype, pd.CategoricalDtype):
        cats = pd.Series(col.cat.categories)
        if not wide_integers(cats):
            return False
        # only the categories some row holds
        codes = col.cat.codes.to_numpy()
        used = np.zeros(len(cats), dtype=bool)
        used[codes[codes >= 0]] = True
        return wide_integers(cats[used])
    if pd.api.types.is_integer_dtype(col.dtype):
        if not col.notna().any():
            return False
        return int(col.max()) > _EXACT_INTEGER or int(col.min()) < -_EXACT_INTEGER
    if col.dtype != object:
        return False
    kind = pd.api.types.infer_dtype(col, skipna=True)
    if kind == "integer":
        try:
            try:
                ints = col.to_numpy().astype(np.int64)
            except (TypeError, ValueError):
                # missing values among the integers
                ints = col.dropna().to_numpy().astype(np.int64)
        except OverflowError:
            return True  # beyond int64
        return bool(np.any((ints > _EXACT_INTEGER) | (ints < -_EXACT_INTEGER)))
    if kind == "decimal":
        vals = col.dropna().to_numpy()
        big = vals[np.abs(vals.astype(np.float64)) >= _EXACT_INTEGER]
        return any(v.is_finite() and abs(v) > _EXACT_INTEGER and v == v.to_integral_value() for v in big)
    if kind == "mixed-integer-float":
        return any(
            isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_)) and abs(int(v)) > _EXACT_INTEGER
            for v in col
        )
    return False


def complex_error(name: str) -> WooldidError:
    """The refusal of a column of complex numbers where a number is needed."""
    return UnusableColumn(f"variable {name} is not numeric", rc=109)


def wide_error(name: str) -> WooldidError:
    """The refusal of a column of integers beyond 2^53 where its values are used."""
    return UnusableColumn(
        f"variable {name} holds integers too large to store exactly (beyond 2^53); recode them to smaller values",
        rc=459,
    )


def numeric_column(data: pd.DataFrame, name: str) -> np.ndarray:
    """A column as float64 with missing values as ``nan``; a categorical with numeric
    categories gives its category values."""
    if name not in data.columns:
        raise WooldidError(f"variable {name} not found", rc=111)
    col = data[name]
    if is_complex(col):
        raise complex_error(name)
    if wide_integers(col):
        raise wide_error(name)
    if isinstance(col.dtype, pd.CategoricalDtype) and _category_kind(col) == "numeric":
        return _category_values(col)
    if pd.api.types.is_bool_dtype(col) and not isinstance(col.dtype, pd.CategoricalDtype):
        return col.to_numpy(dtype=np.float64)
    if is_dates(col):
        raise dates_error(name)
    if not is_numeric(col):
        raise WooldidError(f"variable {name} is not numeric" + string_hint(data, name), rc=109)
    if col.dtype == object:
        col = col.where(col.notna(), np.nan).astype(np.float64)
    return pd.to_numeric(col, errors="coerce").to_numpy(dtype=np.float64, na_value=np.nan)


def _tokenize(text: str) -> List[tuple]:
    tokens: List[tuple] = []
    pos = 0
    text = text.rstrip()
    unquoted = ""  # the text read so far, with its quoted strings blanked
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if m is None or m.end() == pos:
            if text[pos:].lstrip().startswith(('"', '`"')):
                raise WooldidError("too few quotes", rc=132)
            literal = re.search(r"(?<![\w.])(td|tm|tq|th|tw|tc|tC)\s*\([^()]*$", unquoted)
            if literal:
                # a date literal with a time in it (tc(01jan2020 10:30:00)), refused as the others are
                raise WooldidError(f"unknown function {literal.group(1)}()", rc=133)
            raise WooldidError(f"invalid expression: {text!r}", rc=198)
        kind = m.lastgroup
        unquoted += " " * (m.end() - pos) if kind == "str" else text[pos:m.end()]
        pos = m.end()
        tokens.append((kind, m.group(kind)))
    return tokens


class _Str:
    """A string-valued operand; ``cats`` names the pandas categoricals with text
    categories it was made from.  ``kind`` (all ASCII, some lone byte) is found the first
    time it is needed and kept, so that an operand's text is scanned once; an operation
    that keeps ASCII text ASCII passes it on."""

    def __init__(self, values: np.ndarray, cats: Sequence[str] = (), kind: Optional[tuple] = None) -> None:
        self.values = values
        self.cats = tuple(cats)
        self._kind = kind

    @property
    def kind(self) -> tuple:
        if self._kind is None:
            self._kind = _kind(self.values)
        return self._kind


def _ascii(*operands) -> Optional[tuple]:
    """The kind of a result that is ASCII when its string operands are, where each is
    already known to be ASCII; else None (found when needed)."""
    known = all(a._kind is not None and a._kind[0] for a in operands if isinstance(a, _Str))
    return (True, False) if known else None


def _cats(*operands) -> tuple:
    """The text categoricals the string operands among ``operands`` were made from."""
    return tuple(dict.fromkeys(n for a in operands if isinstance(a, _Str) for n in a.cats))


def _mismatch(*operands) -> WooldidError:
    """Stata's refusal of a string where a number belongs (or the reverse), followed by
    the hint for each text categorical the string operands were made from."""
    return WooldidError("type mismatch" + "".join(map(_categorical_hint, _cats(*operands))), rc=109)


def _num(a) -> np.ndarray:
    """A numeric operand; a string one is a type mismatch."""
    if isinstance(a, _Str):
        raise _mismatch(a)
    return a


def _str(a) -> np.ndarray:
    """A string operand's values; a numeric one is a type mismatch."""
    if not isinstance(a, _Str):
        raise _mismatch()
    return a.values


def _big(a):
    """Missing compares as larger than any number."""
    return np.where(np.isnan(a), np.inf, a)


def _truth(a) -> np.ndarray:
    """Stata truth: anything nonzero, missing included, is true."""
    a = np.asarray(_num(a), dtype=np.float64)
    return ~(a == 0)


def _finite(a):
    """A result too large to hold is missing."""
    a = np.asarray(a, dtype=np.float64)
    return np.where(np.isfinite(a), a, np.nan)


def _vec(fn: Callable[[str], object], values: np.ndarray, otype=object) -> np.ndarray:
    """``fn`` applied to each distinct string once (a column holds few distinct values).
    The strings are hashed in a dict, not copied into an array as wide as the longest of
    them, so one long string costs its own length only (pandas.factorize is not used: before
    pandas 3 it takes any two strings holding lone surrogates for the same)."""
    if not len(values):
        return np.zeros(0, dtype=otype)
    index: Dict[str, int] = {}
    codes = np.array([index.setdefault(v, len(index)) for v in values.tolist()], dtype=np.intp)
    return np.array([fn(v) for v in index], dtype=otype)[codes]


# Stata holds text as UTF-8 bytes, and its functions without a u count and cut bytes: a
# string here is a Python str in which a byte that is not part of a whole character (what
# substr() leaves when it cuts one) is kept as a lone surrogate (Python's surrogateescape)
_LONE_BYTE = re.compile("[\udc80-\udcff]")


def _b(v: str) -> bytes:
    """A string's bytes as Stata holds them."""
    try:
        return v.encode("utf-8", "surrogateescape")
    except UnicodeEncodeError:  # a surrogate of another kind in the data
        return v.encode("utf-8", "surrogatepass")


def _u(b: bytes) -> str:
    """Bytes as a string: whole characters where the bytes make them, lone bytes kept."""
    return b.decode("utf-8", "surrogateescape")


def _icu(v: str) -> str:
    """A string as the u functions read it (ICU's reading of UTF-8): each run of lone bytes
    that could begin one character, and each other lone byte, is one replacement character
    U+FFFD.  Also the form in which a message shows text."""
    return _b(v).decode("utf-8", "replace") if _LONE_BYTE.search(v) else v


def _shown(v: str) -> str:
    """Text as a message shows it: each ill-formed byte sequence, and any surrogate, as
    U+FFFD, so that the message can be printed and written as UTF-8."""
    return _b(v).decode("utf-8", "replace")


def _kind(values: np.ndarray) -> tuple:
    """(all ASCII, some lone byte) for an array of strings."""
    text = "".join(values.tolist())
    ascii = text.isascii()
    return ascii, not ascii and _LONE_BYTE.search(text) is not None


def _canon(values: np.ndarray, lone: Optional[bool] = None) -> np.ndarray:
    """Strings with lone bytes rejoined into the characters they make (two halves of a
    cut character joined again are that character), so that two strings are equal
    exactly when their bytes are."""
    if not (_kind(values)[1] if lone is None else lone):
        return values
    return _vec(lambda v: _u(_b(v)), values)


def _keys(*operands: "_Str") -> tuple:
    """The operands' values as they order: Stata compares bytes, which order as the
    characters do unless a lone byte is among them."""
    if any(a.kind[1] for a in operands):
        return tuple(_vec(_b, a.values) for a in operands)
    return tuple(a.values for a in operands)


def _slice(ser: pd.Series, a: float, n: float) -> pd.Series:
    """:func:`_cut` on each string (or bytes) of a Series, with one start and one length."""
    if np.isnan(a) or int(a) == 0 or (not np.isnan(n) and n <= 0):
        return ser.str.slice(0, 0)
    k, m = int(a), (None if np.isnan(n) else int(n))
    if k > 0:
        return ser.str.slice(k - 1, None if m is None else k - 1 + m)
    stop = None if m is None or k + m >= 0 else k + m
    return ser.str.slice(k, stop).where(ser.str.len() >= -k, ser.str.slice(0, 0))


# one character for the u functions (Unicode's rule of maximal subparts, which ICU follows):
# a lone byte that begins a character together with those of the following lone bytes that
# could still continue it (after E0 only A0-BF, after ED 80-9F, after F0 90-BF, after F4
# 80-8F, else 80-BF), and any other lone byte alone
_C = "[\udc80-\udcbf]"
_UNIT = re.compile(
    f"[\udcc2-\udcdf]{_C}?"
    f"|\udce0(?:[\udca0-\udcbf]{_C}?)?"
    f"|[\udce1-\udcec\udcee\udcef](?:{_C}{_C}?)?"
    f"|\udced(?:[\udc80-\udc9f]{_C}?)?"
    f"|\udcf0(?:[\udc90-\udcbf](?:{_C}{_C}?)?)?"
    f"|[\udcf1-\udcf3](?:{_C}(?:{_C}{_C}?)?)?"
    f"|\udcf4(?:[\udc80-\udc8f](?:{_C}{_C}?)?)?"
    "|.",
    re.S,
)


def _units(v: str):
    """The characters of a string as the u functions count them, each with its own bytes
    (the string itself when it holds no lone byte)."""
    return _UNIT.findall(v) if _LONE_BYTE.search(v) else v


_ASCII_LOWER = str.maketrans("ABCDEFGHIJKLMNOPQRSTUVWXYZ", "abcdefghijklmnopqrstuvwxyz")
_ASCII_UPPER = str.maketrans("abcdefghijklmnopqrstuvwxyz", "ABCDEFGHIJKLMNOPQRSTUVWXYZ")


def _scalar(a) -> Optional[float]:
    """The common value of a numeric argument that is the same on every row, else None."""
    a = np.asarray(_num(a), dtype=np.float64)
    if a.size and (np.all(a == a.flat[0]) or np.all(np.isnan(a))):
        return float(a.flat[0])
    return None


# ---------------------------------------------------------------------------- functions
def _f_inlist(x, *vals):
    if isinstance(x, _Str):
        out = np.zeros(len(x.values), dtype=bool)
        for v in vals:
            out |= x.values == _str(v)
        return out.astype(np.float64)
    out = np.zeros(np.shape(x), dtype=bool)
    for v in vals:
        out |= _big(x) == _big(_num(v))
    return out.astype(np.float64)


def _f_inrange(x, lo, hi):
    """``lo <= x <= hi``; a missing bound is no bound, and a missing ``x`` is never in range."""
    if isinstance(x, _Str):
        # an empty string is a missing one, never in range
        _str(lo), _str(hi)
        a, b, c = _keys(x, lo, hi)
        return np.array([e != "" and (lv <= v <= hv) for e, v, lv, hv in zip(x.values, a, b, c)], dtype=np.float64)
    x, lo, hi = _num(x), _num(lo), _num(hi)
    with np.errstate(invalid="ignore"):
        lo_ok = np.isnan(lo) | (x >= lo)
        hi_ok = np.isnan(hi) | (x <= hi)
    return (lo_ok & hi_ok & ~np.isnan(x)).astype(np.float64)


def _f_exp(a):
    with np.errstate(over="ignore", invalid="ignore"):
        return _finite(np.exp(a))


def _f_cond(c, a, b, miss=None):
    pick = _truth(c)
    if isinstance(a, _Str) or isinstance(b, _Str):
        out = np.where(pick, _str(a), _str(b))
        if miss is not None:
            out = np.where(np.isnan(_num(c)), _str(miss), out)
        return _Str(out.astype(object))
    out = np.where(pick, _num(a), _num(b))
    if miss is not None:
        out = np.where(np.isnan(c), _num(miss), out)
    return out.astype(np.float64)


def _f_mod(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        out = a - b * np.floor(a / b)
    return np.where(b <= 0, np.nan, out)


def _f_round(a, unit=1.0):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(unit == 0, a, np.floor(a / unit + 0.5) * unit)


def _f_missing(*args):
    out = np.zeros(len(args[0].values) if isinstance(args[0], _Str) else np.shape(args[0]), dtype=bool)
    for a in args:
        out |= (a.values == "") if isinstance(a, _Str) else np.isnan(a)
    return out.astype(np.float64)


def _f_rowmin(*args):
    return np.fmin.reduce(np.broadcast_arrays(*args))


def _f_rowmax(*args):
    return np.fmax.reduce(np.broadcast_arrays(*args))


def _f_float(a):
    with np.errstate(over="ignore", invalid="ignore"):
        return _finite(np.asarray(a, dtype=np.float32).astype(np.float64))


def _f_log10(a):
    return np.where(a > 0, np.log10(np.where(a > 0, a, 1.0)), np.nan)


def _f_normal(a):
    from scipy.special import ndtr

    return ndtr(a)


def _f_invnormal(a):
    from scipy.special import ndtri

    with np.errstate(invalid="ignore", divide="ignore"):
        return _finite(np.where((a > 0) & (a < 1), ndtri(np.where((a > 0) & (a < 1), a, 0.5)), np.nan))


def _f_logit(a):
    with np.errstate(invalid="ignore", divide="ignore"):
        return _finite(np.where((a > 0) & (a < 1), np.log(a / (1 - a)), np.nan))


def _f_invlogit(a):
    with np.errstate(over="ignore"):
        return 1.0 / (1.0 + np.exp(-a))


def _lengths(values: np.ndarray) -> np.ndarray:
    """The number of characters (code points) of each string."""
    return pd.Series(values, dtype=object).str.len().to_numpy(dtype=np.float64)


def _f_strlen(s):
    """Stata's strlen() and length(): the length in bytes, as Stata stores text in UTF-8."""
    vals = _str(s)
    if s.kind[0]:
        return _lengths(vals)
    return _vec(lambda v: len(_b(v)), vals, np.float64)


def _f_ustrlen(s):
    """ustrlen(): the characters, each ill-formed byte sequence counting as one."""
    vals = _str(s)
    if not s.kind[1]:
        return _lengths(vals)
    return _vec(lambda v: len(_icu(v)), vals, np.float64)


# the numeric formats string() writes exactly as Stata 19 does (checked on some 5,000
# numbers in each %w.dg, %w.df and %w.de up to %22.12; a missing value is ".")
_STRING_FORMAT = re.compile(r"%(-?)(0?)(\d+)\.(\d+)([gfe])(c?)")


def _string_format(fmt: str) -> Optional[tuple]:
    """(left-justified, zero-filled, width, decimals, kind, commas) of a format string()
    takes, or None."""
    m = _STRING_FORMAT.fullmatch(fmt)
    if m is None:
        return None
    w, d, kind, comma = int(m.group(3)), int(m.group(4)), m.group(5), m.group(6) == "c"
    if kind == "g":
        ok = not comma and w <= 21 and ((d == 0 and w >= 4) or 2 <= d <= min(w - 7, 12))
    else:
        ok = d < w <= 22 and d <= 12 and not (comma and kind == "e")
    return (m.group(1) == "-", m.group(2) == "0", w, d, kind, comma) if ok else None


def _string_of(x: float, left: bool, zero: bool, w: int, d: int, kind: str, comma: bool) -> str:
    """One number as Stata's string(x, fmt) writes it: the formatted text without leading
    blanks (a left-justified format keeps its trailing ones)."""
    from decimal import Decimal

    from ._display import _exp_parts, _fmt_g, _round_fixed

    def exp_text(a, places: int) -> str:
        # at least one mantissa place, at most w - 7 (w - 8, down to none, beside a
        # three-digit exponent)
        places = max(1, min(places, w - 7))
        if abs(_exp_parts(a, places)[1]) >= 100:
            places = min(places, max(0, w - 8))
        mant, ex = _exp_parts(a, places)
        return f"{mant:f}{'.' if places == 0 else ''}e{'-' if ex < 0 else '+'}{abs(ex):02d}"

    neg = x < 0
    if np.isnan(x):
        body, neg = ".", False
    elif kind == "f":
        a = Decimal(abs(x))
        # Stata counts the sign and the integer digits only from 1 up
        lead = (1 if neg else 0) + a.adjusted() + 1 if a >= 1 else (1 if a == 0 else 0)
        if lead + (1 + d if d > 0 else 0) > max(w, 8):
            body = exp_text(a, w - 7 if d == 0 else d)
        else:
            body = _round_fixed(a, d, half_even=True)
            head, _, tail = body.partition(".")
            with_commas = f"{int(head):,}" + ("." + tail if tail else "")
            if comma and (1 if neg else 0) + len(with_commas) <= w:
                body = with_commas
            elif zero and not comma:
                # zero-filled to the width, left-justified or not
                body = body.rjust(w - (1 if neg else 0), "0")
    else:
        # the general and exponential formats round the value as held to 19 digits first
        a = Decimal(format(abs(x), ".19g"))
        if kind == "e" and a == 0:
            body = "0." + "0" * max(1, min(w - 7 if d == 0 else d, w - 7)) + "e+00"
        elif kind == "e":
            body = exp_text(a, w - 7 if d == 0 else d)
        elif a == 0:
            body, neg = "0", False
        else:
            body = _fmt_g(a, w, d)[0]
    if neg:
        body = "-" + body
    return body.ljust(w) if left else body


def _f_string(x, fmt=None, *, name: str = "string"):
    """Stata's string() and strofreal(): a number as text in the format ``fmt`` (``%9.0g``
    by default); an empty or blank format gives "", as in Stata, and another format outside
    ``_string_format`` is refused."""
    vals = np.asarray(_num(x), dtype=np.float64)
    fmts = np.full(vals.shape, "%9.0g", dtype=object) if fmt is None else _str(fmt)
    out = np.empty(vals.shape, dtype=object)
    for f in dict.fromkeys(fmts.tolist()):
        if not f.strip():
            out[fmts == f] = ""
            continue
        parts = _string_format(f)
        if parts is None:
            # a lone byte in the format is shown as U+FFFD, so that the message can be printed
            raise WooldidError(f"format {_shown(f)} not supported in {name}()", rc=198)
        rows = fmts == f
        uniq, inverse = np.unique(vals[rows], return_inverse=True)
        out[rows] = np.array([_string_of(v, *parts) for v in uniq], dtype=object)[inverse.ravel()]
    return _Str(out, kind=(True, False))


# Stata's dates: a daily date counts days from 01jan1960 (proleptic Gregorian calendar) and
# runs from 01jan0100 to 31dec9999; a fractional date is taken at its integer part.  The
# rules below were read off Stata 19 on a grid of missing, fractional, negative and
# out-of-range arguments.
_DAY_MIN, _DAY_MAX = -679350, 2936549
_EPOCH = 715815  # 01jan1960 counted in days from 01mar0000


def _days(y, m, d) -> np.ndarray:
    """The daily date of integer arrays of year, month and day."""
    y = y - (m <= 2)
    era = np.floor_divide(y, 400)
    yoe = y - era * 400
    doy = (153 * np.where(m > 2, m - 3, m + 9) + 2) // 5 + d - 1
    return era * 146097 + yoe * 365 + yoe // 4 - yoe // 100 + doy - _EPOCH


def _first_of(y, m, ok) -> np.ndarray:
    """The daily date of the first day of month ``m`` of year ``y`` where ``ok``, else nan."""
    yi, mi = np.where(ok, y, 2000).astype(np.int64), np.where(ok, m, 1).astype(np.int64)
    return np.where(ok, _days(yi, mi, 1).astype(np.float64), np.nan)


def _civil(e, extra: int = 0) -> tuple:
    """(year, month, day, whole days) of daily dates; nan outside Stata's range, which
    ``extra`` days widen at the top (dow() takes one more day)."""
    e = np.asarray(e, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        ok = (e >= _DAY_MIN) & (e < _DAY_MAX + 1 + extra)
    k = np.floor(np.where(ok, e, 0.0))
    z = k.astype(np.int64) + _EPOCH
    era = np.floor_divide(z, 146097)
    doe = z - era * 146097
    yoe = (doe - doe // 1460 + doe // 36524 - doe // 146096) // 365
    doy = doe - (365 * yoe + yoe // 4 - yoe // 100)
    mp = (5 * doy + 2) // 153
    m = np.where(mp < 10, mp + 3, mp - 9)
    parts = (yoe + era * 400 + (m <= 2), m, doy - (153 * mp + 2) // 5 + 1, k)
    return tuple(np.where(ok, np.asarray(v, dtype=np.float64), np.nan) for v in parts)


def _f_dow(e):
    return np.mod(_civil(e, extra=1)[3] + 5, 7)


def _f_doy(e):
    y, _, _, k = _civil(e)
    return k - _first_of(y, 1, ~np.isnan(y)) + 1


def _f_week(e):
    return np.minimum(np.floor((_f_doy(e) - 1) / 7) + 1, 52)


def _f_wofd(e):
    # Stata returns meaningless numbers outside 0100-9999 here; this gives missing
    return (_civil(e)[0] - 1960) * 52 + _f_week(e) - 1


def _per_year(per: int):
    """mofd(), qofd() and hofd(): the period date of a daily date, ``per`` periods a year."""

    def f(e):
        y, m = _civil(e)[:2]
        return (y - 1960) * per + np.floor((m - 1) / (12 // per))

    return f


def _period_start(per: int, lo: int, hi: int, first: Callable):
    """dofm(), dofq(), dofh() and dofw(): the first day of a period date with ``per``
    periods a year, valid from ``lo`` to ``hi``; ``first`` gives it from year and period."""

    def f(e):
        e = np.asarray(e, dtype=np.float64)
        with np.errstate(invalid="ignore"):
            ok = (e >= lo) & (e < hi + 1)
        k = np.floor(np.where(ok, e, 0.0))
        y = 1960 + np.floor(k / per)
        return first(y, k - (y - 1960) * per + 1, ok)

    return f


def _f_dofy(e):
    e = np.asarray(e, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        ok = (e >= 100) & (e < 10000)
    return _first_of(np.floor(np.where(ok, e, 2000.0)), 1, ok)


def _f_mdy(m, d, y):
    """mdy(): each argument taken at its integer part; missing for a day that does not exist."""
    m, d, y = np.floor(m), np.floor(d), np.floor(y)
    with np.errstate(invalid="ignore"):
        ok = (m >= 1) & (m <= 12) & (d >= 1) & (d <= 31) & (y >= 100) & (y <= 9999)
    e = _days(*(np.where(ok, a, 1).astype(np.int64) for a in (y, m, d))).astype(np.float64)
    _, m2, d2, _ = _civil(np.where(ok, e, np.nan))
    return np.where(ok & (m2 == m) & (d2 == d), e, np.nan)


def _year_period(per: int):
    """ym(), yq(), yh() and yw(): years 1000 to 9999 and periods 1 to ``per``, fractions kept."""

    def f(y, p):
        with np.errstate(invalid="ignore"):
            ok = (y >= 1000) & (y <= 9999) & (p >= 1) & (p <= per)
        return np.where(ok, (y - 1960) * per + p - 1, np.nan)

    return f


def _cut(v, a: float, n: float):
    """Stata's substr() rule on a string or its bytes: from position a (counted from the end
    when negative), n long (to the end when missing); each taken at its integer part."""
    if np.isnan(a) or a == 0 or (not np.isnan(n) and n <= 0):
        return v[:0]
    start = int(a) - 1 if a > 0 else len(v) + int(a)
    if start < 0 or start >= len(v):
        return v[:0]
    return v[start:] if np.isnan(n) else v[start : start + int(n)]


def _substr(chars: bool):
    """substr() counts bytes (it can cut a character, leaving lone bytes); usubstr()
    counts characters."""

    def one(v: str, a: float, n: float) -> str:
        return "".join(_cut(_units(v), a, n)) if chars else _u(_cut(_b(v), a, n))

    def f(s, n1, n2):
        vals = _str(s)
        ascii, lone = s.kind
        kind = (True, False) if ascii else None
        a1, a2 = _scalar(n1), _scalar(n2)
        if a1 is not None and a2 is not None:
            ser = pd.Series(vals, dtype=object)
            if ascii or (chars and not lone):
                return _Str(_slice(ser, a1, a2).to_numpy(dtype=object), kind=kind)
            if not chars:
                try:
                    cut = _slice(ser.str.encode("utf-8", "surrogateescape"), a1, a2)
                    return _Str(cut.str.decode("utf-8", "surrogateescape").to_numpy(dtype=object))
                except UnicodeEncodeError:
                    pass
            return _Str(_vec(lambda v: one(v, a1, a2), vals))
        n1 = np.broadcast_to(np.asarray(_num(n1), dtype=np.float64), vals.shape)
        n2 = np.broadcast_to(np.asarray(_num(n2), dtype=np.float64), vals.shape)
        cut = _cut if ascii else one  # in ASCII text a character is a byte
        return _Str(np.array([cut(v, a, b) for v, a, b in zip(vals, n1, n2)], dtype=object), kind=kind)

    return f


def _same(values: np.ndarray) -> bool:
    """True when an argument is the same on every row (and there is a row)."""
    return bool(len(values)) and bool(np.all(values == values[0]))


def _f_strpos(s1, s2):
    """strpos(): the byte position of s2 in s1 (0 when s1 is empty)."""
    hay, needles = _str(s1), _str(s2)
    if s1.kind[0]:
        # in ASCII text a byte is a character, and only ASCII can match
        if _same(needles):
            found = pd.Series(hay, dtype=object).str.find(needles[0]).to_numpy(dtype=np.float64) + 1
            return np.where(hay == "", 0.0, found)
        hl = hay.tolist()
        found = np.fromiter(map(str.find, hl, needles.tolist()), dtype=np.float64, count=len(hl)) + 1
        if "" in hl:
            found[hay == ""] = 0.0
        return found
    if _same(needles):
        nb = _b(needles[0])
        return _vec(lambda v: _b(v).find(nb) + 1.0 if v else 0.0, hay, np.float64)
    return np.array([_b(a).find(_b(b)) + 1.0 if a else 0.0 for a, b in zip(hay, needles)], dtype=np.float64)


def _f_ustrpos(s1, s2, n=None):
    """ustrpos(): the character position of s2 in s1, each ill-formed byte sequence one
    character (U+FFFD, so that any two of them match); 0 when s1 or s2 is empty.  The
    third argument is the character position the search starts from: below 1 it is 1,
    and a missing one gives 0."""
    hay, needles = _str(s1), _str(s2)
    if s1.kind[1]:
        hay = _vec(_icu, hay)
    if s2.kind[1]:
        needles = _vec(_icu, needles)
    if n is None:
        starts, start = None, 0.0
    else:
        starts = np.broadcast_to(np.asarray(_num(n), dtype=np.float64), hay.shape)
        start = _scalar(starts)
    if start is not None and _same(needles):
        if not needles[0] or np.isnan(start) or start <= -2.0**31:
            return np.zeros(len(hay))
        found = pd.Series(hay, dtype=object).str.find(needles[0], max(int(start), 1) - 1)
        return found.to_numpy(dtype=np.float64) + 1
    if starts is None:
        starts = np.zeros(len(hay))
    return np.array([0.0 if not b or np.isnan(k) or k <= -2.0**31 else a.find(b, max(int(k), 1) - 1) + 1.0
                     for a, b, k in zip(hay, needles, starts)], dtype=np.float64)


def _str_map(fn: Callable[[str], str]):
    """A function applied to each string; ASCII text stays ASCII."""
    return lambda s: _Str(_vec(fn, _str(s)), kind=_ascii(s))


def _ascii_case(table: dict, method: str):
    """Stata's lower() and upper(): the ASCII letters converted, any other character kept."""

    def f(s):
        vals = _str(s)
        if s.kind[0]:
            return _Str(getattr(pd.Series(vals, dtype=object).str, method)().to_numpy(dtype=object), kind=(True, False))
        return _Str(_vec(lambda v: v.translate(table), vals))

    return f


def _unicode_case(method: str):
    """ustrlower() and ustrupper(): every letter converted, with each ill-formed byte
    sequence written as U+FFFD, as ICU does."""
    convert = getattr(str, method)

    def f(s):
        vals = _str(s)
        if s.kind[0]:
            return _Str(getattr(pd.Series(vals, dtype=object).str, method)().to_numpy(dtype=object), kind=(True, False))
        return _Str(_vec(lambda v: convert(_icu(v)), vals))

    return f


# the characters ustrtrim() strips: Unicode's White_Space (Stata 19 on every code point; the
# separators U+001C to U+001F, which Python's str.strip() also strips, are kept)
_WHITE_SPACE = "\t\n\x0b\x0c\r \x85\xa0\u1680" + "".join(map(chr, range(0x2000, 0x200B))) + "\u2028\u2029\u202f\u205f\u3000"


def _f_itrim(v: str) -> str:
    """stritrim(): runs of blanks inside the text collapsed to one; leading and trailing
    blanks are kept."""
    m = re.fullmatch(r"( *)(.*?)( *)", v, re.S)
    return m.group(1) + re.sub(" +", " ", m.group(2)) + m.group(3)


# real(): what Stata 19 reads as a number (checked on some 170 spellings).  Blanks around the
# number are dropped and nothing else is; the digits are ASCII; the exponent letter is e, E,
# d or D; the hexadecimal form is %21x's, 1.hhh followed by X, a sign and up to three hex
# digits of exponent (and a zero written with exponent -3ff).  A value from 2^1023 up is
# missing, as Stata's missing values begin there.
_REAL = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?")
_REAL_HEX = re.compile(r"([+-]?)([01])\.([0-9a-fA-F]{1,13})[xX]([+-][0-9a-fA-F]{1,3})")
_D_EXPONENT = str.maketrans("dD", "ee")


def _real_of(v: str) -> float:
    """real() of one string (missing as nan)."""
    text = v.strip(" ")
    if _REAL.fullmatch(text):
        x = float(text.translate(_D_EXPONENT))
    else:
        m = _REAL_HEX.fullmatch(text)
        if m is None:
            return np.nan
        sign, lead, digits, power = m.group(1), m.group(2), m.group(3), int(m.group(4), 16)
        if power == -0x3FF and int(digits, 16) == 0:
            return 0.0
        if lead != "1" or not -0x3FE <= power <= (0x3FF if sign == "-" else 0x3FE):
            return np.nan
        x = float.fromhex(f"{sign}0x1.{digits}p{power}")
    return np.nan if x >= 2.0**1023 or x == -np.inf else x


def _f_real(s):
    return _vec(_real_of, _str(s), np.float64)


# Stata's character classes ([[:alpha:]] ...), as the code points (ranges, in hex) each holds.
# regexm() reads bytes: an ASCII set, nothing from 0x80 up (Stata 19 on every byte; [:blank:]
# holds the vertical tab).  ustrregexm() reads characters with ICU, whose Unicode tables are
# Stata 19's (version 13); the classes below are copied from Stata on every code point, and
# the others ([:alpha:], [:alnum:], [:upper:], [:lower:], [:graph:], [:print:], [:word:] and
# ICU's own properties) are refused, as no table here gives Stata's sets exactly.
def _ranges(text: str) -> tuple:
    return tuple((int(a, 16), int(b or a, 16)) for a, _, b in (w.partition("-") for w in text.split()))


_BYTE_CLASS = {name: _ranges(text) for name, text in {
    "alpha": "41-5a 61-7a", "digit": "30-39", "alnum": "30-39 41-5a 61-7a", "upper": "41-5a", "lower": "61-7a",
    "space": "9-d 20", "blank": "9 b 20", "punct": "21-2f 3a-40 5b-60 7b-7e", "xdigit": "30-39 41-46 61-66",
    "cntrl": "0-1f 7f", "graph": "21-7e", "print": "20-7e", "word": "30-39 41-5a 5f 61-7a",
}.items()}
_ICU_DIGITS = (
    "30-39 660-669 6f0-6f9 7c0-7c9 966-96f 9e6-9ef a66-a6f ae6-aef b66-b6f be6-bef c66-c6f ce6-cef d66-d6f "
    "de6-def e50-e59 ed0-ed9 f20-f29 1040-1049 1090-1099 17e0-17e9 1810-1819 1946-194f 19d0-19d9 1a80-1a89 "
    "1a90-1a99 1b50-1b59 1bb0-1bb9 1c40-1c49 1c50-1c59 a620-a629 a8d0-a8d9 a900-a909 a9d0-a9d9 a9f0-a9f9 "
    "aa50-aa59 abf0-abf9 ff10-ff19 104a0-104a9 10d30-10d39 11066-1106f 110f0-110f9 11136-1113f 111d0-111d9 "
    "112f0-112f9 11450-11459 114d0-114d9 11650-11659 116c0-116c9 11730-11739 118e0-118e9 11950-11959 "
    "11c50-11c59 11d50-11d59 11da0-11da9 16a60-16a69 16b50-16b59 1d7ce-1d7ff 1e140-1e149 1e2f0-1e2f9 "
    "1e950-1e959 1fbf0-1fbf9"
)
_ICU_CLASS = {name: tuple(sorted(_ranges(text))) for name, text in {
    "digit": _ICU_DIGITS,
    "xdigit": _ICU_DIGITS + " 41-46 61-66 ff21-ff26 ff41-ff46",
    "space": "9-d 20 85 a0 1680 2000-200a 2028-2029 202f 205f 3000",
    "blank": "9 20 a0 1680 2000-200a 202f 205f 3000",
    "cntrl": "0-1f 7f-9f",
    "punct": (
        "21-23 25-2a 2c-2f 3a-3b 3f-40 5b-5d 5f 7b 7d a1 a7 ab b6-b7 bb bf 37e 387 55a-55f 589-58a 5be 5c0 5c3 "
        "5c6 5f3-5f4 609-60a 60c-60d 61b 61e-61f 66a-66d 6d4 700-70d 7f7-7f9 830-83e 85e 964-965 970 9fd a76 "
        "af0 c77 c84 df4 e4f e5a-e5b f04-f12 f14 f3a-f3d f85 fd0-fd4 fd9-fda 104a-104f 10fb 1360-1368 1400 "
        "166e 169b-169c 16eb-16ed 1735-1736 17d4-17d6 17d8-17da 1800-180a 1944-1945 1a1e-1a1f 1aa0-1aa6 "
        "1aa8-1aad 1b5a-1b60 1bfc-1bff 1c3b-1c3f 1c7e-1c7f 1cc0-1cc7 1cd3 2010-2027 2030-2043 2045-2051 "
        "2053-205e 207d-207e 208d-208e 2308-230b 2329-232a 2768-2775 27c5-27c6 27e6-27ef 2983-2998 29d8-29db "
        "29fc-29fd 2cf9-2cfc 2cfe-2cff 2d70 2e00-2e2e 2e30-2e4f 2e52 3001-3003 3008-3011 3014-301f 3030 303d "
        "30a0 30fb a4fe-a4ff a60d-a60f a673 a67e a6f2-a6f7 a874-a877 a8ce-a8cf a8f8-a8fa a8fc a92e-a92f a95f "
        "a9c1-a9cd a9de-a9df aa5c-aa5f aade-aadf aaf0-aaf1 abeb fd3e-fd3f fe10-fe19 fe30-fe52 fe54-fe61 fe63 "
        "fe68 fe6a-fe6b ff01-ff03 ff05-ff0a ff0c-ff0f ff1a-ff1b ff1f-ff20 ff3b-ff3d ff3f ff5b ff5d ff5f-ff65 "
        "10100-10102 1039f 103d0 1056f 10857 1091f 1093f 10a50-10a58 10a7f 10af0-10af6 10b39-10b3f "
        "10b99-10b9c 10ead 10f55-10f59 11047-1104d 110bb-110bc 110be-110c1 11140-11143 11174-11175 "
        "111c5-111c8 111cd 111db 111dd-111df 11238-1123d 112a9 1144b-1144f 1145a-1145b 1145d 114c6 "
        "115c1-115d7 11641-11643 11660-1166c 1173c-1173e 1183b 11944-11946 119e2 11a3f-11a46 11a9a-11a9c "
        "11a9e-11aa2 11c41-11c45 11c70-11c71 11ef7-11ef8 11fff 12470-12474 16a6e-16a6f 16af5 16b37-16b3b "
        "16b44 16e97-16e9a 16fe2 1bc9f 1da87-1da8b 1e95e-1e95f"
    ),
}.items()}


def _escape(c: int) -> str:
    return f"\\x{c:02x}" if c < 0x100 else f"\\u{c:04x}" if c < 0x10000 else f"\\U{c:08x}"


def _class_set(name: str, icu: bool) -> str:
    """The members of the class ``name`` (``^name`` for its complement) as the inside of a
    Python set.  ICU matches a name ignoring case, blanks, underscores and hyphens, Stata's
    byte engine ignoring case only."""
    negate = name.startswith("^")
    key = name[1:] if negate else name
    key = re.sub(r"[ _-]", "", key).lower() if icu else key.lower()
    ranges = (_ICU_CLASS if icu else _BYTE_CLASS).get(key)
    if ranges is None:
        raise re.error(f"class [:{name}:] not supported")
    if negate:
        top, rest, low = (0x10FFFF if icu else 0xFF), [], 0
        for a, b in ranges:
            if a > low:
                rest.append((low, a - 1))
            low = b + 1
        if low <= top:
            rest.append((low, top))
        ranges = rest
    return "".join(_escape(a) if a == b else f"{_escape(a)}-{_escape(b)}" for a, b in ranges)


def _classes(p: str, icu: bool) -> str:
    """A pattern with Stata's character classes written as Python sets (the pattern itself
    when it holds none).  What Python would read otherwise than Stata is refused (re.error):
    an unknown class, a class at either end of a range, an unclosed class, a collating element
    or an equivalence class, "--" after a range or a class, and for ICU a set inside a set or
    an operation on sets (&&, --)."""
    if "[" not in p:
        return p
    out, changed, i, n = [], False, 0, len(p)
    while i < n:
        c = p[i]
        if c == "\\":
            out.append(p[i:i + 2])
            i += 2
            continue
        if c != "[":
            out.append(c)
            i += 1
            continue
        end = p.find(":]", i + 2) if icu and p.startswith("[:", i) else -1
        if end >= 0:
            # ICU reads [:name:] standing alone as the class
            out.append("[" + _class_set(p[i + 2:end], icu) + "]")
            changed, i = True, end + 2
            continue
        j, items = i + 1, []
        for lead in ("^", "]"):
            if p.startswith(lead, j):
                items.append("\\" + lead if lead == "]" else lead)
                j += 1
        first = len(items)
        # start: True after a single character that could begin a range, None after the "-"
        # of a range, False after a range or a class
        start = False
        while j < n and p[j] != "]":
            ch = p[j]
            if ch == "\\":
                items.append(p[j:j + 2])
                j += 2
                start = start is not None
            elif p.startswith("[:", j):
                end = p.find(":]", j + 2)
                if end < 0:
                    raise re.error("unclosed class")
                if (len(items) > first + 1 and items[-1] == "-") or (p[end + 2:end + 3] == "-" and p[end + 3:end + 4] != "]"):
                    raise re.error("class at the end of a range")
                items.append(_class_set(p[j + 2:end], icu))
                changed, j, start = True, end + 2, False
            elif ch == "[" and (icu or p[j + 1:j + 2] in (".", "=")):
                raise re.error("set inside a set")
            elif icu and ch in "&-" and p[j + 1:j + 2] == ch:
                raise re.error("operation on sets")
            elif ch == "-" and p[j + 1:j + 2] == "-" and not start and len(items) > first:
                # "--" after a range or a class: Stata's byte engine reads an invalid
                # pattern, Python a range from "-"
                raise re.error("range from -")
            else:
                start = None if ch == "-" and start and p[j + 1:j + 2] != "]" else start is not None
                items.append("\\[" if ch == "[" else ch)
                j += 1
        if j >= n:
            if changed:
                # an unclosed set that holds a class (Python would read "[[:alpha:]" as a set)
                raise re.error("unclosed set")
            break  # an unclosed set, which Python reads as it did before
        out.append("[" + "".join(items) + "]")
        i = j + 1
    return "".join(out) if changed else p


@functools.lru_cache(maxsize=256)
def _regex(pattern: str, chars: bool):
    """A pattern compiled for ustrregexm() (``chars``, on its ICU reading) or for regexm()
    (on bytes).  Python's notes on sets it may read differently in a later version are
    silenced: the sets are read as Stata reads them (a [ inside a set is a [)."""
    text = _classes(_icu(pattern), True) if chars else _classes(_b(pattern).decode("latin-1"), False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return re.compile(text if chars else text.encode("latin-1"))


def _regexm(chars: bool):
    """regexm() matches bytes (``.`` is one byte), ustrregexm() characters, each ill-formed
    byte sequence one U+FFFD."""
    conv = _icu if chars else _b

    def f(s, pattern):
        vals, pats = _str(s), _str(pattern)
        if _same(pats):
            rx = _regex(pats[0], chars)
            return _vec(lambda v: rx.search(conv(v)) is not None, vals, np.float64)
        return np.array([_regex(p, chars).search(conv(v)) is not None for v, p in zip(vals, pats)], dtype=np.float64)

    return f


def _subinstr(chars: bool):
    """subinstr() replaces bytes, usubinstr() characters; an empty s2, and a count below 1,
    replace nothing, and a missing count replaces every occurrence.  usubinstr() writes each
    ill-formed byte sequence as U+FFFD, as ICU does, whether or not it replaces anything."""

    def one(a: str, b: str, c: str, k: float, lone: bool) -> str:
        if chars and lone:
            a, b, c = _icu(a), _icu(b), _icu(c)
        if not b:
            return a
        count = -1 if np.isnan(k) or k >= 2.0**62 else max(int(k), 0)
        if chars or not lone:
            # in text without lone bytes a whole character matches only whole characters
            return a.replace(b, c, count)
        return _u(_b(a).replace(_b(b), _b(c), count))

    def f(s1, s2, s3, n):
        vals, olds, news = _str(s1), _str(s2), _str(s3)
        counts = np.broadcast_to(np.asarray(_num(n), dtype=np.float64), vals.shape)
        lone = s1.kind[1] or s2.kind[1] or s3.kind[1]
        kind = (True, False) if s1.kind[0] and s2.kind[0] and s3.kind[0] else None
        k = _scalar(counts)
        if k is not None and _same(olds) and _same(news):
            b, c = olds[0], news[0]
            if not lone:
                count = -1 if np.isnan(k) or k >= 2.0**62 else max(int(k), 0)
                out = vals if not b or count == 0 else np.array([a.replace(b, c, count) for a in vals], dtype=object)
                return _Str(out, kind=kind)
            return _Str(_vec(lambda a: one(a, b, c, k, lone), vals), kind=kind)
        return _Str(np.array([one(a, b, c, k, lone) for a, b, c, k in zip(vals, olds, news, counts)], dtype=object),
                    kind=kind)

    return f


def _words(v: str) -> List[str]:
    """The words of a string: Stata separates them by blanks only."""
    return [w for w in v.split(" ") if w]


def _f_word(s, n):
    ks = np.broadcast_to(np.asarray(_num(n), dtype=np.float64), _str(s).shape)
    out = []
    for v, k in zip(_str(s), ks):
        words = _words(v)
        if np.isnan(k) or k == 0:
            out.append("")
            continue
        idx = int(k) - 1 if k > 0 else len(words) + int(k)
        out.append(words[idx] if 0 <= idx < len(words) else "")
    return _Str(np.array(out, dtype=object), kind=_ascii(s))


def _f_wordcount(s):
    return _vec(lambda v: len(_words(v)), _str(s), np.float64)


# functions whose arguments may be strings; the others take numbers only
_STRING_FUNCS: Dict[str, Callable] = {
    "inlist": _f_inlist,
    "inrange": _f_inrange,
    "cond": _f_cond,
    "missing": _f_missing,
    "mi": _f_missing,
    "strlen": _f_strlen,
    "length": _f_strlen,
    "ustrlen": _f_ustrlen,
    "string": lambda x, fmt=None: _f_string(x, fmt, name="string"),
    "strofreal": lambda x, fmt=None: _f_string(x, fmt, name="strofreal"),
    "substr": _substr(chars=False),
    "usubstr": _substr(chars=True),
    "strpos": _f_strpos,
    "ustrpos": _f_ustrpos,
    "lower": _ascii_case(_ASCII_LOWER, "lower"),
    "strlower": _ascii_case(_ASCII_LOWER, "lower"),
    "ustrlower": _unicode_case("lower"),
    "upper": _ascii_case(_ASCII_UPPER, "upper"),
    "strupper": _ascii_case(_ASCII_UPPER, "upper"),
    "ustrupper": _unicode_case("upper"),
    "trim": _str_map(lambda v: v.strip(" ")),
    "strtrim": _str_map(lambda v: v.strip(" ")),
    "ustrtrim": _str_map(lambda v: v.strip(_WHITE_SPACE)),
    "ltrim": _str_map(lambda v: v.lstrip(" ")),
    "strltrim": _str_map(lambda v: v.lstrip(" ")),
    "rtrim": _str_map(lambda v: v.rstrip(" ")),
    "strrtrim": _str_map(lambda v: v.rstrip(" ")),
    "itrim": _str_map(_f_itrim),
    "stritrim": _str_map(_f_itrim),
    "real": _f_real,
    "regexm": _regexm(chars=False),
    "ustrregexm": _regexm(chars=True),
    "subinstr": _subinstr(chars=False),
    "usubinstr": _subinstr(chars=True),
    "word": _f_word,
    "wordcount": _f_wordcount,
}

_FUNCS: Dict[str, Callable] = {
    "mod": _f_mod,
    "abs": np.abs,
    "int": np.trunc,
    "trunc": np.trunc,
    "floor": np.floor,
    "ceil": np.ceil,
    "round": _f_round,
    "min": _f_rowmin,
    "max": _f_rowmax,
    "ln": lambda a: np.where(a > 0, np.log(np.where(a > 0, a, 1.0)), np.nan),
    "log": lambda a: np.where(a > 0, np.log(np.where(a > 0, a, 1.0)), np.nan),
    "log10": _f_log10,
    "exp": _f_exp,
    "sqrt": lambda a: np.where(a >= 0, np.sqrt(np.where(a >= 0, a, 0.0)), np.nan),
    "sign": np.sign,
    "float": _f_float,
    "normal": _f_normal,
    "invnormal": _f_invnormal,
    "logit": _f_logit,
    "invlogit": _f_invlogit,
    "year": lambda e: _civil(e)[0],
    "yofd": lambda e: _civil(e)[0],
    "month": lambda e: _civil(e)[1],
    "day": lambda e: _civil(e)[2],
    "dow": _f_dow,
    "doy": _f_doy,
    "week": _f_week,
    "quarter": lambda e: np.floor((_civil(e)[1] - 1) / 3) + 1,
    "halfyear": lambda e: np.floor((_civil(e)[1] - 1) / 6) + 1,
    "mofd": _per_year(12),
    "qofd": _per_year(4),
    "hofd": _per_year(2),
    "wofd": _f_wofd,
    "dofm": _period_start(12, -22320, 96479, _first_of),
    "dofq": _period_start(4, -7440, 32159, lambda y, p, ok: _first_of(y, 3 * p - 2, ok)),
    "dofh": _period_start(2, -3720, 16079, lambda y, p, ok: _first_of(y, 6 * p - 5, ok)),
    "dofw": _period_start(52, -96720, 418079, lambda y, p, ok: _first_of(y, 1, ok) + 7 * (p - 1)),
    "dofy": _f_dofy,
    "mdy": _f_mdy,
    "ym": _year_period(12),
    "yq": _year_period(4),
    "yh": _year_period(2),
    "yw": _year_period(52),
}


# the number of arguments of the numeric functions, and the least for inlist() (least,
# most; None for no limit)
_ARITY: Dict[str, tuple] = {
    "mod": (2, 2), "round": (1, 2), "min": (1, None), "max": (1, None), "inlist": (2, None),
    "mdy": (3, 3), "ym": (2, 2), "yq": (2, 2), "yh": (2, 2), "yw": (2, 2),
}


def _call(name: str, args: list, arg_text: str = ""):
    """A function call with Stata's checks: a known name, the right number and types of
    arguments.  ``arg_text`` is the text between the parentheses, blanks removed: Stata
    names it when a function of one argument is given several."""
    func = _STRING_FUNCS.get(name)
    if func is None:
        func = _FUNCS.get(name)
        if func is None:
            raise WooldidError(f"unknown function {name}()", rc=133)
        least, most = _ARITY.get(name, (1, 1))
        if len(args) < least or (most is not None and len(args) > most):
            if most == 1 and len(args) > 1:
                raise WooldidError(f"{_shown(arg_text)} invalid name", rc=198)
            raise WooldidError("invalid syntax", rc=198)
        args = [_num(a) for a in args]
    elif len(args) < _ARITY.get(name, (0,))[0]:  # inlist() needs two arguments
        raise WooldidError("invalid syntax", rc=198)
    if name == "inlist" and len(args) > (10 if isinstance(args[0], _Str) else 250):
        # Stata's limit: 250 arguments for numbers, 10 for strings
        raise WooldidError("expression too long", rc=130)
    try:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            out = func(*args)
    except WooldidError as exc:
        if exc.rc == 109 and exc.message == "type mismatch" and _cats(*args):
            raise _mismatch(*args) from None
        raise
    except MemoryError:
        raise
    except Exception:  # a wrong number of arguments, an invalid regular expression
        raise WooldidError("invalid syntax", rc=198) from None
    if isinstance(out, _Str):
        # a string made from a text categorical carries its name, for the hint
        out.cats = out.cats or _cats(*args)
        if out.kind[1]:
            out.values, out._kind = _canon(out.values, True), None
        return out
    return np.asarray(out, dtype=np.float64)


class _Parser:
    def __init__(
        self, tokens: List[tuple], data: pd.DataFrame, n: int, text: str = "", refuse_infinite: bool = False
    ) -> None:
        self.toks = tokens
        self.pos = 0
        self.data = data
        self.n = n
        self.text = text  # the expression, for the messages that quote it
        self.refuse_infinite = refuse_infinite

    def peek(self) -> Optional[tuple]:
        return self.toks[self.pos] if self.pos < len(self.toks) else None

    def take(self) -> tuple:
        tok = self.toks[self.pos]
        self.pos += 1
        return tok

    def accept(self, *ops: str) -> Optional[str]:
        tok = self.peek()
        if tok is not None and tok[0] == "op" and tok[1] in ops:
            self.pos += 1
            return tok[1]
        return None

    # precedence, low to high: |  &  comparisons  + -  * /  ^  unary
    def parse_or(self):
        left = self.parse_and()
        while self.accept("|"):
            right = self.parse_and()
            left = (_truth(left) | _truth(right)).astype(np.float64)
        return left

    def parse_and(self):
        left = self.parse_cmp()
        while self.accept("&"):
            right = self.parse_cmp()
            left = (_truth(left) & _truth(right)).astype(np.float64)
        return left

    # Stata's order of evaluation ([U] 13.2.5): ! ^ - (negation) / * - (subtraction) + != > <
    # <= >= == & |.  Each of / * - + and each relational operator has a level of its own, so
    # a*b/c is a*(b/c), a+b-c is a+(b-c) and 0<2>1 is 0<(2>1)
    _CMP_LEVELS = (("==",), (">=",), ("<=",), ("<",), (">",), ("!=", "~="))  # loosest first

    def parse_cmp(self, level: int = 0):
        operand = (lambda: self.parse_cmp(level + 1)) if level + 1 < len(self._CMP_LEVELS) else self.parse_add
        left = operand()
        while True:
            op = self.accept(*self._CMP_LEVELS[level])
            if op is None:
                return left
            right = operand()
            if isinstance(left, _Str) or isinstance(right, _Str):
                left = _compare_strings(left, right, op)
                continue
            a, b = _big(left), _big(right)
            if op == "==":
                res = a == b
            elif op in ("!=", "~="):
                res = a != b
            elif op == ">=":
                res = a >= b
            elif op == "<=":
                res = a <= b
            elif op == ">":
                res = a > b
            else:
                res = a < b
            left = np.asarray(res, dtype=np.float64)

    def parse_add(self):
        left = self.parse_sub()
        while self.accept("+"):
            right = self.parse_sub()
            if isinstance(left, _Str) and isinstance(right, _Str):
                left = _join(left, right)
                continue
            left, right = _num(left), _num(right)
            with np.errstate(over="ignore", invalid="ignore"):
                left = _finite(left + right)
        return left

    def parse_sub(self):
        left = self.parse_mul()
        while self.accept("-"):
            right = self.parse_mul()
            left, right = _num(left), _num(right)
            with np.errstate(over="ignore", invalid="ignore"):
                left = _finite(left - right)
        return left

    def parse_mul(self):
        left = self.parse_div()
        while self.accept("*"):
            right = self.parse_div()
            left, right = _num(left), _num(right)
            with np.errstate(over="ignore", invalid="ignore"):
                left = _finite(left * right)
        return left

    def parse_div(self):
        left = self.parse_unary()
        while self.accept("/"):
            right = self.parse_unary()
            left, right = _num(left), _num(right)
            with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
                left = _finite(np.where(right == 0, np.nan, left / np.where(right == 0, 1.0, right)))
        return left

    def parse_unary(self):
        if self.accept("-"):
            return -_num(self.parse_unary())
        if self.accept("+"):
            return _num(self.parse_unary())
        if self.accept("!", "~"):
            val = self.parse_unary()
            return (np.asarray(_num(val), dtype=np.float64) == 0).astype(np.float64)
        return self.parse_pow()

    def parse_pow(self):
        # powers chain from the left (2^3^2 is 64), and a sign in the exponent
        # belongs to the exponent's own operand (2^-1^2 is 0.25)
        base = self.parse_atom()
        while self.accept("^"):
            expo = self.parse_exponent()
            with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
                base = np.power(_num(base), _num(expo))
            base = np.where(np.isfinite(base), base, np.nan)
        return base

    def parse_exponent(self):
        if self.accept("-"):
            return -_num(self.parse_exponent())
        if self.accept("+"):
            return _num(self.parse_exponent())
        if self.accept("!", "~"):
            val = self.parse_exponent()
            return (np.asarray(_num(val), dtype=np.float64) == 0).astype(np.float64)
        return self.parse_atom()

    def parse_atom(self):
        tok = self.peek()
        if tok is None:
            raise WooldidError("invalid expression: unexpected end", rc=198)
        kind, text = self.take()
        if kind == "num":
            return np.full(self.n, float(text))
        if kind == "miss":
            if text != ".":
                # Stata orders .a to .z above . ; a DataFrame holds a single missing value
                raise WooldidError(
                    f"{text} invalid; extended missing values (.a to .z) are not supported", rc=198)
            return np.full(self.n, np.nan)
        if kind == "dotfunc":
            # x.td(1): Stata reads the dotted name as a function's, which it does not know
            raise WooldidError(f"unknown function {text}()", rc=133)
        if kind == "str":
            inner = text[2:-2] if text.startswith("`") else text[1:-1]
            ascii = inner.isascii()
            return _Str(np.full(self.n, inner, dtype=object), kind=(ascii, not ascii and _LONE_BYTE.search(inner) is not None))
        if kind == "name":
            if self.accept("("):
                if text in ("td", "tm", "tq", "th", "tw", "tc", "tC"):
                    # Stata's date literals (td(1jan2000) ...) hold text that Stata reads
                    # in many spellings; they are not supported
                    raise WooldidError(f"unknown function {text}()", rc=133)
                if text not in _STRING_FUNCS and text not in _FUNCS:
                    # Stata names an unknown function before it reads the arguments
                    raise WooldidError(f"unknown function {text}()", rc=133)
                args = []
                start = self.pos
                if not self.accept(")"):
                    while True:
                        args.append(self.parse_or())
                        if self.accept(")"):
                            break
                        if not self.accept(","):
                            raise WooldidError("invalid expression: expected , or )", rc=198)
                if not args and text in ("missing", "mi"):
                    return np.zeros(self.n)  # missing() of nothing is false
                arg_text = "".join(t for _, t in self.toks[start : self.pos - 1])
                return _call(text, args, arg_text)
            return self.variable(text)
        if kind == "op" and text == "(":
            val = self.parse_or()
            if not self.accept(")"):
                raise WooldidError(f"invalid expression: {self.text!r}", rc=198)
            return val
        raise WooldidError(f"invalid expression near {text!r}", rc=198)

    def variable(self, text: str):
        # _n and _N are the row number and count, as in Stata, whatever the columns are
        if text == "_n":
            return np.arange(1, self.n + 1, dtype=np.float64)
        if text == "_N":
            return np.full(self.n, float(self.n))
        if text in self.data.columns:
            col = self.data[text]
            if is_numeric(col) or is_dates(col):
                values = numeric_column(self.data, text)
                if self.refuse_infinite and np.isinf(values).any():
                    raise infinite_error(text)
                return values
            # a missing string is the empty string; a text categorical is read as its
            # categories, each written as str() writes it
            cats = (text,) if is_text_categorical(col) else ()
            return _Str(col.astype(object).where(col.notna(), "").astype(str).to_numpy(dtype=object), cats)
        # only a column named as Stata names variables can be abbreviated
        cands = [c for c in self.data.columns if plain_name(c) and c.startswith(text)]
        if len(cands) > 1:
            raise WooldidError(f"{text} ambiguous abbreviation", rc=111)
        if len(cands) == 1:
            from ._syntax import _ALLOW_VARIABLE_ABBREVIATIONS

            if _ALLOW_VARIABLE_ABBREVIATIONS:
                return self.variable(cands[0])
            raise WooldidError(
                f"{text} not found; variable names cannot be abbreviated in this implementation "
                f"(write {cands[0]})",
                rc=111,
            )
        raise WooldidError(f"{text} not found", rc=111)


def _join(left: _Str, right: _Str) -> _Str:
    """Two strings joined (``+``).  Only where both sides hold lone bytes can the end of
    one and the start of the other make a character again (the two halves of a cut
    character), and only then is the result rejoined."""
    values = left.values + right.values
    (ascii_a, lone_a), (ascii_b, lone_b) = left.kind, right.kind
    if lone_a and lone_b:
        return _Str(_canon(values, True), _cats(left, right))
    return _Str(values, _cats(left, right), kind=(ascii_a and ascii_b, lone_a or lone_b))


def _compare_strings(left, right, op: str) -> np.ndarray:
    if not (isinstance(left, _Str) and isinstance(right, _Str)):
        raise _mismatch(left, right)
    a, b = _keys(left, right)
    table = {
        "==": a == b,
        "!=": a != b,
        "~=": a != b,
        ">": a > b,
        "<": a < b,
        ">=": a >= b,
        "<=": a <= b,
    }
    return np.asarray(table[op], dtype=np.float64)


def _check_parentheses(tokens: List[tuple]) -> None:
    """Stata's refusal of unbalanced parentheses, which comes before any other."""
    depth = 0
    for kind, text in tokens:
        if kind == "op" and text == "(":
            depth += 1
        elif kind == "op" and text == ")":
            depth -= 1
            if depth < 0:
                raise WooldidError("too many ')' or ']'", rc=132)
    if depth > 0:
        raise WooldidError("too few ')' or ']'", rc=132)


def _join_in_parentheses(tokens: List[tuple]) -> List[tuple]:
    """Inside parentheses, Stata reads a name followed by a name or a number with only
    blanks between as one name (``(t 2012)`` and ``inlist(t 2012)`` look for a variable
    ``t2012``); outside them the second word is refused (``invalid '2012'``)."""
    out: List[tuple] = []
    depth = 0
    for kind, text in tokens:
        if kind == "op" and text == "(":
            depth += 1
        elif kind == "op" and text == ")":
            depth -= 1
        elif depth > 0 and kind in ("name", "num") and out and out[-1][0] == "name":
            out[-1] = ("name", out[-1][1] + text)
            continue
        out.append((kind, text))
    return out


def evaluate(expression: str, data: pd.DataFrame, refuse_infinite: bool = False) -> np.ndarray:
    """Evaluate a Stata expression row by row; the result is float64 with ``nan``
    for missing.  With ``refuse_infinite`` (an ``if`` condition), a numeric column the
    expression names that holds an infinite value is refused, as Stata could not have
    stored it."""
    tokens = _tokenize(expression)
    _check_parentheses(tokens)
    tokens = _join_in_parentheses(tokens)
    parser = _Parser(tokens, data, len(data), expression, refuse_infinite)
    out = parser.parse_or()
    if parser.pos != len(tokens):
        kind, text = tokens[parser.pos]
        if kind in ("name", "num"):
            # a second word after a complete expression, which Stata's syntax names
            raise WooldidError(f"invalid '{text}'", rc=198)
        raise WooldidError(f"invalid expression: {expression!r}", rc=198)
    if isinstance(out, _Str):
        raise _mismatch(out)
    return np.asarray(out, dtype=np.float64)

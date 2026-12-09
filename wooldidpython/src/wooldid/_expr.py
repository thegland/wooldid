"""Evaluation of Stata-style expressions against a DataFrame.

Used for ``if`` conditions and weight expressions given in Stata syntax, so that
``"x > 0 & !missing(z)"`` selects the rows Stata would select.  The rules that
differ from Python are kept: a missing value compares as larger than every
number, ``&`` binds tighter than ``|`` and looser than the comparisons, and a
logical result is 0 or 1.

String variables and string literals take part as in Stata: they compare with
each other (``state == "CA"``), join with ``+``, pass through the string
functions listed in ``_FUNCS``, and an empty string is a missing one; mixing a
string with a number is a type mismatch (r(109)).  ``_n`` and ``_N`` are the row
number and the row count.  Unique variable-name prefixes are expanded as in
Stata, with an exact name taking priority and an ambiguous prefix refused.

A pandas categorical column is read as its category values when they are numbers,
and as a string variable when they are text (what ``pandas.read_stata`` gives for a
value-labelled variable); a refusal of such a column as a string ends with a line
that says how to read the stored values instead.  Dates and times are refused where
a number is needed.
"""

from __future__ import annotations

import re
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from ._errors import WooldidError

__all__ = [
    "evaluate",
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
      | (?P<name>[^\W\d]\w*)
      | (?P<op>==|!=|~=|>=|<=|[-+*/^()<>&|!~,])
    )""",
    re.VERBOSE,
)


# what an object column may hold and still be a numeric variable (numbers, booleans and
# missing values, as a column built from Python objects often is)
_NUMERIC_OBJECTS = ("integer", "floating", "mixed-integer-float", "decimal", "boolean", "empty")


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
        return pd.api.types.infer_dtype(col, skipna=True) in _NUMERIC_OBJECTS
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


def numeric_column(data: pd.DataFrame, name: str) -> np.ndarray:
    """A column as float64 with missing values as ``nan``; a categorical with numeric
    categories gives its category values."""
    if name not in data.columns:
        raise WooldidError(f"variable {name} not found", rc=111)
    col = data[name]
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
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if m is None or m.end() == pos:
            if text[pos:].lstrip().startswith(('"', '`"')):
                raise WooldidError("too few quotes", rc=132)
            raise WooldidError(f"invalid expression: {text!r}", rc=198)
        pos = m.end()
        kind = m.lastgroup
        tokens.append((kind, m.group(kind)))
    return tokens


class _Str:
    """A string-valued operand; ``cats`` names the pandas categoricals with text
    categories it was made from."""

    def __init__(self, values: np.ndarray, cats: Sequence[str] = ()) -> None:
        self.values = values
        self.cats = tuple(cats)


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
    """``fn`` applied to each distinct string once (a column holds few distinct values)."""
    if not len(values):
        return np.zeros(0, dtype=otype)
    uniq, inverse = np.unique(values.astype(str), return_inverse=True)
    return np.array([fn(v) for v in uniq], dtype=otype)[inverse]


def _strs(a) -> pd.Series:
    return pd.Series(_str(a), dtype=object)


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
        a, b, c = x.values, _str(lo), _str(hi)
        return np.array([(lv <= v <= hv) for v, lv, hv in zip(a, b, c)], dtype=np.float64)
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


def _f_strlen(s):
    return _strs(s).str.len().to_numpy(dtype=np.float64)


def _f_substr(s, n1, n2):
    """Stata's substr(): from position n1 (from the end when negative), n2 characters
    (to the end when missing)."""
    vals = _str(s)
    a1, a2 = _scalar(n1), _scalar(n2)
    if a1 is not None and a2 is not None and a1 > 0 and not np.isnan(a1) and (np.isnan(a2) or a2 > 0):
        start = int(a1) - 1
        stop = None if np.isnan(a2) else start + int(a2)
        return _Str(_strs(s).str.slice(start, stop).to_numpy(dtype=object))
    n1 = np.broadcast_to(np.asarray(_num(n1), dtype=np.float64), vals.shape)
    n2 = np.broadcast_to(np.asarray(_num(n2), dtype=np.float64), vals.shape)
    out = []
    for v, a, b in zip(vals, n1, n2):
        if np.isnan(a) or a == 0 or (not np.isnan(b) and b <= 0):
            out.append("")
            continue
        start = int(a) - 1 if a > 0 else len(v) + int(a)
        if start < 0 or start >= len(v):
            out.append("")
            continue
        out.append(v[start:] if np.isnan(b) else v[start : start + int(b)])
    return _Str(np.array(out, dtype=object))


def _f_strpos(s1, s2):
    needles = _str(s2)
    if len(needles) and np.all(needles == needles[0]):
        return _strs(s1).str.find(needles[0]).to_numpy(dtype=np.float64) + 1
    return np.array([a.find(b) + 1 for a, b in zip(_str(s1), needles)], dtype=np.float64)


def _str_map(fn: Callable[[str], str]):
    return lambda s: _Str(_vec(fn, _str(s)))


def _f_real(s):
    from ._options import stata_number

    def conv(v: str) -> float:
        x = stata_number(v)
        return np.nan if x is None else x

    return _vec(conv, _str(s), np.float64)


def _f_regexm(s, pattern):
    pats = _str(pattern)
    if len(pats) and np.all(pats == pats[0]):
        return _vec(lambda v: re.search(pats[0], v) is not None, _str(s), np.float64)
    return np.array([re.search(p, v) is not None for v, p in zip(_str(s), pats)], dtype=np.float64)


def _f_subinstr(s1, s2, s3, n):
    counts = np.broadcast_to(np.asarray(_num(n), dtype=np.float64), _str(s1).shape)
    out = []
    for a, b, c, k in zip(_str(s1), _str(s2), _str(s3), counts):
        out.append(a.replace(b, c) if np.isnan(k) else a.replace(b, c, int(k)))
    return _Str(np.array(out, dtype=object))


def _f_word(s, n):
    ks = np.broadcast_to(np.asarray(_num(n), dtype=np.float64), _str(s).shape)
    out = []
    for v, k in zip(_str(s), ks):
        words = v.split()
        if np.isnan(k) or k == 0:
            out.append("")
            continue
        idx = int(k) - 1 if k > 0 else len(words) + int(k)
        out.append(words[idx] if 0 <= idx < len(words) else "")
    return _Str(np.array(out, dtype=object))


def _f_wordcount(s):
    return _vec(lambda v: len(v.split()), _str(s), np.float64)


# functions whose arguments may be strings; the others take numbers only
_STRING_FUNCS: Dict[str, Callable] = {
    "inlist": _f_inlist,
    "inrange": _f_inrange,
    "cond": _f_cond,
    "missing": _f_missing,
    "mi": _f_missing,
    "strlen": _f_strlen,
    "ustrlen": _f_strlen,
    "substr": _f_substr,
    "usubstr": _f_substr,
    "strpos": _f_strpos,
    "ustrpos": _f_strpos,
    "lower": _str_map(str.lower),
    "strlower": _str_map(str.lower),
    "ustrlower": _str_map(str.lower),
    "upper": _str_map(str.upper),
    "strupper": _str_map(str.upper),
    "ustrupper": _str_map(str.upper),
    "trim": _str_map(lambda v: v.strip(" ")),
    "strtrim": _str_map(lambda v: v.strip(" ")),
    "ustrtrim": _str_map(str.strip),
    "ltrim": _str_map(lambda v: v.lstrip(" ")),
    "strltrim": _str_map(lambda v: v.lstrip(" ")),
    "rtrim": _str_map(lambda v: v.rstrip(" ")),
    "strrtrim": _str_map(lambda v: v.rstrip(" ")),
    "itrim": _str_map(lambda v: re.sub(" +", " ", v)),
    "stritrim": _str_map(lambda v: re.sub(" +", " ", v)),
    "real": _f_real,
    "regexm": _f_regexm,
    "ustrregexm": _f_regexm,
    "subinstr": _f_subinstr,
    "usubinstr": _f_subinstr,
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
}


# the number of arguments of the numeric functions (least, most; None for no limit)
_ARITY: Dict[str, tuple] = {"mod": (2, 2), "round": (1, 2), "min": (1, None), "max": (1, None)}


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
                raise WooldidError(f"{arg_text} invalid name", rc=198)
            raise WooldidError("invalid syntax", rc=198)
        args = [_num(a) for a in args]
    try:
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            out = func(*args)
    except WooldidError as exc:
        if exc.rc == 109 and exc.message == "type mismatch" and _cats(*args):
            raise _mismatch(*args) from None
        raise
    except Exception:  # a wrong number of arguments, an invalid regular expression
        raise WooldidError("invalid syntax", rc=198) from None
    if isinstance(out, _Str):
        # a string made from a text categorical carries its name, for the hint
        out.cats = out.cats or _cats(*args)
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

    def parse_cmp(self):
        left = self.parse_add()
        while True:
            op = self.accept("==", "!=", "~=", ">=", "<=", ">", "<")
            if op is None:
                return left
            right = self.parse_add()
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
        left = self.parse_mul()
        while True:
            op = self.accept("+", "-")
            if op is None:
                return left
            right = self.parse_mul()
            if op == "+" and isinstance(left, _Str) and isinstance(right, _Str):
                left = _Str(
                    np.array([a + b for a, b in zip(left.values, right.values)], dtype=object),
                    _cats(left, right),
                )
                continue
            left, right = _num(left), _num(right)
            with np.errstate(over="ignore", invalid="ignore"):
                left = _finite(left + right if op == "+" else left - right)

    def parse_mul(self):
        left = self.parse_unary()
        while True:
            op = self.accept("*", "/")
            if op is None:
                return left
            right = self.parse_unary()
            left, right = _num(left), _num(right)
            if op == "*":
                with np.errstate(over="ignore", invalid="ignore"):
                    left = _finite(left * right)
            else:
                with np.errstate(divide="ignore", invalid="ignore"):
                    left = np.where(right == 0, np.nan, left / np.where(right == 0, 1.0, right))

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
            return np.full(self.n, np.nan)
        if kind == "str":
            inner = text[2:-2] if text.startswith("`") else text[1:-1]
            return _Str(np.full(self.n, inner, dtype=object))
        if kind == "name":
            if self.accept("("):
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
        if text == "_n":
            return np.arange(1, self.n + 1, dtype=np.float64)
        if text == "_N":
            return np.full(self.n, float(self.n))
        cands = [str(c) for c in self.data.columns if str(c).startswith(text)]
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


def _compare_strings(left, right, op: str) -> np.ndarray:
    if not (isinstance(left, _Str) and isinstance(right, _Str)):
        raise _mismatch(left, right)
    a, b = left.values, right.values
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

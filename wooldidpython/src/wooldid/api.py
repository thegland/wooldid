"""The public entry point."""

from __future__ import annotations

import re
import warnings
from typing import Any, Dict, Optional, Sequence, Union

import numpy as np
import pandas as pd

from ._core import Run, _feature, run_estimation
from ._errors import MessageLog, WooldidError, WooldidNotImplementedError, WooldidWarning
from . import _options
from ._options import NOT_PORTED, ValidationData, finalize_options, markout_screen, variable_count_screen
from ._syntax import (
    CURRENT_SPECS,
    OPTION_SPECS,
    ParsedCommand,
    _is_flag_value,
    _odd_name,
    check_expression,
    check_whole_name,
    expand_varlist,
    normalize_options,
    parse_command,
)
from ._expr import UnusableColumn, complex_error, is_complex, wide_error, wide_integers
from ._fv import parse_terms
from ._screens import float_storage
from .results import WooldidResults
from ._current import finalize as finalize_current, message as current_message

__all__ = ["wooldid"]

# printed under verbose as the option checks begin
_PROCESSING = "Wooldid is processing input in preparation for regression estimation."

_WEIGHT_ALIASES = {
    "aw": "aweight",
    "aweight": "aweight",
    "aweights": "aweight",
    "pw": "pweight",
    "pweight": "pweight",
    "pweights": "pweight",
    "fw": "fweight",
    "fweight": "fweight",
}


def _format_value(name: str, value: Any) -> str:
    spec = OPTION_SPECS[name]
    if spec.kind == "flag":
        return name
    if spec.kind == "numlist":
        return f"{name}({' '.join(f'{v:g}' for v in value)})"
    if spec.kind == "real":
        return f"{name}({value:g})"
    return f"{name}({value})"


def _command_text(varlist: Sequence[str], if_exp, weight_type, weight_exp, given: Dict[str, Any]) -> str:
    """The equivalent Stata command line, stored as ``e(cmdline)``."""
    text = "wooldid " + " ".join(varlist)
    if weight_exp:
        short = {"aweight": "aw", "pweight": "pw", "fweight": "fw"}.get(weight_type, weight_type)
        text += f" [{short}={weight_exp}]"
    if if_exp:
        text += f" if {if_exp}"
    opts = [_format_value(k, v) for k, v in given.items()]
    if opts:
        text += ", " + " ".join(opts)
    return text


def _subset_values(subset: Any, data: pd.DataFrame) -> np.ndarray:
    """A condition given as values: one per row of ``data`` (a Series by its index, as
    pandas aligns a mask), 1 where the row is used; a missing value (``NaN``, ``pd.NA``)
    selects nothing, as a missing condition does in Stata."""
    if isinstance(subset, pd.Series) and not subset.index.equals(data.index):
        if not (subset.index.is_unique and data.index.is_unique and len(subset) == len(data)
                and subset.index.isin(data.index).all()):
            raise ValueError("subset: the index of the Series does not match the index of data")
        subset = subset.reindex(data.index)
    arr = subset.to_numpy() if isinstance(subset, (pd.Series, pd.Index)) else np.asarray(subset)
    if arr.ndim != 1 or arr.shape[0] != len(data):
        raise WooldidError("subset must have one entry per row of data", rc=198)
    try:
        return pd.to_numeric(pd.Series(arr, dtype=object if arr.dtype == object else None), errors="raise").to_numpy(
            dtype=np.float64, na_value=np.nan
        )
    except (TypeError, ValueError):
        raise TypeError("subset must be a condition (a string) or one number or boolean per row of data") from None


# the variable options whose variables only group the rows: their values are never shown,
# saved or used as numbers, so integers too wide for a double can stand as their ranks
_GROUPING = ("cluster", "ristrata", "permstrata", "ccc_absorb")
# the options under which the cluster variable's values are written to a file or matched
_CLUSTER_VALUES = ("riprobs", "permprobs", "risave", "permsave", "bootsave")


def _exact_codes(col: pd.Series) -> np.ndarray:
    """An integer column as float64 codes that keep its groups, their order and the sign
    of each value (negative values count up to -1, zero stays 0, positive values count
    from 1); missing stays ``nan``."""
    missing = col.isna().to_numpy(dtype=bool)
    # numpy, nullable and pyarrow integers (a sparse column has no numpy dtype of its own)
    dtype = col.dtype if isinstance(col.dtype, np.dtype) else getattr(col.dtype, "numpy_dtype", None)
    if dtype is not None and pd.api.types.is_integer_dtype(dtype):
        values = col.to_numpy(dtype=dtype, na_value=0)[~missing]
    else:
        values = col.astype(object).to_numpy()[~missing]
    levels, inverse = np.unique(values, return_inverse=True)
    rank = np.arange(levels.size)
    negative = int(np.sum(levels < 0))
    codes = (rank - negative).astype(np.float64)
    if not np.any(levels == 0):
        codes[rank >= negative] += 1
    out = np.full(len(col), np.nan)
    out[~missing] = codes[np.asarray(inverse).reshape(-1)]
    return out


# characters a file name cannot hold (on Windows, or anywhere for the path separators)
_UNSAFE_IN_FILE_NAME = re.compile(r'[/\\:*?"<>|\x00-\x1f]')


def _exact_columns(
    data: pd.DataFrame, varlist: Sequence[str], opts: Dict[str, Any], exprs: Sequence[Any] = ()
) -> pd.DataFrame:
    """The data, with the columns the command uses that only Python can supply checked.

    A column of complex numbers is refused.  A column of integers beyond 2^53 (which a
    double cannot tell apart) is refused where its values are used, and where the
    command only groups rows by it (cluster(), the categorical terms of fe(), the
    randomization strata) it is replaced by codes that keep its groups and their order,
    in a copy.  Data without such columns is returned as it is.
    """
    grouping: list = []
    values: list = list(varlist)
    shown = any(opts.get(k) for k in _CLUSTER_VALUES)
    for key, spec in OPTION_SPECS.items():
        text = opts.get(key)
        if not text or not isinstance(text, str):
            continue
        if spec.kind == "fvvarlist":
            try:
                terms = parse_terms(text, default_kind="i" if key == "fe" else "c", keep_omitted=True)
            except WooldidError:
                # a list the command refuses later, with its own message
                values.extend(re.findall(r"[^\W\d]\w*", text))
                continue
            for term in terms:
                for f in term.factors:
                    # a level written in the term (2.g, ib2.g) names a value of the variable
                    levels = f.only is not None or f.dropped is not None or f.base not in (None, "n")
                    (grouping if key == "fe" and f.kind != "c" and not levels else values).append(f.var)
        elif spec.kind in ("varname", "varlist"):
            group = key in _GROUPING and not (key == "cluster" and shown)
            (grouping if group else values).extend(text.split())
        elif key in ("woolcontrols", "lattice", "coarsecohortcontrols"):
            values.extend(re.findall(r"[^\W\d]\w*", text.partition(",")[0]))
    recode = []
    for name in dict.fromkeys(values + grouping):
        if name not in data.columns:
            continue
        col = data[name]
        if is_complex(col):
            raise complex_error(name)
        if wide_integers(col):
            if name in values:
                raise wide_error(name)
            recode.append(name)
    if not recode:
        return data
    # the if condition and the weight use the values of the columns they read: evaluated
    # here, before the codes replace them, a column too wide is refused (any other
    # refusal is left to its own place in the command)
    for k, text in enumerate(exprs):
        if isinstance(text, str):
            try:
                check_expression(text, data, condition=k == 0)
            except UnusableColumn:
                raise
            except (WooldidError, ValueError, TypeError, KeyError):
                pass
    data = data.copy()
    for name in recode:
        data[name] = _exact_codes(data[name])
    return data


def wooldid(
    command: Optional[str] = None,
    data: Optional[pd.DataFrame] = None,
    *,
    y: Optional[str] = None,
    i: Optional[str] = None,
    t: Optional[str] = None,
    ttre: Optional[str] = None,
    weights: Optional[str] = None,
    weight_type: str = "aweight",
    subset: Union[None, str, np.ndarray, pd.Series] = None,
    **options: Any,
) -> WooldidResults:
    """Difference-in-differences with staggered treatment onset.

    Estimates heterogeneity-robust two-way fixed effects treatment effects in the
    manner of Wooldridge (2025): a regression with one indicator per treated
    cohort-by-period cell, followed by averages of the cell effects.

    The call mirrors the Stata command ``wooldid y i t ttre [if] [weight], options``
    and can be written three ways::

        wooldid("y i t ttre [aw=w] if x > 0, att cluster(id) esprelength(2)", data=df)
        wooldid("y i t ttre", df, weights="w", subset="x > 0", att=True, cluster="id", esprelength=2)
        wooldid(data=df, y="y", i="i", t="t", ttre="ttre", att=True, cluster="id")

    Parameters
    ----------
    command : str, optional
        A Stata-style command: the four variables, optionally followed by
        ``if``, a weight in brackets and, after a comma, options.  Option names
        may be abbreviated as in Stata.  Variable lists take Stata's wildcards
        and ranges (``controls(x*)``, ``cluster(st-county)``), expanded in the
        order of the DataFrame's columns. Unambiguous variable-name abbreviations
        are expanded as in Stata.
    data : pandas.DataFrame
        The panel (or repeated cross-section), one row per observation.
    y, i, t, ttre : str
        Outcome, cohort identifier, time variable and treatment-onset variable
        (missing for never-treated cohorts), when not given in ``command``.
    weights : str, optional
        Name of the weight variable.
    weight_type : {"aweight", "pweight"}
        How the weights are treated; ``"aw"``/``"pw"`` are accepted.
    subset : str, array or Series, optional
        The ``if`` condition: a Stata expression, or one boolean (or number) per
        row, 1 or True where the row is used.  A Series is matched to the rows by
        its index; a missing value selects nothing.
    **options
        Any option of the Stata command under its full name: flags as booleans
        (``att=True``), integers and strings as values (``esprelength=2``,
        ``cluster="state"``), variable lists as a string or a list of names
        (with the same wildcards and ranges as in ``command``).

    Returns
    -------
    WooldidResults
        Stored results under the Stata ``e()`` names (``results.e``), with
        DataFrame views of the result tables.

    Raises
    ------
    WooldidError
        When the command is invalid or an estimability check fails; ``.rc`` is
        the Stata return code for the same condition.
    TypeError
        When a keyword's value is of a type that cannot stand for it (a flag
        that is not True or False, a variable name that is not a string).
    ValueError
        When ``data`` has two columns of the same name, or ``subset`` is a
        Series whose index does not match the index of ``data``.
    """
    if isinstance(command, pd.DataFrame) and data is None:
        command, data = None, command
    if data is None:
        raise WooldidError("data= is required", rc=198)
    if not isinstance(data, pd.DataFrame):
        raise TypeError("data must be a pandas DataFrame")
    if command is not None and not isinstance(command, str):
        raise TypeError("command must be a string")
    for key, value in (("y", y), ("i", i), ("t", t), ("ttre", ttre), ("weights", weights)):
        if value is not None and not isinstance(value, str):
            raise TypeError(f"{key} must be a variable name (a string)")
    if not isinstance(weight_type, str):
        raise TypeError("weight_type must be a string")
    dup = data.columns[data.columns.duplicated()]
    if len(dup):
        raise ValueError(f"data has more than one column named {dup[0]!r}")

    # the order of Stata's syntax command: the variables, the weight and the if
    # condition, then the options.  The command's options are those of the current
    # Stata command; the historical interface's tests also use the earlier names
    current = not _options.archived_interface()
    known = CURRENT_SPECS if current else OPTION_SPECS
    parsed = parse_command(command, data, current=current) if command else ParsedCommand(varlist=[])
    varlist = list(parsed.varlist)
    explicit = [y, i, t, ttre]
    if varlist and any(v is not None for v in explicit):
        raise WooldidError("give the variables either in the command string or as y=, i=, t=, ttre=", rc=198)
    if not varlist:
        # each keyword names one variable (a wildcard or range must expand to one); the
        # outcome and the onset may be a column whose name Stata could not hold
        for key, name in zip(("y", "i", "t", "ttre"), explicit):
            if name is None:
                continue
            check_whole_name(name, data, carry=key in ("y", "ttre"))
            names = expand_varlist([name], data, carry=(0,) if key in ("y", "ttre") else ())
            if len(names) > 1:
                variable_count_screen(5, current)
            varlist += names

    w_type, w_exp = parsed.weight_type, parsed.weight_exp
    if weights is not None:
        if w_exp is not None:
            raise WooldidError("weights given twice", rc=198)
        key = weight_type.lower()
        if key not in _WEIGHT_ALIASES:
            raise WooldidError(f"weight_type {weight_type!r} not allowed", rc=198)
        w_type, w_exp = _WEIGHT_ALIASES[key], str(weights)

    if_exp = parsed.if_exp
    if_values = parsed.if_values
    if subset is not None:
        if if_exp is not None:
            raise WooldidError("if condition given twice", rc=198)
        if isinstance(subset, str):
            if_exp = subset
        else:
            if_values = _subset_values(subset, data)

    # a weight or condition given as a keyword is checked as one in the command would be
    if weights is not None:
        check_expression(w_exp, data)
    if isinstance(subset, str):
        values = check_expression(if_exp, data, condition=True)
        if current:
            if_values = values
    if current and if_values is not None:
        # wooldid_ifsave holds the condition in Stata's default float storage.
        # Use the same values in the option checks, design, fit and refits.
        if_values = float_storage(if_values)
    # the command's options are converted and expanded already (parse_command); a
    # keyword option is read here, in the order of the option table
    given: Dict[str, Any] = dict(parsed.options)
    repeated = []
    for key, value in options.items():
        if key not in known:
            given[key] = value
            continue
        if value is None:
            continue
        if OPTION_SPECS[key].kind == "flag" and _is_flag_value(value) and not value:
            continue
        if key in parsed.options:
            repeated.append(key)  # given in the command and again as a keyword
            continue
        check_whole_name(value, data, option=key)
        given[key] = value
    opts = normalize_options(given, data=data, current=True if current else None)
    for key in repeated:
        # Stata refuses an option given twice, after it has read the others
        raise WooldidError(f"option {key}{'' if OPTION_SPECS[key].kind == 'flag' else '()'} not allowed", rc=198)
    if opts["update"]:
        # Stata runs update before it counts the variables; it has no counterpart here
        raise WooldidNotImplementedError(f"option update: {NOT_PORTED['update']}")
    # A saved condition was already checked on the original columns.
    data = _exact_columns(data, varlist, opts, (None if current else if_exp, w_exp))
    o = None
    try:
        if not current:
            variable_count_screen(len(varlist), False)
        # the current command counts the variables after reading its file options
        # (finalize_options, nvars); the data screens after that see all four
        y_, i_, t_, ttre_ = (list(varlist) + [""] * 4)[:4]
        screens = ValidationData(data, y_, ttre_, if_exp=if_exp, if_values=if_values, w_exp=w_exp, i=i_, t=t_)
        # fe() as typed, which its notation rule reads (the option's value is written out)
        fe_typed = parsed.fe_typed
        if not fe_typed and given.get("fe") is not None and "fe" not in parsed.options:
            fe_typed = normalize_options({"fe": given["fe"]})["fe"]
        o = finalize_options(
            opts, w_type, data=screens, nvars=len(varlist) if current else None, fe_typed=fe_typed
        )
        # the command's own parser notes (such as the assumed weight type) print first
        o.syntax_notes = list(parsed.notes)
        # coarsecohortcontrols() as typed, whose words (a range a-b among them) are
        # what the Stata command marks out on
        if "coarsecohortcontrols" in given and given["coarsecohortcontrols"] is not None:
            typed = parsed.ccc_typed if "coarsecohortcontrols" in parsed.options else normalize_options(
                {"coarsecohortcontrols": given["coarsecohortcontrols"]}
            )["coarsecohortcontrols"]
            if typed:
                o.coarsecohortcontrols_typed = typed
        markout_screen(o, screens)
        # saveplots() names a file after the subgroups() variable (<stem>_ES_<name>_<level>.dta);
        # a name that cannot be part of a file name is refused before anything is written
        if o.subgroups and o.saveplots and o.makeplots and _UNSAFE_IN_FILE_NAME.search(o.subgroups):
            raise _odd_name(o.subgroups, "\n(error in option subgroups())")
    except WooldidError as err:
        # what the Stata command prints before it stops: the parser's notes, the line
        # verbose prints as the checks begin, and the cautions of the checks
        warned = list(parsed.notes) + (list(o.parse_messages) if o is not None else []) + list(err.messages)
        # verbose's line comes after the file options are read (wooldid_fnopt)
        processing = opts["verbose"] and not getattr(err, "before_checks", False)
        err.messages = list(parsed.notes) + ([_PROCESSING] if processing else []) + warned[len(parsed.notes):]
        if opts.get("current_syntax", False):
            err.message = current_message(err.message)
            err.messages = [current_message(text) for text in err.messages]
            warned = [current_message(text) for text in warned]
        for text in warned:
            warnings.warn(text, WooldidWarning, stacklevel=2)
        raise
    cmdline = _command_text(varlist, if_exp, w_type, w_exp, normalize_given(given))
    if command and not options and weights is None and subset is None:
        # as Stata stores a command typed in a do-file: the command word and the text after
        # it, blanks kept; a line break reads as a blank and a tab as the blanks up to the
        # next tab stop of eight
        text = command.replace("\r\n", " ").replace("\r", " ").replace("\n", " ").strip()
        if text.split(None, 1)[:1] != ["wooldid"]:
            text = "wooldid " + text
        rest = text.expandtabs(8).split(None, 1)
        cmdline = "wooldid " + (rest[1].strip() if len(rest) > 1 else "")

    names = dict(zip(("y", "i", "t", "ttre"), varlist))
    run = Run(
        data.reset_index(drop=True),
        names,
        o,
        weight_type=w_type,
        weight_exp=w_exp,
        if_exp=if_exp,
        if_values=if_values,
        cmdline=cmdline,
        log=MessageLog(transform=current_message if getattr(o, "current_syntax", False) else None),
    )
    try:
        # the replication engines check their own options before anything is estimated,
        # and take over after the observed fit
        if o.permute:
            _feature("_permute", "control", "permute()")(run)
        if o.bootstrap:
            _feature("_bootstrap", "control", "bootstrap()")(run)
        res = run_estimation(run)
        if o.permute:
            _feature("_permute", "execute", "permute()")(run)
        if o.bootstrap:
            _feature("_bootstrap", "execute", "bootstrap()")(run)
    except WooldidError as err:
        # the run's cautions and notes so far (already issued as warnings) come before the error
        err.messages = list(run.log.messages) + list(err.messages)
        if getattr(o, "current_syntax", False):
            err.message = current_message(err.message)
            err.messages = [current_message(text) for text in err.messages]
        raise
    finalize_current(run)
    res.messages = list(run.log.messages)
    return res


def normalize_given(given: Dict[str, Any]) -> Dict[str, Any]:
    """The user's own options in normalised form (for the stored command line)."""
    full = normalize_options(given)
    return {k: full[k] for k in given}

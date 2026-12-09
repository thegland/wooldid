"""The public entry point."""

from __future__ import annotations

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
    check_expression,
    expand_varlist,
    normalize_options,
    parse_command,
)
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
        # each keyword names one variable (a wildcard or range must expand to one)
        for name in explicit:
            if name is None:
                continue
            names = expand_varlist([name], data)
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
    if_values = None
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
        check_expression(if_exp, data, condition=True)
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
        given[key] = value
    opts = normalize_options(given, data=data, current=True if current else None)
    for key in repeated:
        # Stata refuses an option given twice, after it has read the others
        raise WooldidError(f"option {key}{'' if OPTION_SPECS[key].kind == 'flag' else '()'} not allowed", rc=198)
    if opts["update"]:
        # Stata runs update before it counts the variables; it has no counterpart here
        raise WooldidNotImplementedError(f"option update: {NOT_PORTED['update']}")
    o = None
    try:
        if not current:
            variable_count_screen(len(varlist), False)
        # the current command counts the variables after reading its file options
        # (finalize_options, nvars); the data screens after that see all four
        y_, i_, t_, ttre_ = (list(varlist) + [""] * 4)[:4]
        screens = ValidationData(data, y_, ttre_, if_exp=if_exp, if_values=if_values, w_exp=w_exp, i=i_, t=t_)
        o = finalize_options(opts, w_type, data=screens, nvars=len(varlist) if current else None)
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
        text = " ".join(command.split())
        cmdline = text if text.startswith("wooldid ") else "wooldid " + text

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

"""Data-dependent screens of the estimation: refusals and cautions that need the data.

Each function here is called at the point where the Stata command runs the
corresponding check, and reproduces its condition, its message and its
return code.  The screens that belong to one optional feature live in that
feature's module; the parse-time option checks live in ``_options``.
"""

from __future__ import annotations

import numpy as np

from ._errors import WooldidError

__all__ = [
    "float_storage",
    "if_rule",
    "identifier_gate",
    "unresolved_window",
    "require_subpop",
]

# the largest magnitude a Stata float holds; larger values (and the values that
# round up to them) are missing codes
_FLOAT_MAX = 1.7014117331926443e38


def float_storage(values: np.ndarray) -> np.ndarray:
    """Values as Stata stores them in a float variable: rounded to single precision,
    with anything beyond the float range stored as missing."""
    values = np.asarray(values, dtype=np.float64)
    with np.errstate(over="ignore", invalid="ignore"):
        held = values.astype(np.float32).astype(np.float64)
        return np.where(np.abs(held) > _FLOAT_MAX, np.nan, held)


def if_rule(run) -> np.ndarray:
    """The rows the if() condition keeps: those where it equals exactly 1.

    The condition is held in a float variable, as the Stata command holds it, so a
    value within single-precision rounding of 1 counts as 1 and a value beyond the
    float range is missing.  The rows the rule alone removes (nonzero, not missing,
    not 1) are counted into ``run.ifexcl`` and named in a caution.  Also sets
    ``run.dropcount``, the rows the dropped-observation count starts from. The
    historical interface used the unrounded condition for that count.
    """
    n = run.n
    if run.if_values is None:
        run.ifexcl = 0
        run.dropcount = np.ones(n, dtype=bool)
        return np.ones(n, dtype=bool)
    ifval = np.asarray(run.if_values, dtype=np.float64)
    held = ifval if run.o.current_syntax else float_storage(ifval)
    run.ifexcl = int(np.sum(~np.isnan(held) & (held != 0) & (held != 1)))
    if run.ifexcl > 0:
        run.log.caution(
            f"Caution: the if() expression is nonzero but not exactly 1 on {run.ifexcl} observation(s). "
            "wooldid keeps only the rows where it equals exactly 1."
        )
    run.dropcount = ifval == 1
    return held == 1


def identifier_gate(run) -> None:
    """Refuse non-integer values of i, t or the onset, and (unless ``safety(off)``)
    values of i that are not positive.

    Read on the rows estimation can use (after the markout).  Under ``permute()``
    the onset is also read on the permutation design rows (the rows where the
    condition equals 1 and the cluster variable is not missing), from which the
    replications draw the onsets they reassign.  Not run in a replication.
    """
    o = run.o
    m = run.ifvar

    def non_integer(values: np.ndarray) -> bool:
        v = values[~np.isnan(values)]
        return bool(np.any(np.trunc(v) != v))

    bad = any(non_integer(values[m]) for values in (run.i, run.t, run.ttre_given))
    if not bad and o.permute and o.cluster:
        design = np.ones(run.n, dtype=bool)
        for name in o.cluster.split():
            design &= ~np.isnan(run.var(name))
        if run.if_values is not None:
            design &= np.asarray(run.if_values, dtype=np.float64) == 1
        bad = non_integer(run.ttre_given[design])
    if bad:
        raise WooldidError("Error: one or more of your i, t and ttre variables take on non-integer values.", rc=411)
    if run.safetyinput != "off" and np.any(~(run.i[m] > 0)):
        raise WooldidError(f"Error: {run.names['i']} must consist of positive, non-zero integers, but does not.", rc=411)


def unresolved_window(run) -> None:
    """Stop where the Stata command's event-study window has no starting point.

    Under a fixed reference period with ``safety(off)``, a sample in which no treated
    unit keeps its reference period leaves the realized relative-period range
    undefined.  The command then reaches its event-study loop with a missing bound
    and stops with Stata's generic syntax error; with no event-study window
    requested it carries on to the effects, which find no treated observation.
    """
    start = getattr(run, "horizonstarter", 0)
    if run.espre + run.espl > 0 and (start is None or np.isnan(start)):
        raise WooldidError("invalid syntax", rc=198)


def require_subpop(run, mask: np.ndarray) -> None:
    """Refuse an effect averaged over no observation of the estimation sample, as
    Stata's margins does for an empty subpopulation."""
    if not np.any(np.asarray(mask, dtype=bool) & run.esamp):
        raise WooldidError(
            "no observations in subpop() subpopulation\n"
            "subpop() = 1 indicates observation in subpopulation\n"
            "subpop() = 0 indicates observation not in subpopulation",
            rc=461,
        )

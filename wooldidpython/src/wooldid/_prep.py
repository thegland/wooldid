"""Construction of the estimation sample and of the relative-time cells.

This is the stage that decides which rows enter the regression, which
cohort-by-period cells get their own treatment-effect coefficient, and which
rows form the reference period.  Two regimes exist: the pooled reference period
(the default) and a fixed reference period (``esfixedbaseperiod``).
"""

from __future__ import annotations

from typing import List, Optional, Sequence

import numpy as np

from ._errors import WooldidError
from ._fv import term_variables

__all__ = [
    "by_min", "by_max", "by_sum", "group_codes", "tag_first", "n_groups", "first_pass_rows",
    "build_sample", "build_reltime",
]


# ----------------------------------------------------------------------------
# group helpers (the counterparts of gegen ... , by())
# ----------------------------------------------------------------------------
def group_codes(keys: Sequence[np.ndarray], mask: np.ndarray) -> tuple[np.ndarray, int]:
    """Integer codes of the groups formed by ``keys`` on the rows in ``mask``.

    Rows outside the mask get code -1.  Missing key values form their own group,
    as they do under ``by()``.
    """
    mask = np.asarray(mask, dtype=bool)
    out = np.full(mask.shape[0], -1, dtype=np.int64)
    if not mask.any():
        return out, 0
    # one key at a time: the rank of each key's value, combined into a single integer
    # whose order is the lexicographic order of the keys
    inv = None
    for key in keys:
        col = np.asarray(key, dtype=np.float64)[mask]
        levels, rank = np.unique(np.where(np.isnan(col), np.inf, col), return_inverse=True)
        rank = np.asarray(rank, dtype=np.int64).reshape(-1)
        if inv is None:
            inv = rank
        else:
            _, inv = np.unique(inv * np.int64(levels.size) + rank, return_inverse=True)
            inv = np.asarray(inv, dtype=np.int64).reshape(-1)
    out[mask] = inv
    return out, int(inv.max()) + 1


def _by_reduce(values: np.ndarray, keys: Sequence[np.ndarray], mask: np.ndarray, how: str) -> np.ndarray:
    values = np.asarray(values, dtype=np.float64)
    codes, ng = group_codes(keys, mask)
    out = np.full(values.shape[0], np.nan)
    if ng == 0:
        return out
    m = codes >= 0
    v = values[m]
    c = codes[m]
    ok = ~np.isnan(v)
    if how == "sum":
        acc = np.bincount(c[ok], weights=v[ok], minlength=ng)
    else:
        init = np.inf if how == "min" else -np.inf
        acc = np.full(ng, init)
        if how == "min":
            np.minimum.at(acc, c[ok], v[ok])
        else:
            np.maximum.at(acc, c[ok], v[ok])
        acc[~np.isfinite(acc)] = np.nan
    out[m] = acc[c]
    return out


def by_min(values, keys, mask):
    """Group minimum over the rows in ``mask`` (missing ignored); nan outside."""
    return _by_reduce(values, keys, mask, "min")


def by_max(values, keys, mask):
    """Group maximum over the rows in ``mask`` (missing ignored); nan outside."""
    return _by_reduce(values, keys, mask, "max")


def by_sum(values, keys, mask):
    """Group total over the rows in ``mask`` (missing ignored); nan outside."""
    return _by_reduce(values, keys, mask, "sum")


def tag_first(keys: Sequence[np.ndarray], mask: np.ndarray) -> np.ndarray:
    """True on one row per group among the rows in ``mask``."""
    codes, ng = group_codes(keys, mask)
    out = np.zeros(codes.shape[0], dtype=bool)
    if ng == 0:
        return out
    idx = np.nonzero(codes >= 0)[0]
    _, first = np.unique(codes[idx], return_index=True)
    out[idx[first]] = True
    return out


def n_groups(keys: Sequence[np.ndarray], mask: np.ndarray) -> int:
    """Number of distinct groups among the rows in ``mask``."""
    return group_codes(keys, mask)[1]


def first_pass_rows(terms, outcome: Optional[np.ndarray] = None, fweights: Optional[np.ndarray] = None) -> np.ndarray:
    """Rows that survive the regression command's own first pass over the absorbed terms.

    The linear command removes singleton groups (a group whose rows, or whose
    frequency weights, number one), repeating until none is left.  The poisson
    command, given the ``outcome``, also removes every group whose outcome is zero
    in all its rows, and counts rows there whatever the weights.  Both commands
    expand the factor variables of the model on the rows that remain, so a cell
    that only these rows realized gets no coefficient at all.
    """
    if not terms:
        return np.ones(0 if outcome is None else outcome.shape[0], dtype=bool)
    if outcome is None:
        from ._hdfe import singleton_mask

        return np.asarray(singleton_mask(terms, fweights), dtype=bool)
    n = outcome.shape[0]
    keep = np.ones(n, dtype=bool)
    alive = np.ones(n)
    total = np.array(outcome, dtype=np.float64)
    pending = len(terms)
    k = 0
    while pending:
        term = terms[k % len(terms)]
        k += 1
        count = np.bincount(term.codes, weights=alive, minlength=term.n_levels)
        ysum = np.bincount(term.codes, weights=total, minlength=term.n_levels)
        bad = (count == 1) | ((ysum == 0) & (count > 0))
        drop = bad[term.codes] & keep
        if drop.any():
            keep[drop] = False
            alive[drop] = 0.0
            total[drop] = 0.0
            pending = len(terms) - 1
        else:
            pending -= 1
    return keep


# ----------------------------------------------------------------------------
# the estimation sample
# ----------------------------------------------------------------------------
def _strip_fv(varlist: str) -> List[str]:
    """The variable names inside a factor varlist."""
    if not varlist:
        return []
    return term_variables(varlist)


def _ccc_missing(run, text: str) -> np.ndarray:
    """The rows the ``coarsecohortcontrols()`` text, as the user typed it, marks out.

    The option is a string, so the Stata command marks out on its words read as
    expressions: ``#``, ``i.`` and ``c.`` become blanks, a word with another
    factor-variable operator (``ib2.g``) stands for its variable, and any other word is
    evaluated, so a range ``z3-z2`` is the difference of its two end variables and a row
    where only a variable inside the range is missing stays in.
    """
    out = np.zeros(run.n, dtype=bool)
    words = text.replace("#", " ").replace("i.", " ").replace("c.", " ").split()
    for word in words:
        if "." in word:
            name = word.rsplit(".", 1)[-1].strip("()")
            out |= np.isnan(run.var(name))
        else:
            out |= np.isnan(run.expr(word))
    return out


def _le(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """``a <= b`` with Stata's ordering of missing values (missing is larger than
    every number and equal to itself)."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    with np.errstate(invalid="ignore"):
        return np.where(np.isnan(b), True, np.where(np.isnan(a), False, a <= b))


def build_sample(run) -> None:
    """Mark the usable rows and construct the effective onset variable.

    Sets on ``run``: ``ifvar``, ``dropcount``, ``ifexcl``, ``ttre``,
    ``minyear``, ``maxyear``.
    """
    from . import _screens

    o = run.o
    # a row is kept where the condition equals exactly 1 (not merely where it is nonzero)
    ifvar = _screens.if_rule(run)

    w = run.w
    ifvar = ifvar & ~(np.isnan(run.i) | np.isnan(run.t) | np.isnan(run.y) | np.isnan(w) | (w <= 0))

    must: List[str] = []
    if o.cluster and o.cluster != run.names["i"]:
        must += o.cluster.split()
    for key in ("fe", "controls"):
        must += _strip_fv(getattr(o, key))
    typed_ccc = getattr(o, "coarsecohortcontrols_typed", None)
    if typed_ccc:
        ifvar = ifvar & ~_ccc_missing(run, typed_ccc)
    else:
        must += _strip_fv(o.coarsecohortcontrols)
    must += o.ccc_absorb.split()
    if o.customweightmultiplier:
        must.append(o.customweightmultiplier)
    if o.contreat:
        must.append(o.contreat)
    if o.lattice and len(o.lattice.split()) == 1:
        must.append(o.lattice)
    must += o.interactivecontrols.split()
    must += getattr(o, "woolcontrols", "").split()
    # coarsecohortcontrols() is read as text, so its names are first looked up here, in an
    # expression, where an unknown name is reported without the word "variable"
    for name in _strip_fv(o.coarsecohortcontrols):
        if name not in run.data.columns:
            raise WooldidError(f"{name} not found", rc=111)
    for name in must:
        ifvar &= ~np.isnan(run.var(name))
    run.ifvar = ifvar

    if not run.repmode:
        _screens.identifier_gate(run)
    if o.customweightmultiplier and run.safetyinput != "off" and not run.repmode:
        if np.any(run.var(o.customweightmultiplier)[ifvar] < 0):
            raise WooldidError(
                "Error: the customweightmultiplier() variable contains negative values. "
                "To ignore this error, specify safety(off).",
                rc=411,
            )

    # an empty sample is not refused here: the relative-time stage finds no treated
    # period and says so; the earlier command's summary of the time variable over the
    # sample printed the line below first (the current command's summary is quiet)
    if not ifvar.any() and not getattr(o, "current_syntax", False):
        run.log.note("(no observations)")
    run.maxyear = float(np.max(run.t[ifvar])) if ifvar.any() else np.nan
    run.minyear = float(np.min(run.t[ifvar])) if ifvar.any() else np.nan

    shifted = run.ttre_given - (o.anticipation if o.anticipation > 0 else 0)
    keep = ifvar & (shifted <= run.maxyear + o.oostreatedcontrols)
    run.ttre = np.where(keep, shifted, np.nan)

    if run.safetyinput != "off" and not run.repmode:
        folded = np.where(np.isnan(run.ttre), -8.9884656743115785e307, run.ttre)
        lo = by_min(folded, [run.i], ifvar)
        hi = by_max(folded, [run.i], ifvar)
        bad = ifvar & (lo != hi)
        if bad.any():
            first = np.min(run.i[bad])
            raise WooldidError(
                f"Error: the treatment onset variable {run.names['ttre']} is not constant within "
                f"{run.names['i']} (e.g., see {run.names['i']} level: {first:.18g}). "
                "To ignore this error, specify safety(off).",
                rc=459,
            )


# ----------------------------------------------------------------------------
# relative time
# ----------------------------------------------------------------------------
def _null_out(run) -> None:
    run._t = np.where(run.ifvar, run._t, np.nan)
    run.ttre = np.where(run.ifvar, run.ttre, np.nan)


_FORCED_REFERENCE = (
    "Caution: reference period for some units forced (for want of panel length) to include time "
    "period for which treatment effects were requested.\n"
    "This does not break estimation, but event study estimates can carry counterintuitive meanings "
    "and reflect effect levels by cohort.\n"
    "Recommendation: use option esfixedbaseperiod to change estimation approach to using a specific "
    "time period relative to treatment as your reference period."
)

_NO_CONTROL_PERIODS = (
    "Caution: estimability checks found time periods exist in sample without a control unit, "
    "causing them to be dropped."
)


def _drop_unsupported_periods(run, control_row: np.ndarray, within_hint: str) -> None:
    """Drop calendar periods in which no control row is observed."""
    o = run.o
    if o.contreatwithin:
        return
    has_control = by_max(control_row.astype(float), [run.t], run.ifvar)
    unsupported = run.ifvar & (has_control == 0)
    run.ifvar = run.ifvar & ~unsupported
    _null_out(run)
    if run.safety != "off" and unsupported.any():
        text = _NO_CONTROL_PERIODS
        if o.contreat:
            text += "\n" + within_hint
        run.log.caution(text)


def _pooled(run) -> None:
    o = run.o
    i, t = run.i, run.t
    tt = bool(o.timetrends)

    def first_periods():
        mint = by_min(t, [i], run.ifvar)
        mintp1 = None
        if tt:
            later = np.where(t != mint, t, np.nan)
            mintp1 = by_min(later, [i], run.ifvar)
        return mint, mintp1

    mint, mintp1 = first_periods()
    edge = mintp1 if tt else mint
    if o.anticipation > 0:
        hit = run.ifvar & (run.ttre <= edge) & (run.ttre_given > edge) & ~np.isnan(run.ttre_given)
        if hit.any():
            nunits = int(tag_first([i], hit).sum())
            run.log.caution(
                f"Caution: anticipation({o.anticipation}) places the effective onset of {nunits} unit(s) at "
                f"or before their first usable pre-period; those unit(s) and their {int(hit.sum())} "
                "observations are dropped from the sample."
            )
    # under timetrends a unit observed in a single period has no second period, and the
    # comparison against that missing value holds for every onset, missing included: the
    # unit is dropped whether or not it is ever treated
    nopre = by_max(_le(run.ttre, edge).astype(float), [i], run.ifvar)
    run.ifvar = run.ifvar & ~(nopre == 1)
    run.ttre = np.where(run.ifvar, run.ttre, np.nan)
    mint, mintp1 = first_periods()

    _t = np.where(run.ifvar, t - run.ttre, np.nan)
    edge_rows = _le(t, mintp1) if tt else (t == mint)
    with np.errstate(invalid="ignore"):
        too_early = _t < -o.esprelength
    if run.safety == "off" or o.esprelength == 0:
        _t = np.where(too_early | edge_rows, np.nan, _t)
    else:
        _t = np.where(too_early, np.nan, _t)
        if np.any(run.ifvar & edge_rows & ~np.isnan(_t)):
            _t = np.where(edge_rows, np.nan, _t)
            run.log.caution(_FORCED_REFERENCE)
    run._t = _t
    _null_out(run)

    _drop_unsupported_periods(
        run,
        np.isnan(run._t) & run.ifvar,
        "If intending to only use within treated-cohorts variation in your continuous treatment variable, "
        "specify option contreatwithin to prevent these time periods from being dropped.",
    )

    vals = run._t[run.ifvar]
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        raise WooldidError(
            "Error: cannot find at least one of a treated time period for any treated units or "
            "sufficient untreated periods for treated units.",
            rc=459,
        )
    run.min_t = int(max(0, -vals.min()))
    run.max_t = int(vals.max() + 1)
    _t = run._t + run.min_t + 1
    _t = np.where(np.isnan(_t) & run.ifvar, 0.0, _t)
    run._t = _t
    if not run.max_t > 0:
        raise WooldidError(
            "Error: cannot find at least one of a treated time period for any treated units or "
            "sufficient untreated periods for treated units.",
            rc=459,
        )
    run.espl = min(run.max_t, o.espostlength)
    run.espre = run.min_t
    run.horizonstarter = 1


def _fixed(run) -> None:
    o = run.o
    i, t = run.i, run.t
    tt = bool(o.timetrends)
    esrel = o.esrelativeto
    espre_req = run.esprelength
    if esrel < -1 and 0 < espre_req < abs(esrel):
        espre_req = abs(esrel) - 1
    if espre_req >= abs(esrel) and tt:
        espre_req += 1
    run.esprelength = espre_req

    refperiod = esrel
    run._t = np.where(run.ifvar, t - run.ttre, np.nan)

    _drop_unsupported_periods(
        run,
        np.isnan(run.ttre) & run.ifvar,
        "If intending to only use within treated-cohorts variation in your continuous treatment variable, "
        "specify option contreatwithin to avoid these checks.",
    )

    def require_period(period: float) -> np.ndarray:
        treated = run.ifvar & ~np.isnan(run.ttre)
        seen = by_max((run._t == period).astype(float), [i], treated)
        drop = treated & (seen == 0)
        run.ifvar = run.ifvar & ~drop
        return drop

    dropped_ref = require_period(refperiod)
    if o.anticipation > 0:
        _anticipation_reference_note(run, dropped_ref)
    _null_out(run)
    if tt:
        require_period(refperiod - 1)
    _null_out(run)

    vals = run._t[run.ifvar]
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        if run.safety != "off":
            raise WooldidError(
                "Error: cannot find sufficient pre- and post-treatment periods for the treated units.",
                rc=459,
            )
        if not run.ifvar.any():
            # with the screen switched off the regression is reached with no usable row
            raise WooldidError("insufficient observations", rc=2001)
        # no treated unit kept its reference period: the realized range is missing, the
        # window lengths stay as requested (Stata's min() passes over a missing value),
        # every row is a reference row, and the window has no starting point
        # (``_screens.unresolved_window``)
        run.min_t = run.max_t = run.refperiod = run.horizonstarter = np.nan
        run._t = np.where(run.ifvar, 0.0, np.nan)
        run.espre = run.esprelength
        run.espl = o.espostlength
        return
    run.min_t = int(abs(vals.min()))
    run.max_t = int(vals.max() + 1)
    run._t = run._t + run.min_t + 1
    refperiod = esrel + run.min_t + 1
    run.refperiod = refperiod

    if run.safety != "off":
        treated = run.ifvar & ~np.isnan(run.ttre)
        tv = run._t[treated]
        tv = tv[~np.isnan(tv)]
        if tv.size == 0 or not (tv.min() <= refperiod) or not (tv.max() > refperiod):
            raise WooldidError(
                "Error: cannot find sufficient pre- and post-treatment periods for the treated units.",
                rc=459,
            )
    _t = run._t
    _t = np.where((np.isnan(_t) | (_t == refperiod)) & run.ifvar, 0.0, _t)
    if tt:
        _t = np.where((_t == refperiod - 1) & run.ifvar, 0.0, _t)
    run._t = _t
    run.espre = min(run.min_t, run.esprelength)
    run.espl = min(run.max_t, o.espostlength)
    run.horizonstarter = 1 + run.min_t - run.espre


def _anticipation_reference_note(run, dropped: np.ndarray) -> None:
    """Say when units lost their reference period to the anticipation shift alone:
    their reference period under the recorded onset is observed, among the rows in
    the sample before the reference screen ran."""
    o = run.o
    if not dropped.any():
        return
    domain = run.ifvar | dropped
    with np.errstate(invalid="ignore"):
        raw_ref = (run.t == run.ttre_given + o.esrelativeto).astype(float)
    seen_raw = by_max(raw_ref, [run.i], domain)
    only_shift = dropped & (seen_raw == 1)
    if only_shift.any():
        nunits = int(tag_first([run.i], only_shift).sum())
        run.log.caution(
            f"Caution: anticipation({o.anticipation}) shifts the reference period for {nunits} unit(s) to an "
            "unusable period (not observed, or dropped for lack of a comparison unit). Those unit(s) and their "
            f"{int(only_shift.sum())} observations have been dropped."
        )


def _anticipation_grid_note(run) -> None:
    """Warn when a shifted onset falls on a period that is not observed in the sample."""
    onsets = np.unique(run.ttre[run.ifvar & ~np.isnan(run.ttre)])
    seen = np.unique(run.t[run.ifvar])
    off = [v for v in onsets if v not in seen]
    if off:
        listed = " ".join(str(int(v)) if float(v) == int(v) else repr(float(v)) for v in off)
        run.log.caution(
            f"Caution: anticipation() is expressed in the units of {run.names['t']}, and the shifted onset "
            f"period(s) {listed} are not observed in the data."
        )


def build_reltime(run) -> None:
    """Construct ``_t`` (relative-period cell index, 0 on reference rows), ``_i``
    (cohort on treated-cell rows, 0 elsewhere) and ``targetflag``.

    Sets on ``run``: ``_t``, ``_i``, ``targetflag``, ``min_t``, ``max_t``,
    ``espre``, ``espl``, ``horizonstarter``, ``horizonend`` and updates ``ifvar``
    and ``ttre``.
    """
    o = run.o
    run.refperiod = None
    if not o.esfixedbaseperiod:
        _pooled(run)
    else:
        _fixed(run)
    if o.anticipation > 0:
        _anticipation_grid_note(run)
    with np.errstate(invalid="ignore"):
        cell = run.ifvar & (run._t > 0)
    run._i = np.where(run.ifvar, np.where(cell, run.i, 0.0), np.nan)
    run._t = np.where(run.ifvar, run._t, np.nan)
    run.targetflag = np.where(run.ifvar, cell.astype(float), np.nan)
    run.horizonend = run.horizonstarter + run.espre + run.espl - 1

    if run.safety != "off" and not o.contreatwithin:
        if not np.any(run.ifvar & np.isnan(run.ttre)):
            raise WooldidError(
                "Error: you have no never-treated control group and no not-yet-treated control group whose "
                "treatment falls outside the sample window.\n"
                "To ignore this error, specify safety(off) or modify the sample window manually.",
                rc=459,
            )

"""The cohort-by-relative-period effects table (``gteffects``).

In the binary design every treated cohort-by-period cell has its own indicator in
the first-stage regression, so the coefficient of ``<g>._i#<t>._t#1.targetflag``
is the effect of that cell on the regression scale.  The table lists each such
coefficient (the linear combination that picks it out of ``b``) with its
first-stage standard error, its test and interval, the cell's onset and calendar
period, whether its relative period lies in the event-study window, its number
of observations and its total under each estimand's weight.  The weighted mean
of the estimates under an estimand's weight column reproduces that estimand.

The table reads the first-stage covariance even in fast mode, where the
effects themselves carry no standard error.
"""

from __future__ import annotations

import re
from typing import List, Optional

import numpy as np
import pandas as pd
from scipy import stats

from ._errors import WooldidError
from ._prep import group_codes

__all__ = ["compute"]

_CELL = re.compile(r"^([0-9]+)\._i#([0-9]+)\._t#1\.targetflag$")
_WEIGHT_COLUMNS = ("att", "att_it", "att_i", "att_itime")


def _interval_label(level: float) -> str:
    """The level as the interval columns name it (95, 92p5)."""
    from ._display import stata_string

    alpha = (100.0 - level) / 200.0
    return stata_string(100.0 - 200.0 * alpha, "%9.0g").replace(".", "p")


def _cells(run) -> List[tuple]:
    """``(cohort, period, column)`` of every reported cell coefficient.

    A column the regression omitted is not reported, nor one whose cohort or period
    sits at its factor's base level (the regression names both with a marker, and
    the table reads plain names only).
    """
    design = run.design
    base = {}
    for var in ("_i", "_t"):
        levels = design._levels.get(var, np.zeros(0))
        base[var] = float(levels[0]) if levels.size else np.nan
    out = []
    for j, name in enumerate(design.names):
        found = _CELL.match(name)
        if found is None or run.omitted[j]:
            continue
        g, tt = float(found.group(1)), float(found.group(2))
        if g == base["_i"] or tt == base["_t"]:
            continue
        out.append((g, tt, j))
    return out


def _containment(run, gtin: np.ndarray, codes: np.ndarray, nob: np.ndarray) -> int:
    """The number of treated cells that cannot contribute an independent residual
    unit to the sandwich: cells held inside one cluster (the largest count over the
    cluster variables), or, under a heteroskedasticity-robust variance, cells of one
    observation."""
    o = run.o
    if o.cluster:
        most = 0
        for cname in o.cluster.split():
            cl = run.var(cname)[gtin]
            frame = pd.DataFrame({"cell": codes[gtin], "cl": np.where(np.isnan(cl), np.inf, cl)})
            per_cell = frame.groupby("cell")["cl"].nunique()
            most = max(most, int((per_cell == 1).sum()))
        return most
    if o.robust or run.weight_type == "pweight" or o.poisson:
        return int(np.sum(nob <= 1))
    return 0


def compute(run) -> None:
    """Build ``e(gteffects)`` and its counts, posted after the standard results."""
    o = run.o
    if o.contreat:
        raise WooldidError("Error: gteffects is not available with contreat().", rc=198)
    with np.errstate(invalid="ignore"):
        gtin = run.esamp & (run.targetflag == 1)
    codes, ncell = group_codes([run._i, run._t], gtin)
    rows = np.nonzero(gtin)[0]
    cell_of = codes[rows]
    nob = np.bincount(cell_of, minlength=ncell).astype(np.float64)
    wtot = {}
    for key in _WEIGHT_COLUMNS:
        if key in run.wts:
            wtot[key] = np.bincount(cell_of, weights=np.asarray(run.wts[key], dtype=np.float64)[rows], minlength=ncell)
        else:
            wtot[key] = np.full(ncell, np.nan)
    # the first observation of each cell (in data order) supplies its onset and period
    _, first = np.unique(cell_of, return_index=True)
    first_rows = rows[first]
    cell_g = run._i[first_rows]
    cell_t = run._t[first_rows]
    lookup = {(float(g), float(t)): k for k, (g, t) in enumerate(zip(cell_g, cell_t))}

    contained = 0
    if not run.fast and not run.repmode:
        contained = _containment(run, gtin, codes, nob)

    found = _cells(run)
    n = len(found)
    run.gt_n = n
    run.gt_ncontained = contained
    run.gt_ndegen = 0
    run.gt_table = None
    if n == 0:
        run.post_hooks.append(_post)
        return

    level = float(run.level)
    alpha = (100.0 - level) / 200.0
    df = run.df_r
    V = run.V
    est = np.array([run.b[j] for _, _, j in found], dtype=np.float64)
    var = np.full(n, np.nan)
    if V is not None and V.size:
        var = np.array([V[j, j] for _, _, j in found], dtype=np.float64)
    finite = var[np.isfinite(var)]
    vmax = 0.0
    for v in finite:
        if v > vmax:
            vmax = float(v)
    with np.errstate(invalid="ignore"):
        se = np.where(np.isfinite(var) & (var > 0), np.sqrt(np.where(var > 0, var, 0.0)), np.nan)
        # a variance that is cancellation residue is reported as missing, never as a number
        degen = ~np.isnan(se) & ((se < 1e-10 * np.abs(est)) | (var <= 1e-12 * vmax))
    se = np.where(degen, np.nan, se)
    z = est / se
    if df is None or np.isnan(df):
        p = 2.0 * stats.norm.cdf(-np.abs(z))
        crit = float(stats.norm.ppf(1.0 - alpha))
    else:
        p = 2.0 * stats.t.sf(np.abs(z), df)
        crit = float(stats.t.isf(alpha, df))
    lb = est - crit * se
    ub = est + crit * se

    min_t = run.min_t
    hstart = 1 + min_t - run.espre if o.esfixedbaseperiod else 1
    hend = hstart + run.espre + run.espl - 1
    out = np.full((n, 15), np.nan)
    for r, (g, tt, _) in enumerate(found):
        out[r, 0] = g
        out[r, 3] = tt - min_t - 1
        out[r, 9] = float(hstart <= tt <= hend)
        k = lookup.get((g, tt))
        if k is not None:
            fr = first_rows[k]
            out[r, 1] = run.ttre[fr]
            out[r, 2] = run.t[fr]
            out[r, 10] = nob[k]
            out[r, 11] = wtot["att"][k]
            out[r, 12] = wtot["att_it"][k]
            out[r, 13] = wtot["att_i"][k]
            out[r, 14] = wtot["att_itime"][k]
    out[:, 4] = est
    out[:, 5] = se
    out[:, 6] = p
    out[:, 7] = lb
    out[:, 8] = ub
    order = np.lexsort((out[:, 3], out[:, 0]))
    out = out[order]
    lt = _interval_label(level)
    cols = ["i", "onset", "caltime", "relyr", "estimate", "se", "p", f"lb_{lt}ci", f"ub_{lt}ci", "inwindow",
            "nobs", "w_att", "w_att_it", "w_att_i", "w_att_itime"]
    run.gt_table = pd.DataFrame(out, index=[f"r{k + 1}" for k in range(n)], columns=cols)
    run.gt_ndegen = int(degen.sum())
    run.post_hooks.append(_post)


def _post(run) -> None:
    """Post the table and its counts after the standard results."""
    e = run.e
    table: Optional[pd.DataFrame] = run.gt_table
    if run.gt_n == 0 or table is None:
        run.log.caution("Caution: gteffects found no cohort-by-relative-period main-effect coefficients to report.")
        return
    e.matrix("gteffects", table)
    if run.gt_ncontained > 0:
        e.scalar("gt_ncontained", run.gt_ncontained)
    if run.gt_ndegen > 0:
        e.scalar("gt_ndegen", run.gt_ndegen)
        if run.o.boottstat:
            run.log.caution(
                f"Caution: {run.gt_ndegen} of {run.gt_n} e(gteffects) cell(s) have degenerate variance; "
                "boottstat cannot conduct inference for these."
            )

"""Ibragimov-Muller inference (``impvalues``).

Under ``impvalues`` no reported quantity carries a delta-method standard error.
Each effect (the post-treatment average, the pre-treatment average, each
event-study horizon) is computed once per cluster, as the weighted average over
that cluster's rows of the change in the fitted linear index when the treatment
indicator is switched off, and the cluster-level estimates are then t-tested
against zero.  The reported estimate is their equal-weighted mean, the standard
error is their standard deviation over the square root of their number ``q``,
and the t statistic, p-value and interval use the t distribution with ``q - 1``
degrees of freedom.  A cluster contributes to a row when it has at least one row
of that row's subpopulation in the estimation sample.

Two rules on each row:

* a standard error below ``1e-10`` times the absolute estimate (the
  cluster-level estimates all identical) leaves only the estimate, and a caution
  is issued once per run;
* every other row with a standard error records its degrees of freedom.  After
  posting, ``e(df_r)`` is the smallest of them (``e(imdf_min)``, with the
  largest in ``e(imdf_max)``) and the regression's own residual degrees of
  freedom move to ``e(df_r_analytic)``.

No event-study coefficient vector or covariance is posted under ``impvalues``.

The continuous-treatment code reads its average marginal effects the same way:
:func:`im_row` returns the six-entry row of one effect (and records its degrees
of freedom) for any per-row combination matrix ``D``, and :func:`im_family`
builds an event-study family horizon by horizon.

The option requires a single ``cluster()`` variable at the level of the cohort
variable or coarser; :func:`validate` and :func:`screen` hold the refusals.
"""

from __future__ import annotations

from collections import OrderedDict
from typing import List

import numpy as np
import scipy.sparse as sp
from scipy import stats

from ._errors import WooldidError
from ._prep import group_codes, n_groups

__all__ = ["validate", "screen", "main_effects", "im_row", "im_family", "cluster_estimates"]

DEGENERACY_TOL = 1e-10
DEGENERATE_CAUTION = (
    "Caution: impvalues failed and returned missing p-values for at least one estimate due to "
    "cluster-specific estimates all being identical, probably indicating an unidentified model or "
    "degenerate data."
)


# ----------------------------------------------------------------------------
# refusals
# ----------------------------------------------------------------------------
def validate(run) -> None:
    """Refuse the options ``impvalues`` cannot be combined with, in the order the
    Stata command checks them."""
    o = run.o
    if not o.impvalues:
        return

    def refuse(text: str) -> None:
        raise WooldidError(text, rc=198)

    if o.adversarial:
        refuse("Error: adversarial is not allowed with impvalues-type inference.")
    if not o.cluster:
        refuse("Error: impvalues requires a cluster() variable.")
    if len(o.cluster.split()) > 1:
        refuse("Error: impvalues does not support multi-way clustering.")
    if o.subgroups:
        refuse("Error: impvalues is not compatible with subgroups.")
    if o.makecfxplots:
        refuse("Error: impvalues is not compatible with continuous treatment effects plots.")
    if o.pretrendpower:
        refuse("Error: pretrendpower() is not compatible with impvalues.")
    if o.jointtests:
        refuse("Error: impvalues is not compatible with the jointtests option.")
    if o.permute:
        refuse("Error: permute() is not compatible with impvalues.")
    if o.bootstrap:
        refuse("Error: bootstrap() may not be combined with impvalues.")


def screen(run) -> None:
    """The cluster geometry screen, made before the regression under every
    ``safety()`` setting.

    The cluster-level estimates are read off one fitted model, so they stand in
    for separate per-cluster fits only when every treated level of the cohort
    variable lies inside a single cluster.  The counts are taken over the treated
    event-window rows (``targetflag == 1``), the rows every cluster-level
    average is taken over.
    """
    o = run.o
    if not o.cluster:
        return
    clus = run.var(o.cluster.split()[0])
    with np.errstate(invalid="ignore"):
        m = run.ifvar & (run.targetflag == 1)
    ni = n_groups([run.i], m)
    nic = n_groups([run.i, clus], m)
    if ni > 0 and nic > ni:
        iname = run.names["i"]
        raise WooldidError(
            f"Error: impvalues cannot be used with cluster() variables finer than {iname}, or which crosscut {iname}.",
            rc=459,
        )


# ----------------------------------------------------------------------------
# rows
# ----------------------------------------------------------------------------
def _state(run) -> None:
    if not hasattr(run, "im_dflist"):
        run.im_dflist = []  # degrees of freedom of the rows that carry a standard error
        run.im_degwarned = False


def cluster_estimates(run, D: sp.spmatrix, weights: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """The weighted average of ``D @ b`` within each cluster, over the rows of ``mask``
    in the estimation sample (one value per cluster with positive total weight)."""
    clus = run.var(run.o.cluster.split()[0])
    m = np.asarray(mask, dtype=bool) & run.esamp
    if not m.any():
        return np.zeros(0)
    # the Stata command reads the cluster-level estimates with margins over(cluster), which
    # stops on a negative value of the cluster variable among the rows it averages over, and
    # failing that on a non-integer one
    values = clus[m]
    values = values[~np.isnan(values)]
    if np.any(values < 0):
        raise WooldidError("negative values not allowed in over() and within() variables", rc=198)
    if np.any(values != np.trunc(values)):
        raise WooldidError("only integer values are allowed in over() and within() variables", rc=198)
    codes, ng = group_codes([clus], m)
    rows = np.nonzero(m)[0]
    w = np.asarray(weights, dtype=np.float64)[rows]
    w = np.where(np.isnan(w), 0.0, w)
    d = np.asarray(D[rows] @ run.b).ravel()
    g = codes[rows]
    num = np.bincount(g, weights=w * d, minlength=ng)
    den = np.bincount(g, weights=w, minlength=ng)
    with np.errstate(divide="ignore", invalid="ignore"):
        est = num / den
    return est[(den > 0) & ~np.isnan(est)]


def _ttest_row(run, est: np.ndarray) -> np.ndarray:
    """``[estimate, se, t, p, lb, ub]`` of a one-sample t test of ``est`` against zero."""
    _state(run)
    row = np.full(6, np.nan)
    q = est.size
    if q == 0:
        raise WooldidError("no observations", rc=2000)
    # the mean as summarize computes it: the values added in order, divided by their count
    b = float(np.cumsum(est)[-1] / q)
    row[0] = b
    if q < 2:
        return row
    se = float(np.std(est, ddof=1) / np.sqrt(q))
    if se < DEGENERACY_TOL * abs(b):
        if not run.im_degwarned:
            run.log.caution(DEGENERATE_CAUTION)
            run.im_degwarned = True
        return row
    df = q - 1
    run.im_dflist.append(float(df))
    row[1] = se
    if se > 0:
        tstat = b / se
        row[2] = tstat
        row[3] = 2.0 * stats.t.sf(abs(tstat), df)
    crit = float(stats.t.ppf((100.0 - run.level) / 200.0, df))
    row[4] = b + crit * se
    row[5] = b - crit * se
    return row


def im_row(run, D: sp.spmatrix, weights: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """The Ibragimov-Muller row of one effect: the cluster-level weighted averages of
    ``D @ b`` over ``mask``, t-tested against zero.  Records the row's degrees of
    freedom for ``e(df_r)``."""
    return _ttest_row(run, cluster_estimates(run, D, weights, mask))


def im_family(run, key: str, D: sp.spmatrix, weights: np.ndarray) -> dict:
    """An event-study family whose rows are Ibragimov-Muller rows, one per estimated
    horizon (``run.horizlist``); stored as ``run.es[key]``.

    The family carries no combination matrix and no covariance (``C`` and ``V`` are
    None) and is not posted as ``e(b_es_<key>)``.
    """
    with np.errstate(invalid="ignore"):
        tf1 = run.ifvar & (run.targetflag == 1)
    rows = [im_row(run, D, weights, tf1 & (run._t == horizon)) for horizon in run.horizlist]
    body = np.vstack(rows) if rows else np.zeros((0, 6))
    relyr = list(run.relyr)
    fam = {
        "relyr": relyr,
        "names": [run.horizon_name(r) for r in relyr],
        "rows": body,
        "C": None,
        "b": body[:, 0].copy(),
        "V": None,
        "withhold_V": True,
        "impvalues": True,
    }
    run.es[key] = fam
    return fam


# ----------------------------------------------------------------------------
# the main table
# ----------------------------------------------------------------------------
def main_effects(run) -> None:
    """Overall effects, pre-treatment averages and event-study rows, each from the
    cluster-level estimates (the counterpart of ``Run.main_effects``)."""
    _state(run)
    run.mainpre = False
    pre_rows: "OrderedDict[str, np.ndarray]" = OrderedDict()
    for item in run.items:
        run.progress(
            f"Wooldid is now computing {item} estimates for the full sample, including event study estimates."
        )
        run.rows[f"main:{item}"] = im_row(run, run.D_tf, run.wts[item], run.m_post)
        if run.has_pre_average():
            pre_rows[f"pretreatment:{item}"] = im_row(run, run.D_tf, run.wts[item], run.m_pre)
            run.mainpre = True
        if run.espre + run.espl > 0:
            horizitem = "att" if item == "att" else "att_it"
            if horizitem not in run.es:
                im_family(run, horizitem, run.D_tf, run.wts[horizitem])
    run.rows.update(pre_rows)
    if _post not in run.post_hooks:
        run.post_hooks.append(_post)


def _post(run) -> None:
    """Stored results particular to the method.

    The event-study families computed here post no coefficient vector or
    covariance.  ``e(df_r)`` becomes the smallest degrees of freedom among the
    rows (never a missing value: with no row carrying a standard error the
    regression's value stays), and the regression's own value is kept as
    ``e(df_r_analytic)`` where it exists.
    """
    e = run.e
    for key, fam in run.es.items():
        if fam.get("impvalues"):
            for name in (f"b_es_{key}", f"V_es_{key}", f"numpre_{key}", f"caution_V_es_{key}", f"es_ndegen_{key}"):
                e.drop(name)
    dfl: List[float] = list(getattr(run, "im_dflist", []))
    if not dfl:
        return
    lo, hi = min(dfl), max(dfl)
    if not (lo > 0 and np.isfinite(lo)):
        return
    if not np.isnan(run.df_r):
        e.scalar("df_r_analytic", run.df_r)
    e.scalar("df_r", lo)
    e.scalar("imdf_min", lo)
    e.scalar("imdf_max", hi)

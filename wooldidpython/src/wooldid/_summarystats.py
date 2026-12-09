"""Summary statistics of the outcome (and of the continuous treatment) over the
estimation sample (``summarystats``).

The rows describe the estimation sample, its treated pre- and post-treatment
observations and the comparison observations (those whose onset is missing).
Each row holds the mean, median, standard deviation, interquartile range,
25th and 75th percentiles, minimum and maximum.  Under the current interface they
are what official ``summarize, detail`` returns with the user's weights, with
probability weights passed as analytic weights (see :func:`summarize_native`): the
means, standard deviations and percentiles do not move with the scale of the
weights.  The older interface keeps the arithmetic of gtools' ``gstats sum``
(see :func:`summarize`).  Under the pooled reference period the run also records
the size of the treated units' reference period, which the display reports.
"""

from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np

from ._errors import WooldidError

__all__ = ["compute", "summarize", "summarize_native", "native_percentile"]

_TOL = 1e-6  # the tolerance of the weighted-quantile search (gtools)
# official summarize and _pctile read a cumulative weight within this fraction of the total
# weight of the percentile's target as equal to it
_NATIVE_TOL = 1e-7
_STATS = ("mean", "median", "sd", "iqr", "p25", "p75", "min", "max")


def _seqsum(x: np.ndarray) -> float:
    """A left-to-right sum (the summarizing command adds in data order)."""
    return float(np.cumsum(x)[-1]) if x.size else 0.0


def _quantile_unweighted(xs: np.ndarray, p: float) -> float:
    """The ``p``th percentile of sorted values: the value at position ``N p/100``
    rounded up, or the mean of the two values around it when ``N p/100`` is a
    whole number."""
    n = xs.size
    if n == 1:
        return float(xs[0])
    if n == 2:
        if p > 50:
            return float(max(xs[0], xs[1]))
        if p < 50:
            return float(min(xs[0], xs[1]))
        return float((xs[0] + xs[1]) / 2)
    if n % 100:
        qdbl = p * float(n) / 100
        qfoo = float(np.round(qdbl))
        exact = (qfoo * 100 / float(n)) == p
    else:
        qdbl = p * float(n // 100)
        qfoo = float(np.round(qdbl))
        exact = (qfoo / float(n // 100)) == p
    qth = int(np.floor(qdbl))
    if qth == 0:
        return float(xs[0])
    if exact:
        k = int(qfoo)
        return float((xs[k] + xs[k - 1]) / 2)
    return float(xs[qth])


def _quantile_weighted(xs: np.ndarray, ws: np.ndarray, p: float, wsum: float) -> float:
    """The ``p``th weighted percentile of values sorted with their weights.

    The weights are rescaled to sum to the number of observations; the
    percentile is the first value whose cumulative rescaled weight passes
    ``N p/100``, or the mean of it and the value before when the cumulative weight
    before it equals ``N p/100`` (to within 1e-6).
    """
    n = xs.size
    if wsum == 0:
        return np.nan
    if n == 1:
        return float(xs[0])
    if n % 100:
        qdbl = p * float(n) / 100
    else:
        qdbl = p * float(n // 100)
    inc = ws * (float(n) / wsum)
    cum = np.cumsum(inc)
    past = np.nonzero(~((cum - qdbl) < _TOL))[0]
    k = int(past[0]) if past.size else n - 1
    before = cum[k] - inc[k]
    q = float(xs[k])
    if not ((qdbl - before) > _TOL) and k > 0:
        q = (q + float(xs[k - 1])) / 2
    return q


def summarize(x: np.ndarray, w: Optional[np.ndarray] = None, aweights: bool = False) -> Dict[str, float]:
    """Mean, sd, percentiles, minimum and maximum of ``x`` as the gtools summarizing
    command reports them (``gstats sum, detail``).

    Without weights the standard deviation divides by N - 1 and the percentiles
    follow the usual rule.  With weights the mean is weighted; the standard
    deviation is ``sqrt(N/W * sum w (x - mean)^2 / (N - 1))`` under analytic
    weights and ``sqrt(sum w (x - mean)^2 / (W - 1))`` under any other weight
    type, missing when ``W`` is exactly 1 or (other weight types) below 1; the
    percentiles are weighted (see :func:`_quantile_weighted`); the minimum and
    maximum ignore the weights.  Missing values of ``x`` are left out.
    """
    x = np.asarray(x, dtype=np.float64)
    keep = ~np.isnan(x)
    out = {k: np.nan for k in ("mean", "sd", "p25", "p50", "p75", "min", "max")}
    if w is None:
        x = x[keep]
        n = x.size
        if n == 0:
            return out
        xs = np.sort(x, kind="stable")
        out["mean"] = _seqsum(x) / n
        if n >= 2:
            if np.all(x == x[0]):
                out["sd"] = 0.0
            else:
                out["sd"] = float(np.sqrt(_seqsum((x - out["mean"]) ** 2) / (n - 1)))
        for p in (25, 50, 75):
            out[f"p{p}"] = _quantile_unweighted(xs, float(p))
        out["min"], out["max"] = float(xs[0]), float(xs[-1])
        return out
    w = np.asarray(w, dtype=np.float64)
    x, w = x[keep], w[keep]
    n = x.size
    if n == 0:
        return out
    wsum = _seqsum(w)
    vsum = _seqsum(x * w)
    mean = vsum / wsum if wsum != 0 else np.nan
    out["mean"] = mean
    if not (wsum == 0 or wsum == 1 or n < 2):
        if np.all(x == x[0]):
            out["sd"] = 0.0
        else:
            vvar = _seqsum(w * (x - mean) ** 2)
            if aweights:
                out["sd"] = float(np.sqrt((n / wsum) * vvar / (n - 1)))
            else:
                vvar /= wsum - 1
                out["sd"] = float(np.sqrt(vvar)) if vvar >= 0 else np.nan
    order = np.lexsort((w, x))
    xs, ws = x[order], w[order]
    for p in (25, 50, 75):
        out[f"p{p}"] = _quantile_weighted(xs, ws, float(p), wsum)
    out["min"], out["max"] = float(xs[0]), float(xs[-1])
    return out


def native_percentile(xs: np.ndarray, ws: Optional[np.ndarray], num: float, den: float = 100.0) -> float:
    """The ``num/den`` quantile of sorted values ``xs`` (with weights ``ws`` in the same
    order, or none) as official ``summarize, detail`` and ``_pctile`` compute it: the
    ``p``th percentile is ``(p, 100)``, the ``j``th of ``k`` quantile cut points ``(j, k)``.

    With cumulative weights W(i) and target P = W(n) num/den the percentile is x(1)
    when W(1) exceeds P, the mean of x(i) and x(i+1) when W(i) equals P, and
    otherwise x(i+1) for the W(i) < P < W(i+1).  Without weights W(i) = i and the
    comparison is exact; with weights a cumulative weight within 1e-7 of the total
    weight of P counts as equal to it, the boundary official Stata applies (the
    rule is free of the weights' scale).
    """
    n = xs.size
    if n == 0:
        return np.nan
    if ws is None:
        cw = np.arange(1, n + 1, dtype=np.float64)
        total = float(n)
        tol = 0.0
    else:
        cw = np.cumsum(ws)
        total = float(cw[-1])
        if not total > 0:
            return np.nan
        tol = _NATIVE_TOL * total
    target = total * num / den
    k = int(np.searchsorted(cw, target - tol, side="left"))
    k = min(k, n - 1)
    if abs(cw[k] - target) <= tol and k + 1 < n:
        return float((xs[k] + xs[k + 1]) / 2.0)
    return float(xs[k])


def summarize_native(x: np.ndarray, w: Optional[np.ndarray] = None) -> Dict[str, float]:
    """Mean, sd, percentiles, minimum and maximum of ``x`` as official ``summarize,
    detail`` reports them under analytic weights ``w`` (or none).

    The mean is weighted; the variance is ``N / ((N - 1) W) * sum w (x - mean)^2``
    (``sum (x - mean)^2 / (N - 1)`` without weights), missing for a single
    observation and exactly zero for a constant sample; the percentiles follow
    :func:`native_percentile`; the minimum and maximum ignore the weights.
    Missing values of ``x`` are left out.
    """
    x = np.asarray(x, dtype=np.float64)
    keep = ~np.isnan(x)
    out = {k: np.nan for k in ("mean", "sd", "p25", "p50", "p75", "min", "max")}
    x = x[keep]
    if w is not None:
        w = np.asarray(w, dtype=np.float64)[keep]
    n = x.size
    if n == 0:
        return out
    if w is None:
        mean = _seqsum(x) / n
        order = np.argsort(x, kind="stable")
        ws = None
    else:
        wsum = _seqsum(w)
        mean = _seqsum(x * w) / wsum if wsum != 0 else np.nan
        order = np.lexsort((w, x))
        ws = w[order]
    out["mean"] = mean
    if n >= 2:
        if np.all(x == x[0]):
            out["sd"] = 0.0
        elif w is None:
            out["sd"] = float(np.sqrt(_seqsum((x - mean) ** 2) / (n - 1)))
        elif wsum > 0:
            var = (n / wsum) * _seqsum(w * (x - mean) ** 2) / (n - 1)
            out["sd"] = float(np.sqrt(var)) if var >= 0 else np.nan
    xs = x[order]
    for p in (25, 50, 75):
        out[f"p{p}"] = native_percentile(xs, ws, float(p))
    out["min"], out["max"] = float(xs[0]), float(xs[-1])
    return out


def _as_macro(value: float) -> float:
    """A number as it reads back after a round trip through a Stata macro."""
    from ._display import macro_number

    if value is None or np.isnan(value):
        return np.nan
    return float(macro_number(value))


def _stata_round(x: float, unit: float) -> float:
    """Stata's ``round(x, unit)``."""
    return unit * np.floor(x / unit + 0.5)


def _row(run, values: np.ndarray, rows: np.ndarray) -> List[float]:
    """One table row: the statistics of ``values`` over ``rows``."""
    w = run.w[rows] if run.has_weights else None
    if getattr(run.o, "current_syntax", False):
        s = summarize_native(values[rows], w)
    else:
        s = summarize(values[rows], w, aweights=run.weight_type == "aweight")
    mean, med, sd = _as_macro(s["mean"]), _as_macro(s["p50"]), _as_macro(s["sd"])
    p25, p75 = _as_macro(s["p25"]), _as_macro(s["p75"])
    iqr = _as_macro(p75 - p25)
    return [mean, med, sd, iqr, p25, p75, _as_macro(s["min"]), _as_macro(s["max"])]


def _reference_period(run) -> None:
    """Size of the treated units' reference period, by count and by weight."""
    from ._display import macro_number

    es = run.esamp
    with np.errstate(invalid="ignore"):
        treated = es & ~np.isnan(run.ttre)
        pre = treated & (run.t < run.ttre)
        nbase = int(np.sum(treated & (run._t == 0)))
        nused = int(np.sum(pre & (run._t != 0)))
    run.ss_nptb = macro_number(nbase)
    total = nbase + nused
    run.ss_nprat = macro_number(_stata_round(100.0 * nbase / total, 0.01)) if total > 0 else "."
    # the weight totals come from a table of totals over (_t == 0), read by position:
    # its second column is taken as the reference period and its first as the rest, so
    # when only one of the two groups is present the second reads as missing
    w = run.w
    totals = [float(np.sum(w[pre & group])) for group in (run._t != 0, run._t == 0) if np.any(pre & group)]
    if not totals:
        raise WooldidError("no observations", rc=2000)
    wused = _as_macro(totals[0])
    wbase = _as_macro(totals[1]) if len(totals) > 1 else np.nan
    run.ss_wprat = macro_number(_stata_round(100.0 * wbase / (wbase + wused), 0.01))


def compute(run) -> None:
    """Build ``e(summarystats)`` and the statistics posted beside it."""
    o = run.o
    run.ss_nptb = run.ss_nprat = run.ss_wprat = ""
    if not o.esfixedbaseperiod and run.espre > 0:
        _reference_period(run)

    es = run.esamp
    with np.errstate(invalid="ignore"):
        treated = es & ~np.isnan(run.ttre)
        pre = treated & (run.t < run.ttre)
        post = treated & (run.t >= run.ttre)
    control = es & np.isnan(run.ttre)
    names: List[str] = []
    body: List[List[float]] = []
    scalars: Dict[str, float] = {}
    variables = [("y", run.y)]
    if o.contreat:
        variables.append(("contreat", run.var(o.contreat)))
    uz = o.contreatcontrols == "untreatedZero"
    for key, values in variables:
        tag = "y" if key == "y" else "c"
        rows = {"insample": _row(run, values, es)}
        if key == "y" or not uz:
            rows["pretreat"] = _row(run, values, pre)
        rows["posttreat"] = _row(run, values, post)
        if not o.contreatwithin and (key == "y" or not uz):
            rows["control"] = _row(run, values, control)
        for part, row in rows.items():
            names.append(f"{tag}_{part}")
            body.append(row)
        if key == "y":
            pre_row = rows["pretreat"]
            scalars.update(ypre_mean=pre_row[0], ypre_med=pre_row[1], ypre_sd=pre_row[2], ypre_iqr=pre_row[3])
        else:
            if not uz:
                pre_row = rows["pretreat"]
                scalars.update(contreatpre_mean=pre_row[0], contreatpre_med=pre_row[1], contreatpre_sd=pre_row[2])
            post_row = rows["posttreat"]
            scalars.update(contreatpost_mean=post_row[0], contreatpost_med=post_row[1], contreatpost_sd=post_row[2])
            all_row = rows["insample"]
            scalars.update(contreat_mean=all_row[0], contreat_med=all_row[1], contreat_sd=all_row[2])
    run.ss_table = (np.array(body, dtype=np.float64), names)
    run.ss_scalars = scalars
    run.post_hooks.append(_post)


def _post(run) -> None:
    e = run.e
    table, names = run.ss_table
    e.matrix("summarystats", table, rows=names, cols=list(_STATS))
    for name, value in run.ss_scalars.items():
        e.scalar(name, value)
    e.macro("wdid_nptb", run.ss_nptb)
    e.macro("wdid_nprat", run.ss_nprat)
    e.macro("wdid_wprat", run.ss_wprat)

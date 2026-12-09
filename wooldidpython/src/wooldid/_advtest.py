"""The adversarial pre-trend test (options ``adversarial`` and ``altmethod_adversarial``).

The test asks whether an event study's coefficients, together with the reference
period (whose coefficient is zero by construction), lie on one straight line in
relative time.  Two statistics are available:

* the default, a minimum-distance test of the composite null that every horizon
  effect lies on a line through the reference period: with ``b`` the event-study
  coefficients and ``V`` their covariance, ``W`` is the squared norm of the part of
  ``V^(-1/2) b`` that ``V^(-1/2) (relyr - esrelativeto)`` does not explain, on
  ``rank(V) - 1`` degrees of freedom (under ``timetrends`` two periods are
  normalised to zero, the only line through both is the zero line, and the null
  becomes ``b = 0`` on ``rank(V)`` degrees of freedom);
* ``altmethod_adversarial``, a forecast test: a line is fitted by unweighted least
  squares to the pre-treatment coefficients and the reference row(s), and the
  post-treatment coefficients are tested against its forecasts using the full
  forecast covariance ``S = V_QQ + A V_PP A' - A V_PQ - V_QP A'`` on ``rank(S)``
  degrees of freedom.

The p-value is an F tail with the regression's residual degrees of freedom where
there are any, a chi-squared tail otherwise.  It exists only under
``esfixedbaseperiod`` (the pooled reference has no single omitted period).  Beside
it the run stores a display line, an unweighted least-squares fit of the
coefficients and the planted reference row(s) on relative time, as
``[slope, intercept at relative time 0]``.

Entry points, in the order the estimation calls them: :func:`screen` (option
checks, before the sample is built), :func:`gate` (window checks, once the
relative periods are known) and :func:`compute` (the tests, family by family; the
stored results are written by a post hook).  :func:`line_statistic` and
:func:`display_line` are the statistic and the fitted line as pure functions of
an event study's coefficients, covariance and relative periods.
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

from ._core import generalized_inverse_columns
from ._errors import WooldidError

__all__ = ["screen", "gate", "compute", "line_statistic", "display_line", "p_value"]

_SKIP_WINDOW = "Caution: adversarial pre-trend testing was skipped; too few requested event study horizons."


# ---------------------------------------------------------------------------- statistics
def line_statistic(
    b: Sequence[float],
    V: np.ndarray,
    relyr: Sequence[float],
    esrelativeto: int,
    timetrends: bool = False,
    alt: bool = False,
) -> Tuple[float, Optional[int]]:
    """The adversarial statistic ``W`` and its degrees of freedom ``q``.

    ``b`` holds an event study's coefficients, ``V`` their covariance and ``relyr``
    their relative periods.  Returns ``(nan, None)`` when the covariance is
    degenerate or leaves no testable direction (no pre- or no post-treatment
    coefficient, missing entries, a residual outside the covariance's column
    space under the forecast test, no residual dimension under the line test).
    """
    b = np.asarray(b, dtype=np.float64).ravel()
    V = np.asarray(V, dtype=np.float64)
    rel = np.asarray(relyr, dtype=np.float64).ravel()
    fail = (np.nan, None)
    if not (np.all(np.isfinite(V)) and np.all(np.isfinite(b)) and np.all(np.isfinite(rel))):
        return fail
    if not (np.any(rel <= -1) and np.any(rel >= 0)):
        return fail
    esrel = float(esrelativeto)
    if not alt:
        Vs = (V + V.T) / 2.0
        lam, U = np.linalg.eigh(Vs)
        scale = float(np.max(np.abs(lam))) if lam.size else 0.0
        if not (scale > 0 and np.isfinite(scale)):
            return fail
        tol = scale * 1e-12
        sel = lam > tol
        k1 = int(sel.sum())
        if k1 == 0:
            return fail
        T = (U[:, sel] / np.sqrt(lam[sel])).T
        z = T @ b
        if timetrends:
            q = k1
            W = float(z @ z)
        else:
            M = T @ (rel - esrel)
            norm_m = float(np.sqrt(M @ M))
            rank_m = 1 if norm_m > 0 else 0
            q = k1 - rank_m
            if q <= 0:
                return fail
            r = z - M * (float(M @ z) / float(M @ M)) if rank_m else z
            W = float(r @ r)
    else:
        idx_p = np.nonzero(rel <= -1)[0]
        idx_q = np.nonzero(rel >= 0)[0]
        npr, nq = idx_p.size, idx_q.size
        if npr == 0 or nq == 0:
            return fail
        b_p = np.append(b[idx_p], 0.0)
        rel_p = np.append(rel[idx_p], esrel)
        if timetrends:
            b_p = np.append(b_p, 0.0)
            rel_p = np.append(rel_p, esrel - 1.0)
        n_p = rel_p.size
        ZP = np.column_stack([np.ones(n_p), rel_p])
        ZQ = np.column_stack([np.ones(nq), rel[idx_q]])
        ZZ = ZP.T @ ZP
        if len(generalized_inverse_columns(ZZ)) < 2:
            return fail
        A = ZQ @ np.linalg.inv(ZZ) @ ZP.T
        VPP = np.zeros((n_p, n_p))
        VPP[:npr, :npr] = V[np.ix_(idx_p, idx_p)]
        VPQ = np.zeros((n_p, nq))
        VPQ[:npr, :] = V[np.ix_(idx_p, idx_q)]
        VQQ = V[np.ix_(idx_q, idx_q)]
        d = b[idx_q] - A @ b_p
        S = VQQ + A @ VPP @ A.T - A @ VPQ - VPQ.T @ A.T
        S = (S + S.T) / 2.0
        lam, U = np.linalg.eigh(S)
        scale = float(np.max(np.abs(lam))) if lam.size else 0.0
        if not (scale > 0 and np.isfinite(scale)):
            return fail
        tol = scale * 1e-12
        sel = lam > tol
        q = int(sel.sum())
        if q == 0:
            return fail
        c = U[:, sel].T @ d
        resid = d - U[:, sel] @ c
        if np.linalg.norm(resid) > 1e-8 * max(np.linalg.norm(d), np.sqrt(scale)):
            return fail
        W = float(np.sum(c**2 / lam[sel]))
    if not np.isfinite(W):
        return fail
    return W, q


def p_value(W: float, q: int, df_r: Optional[float]) -> float:
    """``Ftail(q, df_r, W/q)`` with valid residual degrees of freedom, else ``chi2tail(q, W)``."""
    if df_r is not None and np.isfinite(df_r) and df_r > 0:
        return float(stats.f.sf(W / q, q, df_r))
    return float(stats.chi2.sf(W, q))


def display_line(
    b: Sequence[float],
    relyr: Sequence[float],
    min_t: int,
    esrelativeto: int,
    esfixedbaseperiod: bool,
    timetrends: bool = False,
    alt: bool = False,
) -> np.ndarray:
    """``[slope, intercept at relative time 0]`` of the display line.

    An unweighted least-squares fit of the coefficients (a missing one counts as
    zero) on relative time, over the real horizons followed by the planted
    reference row(s): under ``esfixedbaseperiod`` a zero at ``esrelativeto`` (and at
    ``esrelativeto - 1`` under ``timetrends``), under the pooled reference a zero
    one period below the earliest horizon.  Under ``altmethod_adversarial`` the fit
    uses the pre-treatment rows only (relative time -1 and earlier).
    """
    y = np.asarray(b, dtype=np.float64).ravel()
    y = np.where(np.isfinite(y), y, 0.0)
    rel = np.asarray(relyr, dtype=np.float64).ravel()
    tvals = rel + min_t + 1
    if esfixedbaseperiod:
        planted = ([esrelativeto + min_t] if timetrends else []) + [esrelativeto + min_t + 1]
    else:
        planted = [float(np.min(rel)) + min_t]
    y = np.append(y, np.zeros(len(planted)))
    tvals = np.append(tvals, np.asarray(planted, dtype=np.float64))
    if alt:
        keep = tvals <= min_t
        y, tvals = y[keep], tvals[keep]
    if y.size == 0:
        raise WooldidError("no observations", rc=2000)
    if y.size == 1:
        raise WooldidError("insufficient observations", rc=2001)
    tbar = tvals.mean()
    dt = tvals - tbar
    sxx = float(dt @ dt)
    slope = float(dt @ (y - y.mean())) / sxx if sxx > 0 else 0.0
    intercept = float(y.mean() - slope * tbar)
    return np.array([slope, intercept + (min_t + 1) * slope])


# ---------------------------------------------------------------------------- pipeline
def screen(run) -> None:
    """Option checks made before estimation starts.

    Refuses ``adversarial`` with ``impvalues``; skips the test, with a caution, when
    the requested window can never support it (no pre- or no post-treatment horizon
    requested, or under ``timetrends`` fewer than three periods in all).  A skipped
    test is switched off for the whole run.
    """
    o = run.o
    if not o.adversarial:
        return
    if o.impvalues:
        raise WooldidError("Error: adversarial is not allowed with impvalues-type inference.", rc=198)
    pre = int(getattr(o, "esprelength_eff", o.esprelength))
    post = int(o.espostlength)
    # subgroups() raises a zero post-treatment window to one unless espostlength(-999) was given
    if o.subgroups and pre > 0 and post == 0 and not getattr(o, "esposttrip", ""):
        post = 1
    if pre <= 0 or post <= 0 or (o.timetrends and pre + post + 1 < 3):
        run.log.caution(_SKIP_WINDOW)
        o.adversarial = False
    run.adversarial_on = bool(o.adversarial)


def gate(run) -> None:
    """Window checks once the realized relative periods are known."""
    o = run.o
    on = bool(o.adversarial)
    if (run.espre + run.espl + 1 < 3 and o.timetrends) or run.espl == 0 or run.espre == 0:
        if on:
            run.log.caution(
                "Caution: adversarial pre-trend testing was skipped due to insufficient event study horizons. "
            )
        on = False
    if on and o.altmethod_adversarial and o.esfixedbaseperiod and o.esrelativeto == -1 and run.espre <= 1:
        run.log.caution("Caution: adversarial pre-trend testing was cancelled due to insufficient event study horizons. ")
        on = False
        run.altmethod_adversarial_on = False
    if on and not o.esfixedbaseperiod:
        run.log.caution("Caution: the adversarial pre-trend test failed: it needs esfixedbaseperiod.")
    run.adversarial_on = on


def _families(run) -> List[Tuple[str, Optional[str], bool]]:
    """``(key, subgroup, continuous)`` for each event-study family, in the order the
    Stata command tests them: the binary families, the continuous-treatment ones,
    then per subgroup the binary families and finally the continuous ones."""
    out: List[Tuple[str, Optional[str], bool]] = []
    for key in ("att", "att_it"):
        if key in run.es:
            out.append((key, None, False))
    for key in ("ame", "ame_it"):
        if key in run.es:
            out.append((key, None, True))
    sgs = list(getattr(run, "sglist", []) or [])
    for sg in sgs:
        for base in ("att", "att_it"):
            if f"{base}_s{sg}" in run.es:
                out.append((f"{base}_s{sg}", str(sg), False))
    for sg in sgs:
        for base in ("ame", "ame_it"):
            if f"{base}_s{sg}" in run.es:
                out.append((f"{base}_s{sg}", str(sg), True))
    return out


def _test_one(run, key: str, sg: Optional[str]) -> str:
    """Run the test on one family: ``ok``, ``nop`` (no p-value) or ``gapskip``."""
    o = run.o
    fam = run.es[key]
    relyr = np.asarray(fam["relyr"], dtype=np.float64)
    npre = int(np.sum(relyr <= -1))
    npost = int(np.sum(relyr >= 0))
    esf = bool(o.esfixedbaseperiod)
    if npre < 1 or (npost < 1 and esf):
        kind = "pre" if npre < 1 else "post"
        if sg is None:
            run.log.caution(f"Caution: adversarial pre-trend testing was cancelled; too few {kind}-treatment coefficients.")
        else:
            run.log.caution(
                f"Caution: the adversarial pre-trend test was skipped for subgroup {sg}: too few {kind}-treatment "
                "coefficients."
            )
        return "gapskip"
    tt = bool(o.timetrends)
    alt = bool(o.altmethod_adversarial) and getattr(run, "altmethod_adversarial_on", True)
    line = display_line(fam["b"], relyr, run.min_t, o.esrelativeto, esf, tt, alt)
    if not esf:
        return "nop"
    V = fam.get("V")
    W, q = (np.nan, None)
    if V is not None:
        W, q = line_statistic(fam["b"], V, relyr, o.esrelativeto, tt, alt)
    p = p_value(W, q, run.df_r) if q is not None else np.nan
    if q is None or not np.isfinite(p):
        if sg is None:
            run.log.caution("Caution: the adversarial pre-trend test failed; its covariance is degenerate.")
        else:
            run.log.caution(f"Caution: the adversarial pre-trend test failed for subgroup {sg}: its covariance is degenerate.")
        return "nop"
    run.adv_results[key] = (p, q, line)
    return "ok"


def compute(run) -> None:
    """Test every event-study family that has not been tested yet.

    A family with fewer than two horizons calls the test off for the whole run, as
    does a family without a pre-treatment (or, under ``esfixedbaseperiod``, a
    post-treatment) coefficient; at a subgroup family either only skips that
    subgroup.  A subgroup family that lost horizons as not estimable (``ndrop`` in
    its record) is skipped and recorded.  In fast mode the checks run and no
    statistic is computed.
    """
    if not hasattr(run, "adv_results"):
        run.adv_results = {}
        run.adv_done = set()
        run.adv_sgskip = []
        run.post_hooks.append(_post)
    o = run.o
    for key, sg, cont in _families(run):
        if key in run.adv_done:
            continue
        run.adv_done.add(key)
        if not getattr(run, "adversarial_on", False):
            continue
        fam = run.es[key]
        nh = len(fam["relyr"])
        if cont and getattr(run, "amescrub", False):
            # the screen that withholds the continuous-treatment variances leaves no test
            if sg is None and nh <= 1:
                run.log.caution("Caution: adversarial pre-trend testing was cancelled: too few event-study coefficients.")
                run.adversarial_on = False
            continue
        if sg is None:
            if nh <= 1:
                run.log.caution("Caution: adversarial pre-trend testing was cancelled: too few event-study coefficients.")
                run.adversarial_on = False
                continue
            if run.fast:
                continue
            if _test_one(run, key, None) == "gapskip":
                run.adversarial_on = False
            continue
        ndrop = int(fam.get("ndrop", 0) or 0)
        if not cont and ndrop > 0:
            run.log.caution(
                f"Caution: the adversarial pre-trend test was skipped for subgroup {sg}: {ndrop} relative period "
                "effect(s) were dropped as not estimable."
            )
            run.adv_sgskip.append(key)
            continue
        if run.fast:
            continue
        if nh >= 2:
            _test_one(run, key, sg)
        else:
            run.log.caution(f"Caution: the adversarial pre-trend test was skipped for subgroup {sg}: too few event-study coefficients.")


def _post(run) -> None:
    """Stored results: ``adversarial_pval_*``, ``adversarial_df_*`` and ``adversarial_line_*``."""
    o = run.o
    e = run.e
    if run.adv_sgskip:
        e.macro("wdid_advsgskip", " ".join(run.adv_sgskip))
    if not getattr(run, "adversarial_on", False):
        return
    keep_line = not (o.bootstrap and not o.boottstat)
    analytic_df = not (o.bootstrap or o.permute)
    for key, (p, q, line) in run.adv_results.items():
        e.scalar(f"adversarial_pval_{key}", p)
        if analytic_df:
            e.scalar(f"adversarial_df_{key}", q)
        if keep_line:
            e.matrix(f"adversarial_line_{key}", line[None, :], rows=["y1"], cols=["slope", "intercept_rt0"])

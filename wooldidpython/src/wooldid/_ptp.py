"""Pre-trend diagnostics of Roth (2022), option ``pretrendtest(numlist)``.

For each event-study family with a covariance (``e(b_es_*)``, ``e(V_es_*)``) the
pre-treatment coefficients ``b`` (covariance ``S``) are read with their distance
from the reference period ``m = relyr - esrelativeto``, and the run reports

* the GLS slope of a linear pre-trend through the reference period,
  ``m'S^-b / m'S^-m``, its standard error ``1/sqrt(m'S^-m)`` and ``level()``
  interval (t critical value on the regression's residual degrees of freedom, a
  normal one without them);
* the joint pre-trend test ``W = b'S^-b`` (F on ``rank(S)`` and the residual
  degrees of freedom, chi-squared without them);
* for each requested power level, the minimum detectable linear trend of two
  5-percent pre-tests: ``mdt_joint`` powers the joint Wald test (noncentral F or
  chi-squared), ``mdt_indiv`` the test that rejects when any pre-period coefficient is
  individually significant under the normal law (an exact rectangle probability of
  the multivariate normal for at most four pre-periods, the root found by the same
  doubling-and-bisection search as the Stata command; Genz's quasi-Monte Carlo method
  above, in :mod:`._ptp_qmc`);
* ``hbar``, the estimand-weighted mean post-treatment relative period over the
  estimation sample, which turns a trend into a bias: ``mdt * (hbar - esrelativeto)``
  (``e(roth_ubias_*)``), and the biases conditional on passing each pre-test (the bias
  columns of ``e(roth_power_*)``, Roth 2022, Prop. 1), which need the covariance of the
  pre-treatment coefficients with the pooled estimate (``e(wdid_ptpcov_*)``);
* the likelihood ratios and Bayes factors at the detectable trends (``e(roth_evid_*)``)
  and the expected event study after passing the individual-coefficient pre-test
  (``e(roth_path_*)``).

``S^-`` is the inverse that sets aside pre-periods whose variance is linearly
dependent on the others (Stata's ``invsym``), so a rank-deficient block is used
at its effective rank; the size and ``mdt_indiv`` are then withheld.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import integrate, optimize, special, stats

from ._core import generalized_inverse_columns
from ._errors import WooldidError
from ._prep import by_sum

__all__ = [
    "screen", "compute", "hbar", "diagnostics", "post_covariances", "rectangle_probability", "noncentrality",
    "truncated_moments", "weight_shares", "expected_path",
]

_TYPES = ("att", "att_it", "ame", "ame_it")


# ---------------------------------------------------------------------------- distributions
def _poisson_mixture(lam: float, term) -> float:
    """``sum_j Poisson(j; lam/2) * term(j)`` summed outward from the mode."""
    half = lam / 2.0
    if half <= 0:
        return float(term(0))
    mode = int(np.floor(half))
    total = 0.0
    j = mode
    logw = -half + j * np.log(half) - special.gammaln(j + 1)
    w = np.exp(logw)
    # upward
    while True:
        t = w * term(j)
        total += t
        j += 1
        w *= half / j
        if w < 1e-18 and j > mode + 5:
            break
    # downward
    j = mode
    w = np.exp(logw)
    while j > 0:
        w *= j / half
        j -= 1
        total += w * term(j)
        if w < 1e-18:
            break
    return float(total)


def _ncf_cdf(x: float, d1: float, d2: float, lam: float) -> float:
    """Noncentral F distribution function."""
    if x <= 0:
        return 0.0
    y = d1 * x / (d1 * x + d2)
    return _poisson_mixture(lam, lambda j: special.betainc(d1 / 2.0 + j, d2 / 2.0, y))


def _ncx2_cdf(x: float, k: float, lam: float) -> float:
    """Noncentral chi-squared distribution function."""
    if x <= 0:
        return 0.0
    return _poisson_mixture(lam, lambda j: special.gammainc(k / 2.0 + j, x / 2.0))


def noncentrality(df1: int, df2: Optional[float], power: float) -> float:
    """The noncentrality at which the 5-percent Wald test on ``df1`` (and ``df2``
    denominator) degrees of freedom has the given power (Stata's ``npnF`` /
    ``npnchi2`` at the 95th percentile of the central law)."""
    target = 1.0 - power
    if df2 is not None:
        crit = float(stats.f.ppf(0.95, df1, df2))

        def f(lam: float) -> float:
            return _ncf_cdf(crit, df1, df2, lam) - target
    else:
        crit = float(stats.chi2.ppf(0.95, df1))

        def f(lam: float) -> float:
            return _ncx2_cdf(crit, df1, lam) - target

    if not (0.0 < target < 0.95):
        return np.nan
    hi = 1.0
    while f(hi) > 0:
        hi *= 2.0
        if hi > 1e7:
            return np.nan
    return float(optimize.brentq(f, 0.0, hi, xtol=1e-15, rtol=1e-15, maxiter=500))


_GL_CACHE: Dict[int, Tuple[np.ndarray, np.ndarray]] = {}


def _gauss_legendre01(n: int) -> Tuple[np.ndarray, np.ndarray]:
    if n not in _GL_CACHE:
        x, w = np.polynomial.legendre.leggauss(n)
        _GL_CACHE[n] = ((x + 1.0) / 2.0, w / 2.0)
    return _GL_CACHE[n]


def _phi_diff(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """``Phi(b) - Phi(a)`` for ``a <= b``, computed in the tail it lies in."""
    upper = a > 0
    return np.where(upper, special.ndtr(-a) - special.ndtr(-b), special.ndtr(b) - special.ndtr(a))


def _bivariate_rectangle(a: np.ndarray, b: np.ndarray, r: float) -> float:
    """``P(a1 < Z1 < b1, a2 < Z2 < b2)`` for standard normals with correlation ``|r| < 1``."""
    s = float(np.sqrt((1.0 - r) * (1.0 + r)))
    lo1, hi1 = max(float(a[0]), -9.0), min(float(b[0]), 9.0)
    if not hi1 > lo1:
        return 0.0

    def inner(x: float) -> float:
        lo2 = (float(a[1]) - r * x) / s
        hi2 = (float(b[1]) - r * x) / s
        return float(np.exp(-0.5 * x * x) / np.sqrt(2.0 * np.pi) * _phi_diff(np.array([lo2]), np.array([hi2]))[0])

    # the conditional interval's edges cross the bulk of the density where r x = a2 or b2,
    # over a width of order s: split there, and at a few multiples of s either side
    breaks = set()
    if r != 0:
        for edge in (float(a[1]), float(b[1])):
            for step in (0.0, -1.0, 1.0, -4.0, 4.0, -16.0, 16.0):
                breaks.add(edge / r + step * s / abs(r))
    breaks = sorted(v for v in breaks if lo1 < v < hi1)
    value, _ = integrate.quad(inner, lo1, hi1, points=breaks or None, epsabs=1e-15, epsrel=1e-13, limit=400)
    return float(value)


def rectangle_probability(
    lower: Sequence[float], upper: Sequence[float], mean: Sequence[float], cov: np.ndarray, npts: int = 48
) -> float:
    """``P(lower < X < upper)`` for ``X ~ N(mean, cov)``, dimensions 1 to 4.

    The probability is written as a nested integral by conditioning on one
    standardized coordinate at a time (the Cholesky factor of the correlation
    matrix): the innermost integral is done in closed form and each outer one by
    Gauss-Legendre quadrature of the normal density over that coordinate's
    conditional interval (clipped to [-9, 9]), where the integrand is smooth.  For
    a well-conditioned covariance the result does not move by more than 1e-15
    with the number of nodes or the order of the coordinates; Stata's
    ``mvnormalcvqp(..., 1000)`` carries a quadrature error of its own in four
    dimensions (4e-11 to 4e-9 measured), which is the size of the difference.

    In two dimensions (Stata: ``binormal()``) the single outer integral is done by
    adaptive quadrature split where the conditional interval's edges cross, which
    stays exact as the correlation approaches plus or minus one; a correlation of
    exactly one is the probability of the intersection of the two intervals, and one
    beyond it (rounding) has no value.  Singular covariances in three or four
    dimensions follow what Stata returns for them: an exactly singular correlation
    matrix (a zero pivot of its Cholesky factor) gives 0, and one that is singular
    up to rounding (a pivot below 1e-12, of either sign) has no value (nan).
    Stata's own outcome in that last case is decided by the last bits of the
    covariance, so it cannot be matched in every case.
    """
    lo = np.asarray(lower, dtype=np.float64)
    hi = np.asarray(upper, dtype=np.float64)
    mu = np.asarray(mean, dtype=np.float64)
    S = np.asarray(cov, dtype=np.float64)
    k = lo.size
    sd = np.sqrt(np.diag(S))
    a = (lo - mu) / sd
    b = (hi - mu) / sd
    if k == 1:
        return float(_phi_diff(a, b)[0])
    R = S / np.outer(sd, sd)
    if k == 2 and abs(R[0, 1]) > 1.0:
        return np.nan
    if k == 2 and abs(R[0, 1]) == 1.0:
        # X2 = +/- X1: the probability of the intersection of the two intervals
        if R[0, 1] > 0:
            lo1, hi1 = max(a[0], a[1]), min(b[0], b[1])
        else:
            lo1, hi1 = max(a[0], -b[1]), min(b[0], -a[1])
        return float(_phi_diff(np.array([lo1]), np.array([hi1]))[0]) if hi1 > lo1 else 0.0
    if k == 2:
        return _bivariate_rectangle(a, b, float(R[0, 1]))
    C = np.zeros((k, k))
    for d in range(k):
        pivot = R[d, d] - float(C[d, :d] @ C[d, :d])
        if pivot == 0.0:
            return 0.0
        if pivot < 1e-12:
            return np.nan
        C[d, d] = np.sqrt(pivot)
        for r in range(d + 1, k):
            C[r, d] = (R[r, d] - float(C[r, :d] @ C[d, :d])) / C[d, d]
    u, w = _gauss_legendre01(npts)
    dens = 1.0 / np.sqrt(2.0 * np.pi)
    # quadrature points and weights over the outer k-1 coordinates, one dimension at a time
    prob = np.ones(1)
    ys: List[np.ndarray] = []
    for d in range(k):
        shift = np.zeros_like(prob)
        for e in range(d):
            shift = shift + C[d, e] * ys[e]
        lo_d = (a[d] - shift) / C[d, d]
        hi_d = (b[d] - shift) / C[d, d]
        if d == k - 1:
            return float(np.sum(prob * _phi_diff(lo_d, hi_d)))
        left = np.clip(lo_d, -9.0, 9.0)
        span = np.clip(hi_d, -9.0, 9.0) - left
        z = left[:, None] + span[:, None] * u[None, :]
        weight = span[:, None] * w[None, :] * dens * np.exp(-0.5 * z * z)
        prob = (prob[:, None] * weight).ravel()
        ys = [np.repeat(y, npts) for y in ys] + [z.ravel()]
    return float(np.sum(prob))


# ---------------------------------------------------------------------------- truncated moments
def _normal_density(x: float, mean: float, sd: float) -> float:
    z = (x - mean) / sd
    return float(np.exp(-0.5 * z * z) / (np.sqrt(2.0 * np.pi) * sd))


def truncated_moments(cov: np.ndarray, mean: Sequence[float], lower: Sequence[float],
                      upper: Sequence[float]) -> np.ndarray:
    """``P(lower <= b <= upper)`` and ``E[b | lower <= b <= upper]`` for ``b ~ N(mean, cov)``,
    up to four coordinates, by Tallis' (1961) formula (Stata's ``wooldid_ptptal``).

    ``E[b - mean | box] = cov q / P``, where ``q_i`` is ``F_i(lower_i) - F_i(upper_i)`` and
    ``F_i(x)`` the normal density of ``b_i`` at ``x`` times the probability that the other
    coordinates lie in their box given ``b_i = x``. Returns ``(P, E[b | box])``, 1 + k values.
    """
    S = np.asarray(cov, dtype=np.float64)
    mu = np.asarray(mean, dtype=np.float64)
    lo = np.asarray(lower, dtype=np.float64)
    hi = np.asarray(upper, dtype=np.float64)
    k = mu.size
    P = rectangle_probability(lo, hi, mu, S)
    q = np.zeros(k)
    for i in range(k):
        s = float(np.sqrt(S[i, i]))
        if k == 1:
            q[i] = _normal_density(lo[i], mu[i], s) - _normal_density(hi[i], mu[i], s)
            continue
        o = np.array([j for j in range(k) if j != i])
        cS = S[np.ix_(o, o)] - np.outer(S[o, i], S[i, o]) / S[i, i]
        cS = (cS + cS.T) / 2.0
        b = S[o, i] / S[i, i]
        q[i] = (_normal_density(lo[i], mu[i], s) * rectangle_probability(lo[o], hi[o], mu[o] + b * (lo[i] - mu[i]), cS)
                - _normal_density(hi[i], mu[i], s) * rectangle_probability(lo[o], hi[o], mu[o] + b * (hi[i] - mu[i]), cS))
    with np.errstate(divide="ignore", invalid="ignore"):
        out = np.concatenate([[P], mu + (S @ q) / P])
    out[~np.isfinite(out)] = np.nan
    return out


# ---------------------------------------------------------------------------- pipeline
def screen(run) -> None:
    """The option checks of ``pretrendtest()`` (Stata's ``wooldid_ptpcheck``), in its order."""
    o = run.o
    if not o.pretrendpower:
        return
    current = getattr(o, "current_syntax", False)
    name = "pretrendtest" if current else "pretrendpower"
    if o.impvalues:
        raise WooldidError(f"Error: {name}() is not compatible with impvalues.", rc=198)
    if current:
        # timetrends absorbs a linear trend in each cohort's path, so the trends the
        # diagnostics hypothesize cannot appear in the coefficients they read
        if o.timetrends:
            raise WooldidError("Error: pretrendtest() is not compatible with timetrends.", rc=198)
        # the families tested are those of att and att_it (ame and ame_it under contreat())
        if not (o.att or o.att_it) and (o.att_i or o.att_itime):
            raise WooldidError("Error: pretrendtest() requires att or att_it.", rc=198)
    if not o.esfixedbaseperiod:
        raise WooldidError(f"Error: {name}() requires esfixedbaseperiod.", rc=198)
    if o.esprelength <= 0:
        raise WooldidError(f"Error: {name}() requires esprelength() of at least 1.", rc=198)
    for lev in o.pretrendpower:
        if 0 < lev < 1:
            raise WooldidError(
                f"Error: {name}() takes power levels in percent terms (for example 80, not .8).", rc=198
            )
        if lev != int(lev) or lev <= 5 or lev >= 100:
            raise WooldidError(f"Error: {name}() power levels must be integers in (5,100).", rc=198)


def _post_rows(run) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The post-treatment rows of the estimation sample, their relative period and their
    weights under the att weighting and under the att_it weighting (each observation's
    weight divided by its cohort-by-period weight total, without the custom multiplier)."""
    o = run.o
    es = run.esamp
    w = np.asarray(run.w, dtype=np.float64)
    wa = w * (run.var(o.customweightmultiplier) if getattr(o, "customweightmultiplier", "") else 1.0)
    wa = np.broadcast_to(wa, (run.n,)).astype(np.float64)
    with np.errstate(invalid="ignore"):
        rely = run.t - run.ttre
        post = es & ~np.isnan(run.ttre) & (rely >= 0) & ~np.isnan(rely)
    wpit = by_sum(np.where(es, w, 0.0), [run.i, run.t], np.ones(run.n, dtype=bool))
    with np.errstate(divide="ignore", invalid="ignore"):
        wit = wa / wpit
    wit = np.where(np.isfinite(wit), wit, 0.0)
    return post, rely, wa, wit


def _ratio(post: np.ndarray, rely: np.ndarray, weight: np.ndarray) -> float:
    den = float(np.sum(weight[post]))
    if not (den > 0 and np.isfinite(den)):
        return np.nan
    return float(np.sum(weight[post] * rely[post])) / den


def hbar(run) -> Tuple[float, float]:
    """The weighted mean post-treatment relative period of the estimation sample,
    under the att weights and under the att_it weights (each observation's weight
    divided by its cohort-by-period weight total, without the custom multiplier)."""
    post, rely, wa, wit = _post_rows(run)
    return _ratio(post, rely, wa), _ratio(post, rely, wit)


def weight_shares(rely: np.ndarray, weight: np.ndarray, post: np.ndarray) -> Optional[np.ndarray]:
    """The post rows' weight shares by relative period (Stata's ``wooldid_ptplsh``): one row
    (relative period, share) per period whose rows carry nonzero weight, in ascending order.
    None when a value is missing or not an integer, when the periods span more than 10,000,
    when there are no rows, or when the weights do not sum to a positive number."""
    x = rely[post]
    w = weight[post]
    if x.size == 0 or np.isnan(x).any() or np.isnan(w).any():
        return None
    if np.any(x != np.round(x)):
        return None
    lo, hi = float(x.min()), float(x.max())
    if hi - lo > 10000:
        return None
    sums = np.bincount((x - lo).astype(np.int64), weights=w, minlength=int(hi - lo) + 1)
    keep = sums != 0
    values = lo + np.flatnonzero(keep).astype(np.float64)
    sums = sums[keep]
    tot = float(np.sum(sums))
    if sums.size == 0 or not (tot > 0 and np.isfinite(tot)):
        return None
    return np.column_stack([values, sums / tot])


def compute(run) -> None:
    """Compute and store the diagnostics after the results are posted.

    Under ``bootstrap()`` only the two ``hbar`` values are stored (hidden
    ``wdid_ptphbar_att``/``wdid_ptphbar_it``); the diagnostics themselves are then
    computed by :func:`diagnostics` once the bootstrap covariance is in ``e()``.
    Otherwise the covariance of each family's pre-treatment coefficients with its pooled
    estimate is posted first (:func:`post_covariances`), and the post rows' weight shares
    by relative period are handed to the diagnostics.
    """
    post, rely, wa, wit = _post_rows(run)
    run.e.scalar("wdid_ptphbar_att", _ratio(post, rely, wa))
    run.e.scalar("wdid_ptphbar_it", _ratio(post, rely, wit))
    if run.o.bootstrap:
        return
    shares = None
    if getattr(run.o, "current_syntax", False):
        post_covariances(run)
        shares = {"att": weight_shares(rely, wa, post), "it": weight_shares(rely, wit, post)}
    diagnostics(run, shares)


def _levels(values: Sequence[float]) -> List[int]:
    out: List[int] = []
    for v in values:
        iv = int(v)
        if iv not in out:
            out.append(iv)
    return out


# the pooled estimate of each family: the estimand whose weights it carries and the design
# derivative it averages (the treatment switch, or the dose derivative under contreat())
_POOLED = {"att": ("att", "D_tf"), "att_it": ("att_it", "D_tf"), "ame": ("att", "D_ct"), "ame_it": ("att_it", "D_ct")}


def post_covariances(run) -> None:
    """Post ``e(wdid_ptpcov_<family>)`` (Stata's ``wooldid_ptpcv``): the covariance, under the
    regression's ``e(V)``, of the family's pre-treatment event-study coefficients with its
    pooled estimate, a 1 x k row under the pre-treatment labels.

    Both are linear combinations of the coefficients, the event study's rows ``C`` and the
    pooled estimate's ``c``, so the covariance is ``C_pre V c``. It is posted when the run
    estimates the family's pooled estimate with the event study (the att_it family needs
    att_it itself, not att_i or att_itime), when the pooled variance is positive, and when
    the coefficients and their covariance block reproduce ``e(b_es_*)`` and ``e(V_es_*)`` and
    the estimate and its standard error the ``main:<family>`` row of ``e(wdidmainresults)``,
    to 1e-8 of the standard errors. Not under bootstrap(), in replications or without
    standard errors.
    """
    o = run.o
    e = run.e
    if o.bootstrap or run.repmode or run.fast or o.impvalues or run.V is None:
        return
    V = np.asarray(run.V, dtype=np.float64)
    if not np.all(np.isfinite(V)):
        return
    mr = e.matrices.get("wdidmainresults")
    for fam, (item, dname) in _POOLED.items():
        if item not in run.items:
            continue
        es = run.es.get(fam)
        D = getattr(run, dname, None)
        if es is None or es.get("C") is None or D is None:
            continue
        names = [str(x) for x in es["names"]]
        pre = [j for j, lb in enumerate(names) if lb[:3] == "pre"]
        if not pre:
            continue
        c = run.combo(D, run.wts[item], run.m_post)
        if c is None:
            continue
        var_pool = float(c @ V @ c)
        if not (var_pool > 0 and np.isfinite(var_pool)):
            continue
        C = np.asarray(es["C"], dtype=np.float64)
        if not np.all(np.isfinite(C)):
            continue
        bname, vname = f"b_es_{fam}", f"V_es_{fam}"
        if mr is None or bname not in e.matrices or vname not in e.matrices:
            continue
        row = f"main:{fam}"
        if row not in mr.index:
            continue
        labels = [str(x) for x in e.matrices[bname].columns]
        bes = e.matrices[bname].to_numpy(dtype=np.float64).ravel()
        Ves = e.matrices[vname].to_numpy(dtype=np.float64)
        idx = []
        for j in pre:
            hits = [h for h, lb in enumerate(labels) if lb == names[j]]
            if len(hits) != 1:
                break
            idx.append(hits[0])
        if len(idx) != len(pre) or Ves.shape != (len(labels), len(labels)) or bes.size != len(labels):
            continue
        with np.errstate(invalid="ignore"):
            sd = np.sqrt(np.diag(Ves)[idx])
        Cp = C[pre]
        b_kept = Cp @ run.b
        S_kept = Cp @ V @ Cp.T
        if np.isnan(sd).any() or np.isnan(bes[idx]).any() or np.isnan(b_kept).any():
            continue
        if np.any(np.abs(b_kept - bes[idx]) > 1e-8 * sd):
            continue
        if np.any(np.abs(S_kept - Ves[np.ix_(idx, idx)]) > 1e-8 * np.outer(sd, sd)):
            continue
        est, se = float(mr.loc[row].iloc[0]), float(mr.loc[row].iloc[1])
        if not (np.isfinite(est) and np.isfinite(se) and se > 0):
            continue
        if abs(float(c @ run.b) - est) > 1e-8 * se or abs(np.sqrt(var_pool) - se) > 1e-8 * se:
            continue
        e.matrix(f"wdid_ptpcov_{fam}", (Cp @ V @ c)[None, :], rows=["r1"], cols=[names[j] for j in pre])


def _full_covariance(b: np.ndarray, V: np.ndarray, labels: List[str], shares: np.ndarray,
                     est_se: Tuple[float, float]) -> Optional[np.ndarray]:
    """``V[pre, post] l`` (Stata's ``wooldid_ptpfull``) when the event study's post
    coefficients cover every relative period in ``shares`` (relative period, weight share),
    ``l`` the shares placed on the post coefficients; only when ``l'b_post`` and
    ``sqrt(l'V l)`` reproduce the reported estimate and standard error to 1e-8 of the
    standard error, so that the pooled estimate is that combination of the coefficients."""
    pre = [j for j, lb in enumerate(labels) if lb[:3] == "pre"]
    post = [j for j, lb in enumerate(labels) if lb[:4] == "post"]
    if not pre or not post or shares is None or shares.shape[0] == 0:
        return None
    est, se = est_se
    if not (np.isfinite(est) and np.isfinite(se) and se > 0):
        return None
    relp = np.array([float(labels[j][4:]) for j in post])
    l = np.zeros(len(post))
    for value, share in shares:
        hits = np.flatnonzero(relp == value)
        if hits.size != 1:
            return None
        l[hits[0]] = share
    a = float(b[post] @ l)
    s = float(np.sqrt(l @ V[np.ix_(post, post)] @ l))
    if abs(a - est) > 1e-8 * se or abs(s - se) > 1e-8 * se:
        return None
    return V[np.ix_(pre, post)] @ l


def expected_path(b: np.ndarray, V: np.ndarray, labels: List[str], ref: float, ci: np.ndarray,
                  g: np.ndarray, mom: np.ndarray, Si: np.ndarray, levels: List[int]) -> pd.DataFrame:
    """The expected event study after passing the individual-coefficient pre-test (Stata's
    ``wooldid_ptppath``; pretrends' meanAfterPretesting).

    Rows: the event-study coefficients in their order, with the reference period's row (all
    zeros but its relative period) placed before the first coefficient above it. Columns:
    relyr, estimate, lb, ub (``ci``), then for each level the trend at its mdt_indiv ``g``,
    ``g (relyr - ref)``, and the expected coefficient among the draws that pass under a
    true path equal to that trend and no effect, ``g m_j + V[j, pre] S^-1 (E[b_pre | pass] -
    g m_pre)`` (Roth 2022, Prop. 1), a pre row being its own truncated mean. Missing where
    ``g``, or the truncated mean, is.
    """
    K = len(labels)
    rel = np.array([-float(lb[3:]) if lb[:3] == "pre" else float(lb[4:]) for lb in labels])
    pre = [j for j, lb in enumerate(labels) if lb[:3] == "pre"]
    k = len(pre)
    above = np.flatnonzero(rel > ref)
    ir = int(above[0]) if above.size else K
    rr = np.arange(K) + (np.arange(K) >= ir)
    out = np.full((K + 1, 4 + 2 * len(levels)), np.nan)
    out[rr, 0] = rel
    out[rr, 1] = b
    out[rr, 2] = ci[0]
    out[rr, 3] = ci[1]
    out[ir, :4] = (ref, 0.0, 0.0, 0.0)
    m = rel - ref
    for l in range(len(levels)):
        c = 4 + 2 * l
        if not np.isfinite(g[l]):
            continue
        out[rr, c] = g[l] * m
        out[ir, c] = 0.0
        tm = mom[l, 1:1 + k]
        if np.isnan(tm).any():
            continue
        d = tm - g[l] * m[pre]
        a = g[l] * m + V[:, pre] @ Si @ d
        a[pre] = tm
        out[rr, c + 1] = a
        out[ir, c + 1] = 0.0
    names = [""] * (K + 1)
    for j, r in enumerate(rr):
        names[r] = labels[j]
    names[ir] = f"pre{_number_text(-ref)}" if ref < 0 else f"post{_number_text(ref)}"
    cols = ["relyr", "estimate", "lb", "ub"]
    for lev in levels:
        cols += [f"trend_p{lev}", f"after_p{lev}"]
    return pd.DataFrame(out, index=names, columns=cols)


def _number_text(x: float) -> str:
    """A relative period as Stata's strofreal() writes it."""
    return str(int(x)) if float(x) == int(x) else repr(float(x))


def _ci_columns(mr: Optional[pd.DataFrame]) -> Tuple[Optional[str], Optional[str]]:
    """The first lb and ub columns of the results matrix that are not the band's (``_sb``)."""
    lbc = ubc = None
    if mr is None:
        return None, None
    for col in map(str, mr.columns):
        if col[:2] == "lb" and col[-3:] != "_sb" and lbc is None:
            lbc = col
        if col[:2] == "ub" and col[-3:] != "_sb" and ubc is None:
            ubc = col
    return lbc, ubc


def _pre_covariance(run, ty: str, labels: List[str], pre: List[int], b: np.ndarray, Vfull: np.ndarray,
                    shares) -> Tuple[str, Optional[np.ndarray]]:
    """``v = Cov(b_pre, the family's pooled estimate)`` and where it came from: ``boot`` (the
    bootstrap ``e(V)``, its ``main_<family>`` row against the ``ES_<family>_pre*`` columns),
    ``cov`` (``e(wdid_ptpcov_<family>)``, read by column name), ``full`` (the event study
    covers every post relative period: :func:`_full_covariance`) or ``none``."""
    e = run.e
    if e.macros.get("boot_method", ""):
        EV = e.matrices.get("V")
        main = f"main_{ty}"
        if EV is None or main not in EV.columns:
            return "none", None
        cols = [str(c) for c in EV.columns]
        ia = cols.index(main)
        diag = float(EV.iat[ia, ia])
        if not (diag > 0 and np.isfinite(diag)):
            return "none", None
        v = np.full(len(pre), np.nan)
        for r, j in enumerate(pre):
            name = f"ES_{ty}_{labels[j]}"
            if name not in cols:
                return "none", None
            v[r] = float(EV.iat[cols.index(name), ia])
        return ("boot", v) if np.all(np.isfinite(v)) else ("none", None)
    cov = e.matrices.get(f"wdid_ptpcov_{ty}")
    if cov is not None and cov.shape[0] == 1:
        cols = [str(c) for c in cov.columns]
        v = np.full(len(pre), np.nan)
        ok = True
        for r, j in enumerate(pre):
            if labels[j] not in cols:
                ok = False
                break
            v[r] = float(cov.iat[0, cols.index(labels[j])])
        if ok and np.all(np.isfinite(v)):
            return "cov", v
    mr = e.matrices.get("wdidmainresults")
    row = f"main:{ty}"
    L = None if shares is None else shares["it" if ty in ("att_it", "ame_it") else "att"]
    if L is None or mr is None or row not in mr.index:
        return "none", None
    v = _full_covariance(b, Vfull, labels, L, (float(mr.loc[row].iloc[0]), float(mr.loc[row].iloc[1])))
    return ("full", v) if v is not None else ("none", None)


def diagnostics(run, shares=None) -> None:
    """The diagnostics for every family in ``e()``, read from ``e(b_es_*)``/``e(V_es_*)``
    (Stata's ``wooldid_ptprun`` after its data block).

    ``shares`` holds the post rows' weight shares by relative period (``"att"`` and ``"it"``,
    from :func:`weight_shares`), which the analytic run hands over for the ``full`` covariance;
    the bootstrap pass has none.
    """
    o = run.o
    e = run.e
    log = run.log
    current = getattr(o, "current_syntax", False)
    ref = float(o.esrelativeto)
    dfr = run.df_r
    if e.macros.get("boot_method", ""):
        # after the bootstrap rewiring: e(df_r) is the bootdf() reference distribution's
        # (missing for the normal), which the command hands the diagnostic
        dfr = e.scalars.get("df_r", np.nan)
    dfok = dfr is not None and np.isfinite(dfr) and dfr > 0
    level = float(run.level)
    alpha = (100.0 - level) / 200.0
    crit = float(stats.t.isf(alpha, dfr)) if dfok else float(stats.norm.ppf(1.0 - alpha))
    niscrit = float(stats.norm.ppf(1.0 - (100.0 - 95.0) / 200.0))
    levels = _levels(o.pretrendpower)
    h_att = e.scalars.get("wdid_ptphbar_att", np.nan)
    h_it = e.scalars.get("wdid_ptphbar_it", np.nan)
    # a family is diagnosed only when the run requests its pooled estimate (its main:<family>
    # row); a run with no results matrix diagnoses every family
    mr = e.matrices.get("wdidmainresults")
    requested = None if (not current or mr is None) else {str(r) for r in mr.index}
    skips: List[str] = []
    any_done = False
    for ty in _TYPES:
        if requested is not None and f"main:{ty}" not in requested:
            continue
        bname, vname = f"b_es_{ty}", f"V_es_{ty}"
        if bname not in e.matrices:
            continue
        if e.macros.get("boot_method", ""):
            failed = e.macros.get("boot_ves_failed", "").split()
            if vname not in e.matrices or ty in failed:
                skips.append(f"{ty}:bootv")
                log.caution(
                    f"Caution: the bootstrap event-study covariance is unavailable for {ty}; pretrendpower() "
                    f"skipped for {ty}."
                )
                continue
        if vname not in e.matrices:
            continue
        bmat = e.matrices[bname]
        labels = [str(c) for c in bmat.columns]
        bvec = bmat.to_numpy(dtype=np.float64).ravel()
        Vfull = e.matrices[vname].to_numpy(dtype=np.float64)
        pre = [j for j, lb in enumerate(labels) if lb[:3] == "pre"]
        k = len(pre)
        if k == 0:
            skips.append(f"{ty}:nopre")
            log.caution(f"Caution: pretrendpower() skipped for {ty}, for want of pre-treatment coefficients.")
            continue
        m = np.array([-float(labels[j][3:]) - ref for j in pre])
        bp = bvec[pre]
        S = Vfull[np.ix_(pre, pre)]
        bad = (not np.all(np.isfinite(bp))) or (not np.all(np.isfinite(S))) or np.any(np.diag(S) <= 0)
        c2 = np.nan
        kept: List[int] = []
        if not bad:
            S = (S + S.T) / 2.0
            kept = generalized_inverse_columns(S)
            keff = len(kept)
            if keff <= 0:
                bad = True
            else:
                Sk_inv = np.linalg.inv(S[np.ix_(kept, kept)])
                mk, bk = m[kept], bp[kept]
                c2 = float(mk @ Sk_inv @ mk)
                if not (np.isfinite(c2) and c2 > 0):
                    bad = True
        if bad:
            skips.append(f"{ty}:bad")
            log.caution(
                f"Caution: pretrendpower() skipped for {ty} - pre-treatment variance-covariance block contains "
                "missing or problematic values."
            )
            continue
        if keff < k:
            log.caution(
                f"Caution: the {ty} pre-period variance-covariance block is rank-deficient (rank {keff} of {k}), "
                f"so the slope, its CI, the joint test and the detectable-trend columns use only {keff} of the "
                "pre-period coefficients."
            )
        slope = float(mk @ Sk_inv @ bk) / c2
        se = 1.0 / np.sqrt(c2)
        ll, ul = slope - crit * se, slope + crit * se
        W = float(bk @ Sk_inv @ bk)
        prep = float(stats.f.sf(W / keff, keff, dfr)) if dfok else float(stats.chi2.sf(W, keff))
        hb = h_it if ty in ("att_it", "ame_it") else h_att

        # the size and mdt_indiv are withheld on a rank-deficient block (current interface)
        full = keff == k or not current
        why = "" if full else "sing"
        sd = np.sqrt(np.diag(S))
        nisok = k <= 4 and full
        nissize = np.nan
        qmc = None
        qmom = None
        if k > 4 and current and full:
            from ._ptp_qmc import analyse

            qmc, why, qmom = analyse(S, m, niscrit, se, levels, moments=True)
            nissize = qmc[0]
        qok = qmc is not None and np.isfinite(qmc[0])

        def power(g: float) -> float:
            return 1.0 - rectangle_probability(-niscrit * sd, niscrit * sd, g * m, S)

        if nisok:
            nissize = power(0.0)
            if not np.isfinite(nissize):
                nisok = False

        table = np.full((len(levels), 5), np.nan)
        for r, lev in enumerate(levels):
            table[r, 0] = lev
            lam = noncentrality(keff, dfr if dfok else None, lev / 100.0)
            if np.isfinite(lam):
                table[r, 1] = np.sqrt(lam / c2)
                if np.isfinite(hb):
                    table[r, 3] = np.sqrt(lam / c2) * (hb - ref)
            if not nisok:
                if qok:
                    table[r, 2] = qmc[r + 1]
                    if np.isfinite(qmc[r + 1]) and np.isfinite(hb):
                        table[r, 4] = qmc[r + 1] * (hb - ref)
                continue
            target = lev / 100.0
            if target <= nissize:
                table[r, 2] = 0.0
                if np.isfinite(hb):
                    table[r, 4] = 0.0
                continue
            # a probability with no value compares as Stata's missing: never below the target
            glo, ghi = 0.0, 8.0 * se
            it, pw = 0, 0.0
            while pw < target and it < 60:
                ghi = 2.0 * ghi
                pw = power(ghi)
                it += 1
            for _ in range(80):
                gmid = (glo + ghi) / 2.0
                if power(gmid) < target:
                    glo = gmid
                else:
                    ghi = gmid
            gn = (glo + ghi) / 2.0
            val = power(gn)
            if np.isfinite(val) and abs(val - target) < 1e-4:
                table[r, 2] = gn
                if np.isfinite(hb):
                    table[r, 4] = gn * (hb - ref)

        any_done = True
        rows = [f"p{lev}" for lev in levels]
        if current:
            Si = np.zeros((k, k))
            Si[np.ix_(kept, kept)] = Sk_inv
            extra = _conditional_results(
                run, ty, labels, pre, bvec, Vfull, S, Si, m, sd, table, levels, keff, c2, dfr if dfok else None,
                slope, se, niscrit, nisok, nissize, qok, qmc, qmom, shares,
            )
            e.matrix(f"roth_power_{ty}", table, rows=rows,
                     cols=["power", "mdt_joint", "mdt_indiv", "bias_joint", "bias_indiv"])
            e.matrix(f"roth_ubias_{ty}", extra["ubias"], rows=rows, cols=["bias_joint", "bias_indiv"])
            e.matrix(f"roth_evid_{ty}", extra["evid"], rows=rows, cols=["lr_joint", "lr_indiv", "bf_joint", "bf_indiv"])
            if extra["path"] is not None:
                e.matrix(f"roth_path_{ty}", extra["path"])
            e.macro(f"wdid_ptpvsrc_{ty}", extra["vsrc"])
        else:
            e.matrix(f"roth_power_{ty}", table, rows=rows, cols=["power", "mdt_wald", "mdt_nis", "bias_wald", "bias_nis"])
        e.scalar(f"roth_slope_{ty}", slope)
        e.scalar(f"roth_slope_se_{ty}", se)
        e.scalar(f"roth_slope_ll_{ty}", ll)
        e.scalar(f"roth_slope_ul_{ty}", ul)
        e.scalar(f"roth_prep_{ty}", prep)
        e.scalar(f"roth_hbar_{ty}", hb)
        e.scalar(f"roth_npre_{ty}", k)
        e.scalar(f"roth_keff_{ty}", keff)
        if nisok or qok:
            e.scalar(f"roth_nissize_{ty}", nissize)
        if current and why:
            e.macro(f"wdid_ptpwhy_{ty}", why)
        e.scalar(f"roth_W_{ty}", W)
    if not any_done and (requested is None or any(f"main:{t}" in requested for t in _TYPES)):
        log.caution(
            "Caution: pretrendpower() was skipped for want of event study coefficients with valid "
            "variance-covariance matrix information."
        )
    e.scalar("roth_ok", 1)
    if current and skips:
        e.macro("wdid_ptpskip", " ".join(skips))


def _conditional_results(run, ty, labels, pre, bvec, Vfull, S, Si, m, sd, table, levels, keff, c2, dfr,
                         slope, se, niscrit, nisok, nissize, qok, qmc, qmom, shares) -> dict:
    """The pre-tests' conditional results for one family, written into ``table`` (whose two
    bias columns become the biases conditional on passing the pre-test) and returned:
    ``ubias`` (the unconditional biases), ``evid`` (likelihood ratios and Bayes factors),
    ``path`` (the expected event study after pre-testing, or None) and ``vsrc`` (where the
    covariance of the pre-treatment coefficients with the pooled estimate came from)."""
    e = run.e
    k = len(pre)
    nlev = len(levels)
    ref = float(run.o.esrelativeto)
    # the pre-tests' conditional moments at each level's detectable trends. mom: P(pass the
    # individual-coefficient pre-test) at mdt_indiv, then E[b_pre | pass]. momj, for the joint
    # test at mdt_joint: R, with E[b_pre | pass] = mdt_joint m R under the normal law (the
    # ratio of the noncentral chi-squared probabilities on keff + 2 and keff degrees of
    # freedom below the test's threshold on W), then P(pass) at mdt_joint and at no trend
    # under the law the joint power uses
    mom = np.full((nlev, 1 + k), np.nan)
    momj = np.full((nlev, 3), np.nan)
    if dfr is not None:
        fcrit = float(stats.f.ppf(0.95, keff, dfr))
        cj = keff * fcrit
    else:
        ccrit = float(stats.chi2.ppf(0.95, keff))
        cj = ccrit
    for r in range(nlev):
        gj = table[r, 1]
        if np.isfinite(gj):
            lamj = gj ** 2 * c2
            momj[r, 0] = _ncx2_cdf(cj, keff + 2, lamj) / _ncx2_cdf(cj, keff, lamj)
            if dfr is not None:
                momj[r, 1] = _ncf_cdf(fcrit, keff, dfr, lamj)
                momj[r, 2] = float(stats.f.cdf(fcrit, keff, dfr))
            else:
                momj[r, 1] = _ncx2_cdf(ccrit, keff, lamj)
                momj[r, 2] = float(stats.chi2.cdf(ccrit, keff))
        g = table[r, 2]
        if not np.isfinite(g):
            continue
        if g == 0:
            mom[r, 0] = 1.0 - (nissize if nisok else qmc[0])
            mom[r, 1:] = 0.0
        elif nisok:
            mom[r] = truncated_moments(S, g * m, -niscrit * sd, niscrit * sd)
        elif qok and qmom is not None:
            mom[r, 0] = qmom[r, 0]
            mom[r, 1:] = qmom[r, 2:2 + k]

    vsrc, v = _pre_covariance(run, ty, labels, pre, bvec, Vfull, shares)

    # the two bias columns conditional on passing (Roth 2022, Prop. 1): individual test,
    # g (hbar - ref) + v'S^-1 (E[b_pre | pass] - g m), 0 at g = 0 for any v; joint test,
    # where E[b_pre | pass] = g m R, g (hbar - ref) + g (R - 1) v'S^-1 m
    ubias = table[:, 3:5].copy()
    table[:, 3:5] = np.nan
    vsim = float(v @ Si @ m) if v is not None else np.nan
    for r in range(nlev):
        if v is not None and np.isfinite(ubias[r, 0]) and np.isfinite(momj[r, 0]):
            table[r, 3] = ubias[r, 0] + table[r, 1] * (momj[r, 0] - 1.0) * vsim
        if np.isfinite(ubias[r, 1]):
            if table[r, 2] == 0:
                table[r, 4] = 0.0
            elif v is not None and np.all(np.isfinite(mom[r, 1:])):
                table[r, 4] = ubias[r, 1] + float(v @ Si @ (mom[r, 1:] - table[r, 2] * m))

    # likelihood ratios at the detectable trends, phi(b_pre; g m, S) / phi(b_pre; 0, S) =
    # exp(g (slope - g/2) / se^2), and Bayes factors P(pass | g) / P(pass | 0)
    evid = np.full((nlev, 4), np.nan)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        for r in range(nlev):
            gj, gi = table[r, 1], table[r, 2]
            if np.isfinite(gj):
                evid[r, 0] = np.exp(gj * (slope - gj / 2.0) / se ** 2)
                evid[r, 2] = momj[r, 1] / momj[r, 2]
            if np.isfinite(gi):
                evid[r, 1] = np.exp(gi * (slope - gi / 2.0) / se ** 2)
                if gi == 0:
                    evid[r, 3] = 1.0
                elif nisok:
                    evid[r, 3] = mom[r, 0] / (1.0 - nissize)
                elif qok:
                    evid[r, 3] = mom[r, 0] / (1.0 - qmc[0])
    evid[~np.isfinite(evid)] = np.nan

    path = None
    if np.isfinite(table[:, 2]).any():
        mr = e.matrices.get("wdidmainresults")
        lbc, ubc = _ci_columns(mr)
        ci = np.full((2, len(labels)), np.nan)
        if mr is not None and lbc is not None and ubc is not None:
            for j, lb in enumerate(labels):
                row = f"ES_{ty}:{lb}"
                if row in mr.index:
                    ci[0, j] = float(mr.loc[row, lbc])
                    ci[1, j] = float(mr.loc[row, ubc])
        path = expected_path(bvec, Vfull, labels, ref, ci, table[:, 2], mom, Si, levels)
    return {"ubias": ubias, "evid": evid, "path": path, "vsrc": vsrc}

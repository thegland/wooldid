"""Linear regression with absorbed fixed effects: the counterpart of ``reghdfe``.

:func:`fit_ols` reproduces what ``reghdfe y x [weight], absorb(...) [vce]``
returns, in ``reghdfe``'s own order of operations:

1. rows with a non-positive weight are left out, then singleton groups of the
   absorbed terms are removed until none is left;
2. the outcome and the regressors are projected off the absorbed terms;
3. a regressor whose projection residual is negligible next to the regressor
   itself is collinear with the absorbed terms and is omitted;
4. the remaining regressors are swept in column order and a regressor whose
   pivot is negligible next to its own sum of squares is omitted, so that of a
   collinear set the later columns go;
5. the coefficients, the covariance matrix (unadjusted, robust, or clustered in
   one or several dimensions) and the summary statistics follow, with
   ``reghdfe``'s degrees-of-freedom accounting and small-sample factors;
6. the covariance matrix, the constant's row included, goes through the screen
   Stata applies to every matrix it posts, which replaces a matrix implying a
   correlation above one by zeros.

The absorbed terms are projected out to machine precision where ``reghdfe``
iterates to its tolerance, so results agree with ``reghdfe``'s to about that
tolerance rather than exactly.
"""

from __future__ import annotations

import itertools
import math
from typing import List, Optional, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp

from ._engine import EngineFit, EngineSpec
from ._errors import WooldidError
from ._hdfe import Absorber, AbsorbTerm, absorbed_dof, factorize, singleton_mask

__all__ = ["fit_ols", "sweep_ordered", "sweep_pivoted"]

# a pivot at or below this fraction of the column's own diagonal element marks
# the column as collinear (the rule of Mata's invsym())
_SWEEP_TOL = 1e-9
# floor of the standard deviations reghdfe scales its variables by
_SD_FLOOR = 1e-3
# excess of an implied correlation over one at which Stata refuses a covariance matrix
_POST_TOL = 1e-10
# matrix elements handled per pass when a matrix is processed in blocks
_BLOCK_ELEMENTS = 1 << 23
# columns factored between two matrix-matrix updates of the ordered sweep
_SWEEP_BLOCK = 64


# --------------------------------------------------------------------------- sweeps
def sweep_ordered(a: np.ndarray, tol: float = _SWEEP_TOL) -> Tuple[np.ndarray, np.ndarray]:
    """Sweep a symmetric positive semi-definite matrix in column order.

    Column ``j`` is dropped when what is left of its diagonal element after the
    earlier kept columns are swept is at most ``tol`` times the original
    diagonal element (or when that element is not positive).  This is which
    columns ``invsym(a, 1..K)`` zeroes.

    Returns
    -------
    dropped : (K,) bool.
    chol : (K, K) lower-triangular factor with zero columns at the dropped
        positions; its kept rows and columns are the Cholesky factor of the
        kept block of ``a``.
    """
    k = a.shape[0]
    d0 = np.diagonal(a).copy()
    thresh = tol * d0
    chol = np.zeros((k, k))
    dropped = np.zeros(k, dtype=bool)
    for s in range(0, k, _SWEEP_BLOCK):
        e = min(s + _SWEEP_BLOCK, k)
        panel = np.array(a[s:, s:e], dtype=np.float64)
        if s:
            panel -= chol[s:, :s] @ chol[s:e, :s].T
        for j in range(s, e):
            col = panel[j - s :, j - s]
            if j > s:
                col = col - chol[j:, s:j] @ chol[j, s:j]
            pivot = col[0]
            if not (d0[j] > 0.0 and pivot > thresh[j]):
                dropped[j] = True
                continue
            chol[j:, j] = col / math.sqrt(pivot)
    return dropped, chol


def sweep_pivoted(a: np.ndarray, tol: float = _SWEEP_TOL, first_only: bool = False) -> np.ndarray:
    """Sweep a symmetric positive semi-definite matrix, largest remaining diagonal first.

    At every step the unswept column with the largest current diagonal element
    is taken; it is dropped when that element is at most ``tol`` times the
    column's original diagonal element.  This is how ``invsym(a)`` (no order
    given) proceeds; between columns whose current diagonal elements are equal
    it has not been established which one ``invsym`` takes, and here it is the
    first.

    ``first_only=True`` returns as soon as one column is dropped (enough to
    know that the matrix is rank deficient).
    """
    k = a.shape[0]
    d0 = np.diagonal(a).copy()
    dropped = np.zeros(k, dtype=bool)
    if not np.all(np.isfinite(a)):
        dropped[:] = True
        return dropped
    d = d0.copy()
    thresh = tol * d0
    factor = np.empty((k, k))
    pending = np.ones(k, dtype=bool)
    rank = 0
    for _ in range(k):
        p = int(np.argmax(np.where(pending, d, -np.inf)))
        pending[p] = False
        if not (d0[p] > 0.0 and d[p] > thresh[p]):
            dropped[p] = True
            if first_only:
                return dropped
            continue
        col = a[:, p] - factor[:, :rank] @ factor[p, :rank]
        col /= math.sqrt(d[p])
        factor[:, rank] = col
        d -= col * col
        rank += 1
    return dropped


# --------------------------------------------------------------------------- pieces of the variance
def _group_codes(values: np.ndarray) -> Tuple[np.ndarray, int]:
    """Integer codes of a clustering variable and the number of clusters."""
    values = np.asarray(values)
    if values.dtype.kind == "f" and np.isnan(values).any():
        raise WooldidError("cluster variable has missing values in the estimation sample", rc=198)
    return factorize(values)


def _cluster_meat(
    scores_of: np.ndarray, resid: np.ndarray, resid_sums_of: np.ndarray, codes: np.ndarray, n_groups: int
) -> Tuple[np.ndarray, np.ndarray, float]:
    """The cluster-robust meat and its border for a constant.

    With ``s_g`` the sum over cluster ``g`` of ``scores_of[i] * resid[i]`` and
    ``e_g`` the sum of ``resid_sums_of[i]`` (the weighted residual), returns
    ``sum_g s_g s_g'``, ``sum_g e_g s_g`` and ``sum_g e_g**2``.  The cluster sums
    are formed from a sparse selection matrix, a slice of clusters at a time
    when there are many of them, so that no N x K temporary is needed.
    """
    n, k = scores_of.shape
    esum = np.bincount(codes, weights=resid_sums_of, minlength=n_groups)
    meat_cc = float(esum @ esum)
    if n_groups * max(k, 1) <= _BLOCK_ELEMENTS:
        pick = sp.csr_matrix((resid, (codes, np.arange(n))), shape=(n_groups, n))
        sums = np.asarray(pick @ scores_of)
        return sums.T @ sums, esum @ sums, meat_cc
    meat = np.zeros((k, k))
    meat_c = np.zeros(k)
    order = np.argsort(codes, kind="stable")
    sorted_codes = codes[order]
    rows_per_slice = max(1, _BLOCK_ELEMENTS // max(k, 1))
    start = 0
    while start < n:
        stop = min(start + rows_per_slice, n)
        # extend the slice to the end of its last cluster
        stop = int(np.searchsorted(sorted_codes, sorted_codes[stop - 1], side="right"))
        rows = order[start:stop]
        first = int(sorted_codes[start])
        local = sorted_codes[start:stop] - first
        n_local = int(local[-1]) + 1
        pick = sp.csr_matrix((resid[rows], (local, np.arange(rows.size))), shape=(n_local, rows.size))
        sums = np.asarray(pick @ scores_of[rows])
        meat += sums.T @ sums
        meat_c += esum[first : first + n_local] @ sums
        start = stop
    return meat, meat_c, meat_cc


def _robust_meat(scores_of: np.ndarray, sq: np.ndarray) -> np.ndarray:
    """``scores_of' diag(sq) scores_of``, accumulated over blocks of rows."""
    n, k = scores_of.shape
    meat = np.zeros((k, k))
    root = np.sqrt(sq)
    step = max(1, _BLOCK_ELEMENTS // max(k, 1))
    for r0 in range(0, n, step):
        part = scores_of[r0 : r0 + step] * root[r0 : r0 + step, None]
        meat += part.T @ part
    return meat


def _fix_psd(v: np.ndarray) -> Tuple[np.ndarray, bool]:
    """Replace the negative eigenvalues of a symmetric matrix by zero.

    The adjustment of Cameron, Gelbach and Miller (2011) for a multi-way
    clustered covariance matrix that is not positive semi-definite.  Returns
    the matrix and whether anything was changed.
    """
    v = np.tril(v) + np.tril(v, -1).T
    lam, vec = np.linalg.eigh(v)
    if not lam.size or lam.min() >= 0:
        return v, False
    lam = np.where(lam >= 0, lam, 0.0)
    return (vec * lam) @ vec.T, True


def _fix_psd_with_constant(v: np.ndarray) -> Tuple[np.ndarray, bool]:
    """The eigenvalue adjustment as ``reghdfe`` applies it when it reports a constant.

    ``v`` has the constant in its last row and column.  When the whole matrix
    needs the adjustment, the block of the regressors is adjusted on its own
    and put back, so the constant's row and the regressors' block come from two
    different adjustments and the result need not be positive semi-definite.
    """
    block = v[:-1, :-1].copy()
    v, fixed = _fix_psd(v)
    if fixed:
        v[:-1, :-1] = _fix_psd(block)[0]
    return v, fixed


def _post_refuses(v: np.ndarray, border: Optional[np.ndarray] = None, corner: float = 0.0) -> bool:
    """Whether Stata's ``ereturn post`` replaces this covariance matrix by zeros.

    It does when a covariance exceeds the product of the two standard
    deviations by more than one part in 1e10; only pairs whose two variances
    have a positive product are examined.  ``border`` and ``corner`` are the
    last column and the last diagonal element of the matrix when it has one
    more row and column than ``v`` (the constant's).

    Every covariance matrix Stata posts goes through this screen.  A matrix
    with one clustering dimension is positive semi-definite by construction,
    so it trips the screen only where rounding decides: between coefficients
    whose variances are zero in exact arithmetic.
    """
    d = np.diagonal(v)
    with np.errstate(invalid="ignore", divide="ignore"):
        for sign in (1.0, -1.0):
            idx = np.nonzero(sign * d > 0)[0]
            if idx.size == 0:
                continue
            root = np.sqrt(sign * d[idx])
            if border is not None and sign * corner > 0:
                excess = np.abs(border[idx]) / (root * math.sqrt(sign * corner)) - 1.0
                if (excess > _POST_TOL).any():
                    return True
            if idx.size < 2:
                continue
            ratio = np.abs(v if idx.size == d.size else v[np.ix_(idx, idx)])
            ratio = ratio / root[:, None]
            ratio /= root[None, :]
            np.fill_diagonal(ratio, 0.0)
            if (ratio - 1.0 > _POST_TOL).any():
                return True
    return False


def _wald(b: np.ndarray, v: np.ndarray, rank_bound: int) -> float:
    """``b' inv(v) b``, or nan when ``invsym(v)`` would zero a row (``v`` is rank deficient).

    ``rank_bound`` is an upper bound on the rank of ``v`` known from how it was
    built.  The decisive question is whether the sweep of :func:`sweep_pivoted`
    drops a column; when ``v`` is positive definite the answer is no as soon as
    every column keeps more than the sweep tolerance of its diagonal element
    after *all* the others are swept, which the inverse shows directly.
    """
    k = v.shape[0]
    if rank_bound < k:
        return float("nan")
    try:
        chol = np.linalg.cholesky(v)
    except np.linalg.LinAlgError:
        chol = None
    if chol is not None:
        inv = sla.cho_solve((chol, True), np.eye(k))
        kept_share = 1.0 / (np.diagonal(v) * np.diagonal(inv))
        if np.all(np.isfinite(kept_share)) and kept_share.min() > 100.0 * _SWEEP_TOL:
            return float(b @ inv @ b)
    if sweep_pivoted(v, first_only=True).any():
        return float("nan")
    try:
        return float(b @ np.linalg.solve(v, b))
    except np.linalg.LinAlgError:
        return float("nan")


def _finite(x: float) -> float:
    """``x``, or nan when it is not finite (Stata's missing value)."""
    x = float(x)
    return x if math.isfinite(x) else float("nan")


# --------------------------------------------------------------------------- the engine
def fit_ols(spec: EngineSpec) -> EngineFit:
    """Least squares with absorbed fixed effects, as ``reghdfe`` computes it.

    See :class:`wooldid._engine.EngineSpec` for the inputs and
    :class:`wooldid._engine.EngineFit` for what is returned.  With
    ``spec.compute_vce`` false only the sample, the omitted columns, the
    coefficients, the constant, ``N`` and the rank are computed; ``V`` and
    ``V_cons`` are None and every other statistic is nan.

    ``notes`` carries the warnings ``reghdfe`` and Stata would print: an outcome
    the absorbed terms explain completely, a missing F statistic, the eigenvalue
    adjustment of a multi-way clustered matrix, and a covariance matrix that was
    replaced by zeros (``"warning: variance matrix is nonsymmetric or highly
    singular."``).

    Raises ``ValueError`` for inputs that do not describe a regression (missing
    or infinite values in the sample, weights without a type, an unknown
    variance estimator) and :class:`wooldid._errors.WooldidError` with Stata's
    return code when fewer than two observations are left.
    """
    y_all = np.asarray(spec.y, dtype=np.float64).reshape(-1)
    x_all = np.asarray(spec.X, dtype=np.float64)
    if x_all.ndim == 1:
        x_all = x_all[:, None]
    n_all, k = x_all.shape
    if y_all.shape[0] != n_all:
        raise ValueError("y and X have different numbers of rows")
    xnames = list(spec.xnames)
    notes: List[str] = []

    if (spec.weights is None) != (spec.weight_type is None):
        raise ValueError("weights and their type must be given together")
    wtype: Optional[str] = spec.weight_type
    if wtype not in (None, "aweight", "pweight", "fweight"):
        raise ValueError(f"weight type {wtype!r} is not allowed in a linear regression")
    vce = spec.vce
    if vce not in ("unadjusted", "robust", "cluster"):
        raise ValueError(f"unknown vce {vce!r}")
    if vce == "unadjusted" and wtype == "pweight":
        vce = "robust"
    if vce == "cluster" and not len(spec.clusters):
        raise ValueError("vce is 'cluster' but no cluster variable was given")

    # ------------------------------------------------------------ the estimation sample
    keep = np.ones(n_all, dtype=bool)
    w_all: Optional[np.ndarray] = None
    if wtype is not None:
        w_all = np.asarray(spec.weights, dtype=np.float64).reshape(-1)
        if w_all.shape[0] != n_all:
            raise ValueError("the weights and y have different numbers of rows")
        keep = w_all > 0
        if np.isinf(w_all).any():
            raise ValueError("the weights have infinite values")
    terms_all: List[AbsorbTerm] = list(spec.absorb)
    if not terms_all:
        # nothing absorbed: the constant alone
        terms_all = [AbsorbTerm(np.zeros(n_all, dtype=np.int64), 1, name="_cons")]
    all_rows = bool(keep.all())
    terms = terms_all if all_rows else [t.subset(keep) for t in terms_all]
    fweights = w_all[keep] if wtype == "fweight" else None
    alive = singleton_mask(terms, fweights)
    n_singletons = int(alive.size - alive.sum())
    if n_singletons:
        rows = np.nonzero(keep)[0][alive]
        keep = np.zeros(n_all, dtype=bool)
        keep[rows] = True
        terms = [t.subset(keep) for t in terms_all]
        all_rows = False
    n = int(keep.sum())
    if n < 2:
        raise WooldidError("insufficient observations", rc=2001)
    row_index = None if all_rows else np.nonzero(keep)[0]

    # regression weights: frequency weights as they are, the others scaled to sum to n
    w: Optional[np.ndarray] = None
    n_obs = n
    if wtype is not None:
        w = w_all if all_rows else w_all[keep]
        if wtype == "fweight":
            n_obs = int(round(float(w.sum())))
        else:
            w = w * (n / w.sum())
    root_w = None if w is None else np.sqrt(w)

    # ------------------------------------------------------------ project off the absorbed terms
    absorber = Absorber(terms, w)
    y = y_all if all_rows else y_all[keep]
    y_ss = float(y @ y)
    if not math.isfinite(y_ss):
        raise ValueError("y has missing or infinite values in the estimation sample")
    y_res = absorber.residualize(y)
    y_mean = float(y.mean()) if w is None else float(w @ y) / n_obs

    a = np.empty((n, k))  # the residualized regressors, times the root of the weights
    col_sum = np.empty(k)  # plain column sums and sums of squares of the regressors
    col_ss = np.empty(k)
    col_wsum = np.empty(k)  # weighted column sums
    res_ss = np.empty(k)  # plain sums of squares of the residualized regressors
    step = max(1, _BLOCK_ELEMENTS // n)
    for c0 in range(0, k, step):
        c1 = min(c0 + step, k)
        block = x_all[:, c0:c1] if all_rows else x_all[row_index, c0:c1]
        col_sum[c0:c1] = block.sum(axis=0)
        col_ss[c0:c1] = np.einsum("ij,ij->j", block, block)
        if not np.all(np.isfinite(col_ss[c0:c1])):
            raise ValueError("X has missing or infinite values in the estimation sample")
        col_wsum[c0:c1] = col_sum[c0:c1] if w is None else w @ block
        block = absorber.residualize(block)
        res_ss[c0:c1] = np.einsum("ij,ij->j", block, block)
        if root_w is not None:
            block *= root_w[:, None]
        a[:, c0:c1] = block
        del block
    if not absorber.converged:
        notes.append("the absorbed terms were not projected out to full precision")
    converged = bool(absorber.converged)

    # ------------------------------------------------------------ collinear with the absorbed terms
    fe_tol = min(1e-6, spec.tol / 10.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        fe_collinear = (res_ss / col_ss) <= fe_tol  # 0/0 is not flagged: the sweep drops a zero column
    if fe_collinear.any():
        a[:, fe_collinear] = 0.0
    y_absorbed = y_ss > 0 and float(y_res @ y_res) / y_ss <= fe_tol
    if y_absorbed:
        notes.append("warning: dependent variable is likely perfectly explained by the fixed effects")
        y_res = np.zeros(n)
    yw = y_res if root_w is None else y_res * root_w

    # ------------------------------------------------------------ collinear with each other
    xx = a.T @ a
    xy = a.T @ yw
    candidates = np.nonzero(~fe_collinear)[0]
    xx_c = xx if candidates.size == k else xx[np.ix_(candidates, candidates)]
    # reghdfe standardizes the original columns before partialling out. The
    # ordered sweep is scale invariant in exact arithmetic, but its unordered
    # fallback is not: taking its largest *raw* pivot can omit a different
    # regressor. Keep the ordered factor in the original units, avoiding a
    # scaling round trip in the coefficient/covariance calculation, and apply
    # the original-column standard deviations to the scale-sensitive fallback.
    dropped, chol = sweep_ordered(xx_c)
    refactor = False
    if dropped.any():
        # reghdfe checks the count against a sweep without a preset order and
        # takes that sweep's answer when the counts differ
        variance = (col_ss[candidates] - col_sum[candidates] ** 2 / n) / (n - 1)
        rank_scale = np.maximum(np.sqrt(np.maximum(variance, 0.0)), _SD_FLOOR)
        xx_scaled = xx_c / rank_scale[:, None] / rank_scale[None, :]
        alt = sweep_pivoted(xx_scaled)
        if int(alt.sum()) != int(dropped.sum()):
            dropped = alt
            refactor = True
            notes.append(
                "the ordered and the unordered sweep disagree on the number of collinear "
                "regressors; the omitted set follows the unordered sweep"
            )
    kept = candidates[~dropped]
    kk = int(kept.size)
    omitted = np.ones(k, dtype=bool)
    omitted[kept] = False

    # ------------------------------------------------------------ coefficients
    b = np.zeros(k)
    resid_w = yw.copy()  # residual times the root of the weights
    chol_k: Optional[np.ndarray] = None
    if kk:
        if refactor:
            chol_k = np.linalg.cholesky(xx[np.ix_(kept, kept)])
        else:
            live = ~dropped
            chol_k = chol if live.all() else chol[np.ix_(live, live)]
        b[kept] = sla.cho_solve((chol_k, True), xy[kept])
        resid_w -= a @ b
        # one step of refinement on the residual removes most of what forming
        # the cross-products costs in accuracy
        delta = np.zeros(k)
        delta[kept] = sla.cho_solve((chol_k, True), (resid_w @ a)[kept])
        b += delta
        resid_w -= a @ delta

    has_intercept = any(t.intercept for t in terms)
    cons = float("nan")
    if has_intercept:
        cons = y_mean - float((col_wsum[kept] / n_obs) @ b[kept])

    sample = keep
    if not spec.compute_vce:
        if y_absorbed:
            # every coefficient and every variance is exactly zero then, and
            # Stata flags such a coefficient as omitted
            omitted[:] = True
        return EngineFit(
            b=b,
            V=None,
            omitted=omitted,
            xnames=xnames,
            sample=sample,
            N=n_obs,
            cons=cons,
            vce=vce,
            converged=converged,
            n_singletons=n_singletons,
            rank=kk,
            notes=notes,
        )

    # ------------------------------------------------------------ degrees of freedom
    cluster_codes: List[np.ndarray] = []
    n_clust_list: List[int] = []
    if vce == "cluster":
        for values in spec.clusters:
            values = np.asarray(values)
            codes, n_groups = _group_codes(values if all_rows else values[keep])
            cluster_codes.append(codes)
            n_clust_list.append(n_groups)
    dof = absorbed_dof(terms, cluster_codes)
    df_a = dof.df_a
    df_a_nested = dof.df_a_nested
    df_m = kk
    df_r = n_obs - df_a - df_m

    # ------------------------------------------------------------ sums of squares
    rss = np.float64(resid_w @ resid_w)
    if w is None:
        tss = np.float64(((y - y_mean) ** 2).sum()) if has_intercept else np.float64(y_ss)
    else:
        tss = np.float64(w @ (y - y_mean) ** 2) if has_intercept else np.float64(w @ (y * y))
    tss_within = np.float64(yw @ yw)

    # ------------------------------------------------------------ covariance matrix
    v_k = np.zeros((kk, kk))
    n_clust = float("nan")
    n_f = np.float64(n_obs)  # numpy arithmetic: a zero denominator gives inf or nan, as in Mata
    # the constant's column of the meat and its diagonal element; with them the
    # constant's row of the covariance matrix follows from the regressors' block
    meat_c = np.zeros(kk)
    meat_cc = 0.0
    factor = np.float64(1.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        if kk:
            inv_xx = sla.cho_solve((chol_k, True), np.eye(kk))
            inv_xx = (inv_xx + inv_xx.T) / 2.0
        else:
            inv_xx = np.zeros((0, 0))
        if vce == "unadjusted":
            v_k = inv_xx * (rss / df_r)
        elif vce == "robust":
            if wtype == "fweight":
                sq = resid_w * resid_w / w
            else:
                sq = resid_w * resid_w
            meat = _robust_meat(a, sq)
            if kk < k:
                meat = meat[np.ix_(kept, kept)]
            factor = n_f / (n_f - df_a - df_m)
            v_k = inv_xx @ meat @ inv_xx * factor
            if has_intercept:
                meat_c = ((sq if root_w is None else sq * root_w) @ a)[kept]
                meat_cc = float(sq.sum() if w is None else sq @ w)
        else:
            n_dims = len(cluster_codes)
            meat = np.zeros((k, k))
            meat_c = np.zeros(k)  # the constant's column of the meat
            meat_cc = 0.0
            resid_sum_of = resid_w if root_w is None else resid_w * root_w
            for size in range(1, n_dims + 1):
                sign = 1.0 if size % 2 else -1.0
                for combo in itertools.combinations(range(n_dims), size):
                    codes, n_groups = cluster_codes[combo[0]], n_clust_list[combo[0]]
                    for q in combo[1:]:
                        codes, n_groups = factorize(codes * np.int64(n_clust_list[q]) + cluster_codes[q])
                    part, part_c, part_cc = _cluster_meat(a, resid_w, resid_sum_of, codes, n_groups)
                    meat += sign * part
                    meat_c += sign * part_c
                    meat_cc += sign * part_cc
            if kk < k:
                meat = meat[np.ix_(kept, kept)]
                meat_c = meat_c[kept]
            n_clust = float(min(n_clust_list))
            nested_adj = 1 if df_a_nested > 0 else 0
            g_f = np.float64(n_clust)
            factor = (n_f - 1.0) / (n_f - nested_adj - df_m - df_a) * g_f / (g_f - 1.0)
            v_k = inv_xx @ meat @ inv_xx * factor
            df_r = min(df_r, int(n_clust) - 1)

        # reghdfe works on variables divided by their standard deviations; the
        # eigenvalue adjustment below is not invariant to that scaling
        var = (col_ss[kept] - col_sum[kept] ** 2 / n) / (n - 1)
        scale = np.maximum(np.sqrt(np.maximum(var, 0.0)), _SD_FLOOR)
        v_s = v_k * np.outer(scale, scale)
        zeroed = False
        all_finite = bool(np.all(np.isfinite(v_s)))
        finite = bool(kk) and all_finite
        v_c = np.zeros(kk)
        v_cc = 0.0
        if all_finite and has_intercept:
            # the constant's row and column, by the regression-through-means algebra:
            # with x-bar the weighted means of the regressors, the covariance matrix of
            # (b, constant) is that of (b, mean residual) carried through
            # constant = mean(y) - x-bar'b
            xbar = col_wsum[kept] / n_obs
            if vce == "unadjusted":
                side = np.zeros(kk)
                corner = (rss / df_r) / n_f
            else:
                side = factor * (inv_xx @ meat_c) / n_f
                corner = factor * meat_cc / n_f**2
            v_c = side - v_k @ xbar
            v_cc = float(corner - 2.0 * (xbar @ side) + xbar @ v_k @ xbar)
        multiway = vce == "cluster" and len(cluster_codes) > 1
        if finite and multiway:
            if has_intercept:
                full = np.empty((kk + 1, kk + 1))
                full[:kk, :kk] = v_s
                full[:kk, kk] = full[kk, :kk] = v_c * scale
                full[kk, kk] = v_cc
                full, fixed = _fix_psd_with_constant(full)
                v_s = full[:kk, :kk].copy()
                v_c = full[kk, :kk] / scale
                v_cc = float(full[kk, kk])
                scale_c = np.append(scale, 1.0)
                zeroed = _post_refuses(full / np.outer(scale_c, scale_c))
            else:
                v_s, fixed = _fix_psd(v_s)
                zeroed = _post_refuses(v_s)
            if fixed:
                notes.append(
                    "Warning: VCV matrix was non-positive semi-definite; adjustment from "
                    "Cameron, Gelbach & Miller applied."
                )
                v_k = v_s / np.outer(scale, scale)
        v_k = (v_k + v_k.T) / 2.0
        if finite and not multiway:
            zeroed = _post_refuses(v_k, v_c, v_cc) if has_intercept else _post_refuses(v_k)
        if multiway and not kk:
            v_cc = max(v_cc, 0.0)  # the eigenvalue adjustment of a one-by-one matrix

        # joint significance of the regressors
        f_stat = float("nan")
        if kk and np.all(np.isfinite(v_s)):
            # the cluster sums of the scores add up to zero, so a one-way
            # clustered matrix has rank below the number of clusters
            rank_bound = int(n_clust) - 1 if (vce == "cluster" and len(cluster_codes) == 1) else kk
            # symmetrized first (as the poisson engine does): the rounding of the matrix
            # as computed would otherwise decide which branch of the test runs
            f_stat = _wald(b[kept] * scale, (v_s + v_s.T) / 2.0, rank_bound) / df_m
            if math.isnan(f_stat):
                notes.append(
                    "warning: missing F statistic; dropped variables due to collinearity or too few clusters"
                )
        if not np.all(np.isfinite(v_k)):
            v_k = np.zeros((kk, kk))
        # Stata flags as omitted a coefficient that is exactly zero and has an
        # exactly zero variance, whatever the reason (rank and df_m do not change)
        if kk:
            omitted[kept[(b[kept] == 0.0) & (np.diagonal(v_k) == 0.0)]] = True
        if zeroed:
            # Stata posts an all-zero matrix in place of one it judges highly singular
            notes.append("warning: variance matrix is nonsymmetric or highly singular.")
            v_k = np.zeros((kk, kk))
        # the constant's row of the posted matrix: zero with the rest of it when the
        # matrix was replaced by zeros (above, or because it had missing values)
        v_cons: Optional[np.ndarray] = None
        if has_intercept:
            v_cons = np.zeros(k + 1)
            if all_finite and not zeroed and math.isfinite(v_cc) and np.all(np.isfinite(v_c)):
                v_cons[kept] = v_c
                v_cons[k] = v_cc

        # ------------------------------------------------------------ summary statistics
        used_df_r = n_obs - df_a - df_m - df_a_nested
        r2 = 1.0 - rss / tss
        r2_a = 1.0 - (rss / used_df_r) / (tss / (n_f - (1.0 if has_intercept else 0.0)))
        r2_within = 1.0 - rss / tss_within
        r2_a_within = 1.0 - (rss / used_df_r) / (tss_within / (used_df_r + kk))
        ll = -0.5 * n_f * (1.0 + math.log(2.0 * math.pi) + np.log(rss / n_f))
        ll_0 = -0.5 * n_f * (1.0 + math.log(2.0 * math.pi) + np.log(tss_within / n_f))
        rmse = np.sqrt(rss / used_df_r) if used_df_r else np.sqrt(rss)

    v = np.zeros((k, k))
    if kk:
        v[np.ix_(kept, kept)] = v_k

    return EngineFit(
        b=b,
        V=v,
        omitted=omitted,
        xnames=xnames,
        sample=sample,
        N=n_obs,
        df_r=float(df_r),
        df_m=float(df_m),
        df_a=float(df_a),
        N_clust=n_clust,
        N_clust_list=list(n_clust_list),
        rss=float(rss),
        rmse=_finite(rmse),
        r2=_finite(r2),
        r2_a=_finite(r2_a),
        r2_within=_finite(r2_within),
        r2_a_within=_finite(r2_a_within),
        F=_finite(f_stat),
        ll=_finite(ll),
        ll_0=_finite(ll_0),
        cons=cons,
        V_cons=v_cons,
        vce=vce,
        converged=converged,
        n_singletons=n_singletons,
        rank=kk,
        notes=notes,
    )

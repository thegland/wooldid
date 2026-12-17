"""Poisson pseudo-maximum likelihood with absorbed fixed effects.

The counterpart of ``ppmlhdfe`` (version 2.3) in the form wooldid calls it::

    ppmlhdfe y <regressors> [pw|fw = w], absorb(<terms>) [cluster(<vars>)] tol(1e-#)

:func:`fit_ppml` follows that command step by step, because each step decides
something discrete (which rows and which columns stay in the model):

1. rows whose group in some absorbed term has a single row, or an outcome that
   is zero throughout, are dropped (repeatedly, until none is left);
2. the outcome and the regressors are divided by their standard deviations;
   every tolerance below is absolute on that scale;
3. regressors that are collinear with the absorbed terms or with earlier
   regressors are removed;
4. if the outcome has zeros, separated observations are looked for, first
   through the regressors that are collinear among the positive outcomes, then
   by repeated least squares on a rectified outcome; after each removal the
   singleton rule and step 3 are applied again;
5. the model is fitted by iteratively reweighted least squares;
6. the last weighted regression gives the coefficients, the constant and the
   sandwich covariance (robust or clustered, without a finite-sample factor
   other than N/(N-1) or G/(G-1)).

Two deliberate differences, both because ``ppmlhdfe`` partials the absorbed
terms out with an iterative solver and this module does it exactly:

* In step 5 ``ppmlhdfe`` tightens the solver's tolerance as the iterations
  converge and stops on a schedule tied to it; here the iterations run until
  the deviance has stopped changing, so the result is the fixed point that
  ``ppmlhdfe`` approximates (to about 1e-9 in the coefficients).
* In the least-squares search of step 4 the solver works under weights of
  2**26 on the positive outcomes, where it stops well short of the solution.
  The rules of the search are applied here to the exact least squares.  On
  the designs checked the two keep the same rows wherever the search ends in
  its first round and wherever the separation is clear-cut.  Where nearly
  every outcome is zero and the absorbed terms are barely connected through
  the positive ones, the search takes many rounds, and the two can end it
  differently and keep different rows (an emulation of the command's solver
  indicates that its rounds after the first then turn on the last bit of the
  arithmetic, so there is no path to follow).

A third difference is in the rules of that search: the second of its two
stopping rules can declare rows separated that are not, and here such rows
are checked first; where the check sends the search on and it does not settle,
a linear program decides instead, on problems small enough for it and where its
solution passes a check of its own (see :func:`_separated_by_relu` and
:func:`_separated_by_lp`).
"""

from __future__ import annotations

from typing import List, Optional, Sequence, Tuple

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.special import gammaln

from ._engine import EngineFit, EngineSpec
from ._errors import WooldidError
from ._hdfe import Absorber, AbsorbTerm, absorbed_dof, factorize, singleton_mask
from ._ols import _post_refuses

__all__ = ["fit_ppml"]

# a pivot of the sweep marks its column as collinear when it is at most this
# fraction of the column's own sum of squares, or at most the absolute floor
# (the two rules of Mata's invsym(); the floor is what removes a column whose
# sum of squares is round-off)
_PIVOT_TOL = 1e-9
_PIVOT_FLOOR = 1e-19
# a column is treated as absorbed when partialling-out leaves at most this
# fraction of its sum of squares: before estimation, and in the first iteration
_ABSORBED_TOL = 1e-10
_ABSORBED_TOL_IRLS = 1e-6
# entries this small (on the standardized scale) are set to zero around every
# partialling-out of the iterations
_ZERO_TOL = 1e-12
# largest number of iterations (the default of ppmlhdfe's maxiterations())
_MAXITER = 10000
_EPS = float(np.finfo(np.float64).eps)
# the linear program that decides separation when the ReLU search gives up after
# its second rule has fired runs on problems with at most this many nonzero entries
# in the regressors and the absorbed design; the solver's time grows fast with size
# (on badly scaled designs up to about 8 s just under the bound, 13 s to 94 s at
# 38,000 to 115,000 entries), and resampled fits repeat it
_LP_NONZEROS = 20_000
# a column of the program's design with a nonzero entry below this share of its largest
# takes no part in the program: the solver sets aside the smallest entries and meets the
# others only to its tolerance, and the check of its solution allows a millionth
_LP_ENTRY = 1e-6


# --------------------------------------------------------------------------- small helpers
def _wmean(a: np.ndarray, w: Optional[np.ndarray]) -> np.ndarray:
    """Weighted mean of a vector or of the columns of a matrix."""
    if w is None:
        return a.mean(axis=0)
    return (w @ a) / w.sum()


def _column_scale(a: np.ndarray) -> np.ndarray:
    """Standard deviations of the columns of ``a``, with a floor of 1e-3."""
    n = a.shape[0]
    total = a.sum(axis=0)
    var = (np.einsum("ij,ij->j", a, a) - total * total / n) / (n - 1)
    return np.maximum(np.sqrt(np.maximum(var, 0.0)), 1e-3)


def _residualize(terms: Sequence[AbsorbTerm], weights: Optional[np.ndarray], data: np.ndarray) -> np.ndarray:
    """Residuals of the columns of ``data`` from the weighted projection on the absorbed terms."""
    absorber = Absorber(terms, weights)
    out = absorber.residualize(data)
    if not absorber.converged:
        raise WooldidError("convergence not achieved while partialling out the absorbed terms", rc=430)
    return out


def _subset_terms(terms: Sequence[AbsorbTerm], keep: np.ndarray) -> List[AbsorbTerm]:
    return [t.subset(keep) for t in terms]


def _check_slope_terms(terms: Sequence[AbsorbTerm]) -> None:
    """ppmlhdfe stops with r(3200) on a slope term whose grouping has one level."""
    for term in terms:
        if term.n_slopes and term.n_levels == 1:
            raise WooldidError(
                "conformability error: an absorbed slope term has a categorical variable with a single level",
                rc=3200,
            )


# --------------------------------------------------------------------------- collinearity
def _ordered_drops(a: np.ndarray, floor: float) -> np.ndarray:
    """Columns the sweep of ``a`` in column order declares collinear.

    A column is dropped when what is left of its diagonal element after the
    earlier kept columns are swept out is at most ``_PIVOT_TOL`` times the
    original element, or at most ``floor``.
    """
    k = a.shape[0]
    d0 = np.diag(a)
    chol = np.zeros((k, k))
    dropped = np.zeros(k, dtype=bool)
    for j in range(k):
        row = chol[j, :j]
        pivot = d0[j] - row @ row
        if not pivot > max(_PIVOT_TOL * d0[j], floor):
            dropped[j] = True
            continue
        root = np.sqrt(pivot)
        chol[j, j] = root
        if j + 1 < k:
            chol[j + 1 :, j] = (a[j + 1 :, j] - chol[j + 1 :, :j] @ row) / root
    return dropped


def _unordered_drops(a: np.ndarray, floor: float) -> np.ndarray:
    """Columns the sweep declares collinear when it pivots on the largest diagonal first."""
    k = a.shape[0]
    s = np.array(a, dtype=np.float64)
    d0 = np.diag(a).copy()
    waiting = np.ones(k, dtype=bool)
    dropped = np.zeros(k, dtype=bool)
    for _ in range(k):
        diag = np.where(waiting, np.diag(s), -np.inf)
        p = int(np.argmax(diag))
        waiting[p] = False
        pivot = s[p, p]
        if not pivot > max(_PIVOT_TOL * d0[p], floor):
            dropped[p] = True
            continue
        idx = np.nonzero(waiting)[0]
        if idx.size:
            col = s[idx, p]
            s[np.ix_(idx, idx)] -= np.outer(col, col) / pivot
    return dropped


def _collinear_columns(a: np.ndarray, floor: float = _PIVOT_FLOOR) -> np.ndarray:
    """Columns of the cross-product matrix ``a`` that reghdfe's collinearity rule drops.

    The sweep runs in column order; when the sweep that picks its own pivots
    drops a different number of columns, its answer is taken instead.  ``floor``
    is the absolute size at or below which a pivot counts as zero.
    """
    k = a.shape[0]
    dropped = np.zeros(k, dtype=bool)
    if k == 0:
        return dropped
    d0 = np.diag(a)
    live = d0 > floor
    dropped[~live] = True
    if not live.any():
        return dropped
    sub = a if live.all() else a[np.ix_(live, live)]
    try:
        chol = np.linalg.cholesky(sub)
        if (np.diag(chol) ** 2 > 10.0 * np.maximum(_PIVOT_TOL * np.diag(sub), floor)).all():
            return dropped
    except np.linalg.LinAlgError:
        pass
    sub_dropped = _ordered_drops(sub, floor)
    if sub_dropped.any():
        alt = _unordered_drops(sub, floor)
        if int(alt.sum()) != int(sub_dropped.sum()):
            sub_dropped = alt
    dropped[np.nonzero(live)[0][sub_dropped]] = True
    return dropped


def _is_singular(a: np.ndarray) -> bool:
    """Whether the free-pivot sweep of the symmetric matrix ``a`` drops anything."""
    k = a.shape[0]
    d0 = np.diag(a)
    if not (np.isfinite(a).all() and (d0 > _PIVOT_FLOOR).all()):
        return True
    try:
        chol = np.linalg.cholesky(a)
    except np.linalg.LinAlgError:
        return True
    # the smallest pivot a column can get is the one it gets when swept last
    inv = sla.cho_solve((chol, True), np.eye(k))
    worst = 1.0 / np.diag(inv)
    if (worst > 10.0 * np.maximum(_PIVOT_TOL * d0, _PIVOT_FLOOR)).all():
        return False
    return bool(_unordered_drops(a, _PIVOT_FLOOR).any())


def _absorbed_and_collinear(
    terms: Sequence[AbsorbTerm],
    weights: Optional[np.ndarray],
    xs: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    """Partial ``xs`` out and flag its redundant columns.

    Returns the partialled-out columns (a column the absorbed terms explain is
    set to zero) and the mask of columns that are collinear under ``weights``.
    """
    res = _residualize(terms, weights, xs)
    before = np.einsum("ij,ij->j", xs, xs)
    after = np.einsum("ij,ij->j", res, res)
    res[:, after <= _ABSORBED_TOL * before] = 0.0
    if weights is None:
        xx = res.T @ res
    else:
        xx = res.T @ (res * weights[:, None])
    return res, _collinear_columns(xx)


# --------------------------------------------------------------------------- sample rules
def _first_pass(terms: Sequence[AbsorbTerm], y: np.ndarray) -> np.ndarray:
    """Rows that survive the first pass over the absorbed terms.

    A group with a single row, or whose outcome is zero in every row (its fixed
    effect would be minus infinity), is dropped; the terms are visited in turn
    until a full round drops nothing.  Frequency weights play no part here.
    """
    n = y.shape[0]
    keep = np.ones(n, dtype=bool)
    alive = np.ones(n)
    total = np.array(y, dtype=np.float64)
    n_terms = len(terms)
    remaining = n_terms
    i = 0
    while remaining:
        term = terms[i % n_terms]
        i += 1
        count = np.bincount(term.codes, weights=alive, minlength=term.n_levels)
        ysum = np.bincount(term.codes, weights=total, minlength=term.n_levels)
        bad = (count == 1) | ((ysum == 0) & (count > 0))
        if bad.any():
            drop = bad[term.codes] & keep
            keep[drop] = False
            alive[drop] = 0.0
            total[drop] = 0.0
            remaining = n_terms - 1
        else:
            remaining -= 1
    return keep


# --------------------------------------------------------------------------- separation
def _separated_by_regressors(
    ys: np.ndarray,
    xs: np.ndarray,
    terms: Sequence[AbsorbTerm],
    fweights: Optional[np.ndarray],
) -> Optional[np.ndarray]:
    """Zero-outcome rows that a regressor separates (ppmlhdfe's ``simplex`` step).

    The regressors are partialled out on the rows with a positive outcome.  A
    regressor that is collinear there has no information about the positive
    outcomes; its residual from the other regressors, evaluated on the
    zero-outcome rows, then moves the linear index of those rows only.  If the
    residual has one sign, the rows where it is not zero are separated.

    The command examines one residual at a time, and after that a single
    remaining residual on the rows that are left; two or more remaining
    residuals are set aside (the next step finds what they would).
    """
    n, k = xs.shape
    if k == 0:
        return None
    positive = ys > 0
    w = positive.astype(np.float64)
    if fweights is not None:
        w = w * fweights
    data, flagged = _absorbed_and_collinear(terms, w, xs)
    if not flagged.any():
        return None
    zero_rows = np.nonzero(~positive)[0]
    if flagged.all():
        resid = data[zero_rows]
    else:
        root = np.sqrt(w)[:, None]
        coef = np.linalg.lstsq(data[:, ~flagged] * root, data[:, flagged] * root, rcond=None)[0]
        resid = data[np.ix_(zero_rows, flagged)] - data[np.ix_(zero_rows, ~flagged)] @ coef
        resid[np.abs(resid) <= 100.0 * _EPS] = 0.0

    tol = 1e-12
    lo = resid.min(axis=0) if resid.shape[0] else np.zeros(resid.shape[1])
    hi = resid.max(axis=0) if resid.shape[0] else np.zeros(resid.shape[1])
    lo = np.where(np.abs(lo) <= tol, 0.0, lo)
    hi = np.where(np.abs(hi) <= tol, 0.0, hi)
    all_zero = (lo == 0) & (hi == 0)
    all_pos = lo >= 0
    all_neg = hi <= 0
    trimmed = np.where(np.abs(resid) <= tol, 0.0, resid)
    out = np.zeros(resid.shape[0], dtype=bool)
    if all_pos.any():
        out |= trimmed[:, all_pos].sum(axis=1) > 0
    if all_neg.any():
        out |= trimmed[:, all_neg].sum(axis=1) < 0
    settled = all_zero | all_pos | all_neg
    if settled.any() and int((~settled).sum()) == 1:
        # one residual left: it separates the remaining rows if it has one sign there
        col = resid[~out][:, ~settled][:, 0]
        nonzero = np.nonzero(col)[0]
        if nonzero.size:
            ratio = col / col[nonzero[0]]
            ratio[np.abs(ratio) <= 100.0 * _EPS] = 0.0
            if not (ratio < 0).any():
                rest = np.nonzero(~out)[0]
                out[rest[ratio > 0]] = True
    if not out.any():
        return None
    separated = np.zeros(n, dtype=bool)
    separated[zero_rows[out]] = True
    return separated


def _separated_by_lp(
    ys: np.ndarray,
    xs: np.ndarray,
    terms: Sequence[AbsorbTerm],
    rows: np.ndarray,
) -> Optional[np.ndarray]:
    """Rows of ``rows`` (zero-outcome rows) that are separated, by linear programming.

    A zero-outcome row is separated when some combination ``z`` of the regressors
    and the absorbed design is zero on every positive-outcome row, nowhere negative
    on the zero-outcome rows and positive on it.  The largest sum of ``z`` over the
    rows still in question, with ``z`` at most 1 on each, is at least 1 while one of
    them is separated and 0 otherwise; the rows a solution makes clearly positive
    are taken, and the program is solved again for the rest.

    The solver works to tolerances: it sets aside entries below about 1e-9 of a
    column's largest and meets the others to about 1e-7, so a combination it returns
    can be ruled out by an entry it did not look at.  Two guards.  A column with a
    nonzero entry below ``_LP_ENTRY`` of its largest takes no part (its coefficient
    is fixed at 0); without it the program can only find fewer rows.  And a solution
    is used only if, recomputed here, it is zero on the positive rows and nowhere
    negative: to a millionth of the smallest value it gives a row it takes, and, row
    by row, to 1e-9 of the sum of the absolute terms that make up the row's value
    (plus round-off).  Neither is a proof: on a design with entries near those
    tolerances the program can still take a row that is not separated, and its
    answer can depend on the version of the solver.  None (every row is kept) when
    nothing is found, when the problem has more than ``_LP_NONZEROS`` nonzero
    entries, or when the solver or that check fails.
    """
    from scipy.optimize import linprog

    n = ys.shape[0]
    boundary = ys == 0
    size = int(np.count_nonzero(xs)) + n * sum(t.n_coefs for t in terms)
    if size > _LP_NONZEROS:
        return None
    index = np.arange(n)
    blocks = [sp.csr_matrix(xs)] if xs.shape[1] else []
    for t in terms:
        cols = ([np.ones(n)] if t.intercept else []) + [t.slopes[:, s] for s in range(t.n_slopes)]
        blocks += [sp.csr_matrix((c, (index, t.codes)), shape=(n, t.n_levels)) for c in cols]
    if not blocks:
        return None
    design = sp.hstack(blocks, format="csc")
    scale = np.asarray(abs(design).max(axis=0).todense()).reshape(-1)
    live = scale > 0
    if not live.any():
        return None
    design = (design[:, live] @ sp.diags(1.0 / scale[live])).tocsr()
    small = abs(design).tocsc()
    small.data = ((small.data > 0) & (small.data < _LP_ENTRY)).astype(np.float64)
    bounds = [(0.0, 0.0) if s else (None, None) for s in np.asarray(small.sum(axis=0)).reshape(-1) > 0]
    pos, zero = design[~boundary], design[boundary]
    has_pos = pos.shape[0] > 0
    todo = np.asarray(rows, dtype=bool)[boundary]
    found = np.zeros_like(todo)
    while todo.any():
        res = linprog(
            -np.asarray(zero[todo].sum(axis=0)).reshape(-1),
            A_ub=sp.vstack([-zero, zero[todo]], format="csr"),
            b_ub=np.concatenate([np.zeros(zero.shape[0]), np.ones(int(todo.sum()))]),
            A_eq=pos if has_pos else None,
            b_eq=np.zeros(pos.shape[0]) if has_pos else None,
            bounds=bounds,
            method="highs",
        )
        if res.status != 0:
            return None
        if -res.fun < 1e-3:
            break
        z = zero @ res.x
        new = todo & (z >= max(1e-5, 1e-3 * z[todo].max()))
        size = np.abs(res.x)
        floor = 64.0 * _EPS * float(size.max())
        off = np.abs(pos @ res.x) if has_pos else np.zeros(0)
        if has_pos and (off > 1e-9 * (abs(pos) @ size) + floor).any():
            return None
        if (-z > 1e-9 * (abs(zero) @ size) + floor).any():
            return None
        err = max(float(off.max()) if has_pos else 0.0, -float(z.min()))
        if not new.any() or err > 1e-6 * float(z[new].min()):
            return None
        found |= new
        todo &= ~new
    if not found.any():
        return None
    separated = np.zeros(n, dtype=bool)
    separated[np.nonzero(boundary)[0][found]] = True
    return separated


def _separated_by_relu(
    ys: np.ndarray,
    xs: np.ndarray,
    terms: Sequence[AbsorbTerm],
) -> Optional[np.ndarray]:
    """Zero-outcome rows separated by the regressors and the absorbed terms together.

    ppmlhdfe's ``relu`` step: regress ``u`` (one on the zero-outcome rows, zero
    elsewhere) on the regressors and the absorbed terms, forcing the fit to be
    zero on the positive-outcome rows by giving them a very large weight;
    replace ``u`` on the zero-outcome rows by the positive part of the fit and
    repeat.  When the fit has no negative value left, the rows where it is
    positive are separated: a direction exists that lowers their linear index
    without bound and leaves every other row alone.

    Each round's least squares is solved exactly (the command's solver is not:
    see the module notes); the stopping rules and their tolerances are the
    command's, except that rows the second rule would declare separated are
    first checked (see the comment there), and that a search which reaches the
    cap after that rule has fired leaves the decision to :func:`_separated_by_lp`.
    """
    boundary = ys == 0
    n_boundary = int(boundary.sum())
    if n_boundary == 0:
        return None
    tol = 1e-4
    maxiter = 100
    big = float(np.ceil(_EPS**-0.5))
    w = np.where(boundary, 1.0, big)
    root = np.sqrt(w)
    k = xs.shape[1]

    norm_boundary = float(np.abs(xs[boundary]).sum(axis=0).max()) if k else 0.0
    norm_interior = float(np.abs(xs[~boundary]).sum(axis=0).max()) if k and (~boundary).any() else 0.0
    ratio = norm_boundary / norm_interior if norm_interior > 0 else np.nan
    ratio = 1.0 if not ratio > 1.0 else ratio

    absorber = Absorber(terms, w)
    basis = None
    if k:
        xt = absorber.residualize(xs)
        u_svd, sv, _ = np.linalg.svd(xt * root[:, None], full_matrices=False)
        if sv.size and sv[0] > 0:
            basis = u_svd[:, sv > 1e-13 * sv[0]]

    def residual(v: np.ndarray) -> np.ndarray:
        r = absorber.residualize(v)
        if not absorber.converged:
            raise WooldidError("convergence not achieved while partialling out the absorbed terms", rc=430)
        if basis is not None and basis.shape[1]:
            rw = r * root
            r = (rw - basis @ (basis.T @ rw)) / root
        return r

    u = boundary.astype(np.float64)
    xbd = np.zeros_like(u)
    held = np.zeros_like(boundary)
    n_sep = 0
    # the command stops where the second rule first fires, so every round after
    # a rejected check is the port's own: if the cap is reached then, the search
    # ends undecided
    fired = False
    undecided = False
    for it in range(1, maxiter + 1):
        epsilon = max(float(u @ u) / big * ratio**2, 1e-8)
        delta = epsilon + tol
        resid = residual(u)
        xbd = u - resid
        xbd[~boundary] = 0.0
        near = boundary & (xbd >= -0.1 * delta) & (xbd <= delta)
        xbd[near] = 0.0
        if (xbd[boundary] >= 0).all():
            n_sep = int((xbd[boundary] > 0).sum())
            break
        resid = np.where(np.abs(resid) <= 1e-8, 0.0, resid)
        if resid[boundary].min() >= 0:
            # the command's second rule (no negative residual left) proves only
            # that the rows with a positive residual are not separated, and
            # takes the other rows with a positive fit as separated; while the
            # fit is still shrinking towards zero they need not be.  So they are
            # taken only if their fit is a certificate: the projection gives it
            # back, to 1e-6 of its largest value and to 1e-3 of each row's own
            # value (on the designs checked, true certificates come back to
            # within 3.3e-8 and 7.1e-7, the fits of rows that are not separated
            # to no better than 2.6e-5 and 0.1); otherwise the rows the rule
            # cleared are held at zero and the search goes on (each check costs a
            # projection, and a rejected one lengthens the search, up to the cap)
            cleared = boundary & (resid > delta)
            xbd[cleared] = 0.0
            n_sep = int((xbd[boundary] > 0).sum())
            if n_sep == 0:
                break
            fired = True
            fit = np.maximum(xbd, 0.0)
            gap = np.abs(residual(fit))
            if gap.max() <= 1e-6 * fit.max() and (gap <= 1e-3 * fit)[fit > 0].all():
                break
            held |= cleared
        if it == maxiter:
            # the command gives up here and keeps every row
            if not fired:
                return None
            undecided = True
            break
        u = np.where(boundary & ~held, np.maximum(xbd, 0.0), 0.0)
    if undecided:
        # a search that a rejected check sent on may never settle (on the designs
        # checked, 3,000 rounds did not settle one that 100 had not): the rows the
        # second rule did not clear are decided by linear programming instead
        return _separated_by_lp(ys, xs, terms, boundary & ~held)
    # a row the second rule cleared is not separated, whichever rule ends the search
    separated = boundary & (xbd > 0) & ~held
    if n_sep == 0 or not separated.any():
        return None
    return separated


# --------------------------------------------------------------------------- weighted least squares
def _normal_solve(xw: np.ndarray, zw: np.ndarray, floor: float) -> Tuple[np.ndarray, np.ndarray]:
    """Least squares of ``zw`` on the columns of ``xw`` (both already weighted).

    Returns the coefficients (zero for a collinear column) and the mask of
    collinear columns; ``floor`` is the absolute pivot floor of the collinearity
    rule on the scale of ``xw``.  Used inside the iterations, where speed
    matters more than the last digits.
    """
    k = xw.shape[1]
    b = np.zeros(k)
    if k == 0:
        return b, np.zeros(0, dtype=bool)
    xx = xw.T @ xw
    dropped = _collinear_columns(xx, floor)
    keep = ~dropped
    if keep.any():
        a = xx if keep.all() else xx[np.ix_(keep, keep)]
        rhs = xw.T @ zw
        rhs = rhs if keep.all() else rhs[keep]
        try:
            b[keep] = sla.cho_solve(sla.cho_factor(a, lower=True), rhs)
        except np.linalg.LinAlgError:
            b[keep] = np.linalg.lstsq(a, rhs, rcond=None)[0]
    return b, dropped


def _cluster_codes(values: np.ndarray) -> Tuple[np.ndarray, int]:
    return factorize(np.asarray(values))


def _joint_codes(codes: Sequence[np.ndarray], sizes: Sequence[int]) -> Tuple[np.ndarray, int]:
    """Codes of the intersection of several groupings."""
    joint = codes[0].astype(np.int64)
    for c, size in zip(codes[1:], sizes[1:]):
        joint, _ = factorize(joint * int(size) + c)
    _, joint = np.unique(joint, return_inverse=True)
    joint = np.asarray(joint).reshape(-1)
    return joint, int(joint.max()) + 1 if joint.size else 0


def _group_sums(codes: np.ndarray, n_groups: int, rows: np.ndarray) -> np.ndarray:
    """Sum the rows of a matrix within groups."""
    n = codes.shape[0]
    pick = sp.csr_matrix((np.ones(n), (codes, np.arange(n))), shape=(n_groups, n))
    return pick @ rows


# --------------------------------------------------------------------------- the engine
def fit_ppml(spec: EngineSpec) -> EngineFit:
    """Fit a Poisson pseudo-maximum-likelihood model with absorbed fixed effects.

    The result reproduces ``ppmlhdfe``: ``b`` and ``V`` are its ``e(b)`` and
    ``e(V)`` without the constant (which is in ``cons``, with its row of
    ``e(V)`` in ``V_cons``), ``sample`` its ``e(sample)``, and the scalars its
    ``e()`` scalars of the same names.
    ``df_r`` stays ``nan``: ``ppmlhdfe`` posts no ``e(df_r)``.  The variance is
    the robust one unless clusters are given, whatever ``spec.vce`` says, as in
    the command.
    """
    y_all = np.asarray(spec.y, dtype=np.float64).reshape(-1)
    n_all = y_all.shape[0]
    x_all = np.asarray(spec.X, dtype=np.float64)
    if x_all.ndim == 1:
        x_all = x_all.reshape(n_all, -1)
    k_all = x_all.shape[1]
    xnames = list(spec.xnames)
    terms_all = list(spec.absorb)
    if not terms_all:
        raise ValueError("fit_ppml needs at least one absorbed term")
    clusters_all = [np.asarray(c) for c in spec.clusters]
    vce = "cluster" if clusters_all else "robust"
    notes: List[str] = []

    wtype = spec.weight_type if spec.weights is not None else None
    w_all = None
    if wtype is not None:
        if wtype not in ("pweight", "fweight"):
            raise WooldidError(f"{wtype}s not allowed", rc=101)
        w_all = np.asarray(spec.weights, dtype=np.float64).reshape(-1)
        if (w_all < 0).any():
            raise WooldidError("negative weights encountered", rc=402)
        if wtype == "fweight" and (w_all[np.isfinite(w_all)] % 1 != 0).any():
            raise WooldidError("may not use noninteger frequency weights", rc=401)

    # ---- the starting sample: complete rows with a positive weight
    rows = np.isfinite(y_all)
    if k_all:
        rows &= np.isfinite(x_all).all(axis=1)
    if w_all is not None:
        rows &= np.isfinite(w_all) & (w_all > 0)
    for c in clusters_all:
        if c.dtype.kind == "f":
            rows &= np.isfinite(c)
    for term in terms_all:
        if term.slopes is not None:
            rows &= np.isfinite(term.slopes).all(axis=1)
    index = np.nonzero(rows)[0]
    whole = index.size == n_all
    y = y_all if whole else y_all[index]
    terms = terms_all if whole else _subset_terms(terms_all, rows)

    # ---- step 1: singleton groups and groups whose outcome is zero throughout
    n_singletons = 0
    if y.size:
        keep = _first_pass(terms, y)
        if not keep.all():
            n_singletons = int((~keep).sum())
            notes.append(
                f"(dropped {n_singletons} observations that are either singletons or separated by a fixed effect)"
            )
            index = index[keep]
            y = y[keep]
            terms = _subset_terms(terms, keep)
    if y.size < 2:
        raise WooldidError("insufficient observations", rc=2001)
    _check_slope_terms(terms)
    if (y < 0).any():
        raise WooldidError("the dependent variable must be greater than or equal to zero", rc=459)

    w = None if w_all is None else w_all[index]
    fw = w if wtype == "fweight" else None

    # ---- step 2: standardize
    x = x_all[index]
    sd_x = _column_scale(x) if k_all else np.ones(0)
    sd_y = float(_column_scale(y[:, None])[0])
    xs = x / sd_x if k_all else x
    del x
    ys = y / sd_y

    # ---- step 3: collinear regressors
    cols = np.arange(k_all)

    def drop_collinear(cols: np.ndarray, xs: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        if cols.size == 0:
            return cols, xs
        _, flagged = _absorbed_and_collinear(terms, w, xs)
        if not flagged.any():
            return cols, xs
        names = " ".join(xnames[j] for j in cols[flagged])
        count = int(flagged.sum())
        notes.append(
            f"note: {count} variable{'s' if count > 1 else ''} omitted because of collinearity: {names}"
        )
        return cols[~flagged], xs[:, ~flagged]

    cols, xs = drop_collinear(cols, xs)

    # ---- step 4: separation
    n_separated = 0
    if (ys == 0).any():
        for step in ("regressors", "relu"):
            if step == "regressors":
                separated = _separated_by_regressors(ys, xs, terms, fw)
            else:
                separated = _separated_by_relu(ys, xs, terms)
            if separated is None:
                continue
            count = int(separated.sum())
            n_separated += count
            label = "simplex" if step == "regressors" else "ReLU"
            notes.append(f"({label} method dropped {count} separated observation{'s' if count > 1 else ''})")
            keep = ~separated
            terms = _subset_terms(terms, keep)
            fw_kept = None if fw is None else fw[keep]
            single = ~singleton_mask(terms, fw_kept)
            if single.any():
                count = int(single.sum())
                n_singletons += count
                notes.append(f"(dropped {count} singleton observation{'s' if count > 1 else ''})")
                terms = _subset_terms(terms, ~single)
                keep[np.nonzero(keep)[0][single]] = False
            index = index[keep]
            y = y[keep]
            ys = ys[keep]
            xs = xs[keep]
            if w is not None:
                w = w[keep]
                fw = w if wtype == "fweight" else None
            if y.size < 2:
                raise WooldidError("insufficient observations", rc=2001)
            _check_slope_terms(terms)
            cols, xs = drop_collinear(cols, xs)

    n = y.shape[0]
    k = cols.size
    sd_xk = sd_x[cols]

    # ---- step 5: iteratively reweighted least squares
    tol = float(spec.tol)
    inner_floor = max(1e-12, min(1e-9, 0.1 * tol))
    tol_now = max(tol, 1e-14)
    tol_before = min(tol_now, 10.0 * inner_floor)

    positive = ys > 0
    ylogy = np.zeros(n)
    ylogy[positive] = ys[positive] * np.log(ys[positive])

    mu = 0.5 * (ys + float(_wmean(ys, w)))
    mu = np.maximum(mu, np.maximum(0.05 * ys, 1e-3))
    eta = np.log(mu)

    data = np.empty((n, k + 1))
    if k:
        xs[np.abs(xs) <= _ZERO_TOL] = 0.0
        data[:, 1:] = xs
    ss_x = np.einsum("ij,ij->j", data[:, 1:], data[:, 1:])
    absorbed = np.zeros(k, dtype=bool)
    z_shift: Optional[np.ndarray] = None

    n_obs = float(w.sum()) if fw is not None else float(n)
    deviance = np.nan
    eps = np.nan
    eps_before = np.nan
    converged = False
    res = wi = root = z = None
    dropped = np.zeros(k, dtype=bool)
    b = np.zeros(k)
    for it in range(1, _MAXITER + 1):
        if not np.isfinite(mu).all():
            raise WooldidError(f"mu has infinite values on iteration {it}; aborting", rc=9003)
        wi = mu if w is None else w * mu
        z = eta - 1.0 + ys / mu
        zcol = z if z_shift is None else z - z_shift
        data[:, 0] = np.where(np.abs(zcol) <= _ZERO_TOL, 0.0, zcol)
        res = _residualize(terms, wi, data)
        if it == 1:
            # what the absorbed terms explain almost completely under the first
            # weights is treated as absorbed for good
            after = np.einsum("ij,ij->j", res, res)
            absorbed = after[1:] <= _ABSORBED_TOL_IRLS * ss_x
            if after[0] <= _ABSORBED_TOL_IRLS * float(data[:, 0] @ data[:, 0]):
                z_shift = z.copy()
                res[:, 0] = 0.0
        if absorbed.any():
            res[:, 1:][:, absorbed] = 0.0
        res[np.abs(res) <= _ZERO_TOL] = 0.0

        root = np.sqrt(wi)
        # the command tests collinearity with the weights scaled to sum to the
        # number of observations; the floor is moved to the unscaled weights
        floor = _PIVOT_FLOOR * float(wi.sum()) / n_obs
        b, dropped = _normal_solve(res[:, 1:] * root[:, None], res[:, 0] * root, floor)
        resid = res[:, 0] - res[:, 1:] @ b
        eta = z - resid
        # a diverging fit overflows here; the next iteration stops on it
        with np.errstate(over="ignore"):
            mu = np.maximum(np.exp(eta), 100.0 * _EPS)

        dev_old = deviance
        dev = float(np.sum((mu - ys) if w is None else w * (mu - ys)))
        dev += float(np.sum((ylogy - ys * eta) if w is None else w * (ylogy - ys * eta)))
        if 2.0 * dev / n < _EPS:
            dev = 0.0
        deviance = 2.0 * (0.0 if abs(dev) <= _EPS else dev)
        if deviance < 0:
            deviance = 0.0
        if it > 1:
            change = dev_old - deviance
            if deviance < 0.1 * change:
                change = deviance
            eps_before = eps
            eps = abs(change) / max(min(deviance, dev_old), 0.1)
            if eps < tol_now and (eps_before < tol_before or deviance == 0.0):
                converged = True
                break
    if not converged:
        raise WooldidError(
            f"Failed to converge in {_MAXITER} iterations (eps={eps:9.6e})", rc=430
        )

    # ---- step 6: the last weighted regression, solved by QR on the kept columns
    keep_cols = ~dropped
    xt = res[:, 1:]
    zt = res[:, 0]
    b = np.zeros(k)
    if keep_cols.any():
        b[keep_cols] = np.linalg.lstsq(xt[:, keep_cols] * root[:, None], zt * root, rcond=None)[0]
    resid = zt - xt @ b
    eta = z - resid
    with np.errstate(over="ignore"):
        mu = np.maximum(np.exp(eta), 100.0 * _EPS)

    wn = wi * (n_obs / wi.sum())
    rank = int(keep_cols.sum())

    means_x = _wmean(xs, wi) if k else np.zeros(0)
    cons_s = float(_wmean(np.log(mu), wi)) - float(means_x @ b)

    # log pseudo-likelihood of the model and of the constant-only model
    lnfact = gammaln(y + 1.0)
    log_sd = float(np.log(sd_y))
    obs_ll = np.where(positive, y * (eta + log_sd) - mu * sd_y - lnfact, -mu * sd_y)
    mean_y = float(_wmean(ys, w))
    obs_ll0 = np.where(positive, y * (np.log(mean_y) + log_sd) - mean_y * sd_y - lnfact, -mean_y * sd_y)
    ll = float(np.sum(obs_ll if w is None else obs_ll * w))
    ll_0 = float(np.sum(obs_ll0 if w is None else obs_ll0 * w))

    # absorbed degrees of freedom and clusters
    clusters = [c[index] for c in clusters_all]
    dof = absorbed_dof(terms, clusters)
    df_a = dof.df_a
    df_a_nested = dof.df_a_nested
    cl_codes: List[np.ndarray] = []
    cl_sizes: List[int] = []
    for c in clusters:
        codes, size = _cluster_codes(c)
        cl_codes.append(codes)
        cl_sizes.append(size)
    n_clust = float(min(cl_sizes)) if cl_sizes else np.nan

    rss = float(np.sum(wn * resid * resid))
    used_df = n_obs - df_a - rank - df_a_nested
    with np.errstate(invalid="ignore"):  # nan when used_df < 0
        rmse = float(np.sqrt(rss / used_df)) if used_df != 0 else float(np.sqrt(rss))

    # ---- covariance matrix (standardized scale, constant last)
    V = None
    v_cons: Optional[np.ndarray] = None
    chi2 = np.nan
    if spec.compute_vce:
        inv_xx = np.zeros((k, k))
        if rank:
            xk = xt[:, keep_cols] * np.sqrt(wn)[:, None]
            inv_xx[np.ix_(keep_cols, keep_cols)] = np.linalg.inv(xk.T @ xk)
        side = -(means_x @ inv_xx)
        corner = 1.0 / n_obs + float(means_x @ inv_xx @ means_x)
        bread = np.empty((k + 1, k + 1))
        bread[:k, :k] = inv_xx
        bread[:k, k] = side
        bread[k, :k] = side
        bread[k, k] = corner

        full = np.empty((n, k + 1))
        full[:, :k] = xt + means_x
        full[:, k] = 1.0
        score = resid * wn
        if not cl_codes:
            weight = score * score
            if fw is not None:
                weight = weight / fw
            meat = full.T @ (full * weight[:, None])
            factor = n_obs / (n_obs - 1.0)
        else:
            scores = full * score[:, None]
            meat = np.zeros((k + 1, k + 1))
            n_dims = len(cl_codes)
            for mask in range(1, 1 << n_dims):
                members = [d for d in range(n_dims) if mask >> d & 1]
                if len(members) == 1:
                    codes, size = cl_codes[members[0]], cl_sizes[members[0]]
                else:
                    codes, size = _joint_codes([cl_codes[d] for d in members], [cl_sizes[d] for d in members])
                sums = _group_sums(codes, size, scores)
                sign = 1.0 if len(members) % 2 else -1.0
                meat += sign * (sums.T @ sums)
            factor = n_clust / (n_clust - 1.0) if n_clust > 1 else np.nan
        Vs = bread @ meat @ bread * factor
        if len(cl_codes) > 1 and np.isfinite(Vs).all():
            Vs = (Vs + Vs.T) / 2.0
            lam, vec = np.linalg.eigh(Vs)
            if lam.min() < 0:
                Vs = (vec * np.maximum(lam, 0.0)) @ vec.T
        if np.isfinite(Vs).all():
            if rank:
                vkk = Vs[np.ix_(np.nonzero(keep_cols)[0], np.nonzero(keep_cols)[0])]
                vkk = (vkk + vkk.T) / 2.0
                if not _is_singular(vkk):
                    bk = b[keep_cols]
                    chi2 = float(bk @ np.linalg.solve(vkk, bk))
        else:
            Vs = np.zeros((k + 1, k + 1))
        Vk = Vs[:k, :k] / np.outer(sd_xk, sd_xk)
        Vk[dropped, :] = 0.0
        Vk[:, dropped] = 0.0
        V = np.zeros((k_all, k_all))
        V[np.ix_(cols, cols)] = (Vk + Vk.T) / 2.0
        # the constant's row of the posted matrix: its covariance with each
        # coefficient (zero at a dropped column), then its own variance; the constant
        # is only shifted by the outcome's scale, so its row needs no rescaling of its own
        border = (Vs[k, :k] + Vs[:k, k]) / 2.0 / sd_xk
        border[dropped] = 0.0
        v_cons = np.zeros(k_all + 1)
        v_cons[cols] = border
        v_cons[k_all] = Vs[k, k]
        if _post_refuses(V, v_cons[:k_all], v_cons[k_all]):
            # Stata's ereturn post puts an all-zero matrix in place of one it judges highly singular
            notes.append("warning: variance matrix is nonsymmetric or highly singular.")
            V = np.zeros((k_all, k_all))
            v_cons = np.zeros(k_all + 1)

    b_full = np.zeros(k_all)
    b_full[cols] = b / sd_xk
    omitted = np.ones(k_all, dtype=bool)
    omitted[cols] = dropped
    # a coefficient that is exactly zero with a zero variance is posted as omitted; a fit
    # without a covariance matrix cannot tell, and an estimate that happens to be exactly
    # zero is not omitted on that alone (the regression command posts a variance for it)
    if V is not None:
        omitted |= (b_full == 0) & (np.diag(V) == 0)

    sample = np.zeros(n_all, dtype=bool)
    sample[index] = True

    return EngineFit(
        b=b_full,
        V=V,
        omitted=omitted,
        xnames=xnames,
        sample=sample,
        N=int(round(n_obs)),
        df_m=float(rank),
        df_a=float(df_a),
        N_clust=n_clust,
        N_clust_list=[int(s) for s in cl_sizes],
        rss=rss,
        rmse=rmse,
        ll=ll,
        ll_0=ll_0,
        r2_p=1.0 - ll / ll_0,
        chi2=chi2,
        cons=cons_s + log_sd,
        V_cons=v_cons,
        vce=vce,
        converged=True,
        n_singletons=n_singletons,
        n_separated=n_separated,
        rank=rank,
        notes=notes,
    )

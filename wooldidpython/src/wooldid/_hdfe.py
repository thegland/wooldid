"""Absorption of high-dimensional fixed effects (and group-specific slopes).

The Stata program hands its fixed effects to ``reghdfe``/``ppmlhdfe`` through
``absorb()``.  This module provides the same operations:

* :class:`Absorber` - the weighted projection of a set of columns off the span of
  the absorbed terms;
* :func:`singleton_mask` - the iterative removal of singleton groups;
* :func:`absorbed_dof` - the degrees of freedom the absorbed terms use, counted
  with ``reghdfe``'s rules for redundant coefficients.

An absorbed term is a grouping (``i.g``), optionally with heterogeneous slopes
(``i.g#c.x`` is slopes only, ``i.g##c.x`` is intercepts and slopes).

How the projection is computed.  Every single term has a closed-form projection
(group means, or a small regression per group).  With several terms the largest
one is eliminated in closed form and the others are handled through the Schur
complement of the normal equations, which is a dense matrix with one row per
coefficient of the *other* terms; the typical panel (many units, few periods and
few levels of anything else) is therefore solved exactly.  Only when the other
terms have more than ``dense_limit`` coefficients between them does the absorber
fall back to alternating projections with conjugate-gradient acceleration.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from ._errors import WooldidError

__all__ = [
    "AbsorbTerm",
    "Absorber",
    "DofTable",
    "absorbed_dof",
    "count_components",
    "factorize",
    "is_nested",
    "level_standardised",
    "singleton_mask",
]

# number of matrix elements handled per pass when a matrix is processed in
# column blocks (bounds the size of the temporaries)
_BLOCK_ELEMENTS = 1 << 23


def factorize(values: np.ndarray) -> tuple[np.ndarray, int]:
    """Map the rows of ``values`` (1-D, or 2-D for a crossed key) to codes 0..L-1.

    Codes follow the sorted order of the distinct values, as Stata's factor
    variables do.
    """
    values = np.asarray(values)
    if values.ndim == 1:
        _, codes = np.unique(values, return_inverse=True)
    else:
        _, codes = np.unique(values, axis=0, return_inverse=True)
    codes = np.asarray(codes).reshape(-1)
    n_levels = int(codes.max()) + 1 if codes.size else 0
    return codes.astype(np.int64), n_levels


@dataclass
class AbsorbTerm:
    """One term of ``absorb()``.

    Parameters
    ----------
    codes : integer codes 0..n_levels-1, one per row.
    n_levels : number of groups.
    slopes : optional (N, S) array of continuous variables that get a
        group-specific slope.
    intercept : whether the group intercepts are absorbed (``i.g`` or ``i.g##c.x``);
        False for ``i.g#c.x``.
    name : label used in messages and in the degrees-of-freedom table.
    factors : optional; the ``absorb()`` entries this term stands for, when several
        entries on the same grouping were combined into one term (``i.g`` given twice,
        or ``i.g`` beside ``i.g#c.x``).  One tuple per entry: (position in
        ``absorb()``, whether it is an intercept, indices of its columns in
        ``slopes``).  ``reghdfe`` counts degrees of freedom entry by entry, so
        :func:`absorbed_dof` does too; the projection uses the combined term.
    count_slopes : optional (N, S) array that :func:`absorbed_dof` reads in place of
        ``slopes``.  The Stata command hands ``reghdfe`` some slopes on columns that
        span what ``slopes`` spans with the group intercepts (the dose standardised
        inside each group, :func:`level_standardised`), and ``reghdfe`` counts a slope
        where the column it is handed is not zero.  The projection uses ``slopes``.
    """

    codes: np.ndarray
    n_levels: int
    slopes: Optional[np.ndarray] = None
    intercept: bool = True
    name: str = ""
    factors: Optional[Tuple[Tuple[int, bool, Tuple[int, ...]], ...]] = None
    count_slopes: Optional[np.ndarray] = None

    def __post_init__(self) -> None:
        self.codes = np.asarray(self.codes, dtype=np.int64).reshape(-1)
        if self.slopes is not None:
            s = np.asarray(self.slopes, dtype=np.float64)
            if s.ndim == 1:
                s = s[:, None]
            self.slopes = s
        if self.count_slopes is not None:
            c = np.asarray(self.count_slopes, dtype=np.float64)
            if c.ndim == 1:
                c = c[:, None]
            if self.slopes is None or c.shape != self.slopes.shape:
                raise ValueError("count_slopes must have the shape of slopes")
            self.count_slopes = c

    @property
    def n_slopes(self) -> int:
        return 0 if self.slopes is None else self.slopes.shape[1]

    @property
    def n_coefs(self) -> int:
        """Coefficients per group: the intercept, if any, plus the slopes."""
        return (1 if self.intercept else 0) + self.n_slopes

    def subset(self, keep: np.ndarray) -> "AbsorbTerm":
        """The term restricted to the rows in ``keep``, with levels re-coded."""
        codes, n_levels = factorize(self.codes[keep])
        slopes = None if self.slopes is None else self.slopes[keep]
        count = None if self.count_slopes is None else self.count_slopes[keep]
        return AbsorbTerm(codes, n_levels, slopes, self.intercept, self.name, self.factors, count)

    def design(self) -> sp.csr_matrix:
        """Sparse design matrix of the term (intercept columns, then slopes)."""
        n = self.codes.shape[0]
        rows = np.arange(n)
        blocks = []
        if self.intercept:
            blocks.append(
                sp.csr_matrix((np.ones(n), (rows, self.codes)), shape=(n, self.n_levels))
            )
        if self.slopes is not None:
            for s in range(self.slopes.shape[1]):
                blocks.append(
                    sp.csr_matrix(
                        (self.slopes[:, s], (rows, self.codes)), shape=(n, self.n_levels)
                    )
                )
        if not blocks:
            return sp.csr_matrix((n, 0))
        return sp.hstack(blocks, format="csr")


# --------------------------------------------------------------------------- one term
def _group_pinv(gram: np.ndarray, scale: np.ndarray) -> np.ndarray:
    """Pseudo-inverses of a stack of per-group Gram matrices.

    ``gram`` is (L, S, S).  ``scale`` (L, S) is the weighted sum of squares of each
    variable before any centring; a variable whose centred sum of squares is
    negligible next to it does not vary inside the group and gets no slope there.
    Directions that are collinear inside a group are dropped as well.
    """
    n_groups, n_s, _ = gram.shape
    diag = np.einsum("gaa->ga", gram)
    live = (diag > 1e-24 * scale) & (scale > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        d = np.where(live, 1.0 / np.sqrt(np.where(live, diag, 1.0)), 0.0)
    if n_s == 1:
        return (d * d)[:, :, None]
    eq = gram * d[:, :, None] * d[:, None, :]
    lam, vec = np.linalg.eigh(eq)
    top = lam.max(axis=1, keepdims=True)
    ok = lam > 1e-12 * np.maximum(top, np.finfo(float).tiny)
    inv_lam = np.where(ok, 1.0 / np.where(ok, lam, 1.0), 0.0)
    inv = np.einsum("gak,gk,gbk->gab", vec, inv_lam, vec)
    return inv * d[:, :, None] * d[:, None, :]


class _TermProjection:
    """Weighted projection on one absorbed term, in closed form.

    The projection is ``D @ (B @ M)``: ``D`` (N x n_cols, sparse) is the design of
    the term and ``B`` (n_cols x N, sparse) is the generalised inverse of
    ``D'WD`` times ``D'W``.  With an intercept the slope variables are centred
    inside each group, which leaves the span unchanged and makes ``D'WD`` block
    diagonal with the group totals in one block.
    """

    def __init__(self, term: AbsorbTerm, weights: Optional[np.ndarray]) -> None:
        codes = term.codes
        n = codes.shape[0]
        n_levels = term.n_levels
        w = np.ones(n) if weights is None else weights
        n_s = term.n_slopes
        q = term.n_coefs
        self.n_cols = n_levels * q
        self.codes = codes
        self.plain = term.intercept and n_s == 0

        wsum = np.bincount(codes, weights=w, minlength=n_levels)
        with np.errstate(divide="ignore", invalid="ignore"):
            inv_wsum = np.where(wsum > 0, 1.0 / np.where(wsum > 0, wsum, 1.0), 0.0)

        z_cols = []
        if term.intercept:
            z_cols.append(np.ones(n))
        if n_s:
            x = term.slopes
            raw = np.empty((n_levels, n_s))
            xc = np.empty((n, n_s))
            for a in range(n_s):
                raw[:, a] = np.bincount(codes, weights=w * x[:, a] * x[:, a], minlength=n_levels)
                if term.intercept:
                    mean = np.bincount(codes, weights=w * x[:, a], minlength=n_levels) * inv_wsum
                    xc[:, a] = x[:, a] - mean[codes]
                else:
                    xc[:, a] = x[:, a]
            gram = np.empty((n_levels, n_s, n_s))
            for a in range(n_s):
                for b in range(a, n_s):
                    g = np.bincount(codes, weights=w * xc[:, a] * xc[:, b], minlength=n_levels)
                    gram[:, a, b] = g
                    gram[:, b, a] = g
            ginv = _group_pinv(gram, raw)
            z_cols.extend(xc[:, a] for a in range(n_s))

        if q == 0:
            self.D = sp.csr_matrix((n, 0))
            self.B = sp.csr_matrix((0, n))
            return

        z = np.column_stack(z_cols) if q > 1 else z_cols[0][:, None]
        indices = (codes[:, None] + n_levels * np.arange(q)[None, :]).ravel()
        indptr = np.arange(0, n * q + 1, q)
        self.D = sp.csr_matrix((z.ravel(), indices, indptr), shape=(n, self.n_cols))
        dtw = sp.csr_matrix(
            ((z * w[:, None]).ravel(), indices, indptr), shape=(n, self.n_cols)
        ).T.tocsr()

        # generalised inverse of D'WD: block diagonal across groups
        g_idx = np.arange(n_levels)
        rows, cols, vals = [], [], []
        off = 0
        if term.intercept:
            rows.append(g_idx)
            cols.append(g_idx)
            vals.append(inv_wsum)
            off = 1
        for a in range(n_s):
            for b in range(n_s):
                rows.append((off + a) * n_levels + g_idx)
                cols.append((off + b) * n_levels + g_idx)
                vals.append(ginv[:, a, b])
        ginv_block = sp.csr_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(self.n_cols, self.n_cols),
        )
        self.B = (ginv_block @ dtw).tocsr()

    def fitted(self, M: np.ndarray) -> np.ndarray:
        """The projection of the columns of ``M`` on the term."""
        coef = self.B @ M
        if self.plain:
            return coef[self.codes]
        return self.D @ coef

    def annihilate(self, M: np.ndarray) -> np.ndarray:
        """``M`` minus its projection on the term (``M`` is modified in place)."""
        M -= self.fitted(M)
        return M


# --------------------------------------------------------------------------- absorber
@dataclass
class Absorber:
    """Weighted projection off the span of a list of absorbed terms.

    ``residualize(M)`` returns ``M - P M`` where ``P`` is the weighted
    least-squares projection onto the absorbed design.

    Parameters
    ----------
    terms : the absorbed terms.
    weights : (N,) non-negative weights, or None.
    tol : stopping tolerance of the iterative solver: the size of one more
        sweep's correction relative to the size of the column.  The distance to
        the exact residual is larger than that by a factor that grows with how
        slowly the alternating projections converge, which is why the default
        is far below the accuracy wanted.  The direct solvers do not use it.
    maxiter : iteration cap of the iterative solver.
    dense_limit : the direct solver is used while the terms other than the
        largest have at most this many coefficients between them.

    After a call to ``residualize``, ``method`` says which solver ran
    (``"none"``, ``"single"``, ``"schur"`` or ``"map"``), and ``converged`` and
    ``iterations`` describe the iterative solver's last run.
    """

    terms: Sequence[AbsorbTerm]
    weights: Optional[np.ndarray] = None
    tol: float = 1e-14
    maxiter: int = 100_000
    dense_limit: int = 3000
    method: str = field(default="", init=False, repr=False)
    converged: bool = field(default=True, init=False, repr=False)
    iterations: int = field(default=0, init=False, repr=False)
    _projections: Optional[List[_TermProjection]] = field(default=None, init=False, repr=False)
    _schur: Optional[tuple] = field(default=None, init=False, repr=False)

    def __post_init__(self) -> None:
        self.terms = list(self.terms)
        if self.weights is not None:
            self.weights = np.asarray(self.weights, dtype=np.float64).reshape(-1)

    # ------------------------------------------------------------------ helpers
    @property
    def n_columns(self) -> int:
        """Number of coefficients in the absorbed design."""
        return sum(t.n_levels * t.n_coefs for t in self.terms)

    def with_weights(self, weights: Optional[np.ndarray]) -> "Absorber":
        """A copy of the absorber under different weights (used by IRLS)."""
        return Absorber(self.terms, weights, self.tol, self.maxiter, self.dense_limit)

    def _prepare(self) -> None:
        if self._projections is not None:
            return
        self._projections = [_TermProjection(t, self.weights) for t in self.terms]
        sizes = [p.n_cols for p in self._projections]
        if len(self.terms) == 1:
            self.method = "single"
            return
        pivot = int(np.argmax(sizes))
        if sum(sizes) - sizes[pivot] <= self.dense_limit:
            self.method = "schur"
            self._setup_schur(pivot)
        else:
            self.method = "map"

    # ------------------------------------------------------------------ main
    def residualize(self, M: np.ndarray) -> np.ndarray:
        """Residuals of the columns of ``M`` from the weighted projection on the terms.

        ``M`` is (N,) or (N, K) of any real dtype and is not modified; the result
        is float64.
        """
        M = np.asarray(M)
        one_d = M.ndim == 1
        if one_d:
            M = M[:, None]
        n, k = M.shape
        out = np.empty((n, k), dtype=np.float64)
        if not self.terms or k == 0 or n == 0:
            out[...] = M
            self.method = "none"
            return out[:, 0] if one_d else out
        self._prepare()
        if self.method == "single":
            solve = self._solve_single
        elif self.method == "schur":
            solve = self._solve_schur
        else:
            solve = self._solve_map
            self.converged = True
            self.iterations = 0
        step = max(1, min(k, _BLOCK_ELEMENTS // n))
        for a in range(0, k, step):
            b = min(a + step, k)
            block = np.array(M[:, a:b], dtype=np.float64, order="C")
            out[:, a:b] = solve(block)
        return out[:, 0] if one_d else out

    def _solve_single(self, block: np.ndarray) -> np.ndarray:
        return self._projections[0].annihilate(block)

    # ------------------------------------------------------------------ direct solver
    def _setup_schur(self, pivot: int) -> None:
        """Factor the normal equations of the non-pivot terms after sweeping the pivot.

        With ``R1`` the residual maker of the pivot term and ``D2`` the stacked
        design of the others, the matrix ``S = D2'W R1 D2`` is formed from sparse
        products and its generalised inverse is kept as an eigen-decomposition of
        the equilibrated matrix (``S`` is rank deficient by construction: every
        further set of intercepts repeats the constant, and so on).
        """
        p1 = self._projections[pivot]
        others = [p for g, p in enumerate(self._projections) if g != pivot]
        d2 = sp.hstack([p.D for p in others], format="csr")
        if self.weights is None:
            e = d2.T.tocsr()
        else:
            e = (sp.diags(self.weights) @ d2).T.tocsr()
        s0 = (e @ d2).toarray()
        s = s0 - ((e @ p1.D) @ (p1.B @ d2)).toarray()
        s = (s + s.T) / 2.0
        diag0 = np.diag(s0)
        diag = np.diag(s)
        # a column the pivot term explains completely leaves nothing to project on
        live = (diag > 1e-13 * diag0) & (diag0 > 0)
        scale = np.where(live, 1.0 / np.sqrt(np.where(live, diag, 1.0)), 0.0)
        lam, vec = np.linalg.eigh(s * scale[:, None] * scale[None, :])
        if lam.size:
            ok = lam > 1e-12 * max(lam.max(), np.finfo(float).tiny)
        else:
            ok = np.zeros(0, dtype=bool)
        self._schur = (p1, d2, e, vec[:, ok] * scale[:, None], 1.0 / lam[ok])

    def _solve_schur(self, block: np.ndarray) -> np.ndarray:
        p1, d2, e, v, inv_lam = self._schur
        m1 = p1.annihilate(block)
        # the second pass removes the round-off the first one leaves
        for _ in range(2):
            rhs = e @ m1
            coef = v @ ((v.T @ rhs) * inv_lam[:, None])
            m1 -= p1.annihilate(d2 @ coef)
        return m1

    # ------------------------------------------------------------------ iterative solver
    def _sweep(self, y: np.ndarray) -> np.ndarray:
        """One symmetric pass of the single-term projections; returns a new array."""
        out = y.copy()
        projections = self._projections
        order = list(range(len(projections))) + list(range(len(projections) - 2, -1, -1))
        for g in order:
            projections[g].annihilate(out)
        return out

    def _wdot(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        if self.weights is None:
            return np.einsum("ij,ij->j", a, b)
        return np.einsum("i,ij,ij->j", self.weights, a, b)

    def _solve_map(self, block: np.ndarray) -> np.ndarray:
        """Alternating projections accelerated by conjugate gradients.

        The symmetric sweep ``T`` is self-adjoint in the weighted inner product
        and its fixed points are the vectors orthogonal to every absorbed term,
        so conjugate gradients on ``(I - T) z = (I - T) y`` give the part ``z``
        of ``y`` that the terms explain.  Each column carries its own step sizes
        and stops on its own: the size of one sweep's correction, relative to
        the size of the column, has to fall to ``tol``.
        """
        norm = self._wdot(block, block)
        floor = self.tol * self.tol * norm
        # the recurrence for the correction drifts away from the true correction,
        # so each pass restarts from the true one of the current iterate
        for _ in range(4):
            swept = self._sweep(block)
            r = block - swept
            ssr = self._wdot(r, r)
            if not (ssr > floor).any():
                return swept
            self._cg_pass(block, r, ssr, floor)
            if not self.converged:
                break
        # a closing sweep leaves the result exactly orthogonal to the last terms
        out = self._sweep(block)
        r = block - out
        # round-off can keep the correction above a very small tolerance; that
        # is not a failure while the correction is negligible
        accept = max(100.0 * self.tol, 1e-10) ** 2
        if (self._wdot(r, r) > accept * norm).any():
            self.converged = False
        return out

    def _cg_pass(self, y: np.ndarray, r: np.ndarray, ssr: np.ndarray, floor: np.ndarray) -> None:
        """Conjugate-gradient iterations on the columns of ``y``, in place.

        ``r`` is ``y`` minus its sweep and ``ssr`` the weighted squared norm of
        ``r``; a column is finished once ``ssr`` is at or below ``floor``.  A
        finished column is frozen (iterating on it further would divide
        round-off by round-off), and when half of the working columns are
        finished they are written back and dropped from the working arrays, so
        that late iterations cost only as much as the columns that need them.
        """
        cols = np.nonzero(ssr > floor)[0]
        if cols.size == 0:
            return
        whole = cols.size == y.shape[1]
        work = y if whole else y[:, cols]
        r = r if whole else r[:, cols]
        ssr = ssr[cols]
        floor = floor[cols]
        u = r.copy()
        best = ssr.copy()
        stalled = np.zeros(cols.size, dtype=np.int64)
        active = np.ones(cols.size, dtype=bool)
        it = 0
        while True:
            it += 1
            v = u - self._sweep(u)
            uv = self._wdot(u, v)
            go = active & (uv > 0)
            alpha = np.where(go, ssr / np.where(go, uv, 1.0), 0.0)
            work -= u * alpha
            r -= v * alpha
            ssr_new = self._wdot(r, r)
            beta = np.where(go, ssr_new / np.where(go, ssr, 1.0), 0.0)
            u *= beta
            u += r
            ssr = ssr_new
            # round-off puts a floor under the correction: stop a column whose
            # correction no longer falls
            better = ssr < 0.25 * best
            best = np.where(better, ssr, best)
            stalled = np.where(better, 0, stalled + 1)
            active = go & (ssr > floor) & (stalled < 30)
            self.iterations = max(self.iterations, it)
            if not active.any():
                break
            if it >= self.maxiter:
                self.converged = False
                break
            if 2 * int(active.sum()) <= active.size:
                if not whole:
                    y[:, cols] = work
                keep = np.nonzero(active)[0]
                cols = cols[keep]
                whole = False
                work, r, u = work[:, keep], r[:, keep], u[:, keep]
                ssr, floor, best, stalled = ssr[keep], floor[keep], best[keep], stalled[keep]
                active = np.ones(keep.size, dtype=bool)
        if not whole:
            y[:, cols] = work


# --------------------------------------------------------------------------- singletons
def singleton_mask(
    terms: Sequence[AbsorbTerm], fweights: Optional[np.ndarray] = None
) -> np.ndarray:
    """Rows that survive the removal of singleton groups.

    A row that is alone in its group of any absorbed term (slope-only terms
    included) is dropped, and the removal is repeated until no group of any term
    is left with one row, as ``reghdfe`` does.  Under frequency weights a group is
    a singleton when its weights sum to one.
    """
    if not terms:
        n = 0 if fweights is None else np.asarray(fweights).shape[0]
        return np.ones(n, dtype=bool)
    n = terms[0].codes.shape[0]
    keep = np.ones(n, dtype=bool)
    alive = np.ones(n) if fweights is None else np.asarray(fweights, dtype=np.float64).copy()
    n_terms = len(terms)
    remaining = n_terms
    i = 0
    while remaining:
        term = terms[i % n_terms]
        i += 1
        counts = np.bincount(term.codes, weights=alive, minlength=term.n_levels)
        single = counts == 1
        if single.any():
            drop = single[term.codes] & keep
            keep[drop] = False
            alive[drop] = 0.0
            remaining = n_terms - 1
        else:
            remaining -= 1
    return keep


# --------------------------------------------------------------------------- degrees of freedom
def is_nested(codes: np.ndarray, n_levels: int, within: np.ndarray) -> bool:
    """Whether every group of ``codes`` lies inside a single value of ``within``."""
    within = np.asarray(within)
    if within.ndim != 1 or within.dtype.kind not in "iub":
        within, _ = factorize(within)
    first = np.zeros(n_levels, dtype=within.dtype)
    first[codes] = within
    return bool(np.array_equal(first[codes], within))


def count_components(codes_a: np.ndarray, n_a: int, codes_b: np.ndarray, n_b: int) -> int:
    """Connected components of the bipartite graph linking two groupings.

    Levels with no rows are not counted.  This is the number of redundant
    coefficients between two sets of group intercepts ("mobility groups").
    """
    n = codes_a.shape[0]
    graph = sp.coo_matrix(
        (np.ones(n, dtype=np.int8), (codes_a, n_a + codes_b)), shape=(n_a + n_b, n_a + n_b)
    )
    n_comp, _ = connected_components(graph, directed=False)
    empty = int((np.bincount(codes_a, minlength=n_a) == 0).sum())
    empty += int((np.bincount(codes_b, minlength=n_b) == 0).sum())
    return int(n_comp) - empty


@dataclass
class DofTable:
    """Degrees of freedom absorbed by each extended term (``reghdfe``'s ``e(dof_table)``).

    An extended term is one set of coefficients: the intercepts of a term, or
    one of its slopes.  ``levels`` is the number of coefficients, ``redundant``
    how many of them do not use a degree of freedom, ``exact`` whether that
    count is exact rather than a lower bound, ``nested`` whether the intercepts
    are nested in a cluster variable.
    """

    names: List[str]
    levels: np.ndarray
    redundant: np.ndarray
    exact: np.ndarray
    nested: np.ndarray

    @property
    def df_a_initial(self) -> int:
        return int(self.levels.sum())

    @property
    def df_a_redundant(self) -> int:
        return int(self.redundant.sum())

    @property
    def df_a(self) -> int:
        """Degrees of freedom the absorbed terms use."""
        return self.df_a_initial - self.df_a_redundant

    @property
    def df_a_nested(self) -> int:
        """Coefficients of the intercepts that are nested in a cluster variable."""
        return int(self.levels[self.nested].sum())


def level_standardised(
    x: np.ndarray, codes: np.ndarray, weights: Optional[np.ndarray], powers: int, cutoff: float
) -> np.ndarray:
    """Powers of ``x`` standardised inside each group: an (N, powers) array.

    These are the columns the Stata command writes for the slopes of its absorbed
    by-group dose controls (its ``wooldid_ccabs``).  Inside a group, ``z1`` is ``x``
    less its weighted mean, divided by its weighted standard deviation there, and
    ``zk`` is ``z1**k`` less its weighted mean.  With the group intercepts they span
    what the raw powers span.  Test variation relative to the group's own magnitude.
    The sample-wide ``cutoff`` only chooses the constant for a flat group, 1 or 0.
    """
    x = np.asarray(x, dtype=np.float64)
    codes = np.asarray(codes, dtype=np.int64)
    w = np.ones(x.shape[0]) if weights is None else np.asarray(weights, dtype=np.float64)
    n = int(codes.max()) + 1 if codes.size else 0
    sw = np.bincount(codes, weights=w, minlength=n)
    lo = np.full(n, np.inf)
    hi = np.full(n, -np.inf)
    np.minimum.at(lo, codes, x)
    np.maximum.at(hi, codes, x)
    top = np.maximum(np.abs(lo), np.abs(hi))
    const = (top > cutoff).astype(np.float64)[codes]
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        # Use a local origin when the level is large relative to the spread.
        # Extreme units also need rescaling before the second moment is formed.
        anchor = np.where(hi - lo < 1e-4 * top, lo, 0.0)
        scale = np.where((top > 0) & ((top < 1e-100) | (top > 1e100)), top, 1.0)
        shifted = (x - anchor[codes]) / scale[codes]
        z1 = shifted - (np.bincount(codes, weights=w * shifted, minlength=n) / sw)[codes]
        sd = np.sqrt(np.bincount(codes, weights=w * z1**2, minlength=n) / sw)
        if not np.isfinite(z1).all() or not np.isfinite(sd[codes]).all() or np.any((lo < hi) & (sd == 0)):
            raise WooldidError(
                "Error: could not standardize a continuous control within a group. "
                "Check the scale of the control and the weights.", rc=459,
            )
        vary = ((lo < hi) & (sd > 1e-12 * (top / scale)))[codes]
        z1 = np.where(vary, z1 / sd[codes], const)
        out = [z1]
        for k in range(2, powers + 1):
            zk = np.where(vary, z1 ** k, const)
            mean = (np.bincount(codes, weights=w * np.where(vary, zk, 0.0), minlength=n) / sw)[codes]
            out.append(np.where(vary, zk - mean, zk))
    return np.column_stack(out)


def _slope_scale(x: np.ndarray) -> np.ndarray:
    """Column standard deviations with a floor of 1e-3 (the scale reghdfe divides by)."""
    n = x.shape[0]
    total = x.sum(axis=0)
    var = (np.einsum("ij,ij->j", x, x) - total * total / n) / max(n - 1, 1)
    return np.maximum(np.sqrt(np.maximum(var, 0.0)), 1e-3)


def _flat_slopes(term: AbsorbTerm) -> np.ndarray:
    """Per slope variable, the number of groups in which it cannot identify a slope.

    With an intercept that is a group in which the variable is constant; without
    one, a group in which it is zero.  The comparison is made on the variable
    divided by its standard deviation, with a threshold of 1e-6.  The columns read
    are ``count_slopes`` when the term has them: the ones ``reghdfe`` is handed.
    """
    codes = term.codes
    counts = np.bincount(codes, minlength=term.n_levels)
    present = counts > 0
    starts = np.concatenate(([0], np.cumsum(counts[present])[:-1]))
    order = np.argsort(codes, kind="stable")
    cols = term.slopes if term.count_slopes is None else term.count_slopes
    x = (cols / _slope_scale(cols))[order]
    lo = np.minimum.reduceat(x, starts, axis=0)
    hi = np.maximum.reduceat(x, starts, axis=0)
    if term.intercept:
        flat = (hi - lo) <= 1e-6
    else:
        flat = (np.abs(lo) + np.abs(hi)) <= 1e-6
    return flat.sum(axis=0)


def _entries(terms: Sequence[AbsorbTerm]) -> List[AbsorbTerm]:
    """The ``absorb()`` entries behind ``terms``, one term each, in ``absorb()`` order.

    Only when every term records its entries; otherwise the terms are taken as given.
    """
    if not terms or any(t.factors is None for t in terms):
        return list(terms)
    out: List[Tuple[int, AbsorbTerm]] = []
    for t in terms:
        for pos, intercept, cols in t.factors:
            slopes = t.slopes[:, list(cols)] if cols and t.slopes is not None else None
            count = t.count_slopes[:, list(cols)] if slopes is not None and t.count_slopes is not None else None
            out.append((pos, AbsorbTerm(t.codes, t.n_levels, slopes, intercept, t.name, count_slopes=count)))
    out.sort(key=lambda item: item[0])
    return [t for _, t in out]


def absorbed_dof(
    terms: Sequence[AbsorbTerm], clusters: Sequence[np.ndarray] = ()
) -> DofTable:
    """Count the degrees of freedom the absorbed terms use, as ``reghdfe`` does.

    The rules are those of ``dofadjustments(all)``:

    * intercepts nested in a cluster variable use no degree of freedom;
    * of the remaining sets of intercepts, each one after the first has at
      least one redundant coefficient (the first one too when some set is
      nested in a cluster variable);
    * for every pair of remaining sets of intercepts, the later one has at
      least as many redundant coefficients as the two groupings have connected
      components;
    * a slope is redundant in every group where its variable is constant (with
      an intercept) or zero (without).

    ``terms`` must describe the estimation sample (after singletons are dropped).
    Terms that record the ``absorb()`` entries they combine (``AbsorbTerm.factors``)
    are counted entry by entry, in ``absorb()`` order, as ``reghdfe`` counts them.
    """
    terms = _entries(terms)
    names: List[str] = []
    levels: List[int] = []
    owner: List[int] = []
    is_intercept: List[bool] = []
    for g, term in enumerate(terms):
        present = int((np.bincount(term.codes, minlength=term.n_levels) > 0).sum())
        label = term.name or f"term{g + 1}"
        if term.intercept:
            names.append(label)
            levels.append(present)
            owner.append(g)
            is_intercept.append(True)
        for s in range(term.n_slopes):
            names.append(f"{label}#slope{s + 1}")
            levels.append(present)
            owner.append(g)
            is_intercept.append(False)

    n_ext = len(names)
    k = np.asarray(levels, dtype=np.int64)
    m = np.zeros(n_ext, dtype=np.int64)
    exact = np.zeros(n_ext, dtype=bool)
    nested = np.zeros(n_ext, dtype=bool)
    active = [i for i in range(n_ext) if is_intercept[i]]

    # intercepts nested in a cluster variable
    for cluster in clusters:
        if not active:
            break
        cl_codes, _ = factorize(cluster)
        for i in list(active):
            term = terms[owner[i]]
            if is_nested(term.codes, term.n_levels, cl_codes):
                m[i] = k[i]
                exact[i] = nested[i] = True
                active.remove(i)
    any_nested = bool(nested.any())

    # one redundant coefficient for every set of intercepts after the first
    if len(active) > 1 or (active and any_nested):
        for pos, i in enumerate(active):
            if pos == 0 and not any_nested:
                continue
            m[i] = 1
    if active:
        exact[active[0]] = True

    # connected components, pair by pair
    first_pair = True
    for a in range(len(active)):
        for b in range(a + 1, len(active)):
            ta, tb = terms[owner[active[a]]], terms[owner[active[b]]]
            comps = count_components(ta.codes, ta.n_levels, tb.codes, tb.n_levels)
            j = active[b]
            m[j] = max(m[j], comps)
            if first_pair:
                exact[j] = True
                first_pair = False

    # slopes that are flat inside a group
    pos = 0
    for term in terms:
        if term.intercept:
            pos += 1
        if term.n_slopes:
            flat = _flat_slopes(term)
            if flat.sum():
                m[pos : pos + term.n_slopes] = flat
            pos += term.n_slopes

    return DofTable(names, k, m, exact, nested)

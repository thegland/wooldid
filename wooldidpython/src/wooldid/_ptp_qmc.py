"""Deterministic Genz lattice integration for pretrendtest's large blocks.

This follows wooldid_ptpqmc in the Stata implementation, including pivot order,
MINSTD shifts, lattice sizes and the error gates. It never consumes the session RNG.
Besides the size and the minimum detectable trends, :func:`analyse` returns why a
value was withheld and the moments of the coefficients among the draws that pass
the pre-test (wooldid_ptpsvm and the moment pass of wooldid_ptpqmc).
"""

from functools import lru_cache
from typing import Sequence, Tuple

import numpy as np
from scipy import fft, optimize, special

__all__ = ["diagnostics", "analyse"]

_SHIFTS = 10
_LATTICES = 5


def _prime(n):
    for p in range(int(n), 1, -1):
        if all(p % f for f in range(2, int(np.sqrt(p)) + 1)):
            return p


@lru_cache(maxsize=32)
def _lattice(d, p):
    """Component-by-component Korobov construction, with Stata's tie rule."""
    factors, x, f = [], p - 1, 2
    while f * f <= x:
        if x % f == 0:
            factors.append(f)
            while x % f == 0:
                x //= f
        f += 1
    if x > 1:
        factors.append(x)
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // f, p) != 1 for f in factors))
    n = (p - 1) // 2
    pm = np.ones(n, dtype=np.int64)
    for j in range(1, n):
        pm[j] = g * pm[j - 1] % p
    pm = np.minimum(pm, p - pm)
    c = (pm / p) ** 2 - pm / p + 1 / 6
    nf = 1 << (2 * n - 1).bit_length()
    fc = fft.rfft(c, nf)
    z, q, w = np.ones(d, dtype=np.int64), np.ones(n), 0
    for s in range(2, d + 1):
        rc = c[(w - np.arange(n)) % n]
        q *= 1 + (1 if s <= 3 else .8 ** (s - 3)) * rc
        lin = fft.irfft(fc * fft.rfft(q, nf), nf)
        cv = lin[:n] + np.r_[lin[n:2 * n - 1], 0.]
        ix = np.flatnonzero(cv <= cv.min() + 1e-9 * np.abs(cv).max())
        w = ix[np.argmin(pm[ix])]
        z[s - 1] = pm[w]
    points = (z[:, None] * np.arange(1, p + 1) % p) / p
    points.flags.writeable = False
    return points


def _folded(points, shift):
    """The lattice shifted by one row of the shifts and folded by the tent transform."""
    return np.abs(2 * ((points + shift[:, None]) % 1) - 1)


def _shift_means(A, lo, hi, points, shifts):
    k = len(lo)
    means = np.empty(len(shifts))
    y = np.zeros((k - 1, points.shape[1]))
    for r, shift in enumerate(shifts):
        x = _folded(points, shift)
        low = special.ndtr(lo[0])
        prob = np.full(points.shape[1], special.ndtr(hi[0]) - low)
        y[0] = np.nan_to_num(special.ndtri(low + x[0] * prob), posinf=0, neginf=0)
        for i in range(1, k):
            center = A[i, :i] @ y[:i]
            low = special.ndtr(lo[i] - center)
            width = special.ndtr(hi[i] - center) - low
            prob *= width
            if i < k - 1:
                y[i] = np.nan_to_num(special.ndtri(low + x[i] * width), posinf=0, neginf=0)
        means[r] = prob.mean()
    return 1 - means.mean(), 3 * means.std(ddof=1) / np.sqrt(len(shifts))


def _shift_moments(A, lo, hi, points, shifts):
    """For each shift (row): ``P(lo <= X <= hi)`` and ``E[Y 1{lo <= X <= hi}]`` (k columns),
    ``X = L Y`` with ``Y`` standard normal, on the same points and scaling as
    :func:`_shift_means` (Stata's wooldid_ptpsvm).  The first k-1 coordinates are the drawn
    values weighted by the point's probability; the last is integrated in closed form, the
    density at its lower limit minus the density at its upper, times the probability of the
    first k-1 intervals."""
    k = len(lo)
    p = points.shape[1]
    out = np.zeros((len(shifts), 1 + k))
    y = np.zeros((k - 1, p))
    for r, shift in enumerate(shifts):
        x = _folded(points, shift)
        low = special.ndtr(lo[0])
        prob = np.full(p, special.ndtr(hi[0]) - low)
        y[0] = np.nan_to_num(special.ndtri(low + x[0] * prob), posinf=0, neginf=0)
        last = np.zeros(p)
        for i in range(1, k):
            center = A[i, :i] @ y[:i]
            low = special.ndtr(lo[i] - center)
            width = special.ndtr(hi[i] - center) - low
            if i == k - 1:
                last = prob * (_density(lo[i] - center) - _density(hi[i] - center))
            prob = prob * width
            if i < k - 1:
                y[i] = np.nan_to_num(special.ndtri(low + x[i] * width), posinf=0, neginf=0)
        out[r, 0] = prob.sum() / p
        out[r, 1:k] = (y @ prob) / p
        out[r, k] = last.sum() / p
    return out


def _density(x):
    return np.exp(-0.5 * x * x) / np.sqrt(2.0 * np.pi)


def diagnostics(S, m, crit, se, levels):
    """Return the null rejection probability and minimum detectable trends."""
    return analyse(S, m, crit, se, levels)[0]


def analyse(S, m, crit, se, levels: Sequence[float], moments: bool = False) -> Tuple[np.ndarray, str, np.ndarray]:
    """The individual-coefficient pre-test above four coefficients (Stata's wooldid_ptpqmc).

    Returns ``(out, why, mom)``. ``out`` is the size, then the minimum detectable trend of
    each level in ``levels`` (percent), missing where not computed. ``why`` says why a value
    is missing: ``"sing"`` (a conditional variance at or below 1e-10: S is singular), ``"acc"``
    (an error estimate above 1e-4) or ``""``. With ``moments``, ``mom`` has one row per level:
    P(pass) at the level's trend, its error estimate, E[b | pass] (k values, in the order of
    S) and their error estimates, all missing where the trend is; at a trend of 0 they are
    1 - size and 0. Otherwise they come from a pass after every root is found, at the trend,
    on the lattice the root was found on and on the larger lattices in turn while an error
    estimate of E[b | pass], in standard deviations of that coefficient, exceeds 1e-4.
    """
    k = len(m)
    m = np.asarray(m, dtype=np.float64)
    out = np.full(1 + len(levels), np.nan)
    mom = np.full((len(levels), 2 + 2 * k), np.nan)
    why = ""
    sd = np.sqrt(np.diag(S))
    if not np.all(np.isfinite(sd)) or np.any(sd <= 0):
        return out, why, mom
    R = S / np.outer(sd, sd)
    np.fill_diagonal(R, 1.)
    order, L = np.arange(k), np.zeros((k, k))
    for j in range(k):
        cv = np.diag(R)[j:] - np.sum(L[j:, :j] ** 2, axis=1)
        if not np.all(np.isfinite(cv)):
            return out, "sing", mom
        i = np.flatnonzero(cv >= cv.max() - 1e-12)[0]
        if cv[i] <= 1e-10:
            return out, "sing", mom
        im = j + i
        order[[j, im]] = order[[im, j]]
        R[[j, im], :] = R[[im, j], :]
        R[:, [j, im]] = R[:, [im, j]]
        L[[j, im], :j] = L[[im, j], :j]
        L[j, j] = np.sqrt(cv[i])
        L[j + 1:, j] = (R[j + 1:, j] - L[j + 1:, :j] @ L[j, :j]) / L[j, j]
    dg = np.diag(L)
    A, mz = L / dg[:, None], m[order] / sd[order] / dg
    lo, hi = -crit / dg, crit / dg
    shifts = np.empty((_SHIFTS, k - 1))
    x = 20260907
    for i in range(_SHIFTS):
        for j in range(k - 1):
            x = 48271 * x % 2147483647
            shifts[i, j] = x / 2147483647
    lattices = {}

    def points(j):
        return _lattice(k - 1, _prime(2 ** (12 + j)))

    def lattice(j):
        if j not in lattices:
            size, error = _shift_means(A, lo, hi, points(j), shifts)
            lattices[j] = points(j), size, error
        return lattices[j]

    for js in range(_LATTICES):
        _, size, error = lattice(js)
        if not np.isfinite(size):
            return out, why, mom
        if error <= 2.5e-5:
            break
    if error > 1e-4:
        return out, "acc", mom
    out[0] = size
    found_on = [None] * len(levels)
    for l, level in enumerate(levels):
        target = level / 100
        if target <= size:
            out[l + 1] = 0.
            continue
        root, rate, root_error = np.nan, np.nan, np.nan
        for j in range(js, _LATTICES):
            pts, this_size, _ = lattice(j)
            if this_size >= target:
                break

            def evaluate(g, pts=pts):
                return _shift_means(A, lo - g * mz, hi - g * mz, pts, shifts)

            low, high = 0., 16 * se if not np.isfinite(root) else max(root * 1.001, se)
            for _ in range(60):
                if evaluate(high)[0] >= target:
                    break
                high *= 2
            else:
                break
            try:
                root = optimize.brentq(lambda g: evaluate(g)[0] - target, low, high,
                                       xtol=1e-8 * se, rtol=4 * np.finfo(float).eps)
            except (ValueError, RuntimeError):
                break
            rate, root_error = evaluate(root)
            found_on[l] = j
            if root_error <= 2.5e-5:
                break
        if not np.isfinite(root):
            continue
        if abs(rate - target) < 1e-4 and root_error <= 1e-4:
            out[l + 1] = root
        else:
            why = "acc"
    if not moments:
        return out, why, mom
    # In the standardized, ordered variables Z = (b[o] - g m[o]) / sd[o] = L Y, so
    # E[Z 1{pass}] = L E[Y 1{pass}]; the ratio to P(pass) is taken over the shift means and
    # its error estimate from the linearized ratio (Z_r - Zm P_r) / P across the shifts r
    M = _SHIFTS
    for l in range(len(levels)):
        g = out[l + 1]
        if not np.isfinite(g):
            continue
        if g == 0:
            mom[l, 0], mom[l, 1] = 1 - out[0], lattice(js)[2]
            mom[l, 2:] = 0.
            continue
        for j in range(found_on[l], _LATTICES):
            W = _shift_moments(A, lo - g * mz, hi - g * mz, points(j), shifts)
            if not np.all(np.isfinite(W)):
                break
            Pm = W[:, 0].mean()
            if Pm <= 0:
                break
            D = W[:, 1:1 + k] @ (A * dg[:, None]).T
            Zm = D.mean(axis=0) / Pm
            Q = (D - W[:, :1] * Zm) / Pm
            ez = 3 * np.sqrt(Q.var(axis=0, ddof=1) / M)
            mom[l, 0], mom[l, 1] = Pm, 3 * np.sqrt(W[:, 0].var(ddof=1) / M)
            if ez.max() <= 1e-4:
                mom[l, 2 + order] = g * m[order] + sd[order] * Zm
                mom[l, 2 + k + order] = sd[order] * ez
                break
        if not np.isfinite(mom[l, 2]):
            why = "acc"
    return out, why, mom

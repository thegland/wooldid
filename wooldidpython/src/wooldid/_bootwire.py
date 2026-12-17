"""Bootstrap inference from the replication estimates: the rewiring of the stored results.

The bootstrap engine (:mod:`wooldid._bootstrap`) runs the replications and hands the
accumulated replication estimates to :func:`wire`, which replaces every inference
surface of the observed run with its bootstrap counterpart.  Point estimates never
change.  The work follows the Stata command's three programs, in their order:

* the coefficient tables (``wooldid_bootwire``): per-column bootstrap standard
  deviation, the listwise covariance posted as ``e(V)`` (the analytic one kept as
  ``e(V_analytic)``), the event-study covariance blocks, the normal, percentile,
  bias-corrected and (under ``bootdisplay(bca)``) BCa families, the studentized
  (percentile-t) family under ``boottstat``, the reference distribution of
  ``bootdf()``, ``e(p)``/``e(ci_l)``/``e(ci_u)``, the bootstrap simultaneous band and the
  ``e(boot_*)`` record;
* the tests (``wooldid_bootjnt``): joint pre-trend tests and across-subgroup equality
  tests, on the fixed metric of the replication covariance or, under ``boottstat``, from
  each replication's own statistic; the adversarial test (``boottstat`` only); the
  pairwise subgroup contrasts in every family;
* after the pre-trend power diagnostics, the cell surfaces (``wooldid_bootcellsx``):
  ``e(gteffects)`` and the continuous-treatment ``e(cfx*)`` matrices.

Conventions shared by every rank-based quantity: the percentile interval takes the
order statistic ``ceil(n p)`` (the average of the two adjacent ones when ``n p`` is an
integer); a draw within ``1e-12 |s|`` of the value ``s`` it is compared with counts as
equal to it; p-values of recentred draws (studentized statistics, joint statistics) use
the add-one convention ``(1 + #)/(n + 1)``; the percentile p of raw coefficient draws
does not.

The accumulators (the content of the Stata command's ``bootsave()`` file and the loop's
other products) are read from the object passed to :func:`wire` by attribute name:

``acc``
    replications x coefficients (``e(b)`` order); a failed replication is a row of
    missing values.
``seacc``
    (``boottstat``) the replications' own standard errors, same shape.
``pwseacc``
    (``boottstat`` with subgroups) the replications' pairwise-contrast standard errors,
    one column per row of the observed ``e(pwsgs)``.
``jwacc``
    (``boottstat`` with ``jointtests``) each replication's recentred joint statistic, one
    column per event-study family key.
``awacc``
    (``boottstat`` with ``adversarial``) each replication's recentred adversarial
    statistic, columns ``<family>_a0`` (and ``<family>_a1`` under
    ``altmethod_adversarial``).
``jk``
    (``bootdisplay(bca)``) the delete-one-cluster jackknife estimates, clusters x
    coefficients.
``cell_gt``, ``cell_gtse``, ``cell_cfx<k>``, ``cell_cfx<k>se``
    (``gteffects``/``makecfxplots``) the cell estimates (and standard errors) per
    replication, columns keyed as the Stata command keys them.
``reps``, ``done``, ``fail``, ``nclus``
    replications requested, completed and failed, and the number of resampling units.
``reid``, ``nest``, ``covsub``, ``sesmall``
    optional: the re-identification regime and counts the run records in
    ``e(boot_reid)``, ``e(boot_covsub)`` and ``e(boot_sesmall)``.

Each matrix may be a DataFrame (columns named) or an array; missing ones are ``None``.
"""

from __future__ import annotations

import math
import re
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from ._core import level_text
from ._errors import WooldidError
from ._esband import band_caution

__all__ = ["wire", "MAX_MATDIM"]

# c(max_matdim): the most completed replications whose draws are posted as a matrix
MAX_MATDIM = 65534
_FAMILIES = ("att", "att_it", "ame", "ame_it")
_EQ_ITEMS = ("att", "att_it", "att_i", "att_itime", "ame", "ame_it", "ame_i", "ame_itime")
_PAIR_RE = re.compile(r"^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$")


# ---------------------------------------------------------------------------- Stata functions
# Stata's normal() is Cody's rational Chebyshev approximation (the algorithm of R's pnorm)
# and its invnormal() is Wichura's AS 241 (PPND16); both are reproduced here operation for
# operation.  The rank-based endpoints test whether n*p is an integer for p =
# normal(2*z0 + invnormal(alpha)), so a last-bit difference in either function moves an
# endpoint from one order statistic to the average of two (z0 = 0, half the draws below the
# estimate, is the common case).  Measured against Stata 19: normal() bit-equal on 1,500
# arguments in [-9, 9]; invnormal() bit-equal below 0.075 and above 0.925 and within 2 ulps
# between.
_CA = (2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249,
       0.065682337918207449113)
_CB = (47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956)
_CC = (0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226,
       2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218,
       1.0765576773720192317e-8)
_CD = (22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755,
       18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727)
_CP = (0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466,
       2.9112874951168792e-5, 0.02307344176494017303)
_CQ = (1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244,
       7.29751555083966205e-5)


def _normal(x: float) -> float:
    """Stata's ``normal()``: the standard normal distribution function."""
    x = float(x)
    if not np.isfinite(x):
        return np.nan
    y = abs(x)
    if y <= 0.67448975:
        if y > 1.1102230246251565e-16:
            xsq = x * x
            xnum = _CA[4] * xsq
            xden = xsq
            for i in range(3):
                xnum = (xnum + _CA[i]) * xsq
                xden = (xden + _CB[i]) * xsq
        else:
            xnum = xden = 0.0
        return 0.5 + x * (xnum + _CA[3]) / (xden + _CB[3])
    if y <= 5.656854249492380195206754896838:
        xnum = _CC[8] * y
        xden = y
        for i in range(7):
            xnum = (xnum + _CC[i]) * y
            xden = (xden + _CD[i]) * y
        temp = (xnum + _CC[7]) / (xden + _CD[7])
        xsq = math.trunc(y * 16) / 16
        dl = (y - xsq) * (y + xsq)
    else:
        xsq = 1.0 / (x * x)
        xnum = _CP[5] * xsq
        xden = xsq
        for i in range(4):
            xnum = (xnum + _CP[i]) * xsq
            xden = (xden + _CQ[i]) * xsq
        temp = xsq * (xnum + _CP[4]) / (xden + _CQ[4])
        temp = (0.398942280401432677939946059934 - temp) / y
        xsq = math.trunc(x * 16) / 16
        dl = (x - xsq) * (x + xsq)
    cum = math.exp(-xsq * xsq * 0.5) * math.exp(-dl * 0.5) * temp
    return 1.0 - cum if x > 0 else cum


def _invnormal(p: float) -> float:
    """Stata's ``invnormal()``; missing outside (0, 1)."""
    p = float(p)
    if not (np.isfinite(p) and 0.0 < p < 1.0):
        return np.nan
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        num = (((((((2509.0809287301226727 * r + 33430.575583588128105) * r + 67265.770927008700853) * r
                   + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                 + 133.14166789178437745) * r + 3.387132872796366608)
        den = (((((((5226.495278852545925 * r + 28729.085735721942674) * r + 39307.89580009271061) * r
                   + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
                 + 42.313330701600911252) * r + 1.0)
        return q * num / den
    r = math.sqrt(-math.log(p if q < 0 else 1.0 - p))
    if r <= 5.0:
        r -= 1.6
        num = (((((((7.7454501427834140764e-4 * r + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                   + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                 + 4.6303378461565452959) * r + 1.42343711074968357734)
        den = (((((((1.05075007164441684324e-9 * r + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                   + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
                 + 2.05319162663775882187) * r + 1.0)
    else:
        r -= 5.0
        num = (((((((2.01033439929228813265e-7 * r + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r
                   + 0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r
                 + 5.4637849111641143699) * r + 6.6579046435011037772)
        den = (((((((2.04426310338993978564e-15 * r + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r
                   + 7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r
                 + 0.59983220655588793769) * r + 1.0)
    val = num / den
    return -val if q < 0 else val


def _tail2(stat: float, df: float) -> float:
    """``2*ttail(df, |stat|)`` with finite ``df``, else ``2*normal(-|stat|)``."""
    if not np.isfinite(stat):
        return np.nan
    if np.isfinite(df):
        return float(2.0 * stats.t.sf(abs(stat), df))
    return 2.0 * _normal(-abs(stat))


def _crit(level: float, df: float) -> float:
    q = 1.0 - (100.0 - level) / 200.0
    return float(stats.t.ppf(q, df)) if np.isfinite(df) else _invnormal(q)


def _tietol(s: float) -> float:
    return 1e-12 * abs(s)


def _sd(v: np.ndarray) -> float:
    """``sqrt(variance(v))`` (n - 1 denominator); missing below two values."""
    if v.size < 2:
        return np.nan
    return float(np.sqrt(np.var(v, ddof=1)))


def _qs(v: np.ndarray, p: float, bc: bool = False) -> float:
    """The order statistic at probability ``p`` of the sorted vector ``v``: the average
    of order statistics ``n p`` and ``n p + 1`` when ``n p`` is a positive integer, else
    order statistic ``ceil(n p)``, clamped to [1, n] (``wooldid_bootqs``).

    ``bc`` (the bias-corrected and BCa endpoints): an ``n p`` within ``1e-12`` relative of
    a positive integer counts as that integer.  There ``p`` is a normal() of an
    invnormal(), which returns ``alpha`` only to rounding when ``z0 = 0``, so at ``z0 = 0``
    (and acceleration 0) the endpoints are the percentile rule's.
    """
    n = v.size
    if n == 0 or not np.isfinite(p):
        return np.nan
    x = n * p
    if bc:
        xr = math.floor(x + 0.5)
        if xr >= 1 and abs(x - xr) <= _tietol(xr):
            return float((v[xr - 1] + v[min(xr + 1, n) - 1]) / 2.0)
    if x == np.floor(x) and x >= 1:
        xi = int(x)
        return float((v[xi - 1] + v[min(xi + 1, n) - 1]) / 2.0)
    return float(v[max(min(int(np.ceil(x)), n), 1) - 1])


def _z0(v: np.ndarray, b: float) -> float:
    """The bias correction: ``invnormal`` of the share of draws below ``b``, a draw tied
    with ``b`` counting half."""
    if not np.isfinite(b) or v.size == 0:
        return np.nan
    tol = _tietol(b)
    d = v - b
    return _invnormal((np.sum(d < -tol) + 0.5 * np.sum(np.abs(d) <= tol)) / v.size)


def _bc_p(m0: int, n: int, z0: float) -> float:
    """The p that inverts the bias-corrected interval at the null."""
    r0 = m0 / n
    if r0 <= 0 or r0 >= 1:
        qbc = 0.0 if r0 <= 0 else 1.0
    else:
        qbc = _normal(_invnormal(r0) - 2.0 * z0)
    return min(1.0, 2.0 * min(qbc, 1.0 - qbc))


def _guarded_inverse(R: np.ndarray) -> Optional[np.ndarray]:
    """The inverse of a covariance under the scale-free eigen guard: correlation-normalise,
    refuse a relative rank deficiency, undo the scaling on the inverse."""
    R = (R + R.T) / 2.0
    d = np.diag(R)
    with np.errstate(invalid="ignore"):
        sc = np.sqrt(d)
    if sc.size == 0 or not np.all(np.isfinite(sc)) or np.min(sc) <= 0:
        return None
    outer = np.outer(sc, sc)
    Rn = R / outer
    ev = np.linalg.eigvalsh(Rn)
    mx = float(np.max(ev))
    if np.min(ev) < -1e-8 * float(np.max(np.abs(ev))) or mx <= 0 or np.min(ev) < 1e-8 * mx:
        return None
    return np.linalg.inv(Rn) / outer


def _strtoname(s: str) -> str:
    """Stata's ``strtoname()``: invalid characters become underscores, a leading digit
    gets an underscore prefix, at most 32 characters."""
    out = re.sub(r"[^A-Za-z0-9_]", "_", s)
    if out == "" or out[0].isdigit():
        out = "_" + out
    return out[:32]


def _g16(x: float) -> str:
    """``strofreal(x, "%16.0g")``."""
    from ._display import stata_format

    return stata_format(x, "%16.0g").strip()


def _split_name(full: str) -> Tuple[str, str]:
    eq, sep, nm = str(full).partition(":")
    return (eq, nm) if sep else ("", str(full))


# ---------------------------------------------------------------------------- inputs
class _Inputs:
    """The accumulators, normalised to arrays with their column names."""

    def __init__(self, run, src: Any) -> None:
        e = run.e
        bmat = e.matrices["b"]
        self.names: List[str] = [str(c) for c in bmat.columns]
        self.obsb = bmat.to_numpy(dtype=np.float64).ravel()
        K = len(self.names)
        # the observed estimates the replications are ranked against (row 0 of a bootsave()
        # file); e(b) unless the accumulators carry them
        given, _ = self._mat(src, ("obsb",), self.names)
        if given is not None and given.size == K:
            self.obsb = given.ravel()
        self.A, _ = self._mat(src, ("acc",), self.names)
        current = bool(getattr(run.o, "current_syntax", False))
        unit = "replicate" if current else "replication"
        if self.A is None:
            raise WooldidError(f"bootstrap rewiring received no {unit} estimates", rc=459)
        if self.A.shape[1] != K:
            text = ("Error: something about your given data/specification has uncovered a novel wooldid bug; please "
                    "report it with information about your situation and the following text:  the bootstrap "
                    f"{unit} matrix has {self.A.shape[1]} columns against {K} coefficients. ")
            raise WooldidError(text.replace(":  ", ": ").rstrip() if current else text, rc=459)
        self.R = self.A.shape[0]
        self.S, _ = self._mat(src, ("seacc",), self.names)
        self.P, self.pnames = self._mat(src, ("pwseacc",), None)
        self.JW, self.jnames = self._mat(src, ("jwacc",), None)
        self.AW, self.anames = self._mat(src, ("awacc",), None)
        self.JK, _ = self._mat(src, ("jk", "jkacc"), self.names)
        self.cells: Dict[str, Tuple[np.ndarray, List[str]]] = {}
        for key in ("cell_gt", "cell_gtse"):
            arr, cols = self._mat(src, (key,), None)
            if arr is not None:
                self.cells[key] = (arr, cols)
        cells = self._get(src, ("cells",))
        if isinstance(cells, dict):
            for key, val in cells.items():
                arr, cols = self._as_array(val, None)
                if arr is not None:
                    self.cells[key if key.startswith("cell_") else f"cell_{key}"] = (arr, cols)
        k = 1
        while True:
            arr, cols = self._mat(src, (f"cell_cfx{k}",), None)
            if arr is None:
                break
            self.cells[f"cell_cfx{k}"] = (arr, cols)
            arr, cols = self._mat(src, (f"cell_cfx{k}se",), None)
            if arr is not None:
                self.cells[f"cell_cfx{k}se"] = (arr, cols)
            k += 1
        ok = np.any(np.isfinite(self.A), axis=1)
        reps = self._get(src, ("reps",))
        self.reps = int(reps) if reps is not None else int(getattr(run.o, "reps", 0) or self.R)
        done = self._get(src, ("done", "completed"))
        self.done = int(done) if done is not None else int(ok.sum())
        fail = self._get(src, ("fail", "failed"))
        self.fail = int(fail) if fail is not None else self.reps - self.done
        nclus = self._get(src, ("nclus",))
        self.nclus = int(nclus) if nclus is not None else _resampling_units(run)
        self.reid = self._get(src, ("reid",))
        self.nest = self._get(src, ("nest",))
        self.covsub = self._get(src, ("covsub",))
        self.sesmall = self._get(src, ("sesmall",))

    @staticmethod
    def _get(src: Any, keys: Sequence[str]) -> Any:
        for key in keys:
            if isinstance(src, dict):
                if key in src and src[key] is not None:
                    return src[key]
            else:
                val = getattr(src, key, None)
                if val is not None:
                    return val
        return None

    @staticmethod
    def _as_array(val: Any, names: Optional[List[str]]) -> Tuple[Optional[np.ndarray], List[str]]:
        if val is None:
            return None, []
        if isinstance(val, pd.DataFrame):
            arr = val.to_numpy(dtype=np.float64, na_value=np.nan)
            cols = [str(c) for c in val.columns]
        else:
            arr = np.asarray(val, dtype=np.float64)
            if arr.ndim == 1:
                arr = arr[:, None]
            cols = list(names) if names is not None and len(names) == arr.shape[1] else [f"c{j + 1}" for j in range(arr.shape[1])]
        if arr.size == 0 and arr.shape[1] == 0:
            return None, []
        return arr, cols

    def _mat(self, src: Any, keys: Sequence[str], names: Optional[List[str]]):
        return self._as_array(self._get(src, keys), names)


def _resampling_units(run) -> int:
    """The number of resampling units: clusters of the estimation sample, or its
    observations without ``cluster()``."""
    es = np.asarray(run.esamp, dtype=bool)
    if run.o.cluster:
        cl = run.var(run.o.cluster)[es]
        return int(np.unique(cl[np.isfinite(cl)]).size)
    return int(es.sum())


# ---------------------------------------------------------------------------- Mata kernels
def _bootfin(A: np.ndarray, excl: np.ndarray):
    """Per-column bootstrap mean and standard deviation, and the listwise covariance over the
    non-excluded columns, rescaled to the per-column standard deviations; an excluded or
    unidentified column carries the -1e100 sentinel diagonal."""
    R, K = A.shape
    se = np.full(K, np.nan)
    mn = np.full(K, np.nan)
    cnt = np.zeros(K)
    for k in range(K):
        col = A[:, k]
        use = col[np.isfinite(col)]
        cnt[k] = use.size
        if excl[k] == 0 and use.size >= 2:
            mn[k] = float(np.mean(use))
            se[k] = _sd(use)
    V = np.zeros((K, K))
    nlw = 0
    keep = np.nonzero(excl == 0)[0]
    if keep.size > 0:
        CC = A[:, keep]
        ok = np.all(np.isfinite(CC), axis=1)
        if ok.sum() >= 2:
            CC = CC[ok]
            nlw = CC.shape[0]
            dev = CC - CC.mean(axis=0)
            V[np.ix_(keep, keep)] = (dev.T @ dev) / (nlw - 1)
    if nlw >= 2:
        vsc = np.ones(K)
        for k in range(K):
            if excl[k] == 0 and V[k, k] > 0 and np.isfinite(se[k]) and se[k] > 0:
                vsc[k] = se[k] / np.sqrt(V[k, k])
        V = (V * vsc[:, None]) * vsc[None, :]
    for k in range(K):
        if excl[k] == 1 or cnt[k] < 2 or V[k, k] == 0:
            V[k, :] = 0.0
            V[:, k] = 0.0
            V[k, k] = -1e100
    return se, mn, V, cnt, nlw


def _bootci(A: np.ndarray, obs: np.ndarray, level: float, df: float, bc_tie: bool = False):
    """Normal, percentile and bias-corrected intervals, the percentile and BC p-values and z0
    (``wooldid_bootci``); ``bc_tie`` passes the integer tolerance to the BC endpoints (:func:`_qs`)."""
    K = A.shape[1]
    al = (100.0 - level) / 200.0
    zc = float(stats.t.ppf(1 - al, df)) if np.isfinite(df) else _invnormal(1 - al)
    cin = np.full((2, K), np.nan)
    cip = np.full((2, K), np.nan)
    cib = np.full((2, K), np.nan)
    cipp = np.full(K, np.nan)
    cbp = np.full(K, np.nan)
    z0v = np.full(K, np.nan)
    for k in range(K):
        col = A[:, k]
        v = np.sort(col[np.isfinite(col)])
        nn = v.size
        if nn < 2:
            continue
        se = _sd(v)
        if not (np.isfinite(se) and se > 0):
            continue
        cin[0, k] = obs[k] - zc * se
        cin[1, k] = obs[k] + zc * se
        cip[0, k] = _qs(v, al)
        cip[1, k] = _qs(v, 1 - al)
        m0 = int(np.sum(v <= 0))
        m1 = int(np.sum(v >= 0))
        cipp[k] = min(1.0, (2.0 * min(m0, m1)) / nn)
        z0 = _z0(v, obs[k])
        if not np.isfinite(z0):
            continue
        z0v[k] = z0
        pl = _normal(2 * z0 + _invnormal(al))
        pu = _normal(2 * z0 + _invnormal(1 - al))
        cib[0, k] = _qs(v, pl, bc_tie)
        cib[1, k] = _qs(v, pu, bc_tie)
        cbp[k] = _bc_p(m0, nn, z0)
    return cin, cip, cib, cipp, cbp, z0v


def _bootptails(A: np.ndarray, level: float) -> np.ndarray:
    K = A.shape[1]
    out = np.full((5, K), np.nan)
    al2 = (100.0 - level) / 200.0
    for k in range(K):
        col = A[:, k]
        v = col[np.isfinite(col)]
        n = v.size
        if n < 2:
            continue
        m0 = int(np.sum(v <= 0))
        m1 = int(np.sum(v >= 0))
        out[0, k] = m0 / n
        out[1, k] = m1 / n
        cc = min(m0, m1)
        qq = cc / n
        out[2, k] = 2 * np.sqrt(qq * (1 - qq) / n)
        cpl = 0.0 if cc <= 0 else float(stats.beta.ppf(al2, cc, n - cc + 1))
        cph = 1.0 if cc >= n else float(stats.beta.ppf(1 - al2, cc + 1, n - cc))
        out[3, k] = min(1.0, 2 * cpl)
        out[4, k] = min(1.0, 2 * cph)
    return out


def _accel(th: np.ndarray) -> float:
    d2 = float(np.sum((th.mean() - th) ** 2))
    d3 = float(np.sum((th.mean() - th) ** 3))
    if d2 <= 0:
        return np.nan
    return d3 / (6.0 * d2 ** 1.5)


def _bca_one(v: np.ndarray, b: float, a: float, al: float, bc_tie: bool = False) -> Tuple[float, float, float]:
    """BCa endpoints and p for sorted draws ``v``; missing where the family does not exist."""
    nan3 = (np.nan, np.nan, np.nan)
    z0 = _z0(v, b)
    if not np.isfinite(z0):
        return nan3
    w = z0 + _invnormal(al)
    if 1 - a * w <= 0:
        return nan3
    lo = _qs(v, _normal(z0 + w / (1 - a * w)), bc_tie)
    w = z0 + _invnormal(1 - al)
    if 1 - a * w <= 0:
        return (lo, np.nan, np.nan)
    hi = _qs(v, _normal(z0 + w / (1 - a * w)), bc_tie)
    r0 = np.sum(v <= 0) / v.size
    if r0 <= 0 or r0 >= 1:
        q = 0.0 if r0 <= 0 else 1.0
    else:
        zr = _invnormal(r0) - z0
        if 1 + a * zr <= 0:
            return (lo, hi, np.nan)
        q = _normal(zr / (1 + a * zr) - z0)
    return lo, hi, min(1.0, 2 * min(q, 1 - q))


def _bootbca(A: np.ndarray, obs: np.ndarray, JK: np.ndarray, level: float, bc_tie: bool = False):
    K = A.shape[1]
    al = (100.0 - level) / 200.0
    ci = np.full((2, K), np.nan)
    p = np.full(K, np.nan)
    av = np.full(K, np.nan)
    for k in range(K):
        col = A[:, k]
        v = np.sort(col[np.isfinite(col)])
        if v.size < 2 or not (_sd(v) > 0):
            continue
        z0 = _z0(v, obs[k])
        if not np.isfinite(z0):
            continue
        if JK.shape[1] <= k:
            continue
        th = JK[:, k]
        th = th[np.isfinite(th)]
        if th.size < 3:
            continue
        a = _accel(th)
        if not np.isfinite(a):
            continue
        lo, hi, pk = _bca_one(v, obs[k], a, al, bc_tie)
        # the Stata kernel writes the lower endpoint before it checks the upper one
        ci[0, k] = lo
        if not np.isfinite(hi):
            continue
        ci[1, k] = hi
        if not np.isfinite(pk):
            continue
        p[k] = pk
        av[k] = a
    return ci, p, av


def _boottp(A, S, obs, ase, excl, level) -> np.ndarray:
    """The studentized kernel: rows n, t_obs, p_pctl, qlo_pctl, qhi_pctl, live."""
    K = A.shape[1]
    out = np.full((6, K), np.nan)
    out[5, :] = 0.0
    al = (100.0 - level) / 200.0
    for k in range(K):
        if excl[k] != 0:
            continue
        so = ase[k]
        if not (np.isfinite(so) and so > 0) or not np.isfinite(obs[k]):
            continue
        to = obs[k] / so
        a, s = A[:, k], S[:, k]
        ok = np.isfinite(a) & np.isfinite(s) & (s > 0)
        tr = (a[ok] - obs[k]) / s[ok]
        n = tr.size
        out[0, k] = n
        if n < 2:
            continue
        v = np.sort(tr)
        sd = _sd(v)
        if not (np.isfinite(sd) and sd > 0):
            continue
        out[1, k] = to
        out[3, k] = _qs(v, al)
        out[4, k] = _qs(v, 1 - al)
        tl = _tietol(to)
        m0 = int(np.sum(v <= to + tl))
        m1 = int(np.sum(v >= to - tl))
        out[2, k] = min(1.0, 2.0 * (min(m0, m1) + 1) / (n + 1))
        out[5, k] = 1.0
    return out


def _veskey(fk: str, nm: str) -> str:
    found = re.match(r"^(att_it|att|ame_it|ame)_s([0-9]+)$", fk)
    if found:
        return f"ES_{found.group(1)}_SG{found.group(2)}_{nm}"
    return f"ES_{fk}_{nm}"


def _bootves(A, names, excl, fk, vnames) -> Optional[np.ndarray]:
    pos = {nm: j for j, nm in enumerate(names)}
    idx = []
    for nm in vnames:
        key = _veskey(fk, nm)
        if key not in pos:
            return None
        idx.append(pos[key])
    if any(excl[j] == 1 for j in idx):
        return None
    CC = A[:, idx]
    ok = np.all(np.isfinite(CC), axis=1)
    if ok.sum() < 2:
        return None
    CC = CC[ok]
    dev = CC - CC.mean(axis=0)
    return (dev.T @ dev) / (CC.shape[0] - 1)


def _bootqf(A, b0, cols, Cm) -> Tuple[float, int, float, np.ndarray]:
    """The fixed-metric rank test of ``Cm b = 0`` on columns ``cols``: (p, n, W_obs, W_r)."""
    Ac = A[:, cols]
    b = b0[cols]
    Wr = np.full(A.shape[0], np.nan)
    if not np.all(np.isfinite(b)):
        return np.nan, 0, np.nan, Wr
    ok = np.all(np.isfinite(Ac), axis=1)
    n = int(ok.sum())
    if n < 2:
        return np.nan, n, np.nan, Wr
    D = Ac[ok]
    dev = D - D.mean(axis=0)
    Si = _guarded_inverse(Cm @ ((dev.T @ dev) / (n - 1)) @ Cm.T)
    if Si is None:
        return np.nan, n, np.nan, Wr
    d = Cm @ b
    Wobs = float(d @ Si @ d)
    if not (np.isfinite(Wobs) and Wobs >= 0):
        return np.nan, n, np.nan, Wr
    dr = (Ac[ok] - b) @ Cm.T
    Wr[ok] = np.einsum("ij,jk,ik->i", dr, Si, dr)
    w = Wr[np.isfinite(Wr)]
    nex = int(np.sum(w >= Wobs - _tietol(Wobs)))
    return (1 + nex) / (n + 1), n, Wobs, Wr


def _bootjp(W: np.ndarray, wobs: float) -> Tuple[float, int]:
    w = W[np.isfinite(W)]
    return (1 + int(np.sum(w >= wobs - _tietol(wobs)))) / (w.size + 1), int(w.size)


def _bootjobs(e, keys: Sequence[str], allh: bool):
    """Observed event-study coefficients per family key: (values, [(key, horizon)])."""
    vals: List[float] = []
    stripe: List[Tuple[str, str]] = []
    for key in keys:
        bm = e.matrices.get(f"b_es_{key}")
        if bm is None or bm.shape[1] == 0:
            continue
        cs = [str(c) for c in bm.columns]
        b = bm.to_numpy(dtype=np.float64).ravel()
        npre = sum(1 for c in cs if c[:3] == "pre")
        if npre < (1 if allh else 2) or (allh and not any(c[:4] == "post" for c in cs)):
            continue
        for j, c in enumerate(cs):
            if not allh and c[:3] != "pre":
                continue
            vals.append(float(b[j]))
            stripe.append((key, c))
    return np.array(vals), stripe


def _analytic_ves(e, fk: str) -> Optional[pd.DataFrame]:
    V = e.matrices.get(f"V_es_analytic_{fk}")
    if V is None:
        V = e.matrices.get(f"V_es_{fk}")
    return V


def _bootjwobs(e, fk: str, jobs) -> float:
    """The observed joint statistic ``b' V^+ b`` on the family's pre block."""
    V = _analytic_ves(e, fk)
    if V is None:
        return np.nan
    vals, stripe = jobs
    pos = {str(c): j for j, c in enumerate(V.columns)}
    idx, b = [], []
    for (key, nm), val in zip(stripe, vals):
        if key != fk:
            continue
        if nm not in pos:
            return np.nan
        idx.append(pos[nm])
        b.append(val)
    if not idx:
        return np.nan
    R = V.to_numpy(dtype=np.float64)[np.ix_(idx, idx)]
    b = np.array(b)
    if not (np.all(np.isfinite(R)) and np.all(np.isfinite(b))):
        return np.nan
    Si = _guarded_inverse(R)
    if Si is None:
        return np.nan
    W = float(b @ Si @ b)
    return W if (np.isfinite(W) and W >= 0) else np.nan


def _advrel(names: Sequence[str]) -> np.ndarray:
    rel = np.full(len(names), np.nan)
    for j, nm in enumerate(names):
        try:
            if nm[:3] == "pre":
                rel[j] = -float(nm[3:])
            elif nm[:4] == "post":
                rel[j] = float(nm[4:])
        except ValueError:
            pass
    return rel


def _bootadvobs(e, fk: str, alt: bool, aobs, esrel: int, tt: bool) -> float:
    from ._advtest import line_statistic

    V = _analytic_ves(e, fk)
    if V is None:
        return np.nan
    vals, stripe = aobs
    pos = {str(c): j for j, c in enumerate(V.columns)}
    idx, b, nm = [], [], []
    for (key, h), val in zip(stripe, vals):
        if key != fk:
            continue
        if h not in pos:
            return np.nan
        idx.append(pos[h])
        b.append(val)
        nm.append(h)
    if not idx:
        return np.nan
    rel = _advrel(nm)
    if np.any(np.isnan(rel)):
        return np.nan
    Vs = V.to_numpy(dtype=np.float64)[np.ix_(idx, idx)]
    W, _q = line_statistic(np.array(b), Vs, rel, esrel, tt, alt)
    return W


def _pairidx(e, eqwant: str, sgl: Sequence[str]) -> np.ndarray:
    """m x m matrix of 1-based ``e(pwsgs)`` rows for each subgroup pair (0 on the diagonal,
    nan where a pair has no row)."""
    m = len(sgl)
    M = np.full((m, m), np.nan)
    np.fill_diagonal(M, 0)
    pw = e.matrices.get("pwsgs")
    if pw is None:
        return M
    sgv = [float(s) for s in sgl]
    for j, full in enumerate(pw.index):
        eq, nm = _split_name(full)
        if eq != eqwant:
            continue
        found = _PAIR_RE.match(nm)
        if not found:
            continue
        J, Kv = float(found.group(1)), float(found.group(3))
        for a in range(m):
            for b in range(m):
                if sgv[a] == J and sgv[b] == Kv:
                    M[a, b] = j + 1
                    M[b, a] = j + 1
    return M


def _chain(m: int) -> np.ndarray:
    Cm = np.zeros((m - 1, m))
    for j in range(m - 1):
        Cm[j, j] = 1.0
        Cm[j, j + 1] = -1.0
    return Cm


def _sgw_cov(se: np.ndarray, pw: np.ndarray, pairidx: np.ndarray) -> Optional[np.ndarray]:
    m = se.size
    Sr = np.full((m, m), np.nan)
    for a in range(m):
        Sr[a, a] = se[a] ** 2
        for b in range(a + 1, m):
            j = pairidx[a, b]
            if not (np.isfinite(j) and j >= 1):
                return None
            pj = pw[int(j) - 1]
            Sr[a, b] = (se[a] ** 2 + se[b] ** 2 - pj ** 2) / 2.0
            Sr[b, a] = Sr[a, b]
    return Sr


def _bootsgwo(ob, ase, pwo, pairidx, Cm) -> float:
    Sr = _sgw_cov(ase, pwo, pairidx)
    if Sr is None or not (np.all(np.isfinite(Sr)) and np.all(np.isfinite(ob)) and np.all(np.isfinite(ase))):
        return np.nan
    Si = _guarded_inverse(Cm @ Sr @ Cm.T)
    if Si is None:
        return np.nan
    d = Cm @ ob
    W = float(d @ Si @ d)
    return W if (np.isfinite(W) and W >= 0) else np.nan


def _bootsgw1(b, sr, Pr, pairidx, ob, Cm) -> float:
    if not (np.all(np.isfinite(b)) and np.all(np.isfinite(sr))) or np.min(sr) <= 0:
        return np.nan
    m = b.size
    for a in range(m):
        for c in range(a + 1, m):
            j = pairidx[a, c]
            v = Pr[int(j) - 1] if (np.isfinite(j) and j >= 1) else np.nan
            if not (np.isfinite(v) and v > 0):
                return np.nan
    Sr = _sgw_cov(sr, Pr, pairidx)
    if Sr is None:
        return np.nan
    Si = _guarded_inverse(Cm @ Sr @ Cm.T)
    if Si is None:
        return np.nan
    d = Cm @ (b - ob)
    W = float(d @ Si @ d)
    return W if (np.isfinite(W) and W >= 0) else np.nan


def _pctl_pair(v: np.ndarray, al: float) -> Tuple[float, float]:
    return _qs(v, al), _qs(v, 1 - al)


def _bootpwt(A, ka, kb, P, jcol, dobs, seobs, level) -> np.ndarray:
    out = np.full(6, np.nan)
    out[5] = 0.0
    if not (np.isfinite(seobs) and seobs > 0) or not np.isfinite(dobs):
        return out
    a, b, p = A[:, ka], A[:, kb], P[:, jcol]
    ok = np.isfinite(a) & np.isfinite(b) & np.isfinite(p) & (p > 0)
    if ok.sum() < 2:
        return out
    tr = ((a[ok] - b[ok]) - dobs) / p[ok]
    v = np.sort(tr)
    n = v.size
    out[0] = n
    sd = _sd(v)
    if not (np.isfinite(sd) and sd > 0):
        return out
    to = dobs / seobs
    out[1] = to
    al = (100.0 - level) / 200.0
    out[3], out[4] = _pctl_pair(v, al)
    tl = _tietol(to)
    m0 = int(np.sum(v <= to + tl))
    m1 = int(np.sum(v >= to - tl))
    out[2] = min(1.0, 2.0 * (min(m0, m1) + 1) / (n + 1))
    out[5] = 1.0
    return out


def _contrast_draws(A, ka, kb) -> np.ndarray:
    a, b = A[:, ka], A[:, kb]
    ok = np.isfinite(a) & np.isfinite(b)
    return a[ok] - b[ok], a[ok], b[ok]


def _bootpw(A, ka, kb) -> float:
    d, a, b = _contrast_draws(A, ka, kb)
    if d.size < 2:
        return np.nan
    X = np.column_stack([a, b])
    dev = X - X.mean(axis=0)
    S = (dev.T @ dev) / (X.shape[0] - 1)
    val = S[0, 0] + S[1, 1] - 2 * S[0, 1]
    return float(np.sqrt(val)) if val >= 0 else np.nan


def _bootpp(A, ka, kb, level, obs, bc_tie: bool = False) -> Dict[str, float]:
    out = {k: np.nan for k in ("lb", "ub", "p", "blb", "bub", "bp", "z0")}
    out["n"] = 0
    d, _, _ = _contrast_draws(A, ka, kb)
    if d.size < 2:
        return out
    v = np.sort(d)
    n = v.size
    out["n"] = n
    se = _sd(v)
    if not (np.isfinite(se) and se > 0):
        return out
    al = (100.0 - level) / 200.0
    out["lb"], out["ub"] = _pctl_pair(v, al)
    m0 = int(np.sum(v <= 0))
    m1 = int(np.sum(v >= 0))
    out["p"] = min(1.0, (2.0 * min(m0, m1)) / n)
    dob = obs[ka] - obs[kb]
    if not np.isfinite(dob):
        return out
    z0 = _z0(v, dob)
    if not np.isfinite(z0):
        return out
    out["z0"] = z0
    out["blb"] = _qs(v, _normal(2 * z0 + _invnormal(al)), bc_tie)
    out["bub"] = _qs(v, _normal(2 * z0 + _invnormal(1 - al)), bc_tie)
    out["bp"] = _bc_p(m0, n, z0)
    return out


def _bootppa(A, ka, kb, level, obs, JK, bc_tie: bool = False) -> Tuple[float, float, float]:
    nan3 = (np.nan, np.nan, np.nan)
    d, _, _ = _contrast_draws(A, ka, kb)
    if d.size < 2:
        return nan3
    v = np.sort(d)
    if not (_sd(v) > 0):
        return nan3
    dob = obs[ka] - obs[kb]
    if not np.isfinite(dob):
        return nan3
    if not np.isfinite(_z0(v, dob)):
        return nan3
    if JK is None or JK.shape[1] <= max(ka, kb):
        return nan3
    ja, jb = JK[:, ka], JK[:, kb]
    ok = np.isfinite(ja) & np.isfinite(jb)
    if ok.sum() < 3:
        return nan3
    a = _accel(ja[ok] - jb[ok])
    if not np.isfinite(a):
        return nan3
    lo, hi, p = _bca_one(v, dob, a, (100.0 - level) / 200.0, bc_tie)
    if not (np.isfinite(lo) and np.isfinite(hi) and np.isfinite(p)):
        return nan3
    return lo, hi, p


def _esrelx(s: str) -> float:
    try:
        if s[:4] == "post":
            return float(s[4:])
        if s[:3] == "pre":
            return -float(s[3:])
    except ValueError:
        return np.nan
    return np.nan


def _bootband(A, O, names, px, level, S, AO, set_aside: bool = False):
    """The bootstrap simultaneous band of the family whose ``e(b)`` names start with ``px``:
    (rows lb/ub/relyr, horizon labels, critical value, replications used, studentized, why)
    (``wooldid_bootband``).

    ``set_aside``: a structural-zero horizon of a dose family (``px`` starting ``ES_ame``),
    one whose observed coefficient is exactly 0 and whose non-missing draws (at least one)
    are all exactly 0, is left out before anything else; the family is refused when fewer
    than two horizons are left.  Any other unusable horizon refuses the whole family.
    """
    K = O.size
    R = A.shape[0]
    empty = (None, [], np.nan, 0, False, "")
    if A.shape[1] != K or R < 2:
        return empty
    stud = S is not None and AO is not None and S.shape == (R, K) and AO.size == K
    lp = len(px)
    sel, rel = [], []
    for j, nm in enumerate(names):
        if nm[:lp] != px:
            continue
        d = _esrelx(nm[lp:])
        if not np.isfinite(d):
            continue
        sel.append(j)
        rel.append(d)
    if len(sel) < 2:
        return empty
    if set_aside and px[:6] == "ES_ame":
        keep = []
        for j in sel:
            col = A[:, j]
            drawn = col[~np.isnan(col)]
            keep.append(not (O[j] == 0 and drawn.size > 0 and np.all(drawn == 0)))
        if not all(keep):
            sel = [j for j, k in zip(sel, keep) if k]
            rel = [d for d, k in zip(rel, keep) if k]
            if len(sel) < 2:
                return (None, [], np.nan, 0, False,
                        "fewer than two horizons of the family are left once its structural-zero horizons are set "
                        "aside")
    order = np.argsort(np.array(rel), kind="stable")
    sel = [sel[j] for j in order]
    rel = [rel[j] for j in order]
    labels = [names[j][lp:] for j in sel]
    As = A[:, sel]
    full = np.all(np.isfinite(As), axis=1)
    if stud:
        Ss = S[:, sel]
        full &= np.all(np.isfinite(Ss) & (Ss > 0), axis=1)
    rows = np.nonzero(full)[0]
    n = rows.size

    def refuse(why: str):
        return (None, [], np.nan, 0, False, why)

    if n < 2:
        return refuse("fewer than two replications are complete over every horizon of the family")
    Os = O[sel]
    sd = np.full(len(sel), np.nan)
    for j in range(len(sel)):
        if not np.isfinite(Os[j]):
            return refuse(f"the observed coefficient at horizon {labels[j]} is missing")
        if stud:
            a = AO[sel[j]]
            if not (np.isfinite(a) and a > 0):
                return refuse(
                    f"the observed analytic standard error at horizon {labels[j]} is missing or non-positive, so it "
                    "cannot studentize"
                )
            sd[j] = a
        else:
            col = As[rows, j]
            mu = col.sum() / n
            sd[j] = np.sqrt(np.sum((col - mu) ** 2) / (n - 1))
            if not (np.isfinite(sd[j]) and sd[j] > 0):
                return refuse(f"the bootstrap standard deviation at horizon {labels[j]} is zero or missing")
    den = Ss[rows] if stud else sd[None, :]
    M = np.sort(np.max(np.abs(As[rows] - Os[None, :]) / den, axis=1))
    c = _qs(M, level / 100.0)
    if not (np.isfinite(c) and c > 0):
        return refuse("the simultaneous critical value could not be formed from the draws")
    out = np.vstack([Os - c * sd, Os + c * sd, np.array(rel, dtype=np.float64)])
    return out, labels, c, n, stud, ""


def _cellkeys_gt(M: np.ndarray) -> List[str]:
    return [_strtoname("k" + _g16(r[0]) + "_" + _g16(r[1]) + "_" + _g16(r[3])) for r in M]


def _cellkeys_cfx(index) -> List[str]:
    out = []
    for full in index:
        eq, nm = _split_name(full)
        out.append(_strtoname("r" + eq + "_" + nm))
    return out


def _cellwire(M: np.ndarray, keys: List[str], A: np.ndarray, acols: List[str], S: Optional[np.ndarray],
              cols: Tuple[int, int, int, int, int], fam: str, level: float, zc: float, df: float,
              bc_tie: bool = False) -> np.ndarray:
    """One cell table rewired in the family ``fam``; ``cols`` are the 0-based positions of
    the estimate, se, p, lb and ub columns."""
    obscol, secol, pcol, lbcol, ubcol = cols
    orig = M
    M = M.copy()
    pos: Dict[str, int] = {}
    for k, c in enumerate(acols):
        pos[c] = k
    al = (100.0 - level) / 200.0
    for i in range(M.shape[0]):
        M[i, [secol, pcol, lbcol, ubcol]] = np.nan
        if keys[i] not in pos:
            continue
        k = pos[keys[i]]
        b = M[i, obscol]
        if not np.isfinite(b):
            continue
        if S is None:
            col = A[:, k]
            v = np.sort(col[np.isfinite(col)])
            n = v.size
            if n < 2:
                continue
            se = _sd(v)
            if not (np.isfinite(se) and se > 0):
                continue
            M[i, secol] = se
            if fam == "wald":
                M[i, pcol] = _tail2(b / se, df)
                M[i, lbcol] = b - zc * se
                M[i, ubcol] = b + zc * se
                continue
            lo, hi = _pctl_pair(v, al)
            m0 = int(np.sum(v <= 0))
            m1 = int(np.sum(v >= 0))
            p = min(1.0, (2.0 * min(m0, m1)) / n)
            if fam == "bc":
                z0 = _z0(v, b)
                if not np.isfinite(z0):
                    continue
                lo = _qs(v, _normal(2 * z0 + _invnormal(al)), bc_tie)
                hi = _qs(v, _normal(2 * z0 + _invnormal(1 - al)), bc_tie)
                p = _bc_p(m0, n, z0)
            M[i, pcol] = p
            M[i, lbcol] = lo
            M[i, ubcol] = hi
        else:
            so = orig[i, secol]
            if not (np.isfinite(so) and so > 0):
                continue
            to = b / so
            a, s = A[:, k], S[:, k]
            ok = np.isfinite(a) & np.isfinite(s) & (s > 0)
            n = int(ok.sum())
            if n < 2:
                continue
            v = np.sort((a[ok] - b) / s[ok])
            if _sd(v) <= 0:
                continue
            M[i, secol] = so
            lo, hi = _pctl_pair(v, al)
            tl = _tietol(to)
            m0 = int(np.sum(v <= to + tl))
            m1 = int(np.sum(v >= to - tl))
            M[i, pcol] = min(1.0, 2.0 * (min(m0, m1) + 1) / (n + 1))
            M[i, lbcol] = b - hi * so
            M[i, ubcol] = b - lo * so
    return M


# ---------------------------------------------------------------------------- the programs
class _Context:
    """What the three stages share."""

    def __init__(self, run, acc: _Inputs) -> None:
        o = run.o
        e = run.e
        self.run = run
        self.o = o
        self.e = e
        self.acc = acc
        # the current interface: the 1.4.2 rules (tolerant BC endpoints, structural-zero
        # dose horizons left out of the band) and its message texts
        self.current = bool(getattr(o, "current_syntax", False))
        self.level = float(run.level) if run.level else 95.0
        self.mode = str(o.bootstrap)
        self.bdisp = o.bootdisplay or "percentile"
        self.bts = bool(o.boottstat)
        self.bootdf = o.bootdf or ("clusters" if o.cluster else "normal")
        self.sgl = str(e.macros.get("wdid_sglist", "")).split()
        self.jk_on = self.bdisp == "bca" and acc.JK is not None
        self.ase: Optional[np.ndarray] = None
        # observed event-study coefficients, by family key, as the loop stacked them
        keys = list(_FAMILIES)
        for sg in self.sgl:
            keys += [f"att_s{sg}", f"att_it_s{sg}", f"ame_s{sg}", f"ame_it_s{sg}"]
        self.fam_keys = keys
        self.jobs = _bootjobs(e, keys, False)
        self.aobs = _bootjobs(e, keys, True)
        # the analytic pairwise table, before anything rewrites it
        self.pw0 = e.matrices.get("pwsgs")
        self.pw0 = None if self.pw0 is None else self.pw0.copy()

    def df(self, caution: bool = False) -> float:
        bootdf = self.bootdf
        if bootdf in ("", "normal"):
            return np.nan
        df = float(self.acc.nclus - 1) if bootdf == "clusters" else float(bootdf)
        if df < 1:
            if caution:
                from ._display import macro_number

                self.run.log.caution(
                    f"Caution: bootdf({bootdf}) resolves to {macro_number(df)} degrees of freedom; falling back to "
                    "normal critical values."
                )
            return np.nan
        return df


def _rename(cols: Sequence[str], mapping: Dict[str, str]) -> List[str]:
    """Whole-word replacement of column names (``subinstr ..., word``: the first match)."""
    out = list(cols)
    for old, new in mapping.items():
        for j, c in enumerate(out):
            if c == old:
                out[j] = new
                break
    return out


def _family_rows(T: np.ndarray, k0: int, ctx: "_Context", se, cip, cipp, cib, cbp, ciba, cbap, excl):
    """The percentile, bias-corrected and BCa twins of one results table whose rows are
    e(b) columns k0, k0 + 1, ...  Returns (pct, bc, bca, number of rows without BCa)."""
    pct, bc, bca = T.copy(), T.copy(), T.copy()
    bcamiss = 0
    for r in range(T.shape[0]):
        k = k0 + r
        live = excl[k] == 0 and np.isfinite(se[k]) and se[k] > 0
        if live and np.isfinite(cip[0, k]) and np.isfinite(cip[1, k]):
            pct[r, 1:6] = [se[k], T[r, 0] / se[k], cipp[k], cip[0, k], cip[1, k]]
        else:
            pct[r, 1:6] = np.nan
        if live and np.isfinite(cib[0, k]) and np.isfinite(cib[1, k]):
            bc[r, 1:6] = [se[k], T[r, 0] / se[k], cbp[k], cib[0, k], cib[1, k]]
        else:
            bc[r, 1:6] = np.nan
        if live:
            bca[r, 1:3] = [se[k], T[r, 0] / se[k]]
            if np.isfinite(ciba[0, k]) and np.isfinite(ciba[1, k]):
                bca[r, 3:6] = [cbap[k], ciba[0, k], ciba[1, k]]
            else:
                bca[r, 3:6] = np.nan
                bcamiss += 1
        else:
            bca[r, 1:6] = np.nan
    return pct, bc, bca, bcamiss


def _sd_rows(T: np.ndarray, k0: int, se, excl, zc, df) -> np.ndarray:
    T = T.copy()
    for r in range(T.shape[0]):
        k = k0 + r
        if excl[k] == 0 and np.isfinite(se[k]) and se[k] > 0:
            stat = T[r, 0] / se[k]
            T[r, 1:6] = [se[k], stat, _tail2(stat, df), T[r, 0] - zc * se[k], T[r, 0] + zc * se[k]]
        else:
            T[r, 1:6] = np.nan
    return T


def _tstat_rows(T: np.ndarray, k0: int, bts, ase, excl) -> np.ndarray:
    T = T.copy()
    for r in range(T.shape[0]):
        k = k0 + r
        if excl[k] == 0 and bts[5, k] == 1 and np.isfinite(ase[k]):
            T[r, 1:6] = [ase[k], bts[1, k], bts[2, k], T[r, 0] - bts[4, k] * ase[k], T[r, 0] - bts[3, k] * ase[k]]
        else:
            T[r, 1:6] = np.nan
    return T


def _frame(values: np.ndarray, like: pd.DataFrame, cols: Sequence[str]) -> pd.DataFrame:
    return pd.DataFrame(values, index=list(like.index), columns=list(cols))


def _wire_tables(ctx: _Context) -> None:
    """``wooldid_bootwire``."""
    run, e, o, acc = ctx.run, ctx.e, ctx.o, ctx.acc
    level = ctx.level
    df = ctx.df(caution=True)
    lab = "t" if np.isfinite(df) else "z"
    wm = e.matrices["wdidmainresults"]
    K = acc.A.shape[1]
    tables: List[Tuple[Optional[str], pd.DataFrame]] = [(None, wm)]
    for sg in ctx.sgl:
        t = e.matrices.get(f"wdidsgresults_{sg}")
        if t is not None:
            tables.append((sg, t))
    excl = np.zeros(K)
    ase = np.full(K, np.nan)
    kk = 0
    starts: Dict[Optional[str], int] = {}
    for sg, t in tables:
        starts[sg] = kk
        vals = t.to_numpy(dtype=np.float64)
        for r in range(vals.shape[0]):
            if kk < K:
                excl[kk] = 1.0 if not np.isfinite(vals[r, 0]) else 0.0
                ase[kk] = vals[r, 1]
            kk += 1
    if kk != K:
        text = ("Error: something about your given data/specification has uncovered a novel wooldid bug; please "
                "report it with information about your situation and the following text:  bootstrap rewiring found "
                f"{kk} results-matrix rows against {K} coefficient columns; the inference surfaces cannot be aligned. ")
        raise WooldidError(text.replace(":  ", ": ").rstrip() if ctx.current else text, rc=459)
    ctx.excl = excl
    A = acc.A
    obs = acc.obsb
    se, mn, V, cnt, nlw = _bootfin(A, excl)
    zc = _crit(level, df)
    cin, cip, cib, cipp, cbp, z0 = _bootci(A, obs, level, df, ctx.current)
    if ctx.jk_on:
        ciba, cbap, cacc = _bootbca(A, obs, acc.JK, level, ctx.current)
    else:
        ciba = np.full((2, K), np.nan)
        cbap = np.full(K, np.nan)
        cacc = np.full(K, np.nan)
    bts = None
    if ctx.bts:
        if acc.S is None:
            raise WooldidError(
                "Error: boottstat was requested but per-replicate standard errors could not be obtained.", rc=459
            )
        bts = _boottp(A, acc.S, obs, ase, excl, level)

    lvltxt = level_text(level)
    bdisp = ctx.bdisp
    p_out = np.full(K, np.nan)
    l_out = np.full(K, np.nan)
    u_out = np.full(K, np.nan)
    bcamiss = 0
    for sg, t in tables:
        k0 = starts[sg]
        T = t.to_numpy(dtype=np.float64)
        sd = _sd_rows(T, k0, se, excl, zc, df)
        cols = _rename(t.columns, {"t": lab})
        cols = _rename(cols, {"z": lab})
        if level != 95:
            cols = _rename(cols, {"lb_95ci": f"lb_{lvltxt}ci", "ub_95ci": f"ub_{lvltxt}ci"})
        pct, bc, bca, miss = _family_rows(sd, k0, ctx, se, cip, cipp, cib, cbp, ciba, cbap, excl)
        bcamiss += miss
        colsw = _rename(cols, {lab: f"{lab}_wald"})
        shown = {"percentile": pct, "bc": bc, "bca": bca}.get(bdisp, sd)
        shown_cols = colsw if bdisp in ("percentile", "bc", "bca") else cols
        if sg is None:
            e.matrix("boot_wald_mainresults", _frame(sd, t, cols))
            e.matrix("boot_pctl_mainresults", _frame(pct, t, colsw))
            e.matrix("boot_percentile_mainresults", _frame(pct, t, colsw))
            e.matrix("boot_bc_mainresults", _frame(bc, t, colsw))
            if ctx.jk_on:
                e.matrix("boot_bca_mainresults", _frame(bca, t, colsw))
        elif len(f"boot_pctl_sgresults_{sg}") <= 32:
            e.matrix(f"boot_wald_sgresults_{sg}", _frame(sd, t, cols))
            e.matrix(f"boot_pctl_sgresults_{sg}", _frame(pct, t, colsw))
            e.matrix(f"boot_bc_sgresults_{sg}", _frame(bc, t, colsw))
            if ctx.jk_on:
                e.matrix(f"boot_bca_sgresults_{sg}", _frame(bca, t, colsw))
        if bts is not None:
            shown = _tstat_rows(shown, k0, bts, ase, excl)
            shown_cols = _rename(shown_cols, {lab: "t_pt"})
            shown_cols = _rename(shown_cols, {f"{lab}_wald": "t_pt"})
            shown_cols = _rename(shown_cols, {"se": "se_analytic"})
            if sg is None:
                e.matrix("boot_tpctl_mainresults", _frame(shown, t, shown_cols))
            elif len(f"boot_tpctl_sgresults_{sg}") <= 32:
                e.matrix(f"boot_tpctl_sgresults_{sg}", _frame(shown, t, shown_cols))
        n = shown.shape[0]
        p_out[k0:k0 + n] = shown[:, 3]
        l_out[k0:k0 + n] = shown[:, 4]
        u_out[k0:k0 + n] = shown[:, 5]
        e.matrix("wdidmainresults" if sg is None else f"wdidsgresults_{sg}", _frame(shown, t, shown_cols))

    # e(V): the listwise replication covariance; the analytic one kept hidden.  The Stata
    # command reposts e(V), which fails when the observed fit posted none (its analytic
    # covariance was degenerate): e(V) then stays absent and the replication covariance is
    # in e(V_boot) only
    names = acc.names
    had_v = "V" in e.matrices
    v_posted = had_v
    if had_v:
        e.matrix("V_analytic", e.matrices["V"])
        e.matrix("V", V, rows=names, cols=names)
    e.matrix("V_boot", V, rows=names, cols=names)
    if v_posted:
        nph = int(np.sum(np.diag(V) < 0))
        if nph > 0:
            e.macro("caution_V", f"e(V) contains placeholder values for the {nph} of {K} estimates for which standard errors could not be estimated.")
        else:
            e.macro("caution_V", "")

    # e(V_es_*): name-aligned listwise blocks of the replication covariance
    held = str(e.macros.get("wdid_vesheld", "")).split()
    bad: List[str] = []
    for fk in ctx.fam_keys:
        draw = False
        Vold = e.matrices.get(f"V_es_{fk}")
        if Vold is None:
            if ctx.bts or fk not in held:
                continue
            bm = e.matrices.get(f"b_es_{fk}")
            if bm is None:
                continue
            hn = [str(c) for c in bm.columns]
            Vold = pd.DataFrame(np.zeros((len(hn), len(hn))), index=hn, columns=hn)
            draw = True
        Vnew = _bootves(A, names, excl, fk, [str(r) for r in Vold.index])
        if Vnew is not None:
            if not draw:
                e.matrix(f"V_es_analytic_{fk}", Vold)
            e.matrix(f"V_es_{fk}", pd.DataFrame(Vnew, index=list(Vold.index), columns=list(Vold.columns)))
            dg = np.diag(Vnew)
            nb = int(np.sum(~((dg > 0) & np.isfinite(dg))))
            if nb > 0:
                e.macro(f"caution_V_es_{fk}", f"e(V_es_{fk}) contains placeholder and invalid values for {nb} of {dg.size} horizons.")
                e.scalar(f"es_ndegen_{fk}", nb)
            else:
                e.macro(f"caution_V_es_{fk}", "")
                e.scalars.pop(f"es_ndegen_{fk}", None)
        elif not draw:
            bad.append(fk)
    if bad:
        e.macro("boot_ves_failed", " ".join(bad))

    # the interval families and the tail record
    e.matrix("boot_ci_normal", cin, rows=["ll", "ul"], cols=names)
    e.matrix("boot_ci_percentile", cip, rows=["ll", "ul"], cols=names)
    e.matrix("boot_ci_bc", cib, rows=["ll", "ul"], cols=names)
    e.matrix("boot_p_percentile", cipp[None, :], rows=["r1"], cols=names)
    e.matrix("boot_ptails", _bootptails(A, level), rows=["p_lo", "p_hi", "se_p", "cp_lo", "cp_hi"], cols=names)
    e.matrix("boot_p_bc", cbp[None, :], rows=["r1"], cols=names)
    e.matrix("boot_z0", z0[None, :], rows=["r1"], cols=names)
    bcbad = [names[k] for k in range(K) if np.isnan(z0[k]) and not np.isnan(cip[0, k])]
    if bcbad:
        e.macro("boot_bc_absent", " ".join(bcbad))
        run.log.caution(
            f"Caution: bias-corrected (and any BCa) p-values and intervals are missing for {' '.join(bcbad)}: every "
            f"completed {'replicate' if ctx.current else 'replication'} fell on one side of the estimate."
        )
    if ctx.jk_on:
        e.matrix("boot_ci_bca", ciba, rows=["ll", "ul"], cols=names)
        e.matrix("boot_p_bca", cbap[None, :], rows=["r1"], cols=names)
        e.matrix("boot_accel", cacc[None, :], rows=["r1"], cols=names)
        JK = acc.JK
        njk = int(np.sum(np.all(np.isfinite(JK), axis=1)))
        e.scalar("boot_jk_completed", njk)
        if njk < JK.shape[0]:
            run.log.caution(
                f"Caution: {JK.shape[0] - njk} of {JK.shape[0]} delete-one-cluster jackknife fits failed; the BCa "
                "acceleration uses the clusters that fitted."
            )
        if bcamiss > 0 and bdisp == "bca":
            run.log.caution(
                f"Caution: {bcamiss} reported coefficient(s) had no usable BCa family, so their p-value and interval "
                "are blank."
            )
    e.matrix("p", p_out[None, :], rows=["p"], cols=names)
    e.matrix("ci_l", l_out[None, :], rows=["ll"], cols=names)
    e.matrix("ci_u", u_out[None, :], rows=["ul"], cols=names)

    # the header and the record
    if o.cluster:
        modetext = "Bayesian cluster bootstrap" if ctx.mode == "bayes" else "cluster bootstrap"
        wcl = f"cluster({o.cluster})"
    else:
        modetext = "Bayesian bootstrap" if ctx.mode == "bayes" else "bootstrap"
        wcl = "observation-level"
    e.macro("wdid_vcespec", f"{modetext}, {wcl}, reps({acc.reps})")
    if v_posted:
        e.macro("wdid_vcvstate", "bootstrap")
        e.macro("vce", "bootstrap")
        e.macro("vcetype", "Bootstrap")
    else:
        e.macro("wdid_vcvstate", "absent")
    e.macro("boot_method", ctx.mode)
    e.scalar("boot_reps", acc.reps)
    e.scalar("boot_completed", acc.done)
    e.scalar("boot_failed", acc.fail)
    e.scalar("boot_level", level)
    e.macro("boot_stat", "t_pt" if ctx.bts else (lab if bdisp == "wald" else f"{lab}_wald"))
    e.macro("boot_display", bdisp)
    if bts is not None:
        e.scalar("boot_tstat", 1)
        e.matrix("boot_tstud", bts, rows=["n", "t_obs", "p_pctl", "qlo_pctl", "qhi_pctl", "live"], cols=names)
        e.matrix("boot_ase_obs", ase[None, :], rows=["r1"], cols=names)
        ctx.ase = ase
    if o.simultaneousbands:
        _band(ctx)
    dfr0 = e.scalars.get("df_r", np.nan)
    if np.isfinite(dfr0):
        e.scalar("df_r_analytic", dfr0)
    if np.isfinite(df):
        e.scalar("boot_df", df)
        e.scalar("df_r", df)
    else:
        e.scalar("df_r", np.nan)
    e.scalar("boot_N_V", nlw)
    e.scalar("boot_v_posted", 1 if v_posted else 0)
    if o.rseed not in (None, ""):
        e.macro("boot_seed", str(o.rseed))
    obs_row = e.matrices["b"].index[0] if len(e.matrices["b"].index) else "y1"
    # a difference of two matrices takes the stripes Stata gives it: the observed row name
    e.matrix("bias_boot", (mn - obs)[None, :], rows=[obs_row], cols=names)
    e.matrix("b_boot", mn[None, :], rows=["r1"], cols=names)
    e.matrix("boot_navail", cnt[None, :], rows=["r1"], cols=names)
    e.matrix("boot_comparator", obs[None, :], rows=[obs_row], cols=names)
    if acc.done <= MAX_MATDIM:
        ok = np.any(np.isfinite(A), axis=1)
        nr = int(ok.sum())
        rn = [f"r{j + 1}" for j in range(nr)]
        e.matrix("bootdist", A[ok], rows=rn, cols=names)
        if ctx.bts:
            e.matrix("bootdist_se", acc.S[ok], rows=rn, cols=names)


def _band(ctx: _Context) -> None:
    """``wooldid_esband, mode(bootstrap)``."""
    e, acc = ctx.e, ctx.acc
    level = ctx.level if 0 < ctx.level < 100 else 95.0
    S = acc.S if ctx.bts else None
    AO = ctx.ase if ctx.bts else None
    done: List[str] = []
    noband: List[Tuple[str, str]] = []
    anystud = False
    for key in ctx.fam_keys:
        found = re.match(r"^(.+)_s([0-9]+)$", key)
        base, sg = (found.group(1), found.group(2)) if found else (key, "")
        px = f"ES_{base}_" if sg == "" else f"ES_{base}_SG{sg}_"
        if len(f"esband_{key}") > 32:
            continue
        out, labels, c, n, stud, why = _bootband(acc.A, acc.obsb, acc.names, px, level, S, AO, ctx.current)
        if out is None:
            if why:
                noband.append((key, why))
            continue
        e.matrix(f"esband_{key}", out, rows=["lb", "ub", "relyr"], cols=labels)
        if len(f"esband_crit_{key}") <= 32:
            e.scalar(f"esband_crit_{key}", c)
        if len(f"esband_n_{key}") <= 32:
            e.scalar(f"esband_n_{key}", n)
        done.append(key)
        anystud = anystud or stud
    if not done:
        ctx.run.log.caution(band_caution(None, ctx.current))
        return
    if noband:
        ctx.run.log.caution(band_caution(noband, ctx.current))
    e.macro("esband_engine", "bootstrap-studentized" if anystud else "bootstrap")
    e.macro("esband_families", " ".join(done))
    e.scalar("esband_level", level)


def _walk(ctx: _Context) -> List[Tuple[str, str, str, float]]:
    """(equation, name, subgroup or ".", relative year) of each e(b) column."""
    e = ctx.e
    meta: List[Tuple[str, str, str, float]] = []
    tables: List[Tuple[str, pd.DataFrame]] = [(".", e.matrices["wdidmainresults"])]
    for sg in ctx.sgl:
        t = e.matrices.get(f"wdidsgresults_{sg}")
        if t is not None:
            tables.append((sg, t))
    for sg, t in tables:
        rel = t.iloc[:, 6].to_numpy(dtype=np.float64) if t.shape[1] > 6 else np.full(t.shape[0], np.nan)
        for r, full in enumerate(t.index):
            eq, nm = _split_name(full)
            meta.append((eq, nm, sg, float(rel[r])))
    return meta


def _wire_tests(ctx: _Context) -> None:
    """``wooldid_bootjnt``."""
    run, e, o, acc = ctx.run, ctx.e, ctx.o, ctx.acc
    df = ctx.df()
    A, obs = acc.A, acc.obsb
    meta = _walk(ctx)
    K = len(meta)
    sgl = ctx.sgl
    cautions: List[str] = []

    # joint pre-trend tests
    if o.jointtests and not ctx.bts and not getattr(o, "current_syntax", False):
        Wcols: List[Tuple[str, np.ndarray, float]] = []
        for fam in _FAMILIES:
            ename = "joint_Choriz" if "ame" in fam else "joint_horiz"
            if fam in ("att_it", "ame_it"):
                ename += "_i"
            for sgtag in [""] + sgl:
                sgw = "." if sgtag == "" else sgtag
                cols = [k for k in range(K) if meta[k][0] == f"ES_{fam}" and meta[k][2] == sgw and meta[k][3] < 0]
                if len(cols) < 2:
                    continue
                jp, jn, jw, Wr = _bootqf(A, obs, cols, np.eye(len(cols)))
                en = ename if sgtag == "" else f"{ename}_s{sgtag}"
                if np.isfinite(jp):
                    e.scalar(en, jp)
                    Wcols.append((en, Wr, jw))
        if Wcols:
            e.matrix("boot_jointW", np.column_stack([w for _, w, _ in Wcols]),
                     rows=[f"r{j + 1}" for j in range(acc.R)], cols=[n for n, _, _ in Wcols])
            e.matrix("boot_jointWobs", np.array([[w for _, _, w in Wcols]]), rows=["r1"], cols=[n for n, _, _ in Wcols])
            e.macro("boot_jt_family", "fixedmetric")
        else:
            e.macro("boot_jt_absent", "1")
    if o.jointtests and ctx.bts:
        jtok = acc.JW is not None
        jfk = list(acc.jnames) if jtok else []
        jwobs = np.full(len(jfk), np.nan)
        for fam in _FAMILIES:
            ename = "joint_Choriz" if "ame" in fam else "joint_horiz"
            if fam in ("att_it", "ame_it"):
                ename += "_i"
            for sgtag in [""] + sgl:
                fk = fam if sgtag == "" else f"{fam}_s{sgtag}"
                jp = np.nan
                if jtok and fk in jfk:
                    jk = jfk.index(fk)
                    wobs = _bootjwobs(e, fk, ctx.jobs)
                    if np.isfinite(wobs):
                        jwobs[jk] = wobs
                        jp, jn = _bootjp(acc.JW[:, jk], wobs)
                        if jn < 2:
                            jp = np.nan
                if np.isfinite(jp):
                    e.scalar(ename if sgtag == "" else f"{ename}_s{sgtag}", jp)
        if jtok:
            e.matrix("boot_jointW", acc.JW, rows=[f"r{j + 1}" for j in range(acc.JW.shape[0])], cols=jfk)
            e.matrix("boot_jointWobs", jwobs[None, :], rows=["r1"], cols=jfk)
            e.macro("boot_jt_family", "studentized")

    # the adversarial line test
    if o.adversarial or o.altmethod_adversarial:
        advok = ctx.bts and acc.AW is not None
        alt = bool(o.altmethod_adversarial)
        acols = list(acc.anames) if advok else []
        awobs = np.full(len(acols), np.nan)
        blank = 0
        miss = 0
        fewer: List[str] = []
        for ty in _FAMILIES:
            for sgtag in [""] + sgl:
                fk = ty if sgtag == "" else f"{ty}_s{sgtag}"
                ename = f"adversarial_pval_{ty}" + ("" if sgtag == "" else f"_s{sgtag}")
                if ename not in e.scalars:
                    continue
                jp, jn = np.nan, 0
                if advok:
                    acol = f"{fk}_a{int(alt)}"
                    if acol in acols:
                        ak = acols.index(acol)
                        wobs = _bootadvobs(e, fk, alt, ctx.aobs, int(o.esrelativeto), bool(o.timetrends))
                        if np.isfinite(wobs):
                            awobs[ak] = wobs
                            jp, jn = _bootjp(acc.AW[:, ak], wobs)
                            if jn < 2:
                                jp = np.nan
                if np.isfinite(jp):
                    e.scalar(ename, jp)
                    if jn < acc.done:
                        fewer.append(f"{ename} ({jn})")
                else:
                    e.scalar(ename, np.nan)
                    if advok:
                        miss += 1
                        e.matrices.pop(f"adversarial_line_{fk}", None)
                    else:
                        blank += 1
        if blank > 0:
            e.macro("boot_adv_absent", "1")
            pois = ", which is not available with poisson" if e.macros.get("wdid_poisson", "") else ""
            cautions.append(f"the adversarial pre-trend test failed: under bootstrap() it needs boottstat{pois}")
        if miss > 0:
            e.macro("boot_adv_absent", "1")
        if advok:
            e.matrix("boot_advW", acc.AW, rows=[f"r{j + 1}" for j in range(acc.AW.shape[0])], cols=acols)
            e.matrix("boot_advWobs", awobs[None, :], rows=["r1"], cols=acols)
    else:
        fewer = []

    # the across-subgroup equality tests
    if len(sgl) > 1:
        sgW: List[Tuple[str, np.ndarray, float]] = []
        blankflag = False
        why: List[str] = []
        pw0 = ctx.pw0
        qpw = _qpw(ctx) if ctx.bts else None
        for it in _EQ_ITEMS:
            for pre in ("", "pre_"):
                eqwant = "main" if pre == "" else "pretreatment"
                name = f"joint_{pre}{it}_allsgssame"
                cols: List[int] = []
                ok = True
                for sg in sgl:
                    found = None
                    for k in range(K):
                        if meta[k][0] == eqwant and meta[k][1] == it and meta[k][2] == sg:
                            found = k
                    if found is None:
                        ok = False
                    else:
                        cols.append(found)
                existed = name in e.scalars
                if not ctx.bts:
                    if existed:
                        e.scalar(name, np.nan)
                    jp = np.nan
                    if ok:
                        jp, jn, jw, Wr = _bootqf(A, obs, cols, _chain(len(cols)))
                    if np.isfinite(jp):
                        e.scalar(name, jp)
                        sgW.append((name, Wr, jw))
                    elif ok or existed:
                        e.scalar(name, np.nan)
                        blankflag = True
                        tag = "nostatistic" if ok else "unmapped"
                        if tag not in why:
                            why.append(tag)
                        if not ok:
                            cautions.append(
                                f"the {pre}{it} subgroup-equality test could not be reported due to an unexpected bug in "
                                "wooldid, possibly related to the values used to identify subgroups"
                            )
                elif ok:
                    jp = np.nan
                    if acc.P is not None and ctx.ase is not None and pw0 is not None:
                        pairidx = _pairidx(e, it if pre == "" else f"pre_{it}", sgl)
                        sel = pairidx.ravel(order="F")
                        sel = sel[np.isfinite(sel) & (sel >= 1)]
                        sgok = True
                        if qpw is not None:
                            sgok = bool(np.all(qpw[sel.astype(int) - 1] == 1))
                        if sgok:
                            jp = _bootsgw(ctx, cols, pairidx)
                    if np.isfinite(jp):
                        e.scalar(name, jp)
                    else:
                        e.scalar(name, np.nan)
                        blankflag = True
                        if "nostudentizedinputs" not in why:
                            why.append("nostudentizedinputs")
                elif existed:
                    e.scalar(name, np.nan)
                    blankflag = True
                    if "unmapped" not in why:
                        why.append("unmapped")
                    cautions.append(
                        f"the {pre}{it} subgroup-equality test could not be reported due to an unexpected bug in wooldid, "
                        "possibly related to the values used to identify subgroups"
                    )
        if sgW:
            e.matrix("boot_sgW", np.column_stack([w for _, w, _ in sgW]),
                     rows=[f"r{j + 1}" for j in range(acc.R)], cols=[n for n, _, _ in sgW])
            e.matrix("boot_sgWobs", np.array([[w for _, _, w in sgW]]), rows=["r1"], cols=[n for n, _, _ in sgW])
        if blankflag:
            e.macro("boot_sgjt_absent", "1")
            if why:
                e.macro("boot_sgjt_reason", " ".join(why))

    # the pairwise subgroup contrasts
    if "pwsgs" in e.matrices:
        cautions += _wire_pairs(ctx, meta, df)

    if fewer:
        cautions.append(", ".join(fewer) + " are based on fewer than the number of completed replicates")
    for text in cautions:
        run.log.caution(f"Caution: {text}.")


def _qpw(ctx: _Context) -> Optional[np.ndarray]:
    """``wooldid_bootqmask``'s pairwise part: 1 where the observed contrast standard error is
    usable and the row is not flagged degenerate (boottstat with subgroups)."""
    pw0 = ctx.pw0
    if pw0 is None or pw0.shape[1] < 2:
        return None
    se = pw0.iloc[:, 1].to_numpy(dtype=np.float64)
    q = ((se > 0) & np.isfinite(se)).astype(np.float64)
    for r in ctx.degrows:
        if 0 <= r < q.size:
            q[r] = 0.0
    return q


def _bootsgw(ctx: _Context, cols: List[int], pairidx: np.ndarray) -> float:
    acc = ctx.acc
    m = len(cols)
    if m < 2:
        return np.nan
    A = acc.A[:, cols]
    S = acc.S[:, cols]
    P = acc.P
    ob = acc.obsb[cols]
    ase = ctx.ase[cols]
    pwo = ctx.pw0.iloc[:, 1].to_numpy(dtype=np.float64)
    Cm = _chain(m)
    Wobs = _bootsgwo(ob, ase, pwo, pairidx, Cm)
    if not np.isfinite(Wobs):
        return np.nan
    Wr = []
    for r in range(A.shape[0]):
        W = _bootsgw1(A[r], S[r], P[r], pairidx, ob, Cm)
        if np.isfinite(W):
            Wr.append(W)
    n = len(Wr)
    if n < 2:
        return np.nan
    Wr = np.array(Wr)
    return (1 + int(np.sum(Wr >= Wobs - _tietol(Wobs)))) / (n + 1)


def _wire_pairs(ctx: _Context, meta, df: float) -> List[str]:
    e, acc = ctx.e, ctx.acc
    level = ctx.level
    pw = e.matrices["pwsgs"]
    P0 = pw.to_numpy(dtype=np.float64)
    nr = P0.shape[0]
    K = len(meta)
    A, obs = acc.A, acc.obsb
    pwts_on = ctx.bts and acc.P is not None
    pnames = list(acc.pnames) if pwts_on else []
    qpw = _qpw(ctx) if pwts_on else None
    prn = [str(r) for r in pw.index]
    sd, pct, bc, bca = P0.copy(), P0.copy(), P0.copy(), P0.copy()
    tp = P0.copy()
    tstud = np.full((6, nr), np.nan)
    unmapped = 0
    nop = str(e.macros.get("wdid_sgnopre", "")).split()
    nopr = str(e.macros.get("wdid_sgnoprerow", "")).split()
    zc = _crit(level, df)
    for rr, rn in enumerate(prn):
        eqn, nmn = _split_name(rn)
        ispre = "pre" in eqn
        item = eqn.replace("pre", "", 1).replace("_", "", 1) if ispre else eqn
        eqwant = "pretreatment" if ispre else "main"
        found = _PAIR_RE.match(nmn)
        fams = (sd, pct, bc, bca, tp)
        if not found:
            for M in fams:
                M[rr, 1:6] = np.nan
            unmapped += 1
            continue
        sga, sgb = found.group(1), found.group(3)
        ka = kb = None
        for k in range(K):
            if meta[k][0] == eqwant and meta[k][1] == item and meta[k][2] == sga:
                ka = k
            if meta[k][0] == eqwant and meta[k][1] == item and meta[k][2] == sgb:
                kb = k
        if ka is None or kb is None:
            for M in fams:
                M[rr, 1:6] = np.nan
            nx = ispre
            for s in ([sga] if ka is None else []) + ([sgb] if kb is None else []):
                row = nopr[nop.index(s)] if s in nop and nop.index(s) < len(nopr) else ""
                if not (row == "all" or (row == "ame" and item.startswith("ame"))):
                    nx = False
            if not nx:
                unmapped += 1
            continue
        est = P0[rr, 0]
        wse = _bootpw(A, ka, kb)
        live = np.isfinite(wse) and wse > 0
        if live:
            stat = est / wse
            sd[rr, 1:6] = [wse, stat, _tail2(stat, df), est - zc * wse, est + zc * wse]
        else:
            sd[rr, 1:6] = np.nan
        pp = _bootpp(A, ka, kb, level, obs, ctx.current)
        if live and np.isfinite(pp["lb"]) and np.isfinite(pp["ub"]):
            pct[rr, 1:6] = [wse, est / wse, pp["p"], pp["lb"], pp["ub"]]
        else:
            pct[rr, 1:6] = np.nan
        if live and np.isfinite(pp["blb"]) and np.isfinite(pp["bub"]):
            bc[rr, 1:6] = [wse, est / wse, pp["bp"], pp["blb"], pp["bub"]]
        else:
            bc[rr, 1:6] = np.nan
        alb = aub = ap = np.nan
        if ctx.bdisp == "bca":
            alb, aub, ap = _bootppa(A, ka, kb, level, obs, acc.JK, ctx.current)
        if live:
            bca[rr, 1:3] = [wse, est / wse]
            if np.isfinite(alb) and np.isfinite(aub):
                bca[rr, 3:6] = [ap, alb, aub]
            else:
                bca[rr, 3:6] = np.nan
        else:
            bca[rr, 1:6] = np.nan
        if pwts_on:
            pwj = pnames.index(rn) if rn in pnames else -1
            # a row outside the replicate rule's required set (flagged degenerate) is blanked;
            # qpw follows the observed e(pwsgs) rows, which these are
            pwq = qpw is None or bool(qpw[rr] == 1)
            if pwj >= 0 and pwq and np.isfinite(P0[rr, 1]) and P0[rr, 1] > 0:
                tstud[:, rr] = _bootpwt(A, ka, kb, acc.P, pwj, P0[rr, 0], P0[rr, 1], level)
            if tstud[5, rr] == 1:
                tp[rr, 1:6] = [P0[rr, 1], tstud[1, rr], tstud[2, rr], est - tstud[4, rr] * P0[rr, 1],
                               est - tstud[3, rr] * P0[rr, 1]]
            else:
                tp[rr, 1:6] = np.nan
    lab = "t" if np.isfinite(df) else "z"
    pwc = _rename(pw.columns, {"t": lab})
    pwc = _rename(pwc, {"z": lab})
    if level != 95:
        lt = level_text(level)
        pwc = _rename(pwc, {"lb_95ci": f"lb_{lt}ci", "ub_95ci": f"ub_{lt}ci"})
    if pwts_on:
        shown = tp
        pwc = _rename(pwc, {"t": "t_pt"})
        pwc = _rename(pwc, {"z": "t_pt"})
        pwc = _rename(pwc, {"se": "se_analytic"})
    else:
        shown = {"percentile": pct, "bc": bc, "bca": bca}.get(ctx.bdisp, sd)
    pwc0 = _rename(pwc, {"t_pt": lab})
    pwc0 = _rename(pwc0, {"se_analytic": "se"})
    pwcw = _rename(pwc0, {"t": "t_wald"})
    pwcw = _rename(pwcw, {"z": "z_wald"})
    if not pwts_on and ctx.bdisp != "wald":
        pwc = pwcw
    idx = list(pw.index)
    e.matrix("pwsgs", pd.DataFrame(shown, index=idx, columns=pwc))
    e.matrix("boot_wald_pwsgs", pd.DataFrame(sd, index=idx, columns=pwc0))
    e.matrix("boot_pctl_pwsgs", pd.DataFrame(pct, index=idx, columns=pwcw))
    e.matrix("boot_bc_pwsgs", pd.DataFrame(bc, index=idx, columns=pwcw))
    if ctx.bdisp == "bca":
        e.matrix("boot_bca_pwsgs", pd.DataFrame(bca, index=idx, columns=pwcw))
    if pwts_on:
        e.matrix("boot_tpctl_pwsgs", pd.DataFrame(tp, index=idx, columns=pwc))
        e.matrix("boot_tstud_pwsgs", tstud, rows=["n", "t_obs", "p_pctl", "qlo_pctl", "qhi_pctl", "live"], cols=prn)
        if acc.done <= MAX_MATDIM:
            ok = np.any(np.isfinite(A), axis=1)
            e.matrix("bootdist_pwse", acc.P[ok], rows=[f"r{j + 1}" for j in range(int(ok.sum()))], cols=prn)
    out: List[str] = []
    if unmapped > 0:
        out.append(
            f"{unmapped} pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in wooldid, "
            "possibly related to the values used to identify subgroups"
        )
    if ctx.bts and ctx.o.cluster and ctx.ndegen > 0:
        out.append(
            "the cluster() variable appears to be at or above the level of your i variable. Analytic standard errors, "
            "and by extension boottstat standard errors, are likely invalid in this setting"
        )
    return out


def _wire_cells(ctx: _Context) -> None:
    """``wooldid_bootcellsx``."""
    run, e, acc = ctx.run, ctx.e, ctx.acc
    level = ctx.level
    bdisp = ctx.bdisp
    bca = bdisp == "bca"
    if bca:
        bdisp = "bc"
    df = ctx.df()
    zc = _crit(level, df)
    famlist = ["percentile"] if ctx.bts else ["percentile", "bc", "wald"]
    gt = e.matrices.get("gteffects")
    if gt is not None and "cell_gt" in acc.cells:
        if bca:
            run.log.caution("Caution: bootdisplay(bca) not compatible with gteffects; gteffects results show bc intervals instead.")
        Agt, gcols = acc.cells["cell_gt"]
        Sgt = acc.cells.get("cell_gtse", (None, []))[0] if ctx.bts else None
        M0 = gt.to_numpy(dtype=np.float64)
        keys = _cellkeys_gt(M0)
        sel = None
        for fam in famlist:
            tag = "pctl" if fam == "percentile" else fam
            M = _cellwire(M0, keys, Agt, gcols, Sgt, (4, 5, 6, 7, 8), fam, level, zc, df, ctx.current)
            frame = pd.DataFrame(M, index=list(gt.index), columns=list(gt.columns))
            if fam == bdisp:
                sel = frame
            e.matrix(f"boot_{tag}_gteffects", frame)
        if sel is not None:
            e.matrix("gteffects", sel)
        e.macro("boot_gteffects_family", bdisp)
    # the cfx accumulators are numbered over the e(wdid_cfxmats) matrices that exist
    names = [nm for nm in str(e.macros.get("wdid_cfxmats", "")).split() if nm in e.matrices]
    ncfx = 0
    nshort, nfew = 0, np.inf
    for k, nm in enumerate(names, start=1):
        mat = e.matrices[nm]
        if f"cell_cfx{k}" not in acc.cells:
            continue
        if mat.shape[1] < 6:
            continue
        ncfx += 1
        Acf, ccols = acc.cells[f"cell_cfx{k}"]
        Scf = acc.cells.get(f"cell_cfx{k}se", (None, []))[0] if ctx.bts else None
        M0 = mat.to_numpy(dtype=np.float64)
        keys = _cellkeys_cfx(mat.index)
        if ctx.current and acc.done > 0:
            # cells resting on fewer draws than the completed replicates, counted once each
            pos = {c: k for k, c in enumerate(ccols)}
            for i, key in enumerate(keys):
                if key in pos and np.isfinite(M0[i, 0]):
                    n = int(np.isfinite(Acf[:, pos[key]]).sum())
                    if n < acc.done:
                        nshort += 1
                        nfew = min(nfew, n)
        sel = None
        for fam in famlist:
            tag = "pctl" if fam == "percentile" else fam
            M = _cellwire(M0, keys, Acf, ccols, Scf, (0, 1, 3, 4, 5), fam, level, zc, df, ctx.current)
            with np.errstate(divide="ignore", invalid="ignore"):
                M[:, 2] = M[:, 0] / M[:, 1]
            frame = pd.DataFrame(M, index=list(mat.index), columns=list(mat.columns))
            if fam == bdisp:
                sel = frame
            if len(f"boot_{tag}_{nm}") <= 32:
                e.matrix(f"boot_{tag}_{nm}", frame)
        if sel is not None:
            e.matrix(nm, sel)
    if bca and ncfx > 0:
        run.log.caution("Caution: bootdisplay(bca) not compatible with makecfxplots; makecfxplots results show bc intervals instead.")
    if nshort > 0:
        run.log.caution(f"Caution: {nshort} continuous-treatment plot cell(s) are based on fewer than the number of "
                        f"completed replicates (as few as {nfew}).")


def wire(run, accumulators: Any) -> None:
    """Replace the observed run's inference with the bootstrap's.

    ``run`` is the observed run (its results posted); ``accumulators`` holds the
    replication estimates (see the module docstring).  Writes ``run.e`` and logs the
    cautions of the rewiring, in the Stata command's order.
    """
    from ._subgroups import pairwise_degeneracy

    e = run.e
    o = run.o
    acc = _Inputs(run, accumulators)
    ctx = _Context(run, acc)
    # the pairwise rows whose analytic standard error is degenerate (boottstat with cluster())
    ctx.degrows, ctx.ndegen = [], 0
    if ctx.bts and o.cluster and o.subgroups:
        rows, _ = pairwise_degeneracy(e)
        ctx.degrows, ctx.ndegen = rows, len(rows)
    _wire_tables(ctx)
    if acc.reid and o.cluster and acc.nest is not None:
        e.scalar("boot_reid", float(acc.nest))
        if acc.nest and acc.covsub:
            e.scalar("boot_covsub", float(acc.covsub))
    if acc.sesmall is not None:
        e.scalar("boot_sesmall", float(acc.sesmall))
    _wire_tests(ctx)
    if o.pretrendpower:
        from ._ptp import diagnostics

        diagnostics(run)
    if o.gteffects or o.makecfxplots:
        _wire_cells(ctx)
    if getattr(o, "current_syntax", False):
        e.macro("boot_citype", e.macros.pop("boot_display", ctx.bdisp))
        e.macro("boot_stat", "t" if np.isfinite(ctx.df()) else "z")
        e.macro("wdid_vcespec", e.macros.get("wdid_vcespec", "").split(", reps(")[0])
        if "boot_pctl_mainresults" in e.matrices:
            e.matrix("boot_percentile_mainresults", e.matrices["boot_pctl_mainresults"])
        # The modern command has no studentized-bootstrap companion option.
        # The count was an implementation diagnostic of that removed path.
        e.drop("boot_sesmall")
        for table in e.matrices.values():
            # in place, on the stored frame (pandas deprecates rename's inplace keyword)
            table.columns = [{"t_wald": "t", "z_wald": "z"}.get(c, c) for c in table.columns]

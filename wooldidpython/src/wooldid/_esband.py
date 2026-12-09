"""Simultaneous (sup-t) confidence bands over event-study horizons, option
``simultaneousbands``, on the analytic path.

For each event-study family with a covariance in ``e()`` the band is
``b_h +/- c * se_h``, where ``c`` is the ``level()`` quantile of
``max_h |z_h|`` for ``z ~ N(0, R)``, ``R`` the family's correlation matrix (Montiel
Olea and Plagborg-Moller 2019).  With residual degrees of freedom each draw's
maximum is divided by one common ``sqrt(chi2_df / df)``, which makes it the sup of
a multivariate t.  ``c`` is simulated from 100,000 draws.

Horizons with a non-positive or missing variance are dropped before the draw; a
family with fewer than two usable horizons gets no band.  ``R``'s symmetric
square root is formed from its eigen-decomposition with eigenvalues below 1e-12
of the largest set to zero.  The simulated quantile is the Stata bootstrap's
order-statistic rule (the average of the two adjacent order statistics when
``n * p`` is an integer).

The draws are made on a fixed seed per family,
``20260907 + (sum_j j * code(key[j])) mod 1000000`` over the characters of the
family key, so a family's band does not depend on which other families are
banded.  The normal and chi-squared draws come from :func:`draws`.
"""

from __future__ import annotations

from typing import Callable, List, Optional, Sequence, Tuple

import numpy as np

__all__ = ["screen", "analytic", "family_seed", "band", "draws", "sim_quantile", "band_caution"]

N_DRAWS = 100000


def family_seed(key: str) -> int:
    """The fixed seed of one family's draws."""
    total = sum((j + 1) * ord(ch) for j, ch in enumerate(key))
    return 20260907 + total % 1000000


def draws(seed: int, m: int, nd: int, df: Optional[float]) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """``m x nd`` standard normal draws and, with finite ``df``, ``nd`` chi-squared(df) draws.

    Stata draws these with ``rnormal()`` and ``rchi2()`` from its 64-bit Mersenne
    Twister; this implementation draws them from numpy's generator seeded with the
    same per-family seed, so the band is reproducible but its critical value
    differs from Stata's by simulation error.
    """
    gen = np.random.Generator(np.random.PCG64(int(seed)))
    Z = gen.standard_normal((m, nd))
    C = gen.chisquare(df, nd) if (df is not None and np.isfinite(df)) else None
    return Z, C


def sim_quantile(v: np.ndarray, p: float) -> float:
    """The order statistic at probability ``p`` of the sorted vector ``v`` (the
    average of the two adjacent ones when ``n * p`` is an integer)."""
    n = v.size
    x = n * p
    if x == np.floor(x) and x >= 1:
        xi = int(x)
        return float((v[xi - 1] + v[min(xi + 1, n) - 1]) / 2.0)
    return float(v[max(min(int(np.ceil(x)), n), 1) - 1])


def _relyr(label: str) -> float:
    if label[:4] == "post":
        try:
            return float(label[4:])
        except ValueError:
            return np.nan
    if label[:3] == "pre":
        try:
            return -float(label[3:])
        except ValueError:
            return np.nan
    return np.nan


def band(
    V0: np.ndarray,
    b0: np.ndarray,
    labels: List[str],
    level: float,
    df: Optional[float],
    source: Callable[[int, Optional[float]], Tuple[np.ndarray, Optional[np.ndarray]]],
    nd: int = N_DRAWS,
) -> Tuple[Optional[np.ndarray], List[str], float]:
    """One family's band: ``(rows lb/ub/relyr by usable horizon, their labels, c)``.

    ``source(m, df)`` returns the ``m x nd`` normal draws and the chi-squared draws.
    Returns ``(None, [], nan)`` when fewer than two horizons are usable or the
    simulated quantile is not positive.
    """
    V0 = np.asarray(V0, dtype=np.float64)
    b0 = np.asarray(b0, dtype=np.float64).ravel()
    k = V0.shape[0]
    if k < 2 or V0.shape[1] != k or b0.size != k or nd < 100:
        return None, [], np.nan
    rel = np.array([_relyr(lb) for lb in labels])
    diag = np.diag(V0)
    with np.errstate(invalid="ignore"):
        sel = np.nonzero((diag > 0) & np.isfinite(diag) & np.isfinite(b0) & np.isfinite(rel))[0]
    m = sel.size
    if m < 2:
        return None, [], np.nan
    V = V0[np.ix_(sel, sel)]
    sd = np.sqrt(np.diag(V))
    R = V / np.outer(sd, sd)
    R = (R + R.T) / 2.0
    lam, U = np.linalg.eigh(R)
    tol = float(np.max(lam)) * 1e-12
    lam = np.where((lam < tol) | ~np.isfinite(lam), 0.0, lam)
    L = (U * np.sqrt(lam)) @ U.T
    Z, C = source(m, df)
    M = np.max(np.abs(L @ Z), axis=0)
    if df is not None and np.isfinite(df) and df > 0:
        M = M / np.sqrt(C / df)
    M = np.sort(M)
    c = sim_quantile(M, level / 100.0)
    if not (np.isfinite(c) and c > 0):
        return None, [], np.nan
    out = np.vstack([b0[sel] - c * sd, b0[sel] + c * sd, rel[sel]])
    return out, [labels[j] for j in sel], c


def band_caution(noband: Optional[Sequence[Tuple[str, str]]], current: bool) -> str:
    """The caution of ``wooldid_esband`` when no family (``noband`` None) or only some
    families got a band; ``noband`` lists (family, reason) of the families attempted and
    refused.  The current interface names the families only."""
    if noband is None:
        text = ("Caution: no simultaneous bands could be built, for want of sufficient event study data with valid "
                "VCV information.")
        return text if current else text + " Only pointwise intervals are shown."
    head = "Caution: a simultaneous band was drawn for some event-study families and not others. No band for: "
    if current:
        return head + " ".join(key for key, _ in noband) + "."
    return (head + "".join(f"{key} ({why}); " for key, why in noband)
            + "The figures for those families show their pointwise intervals only.")


def screen(run) -> None:
    """``simultaneousbands`` is refused under ``permute()``."""
    from ._errors import WooldidError

    if run.o.simultaneousbands and run.o.permute:
        raise WooldidError("Error: simultaneousbands is not available under permute().", rc=198)


def analytic(run, source: Optional[Callable] = None) -> None:
    """Simulate and store the band of every event-study family with a covariance.

    Stored: ``e(esband_<key>)`` (rows ``lb``, ``ub``, ``relyr``; one column per
    banded horizon), ``e(esband_crit_<key>)``, and ``e(esband_engine)``,
    ``e(esband_families)``, ``e(esband_level)``, ``e(esband_ndraw)``.  ``source``,
    when given, replaces :func:`draws` (``source(seed, m, nd, df)``).
    """
    e = run.e
    level = float(run.level)
    if level <= 0 or level >= 100:
        level = 95.0
    df = run.df_r if (run.df_r is not None and np.isfinite(run.df_r) and run.df_r > 0) else None
    keys = ["att", "att_it", "ame", "ame_it"]
    for sg in getattr(run, "sglist", []) or []:
        keys += [f"att_s{sg}", f"att_it_s{sg}", f"ame_s{sg}", f"ame_it_s{sg}"]
    # families whose covariance was withheld under cell containment (a voided ame block aside)
    held = set()
    for key, fam in run.es.items():
        Vf = fam.get("V")
        if not fam.get("withhold_V") or Vf is None:
            continue
        if getattr(run, "amevoid", False) and key.startswith("ame"):
            continue
        dg = np.diag(np.asarray(Vf, dtype=np.float64))
        if np.any((dg > 0) & np.isfinite(dg)):
            held.add(key)
    draw = source or draws
    current = bool(getattr(run.o, "current_syntax", False))
    done: List[str] = []
    noband: List[Tuple[str, str]] = []
    for key in keys:
        if len(f"esband_{key}") > 32:
            continue
        seed = family_seed(key)
        if current and run.o.rseed:
            seed = (int(float(run.o.rseed)) + seed - 20260907) % 2147483648
        if f"V_es_{key}" not in e.matrices or f"b_es_{key}" not in e.matrices:
            if key in held:
                noband.append((key, "its variance was withheld under cell containment"))
            continue
        Vm = e.matrices[f"V_es_{key}"]
        bm = e.matrices[f"b_es_{key}"]
        labels = [str(c) for c in Vm.columns]
        out, used, c = band(
            Vm.to_numpy(dtype=np.float64),
            bm.to_numpy(dtype=np.float64).ravel(),
            labels,
            level,
            df,
            lambda m, d, s=seed: draw(s, m, N_DRAWS, d),
        )
        if out is None:
            noband.append((key, "fewer than two horizons of this family have a usable variance"))
            continue
        e.matrix(f"esband_{key}", out, rows=["lb", "ub", "relyr"], cols=used)
        if len(f"esband_crit_{key}") <= 32:
            e.scalar(f"esband_crit_{key}", c)
        done.append(key)
    if not done:
        run.log.caution(band_caution(None, current))
        return
    if noband:
        run.log.caution(band_caution(noband, current))
    e.macro("esband_engine", "analytic-simulated")
    e.macro("esband_families", " ".join(done))
    e.scalar("esband_level", level)
    e.scalar("esband_ndraw", N_DRAWS)
    if getattr(run.o, "current_syntax", False) and run.o.rseed:
        e.macro("esband_seed", str(run.o.rseed))

"""The interface between wooldid's model builder and its regression engines.

Two engines implement it: :func:`wooldid._ols.fit_ols` (the counterpart of
``reghdfe``) and :func:`wooldid._ppml.fit_ppml` (the counterpart of ``ppmlhdfe``).
Both take an :class:`EngineSpec` and return an :class:`EngineFit`.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence

import numpy as np

from ._hdfe import AbsorbTerm

__all__ = ["EngineSpec", "EngineFit"]


@dataclass
class EngineSpec:
    """Everything a regression engine needs.

    Attributes
    ----------
    y : (N,) outcome.
    X : (N, K) explicit regressors, in the column order Stata's expansion of the
        command would give them (the order decides which column of a collinear
        set is dropped).
    xnames : K column names.
    absorb : the absorbed terms, in ``absorb()`` order.
    weights : (N,) weights or None.
    weight_type : ``"aweight"``, ``"pweight"``, ``"fweight"``, ``"iweight"`` or None.
    vce : ``"unadjusted"``, ``"robust"`` or ``"cluster"``.
    clusters : one integer/float array per clustering variable (multi-way when
        more than one).
    cluster_names : their names, for nesting checks against the absorbed terms.
    tol : the solver tolerance (``tol(1e-#)`` in Stata; wooldid's ``regtol()``).
    compute_vce : False asks for coefficients only (fast mode and replications).
    """

    y: np.ndarray
    X: np.ndarray
    xnames: List[str]
    absorb: Sequence[AbsorbTerm] = field(default_factory=list)
    weights: Optional[np.ndarray] = None
    weight_type: Optional[str] = None
    vce: str = "unadjusted"
    clusters: Sequence[np.ndarray] = field(default_factory=list)
    cluster_names: Sequence[str] = field(default_factory=list)
    tol: float = 1e-9
    compute_vce: bool = True


@dataclass
class EngineFit:
    """What a regression engine returns.

    ``b`` and ``V`` have one entry per column of ``EngineSpec.X``; a column the
    engine dropped (collinear with the absorbed terms or with earlier columns)
    has ``omitted[k] = True``, coefficient 0 and a zero row and column in ``V``,
    which is how Stata posts an omitted coefficient.

    ``sample`` marks the rows of the input that the engine kept (singleton groups
    and, under poisson, separated observations are dropped).

    Scalars the engine does not define are left as ``nan`` (Stata's missing).

    ``V_cons``, when the engine computes it, is the constant's row of the
    covariance matrix Stata posts: its covariance with each of the K
    coefficients, followed by its own variance (K + 1 entries).
    """

    b: np.ndarray
    V: Optional[np.ndarray]
    omitted: np.ndarray
    xnames: List[str]
    sample: np.ndarray
    N: int
    df_r: float = np.nan
    df_m: float = np.nan
    df_a: float = np.nan
    N_clust: float = np.nan
    N_clust_list: Sequence[int] = field(default_factory=list)
    rss: float = np.nan
    rmse: float = np.nan
    r2: float = np.nan
    r2_a: float = np.nan
    r2_within: float = np.nan
    r2_a_within: float = np.nan
    F: float = np.nan
    ll: float = np.nan
    ll_0: float = np.nan
    r2_p: float = np.nan
    chi2: float = np.nan
    cons: float = np.nan
    V_cons: Optional[np.ndarray] = None
    vce: str = "unadjusted"
    converged: bool = True
    n_singletons: int = 0
    n_separated: int = 0
    rank: int = 0
    notes: List[str] = field(default_factory=list)

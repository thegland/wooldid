"""Bootstrap inference: the resampling engine.

``bootstrap(standard)`` resamples clusters (observations without ``cluster()``)
with replacement; ``bootstrap(bayes)`` reweights clusters by Dirichlet(1, ..., 1)
mass.  Each replication re-estimates the observed run's specification and its
estimates are collected, name-aligned with the observed ``e(b)``, into
:class:`BootAccumulators`, which :func:`wooldid._bootwire.wire` turns into the
reported inference.

The draws reproduce Stata's: the same seed gives the same resamples, replication
by replication (``bsample`` under ``cluster() idcluster()``, plain ``bsample``,
and ``rgamma(1, 1, 1, 1)`` for the Dirichlet weights), taken from the session
stream of :mod:`wooldid._stata_rng`.

A replication takes one of four routes (the Stata command's ``wooldid_bootrun``):

* the count route: the resample enters as a weight on the original rows
  (multiplicity times the user's weight), as an analytic weight (a sampling weight
  under ``poisson``; a frequency weight under ``boottstat`` without ``cluster()``
  and without a user weight).  ``bootstrap(bayes)`` always takes it, with the
  cluster's Dirichlet mass as the multiplier;
* the re-identification route (``bootstrap(standard)`` with a cell-weighted
  estimand, or ``boottstat`` with ``cluster()``): the drawn clusters are copied
  physically; when every unit of ``i`` lies inside one cluster each copy gets fresh
  ``i`` codes, otherwise ``i`` is kept; under ``boottstat`` the replication
  clusters on the resampled cluster identity;
* the physical route without re-identification (``boottstat``, no ``cluster()``,
  a user weight): drawn observations are copied and keep the user's weight.

A replication (or a jackknife fit of ``bootdisplay(bca)``) that raises
:class:`~wooldid._errors.WooldidError` (the replicated specification refused, as the
Stata command's nested call returns a nonzero code) is a failed replication; its draw
has been taken all the same.  Any other exception stops the run and propagates,
including :class:`~wooldid._errors.WooldidNotImplementedError` (a feature this
implementation lacks): in Python it signals a defect, where the Stata command would
count one more failed replication.
"""

from __future__ import annotations

import os
import re
import sys
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ._errors import WooldidError, WooldidNotImplementedError

__all__ = [
    "BootAccumulators",
    "CellAccumulator",
    "validate",
    "control",
    "execute",
    "run_replications",
    "replay_draws",
    "ReplayDraws",
    "read_bootsave",
    "write_bootsave",
]


# ----------------------------------------------------------------------------
# the hand-over to the rewiring
# ----------------------------------------------------------------------------
@dataclass
class CellAccumulator:
    """Replication estimates of one cell-level surface.

    ``name`` is ``"gteffects"`` for ``e(gteffects)`` or the name of an ``e(cfx*)``
    matrix.  ``keys`` are the column keys Stata gives the accumulator: for
    ``e(gteffects)`` ``k<i>_<onset>_<relyr>`` built from the row's columns 1, 2
    and 4 (``strtoname`` of ``"k" + %16.0g ...``); for a cfx matrix
    ``r<roweq>_<rowname>`` (``strtoname``), one per row of the observed matrix and
    in its row order.  ``acc[r, k]`` is replication r's estimate of cell k
    (gteffects column 5, cfx column 1), nan where the replication did not produce
    the cell or failed; ``seacc`` (boottstat only) is the cell's analytic standard
    error in that replication (gteffects column 6, cfx column 2), nan unless in
    (0, inf).
    """

    name: str
    keys: List[str]
    acc: np.ndarray
    seacc: Optional[np.ndarray] = None


@dataclass
class BootAccumulators:
    """Everything the replication loop hands to the rewiring (Stata's
    ``wooldid_bootrun`` output: the tempname matrices and c_locals of the shell).

    Arrays use nan for Stata's missing.  Replication rows are in replication order
    (row r - 1 is replication r); a failed replication keeps its row, all nan, in
    every replication accumulator (``acc``, ``seacc``, ``pwseacc``, ``jwacc``,
    ``awacc`` and the cell accumulators).  Column order and names are those of the
    corresponding Stata matrices, so ``bootsave()`` writes them unchanged.

    Coefficients
        ``names`` (K): the observed ``e(b)`` column names, e.g. ``main_att``,
        ``ES_att_pre1``, ``main_SG1_att``.  ``obsb`` (K,): the observed ``e(b)``.
        ``acc`` (R, K): each replication's ``e(b)`` aligned by name; an ame-family
        column (name containing ``"ame"``) that a replication returns as exactly 0
        where the observed value is nonzero is left nan (``wooldid_bootgrab``).
        ``qmask`` (K,) int: the required set read off the observed fit
        (``wooldid_bootqmask``): 0 = the observed estimate is missing (excluded
        from inference), 1 = required, 2 = required with its standard error
        (boottstat and an observed se in (0, inf)).

    Studentized inputs (``boottstat``; otherwise None / empty)
        ``seacc`` (R, K): each replication's standard errors (sqrt of its ``e(V)``
        diagonal, kept only in (0, inf)).  ``pw_names`` (npw): the observed
        ``e(pwsgs)`` row names as ``"eq:name"``; ``pwseacc`` (R, npw): each
        replication's pairwise-contrast se (its ``e(pwsgs)`` column 2, matched by
        row name).  ``qpwmask`` (npw,): 1 where the observed pairwise se is in
        (0, inf) and the row is not flagged degenerate.  ``pwdeg_rows`` (1-based
        rows of ``e(pwsgs)``) and ``pwdeg_n``: the degenerate pairwise rows
        ``wooldid_sgdeg``'s detect mode found on the observed fit (passed to
        ``wooldid_bootjnt`` as ``pwdeg()``).
        ``jw_keys``: the event-study family keys of the joint pre-trend statistic
        (columns of ``jwacc``, Stata's ``e(boot_jointW)``); ``jobs`` / ``jobs_names``:
        the observed pre-horizon coefficients stacked over those families, named
        ``(family key, horizon name)``; ``jwacc`` (R, nkeys): each replication's
        recentred Wald statistic; ``jq`` (nkeys,): 1 where the observed statistic
        exists (a required statistic of the replicate rule).  Present only under
        ``jointtests``.
        ``aw_cols``: ``<key>_a0`` (and ``<key>_a1`` under altmethod_adversarial),
        the columns of ``awacc`` (Stata's ``e(boot_advW)``); ``aobs`` /
        ``aobs_names``: the observed coefficients over all horizons per family;
        ``awacc`` (R, ncols): each kept replication's recentred adversarial
        statistic.  Present only under ``adversarial``.

    Cell surfaces (``gteffects``, ``makecfxplots``)
        ``gt``: the ``e(gteffects)`` accumulator or None; ``cfx``: one per
        ``e(cfx*)`` matrix in ``e(wdid_cfxmats)`` order (Stata's ``wdb_cfxname<k>``).

    The resample (``bootsave()`` only, and only under ``cluster()``)
        ``wmat`` (R, C): the multiplicity of each cluster (standard) or its
        Dirichlet multiplier (bayes) per replication, clusters in ascending order
        of the cluster variable; ``w_names`` (C): ``w_<cluster value>``; ``wobs``:
        the observed row's value (1, or 1/C under bayes).

    BCa (``bootdisplay(bca)``)
        ``jkacc`` (C, K): delete-one-cluster jackknife estimates, clusters in
        ascending order (a failed fit leaves its row nan).

    Run facts
        ``mode`` ("standard" | "bayes"), ``reps`` (R), ``done`` / ``fail``
        (completed and failed replications), ``nclus`` (resampling units: clusters,
        or observations without ``cluster()``), ``sesmall`` (kept replications with
        a tiny standard error), ``reid`` / ``phys`` (the resampling route),
        ``nest`` (1 when every i lies inside one cluster: drawn copies got fresh
        unit codes), ``covsub`` (covariate terms re-keyed to the fresh unit code),
        ``bootdf`` (the resolved ``bootdf()``: as given, else ``clusters`` with
        ``cluster()`` and ``normal`` without), ``seed`` (``rseed()`` as given) and
        ``rngstate`` (Stata's ``c(rngstate)`` before the first draw, empty when the
        stream cannot report it).
    """

    mode: str
    reps: int
    names: List[str]
    obsb: np.ndarray
    acc: np.ndarray
    qmask: np.ndarray
    seacc: Optional[np.ndarray] = None
    pw_names: List[str] = field(default_factory=list)
    pwseacc: Optional[np.ndarray] = None
    qpwmask: Optional[np.ndarray] = None
    pwdeg_rows: List[int] = field(default_factory=list)
    pwdeg_n: int = 0
    jw_keys: List[str] = field(default_factory=list)
    jobs: Optional[np.ndarray] = None
    jobs_names: List[Tuple[str, str]] = field(default_factory=list)
    jwacc: Optional[np.ndarray] = None
    jq: Optional[np.ndarray] = None
    aw_cols: List[str] = field(default_factory=list)
    aobs: Optional[np.ndarray] = None
    aobs_names: List[Tuple[str, str]] = field(default_factory=list)
    awacc: Optional[np.ndarray] = None
    gt: Optional[CellAccumulator] = None
    cfx: List[CellAccumulator] = field(default_factory=list)
    wmat: Optional[np.ndarray] = None
    w_names: List[str] = field(default_factory=list)
    wobs: float = 1.0
    jkacc: Optional[np.ndarray] = None
    done: int = 0
    fail: int = 0
    nclus: int = 0
    sesmall: int = 0
    reid: bool = False
    phys: bool = False
    nest: int = 0
    covsub: int = 0
    bootdf: str = ""
    seed: str = ""
    rngstate: str = ""

    def frame(self, which: str = "acc") -> Optional[pd.DataFrame]:
        """An accumulator as a DataFrame with Stata's column names (``acc``,
        ``seacc``, ``pwseacc``, ``jwacc``, ``awacc``, ``wmat`` or ``jkacc``)."""
        cols = {
            "acc": self.names,
            "seacc": self.names,
            "jkacc": self.names,
            "pwseacc": self.pw_names,
            "jwacc": self.jw_keys,
            "awacc": self.aw_cols,
            "wmat": self.w_names,
        }[which]
        values = getattr(self, which)
        if values is None:
            return None
        return pd.DataFrame(values, columns=list(cols))

    def as_frames(self) -> Dict[str, Any]:
        """The accumulators as named DataFrames under the names of the Stata
        command's tempnames (``acc``, ``seacc``, ``pwseacc``, ``jwacc``, ``awacc``,
        ``jk``, and ``cells`` with ``gt``, ``gtse``, ``cfx<k>``, ``cfx<k>se``),
        with the run facts beside them."""
        out: Dict[str, Any] = {
            "acc": self.frame("acc"),
            "seacc": self.frame("seacc"),
            "pwseacc": self.frame("pwseacc"),
            "jwacc": self.frame("jwacc"),
            "awacc": self.frame("awacc"),
            "jk": self.frame("jkacc"),
            "wmat": self.frame("wmat"),
        }
        cells: Dict[str, pd.DataFrame] = {}
        if self.gt is not None:
            cells["gt"] = pd.DataFrame(self.gt.acc, columns=list(self.gt.keys))
            if self.gt.seacc is not None:
                cells["gtse"] = pd.DataFrame(self.gt.seacc, columns=list(self.gt.keys))
        for k, cell in enumerate(self.cfx, start=1):
            cells[f"cfx{k}"] = pd.DataFrame(cell.acc, columns=list(cell.keys))
            if cell.seacc is not None:
                cells[f"cfx{k}se"] = pd.DataFrame(cell.seacc, columns=list(cell.keys))
        out["cells"] = cells
        for name in ("mode", "reps", "done", "fail", "nclus", "sesmall", "reid", "phys", "nest", "covsub",
                     "bootdf", "seed", "rngstate", "pwdeg_n", "pwdeg_rows", "wobs"):
            out[name] = getattr(self, name)
        return out


# ----------------------------------------------------------------------------
# small Stata equivalents
# ----------------------------------------------------------------------------
def _refuse(text: str, rc: int = 198) -> None:
    raise WooldidError(text, rc=rc)


def strtoname(text: str) -> str:
    """Stata's ``strtoname()``: invalid characters become ``_``, a leading digit
    gets a ``_`` in front, and the result is cut to 32 characters."""
    out = re.sub(r"[^A-Za-z0-9_]", "_", text)
    if not out or out[0].isdigit():
        out = "_" + out
    return out[:32]


def format_g(x: float, width: int = 16) -> str:
    """``strofreal(x, "%<width>.0g")`` for the values that key cells and clusters."""
    if np.isnan(x):
        return "."
    if float(x).is_integer() and abs(x) < 10.0 ** (width - 1):
        return str(int(x))
    text = f"{x:.{min(width - 1, 15)}g}"
    if "e" in text:
        mant, _, exp = text.partition("e")
        text = f"{mant}e{exp[0]}{int(exp[1:]):02d}"
    if text.startswith("0."):
        text = text[1:]
    elif text.startswith("-0."):
        text = "-" + text[2:]
    return text


def _sym_guarded_inverse(R: np.ndarray) -> Optional[np.ndarray]:
    """The scale-free guard of the bootstrap's Wald statistics: symmetrize,
    correlation-normalise, refuse a relatively rank-deficient matrix, and return the
    inverse with the scaling undone (None when the guard refuses)."""
    if np.isnan(R).any():
        return None
    R = (R + R.T) / 2.0
    d = np.diag(R)
    with np.errstate(invalid="ignore"):
        sc = np.sqrt(d)
    if np.isnan(sc).any() or sc.min() <= 0:
        return None
    S = np.outer(sc, sc)
    Rn = R / S
    ev = np.linalg.eigvalsh(Rn)
    emax = float(np.max(np.abs(ev)))
    if ev.min() < -1e-8 * emax or ev.max() <= 0 or ev.min() < 1e-8 * ev.max():
        return None
    return np.linalg.inv(Rn) / S


def isub(payload: str, ivar: str, new: str, columns: Optional[Sequence[str]] = None) -> Tuple[str, int]:
    """Replace the variable name ``ivar`` by ``new`` in an option payload, on token
    boundaries only (the Stata command's ``wooldid_isub``): ``i.unit``,
    ``unit#c.t``, ``c.x#i.unit`` and a bare ``unit`` are rewritten, ``unitx`` and
    ``myunit`` are not.  With ``columns`` (the data's variable names) each variable
    piece is first unabbreviated, as a payload typed as a string arrives
    abbreviated.  Returns the payload and the number of substitutions."""
    if columns is not None:
        cols = list(columns)
        canon = []
        for term in payload.split():
            tt = term.replace("##", " @@ ").replace("#", " # ")
            nt = ""
            for tok in tt.split():
                if tok == "@@":
                    nt += "##"
                    continue
                if tok == "#":
                    nt += "#"
                    continue
                pfx, bare = "", tok
                dot = tok.rfind(".")
                if dot >= 0:
                    pfx, bare = tok[: dot + 1], tok[dot + 1 :]
                full = bare if bare in cols else None
                if full is None:
                    matches = [c for c in cols if c.startswith(bare)]
                    full = matches[0] if len(matches) == 1 else None
                if full == ivar:
                    bare = ivar
                nt += pfx + bare
            canon.append(nt)
        payload = " ".join(canon)
    pat = re.compile(r"(^|[ .#(])" + re.escape(ivar) + r"(?=$|[ #)])")
    n = 0
    s = payload
    while pat.search(s):
        n += 1
        s = pat.sub(lambda m: m.group(1) + new, s, count=1)
    return s, n


# ----------------------------------------------------------------------------
# the draws
# ----------------------------------------------------------------------------
class StreamDraws:
    """Draws from the session stream, exactly as the Stata command makes them."""

    def __init__(self) -> None:
        from . import _stata_rng

        session = getattr(_stata_rng, "SESSION", None)
        needed = ("bsample_cluster", "bsample_obs", "rgamma1")
        if session is None or not all(hasattr(session, m) for m in needed):
            raise WooldidNotImplementedError(
                "option bootstrap() is not available in this implementation: the bootstrap draws are not available"
            )
        self.module = _stata_rng
        self.stream = session

    def seed(self, seed: int) -> None:
        self.stream.set_seed(int(seed))

    def state(self) -> str:
        """Stata's ``c(rngstate)`` of the stream, when the stream can spell it."""
        for owner, name in ((self.stream, "rngstate"), (self.module, "rngstate_string")):
            fn = getattr(owner, name, None)
            if fn is None:
                continue
            try:
                text = fn() if owner is self.stream else fn(self.stream.getstate())
            except Exception:
                return ""
            return text if isinstance(text, str) else ""
        return ""

    def cluster(self, r: int, nclus: int) -> np.ndarray:
        """Multiplicities of ``nclus`` clusters (in ascending order) from one
        ``bsample, cluster() idcluster()``."""
        draw = self.stream.bsample_cluster(np.arange(nclus, dtype=np.float64))
        return np.asarray(draw.mult, dtype=np.float64)

    def obs(self, r: int, nobs: int) -> np.ndarray:
        """Multiplicities of ``nobs`` rows (in data order) from one plain ``bsample``."""
        return np.asarray(self.stream.bsample_obs(nobs), dtype=np.float64)

    def dirichlet(self, nclus: int, reps: int) -> np.ndarray:
        """The ``nclus`` x ``reps`` Dirichlet multipliers (``wooldid_bootdw``)."""
        return np.asarray(self.module.dirichlet_weights(nclus, reps, self.stream), dtype=np.float64)


class ReplayDraws:
    """Draws read back from a resample: ``wmat`` is replications x clusters (the
    ``w_*`` columns of a ``bootsave()`` file); ``obs`` (replications x rows), when
    given, serves the observation-level resamples."""

    def __init__(self, wmat: Optional[np.ndarray] = None, obs: Optional[np.ndarray] = None,
                 rngstate: str = "") -> None:
        self.wmat = None if wmat is None else np.asarray(wmat, dtype=np.float64)
        self.obs_mult = None if obs is None else np.asarray(obs, dtype=np.float64)
        self.rngstate = rngstate

    @classmethod
    def from_bootsave(cls, path: str) -> "ReplayDraws":
        """The resample recorded in a ``bootsave()`` file (clustered runs only)."""
        saved = read_bootsave(path)
        return cls(wmat=saved["wmat"], rngstate=saved["chars"].get("wooldid_rngstate", ""))

    def seed(self, seed: int) -> None:
        pass

    def state(self) -> str:
        return self.rngstate

    def cluster(self, r: int, nclus: int) -> np.ndarray:
        if self.wmat is not None and self.wmat.shape[1] == nclus:
            return self.wmat[r - 1].copy()
        if self.obs_mult is not None and self.obs_mult.shape[1] == nclus:
            return self.obs_mult[r - 1].copy()
        raise ValueError("the replayed resample does not match the clusters of this run")

    def obs(self, r: int, nobs: int) -> np.ndarray:
        if self.obs_mult is None or self.obs_mult.shape[1] != nobs:
            raise ValueError("the replayed resample has no observation-level draws for this run")
        return self.obs_mult[r - 1].copy()

    def dirichlet(self, nclus: int, reps: int) -> np.ndarray:
        if self.wmat is None or self.wmat.shape != (reps, nclus):
            raise ValueError("the replayed resample does not match the clusters of this run")
        return self.wmat.T.copy()


_DRAW_OVERRIDE: List[Any] = []


@contextmanager
def replay_draws(source: Any) -> Iterator[None]:
    """Within the block, bootstrap runs take their draws from ``source`` (for
    instance a :class:`ReplayDraws` built from Stata's ``bootsave()`` file) instead
    of the session stream."""
    _DRAW_OVERRIDE.append(source)
    try:
        yield
    finally:
        _DRAW_OVERRIDE.pop()


def _draw_source() -> Any:
    if _DRAW_OVERRIDE:
        return _DRAW_OVERRIDE[-1]
    return StreamDraws()


# ----------------------------------------------------------------------------
# parse-time screen
# ----------------------------------------------------------------------------
def validate(o, data=None, messages=None, weight_type=None, repmode=False) -> None:
    try:
        _validate(o, data, messages, weight_type, repmode)
    except WooldidError as exc:
        if getattr(o, "current_syntax", False):
            from ._permute import _current_text

            text = _current_text(exc.message)
            if "requires reps(#)" in text:
                text = "Error: reps() must be a positive integer."
            if "Under boottstat" in text:
                text = text.split(" Under boottstat")[0]
            raise WooldidError(text, rc=exc.rc) from exc
        raise


def _validate(o, data=None, messages=None, weight_type=None, repmode=False) -> None:
    """The bootstrap option screen (the Stata command's ``wooldid_bootctl``, after
    the stray-companion screens), run inside the option checks.

    ``o`` is the option namespace being finalized (``o.level`` still 0 when
    ``level()`` was not given), ``data`` the parse-time data view
    (``_options.ValidationData``) or None, ``messages`` the list of parse-time
    cautions (the ignored-``fastnose`` caution is appended to it).
    """
    if not o.bootstrap:
        return
    o._bootctl_done = True
    cur = bool(getattr(o, "current_syntax", False))
    mode = o.bootstrap
    if mode not in ("standard", "bayes"):
        _refuse("Error: bootstrap() must be either bootstrap(standard) or bootstrap(bayes)." + ("" if cur else " "))
    if o.reps <= 0:
        _refuse("Error: bootstrap() requires reps(#) with a positive number of replications.")
    if o.level != 0 and (o.level < 10 or o.level > 99.99):
        _refuse("Error: level() must be between 10 and 99.99.")
    if o.bootsave:
        replace = bool(getattr(o, "bootsaverep", "")) if cur else bool(o.replace)
        _bootsave_name(o.bootsave, replace, cur)
    clus = (o.cluster or "").strip()
    bdisp = (o.bootdisplay or "").strip()
    bootdf = (o.bootdf or "").strip()
    bts = bool(o.boottstat)
    if bdisp == "bca" and not clus:
        _refuse("Error: bootdisplay(bca) requires cluster().")
    if bootdf:
        if bootdf == "clusters" and not clus:
            _refuse("Error: bootdf(clusters) requires cluster().")
        if bootdf not in ("normal", "clusters"):
            from ._options import stata_number

            num = stata_number(bootdf)
            if num is None or not np.isfinite(num) or num != int(num) or num < 1:
                if cur:
                    _refuse("Error: bootdf() must be bootdf(normal), bootdf(clusters), or bootdf(x) where x is a "
                            "positive integer.")
                _refuse(
                    "Error: bootdf() must be bootdf(normal), bootdf(clusters), or bootdf(x) where is is a positive "
                    "integer. "
                )
    if bts and o.poisson:
        _refuse("Error: boottstat may not be combined with poisson. ")
    if bts and mode == "bayes":
        _refuse("Error: boottstat not currently compatible with bootstrap(bayes).")
    if bdisp:
        if bdisp not in ("percentile", "bc", "bca", "wald"):
            if cur:
                _refuse("Error: bootcitype() must be percentile, bc, bca, or wald.")
            _refuse(
                "Error: bootdisplay() must be either percentile, bc, or wald. Under boottstat only "
                "bootdisplay(percentile) is available."
            )
        if bdisp == "wald" and bts:
            _refuse("Error: bootdisplay(wald) may not be combined with boottstat.")
        if bdisp in ("bc", "bca") and bts:
            _refuse(f"Error: bootdisplay({bdisp}) may not be combined with boottstat. ")
    if o.permute:
        _refuse("Error: bootstrap() may not be combined with permute().")
    if o.impvalues:
        _refuse("Error: bootstrap() may not be combined with impvalues.")
    if o.fastnose:
        if bts:
            _refuse("Error: fastnose is not compatible with boottstat.")
        # silenced by the user's own safety(off), not by one contreatwithin implies
        if getattr(o, "safetyinput", o.safety) != "off" and messages is not None:
            messages.append("Caution: fastnose ignored with bootstrap().")
    if len(clus.split()) > 1:
        _refuse("Error: bootstrap() does not support multi-way clustering.")
    if mode == "bayes" and (o.att_it or o.att_i or o.att_itime):
        _refuse(
            "Error: bootstrap(bayes) is not compatible with non-att estimands; please use bootstrap(standard)."
        )
    if clus and data is not None:
        try:
            rows = data.rows()
            cv = data.column(clus)
        except Exception:
            return
        with np.errstate(invalid="ignore"):
            keep = rows & ~np.isnan(cv)
        if keep.any() and np.unique(cv[keep]).size < 2:
            _refuse("Error: bootstrap() requires at least 2 clusters.", rc=459)


def _bootsave_name(text: str, replace: bool, current: bool = False) -> str:
    """The checks on a ``bootsave()`` name; returns the file stem.  ``current``: the
    current interface's wording of the existing-file refusal."""
    fn = text.strip()
    if fn[-4:].lower() == ".dta":
        fn = fn[:-4]
    if "," in fn:
        _refuse("Error: bootsave() should only contain a file name.")
    if "/" in fn or "\\" in fn or fn == "":
        _refuse(
            "Error: bootsave() takes a plain file name (no directory part); the file is written to the current "
            "working directory."
        )
    if os.path.exists(fn + ".dta") and not replace:
        fix = f"specify bootsave({fn}, replace)" if current else "add the replace option"
        _refuse(f"Error: bootsave({fn}) - {fn}.dta already exists in the working directory; {fix} to overwrite it.",
                rc=602)
    return fn


def control(run) -> None:
    """Checks made before the observed estimation.  The option screen normally
    runs inside the option checks; it runs here when it has not run yet."""
    o = run.o
    if not getattr(o, "_bootctl_done", False):
        from ._options import ValidationData

        screens = ValidationData(
            run.data, run.names["y"], run.names["ttre"], if_exp=run.if_exp,
            if_values=None if run.if_values is None or run.if_exp else run.if_values, w_exp=run.weight_exp,
        )
        msgs = getattr(o, "parse_messages", None)
        validate(o, data=screens, messages=msgs, weight_type=run.weight_type)
    # the draws must be available before anything is estimated
    _draw_source()


# ----------------------------------------------------------------------------
# the engine
# ----------------------------------------------------------------------------
_COVARIATE_OPTIONS = ("fe", "coarsecohortcontrols", "ccc_absorb", "controls", "interactivecontrols")


class _Engine:
    """One bootstrap run: the replication loop of ``wooldid_bootrun`` and the
    observed-fit preparations of the shell around it."""

    def __init__(self, run, draws: Any) -> None:
        self.run = run
        self.draws = draws
        o = run.o
        self.o = o
        self.e = run.e
        self.mode = o.bootstrap
        self.R = int(o.reps)
        self.dots = 1 if o.dots == -1 else int(o.dots)
        self.bts = bool(o.boottstat)
        self.clus = (o.cluster or "").strip()
        self.pois = bool(o.poisson)
        self.si = o.safetyinput
        self.ivar = run.names["i"]
        cellwtd = bool(o.att_it or o.att_i or o.att_itime)
        self.reid = self.mode == "standard" and (cellwtd or (self.bts and bool(self.clus)))
        self.phys = self.mode == "standard" and self.bts and not self.clus and run.has_weights and not self.pois
        self.bca = (o.bootdisplay or "").strip() == "bca"
        self.current = bool(getattr(o, "current_syntax", False))
        # the replication's own columns (Stata's tempvars), named so that none is a column
        # of the user's data
        taken = {str(c) for c in run.data.columns}
        self.nm: Dict[str, str] = {}
        for key in ("repw", "draw", "ns", "newi"):
            name = f"__wdb{key}"
            k = 0
            while name in taken:
                k += 1
                name = f"__wdb{key}{k}"
            taken.add(name)
            self.nm[key] = name

    # -------------------------------------------------------------- observed fit
    def observed(self) -> BootAccumulators:
        run, o, e = self.run, self.o, self.e
        b = e.matrices["b"]
        names = [str(c) for c in b.columns]
        obsb = b.to_numpy(dtype=np.float64)[0].copy()
        K = len(names)
        R = self.R
        acc = BootAccumulators(
            mode=self.mode, reps=R, names=names, obsb=obsb, acc=np.full((R, K), np.nan),
            qmask=np.zeros(K, dtype=int), reid=self.reid, phys=self.phys,
        )
        acc.seed = (o.rseed or "").strip()
        bootdf = (o.bootdf or "").strip()
        acc.bootdf = bootdf if bootdf else ("clusters" if self.clus else "normal")

        # boottstat under cluster() with subgroups: the degenerate pairwise rows of the
        # observed fit (wooldid_sgdeg's detect mode)
        if self.bts and self.clus and o.subgroups:
            from ._subgroups import pairwise_degeneracy

            rows, _ = pairwise_degeneracy(e)
            acc.pwdeg_rows = [r + 1 for r in rows]
            acc.pwdeg_n = len(rows)
        self._qmask(acc)
        if self.bts:
            acc.seacc = np.full((R, K), np.nan)
        return acc

    def _walk_tables(self) -> List[pd.DataFrame]:
        """The main table, then each subgroup's: the column order of ``e(b)``."""
        e = self.e
        tables = [e.matrices["wdidmainresults"]]
        for sg in str(e.macros.get("wdid_sglist", "")).split():
            tab = e.matrices.get(f"wdidsgresults_{sg}")
            if tab is not None:
                tables.append(tab)
        return tables

    def _qmask(self, acc: BootAccumulators) -> None:
        """The required set of the replicate rule (``wooldid_bootqmask``)."""
        K = len(acc.names)
        q = np.zeros(K, dtype=int)
        k = 0
        for tab in self._walk_tables():
            M = tab.to_numpy(dtype=np.float64)
            for r in range(M.shape[0]):
                if k < K:
                    est, se = M[r, 0], M[r, 1]
                    if not np.isnan(est):
                        q[k] = 1 + int(self.bts and not np.isnan(se) and se > 0)
                k += 1
        acc.qmask = q
        if self.bts and "pwsgs" in self.e.matrices:
            P = self.e.matrices["pwsgs"]
            if P.shape[0] > 0 and P.shape[1] >= 2:
                se = P.to_numpy(dtype=np.float64)[:, 1]
                with np.errstate(invalid="ignore"):
                    qp = ((~np.isnan(se)) & (se > 0)).astype(int)
                for r in acc.pwdeg_rows:
                    if 1 <= r <= qp.size:
                        qp[r - 1] = 0
                acc.qpwmask = qp

    def _setup_statistics(self, acc: BootAccumulators) -> None:
        """The accumulators of the joint, adversarial, cell and pairwise statistics,
        keyed from the observed fit (``wooldid_bootrun`` before its loop)."""
        o, e, R = self.o, self.e, self.R
        sgl = str(e.macros.get("wdid_sglist", "")).split()
        keys = ["att", "att_it", "ame", "ame_it"]
        for sg in sgl:
            keys += [f"att_s{sg}", f"att_it_s{sg}", f"ame_s{sg}", f"ame_it_s{sg}"]
        if self.bts and o.jointtests:
            vals, nms = _stack_es(e, keys, allh=False)
            if nms:
                acc.jobs = np.array(vals)
                acc.jobs_names = nms
                acc.jw_keys = _unique([fk for fk, _ in nms])
                acc.jwacc = np.full((R, len(acc.jw_keys)), np.nan)
        # cell surfaces
        if o.gteffects or o.makecfxplots:
            if "gteffects" in e.matrices:
                M = e.matrices["gteffects"].to_numpy(dtype=np.float64)
                gkeys = _gt_keys(M)
                acc.gt = CellAccumulator(
                    "gteffects", gkeys, np.full((R, len(gkeys)), np.nan),
                    np.full((R, len(gkeys)), np.nan) if self.bts else None,
                )
            for nm in str(e.macros.get("wdid_cfxmats", "")).split():
                if nm not in e.matrices:
                    continue
                ckeys = _row_keys(e.matrices[nm])
                acc.cfx.append(CellAccumulator(
                    nm, ckeys, np.full((R, len(ckeys)), np.nan),
                    np.full((R, len(ckeys)), np.nan) if self.bts else None,
                ))
        if self.bts and (o.adversarial or o.altmethod_adversarial):
            vals, nms = _stack_es(e, keys, allh=True)
            if nms:
                acc.aobs = np.array(vals)
                acc.aobs_names = nms
                cols = []
                for fk in _unique([fk for fk, _ in nms]):
                    cols.append(f"{fk}_a0")
                    if o.altmethod_adversarial:
                        cols.append(f"{fk}_a1")
                acc.aw_cols = cols
                acc.awacc = np.full((R, len(cols)), np.nan)
        if self.bts and "pwsgs" in e.matrices:
            acc.pw_names = [str(r) for r in e.matrices["pwsgs"].index]
            acc.pwseacc = np.full((R, len(acc.pw_names)), np.nan)
        # the statistics of the replicate rule (wooldid_boottqmk)
        self.tq = False
        self.sgq: List[Tuple[np.ndarray, np.ndarray]] = []
        if self.bts:
            self._tq_marks(acc, sgl)

    def _tq_marks(self, acc: BootAccumulators, sgl: List[str]) -> None:
        e = self.e
        if acc.jwacc is not None:
            self.tq = True
            jq = np.zeros(len(acc.jw_keys), dtype=int)
            for k, fk in enumerate(acc.jw_keys):
                jq[k] = int(not np.isnan(_joint_obs(e, fk, acc.jobs, acc.jobs_names)))
            acc.jq = jq
        if acc.pwseacc is None or acc.qpwmask is None:
            return
        m = len(sgl)
        if m < 2:
            return
        eqv: List[str] = []
        nmv: List[str] = []
        sgv: List[str] = []
        ase: List[float] = []
        main = e.matrices["wdidmainresults"]
        for full, row in zip(main.index, main.to_numpy(dtype=np.float64)):
            eq, _, nm = str(full).partition(":")
            eqv.append(eq)
            nmv.append(nm)
            sgv.append(".")
            ase.append(row[1])
        for sg in sgl:
            tab = e.matrices.get(f"wdidsgresults_{sg}")
            if tab is None:
                continue
            for full, row in zip(tab.index, tab.to_numpy(dtype=np.float64)):
                eq, _, nm = str(full).partition(":")
                eqv.append(eq)
                nmv.append(nm)
                sgv.append(sg)
                ase.append(row[1])
        ase_a = np.array(ase)
        ob = acc.obsb
        pwo = e.matrices["pwsgs"].to_numpy(dtype=np.float64)[:, 1]
        qp = acc.qpwmask
        Cm = _chain(m)
        items = ("att", "att_it", "att_i", "att_itime", "ame", "ame_it", "ame_i", "ame_itime")
        for item in items:
            for p in (0, 1):
                eqwant = "pretreatment" if p else "main"
                idx = np.full(m, -1)
                for s in range(m):
                    for k in range(len(eqv)):
                        if eqv[k] == eqwant and nmv[k] == item and sgv[k] == sgl[s]:
                            idx[s] = k
                if (idx < 0).any():
                    continue
                pairidx = _pair_index(acc.pw_names, ("pre_" if p else "") + item, sgl)
                sel = pairidx[np.isfinite(pairidx) & (pairidx >= 1)].astype(int)
                if any(qp[j - 1] != 1 for j in sel):
                    continue
                if idx.max() >= ob.size:
                    continue
                if np.isnan(_sgw_obs(ob[idx], ase_a[idx], pwo, pairidx, Cm)):
                    continue
                self.sgq.append((idx, pairidx))
        if self.sgq:
            self.tq = True

    # -------------------------------------------------------------- the sample
    def sample(self, acc: BootAccumulators) -> None:
        run = self.run
        n = run.n
        smp = np.asarray(run.esamp, dtype=bool).copy()
        if self.clus:
            clusv = run.var(self.clus).astype(np.float64)
        else:
            clusv = np.arange(1, n + 1, dtype=np.float64)
        smp &= ~np.isnan(clusv)
        if run.has_weights:
            basew = np.where(smp, run.w, np.nan)
        else:
            basew = np.where(smp, 1.0, np.nan)
        cvals = clusv[smp]
        uniq, inv, counts = np.unique(cvals, return_inverse=True, return_counts=True)
        C = uniq.size
        if C < 2:
            _refuse("Error: bootstrap() requires at least 2 clusters.", rc=459)
        code = np.full(n, -1, dtype=np.int64)
        code[smp] = inv
        self.smp = smp
        self.clusv = clusv
        self.basew = basew
        self.cluster_values = uniq
        self.cluster_n = counts
        self.code = code
        self.C = C
        acc.nclus = C
        # the nesting regime of the re-identification route
        nest = 0
        if self.reid and self.clus:
            iv = run.i[smp]
            order = np.lexsort((cvals, iv))
            si, sc = iv[order], cvals[order]
            first = np.r_[True, si[1:] != si[:-1]]
            gid = np.cumsum(first) - 1
            cmin = np.minimum.reduceat(sc, np.nonzero(first)[0])
            cmax = np.maximum.reduceat(sc, np.nonzero(first)[0])
            nest = int(np.all(cmin[gid] == cmax[gid]))
        self.nest = nest
        acc.nest = nest

    # -------------------------------------------------------------- options
    def options(self, acc: BootAccumulators) -> None:
        """The replication's option overrides on the three routes (the shell's
        ``wdb_ro``, ``wdb_ro2`` and ``wdb_ro3``)."""
        o, run = self.o, self.run
        base: Dict[str, Any] = {}
        if o.makecfxplots:
            base["makecfxplots"] = True
        self.fast = not self.bts
        cols = [str(c) for c in run.data.columns]
        ro2: Dict[str, Any] = dict(base)
        ro3: Dict[str, Any] = dict(base)
        covsub = covsub3 = 0
        for name in _COVARIATE_OPTIONS:
            payload = getattr(o, name)
            if not payload:
                continue
            payload = str(payload)
            unab = cols if name == "coarsecohortcontrols" else None
            new2, n2 = isub(payload, self.ivar, self.nm["newi"], unab)
            ro2[name] = new2
            covsub += n2
            if len(self.clus.split()) == 1 and self.clus != self.ivar:
                new3, n3 = isub(payload, self.clus, self.nm["ns"], unab)
                ro3[name] = new3
                covsub3 += n3
        self.ro = base
        self.ro2 = ro2
        self.ro3 = ro3 if covsub3 > 0 else None
        acc.covsub = covsub
        # the weight type of the count route
        wtype = run.weight_type if run.has_weights else ""
        wtype2 = wtype or ("pweight" if self.pois else "aweight")
        if not wtype and not self.pois and self.bts and not self.clus and self.mode == "standard":
            wtype2 = "fweight"
        self.wtype2 = wtype2

    # -------------------------------------------------------------- one replication
    def _refit(self, data: pd.DataFrame, *, names=None, weight_type="inherit", weight_exp="inherit",
               overrides=None):
        from ._replicate import refit

        return refit(
            self.run, data, names=names, weight_type=weight_type, weight_exp=weight_exp,
            use_if=False, overrides=overrides, fast=self.fast,
        )

    def _count_data(self) -> pd.DataFrame:
        if not hasattr(self, "_work"):
            work = self.run.data.copy()
            work[self.nm["repw"]] = np.nan
            work[self.nm["draw"]] = np.nan
            self._work = work
        return self._work

    def rep_count(self, draw_by_cluster: np.ndarray, latw: bool = True):
        """A replication on the original rows, the resample entering as a weight."""
        work = self._count_data()
        drawv = np.where(self.code >= 0, draw_by_cluster[np.maximum(self.code, 0)], np.nan)
        work[self.nm["draw"]] = drawv
        work[self.nm["repw"]] = self.basew * drawv
        ov = dict(self.ro)
        if latw and self.o.latticeignoreweights:
            ov["latticeweight"] = self.nm["draw"]
        return self._refit(work, weight_type=self.wtype2, weight_exp=self.nm["repw"], overrides=ov), None

    def _expanded(self, mult: np.ndarray, rows: np.ndarray, groups: np.ndarray) -> pd.DataFrame:
        """The resampled frame: each group (cluster, or observation) of ``rows`` copied
        ``mult[group]`` times, copies numbered 1, 2, ... group by group (``__wdbns``,
        as ``idcluster()`` numbers them), rows ordered by copy and then by data order
        (the order ``bsample`` leaves them in)."""
        G = mult.size
        counts = mult.astype(np.int64)
        first_id = np.concatenate([[0], np.cumsum(counts)[:-1]]) + 1
        order = np.argsort(groups, kind="stable")
        bounds = np.searchsorted(groups[order], np.arange(G + 1))
        sel_rows: List[np.ndarray] = []
        sel_ns: List[np.ndarray] = []
        for g in np.nonzero(counts > 0)[0]:
            members = rows[order[bounds[g]:bounds[g + 1]]]
            for j in range(int(counts[g])):
                sel_rows.append(members)
                sel_ns.append(np.full(members.size, float(first_id[g] + j)))
        idx = np.concatenate(sel_rows) if sel_rows else np.zeros(0, dtype=np.int64)
        ns = np.concatenate(sel_ns) if sel_ns else np.zeros(0)
        frame = self.run.data.iloc[idx].reset_index(drop=True)
        frame[self.nm["ns"]] = ns
        return frame

    def rep_physical(self, mult: np.ndarray, by_obs: bool):
        """A replication on physically copied rows (the re-identification route and
        the physical route without it)."""
        smp_rows = np.nonzero(self.smp)[0]
        if by_obs:
            groups = np.arange(smp_rows.size)
        else:
            groups = self.code[smp_rows]
        frame = self._expanded(mult, smp_rows, groups)
        if self.phys:
            return self._refit(frame, overrides=dict(self.ro)), frame
        if self.nest:
            ii = frame[self.ivar].to_numpy(dtype=np.float64)
            ns = frame[self.nm["ns"]].to_numpy(dtype=np.float64)
            keys = np.lexsort((ii, ns))
            a, b = ns[keys], ii[keys]
            first = np.r_[True, (a[1:] != a[:-1]) | (b[1:] != b[:-1])]
            gid = np.empty(ns.size)
            gid[keys] = np.cumsum(first).astype(np.float64)
            frame[self.nm["newi"]] = gid
        else:
            frame[self.nm["newi"]] = frame[self.ivar].to_numpy(dtype=np.float64)
        if self.nest:
            ov = dict(self.ro2)
        elif self.bts and self.ro3 is not None:
            ov = dict(self.ro3)
        else:
            ov = dict(self.ro)
        if self.bts and self.clus:
            ov["cluster"] = self.nm["ns"]
        return self._refit(frame, names={"i": self.nm["newi"]}, overrides=ov), frame

    # -------------------------------------------------------------- harvest
    def harvest(self, acc: BootAccumulators, r: int, res, frame: Optional[pd.DataFrame]) -> Tuple[bool, bool]:
        """Read one replication into row ``r`` (1-based) of the accumulators; returns
        (kept, small standard error)."""
        e = res.e
        sesmall = False
        if self.bts:
            viab, sesmall = _viability(e)
            if not viab:
                return False, True
        fail = _grab(acc, r, e, rule=True)
        if not fail and self.tq:
            fail = self._test_statistics(acc, r, e)
        if fail:
            return False, sesmall
        if acc.awacc is not None:
            self._adversarial(acc, r, e)
        if acc.gt is not None or acc.cfx:
            self._cells(acc, r, e, frame if (self.reid and not self.phys) else None)
        return True, sesmall

    def _test_statistics(self, acc: BootAccumulators, r: int, e) -> bool:
        """``wooldid_boottq``: the joint pre-trend and subgroup-equality statistics
        a kept replication must form."""
        k0 = r - 1
        fail = False
        if acc.jwacc is not None:
            for k, fk in enumerate(acc.jw_keys):
                acc.jwacc[k0, k] = _joint_rep(e, fk, acc.jobs, acc.jobs_names)
            if np.any((acc.jq == 1) & np.isnan(acc.jwacc[k0])):
                fail = True
        if not fail and self.sgq:
            m = self.sgq[0][0].size
            Cm = _chain(m)
            for idx, pairidx in self.sgq:
                W = _sgw_rep(acc.acc[k0, idx], acc.seacc[k0, idx], acc.pwseacc[k0], pairidx, acc.obsb[idx], Cm)
                if np.isnan(W):
                    fail = True
                    break
        if fail:
            acc.acc[k0] = np.nan
            if acc.seacc is not None:
                acc.seacc[k0] = np.nan
            if acc.pwseacc is not None:
                acc.pwseacc[k0] = np.nan
            if acc.jwacc is not None:
                acc.jwacc[k0] = np.nan
        return fail

    def _adversarial(self, acc: BootAccumulators, r: int, e) -> None:
        """``wooldid_bootadvr``: the recentred adversarial statistic of a kept replication."""
        from ._advtest import line_statistic

        o = self.o
        for k, col in enumerate(acc.aw_cols):
            alt = col.endswith("_a1")
            fk = col[:-3]
            Vdf = e.matrices.get(f"V_es_{fk}")
            bdf = e.matrices.get(f"b_es_{fk}")
            if Vdf is None or bdf is None:
                continue
            vn = [str(c) for c in Vdf.columns]
            pos = {nm: j for j, nm in enumerate(vn)}
            sel = [(j, nm) for j, (f, nm) in enumerate(acc.aobs_names) if f == fk]
            if not sel or any(nm not in pos for _, nm in sel):
                continue
            idx = [pos[nm] for _, nm in sel]
            bvals = bdf.to_numpy(dtype=np.float64)[0]
            if max(idx) >= bvals.size:
                continue
            d = bvals[idx] - acc.aobs[[j for j, _ in sel]]
            if np.isnan(d).any():
                continue
            V = Vdf.to_numpy(dtype=np.float64)[np.ix_(idx, idx)]
            rel = _relyr([nm for _, nm in sel])
            if rel is None:
                continue
            W, _ = line_statistic(d, V, rel, int(o.esrelativeto), bool(o.timetrends), alt)
            if W is not None and not np.isnan(W):
                acc.awacc[r - 1, k] = W

    def _cells(self, acc: BootAccumulators, r: int, e, frame: Optional[pd.DataFrame]) -> None:
        """``wooldid_bootcells``: the replication's cell estimates by cell key."""
        k0 = r - 1
        if acc.gt is not None and "gteffects" in e.matrices:
            M = e.matrices["gteffects"].to_numpy(dtype=np.float64).copy()
            if M.shape[0] > 0:
                if frame is not None:
                    nv = frame[self.nm["newi"]].to_numpy(dtype=np.float64)
                    ov = frame[self.ivar].to_numpy(dtype=np.float64)
                    mp = dict(zip(nv.tolist(), ov.tolist()))
                    M[:, 0] = [mp.get(v, v) for v in M[:, 0].tolist()]
                mk = _gt_keys(M)
                first: Dict[str, int] = {}
                for j, key in enumerate(mk):
                    first.setdefault(key, j)
                for k, key in enumerate(acc.gt.keys):
                    j = first.get(key)
                    if j is None:
                        continue
                    acc.gt.acc[k0, k] = M[j, 4]
                    if acc.gt.seacc is not None:
                        v = M[j, 5]
                        if v > 0 and np.isfinite(v):
                            acc.gt.seacc[k0, k] = v
        for cell in acc.cfx:
            mat = e.matrices.get(cell.name)
            if mat is None or mat.shape[0] == 0:
                continue
            M = mat.to_numpy(dtype=np.float64)
            pos = {key: j for j, key in enumerate(_row_keys(mat))}
            for k, key in enumerate(cell.keys):
                j = pos.get(key)
                if j is None:
                    continue
                cell.acc[k0, k] = M[j, 0]
                if cell.seacc is not None and M.shape[1] >= 2:
                    v = M[j, 1]
                    if v > 0 and np.isfinite(v):
                        cell.seacc[k0, k] = v

    # -------------------------------------------------------------- the loop
    def loop(self, acc: BootAccumulators) -> None:
        o, R, C = self.o, self.R, self.C
        draws = self.draws
        # the Stata command holds the resample (bootsave() under cluster()) and the
        # replications in matrices of one row per replication, and a matrix has at most
        # c(max_matdim) rows and columns: it stops with r(915) where it allocates them
        from ._bootwire import MAX_MATDIM
        from ._permute import MATDIM_ERROR

        if self.o.bootsave and self.clus:
            if R > MAX_MATDIM or C > MAX_MATDIM:
                _refuse(MATDIM_ERROR, rc=915)
            acc.wmat = np.full((R, C), np.nan)
            acc.w_names = [strtoname("w_" + format_g(v, 20)) for v in self.cluster_values]
            acc.wobs = 1.0 / max(C, 1) if self.mode == "bayes" else 1.0
        if o.rseed:
            draws.seed(int(float(o.rseed)))
        acc.rngstate = draws.state()
        P = draws.dirichlet(C, R) if self.mode == "bayes" else None
        if R > MAX_MATDIM:
            _refuse(MATDIM_ERROR, rc=915)
        out = _Dots(self.dots, R, self.current)
        ndone = nfail = nsesmall = 0
        mon = False
        t_start = None
        for r in range(1, R + 1):
            if r == 1 and R > 5:
                t_start = time.perf_counter()
            if r == 6 and t_start is not None:
                proj = (time.perf_counter() - t_start) / 5 * (R + (C if self.bca else 0))
                out.projection(proj, R, C if self.bca else 0)
            frame = None
            res = None
            try:
                if self.mode == "bayes":
                    draw = P[:, r - 1]
                    if acc.wmat is not None:
                        acc.wmat[r - 1] = draw
                    res, frame = self.rep_count(draw)
                elif self.phys:
                    mult = draws.cluster(r, C)
                    res, frame = self.rep_physical(mult, by_obs=True)
                elif not self.reid:
                    mult = draws.cluster(r, C)
                    if acc.wmat is not None:
                        acc.wmat[r - 1] = mult
                    res, frame = self.rep_count(mult)
                else:
                    if self.clus:
                        mult = draws.cluster(r, C)
                        if acc.wmat is not None:
                            acc.wmat[r - 1] = mult
                        res, frame = self.rep_physical(mult, by_obs=False)
                    else:
                        mult = draws.obs(r, C)
                        res, frame = self.rep_physical(mult, by_obs=True)
                ok = True
            except NotImplementedError:
                raise
            except WooldidError:
                ok = False
            small = False
            if ok:
                ok, small = self.harvest(acc, r, res, frame)
            if ok:
                ndone += 1
                if small:
                    nsesmall += 1
            else:
                nfail += 1
            out.mark(r, not ok)
            if not ok and not mon and 5 * nfail >= R:
                mon = True
                out.close_line()
                if self.si != "off" and 5 * (R - r) >= R:
                    _refuse("Error: 20% of bootstrap replicates have failed to estimate. To proceed anyway, set "
                            "safety(off).", rc=459)
                self.run.log.caution("Caution: 20% of bootstrap replicates have failed to estimate"
                                     + ("." if self.current else ""))
                out.resume()
        out.done()
        if self.bca:
            self.jackknife(acc, out)
        if ndone == 0:
            unit = "replicates" if self.current else "replications"
            _refuse(f"Error: none of the {R} bootstrap {unit} estimated successfully.", rc=459)
        # the current interface reports failed replicates in the footer's count only
        if nfail > 0 and not self.current:
            self.run.log.caution(
                f"Caution: {nfail} of {R} bootstrap replications failed to estimate, either in part or in whole, "
                "and so were dropped."
            )
        if nsesmall > 0 and not self.current:
            self.run.log.caution(
                f"Caution: {nsesmall} of the {ndone} completed bootstrap replications reported at least one "
                "standard error below 1e-5 of the outcome's own standard deviation - suspiciously small, but not "
                "so small we dropped the bootstrap replicate. Please investigate further; these probably invalidate "
                "boottstat type statistics and the like."
            )
        acc.done, acc.fail, acc.sesmall = ndone, nfail, nsesmall

    def jackknife(self, acc: BootAccumulators, out: "_Dots") -> None:
        """The delete-one-cluster fits of the BCa acceleration."""
        C = self.C
        acc.jkacc = np.full((C, len(acc.names)), np.nan)
        out.jackknife_start(C)
        for g in range(1, C + 1):
            draw = np.ones(C)
            draw[g - 1] = 0.0
            try:
                res, _ = self.rep_count(draw, latw=False)
                ok = True
            except NotImplementedError:
                raise
            except WooldidError:
                ok = False
            if ok:
                _grab_into(acc.jkacc, g - 1, acc.names, acc.obsb, res.e.matrices["b"])
            out.jk_mark(g, not ok)
        out.done()

    def run_all(self) -> BootAccumulators:
        acc = self.observed()
        self.sample(acc)
        self._setup_statistics(acc)
        self.options(acc)
        self.loop(acc)
        return acc


class _Dots:
    """The replication progress lines, printed as the Stata command prints them.

    The current interface (``wooldid_bootrun`` of the current command): a blank line,
    then ``Bootstrap replicates (R): `` followed by one mark per replicate (``x`` for a
    failed one); after the fifth mark the projected run time on a line of its own,
    indented by two, and the marks resume on the next line; after every 50th mark the
    count and a new line indented by two; ``done`` closes the run, with no space of its
    own when the row has just ended.  The BCa jackknife prints its label on a line of its
    own and its marks below, in rows of 50 likewise.  The historical layout keeps
    everything on one line and marks every ``every``-th replication.
    """

    def __init__(self, every: int, reps: int, current: bool = False) -> None:
        self.every = every
        self.reps = reps
        self.current = current
        self.eol = False
        if every > 0:
            if current:
                self._write(f"\nBootstrap replicates ({reps}): ")
            else:
                self._write(f"Bootstrap replications ({reps}): ")

    def _write(self, text: str) -> None:
        sys.stdout.write(text)
        sys.stdout.flush()

    def projection(self, seconds: float, reps: int, jk: int) -> None:
        if self.every <= 0:
            return
        txt = f"{round(seconds)} s" if seconds < 90 else f"{round(seconds / 60)} min"
        extra = f" + {jk} jackknife fits" if jk else ""
        if self.current:
            self._write(f"\n  (~{txt} projected for {reps} replicates{extra})\n  ")
        else:
            self._write(f" (~{txt} projected for {reps} replications{extra})")

    def mark(self, r: int, failed: bool) -> None:
        if self.every <= 0:
            return
        if failed:
            self._write("x")
        elif r % self.every == 0:
            self._write(".")
        self.eol = r % (50 * self.every) == 0
        if self.eol:
            self._write(f" {r}\n  ")

    def close_line(self) -> None:
        if self.every > 0:
            self._write("\n")

    def resume(self) -> None:
        if self.every > 0:
            self._write("  ")
            self.eol = True

    def done(self) -> None:
        if self.every > 0:
            self._write("done\n" if self.current and self.eol else " done\n")

    def jackknife_start(self, C: int) -> None:
        self.eol = False
        if self.every > 0:
            if self.current:
                self._write(f"Jackknife for the BCa acceleration ({C} clusters):\n  ")
            else:
                self._write(f"Jackknife for the BCa acceleration ({C} clusters): ")

    def jk_mark(self, g: int, failed: bool) -> None:
        if self.every <= 0:
            return
        if failed:
            self._write("x")
        elif g % self.every == 0:
            self._write(".")
        if self.current:
            self.eol = g % 50 == 0
            if self.eol:
                self._write(f" {g}\n  ")


# ----------------------------------------------------------------------------
# kernels (the Mata functions of the replication loop)
# ----------------------------------------------------------------------------
def _unique(items: Sequence[str]) -> List[str]:
    out: List[str] = []
    for it in items:
        if it not in out:
            out.append(it)
    return out


def _chain(m: int) -> np.ndarray:
    Cm = np.zeros((m - 1, m))
    for j in range(m - 1):
        Cm[j, j] = 1.0
        Cm[j, j + 1] = -1.0
    return Cm


def _stack_es(e, keys: Sequence[str], allh: bool) -> Tuple[List[float], List[Tuple[str, str]]]:
    """``wooldid_bootjobs``: the observed event-study coefficients of each family,
    pre-horizon ones only (``allh`` False: families with at least two) or all
    horizons (``allh`` True: families with a pre- and a post-horizon)."""
    vals: List[float] = []
    nms: List[Tuple[str, str]] = []
    for fk in keys:
        b = e.matrices.get(f"b_es_{fk}")
        if b is None or b.shape[1] == 0:
            continue
        cs = [str(c) for c in b.columns]
        npre = sum(1 for c in cs if c[:3] == "pre")
        if npre < (1 if allh else 2) or (allh and not any(c[:4] == "post" for c in cs)):
            continue
        bv = b.to_numpy(dtype=np.float64)[0]
        for j, c in enumerate(cs):
            if not allh and c[:3] != "pre":
                continue
            vals.append(bv[j])
            nms.append((fk, c))
    return vals, nms


def _gt_keys(M: np.ndarray) -> List[str]:
    """``wooldid_bootcellkeym``: the key of each gteffects row."""
    return [
        strtoname("k" + format_g(row[0]) + "_" + format_g(row[1]) + "_" + format_g(row[3]))
        for row in M
    ]


def _row_keys(mat: pd.DataFrame) -> List[str]:
    """``wooldid_bootcellkey`` for a cfx matrix: ``r<roweq>_<rowname>``."""
    out = []
    for full in mat.index:
        full = str(full)
        eq, sep, nm = full.rpartition(":")
        out.append(strtoname("r" + eq + "_" + (nm if sep else full)))
    return out


def _relyr(names: Sequence[str]) -> Optional[np.ndarray]:
    rel = []
    for nm in names:
        if nm[:3] == "pre":
            rel.append(-float(nm[3:]))
        elif nm[:4] == "post":
            rel.append(float(nm[4:]))
        else:
            return None
    return np.array(rel)


def _viability(e) -> Tuple[bool, bool]:
    """``wooldid_bootviab``: (the replication produced a variance, it reported a
    standard error below 1e-5 of the outcome's standard deviation)."""
    r2 = e.scalars.get("r2")
    if r2 is None or np.isnan(r2):
        return True, False
    if r2 >= 1:
        return False, True
    rss = e.scalars.get("rss")
    N = e.scalars.get("N")
    if rss is None or N is None or np.isnan(rss) or rss <= 0 or np.isnan(N) or N <= 0:
        return True, False
    sy = np.sqrt((rss / (1 - r2)) / N)
    if not (sy > 0 and np.isfinite(sy)):
        return True, False
    V = e.matrices.get("V")
    if V is None or V.shape[0] == 0:
        return True, False
    d = np.diag(V.to_numpy(dtype=np.float64))
    d = d[np.isfinite(d)]
    pos = d[d > 0]
    m = float(pos.max()) if pos.size else 0.0
    if m <= 0:
        return False, True
    small = bool(np.sqrt(pos.min()) < 1e-5 * sy)
    if np.sqrt(m) < 1e-8 * sy:
        return False, True
    return True, small


def _grab_into(A: np.ndarray, k0: int, names: Sequence[str], obsb: np.ndarray, b: pd.DataFrame,
               S: Optional[np.ndarray] = None, V: Optional[pd.DataFrame] = None) -> None:
    """``wooldid_bootgrab``'s name-aligned copy of a replication's ``e(b)`` (and,
    with ``S``, of its standard errors) into row ``k0``."""
    rn = [str(c) for c in b.columns]
    rb = b.to_numpy(dtype=np.float64)[0]
    pos = {nm: j for j, nm in enumerate(rn)}
    dose = S is not None and V is not None and V.shape[0] == len(rn)
    vd = np.diag(V.to_numpy(dtype=np.float64)) if dose else None
    for k, nm in enumerate(names):
        j = pos.get(nm)
        if j is None:
            continue
        v = rb[j]
        A[k0, k] = v
        if "ame" in nm and v == 0 and obsb[k] != 0 and not np.isnan(obsb[k]):
            A[k0, k] = np.nan
        if dose and not np.isnan(A[k0, k]):
            vv = vd[j]
            if vv > 0 and np.isfinite(vv):
                S[k0, k] = np.sqrt(vv)


def _grab(acc: BootAccumulators, r: int, e, rule: bool = True) -> bool:
    """``wooldid_bootgrab`` with the replicate rule; returns True when the
    replication fails (its rows are then blanked)."""
    k0 = r - 1
    _grab_into(acc.acc, k0, acc.names, acc.obsb, e.matrices["b"], acc.seacc, e.matrices.get("V"))
    if acc.pwseacc is not None:
        rP = e.matrices.get("pwsgs")
        if rP is not None and rP.shape[0] > 0:
            pos = {str(nm): j for j, nm in enumerate(rP.index)}
            vals = rP.to_numpy(dtype=np.float64)
            for k, nm in enumerate(acc.pw_names):
                j = pos.get(nm)
                if j is None:
                    continue
                v = vals[j, 1]
                if v > 0 and np.isfinite(v):
                    acc.pwseacc[k0, k] = v
    fail = False
    if rule:
        q = acc.qmask
        for k in range(min(q.size, acc.acc.shape[1])):
            if q[k] >= 1:
                if np.isnan(acc.acc[k0, k]):
                    fail = True
                    break
                if q[k] == 2 and acc.seacc is not None and np.isnan(acc.seacc[k0, k]):
                    fail = True
                    break
        if not fail and acc.pwseacc is not None and acc.qpwmask is not None and acc.qpwmask.size > 0:
            for j, qv in enumerate(acc.qpwmask):
                if qv != 1:
                    continue
                if np.isnan(acc.pwseacc[k0, j]):
                    fail = True
                    break
    if fail:
        acc.acc[k0] = np.nan
        if acc.seacc is not None:
            acc.seacc[k0] = np.nan
        if acc.pwseacc is not None:
            acc.pwseacc[k0] = np.nan
    return fail


def _family_block(e, fk: str, names: Sequence[Tuple[str, str]], vname: str):
    """The covariance block and the coefficient positions of one family's named
    horizons, looked up by name in ``e(<vname>)``; None when a name is missing."""
    V = e.matrices.get(vname)
    if V is None or V.shape[0] == 0:
        return None
    vn = [str(c) for c in V.columns]
    pos = {nm: j for j, nm in enumerate(vn)}
    sel = [(j, nm) for j, (f, nm) in enumerate(names) if f == fk]
    if not sel:
        return None
    if any(nm not in pos for _, nm in sel):
        return None
    idx = [pos[nm] for _, nm in sel]
    return V.to_numpy(dtype=np.float64), idx, [j for j, _ in sel]


def _joint_rep(e, fk: str, jobs: np.ndarray, jobs_names) -> float:
    """``wooldid_bootjwr``: the replication's recentred joint statistic of family ``fk``."""
    blk = _family_block(e, fk, jobs_names, f"V_es_{fk}")
    if blk is None:
        return np.nan
    V, idx, oj = blk
    b = e.matrices.get(f"b_es_{fk}")
    if b is None:
        return np.nan
    bv = b.to_numpy(dtype=np.float64)[0]
    if max(idx) >= bv.size:
        return np.nan
    d = bv[idx] - jobs[oj]
    if np.isnan(d).any():
        return np.nan
    Si = _sym_guarded_inverse(V[np.ix_(idx, idx)])
    if Si is None:
        return np.nan
    W = float(d @ Si @ d)
    return W if (W >= 0 and np.isfinite(W)) else np.nan


def _joint_obs(e, fk: str, jobs: np.ndarray, jobs_names) -> float:
    """``wooldid_bootjwobs``: the observed joint statistic of family ``fk``."""
    vname = f"V_es_analytic_{fk}" if f"V_es_analytic_{fk}" in e.matrices else f"V_es_{fk}"
    blk = _family_block(e, fk, jobs_names, vname)
    if blk is None:
        return np.nan
    V, idx, oj = blk
    b = jobs[oj]
    R = V[np.ix_(idx, idx)]
    if np.isnan(R).any() or np.isnan(b).any():
        return np.nan
    Si = _sym_guarded_inverse(R)
    if Si is None:
        return np.nan
    W = float(b @ Si @ b)
    return W if (W >= 0 and np.isfinite(W)) else np.nan


def _pair_index(pw_names: Sequence[str], eqwant: str, sgl: Sequence[str]) -> np.ndarray:
    """``wooldid_bootpairidx``: m x m 1-based ``e(pwsgs)`` row of each pair of levels
    (0 on the diagonal, nan where a pair has no row)."""
    m = len(sgl)
    M = np.full((m, m), np.nan)
    np.fill_diagonal(M, 0.0)
    sgf = [float(s) for s in sgl]
    for j, full in enumerate(pw_names):
        eq, _, nm = str(full).partition(":")
        if eq != eqwant:
            continue
        found = re.match(r"^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$", nm)
        if not found:
            continue
        J, K = float(found.group(1)), float(found.group(3))
        for a in range(m):
            for b in range(m):
                if sgf[a] == J and sgf[b] == K:
                    M[a, b] = j + 1
                    M[b, a] = j + 1
    return M


def _sgw_obs(ob: np.ndarray, ase: np.ndarray, pwo: np.ndarray, pairidx: np.ndarray, Cm: np.ndarray) -> float:
    """``wooldid_bootsgwo``: the observed across-subgroup equality statistic."""
    m = ob.size
    Sr = np.full((m, m), np.nan)
    for a in range(m):
        Sr[a, a] = ase[a] ** 2
        for bb in range(a + 1, m):
            j = pairidx[a, bb]
            if not (j >= 1) or np.isnan(j):
                return np.nan
            Sr[a, bb] = (ase[a] ** 2 + ase[bb] ** 2 - pwo[int(j) - 1] ** 2) / 2
            Sr[bb, a] = Sr[a, bb]
    if np.isnan(Sr).any() or np.isnan(ob).any() or np.isnan(ase).any():
        return np.nan
    Si = _sym_guarded_inverse(Cm @ Sr @ Cm.T)
    if Si is None:
        return np.nan
    d = Cm @ ob
    W = float(d @ Si @ d)
    return W if (W >= 0 and np.isfinite(W)) else np.nan


def _sgw_rep(b: np.ndarray, sr: np.ndarray, Pr: np.ndarray, pairidx: np.ndarray, ob: np.ndarray,
             Cm: np.ndarray) -> float:
    """``wooldid_bootsgw1``: one replication's across-subgroup equality statistic."""
    m = b.size
    if np.isnan(b).any() or np.isnan(sr).any() or sr.min() <= 0:
        return np.nan
    Sr = np.full((m, m), np.nan)
    for a in range(m):
        Sr[a, a] = sr[a] ** 2
        for bb in range(a + 1, m):
            j = int(pairidx[a, bb])
            pv = Pr[j - 1]
            if np.isnan(pv) or pv <= 0:
                return np.nan
            Sr[a, bb] = (sr[a] ** 2 + sr[bb] ** 2 - pv ** 2) / 2
            Sr[bb, a] = Sr[a, bb]
    Si = _sym_guarded_inverse(Cm @ Sr @ Cm.T)
    if Si is None:
        return np.nan
    d = Cm @ (b - ob)
    W = float(d @ Si @ d)
    return W if (W >= 0 and np.isfinite(W)) else np.nan


# ----------------------------------------------------------------------------
# entry points
# ----------------------------------------------------------------------------
def run_replications(run, draws: Any = None) -> BootAccumulators:
    """Run the replication loop for the observed ``run`` and return the
    accumulators (without rewiring ``e()``)."""
    eng = _Engine(run, draws if draws is not None else _draw_source())
    return eng.run_all()


def execute(run) -> None:
    """After the observed fit: run the replications, rewire the stored results to
    the bootstrap inference, and write ``bootsave()``.

    The accumulators are kept on the results as ``results.bootstrap``
    (:class:`BootAccumulators`).
    """
    from ._core import _feature

    o = run.o
    wire = _feature("_bootwire", "wire", "bootstrap()")
    plots = bool(o.makeplots or o.makecfxplots or o.saveplots)
    if plots:
        # the figures are drawn after the rewiring; their files are checked before the loop
        _feature("plots", "before_replications", "makeplots")(run)
    acc = run_replications(run)
    run.boot = acc
    run.res.bootstrap = acc
    run.boot_aseobs = observed_se(run)
    # the rewiring also posts the shell's e(boot_reid), e(boot_covsub) and e(boot_sesmall),
    # at their place between the coefficient tables and the tests
    wire(run, acc.as_frames())
    e = run.e
    line = ""
    if o.bootsave:
        replace = bool(getattr(o, "bootsaverep", "")) if getattr(o, "current_syntax", False) else bool(o.replace)
        rc, line = write_bootsave(run, acc, o.bootsave, replace=replace)
        if rc != 0:
            e.macro("boot_save_rc", str(rc))
    e.macro("boot_rngstate", acc.rngstate)
    # the figures show the bootstrap intervals; bootsave() is written first, so a failure
    # in them cannot lose the file
    if plots:
        _feature("plots", "draw_after_replications", "makeplots")(run)
    # printed below the tables, with the run's other end-of-run lines
    if line.startswith("Caution"):
        run.log.caution(line)
    elif line:
        run.log.note(line)


# ----------------------------------------------------------------------------
# bootsave()
# ----------------------------------------------------------------------------
def _bootsave_columns(run, acc: BootAccumulators) -> "Dict[str, np.ndarray]":
    """The variables of the ``bootsave()`` file, in order (``wooldid_bootsavemk``)."""
    R = acc.reps
    cols: "Dict[str, np.ndarray]" = {"_rep": np.arange(R + 1, dtype=np.float64)}
    for k, nm in enumerate(acc.names):
        cols[strtoname(nm)] = np.r_[acc.obsb[k], acc.acc[:, k]]
    e = run.e
    if acc.seacc is not None:
        main_se = _observed_se(run, acc)
        ase = main_se if main_se is not None else np.full(len(acc.names), np.nan)
        for k, nm in enumerate(acc.names):
            cols[("se_" + strtoname(nm))[:32]] = np.r_[ase[k], acc.seacc[:, k]]
    if acc.seacc is not None and acc.pwseacc is not None:
        for j, full in enumerate(acc.pw_names):
            nm = str(full).partition(":")[2] if ":" in str(full) else str(full)
            cols[("pwse" + str(j + 1) + "_" + strtoname(nm))[:32]] = np.r_[np.nan, acc.pwseacc[:, j]]
    if acc.wmat is not None:
        for k, nm in enumerate(acc.w_names):
            nm = strtoname(nm)[:32]
            if nm in cols:
                continue
            cols[nm] = np.r_[acc.wobs, acc.wmat[:, k]]
    if acc.seacc is not None:
        JW = e.matrices.get("boot_jointW")
        if JW is not None and JW.shape[1] > 0:
            JO = e.matrices.get("boot_jointWobs")
            jo = JO.to_numpy(dtype=np.float64)[0] if JO is not None else np.full(JW.shape[1], np.nan)
            jw = JW.to_numpy(dtype=np.float64)
            for k, key in enumerate(JW.columns):
                nm = ("jointW_" + strtoname(str(key)))[:32]
                if nm in cols:
                    continue
                cols[nm] = np.r_[jo[k] if jo.size > k else np.nan, jw[:, k]]
        AW = e.matrices.get("boot_advW")
        if AW is not None and AW.shape[1] > 0:
            AO = e.matrices.get("boot_advWobs")
            ao = AO.to_numpy(dtype=np.float64)[0] if AO is not None else np.full(1, np.nan)
            aw = AW.to_numpy(dtype=np.float64)
            for k in range(aw.shape[1]):
                nm = ("advW" + (str(k + 1) if aw.shape[1] > 1 else ""))[:32]
                if nm in cols:
                    continue
                cols[nm] = np.r_[ao[k] if ao.size > k else np.nan, aw[:, k]]
    return cols


def observed_se(run) -> np.ndarray:
    """The observed analytic standard errors aligned with ``e(b)``: column 2 of the
    main table, then of each subgroup table (read before the rewiring replaces it)."""
    e = run.e
    out: List[float] = []
    tables = [e.matrices["wdidmainresults"]]
    for sg in str(e.macros.get("wdid_sglist", "")).split():
        tab = e.matrices.get(f"wdidsgresults_{sg}")
        if tab is not None:
            tables.append(tab)
    for tab in tables:
        out += list(tab.to_numpy(dtype=np.float64)[:, 1])
    return np.array(out, dtype=np.float64)


def _observed_se(run, acc: BootAccumulators) -> Optional[np.ndarray]:
    ase = getattr(run, "boot_aseobs", None)
    if ase is None:
        return None
    ase = np.asarray(ase, dtype=np.float64)
    return ase if ase.size == len(acc.names) else None


def write_bootsave(run, acc: BootAccumulators, name: str, replace: bool = False) -> Tuple[int, str]:
    """Write the replication accumulators to ``<name>.dta`` in the working
    directory; returns (rc, the line the command prints)."""
    fn = name.strip()
    if fn[-4:].lower() == ".dta":
        fn = fn[:-4]
    cur = bool(getattr(run.o, "current_syntax", False))
    _bootsave_name(name, replace, cur)
    cols = _bootsave_columns(run, acc)
    frame = pd.DataFrame(cols)
    # in the order Stata's file lists them (the last one defined first)
    chars = [
        ("_dta", "wooldid_rngstate", acc.rngstate),
        ("_dta", "wooldid_seed", acc.seed),
        ("_dta", "wooldid_engine", "bootstrap"),
    ]
    existed = os.path.exists(fn + ".dta")
    # the current interface says "replicate" and saves quietly
    unit = "replicate" if cur else "replication"
    try:
        _write_dta(frame, fn + ".dta", {"_rep": f"bootstrap {unit} (0 = observed estimates)"}, chars)
        rc = 0
    except Exception:
        rc = 603
    if rc == 0 and not cur:
        # what Stata's save prints
        if not existed:
            run.log.note(f"(file {fn}.dta not found)")
        run.log.note(f"file {fn}.dta saved")
    if rc != 0:
        return rc, f"Caution: bootsave({fn}) could not produce the {unit} dataset (rc={rc})."
    return 0, f"bootsave(): the {unit} draws were written to {fn}.dta."


def _write_dta(frame: pd.DataFrame, path: str, labels: Dict[str, str],
               chars: Sequence[Tuple[str, str, str]]) -> None:
    """Write ``frame`` as a Stata 118 dataset with variable labels and
    characteristics (pandas writes no characteristics of its own)."""
    import struct

    from pandas.io.stata import StataWriterUTF8

    class _Writer(StataWriterUTF8):
        def _write_characteristics(self) -> None:
            self._update_map("characteristics")
            body = b""
            for var, cname, text in chars:
                if text == "":
                    continue
                content = (
                    var.encode("utf-8").ljust(129, b"\x00")
                    + cname.encode("utf-8").ljust(129, b"\x00")
                    + text.encode("utf-8")
                    + b"\x00"
                )
                body += b"<ch>" + struct.pack(self._byteorder + "I", len(content)) + content + b"</ch>"
            self._write_bytes(self._tag(body, "characteristics"))

    frame = frame.astype(np.float64)
    writer = _Writer(path, frame, write_index=False, variable_labels=labels, version=118)
    writer.write_file()


def read_bootsave(path: str) -> Dict[str, Any]:
    """Read a ``bootsave()`` file (Stata's or this implementation's).

    Returns ``frame`` (every variable; row 0 is the observed run, ``_rep`` 0),
    ``chars`` (the dataset characteristics: ``wooldid_engine``, ``wooldid_seed``,
    ``wooldid_rngstate``) and ``wmat`` (the ``w_*`` columns over the replications,
    as an array, or None)."""
    frame = pd.read_stata(path, convert_categoricals=False)
    w_cols = [c for c in frame.columns if c.startswith("w_")]
    reps = frame["_rep"].to_numpy() > 0
    wmat = frame.loc[reps, w_cols].to_numpy(dtype=np.float64) if w_cols else None
    return {"frame": frame, "chars": _read_chars(path), "wmat": wmat, "w_names": w_cols}


def _read_chars(path: str) -> Dict[str, str]:
    """The ``_dta`` characteristics of a format 117-119 dataset."""
    import struct

    raw = open(path, "rb").read()
    start = raw.find(b"<characteristics>")
    stop = raw.find(b"</characteristics>")
    out: Dict[str, str] = {}
    if start < 0 or stop < 0:
        return out
    order = "<" if b"<byteorder>LSF" in raw[:200] else ">"
    width = 33 if b"<release>117" in raw[:200] else 129
    sec = raw[start + len(b"<characteristics>"):stop]
    pos = 0
    while sec[pos:pos + 4] == b"<ch>":
        n = struct.unpack(order + "I", sec[pos + 4:pos + 8])[0]
        body = sec[pos + 8:pos + 8 + n]
        var = body[:width].split(b"\x00")[0].decode("utf-8", "replace")
        name = body[width:2 * width].split(b"\x00")[0].decode("utf-8", "replace")
        text = body[2 * width:].split(b"\x00")[0].decode("utf-8", "replace")
        if var == "_dta":
            out[name] = text
        pos += 8 + n + 5
    return out

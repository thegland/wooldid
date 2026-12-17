"""Randomization (permutation) inference: ``permute()`` and its options.

The observed run is estimated as usual (a fast run without standard errors
unless ``permtstat`` or ``permanalyticse``).  The replications then re-estimate
the same specification with the treatment onsets reassigned across clusters,
and every reported inference surface is rewired to the permutation
distribution of the estimates (or of their t-ratios under ``permtstat``):

* :func:`validate` is the option and design screen (the Stata command's
  ``wooldid_permctl``), called from :func:`wooldid._options.finalize_options` at
  the place the Stata command calls it;
* :func:`control` runs before the observed fit;
* :func:`execute` runs after it: the assignments (``permute(shuffle)`` shuffles
  the onsets within strata, ``permexact`` enumerates every distinct assignment,
  ``permute(probabilities)`` draws each cluster's onset from ``permprobs()``),
  the replications, and the rewiring of the stored results (the Stata command's
  ``wooldid_permrun``, ``wooldid_permwire``, ``wooldid_permjnt``,
  ``wooldid_permcellsx`` and ``wooldid_permsave``).

The draws come from Stata's own random stream (:mod:`wooldid._stata_rng`), consumed
in the Stata command's order, so a run reproduces Stata's assignments exactly.

A replication that raises :class:`~wooldid._errors.WooldidError` (the replicated
specification refused, as the Stata command's nested call returns a nonzero code) is a
failed replication.  Any other exception stops the run and propagates, including
:class:`~wooldid._errors.WooldidNotImplementedError` (a feature this implementation
lacks): in Python it signals a defect, where the Stata command would count one more
failed replication.
"""

from __future__ import annotations

import contextlib
import copy
import math
import os
import re
import sys
import time
from types import SimpleNamespace
from typing import Any, Dict, Iterator, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import special, stats

from ._errors import WooldidError

__all__ = ["validate", "control", "execute"]

# Stata's limit on the rows of a matrix (c(max_matdim) on Stata/MP), and what Stata says
# when a matrix of more rows is asked for (r(915))
MAX_MATDIM = 65534
MATDIM_ERROR = (
    "unable to allocate matrix; You have attempted to create a matrix with too many rows or columns or attempted "
    "to fit a model with too many variables."
)
# an enumeration above this many assignments is slow (a caution)
_CAPWARN = 1000
KERNEL_ROWS = [
    "n", "s_obs", "p", "qlo", "qhi", "sd", "lb", "ub", "se_shift", "offcentre", "bandlo", "bandhi", "live",
    "p_lo", "p_hi", "se_p", "cp_lo", "cp_hi",
]
_ESTIMANDS = ("att", "att_it", "att_i", "att_itime")
_PAIR_RE = re.compile(r"^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$")

# assignments handed in from outside (replay of saved draws); see _replay_assignments
_REPLAY: List[np.ndarray] = []


def _refuse(text: str, rc: int = 198) -> None:
    raise WooldidError(text, rc=rc)


def _fmt(x: float, fmt: str = "%9.0g") -> str:
    from ._display import stata_string

    return stata_string(x, fmt)


# ---------------------------------------------------------------------------------- stream
_FALLBACK_STREAM = None


def _stream():
    """Stata's session random stream (``set seed`` state shared by every call)."""
    from . import _stata_rng

    session = getattr(_stata_rng, "SESSION", None)
    if session is not None:
        return session
    global _FALLBACK_STREAM
    if _FALLBACK_STREAM is None:
        _FALLBACK_STREAM = _stata_rng.StataRNG(123456789)
    return _FALLBACK_STREAM


def _set_seed(rng, seed: int) -> None:
    if hasattr(rng, "set_seed"):
        rng.set_seed(int(seed))
    else:
        rng.seed(int(seed))


def _runiform(rng, n: int) -> np.ndarray:
    if hasattr(rng, "runiform"):
        return np.asarray(rng.runiform(int(n)), dtype=np.float64)
    return np.asarray(rng.uniform(int(n)), dtype=np.float64)


def _rngstate(rng) -> str:
    """Stata's ``c(rngstate)`` of the stream (empty when the stream cannot spell it)."""
    spell = getattr(rng, "rngstate", None)
    if spell is not None:
        return str(spell())
    getstate = getattr(rng, "getstate", None)
    if getstate is None:
        return ""
    state = getstate()
    return state if isinstance(state, str) else ""


class _Dots:
    """The replication progress lines, written to standard output as the Stata command
    prints them.

    Under the current interface (the Stata command's ``wooldid_rirun``): one blank line,
    ``Rerandomizations (R): ``, one mark per rerandomization (``x`` for a failed one), the
    run time projected from the first five on a line of its own, indented by two, with the
    marks resuming on the next line, a count and a new indented row every 50 marks, and
    ``done`` (with no space of its own when a row has just ended).  The older interface
    prints one mark every ``dots()`` replications on a single line, the projection inline."""

    def __init__(self, every: int, reps: int, current: bool = False) -> None:
        self.every = every
        self.reps = reps
        self.current = current
        self.t0: Optional[float] = None
        self.eol = False
        if current:
            self._write(" \n")
        self._write(f"{'Rerandomizations' if current else 'Permutation replications'} ({reps}): ")

    def _write(self, text: str) -> None:
        if self.every > 0:
            sys.stdout.write(text)
            sys.stdout.flush()

    def start(self, r: int) -> None:
        """At the start of replication ``r``: time the first five, then print the projection."""
        if r == 1 and self.reps > 5:
            self.t0 = time.perf_counter()
        if r == 6 and self.t0 is not None:
            proj = (time.perf_counter() - self.t0) / 5 * self.reps
            txt = f"{math.floor(proj + 0.5)} s" if proj < 90 else f"{math.floor(proj / 60 + 0.5)} min"
            if self.current:
                self._write(f"\n  (~{txt} projected for {self.reps} rerandomizations)\n  ")
            else:
                self._write(f" (~{txt} projected for {self.reps} replications)")

    def mark(self, r: int, failed: bool, marked: bool = False) -> None:
        if self.every <= 0:
            return
        if failed:
            if not marked:
                self._write("x")
        elif r % self.every == 0:
            self._write(".")
        if r % (50 * self.every) == 0:
            self._write(f" {r}\n  ")
        self.eol = r % (50 * self.every) == 0 or marked

    def monitor(self) -> None:
        """The failed replication that sets off the failure monitor, before its caution."""
        self._write("x\n")

    def resume(self) -> None:
        self._write("  ")

    def done(self) -> None:
        self._write("done\n" if (self.current and self.eol) else " done\n")


@contextlib.contextmanager
def _replay_assignments(assignments: np.ndarray) -> Iterator[None]:
    """Run the next ``permute()`` call on the given assignment matrix (clusters in the
    design's order by replications) instead of drawing one.  For tests that feed a
    saved set of draws back into the engine."""
    _REPLAY.append(np.asarray(assignments, dtype=np.float64))
    try:
        yield
    finally:
        _REPLAY.clear()


# ---------------------------------------------------------------------------------- screens
def _group_stat(values: np.ndarray, keys: Sequence[np.ndarray], mask: np.ndarray, how: str) -> np.ndarray:
    """A by-group statistic over ``mask`` (missing keys form their own group, missing
    values are ignored); nan outside ``mask``."""
    from ._prep import group_codes

    codes, ng = group_codes(keys, mask)
    out = np.full(codes.shape[0], np.nan)
    if ng == 0:
        return out
    idx = np.nonzero(codes >= 0)[0]
    c = codes[idx]
    v = values[idx]
    ok = ~np.isnan(v)
    if how == "count":
        res = np.bincount(c[ok], minlength=ng).astype(np.float64)
    elif how == "nmiss":
        res = np.bincount(c[~ok], minlength=ng).astype(np.float64)
    elif how == "min":
        res = np.full(ng, np.inf)
        np.minimum.at(res, c[ok], v[ok])
        res[np.isinf(res)] = np.nan
    elif how == "max":
        res = np.full(ng, -np.inf)
        np.maximum.at(res, c[ok], v[ok])
        res[np.isinf(res)] = np.nan
    else:
        raise ValueError(how)
    out[idx] = res[c]
    return out


def _neq(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Stata's ``a != b`` with missing equal to missing."""
    return ~((a == b) | (np.isnan(a) & np.isnan(b)))


def _levels_text(values: np.ndarray) -> str:
    """The levels of ``values`` as ``levelsof ..., missing`` lists them."""
    vals = np.unique(values[~np.isnan(values)])
    words = [_fmt(v, "%18.0g") for v in vals]
    if np.isnan(values).any():
        words.append(".")
    return " ".join(words)


def _design_onset(ttre: np.ndarray, t: np.ndarray, insmp: np.ndarray, o: SimpleNamespace) -> np.ndarray:
    """The onset the design permutes: an onset after the last period of the design sample
    (plus ``oostreatedcontrols()``, net of ``anticipation()``) is never-treated."""
    tt = t[insmp & ~np.isnan(t)]
    maxt = float(tt.max()) if tt.size else np.nan
    with np.errstate(invalid="ignore"):
        keep = insmp & (ttre - o.anticipation <= maxt + o.oostreatedcontrols)
    if np.isnan(maxt):
        keep = insmp & ~np.isnan(ttre)
    return np.where(keep, ttre, np.nan)


def _current_text(text: str) -> str:
    """Spell the public 1.4 names while keeping legacy implementation identifiers."""
    from ._current import message

    return message(text)


def validate(o: SimpleNamespace, data=None, messages: Optional[List[str]] = None, weight_type=None,
             repmode: bool = False) -> None:
    first = len(messages) if messages is not None else 0
    try:
        _validate(o, data, messages, weight_type, repmode)
    except WooldidError as exc:
        if getattr(o, "current_syntax", False):
            raise WooldidError(_current_text(exc.message), rc=exc.rc) from exc
        raise
    finally:
        if getattr(o, "current_syntax", False) and messages is not None:
            messages[first:] = [_current_text(s) for s in messages[first:]]


def _validate(o: SimpleNamespace, data=None, messages: Optional[List[str]] = None, weight_type=None,
             repmode: bool = False) -> None:
    """The ``permute()`` screen (the Stata command's ``wooldid_permctl``): option
    combinations, then, when ``data`` is given, the design checks (clusters nested in
    onset groups, ``permonsetcohorts``, subgroups, strata, enough freedom to permute,
    ``permprobs()``).  Cautions are appended to ``messages``."""
    if repmode or not o.permute:
        return
    messages = messages if messages is not None else []
    method = o.permute.strip()
    if method not in ("shuffle", "probabilities"):
        _refuse(
            "Error: permute() must be permute(shuffle) or permute(probabilities). Strata and assignment probabilities "
            "have their own options: permstrata() and permprobs()."
        )
    if o.impvalues:
        _refuse("Error: permute() is not compatible with impvalues.")
    current = bool(getattr(o, "current_syntax", False))
    side = (o.permside or "").strip()
    if side and side not in ("left", "right"):
        if current:
            _refuse(
                "Error: riside() must be riside(left), the share of rerandomizations at or below the observed "
                "statistic, or riside(right), the share at or above it."
            )
        _refuse(
            "Error: permside() must be permside(left), the share of replications at or below the observed statistic, "
            "or permside(right), the share at or above it. For two-tailed inference, simply do not specify permside() "
            "at all."
        )
    if side and o.permabsp:
        _refuse("Error: permside() and permabsp are alternative p-value conventions; specify at most one.")
    if o.contreatwithin:
        if current:
            _refuse("Error: randinf() is not compatible with contreatwithin.")
        _refuse(
            "Error: permute() is not compatible with contreatwithin: permute() implements randomization inference by "
            "reassigning onset timing across clusters, which requires a comparison group."
        )
    if o.contreatcontrols.strip() == "untreatedZero":
        _refuse("Error: permute() is not compatible with contreatcontrols(untreatedZero).")
    clus_names = o.cluster.split()
    ivar = data.i if data is not None else None
    lt = o.latticetype
    moving = lt in ("baseTreated", "baseTreatedPost", "baseTreatedPre", "baseTreatedRef") or lt in (
        "byTreated", "byTreatedByTime", "byTtre", "byTtreByTime"
    )
    rebinned = not getattr(o, "current_syntax", False) and bool(o.permonsetcohorts) and bool(o.cluster) and o.cluster.strip() != ivar and lt in (
        "byCohort", "byCohortByTime"
    )
    if o.makecfxplots and not o.cfxlattice and (moving or rebinned):
        _refuse(
            "Error: permute() and makecfxplots are not compatible with some of the lattice types (here, "
            f"{lt}) that involve specifying a number of bins for wooldid to form automatically. Either change the "
            "lattice type or drop makecfxplots."
        )
    if o.pretrendpower:
        _refuse("Error: permute() is not compatible with pretrendpower().")
    level = float(o.level)
    if level != 0 and (level < 10 or level > 99.99):
        _refuse("Error: level() must be between 10 and 99.99.")
    if o.permsave:
        fn = _save_stem(o.permsave)
        if "," in fn:
            _refuse("Error: permsave() should only contain a file name.")
        if "/" in fn or "\\" in fn or fn == "":
            _refuse(
                "Error: permsave() takes a plain file name (no directory part); the file is written to the current "
                "working directory."
            )
        replace = bool(getattr(o, "risaverep", "")) if current else bool(o.replace)
        if os.path.exists(fn + ".dta") and not replace:
            if current:
                _refuse(
                    f"Error: risave({fn}) - {fn}.dta already exists in the working directory; specify "
                    f"risave({fn}, replace) to overwrite it.",
                    rc=602,
                )
            _refuse(
                f"Error: permsave({fn}) - {fn}.dta already exists in the working directory; add the replace option to "
                "overwrite it.",
                rc=602,
            )
    needs_se = o.permtstat if getattr(o, "current_syntax", False) else (o.permtstat or o.permtci or o.permanalyticse)
    if needs_se and o.fastnose and o.safetyinput != "off":
        messages.append("Caution: fastnose ignored with permute().")
    if o.permreps < 0:
        _refuse("Error: permreps() must be a positive integer.")
    if getattr(o, "current_syntax", False):
        if o.reps != -1 and o.reps < 1:
            _refuse("Error: reps() must be a positive integer.")
        if o.permexact and o.reps > 0:
            _refuse("Error: specify reps() or riexact, not both.")
    if method == "probabilities":
        numeric = bool(clus_names) and (
            data is None or all(data.is_numeric_variable(c) for c in clus_names)
        )
        if not numeric:
            _refuse("Error: permute(probabilities) requires a numeric cluster variable.")
        if not o.permprobs.strip():
            _refuse("Error: permute(probabilities) requires permprobs().")
        if o.permexact:
            _refuse("Error: permute(probabilities) supports permreps() only, not permexact.")
        if o.permreps <= 0:
            _refuse("Error: permute(probabilities) requires permreps().")
    if method == "shuffle":
        if o.permprobs.strip():
            _refuse("Error: permprobs() is only for permute(probabilities).")
        if o.permexact and o.permreps > 0:
            _refuse("Error: specify permreps() or permexact, not both.")
        if not o.permexact and o.permreps <= 0:
            _refuse("Error: permute(shuffle) requires permreps() or permexact.")
    if not clus_names:
        _refuse("Error: permute() requires cluster().")
    if len(clus_names) > 1:
        _refuse("Error: permute() does not support multi-way clustering.")
    if data is None:
        return
    _design_screens(o, data, messages, method)


def _design_screens(o: SimpleNamespace, data, messages: List[str], method: str) -> None:
    """The data part of the screen, on the design sample (the rows the ``if`` keeps
    that carry a cluster value)."""
    clus = o.cluster.strip()
    cl = data.column(clus)
    insmp = data.rows() & ~np.isnan(cl)
    ttre = data.column(data.ttre)
    t = data.column(data.t)
    ivar = data.i
    iv = data.column(ivar)
    ons = _design_onset(ttre, t, insmp, o)

    tmin = _group_stat(ons, [cl], insmp, "min")
    tmax = _group_stat(ons, [cl], insmp, "max")
    ntr = _group_stat(ons, [cl], insmp, "count")
    nnv = _group_stat(ons, [cl], insmp, "nmiss")
    with np.errstate(invalid="ignore"):
        mix = insmp & (((ntr > 0) & (nnv > 0)) | ((ntr > 0) & _neq(tmin, tmax)))
    current = bool(getattr(o, "current_syntax", False))
    if mix.any():
        if current:
            _refuse("Error: randinf() requires each cluster have at most one treatment onset time period.", rc=459)
        _refuse("Error: permute() requires each cluster have at most one treatment onset time period. \n ", rc=459)

    rebuild = bool(o.permonsetcohorts)
    if current:
        m = insmp & ~np.isnan(iv)
        cmin = _group_stat(cl, [iv], m, "min")
        cmax = _group_stat(cl, [iv], m, "max")
        rebuild = clus != ivar and bool(np.any(m & _neq(cmin, cmax)))
    if rebuild:
        oncv = ttre if clus == ivar else ons
        m = insmp & ~np.isnan(iv)
        imn = _group_stat(oncv, [iv], m, "min")
        imx = _group_stat(oncv, [iv], m, "max")
        itr = _group_stat(oncv, [iv], m, "count")
        inv = _group_stat(oncv, [iv], m, "nmiss")
        bad_text = (
            f"Error: permonsetcohorts requires that {ivar} represent treatment-onset groups, but this does not "
            "appear to be the case. "
        )
        if current:
            bad_text = (
                "Error: for randomization inference, one of the following must hold: (1) the cluster variable "
                "is the cohort variable i, (2) all cohorts i are contained within clusters, or (3) clusters "
                "are contained within cohorts i and cohorts represent treatment onset groupings."
            )
            imin = _group_stat(iv, [cl], m, "min")
            imax = _group_stat(iv, [cl], m, "max")
            if np.any(m & _neq(imin, imax)):
                _refuse(bad_text, rc=459)
        with np.errstate(invalid="ignore"):
            if np.any(m & (((itr > 0) & (inv > 0)) | ((itr > 0) & _neq(imn, imx)))):
                _refuse(bad_text, rc=459)
        onset_mask = m & ~np.isnan(oncv) if current else m
        imn = _group_stat(iv, [oncv], onset_mask, "min")
        imx = _group_stat(iv, [oncv], onset_mask, "max")
        if np.any(onset_mask & _neq(imn, imx)):
            _refuse(bad_text, rc=459)
        cm = insmp & ~np.isnan(oncv)
        inn = _group_stat(iv, [oncv], cm, "count")
        empty = cm & (inn == 0)
        if empty.any():
            v = _fmt(float(np.min(oncv[empty])), "%18.0g")
            _refuse(
                "Error: permonsetcohorts requires at least one row with a non-missing i in every treatment-onset "
                f"cohort (onset {v} has none).",
                rc=459,
            )
        if o.subgroups:
            _refuse("Error: randinf() with a cluster variable other than the cohort variable is not compatible "
                    "with subgroups()." if current else "Error: permonsetcohorts is not compatible with subgroups().")
        if current and o.makecfxplots and not o.cfxlattice and o.latticetype in ("byCohort", "byCohortByTime"):
            _refuse("Error: randinf() and makecfxplots are not compatible with some of the lattice types "
                    f"(here, {o.latticetype}) that involve specifying a number of bins for wooldid to form "
                    "automatically. Either change the lattice type or drop makecfxplots.")

    late = insmp & ~np.isnan(ttre) & np.isnan(ons)
    if late.any() and not current:
        n = int(np.unique(cl[late]).size)
        messages.append(f"Caution: {n} cluster(s) with onsets after the last period are permuted as never treated.")

    if clus != ivar and not o.permonsetcohorts and not current:
        m = insmp & ~np.isnan(iv)
        cmin = _group_stat(cl, [iv], m, "min")
        cmax = _group_stat(cl, [iv], m, "max")
        if np.any(m & _neq(cmin, cmax)):
            _refuse(
                "Error: permute() requires either that your i variable be specified as strict subsets of your "
                "cluster() variable, or (when permonsetcohorts is specified) that your i variable represent treatment "
                "onset groups. ",
                rc=459,
            )

    if o.subgroups:
        sg = data.column(o.subgroups)
        msg = (
            "Error: permute() with subgroups() requires the subgroup variable to be a non-negative integer (or "
            "missing) for all observations in the sample." + ("" if current else " ")
        )
        with np.errstate(invalid="ignore"):
            if np.any(insmp & ~np.isnan(sg) & (sg < 0)):
                _refuse(msg, rc=411)
            if np.any(insmp & ~np.isnan(sg) & (np.trunc(sg) != sg)):
                _refuse(msg, rc=411)
        tv = data.column(data.t)
        smin = _group_stat(sg, [iv, tv], insmp, "min")
        smax = _group_stat(sg, [iv, tv], insmp, "max")
        if np.any(insmp & _neq(smin, smax)):
            _refuse("Error: the subgroup variable varies within i-t cells. This is not allowed with permute().", rc=459)
        smin = _group_stat(sg, [iv], insmp, "min")
        smax = _group_stat(sg, [iv], insmp, "max")
        if np.any(insmp & _neq(smin, smax)):
            _refuse("Error: some cohorts of the i variable take on multiple subgroup variable levels.", rc=459)
        if np.any(insmp & ~np.isnan(smin) & np.isnan(sg)):
            _refuse(
                f"Error: the subgroup variable {o.subgroups} is missing for some in-sample row(s) of units of {ivar} "
                "that carry a subgroup value on their other rows. This plausibly is an error, and is not compatible "
                "with non-att estimands.",
                rc=459,
            )
        if not o.permstrata and method == "shuffle" and current:
            messages.append(
                "Caution: subgroups() with randinf(shuffle) and no ristrata(): the shuffle also moves treated "
                "clusters across subgroups."
            )
        elif not o.permstrata and method == "shuffle":
            messages.append(
                "Caution: subgroups() with permute(shuffle) and no permstrata(): the shuffle also moves treated "
                "clusters across subgroups, so subgroup p-values mix subgroup composition with onset timing. If "
                f"subgroups are fixed within clusters, permstrata({o.subgroups}) prevents this."
            )

    if o.permstrata:
        if method != "shuffle":
            _refuse("Error: permstrata() is only for permute(shuffle).")
        st = data.column(o.permstrata)
        smin = _group_stat(st, [cl], insmp, "min")
        smax = _group_stat(st, [cl], insmp, "max")
        if np.any(insmp & (_neq(smin, smax) | np.isnan(st))):
            _refuse(
                "Error: permstrata() requires clusters be subsets of strata (with no missing stratum values)."
                + ("" if current else " "), rc=459
            )

    from ._prep import tag_first

    ctag = tag_first([cl], insmp)
    nclus = int(ctag.sum())
    consv = np.where(ntr > 0, tmin, np.nan)[ctag]
    nlvl = np.unique(consv[~np.isnan(consv)]).size + int(np.isnan(consv).any())
    if nclus < 2 or nlvl < 2:
        _refuse("Error: too few clusters and/or treatment onset groups for permute().", rc=459)

    if method == "probabilities":
        err = _parse_probs(o.permprobs, data.ttre, ons[insmp], cl[insmp])[0]
        if err:
            _refuse(err)


def _save_stem(name: str) -> str:
    fn = name.strip()
    if fn.lower().endswith(".dta"):
        fn = fn[:-4]
    return fn


# ---------------------------------------------------------------------------------- permprobs()
def _strtoreal(tok: str) -> float:
    from ._options import stata_number

    v = stata_number(tok)
    return np.nan if v is None else float(v)


def _parse_probs(spec: str, onsname: str, ons: np.ndarray, clusvals: np.ndarray):
    """The ``permprobs()`` grammar, checked against the design's onset levels and cluster
    values (the Stata command's ``wooldid_permp``).  Returns (error text or "", the
    probability matrix with rows in ascending cluster order, the level vector)."""
    lvlstr = _levels_text(ons)
    cv = np.unique(clusvals[~np.isnan(clusvals)])
    clusstr = " ".join(_fmt(v, "%18.0g") for v in cv)
    toks = spec.replace("(", " __GRP__ ").replace(")", " __END__ ").split()
    groups: List[str] = []
    cur = ""
    ing = False
    for tok in toks:
        if tok == "__GRP__":
            if ing:
                return "Error: permprobs() has a '(' inside a group; check the parentheses.", None, None
            ing = True
            cur = ""
        elif tok == "__END__":
            if not ing:
                return "Error: permprobs() has an unmatched ')'.", None, None
            ing = False
            groups.append(cur)
        elif ing:
            cur = cur + " " + tok
        else:
            return f"Error: permprobs() has text outside parenthesized groups: {tok}", None, None
    if ing:
        return "Error: permprobs() has an unmatched '('.", None, None
    if len(groups) < 2:
        return "Error: permprobs() needs the onset-level group plus one group per cluster.", None, None
    tok = groups[0].split()
    if len(tok) < 3:
        return "Error: permprobs() first group must be (onsetvar level level ...).", None, None
    if tok[0] != onsname:
        return f"Error: permprobs() first group names '{tok[0]}' but the timing variable is '{onsname}'.", None, None
    K = len(tok) - 1
    lvl = np.full(K, np.nan)
    for k in range(K):
        if tok[k + 1] == ".":
            lvl[k] = np.nan
        else:
            lvl[k] = _strtoreal(tok[k + 1])
            if np.isnan(lvl[k]):
                return (
                    f"Error: permprobs() onset level token '{tok[k + 1]}' is not a number or the never-treated "
                    "marker '.'.", None, None,
                )
        for j in range(k):
            if lvl[j] == lvl[k] or (np.isnan(lvl[j]) and np.isnan(lvl[k])):
                return f"Error: permprobs() lists onset level '{tok[k + 1]}' more than once.", None, None
    dlv = lvlstr.split()
    if len(dlv) != K:
        return f"Error: permprobs() lists {K} onset levels but the data (within sample) has {len(dlv)}.", None, None
    dl = np.array([_strtoreal(w) if w != "." else np.nan for w in dlv])
    for k in range(K):
        hits = np.sum((dl == lvl[k]) | (np.isnan(dl) & np.isnan(lvl[k])))
        if hits != 1:
            return (
                f"Error: permprobs() onset level '{tok[k + 1]}' does not match the data's onset levels ({lvlstr}).",
                None, None,
            )
    C = len(groups) - 1
    dcl = clusstr.split()
    if len(dcl) != C:
        return (
            f"Error: permprobs() has {C} cluster group(s) but the data (within sample) has {len(dcl)} cluster "
            "value(s).", None, None,
        )
    cval = np.full(C, np.nan)
    P = np.full((C, K), np.nan)
    for g in range(1, len(groups)):
        tk = groups[g].split()
        if len(tk) != K + 1:
            return (
                f"Error: permprobs() cluster group ({groups[g]} ) must have the cluster value plus exactly {K} "
                "probabilities.", None, None,
            )
        cval[g - 1] = _strtoreal(tk[0])
        ssum = 0.0
        for k in range(K):
            v = _strtoreal(tk[k + 1])
            if np.isnan(v) or v < 0:
                return f"Error: permprobs() has an invalid probability in group ({groups[g]} ).", None, None
            P[g - 1, k] = v
            ssum = ssum + v
        if abs(ssum - 1) > 1e-6:
            return (
                f"Error: permprobs() probabilities for cluster value {tk[0]} sum to {_fmt(ssum)}, not 1.", None, None
            )
        if ssum != 1:
            P[g - 1] = P[g - 1] / ssum
    dc = np.array([_strtoreal(w) for w in dcl])
    seen = np.zeros(C, dtype=bool)
    for c in range(C):
        hit = False
        for k in range(C):
            if dc[k] == cval[c]:
                if seen[k]:
                    return f"Error: permprobs() lists cluster value {_fmt(cval[c])} more than once.", None, None
                seen[k] = True
                hit = True
        if not hit:
            # Stata reads .a to .z as extended missing values, which it shows as typed
            typed = groups[c + 1].split()[0]
            shown = typed if re.fullmatch(r"\.[a-z]", typed) else _fmt(cval[c])
            return (
                f"Error: permprobs() cluster value {shown} is not a value of the cluster variable (within "
                "sample).", None, None,
            )
    order = np.argsort(cval, kind="stable")
    return "", P[order], lvl


# ---------------------------------------------------------------------------------- control
def control(run) -> None:
    """Before the observed fit: nothing to adjust beyond what the option rules did
    (the observed run is a fast run unless ``permtstat`` or ``permanalyticse``)."""
    return None


# ---------------------------------------------------------------------------------- the design
class _Design:
    """The clusters of the permutation design, one entry per cluster in the order the
    assignments are generated (stratum, then cluster value)."""

    def __init__(self, run) -> None:
        o = run.o
        clus = o.cluster.strip()
        cl = run.var(clus)
        ifok = np.ones(run.n, dtype=bool) if run.if_values is None else (np.asarray(run.if_values) == 1)
        self.smp = ifok & ~np.isnan(cl)
        self.ons_rows = _design_onset(run.ttre_given, run.t, self.smp, o)
        strata = run.var(o.permstrata) if o.permstrata else np.ones(run.n)
        # one row per cluster: its design onset (constant within cluster) and stratum
        rows = np.nonzero(self.smp)[0]
        cv, first = np.unique(cl[rows], return_index=True)
        first = rows[first]
        st = strata[first]
        order = np.lexsort((cv, st))
        self.clusvals = cv[order]
        self.strata = st[order]
        self.ons = self.ons_rows[first][order]
        # each data row's position in that list (-1: a row whose cluster is not in it)
        pos = np.full(run.n, -1, dtype=np.int64)
        okc = ~np.isnan(cl)
        loc = np.searchsorted(cv, cl[okc])
        loc = np.clip(loc, 0, max(cv.size - 1, 0))
        hit = cv.size > 0
        inv = np.empty(cv.size, dtype=np.int64)
        inv[order] = np.arange(cv.size)
        found = np.zeros(okc.sum(), dtype=bool)
        if hit:
            found = cv[loc] == cl[okc]
        tmp = np.full(okc.sum(), -1, dtype=np.int64)
        tmp[found] = inv[loc[found]]
        pos[okc] = tmp
        self.row_pos = pos
        self.cohorts = None
        self.cohort_draws = None
        if getattr(o, "current_syntax", False):
            rebuild, table, ncode = _rebuild_map(run, self)
            untreated = self.smp & np.isnan(self.ons_rows) & ~np.isnan(run.i)
            if rebuild and np.unique(run.i[untreated]).size > 1:
                # Preserve distinct untreated cohorts: an onset alone does not identify
                # them, so shuffle cohort codes and derive the associated onsets.
                codes = _group_stat(run.i, [cl], self.smp, "max")[first][order]
                for onset, code in table:
                    codes[np.isnan(codes) & (self.ons == onset)] = code
                codes[np.isnan(codes)] = ncode
                self.cohorts = codes

    def row_onsets(self, column: np.ndarray) -> np.ndarray:
        """Each data row's onset under one assignment (a value per cluster)."""
        out = np.full(self.row_pos.shape[0], np.nan)
        ok = self.row_pos >= 0
        out[ok] = column[self.row_pos[ok]]
        return out


def _count_text(lnM: float) -> Tuple[float, str]:
    """The possible-assignment count and its printed form."""
    M = float(round(math.exp(lnM))) if lnM < 700 else np.nan
    if lnM < 34:
        nps = _fmt(round(math.exp(lnM)), "%20.0f")
    else:
        e10 = math.floor(lnM / math.log(10))
        nps = _fmt(math.exp(lnM - e10 * math.log(10)), "%9.4f") + "e+" + _fmt(e10, "%3.0f")
    return M, nps.strip()


def _ln_count(ons: np.ndarray, strata: np.ndarray) -> float:
    """The log of the number of distinct assignments: per stratum, the multiset
    permutations of its onsets (every missing onset one level)."""
    lnM = 0.0
    for s in np.unique(strata):
        v = ons[strata == s]
        lnM = lnM + math.lgamma(v.size + 1)
        miss = np.isnan(v)
        vals = np.unique(v[~miss])
        for lv in vals:
            lnM = lnM - math.lgamma(int(np.sum(v == lv)) + 1)
        if miss.any():
            lnM = lnM - math.lgamma(int(miss.sum()) + 1)
    return lnM


def _multiset_perms(v: np.ndarray) -> np.ndarray:
    """Every distinct permutation of the sorted multiset ``v``, one per column, in the
    order of the Stata command's recursive enumerator."""
    if v.size == 1:
        return v.reshape(1, 1)
    miss = np.isnan(v)
    levels = list(np.unique(v[~miss])) + ([np.nan] if miss.any() else [])
    blocks = []
    for lv in levels:
        j = int(np.nonzero(np.isnan(v) if np.isnan(lv) else (v == lv))[0][0])
        rest = np.delete(v, j)
        S = _multiset_perms(rest)
        blocks.append(np.vstack([np.full((1, S.shape[1]), lv), S]))
    return np.hstack(blocks)


def _sort_missing_last(v: np.ndarray) -> np.ndarray:
    return np.concatenate([np.sort(v[~np.isnan(v)]), v[np.isnan(v)]])


def _enumerate(ons: np.ndarray, strata: np.ndarray) -> np.ndarray:
    """Every distinct assignment: per-stratum enumerations combined by cartesian product."""
    A = None
    for s in np.unique(strata):
        idx = np.nonzero(strata == s)[0]
        S1 = _multiset_perms(_sort_missing_last(ons[idx]))
        if A is None:
            A = np.full((ons.size, S1.shape[1]), np.nan)
            A[idx, :] = S1
        else:
            n1, n2 = A.shape[1], S1.shape[1]
            B = np.repeat(A, n2, axis=1)
            B[np.ix_(idx, np.arange(n1 * n2))] = np.tile(S1, (1, n1))
            A = B
    return A


class _Draws:
    """The assignment matrix (clusters by replications) and what the generator reports."""

    def __init__(self) -> None:
        self.A = np.zeros((0, 0))
        self.R = 0
        self.npd = np.nan
        self.nps = ""
        self.obsrow = 0
        self.caut0 = ""
        self.caut1 = ""
        self.caut2 = ""


def _generate(run, design: _Design, rng) -> _Draws:
    """Draw the current assignment law, including distinct untreated cohorts."""
    cohorts = getattr(design, "cohorts", None)
    if cohorts is None:
        return _generate_onsets(run, design, rng)
    if run.o.permute == "shuffle":
        coded = copy.copy(design)
        coded.ons = cohorts
        out = _generate_onsets(run, coded, rng)
        design.cohort_draws = out.A.copy()
        out.A = np.full_like(design.cohort_draws, np.nan)
        for code in np.unique(cohorts):
            out.A[design.cohort_draws == code] = design.ons[np.flatnonzero(cohorts == code)[0]]
        return out
    out = _generate_onsets(run, design, rng)
    K = np.full_like(out.A, np.nan)
    for code in np.unique(cohorts):
        onset = design.ons[np.flatnonzero(cohorts == code)[0]]
        if not np.isnan(onset):
            K[out.A == onset] = code
    untreated = np.unique(cohorts[np.isnan(design.ons)])
    counts = np.array([np.sum(cohorts == code) for code in untreated], dtype=float)
    cumulative = np.cumsum(counts) / counts.sum()
    # Stata consumes these uniforms only after ALL onset draws, replication
    # first and ascending cluster second, and only for a missing drawn onset.
    for r in range(out.R):
        for c in range(cohorts.size):
            if np.isnan(out.A[c, r]):
                j = min(int(np.searchsorted(cumulative, _runiform(rng, 1)[0], side="left")), untreated.size - 1)
                K[c, r] = untreated[j]
    design.cohort_draws = K
    return out


def _generate_onsets(run, design: _Design, rng) -> _Draws:
    """The assignments, drawn as the Stata command draws them (``wooldid_permx``)."""
    o = run.o
    out = _Draws()
    ons, strata = design.ons, design.strata
    C = ons.size
    if o.permute == "probabilities":
        err, P, lvl = _parse_probs(o.permprobs, run.names["ttre"], design.ons, design.clusvals)
        if err:
            _refuse(err)
        K = lvl.size
        lnS = 0.0
        zp = False
        for c in range(C):
            lnS = lnS + math.log(int(np.sum(P[c] > 0)))
            obsk = -1
            for k in range(K):
                if ons[c] == lvl[k] or (np.isnan(ons[c]) and np.isnan(lvl[k])):
                    obsk = k
            if obsk < 0 or P[c, obsk] <= 0:
                zp = True
        reps = int(o.permreps)
        if lnS < 34:
            nps = _fmt(round(math.exp(lnS)), "%20.0f")
        else:
            e10 = math.floor(lnS / math.log(10))
            nps = _fmt(math.exp(lnS - e10 * math.log(10)), "%9.4f") + "e+" + _fmt(e10, "%3.0f")
        out.nps = nps.strip()
        out.npd = float(round(math.exp(lnS))) if lnS < 700 else np.nan
        out.R = reps
        size = math.exp(lnS) if lnS < 709 else math.inf
        if math.isfinite(size) and reps > 0.1 * size:
            out.caut2 = f"permreps({_fmt(reps)}) exceeds 10% of the {out.nps} possible assignments in the design's support."
        if zp:
            out.caut0 = "the observed assignment has zero probability under the specified design."
        if _REPLAY:
            out.A = _REPLAY[0]
            return out
        cum = np.cumsum(P, axis=1)
        u = _runiform(rng, reps * C).reshape(reps, C)
        A = np.full((C, reps), np.nan)
        for c in range(C):
            hit = u[:, c][:, None] <= cum[c][None, :] + 1e-12
            anyhit = hit.any(axis=1)
            first = np.argmax(hit, axis=1)
            A[c, anyhit] = lvl[first[anyhit]]
        out.A = A
        return out

    lnM = _ln_count(ons, strata)
    M, nps = _count_text(lnM)
    out.npd, out.nps = M, nps
    if o.permexact:
        if np.isnan(M) or M > MAX_MATDIM:
            _refuse(
                f"Error: permexact requires enumerating every assignment, but there are {nps} (ceiling: "
                f"{MAX_MATDIM}). Use permreps()."
            )
        if M > _CAPWARN:
            if getattr(o, "current_syntax", False):
                out.caut1 = f"riexact is enumerating {nps} assignments; this may be slow."
            else:
                out.caut1 = f"permexact is enumerating {nps} assignments (over {_CAPWARN}); this may be slow."
        R = int(M)
    else:
        R = int(o.permreps)
        if not np.isnan(M) and R > 0.1 * M:
            out.caut2 = f"permreps({_fmt(R)}) exceeds 10% of the {nps} possible assignments; consider permexact."
    out.R = R
    if o.permexact:
        A = _REPLAY[0] if _REPLAY else _enumerate(ons, strata)
        for oc in range(A.shape[1]):
            col = A[:, oc]
            if np.all((col == ons) | (np.isnan(col) & np.isnan(ons))):
                out.obsrow = oc + 1
                break
        out.A = A
        return out
    if _REPLAY:
        out.A = _REPLAY[0]
        return out
    # each draw shuffles the onsets within each stratum, strata in ascending order:
    # Mata's jumble(), one uniform per cluster of the stratum
    blocks = [np.nonzero(strata == s)[0] for s in np.unique(strata)]
    u = _runiform(rng, R * C).reshape(R, C)
    A = np.empty((C, R))
    for r in range(R):
        col = ons.copy()
        at = 0
        for idx in blocks:
            uu = u[r, at:at + idx.size]
            at += idx.size
            col[idx] = ons[idx][np.argsort(uu, kind="stable")]
        A[:, r] = col
    out.A = A
    return out


# ---------------------------------------------------------------------------------- kernels
def _tietol(s):
    """The tie rule: a draw within 1e-12 of |s| of the value it is ranked against counts
    as equal to it."""
    return 1e-12 * np.abs(s)


def _quantile(v: np.ndarray, pr: float) -> float:
    """The ``pr`` quantile of the sorted ``v`` (the Stata command's rule: the average of
    the two order statistics when ``n*pr`` is a whole number, else the next one up)."""
    n = v.size
    if n == 0:
        return np.nan
    x = n * pr
    if x == math.floor(x) and x >= 1:
        xi = int(x)
        return (v[xi - 1] + v[min(xi + 1, n) - 1]) / 2
    return v[max(min(math.ceil(x), n), 1) - 1]


def _order_count(a: float, n: int) -> int:
    """The order-statistic count of the shift interval for sampled draws (the Stata
    command's ``wooldid_rik``): ``k = floor(a*(n + 1))``, the number of draws in one tail
    at which the add-one share ``(1 + m)/(n + 1)`` still reaches ``a``.  An ``a*(n + 1)``
    within the tie tolerance of a whole number counts as that number, so the binary
    rounding of ``a`` cannot lose one where ``a*(n + 1)`` is whole (``a = .025``,
    ``n = 39``)."""
    x = a * (n + 1)
    xr = math.floor(x + 0.5)
    if abs(x - xr) <= 1e-12 * abs(xr):
        return int(xr)
    return int(math.floor(x))


def _touch(e: float, q: float, s: float) -> float:
    """Sampled draws: an interval endpoint ``e`` built from a quantile ``q`` that
    :func:`_tail` set to the observed statistic ``s`` (its order statistic tied ``s``) is
    exactly 0, whatever arithmetic placed the interval about the displayed estimate (the
    Stata command's ``wooldid_ritouch``)."""
    if not np.isnan(e) and not np.isnan(s) and q == s:
        return 0.0
    return e


def _member(Am: np.ndarray, cm: np.ndarray, M: float, orow: int) -> bool:
    """Is the observed assignment's own replication in the reference set, carrying the
    observed statistic?  (Only under an enumeration.)"""
    Am = np.asarray(Am, dtype=np.float64)
    if Am.ndim == 1:
        Am = Am[:, None]
    cm = np.atleast_1d(np.asarray(cm, dtype=np.float64))
    if np.isnan(M) or orow < 1 or orow > Am.shape[0]:
        return False
    if Am.shape[1] != cm.size:
        return False
    row = Am[orow - 1]
    if np.isnan(cm).any() or np.isnan(row).any():
        return False
    return bool(np.all(np.abs(row - cm) <= _tietol(cm)))


def _variance(v: np.ndarray) -> float:
    n = v.size
    m = v.mean()
    return float(np.sum((v - m) ** 2) / (n - 1))


def _tail(draws: np.ndarray, sobs: float, exact: bool, memb: bool, al: float, zc: float, absp: int,
          smp: bool = False) -> np.ndarray:
    """The per-statistic kernel: n, s_obs, p, the interval quantiles, sd, the shift
    interval, its implied se, the off-centre flag, the null band, live, the one-sided
    shares, and the Monte-Carlo se and Clopper-Pearson interval of the p.

    With ``smp`` (sampled draws, not an enumeration) the interval quantiles are order
    statistics that make the shift interval the exact dual of the add-one p-value: the
    k-th smallest and k-th largest draw, ``k = floor(al*(n + 1))`` (under ``absp == 1`` the
    k-th largest ``|draw|``, ``k = floor(2*al*(n + 1))``), missing when ``k`` is 0, and the
    observed statistic itself where the order statistic ties it.  Without it they are the
    :func:`_quantile` quantiles."""
    out = np.full(18, np.nan)
    out[12] = 0
    v = draws[~np.isnan(draws)]
    n = v.size
    out[0] = n
    if n < 2 or np.isnan(sobs):
        return out
    v = np.sort(v)
    out[1] = sobs
    out[5] = math.sqrt(_variance(v) * (n - 1) / n) if exact else math.sqrt(_variance(v))
    qlo = _quantile(v, al)
    qhi = _quantile(v, 1 - al)
    out[10] = qlo
    out[11] = qhi
    tl = _tietol(sobs)
    m0 = int(np.sum(v <= sobs + tl))
    m1 = int(np.sum(v >= sobs - tl))
    ma = int(np.sum(np.abs(v) >= abs(sobs) - tl))
    if exact or memb:
        plo = m0 / n
        phi = m1 / n
    else:
        plo = (1 + m0) / (n + 1)
        phi = (1 + m1) / (n + 1)
    out[13] = plo
    out[14] = phi
    mult = 1
    if absp == 1:
        va = np.sort(np.abs(v))
        if smp:
            kd = _order_count(2 * al, n)
            qa = va[n - kd] if kd >= 1 else np.nan
            if not np.isnan(qa) and abs(qa - abs(sobs)) <= tl:
                qa = abs(sobs)
        else:
            qa = _quantile(va, 1 - 2 * al)
        out[2] = ma / n if (exact or memb) else (1 + ma) / (n + 1)
        out[3] = -qa
        out[4] = qa
        cc = ma
    else:
        if smp:
            kd = _order_count(al, n)
            qd = qu = np.nan
            if kd >= 1:
                qd = v[kd - 1]
                qu = v[n - kd]
            if not np.isnan(qd) and abs(qd - sobs) <= tl:
                qd = sobs
            if not np.isnan(qu) and abs(qu - sobs) <= tl:
                qu = sobs
            out[3] = qd
            out[4] = qu
        else:
            out[3] = qlo
            out[4] = qhi
        if absp == 3:
            out[2] = plo
            cc = m0
        elif absp == 4:
            out[2] = phi
            cc = m1
        else:
            out[2] = min(1.0, 2 * min(plo, phi))
            cc = min(m0, m1)
            mult = 2
    if not exact and not memb:
        qq = cc / n
        out[15] = mult * math.sqrt(qq * (1 - qq) / n)
        cpl = 0.0 if cc <= 0 else float(special.betaincinv(cc, n - cc + 1, al))
        cph = 1.0 if cc >= n else float(special.betaincinv(cc + 1, n - cc, 1 - al))
        out[16] = min(1.0, mult * cpl)
        out[17] = min(1.0, mult * cph)
    if qlo > 0 or qhi < 0:
        out[9] = 1
    else:
        out[6] = sobs - out[4]
        out[7] = sobs - out[3]
        if not np.isnan(zc) and zc > 0:
            out[8] = (out[4] - out[3]) / (2 * zc)
    out[12] = 1
    return out


def _alpha(level: float) -> Tuple[float, float]:
    al = (100 - level) / 200
    return al, float(stats.norm.ppf(1 - al))


def _studentized(A: np.ndarray, S: np.ndarray) -> np.ndarray:
    with np.errstate(invalid="ignore", divide="ignore"):
        ok = ~np.isnan(A) & ~np.isnan(S) & (S > 0)
        return np.where(ok, A / np.where(ok, S, 1.0), np.nan)


def _kernel(acc, seacc, ob, cm, cs, excl, level, M, orow, absp, dual: bool = False) -> np.ndarray:
    """The per-element kernel over the accumulator (18 rows by element).  ``dual``: for
    sampled draws (``M`` missing) the shift interval is the exact dual of the p-value
    (:func:`_tail` with ``smp``), and an endpoint built from a quantile that ties the
    observed statistic is 0 (:func:`_touch`)."""
    K = acc.shape[1]
    al, zc = _alpha(level)
    out = np.full((18, K), np.nan)
    out[12] = 0
    ts = seacc is not None
    for k in range(K):
        if excl[k] != 0:
            continue
        if not ts:
            s = acc[:, k]
            sobs = cm[k]
        else:
            s = _studentized(acc[:, k], seacc[:, k])
            if np.isnan(cs[k]) or cs[k] <= 0 or np.isnan(cm[k]):
                sobs = np.nan
            else:
                sobs = cm[k] / cs[k]
        exk = (not np.isnan(M)) and int(np.sum(~np.isnan(s))) == M
        memb = _member(s, sobs, M, orow)
        smp = dual and np.isnan(M)
        row = _tail(s, sobs, exk, memb, al, zc, absp, smp)
        if row[12] == 1 and row[9] != 1:
            if not ts:
                row[6] = ob[k] - row[4]
                row[7] = ob[k] - row[3]
            else:
                row[6] = ob[k] - row[4] * cs[k]
                row[7] = ob[k] - row[3] * cs[k]
                row[8] = row[8] * cs[k]
            if smp:
                row[6] = _touch(row[6], row[4], row[1])
                row[7] = _touch(row[7], row[3], row[1])
        out[:, k] = row
    return out


def _pairwise(acc, cm, ka, kb, dobs, level, M, orow, absp, dual: bool = False) -> np.ndarray:
    """The kernel of one subgroup contrast (coefficient differences); ``dual`` as in
    :func:`_kernel`."""
    A = acc[:, [ka, kb]]
    ok = ~np.isnan(A).any(axis=1)
    d = (A[:, 0] - A[:, 1])[ok]
    sobs = cm[ka] - cm[kb]
    al, zc = _alpha(level)
    exk = (not np.isnan(M)) and d.size == M
    memb = _member(A[:, 0] - A[:, 1], sobs, M, orow)
    smp = dual and np.isnan(M)
    row = _tail(d, sobs, exk, memb, al, zc, absp, smp)
    if row[12] == 1 and row[9] != 1 and not np.isnan(dobs):
        row[6] = dobs - row[4]
        row[7] = dobs - row[3]
        if smp:
            row[6] = _touch(row[6], row[4], row[1])
            row[7] = _touch(row[7], row[3], row[1])
    else:
        row[6] = row[7] = row[8] = np.nan
    return row


def _sym_inverse(R: np.ndarray) -> np.ndarray:
    from ._core import generalized_inverse_columns

    kept = generalized_inverse_columns(R)
    out = np.zeros_like(R)
    if kept:
        out[np.ix_(kept, kept)] = np.linalg.inv(R[np.ix_(kept, kept)])
    return out


def _quadform(acc, cm, cols, Cm, M, orow):
    """A fixed-metric quadratic-form test (joint and equality tests): returns
    (p, n, W_obs, the W_r column)."""
    A = acc[:, cols]
    c = cm[cols]
    Wr = np.full(A.shape[0], np.nan)
    if np.isnan(c).any():
        return np.nan, 0, np.nan, Wr
    ok = ~np.isnan(A).any(axis=1)
    n = int(ok.sum())
    if n < 2:
        return np.nan, n, np.nan, Wr
    exk = (not np.isnan(M)) and n == M
    memb = _member(A, c, M, orow)
    CC = A[ok] if (exk or memb) else np.vstack([A[ok], c])
    dev = CC - CC.mean(axis=0)
    R = Cm @ ((dev.T @ dev) / (CC.shape[0] - 1)) @ Cm.T
    R = (R + R.T) / 2
    sc = np.sqrt(np.diag(R))
    if np.isnan(sc).any() or sc.min() <= 0:
        return np.nan, n, np.nan, Wr
    R = R / np.outer(sc, sc)
    ev = np.linalg.eigvalsh(R)
    if ev.min() < -1e-8 * np.abs(ev).max() or ev.max() <= 0 or ev.min() < 1e-8 * ev.max():
        return np.nan, n, np.nan, Wr
    Si = _sym_inverse(R) / np.outer(sc, sc)
    d = Cm @ c
    Wobs = float(d @ Si @ d)
    if not (Wobs >= 0) or not np.isfinite(Wobs):
        return np.nan, n, np.nan, Wr
    D = A[ok] @ Cm.T
    Wr[ok] = np.einsum("ij,jk,ik->i", D, Si, D)
    nex = int(np.sum(Wr[ok] >= Wobs - _tietol(Wobs)))
    p = nex / n if (exk or memb) else (1 + nex) / (n + 1)
    return p, n, Wobs, Wr


def _stepdown(acc, cm, cols, M, orow) -> Optional[np.ndarray]:
    """The max-|studentized| step-down over a set of horizons: rows t_obs, p_raw,
    p_singlestep, p_stepdown (None when it cannot be formed)."""
    A = acc[:, cols]
    c = cm[cols]
    if np.isnan(c).any():
        return None
    ok = ~np.isnan(A).any(axis=1)
    n = int(ok.sum())
    if n < 2:
        return None
    exk = (not np.isnan(M)) and n == M
    memb = _member(A, c, M, orow)
    CC = A[ok] if (exk or memb) else np.vstack([A[ok], c])
    sd = np.sqrt(np.var(CC, axis=0, ddof=1))
    if exk:
        sd = sd * math.sqrt((CC.shape[0] - 1) / CC.shape[0])
    if np.isnan(sd).any() or sd.min() <= 0:
        return None
    T = np.abs(A[ok]) / sd
    tobs = np.abs(c) / sd
    H = T.shape[1]
    out = np.full((4, H), np.nan)
    out[0] = tobs

    def share(nex: int) -> float:
        return nex / n if (exk or memb) else (1 + nex) / (n + 1)

    for h in range(H):
        out[1, h] = share(int(np.sum(T[:, h] >= tobs[h] - _tietol(tobs[h]))))
    mx = T.max(axis=1)
    for h in range(H):
        out[2, h] = share(int(np.sum(mx >= tobs[h] - _tietol(tobs[h]))))
    order = np.argsort(-tobs, kind="stable")
    pprev = 0.0
    for j in range(H):
        mx = T[:, order[j:]].max(axis=1)
        pj = share(int(np.sum(mx >= tobs[order[j]] - _tietol(tobs[order[j]]))))
        if pj < pprev:
            pj = pprev
        out[3, order[j]] = pj
        pprev = pj
    return out


def _adversarial(acc, cm, cols, rels, esrel, tt, alt, M, orow):
    """The adversarial line test on the permutation-covariance metric: (p, n, W_obs, W_r)."""
    from ._advtest import line_statistic

    A = acc[:, cols]
    c = cm[cols]
    rel = np.asarray(rels, dtype=np.float64)
    Wr = np.full(A.shape[0], np.nan)
    if np.isnan(c).any() or np.isnan(rel).any():
        return np.nan, 0, np.nan, Wr
    ok = ~np.isnan(A).any(axis=1)
    n = int(ok.sum())
    if n < 2:
        return np.nan, n, np.nan, Wr
    exk = (not np.isnan(M)) and n == M
    mrow = _member(A, c, M, orow)
    CC = A[ok] if (exk or mrow) else np.vstack([A[ok], c])
    dev = CC - CC.mean(axis=0)
    V = (dev.T @ dev) / (CC.shape[0] - 1)
    Wobs, _ = line_statistic(c, V, rel, esrel, tt, alt)
    if Wobs is None or not np.isfinite(Wobs):
        return np.nan, n, np.nan, Wr
    for r in np.nonzero(ok)[0]:
        w, _ = line_statistic(A[r], V, rel, esrel, tt, alt)
        Wr[r] = np.nan if w is None else w
    okw = ~np.isnan(Wr)
    n = int(okw.sum())
    if n < 2:
        return np.nan, n, np.nan, Wr
    exk = (not np.isnan(M)) and n == M
    memb = bool(mrow) and not np.isnan(Wr[orow - 1])
    nex = int(np.sum(Wr[okw] >= Wobs - _tietol(Wobs)))
    p = nex / n if (exk or memb) else (1 + nex) / (n + 1)
    return p, n, float(Wobs), Wr


def _adversarial_line(cm, cols, rels, esrel, tt, esf, alt) -> np.ndarray:
    """The V-free display line [slope, intercept at relative time 0] of the comparator."""
    b = np.where(np.isnan(cm[cols]), 0.0, cm[cols]).astype(np.float64)
    r = np.asarray(rels, dtype=np.float64)
    if esf:
        if tt:
            b = np.append(b, 0.0)
            r = np.append(r, esrel - 1)
        b = np.append(b, 0.0)
        r = np.append(r, esrel)
    else:
        b = np.append(b, 0.0)
        r = np.append(r, r.min() - 1)
    if alt:
        sel = r <= -1
        b, r = b[sel], r[sel]
    if b.size < 2:
        return np.array([np.nan, np.nan])
    X = np.column_stack([np.ones(r.size), r])
    XX = X.T @ X
    if np.linalg.matrix_rank(XX) < 2:
        return np.array([np.nan, np.nan])
    F = np.linalg.solve(XX, X.T @ b)
    return np.array([F[1], F[0]])


# ---------------------------------------------------------------------------------- helpers
def strtoname(text: str) -> str:
    """Stata's ``strtoname()``: invalid characters become ``_``, a leading digit gets a
    ``_`` prefix, and the name is cut at 32 characters."""
    s = re.sub(r"[^A-Za-z0-9_]", "_", text)
    if not s or s[0].isdigit():
        s = "_" + s
    return s[:32]


def _cell_keys(mat: pd.DataFrame) -> List[str]:
    """The keys of a continuous-treatment plot matrix's cells (its row names)."""
    keys = []
    for name in mat.index:
        eq, sep, nm = str(name).rpartition(":")
        keys.append(strtoname("r" + eq + "_" + nm))
    return keys


def _results_tables(e) -> List[Tuple[Optional[str], str, pd.DataFrame]]:
    """The results tables in the order ``e(b)`` stacks them: the main table, then each
    subgroup's (``e(wdid_sglist)`` order)."""
    out = [(None, "wdidmainresults", e.matrices["wdidmainresults"])]
    for sg in str(e.macros.get("wdid_sglist", "")).split():
        name = f"wdidsgresults_{sg}"
        if name in e.matrices:
            out.append((sg, name, e.matrices[name]))
    return out


def _walk(e, K: int, current: bool = False) -> Tuple[np.ndarray, np.ndarray, List[dict]]:
    """Per ``e(b)`` element: whether the observed run left it unestimated, its analytic
    standard error, and its (equation, name, subgroup, relyr).  ``current``: the current
    interface's wording of the misalignment error."""
    excl = np.zeros(K)
    aseobs = np.full(K, np.nan)
    meta: List[dict] = []
    for sg, _, tab in _results_tables(e):
        vals = tab.to_numpy(dtype=np.float64)
        for r, full in enumerate(tab.index):
            eq, _, nm = str(full).partition(":")
            k = len(meta)
            if k < K:
                excl[k] = 1.0 if np.isnan(vals[r, 0]) else 0.0
                aseobs[k] = vals[r, 1]
            meta.append({"eq": eq, "nm": nm, "sg": sg, "relyr": vals[r, 6] if vals.shape[1] > 6 else np.nan})
    if len(meta) != K:
        _refuse(
            "Error: something about your given data/specification has uncovered a novel wooldid bug; please report it "
            "with information about your situation and the following text: "
            + ("randomization-inference" if current else "permutation")
            + f" rewiring found {len(meta)} results-matrix rows against {K} coefficient columns; the inference "
            "surfaces cannot be aligned." + ("" if current else " "),
            rc=459,
        )
    return excl, aseobs, meta


def _rename_columns(cols: Sequence[str], current: bool = False, ts: bool = False) -> List[str]:
    if current:
        swap = {"se": "se_ana", "t": "t_ri" if ts else "t_ana", "z": "t_ri" if ts else "t_ana", "p": "p_ri"}
        return [swap.get(str(c), str(c) + "_ri" if j in (4, 5) else str(c)) for j, c in enumerate(cols)]
    swap = {"se": "se_analytic", "t": "t_perm", "z": "t_perm", "p": "p_perm"}
    return [swap.get(str(c), str(c)) for c in cols]


def _replication_overrides(o: SimpleNamespace) -> Dict[str, Any]:
    """Options the observed run carries that a permutation replication does not, or
    carries differently: no gteffects; the continuous-treatment plot cells are kept
    (they are permuted), with their companion options only alongside them."""
    out: Dict[str, Any] = {"gteffects": False, "contreatwithin": False, "makecfxplots": bool(o.makecfxplots)}
    if not o.makecfxplots:
        out.update({"cfxlattice": "", "cfxplottypes": "", "makecfxplotsbysg": False, "cfxplotnose": False})
    return out


def _rebuilt_i_overrides(o: SimpleNamespace, ivar: str, new: str, columns: Sequence[str]) -> Dict[str, Any]:
    """When the replications rebuild i: ``fe()``, ``controls()``, a one-word ``lattice()``
    and ``cfxlattice()`` with the cohort variable's name replaced by the rebuilt i's
    (``new``), so a covariate or a lattice that names i follows each replication's
    regrouping.  Empty when no term names i: the replications then get the options as
    typed.  The Stata command's shell builds the same second option string with
    ``wooldid_isub``, and ``wooldid_rirun`` reads it when it rebuilds i."""
    from ._bootstrap import isub

    out: Dict[str, Any] = {}
    nsub = 0
    for name in ("fe", "controls"):
        payload = str(getattr(o, name, "") or "")
        if not payload:
            continue
        text, n = isub(payload, ivar, new)
        out[name] = text
        nsub += n
    lattice = str(getattr(o, "lattice", "") or "").strip()
    if lattice and len(lattice.split()) == 1:
        full = lattice if lattice in columns else None
        if full is None:
            matches = [c for c in columns if c.startswith(lattice)]
            full = matches[0] if len(matches) == 1 else None
        if full == ivar:
            out["lattice"] = new
            nsub += 1
    if o.makecfxplots and str(getattr(o, "cfxlattice", "") or "") == ivar:
        out["cfxlattice"] = new
        nsub += 1
    return out if nsub > 0 else {}


class _Cells:
    """The replication draws of one continuous-treatment plot matrix's cells."""

    def __init__(self, name: str, mat: pd.DataFrame, R: int, ts: bool) -> None:
        self.name = name
        self.keys = _cell_keys(mat)
        self.acc = np.full((R, len(self.keys)), np.nan)
        self.acc_se = np.full((R, len(self.keys)), np.nan) if ts else None
        self.cmp = np.full(len(self.keys), np.nan)
        self.cmp_se = np.full(len(self.keys), np.nan) if ts else None

    def harvest(self, mat: Optional[pd.DataFrame], row: np.ndarray, row_se: Optional[np.ndarray]) -> None:
        """Copy a run's cells into ``row`` (and ``row_se``) by key."""
        if mat is None or mat.shape[0] == 0:
            return
        where = {k: j for j, k in enumerate(_cell_keys(mat))}
        vals = mat.to_numpy(dtype=np.float64)
        for k, key in enumerate(self.keys):
            j = where.get(key)
            if j is None:
                continue
            row[k] = vals[j, 0]
            if row_se is not None and vals.shape[1] >= 2:
                v = vals[j, 1]
                if v > 0 and np.isfinite(v):
                    row_se[k] = v


# ---------------------------------------------------------------------------------- the engine
def _post_row(e, name: str, values: np.ndarray, rowname: str, cols: Sequence[str]) -> None:
    e.matrix(name, np.asarray(values, dtype=np.float64)[None, :], rows=[rowname], cols=list(cols))


def _comparator(e, names: List[str], est: Sequence[str], ts: bool) -> List[float]:
    """The statistic each replication is ranked against, per requested estimand: the
    observed estimate, or its t-ratio under ``permtstat``."""
    b = e.matrices["b"].to_numpy(dtype=np.float64)[0]
    V = e.matrices.get("V")
    out = []
    for ee in est:
        col = f"main_{ee}"
        val = np.nan
        if col in names:
            k = names.index(col)
            val = b[k]
            if ts:
                se = np.nan
                if V is not None and col in V.columns:
                    v = float(V.loc[col, col])
                    se = math.sqrt(v) if v >= 0 else np.nan
                with np.errstate(invalid="ignore", divide="ignore"):
                    val = val / se if (np.isfinite(se) and se != 0) else np.nan
        if np.isnan(val):
            _refuse(
                f"Error: statistic for {ee} is missing (unidentified observed estimate or standard error) in baseline "
                "specification.",
                rc=459,
            )
        out.append(float(val))
    return out


def _observed_se(e, K: int) -> np.ndarray:
    """The observed run's own standard errors by column (the e(V) diagonal)."""
    out = np.full(K, np.nan)
    V = e.matrices.get("V")
    if V is not None and V.shape[0] == K:
        d = np.diag(V.to_numpy(dtype=np.float64))
        ok = (d > 0) & np.isfinite(d)
        out[ok] = np.sqrt(d[ok])
    return out


def _grab(rb: pd.DataFrame, rV: Optional[pd.DataFrame], names: List[str], obsb: np.ndarray, ts: bool):
    """A replication's coefficients (and standard errors) aligned by name to the
    observed ``e(b)``; an ame coefficient at exactly zero where the observed one is not
    counts as not estimated."""
    K = len(names)
    row = np.full(K, np.nan)
    row_se = np.full(K, np.nan) if ts else None
    cols = [str(c) for c in rb.columns]
    vals = rb.to_numpy(dtype=np.float64)[0]
    where = {c: j for j, c in enumerate(cols)}
    vdiag = None
    if ts and rV is not None and rV.shape[0] == len(cols):
        vdiag = np.diag(rV.to_numpy(dtype=np.float64))
    for k, nm in enumerate(names):
        j = where.get(nm)
        if j is None:
            continue
        row[k] = vals[j]
        if "ame" in nm and vals[j] == 0 and obsb[k] != 0 and not np.isnan(obsb[k]):
            row[k] = np.nan
        if vdiag is not None and not np.isnan(row[k]):
            v = vdiag[j]
            if v > 0 and np.isfinite(v):
                row_se[k] = math.sqrt(v)
    return row, row_se


def _rebuild_map(run, design: _Design) -> Tuple[bool, Optional[np.ndarray], float]:
    """Under ``permonsetcohorts`` with a cluster finer than i: whether each replication
    rebuilds i from its drawn onsets, the (onset, i code) table and the code of the
    rows that draw no onset."""
    o = run.o
    clus = o.cluster.strip()
    if (not o.permonsetcohorts and not getattr(o, "current_syntax", False)) or clus == run.names["i"]:
        return False, None, np.nan
    from ._prep import group_codes

    smp = design.smp & ~np.isnan(run.i)
    cl = run.var(clus)
    cg = group_codes([cl], smp)[0].astype(np.float64)
    cg[~smp] = np.nan
    cmn = _group_stat(cg, [run.i], smp, "min")
    cmx = _group_stat(cg, [run.i], smp, "max")
    if not np.any(smp & _neq(cmn, cmx)):
        return False, None, np.nan
    ons = design.ons_rows
    m = smp & ~np.isnan(ons) & ~np.isnan(run.i)
    levels, first = np.unique(ons[m], return_index=True)
    table = np.column_stack([levels, run.i[np.nonzero(m)[0][first]]])
    nt = smp & np.isnan(ons)
    if nt.any():
        ncode = float(np.nanmin(run.i[nt]))
    else:
        ncode = float(np.nanmin(run.i[smp])) - 1
    return True, table, ncode


def _rebuilt_i(rep_ons: np.ndarray, table: np.ndarray, ncode: float, i: np.ndarray) -> np.ndarray:
    out = np.full(rep_ons.shape[0], ncode)
    for onset, code in table:
        out[rep_ons == onset] = code
    out[np.isnan(i)] = np.nan
    return out


def _column_name(data: pd.DataFrame, stem: str) -> str:
    name = stem
    k = 0
    while name in data.columns:
        k += 1
        name = f"{stem}{k}"
    return name


def execute(run) -> None:
    first = len(run.log.messages)
    try:
        _execute(run)
    except WooldidError as exc:
        if getattr(run.o, "current_syntax", False):
            raise WooldidError(_current_text(exc.message), rc=exc.rc) from exc
        raise
    finally:
        if getattr(run.o, "current_syntax", False):
            run.log.messages[first:] = [_current_text(s) for s in run.log.messages[first:]]
    if getattr(run.o, "current_syntax", False):
        _current_results(run)


def _current_result_name(name: str) -> str:
    if name.startswith("perm_"):
        return "ri_" + name[5:]
    if name.startswith("permdist"):
        return "ridist" + name[8:]
    if name.startswith("permcmp"):
        return "ricmp" + name[7:]
    if name == "wdid_permest":
        return "wdid_riest"
    return name


def _result_name_fits(o, name: str) -> bool:
    """Apply Stata's limit to the public name, before the internal-name migration."""
    if getattr(o, "current_syntax", False):
        name = _current_result_name(name)
    return len(name) <= 32


def _current_results(run) -> None:
    """Post current Stata names after all legacy-name internal consumers finish."""
    e = run.e
    for store in (e.macros, e.scalars, e.matrices):
        for name in list(store):
            new = _current_result_name(name)
            if new != name:
                store[new] = store.pop(name)
    if "ri_absp" in e.scalars:
        e.scalars["ri_abs"] = e.scalars.pop("ri_absp")
    if "ri_gt_blank" in e.scalars:
        e.scalars["ri_it_blank"] = e.scalars.pop("ri_gt_blank")
    e.drop("ri_analyticse")
    if e.macros.get("wdid_sgdegenact") == "perm":
        e.macro("wdid_sgdegenact", "ri")
    if run.o.cluster.strip() == run.names["i"]:
        e.drop("ri_irebuilt")
    e.macro("wdid_vcespec", "Not Computed (Fast Mode) with Randomization Inference" if run.o.fastnose
            else "Analytic with Randomization Inference")


def _execute(run) -> None:
    """Run the replications and rewire the observed run's stored results to the
    permutation distribution."""
    from ._replicate import refit, replication_options

    o = run.o
    e = run.e
    log = run.log
    if run.repmode:
        return
    current = bool(getattr(o, "current_syntax", False))
    method = o.permute.strip()
    sgl = str(e.macros.get("wdid_sglist", "")).split()
    if not o.fastnose and len(sgl) > 1:
        from ._subgroups import withhold_degenerate

        withhold_degenerate(e, mode="perm")
    plots = bool(o.makeplots or o.makecfxplots or o.saveplots)
    if plots:
        # the figures are drawn after the rewiring; their files are checked before the loop
        from ._core import _feature

        _feature("plots", "before_replications", "makeplots")(run)
    ts = bool(o.permtstat)
    est = [k for k in _ESTIMANDS if getattr(o, k)] or ["att"]
    bdf = e.matrices["b"]
    names = [str(c) for c in bdf.columns]
    obsb = bdf.to_numpy(dtype=np.float64)[0].copy()
    K = len(names)
    excl, aseobs, meta = _walk(e, K, current)

    # ---- the assignments
    rng = _stream()
    if o.rseed != "":
        _set_seed(rng, int(float(o.rseed)))
    rng0 = _rngstate(rng)
    design = _Design(run)
    draws = _generate(run, design, rng)
    if draws.caut0:
        log.caution("Caution: " + draws.caut0)
    if draws.npd == 1:
        _refuse("Error: the requested randomization design admits only one possible assignment.", rc=459)
    if draws.caut1:
        log.caution("Caution: " + draws.caut1)
    if draws.caut2:
        log.caution("Caution: " + draws.caut2)
    if draws.R > MAX_MATDIM:
        # the Stata command keeps one matrix row per replication, and a matrix has at most
        # c(max_matdim) rows: it stops here, after the draws, with Stata's r(915)
        _refuse(MATDIM_ERROR, rc=915)
    R = draws.R
    A = draws.A
    obsrow = draws.obsrow
    rebuild, omap, ncode = _rebuild_map(run, design)
    wdpo = _comparator(e, names, est, ts)
    cmpb = obsb.copy()
    cmpse = _observed_se(e, K) if ts else None

    # ---- accumulators
    acc = np.full((R, K), np.nan)
    seacc = np.full((R, K), np.nan) if ts else None
    res = np.full((R, len(est)), np.nan)
    cells: List[_Cells] = []
    if o.makecfxplots:
        for cm in str(e.macros.get("wdid_cfxmats", "")).split():
            mat = e.matrices.get(cm)
            if mat is None:
                continue
            cell = _Cells(cm, mat, R, ts)
            cell.harvest(mat, cell.cmp, cell.cmp_se)
            cells.append(cell)
    if obsrow > 0:
        res[obsrow - 1] = wdpo
        acc[obsrow - 1] = cmpb
        if ts:
            seacc[obsrow - 1] = cmpse
        for cell in cells:
            cell.acc[obsrow - 1] = cell.cmp
            if ts:
                cell.acc_se[obsrow - 1] = cell.cmp_se

    # ---- the replications
    data = run.data.copy(deep=False)
    ons_name = _column_name(data, "__wdp_repons")
    names_map = {"ttre": ons_name}
    if rebuild:
        i_name = _column_name(data, "__wdp_repi")
        names_map["i"] = i_name
    overrides = _replication_overrides(o)
    if rebuild and getattr(o, "current_syntax", False):
        overrides.update(_rebuilt_i_overrides(o, run.names["i"], i_name, [str(c) for c in run.data.columns]))
    opts = replication_options(run, overrides, fast=not ts)
    if_values = run.if_values
    ndone = nfail = 0
    monitor = False
    dots = _Dots(1 if o.dots == -1 else int(o.dots), R, getattr(o, "current_syntax", False))
    for r in range(1, R + 1):
        dots.start(r)
        if r == obsrow:
            ndone += 1
            dots.mark(r, False)
            continue
        rep_ons = design.row_onsets(A[:, r - 1])
        data[ons_name] = rep_ons
        if rebuild:
            if design.cohort_draws is None:
                data[i_name] = _rebuilt_i(rep_ons, omap, ncode, run.i)
            else:
                codes = design.row_onsets(design.cohort_draws[:, r - 1])
                codes[np.isnan(codes)] = ncode
                codes[np.isnan(run.i)] = np.nan
                data[i_name] = codes
        bad = False
        try:
            rres = refit(
                run, data, names=names_map, if_values=if_values, use_if=if_values is not None,
                fast=not ts, options=opts,
            )
        except NotImplementedError:
            # a feature this implementation lacks is refused, never counted as a failed draw
            raise
        except WooldidError:
            bad = True
        if not bad:
            rb = rres.e.matrices.get("b")
            rV = rres.e.matrices.get("V")
            rcols = [] if rb is None else [str(c) for c in rb.columns]
            for ec, ee in enumerate(est):
                col = f"main_{ee}"
                if col not in rcols:
                    bad = True
                    continue
                val = float(rb[col].iloc[0])
                if ts:
                    se = np.nan
                    if rV is not None and col in rV.columns:
                        v = float(rV.loc[col, col])
                        se = math.sqrt(v) if v >= 0 else np.nan
                    val = val / se if (np.isfinite(se) and se != 0) else np.nan
                res[r - 1, ec] = val
                if np.isnan(val):
                    bad = True
        if not bad:
            row, row_se = _grab(rb, rV, names, obsb, ts)
            ok = True
            for k in range(K):
                if excl[k] != 0:
                    continue
                if np.isnan(row[k]):
                    ok = False
                if ts:
                    if aseobs[k] > 0 and np.isfinite(aseobs[k]) and not (row_se[k] > 0 and np.isfinite(row_se[k])):
                        ok = False
            if ok:
                acc[r - 1] = row
                if ts:
                    seacc[r - 1] = row_se
                for cell in cells:
                    cell.harvest(rres.e.matrices.get(cell.name), cell.acc[r - 1],
                                 cell.acc_se[r - 1] if ts else None)
            else:
                bad = True
        marked = False
        if not bad:
            ndone += 1
        else:
            nfail += 1
            res[r - 1] = np.nan
            if not monitor and 5 * nfail >= R:
                monitor = True
                dots.monitor()
                if o.safetyinput != "off" and 5 * (R - r) >= R:
                    _refuse(
                        "Error: 20% of permutation replicates have failed to estimate. To proceed anyway, set "
                        "safety(off).",
                        rc=459,
                    )
                if current:
                    log.caution("Caution: 20% of rerandomizations have failed to estimate.")
                else:
                    log.caution("Caution: 20% of permutation replicates have failed to estimate")
                dots.resume()
                marked = True
        dots.mark(r, bad, marked)
    dots.done()
    if current:
        # the Stata command reports failed rerandomizations in the footer of the results
        # display (from e(ri_failed)), not here
        pass
    elif nfail > 0 and o.permexact:
        log.caution(
            f"Caution: {nfail} of {R} rerandomizations failed to estimate, so p-values are not exact (except within "
            "the set of estimable alternative assignments)."
        )
    elif nfail > 0:
        log.caution(
            f"Caution: {nfail} of {R} permutation replications failed to estimate, either in part or in whole, and so "
            "were dropped."
        )
    done_rows = ~np.isnan(res[:, 0])
    dist = res[done_rows] if done_rows.any() else np.full((1, len(est)), np.nan)

    # ---- run-level results
    e.macro("perm_method", method)
    if o.rseed != "":
        e.macro("perm_seed", o.rseed)
    e.macro("perm_rngstate", rng0)
    # the four estimand slots as the Stata command joins them (an absent one leaves its blank)
    e.macro("wdid_permest", " ".join(k if getattr(o, k) else "" for k in _ESTIMANDS).strip() or "att")
    e.scalar("perm_reps", R)
    e.scalar("perm_completed", ndone)
    e.scalar("perm_failed", nfail)
    e.scalar("perm_npossible", draws.npd)
    e.macro("perm_npossible_str", draws.nps)
    e.macro("perm_stat", "t" if ts else "b")
    if o.permonsetcohorts or getattr(o, "current_syntax", False):
        e.scalar("perm_irebuilt", 1 if rebuild else 0)
    M = float(R) if o.permexact else np.nan
    orow = obsrow if (o.permexact and obsrow) else 0
    level = float(run.level)
    absp = 3 if o.permside == "left" else (4 if o.permside == "right" else (1 if o.permabsp else 0))
    kern = _wire(run, acc, seacc, obsb, cmpb, cmpse, excl, aseobs, level, M, orow, ndone, ts, R, absp)
    for ee in est:
        col = f"main_{ee}"
        if col not in names:
            continue
        c = names.index(col)
        e.scalar(f"perm_p_{ee}", kern[2, c])
        e.scalar(f"perm_bandlo_{ee}", kern[10, c])
        e.scalar(f"perm_bandhi_{ee}", kern[11, c])
        e.scalar(f"perm_sd_{ee}", kern[5, c])
        if o.permtci:
            tb = obsb[c]
            V = e.matrices.get("V")
            tsd = np.nan
            if V is not None and col in V.columns:
                v = float(V.loc[col, col])
                tsd = math.sqrt(v) if v >= 0 else np.nan
            t = _studentized(acc[:, c], seacc[:, c])
            q = _quantile(np.sort(np.abs(t[~np.isnan(t)])), level / 100)
            if np.isfinite(tsd) and tsd > 0 and not np.isnan(q):
                e.scalar(f"perm_tlb_{ee}", tb - q * tsd)
                e.scalar(f"perm_tub_{ee}", tb + q * tsd)
    if ndone <= MAX_MATDIM:
        e.matrix("permdist", dist, cols=est)
    e.matrix("perm_comparator", np.asarray(wdpo)[None, :], rows=["r1"], cols=est)
    _joint(run, acc, cmpb, excl, meta, names, level, M, orow, ts, absp)
    if cells:
        _cells_wire(run, cells, ndone, level, M, orow, ts, absp)
    save_line = ""
    if o.permsave:
        save_line = _save(run, acc, obsb, seacc, aseobs, A, design, o.rseed, rng0)
    if plots:
        _feature("plots", "draw_after_replications", "makeplots")(run)
    if save_line:
        log.note(save_line)
    if ndone > MAX_MATDIM and current:
        log.caution(
            "Caution: could not return e(ridist), e(ridist_b) and e(ridist_se) due to Stata's "
            f"{MAX_MATDIM:,} row limit on matrices. Use risave() to save the rerandomization results to files on disk."
        )
    elif ndone > MAX_MATDIM:
        log.caution(
            "Caution: could not return e(permdist), e(permdist_b) and e(permdist_se) due to Stata's "
            f"{MAX_MATDIM:,} row limit on matrices. Use permsave() to save the replicate results to files on disk."
        )


def _level_text(level: float) -> str:
    return _fmt(level) if level == int(level) else _fmt(level, "%9.0g").replace(".", "p")


def _wire(run, acc, seacc, obsb, cmpb, cmpse, excl, aseobs, level, M, orow, done, ts, R, absp) -> np.ndarray:
    """Rewire the results tables and post the element-by-element permutation surfaces
    (the Stata command's ``wooldid_permwire``); returns the kernel."""
    o = run.o
    e = run.e
    names = [str(c) for c in e.matrices["b"].columns]
    kern = _kernel(acc, seacc if ts else None, obsb, cmpb, cmpse, excl, level, M, orow, absp,
                   bool(getattr(o, "current_syntax", False)))
    deg: List[str] = []
    off: List[str] = []
    tsmiss = 0
    k = 0
    for sg, tname, tab in _results_tables(e):
        analytic = tab.copy()
        vals = tab.to_numpy(dtype=np.float64).copy()
        for r in range(vals.shape[0]):
            if ts or not getattr(o, "current_syntax", False):
                vals[r, 2] = np.nan
            if kern[12, k] == 1:
                if ts:
                    vals[r, 2] = kern[1, k]
                vals[r, 3] = kern[2, k]
                vals[r, 4] = kern[6, k]
                vals[r, 5] = kern[7, k]
                if kern[5, k] == 0:
                    deg.append(names[k])
                if kern[9, k] == 1:
                    off.append(names[k])
            else:
                vals[r, 3:6] = np.nan
                if excl[k] == 0 and ts and (np.isnan(aseobs[k]) or aseobs[k] <= 0):
                    tsmiss += 1
            k += 1
        new = pd.DataFrame(vals, index=list(tab.index), columns=_rename_columns(tab.columns, getattr(o, "current_syntax", False), ts))
        if sg is None:
            e.matrix("perm_analytic_mainresults", analytic)
        elif _result_name_fits(o, f"perm_analytic_sgresults_{sg}"):
            e.matrix(f"perm_analytic_sgresults_{sg}", analytic)
        e.matrix(tname, new)
    if o.gteffects and "gteffects" in e.matrices:
        gt = e.matrices["gteffects"].copy()
        gt.iloc[:, 5:9] = np.nan
        e.matrix("gteffects", gt)
        e.scalar("perm_gt_blank", 1)
    _post_row(e, "perm_p", kern[2], "r3", names)
    e.matrix("perm_ci", kern[6:8], rows=["ll", "ul"], cols=names)
    _post_row(e, "perm_se_shift", kern[8], "r9", names)
    _post_row(e, "perm_sd", kern[5], "r6", names)
    _post_row(e, "perm_n", kern[0], "r1", names)
    e.matrix("perm_nullband", kern[10:12], rows=["lo", "hi"], cols=names)
    _post_row(e, "perm_p_lo", kern[13], "r14", names)
    _post_row(e, "perm_p_hi", kern[14], "r15", names)
    _post_row(e, "perm_p_se", kern[15], "r16", names)
    e.matrix("perm_p_ci", kern[16:18], rows=["lo", "hi"], cols=names)
    _post_row(e, "perm_comparator_b", cmpb, "y1", names)
    if ts:
        _post_row(e, "perm_comparator_se", cmpse, "r1", names)
    e.matrix("perm_kernel", kern, rows=KERNEL_ROWS, cols=names)
    _post_row(e, "perm_ase_obs", aseobs, "r1", names)
    if done <= MAX_MATDIM:
        keep = (~np.isnan(acc)).any(axis=1)
        if keep.any():
            e.matrix("permdist_b", acc[keep], cols=names)
            if ts:
                e.matrix("permdist_se", seacc[keep], cols=names)
    e.scalar("perm_level", level)
    e.scalar("perm_exact", 0 if np.isnan(M) else 1)
    e.macro("perm_offcentre", " ".join(off))
    if o.permanalyticse:
        e.scalar("perm_analyticse", 1)
    e.macro("perm_pconv", {1: "absolute", 3: "left", 4: "right"}.get(absp, "equaltailed"))
    e.scalar("perm_absp", 1 if absp == 1 else 0)
    method = o.permute.strip()
    clus = o.cluster.strip()
    where = f"cluster({clus})" if clus else "unclustered"
    if ts:
        header = (
            f"randomization inference on t-ratios (permtstat; permute({method}), {R} replications); se_analytic = the "
            f"analytic {where} standard error each t-ratio is formed with"
        )
    elif o.permanalyticse:
        header = (
            f"randomization inference (permute({method}), {R} replications); se_analytic = the analytic {where} "
            "standard error, shown for reference only"
        )
    else:
        header = (
            f"randomization inference (permute({method}), {R} replications); analytic standard errors not computed "
            "(permanalyticse restores them)"
        )
    e.macro("wdid_vcespec", header)
    hasv = "V" in e.matrices
    before = e.macros.get("wdid_vcvstate", "")
    e.macro("wdid_vcvstate", ("analytic-blocks" if before == "analytic-blocks" else "analytic-diagonal") if hasv else "absent")
    if not hasv:
        e.macro("vce", "")
        e.macro("vcetype", "")
    _post_row(e, "p", kern[2], "p", names)
    _post_row(e, "ci_l", kern[6], "ll", names)
    _post_row(e, "ci_u", kern[7], "ul", names)
    e.macro("wdid_fastnose", "")
    if tsmiss > 0:
        run.log.caution(
            f"Caution: {tsmiss} coefficient(s) have no valid analytic standard error, so permtstat inference cannot be "
            "used for these."
        )
    current = bool(getattr(o, "current_syntax", False))
    if deg and current:
        run.log.caution("Caution: the randomization distribution is degenerate for: " + " ".join(deg) + ".")
    elif deg:
        run.log.caution(
            "Caution: the permutation distribution is degenerate (every completed draw is equal) for: "
            + " ".join(deg) + "."
        )
    if off and current:
        run.log.caution(
            f"Caution: the randomization distribution is not centred at zero for: {' '.join(off)}; their shift "
            "intervals are left blank."
        )
    elif off:
        run.log.caution(
            f"Caution: the permutation distribution is not centred at zero (its central {_fmt(level)}% band excludes 0) "
            f"for: {' '.join(off)}; their shift intervals are left blank."
        )
    return kern


def _joint(run, acc, cmpb, excl, meta, names, level, M, orow, ts, absp) -> None:
    """The fixed-metric joint pre-trend, step-down, subgroup equality and adversarial
    tests, and the pairwise subgroup contrasts (the Stata command's ``wooldid_permjnt``)."""
    o = run.o
    e = run.e
    sgl = str(e.macros.get("wdid_sglist", "")).split()
    R = acc.shape[0]
    cautions: List[str] = []
    precaveat = any(m["sg"] is None and (m["eq"] == "pretreatment" or m["relyr"] < 0) for m in meta)
    e.scalar("perm_precaveat", 1 if precaveat else 0)

    def has_excl(cols: Sequence[int]) -> bool:
        return any(excl[k] != 0 for k in cols)

    def family(fam: str, sgtag: Optional[str]) -> List[int]:
        return [k for k, m in enumerate(meta) if m["eq"] == f"ES_{fam}" and m["sg"] == sgtag]

    def post_stack(name: str, cols: List[np.ndarray], obs: List[float], labels: List[str]) -> None:
        if cols:
            e.matrix(name, np.column_stack(cols), rows=[f"r{j + 1}" for j in range(R)], cols=labels)
            e.matrix(name + "obs", np.asarray(obs)[None, :], rows=["r1"], cols=labels)

    if o.jointtests and not getattr(o, "current_syntax", False):
        Wc: List[np.ndarray] = []
        Wo: List[float] = []
        Wn: List[str] = []
        for fam in ("att", "att_it", "ame", "ame_it"):
            ename = "joint_Choriz" if "ame" in fam else "joint_horiz"
            if fam in ("att_it", "ame_it"):
                ename += "_i"
            for sgtag in [None] + sgl:
                cols = [k for k in family(fam, sgtag) if meta[k]["relyr"] < 0]
                if len(cols) < 2 or has_excl(cols):
                    continue
                p, _, W, Wr = _quadform(acc, cmpb, cols, np.eye(len(cols)), M, orow)
                en = ename if sgtag is None else f"{ename}_s{sgtag}"
                if not np.isnan(p):
                    e.scalar(en, p)
                    Wc.append(Wr)
                    Wo.append(W)
                    Wn.append(en)
        post_stack("perm_jointW", Wc, Wo, Wn)

    if o.permstepdown:
        for fam in ("att", "att_it", "ame", "ame_it"):
            sname = "perm_Cstepdown" if "ame" in fam else "perm_stepdown"
            if fam in ("att_it", "ame_it"):
                sname += "_i"
            for sw in ("post", "pre"):
                sname2 = sname + "_pre" if sw == "pre" else sname
                for sgtag in [None] + sgl:
                    fk = family(fam, sgtag)
                    if sw == "post":
                        cols = [k for k in fk if meta[k]["relyr"] >= 0 and np.isfinite(meta[k]["relyr"])]
                    else:
                        cols = [k for k in fk if meta[k]["relyr"] < 0]
                    if len(cols) < 2 or has_excl(cols):
                        continue
                    SD = _stepdown(acc, cmpb, cols, M, orow)
                    if SD is None or SD.shape[0] < 4:
                        continue
                    en = sname2 if sgtag is None else f"{sname2}_s{sgtag}"
                    if _result_name_fits(o, en):
                        e.matrix(en, SD, rows=["t_obs", "p_raw", "p_singlestep", "p_stepdown"],
                                 cols=[names[k] for k in cols])

    if len(sgl) > 1:
        Wc, Wo, Wn = [], [], []
        for it in ("att", "att_it", "att_i", "att_itime", "ame", "ame_it", "ame_i", "ame_itime"):
            for pre in ("", "pre_"):
                eqwant = "main" if pre == "" else "pretreatment"
                cols: List[int] = []
                ok = True
                for sg in sgl:
                    found = None
                    for k, m in enumerate(meta):
                        if m["eq"] == eqwant and m["nm"] == it and m["sg"] == sg:
                            found = k
                    if found is None:
                        ok = False
                    else:
                        cols.append(found)
                p = np.nan
                if has_excl(cols):
                    ok = False
                name = f"joint_{pre}{it}_allsgssame"
                if ok:
                    mm = len(cols)
                    Cm = np.zeros((mm - 1, mm))
                    for j in range(mm - 1):
                        Cm[j, j] = 1
                        Cm[j, j + 1] = -1
                    p, _, W, Wr = _quadform(acc, cmpb, cols, Cm, M, orow)
                    if not np.isnan(p):
                        e.scalar(name, p)
                        Wc.append(Wr)
                        Wo.append(W)
                        Wn.append(name)
                if np.isnan(p) and name in e.scalars:
                    e.scalar(name, np.nan)
        post_stack("perm_sgW", Wc, Wo, Wn)

    if o.adversarial:
        alt = bool(o.altmethod_adversarial)
        esf = bool(o.esfixedbaseperiod)
        skip = str(e.macros.get("wdid_advsgskip", "")).split()
        Wc, Wo, Wn = [], [], []
        for fk in ("att", "att_it", "ame", "ame_it"):
            for sgtag in [None] + sgl:
                cols = [k for k in family(fk, sgtag) if np.isfinite(meta[k]["relyr"])]
                rels = [meta[k]["relyr"] for k in cols]
                if not cols:
                    continue
                if sgtag is not None and f"{fk}_s{sgtag}" in skip:
                    continue
                tail = "" if sgtag is None else f"_s{sgtag}"
                ename = f"adversarial_pval_{fk}{tail}"
                lname = f"adversarial_line_{fk}{tail}"
                if has_excl(cols):
                    if ename in e.scalars:
                        e.scalar(ename, np.nan)
                    e.matrices.pop(lname, None)
                    continue
                if esf:
                    p, _, W, Wr = _adversarial(acc, cmpb, cols, rels, o.esrelativeto, bool(o.timetrends), alt, M, orow)
                    if not np.isnan(p):
                        e.scalar(ename, p)
                        Wc.append(Wr)
                        Wo.append(W)
                        Wn.append(ename)
                        if lname not in e.matrices:
                            ln = _adversarial_line(cmpb, cols, rels, o.esrelativeto, bool(o.timetrends), esf, alt)
                            if not np.isnan(ln[0]):
                                e.matrix(lname, ln[None, :], rows=["y1"], cols=["slope", "intercept_rt0"])
                    else:
                        if ename in e.scalars:
                            e.scalar(ename, np.nan)
                        e.matrices.pop(lname, None)
                elif ename in e.scalars:
                    e.scalar(ename, np.nan)
        post_stack("perm_advW", Wc, Wo, Wn)
        e.scalar("perm_adv", 1)

    if "pwsgs" in e.matrices:
        pwdf = e.matrices["pwsgs"]
        pwa = pwdf.copy()
        pw = pwdf.to_numpy(dtype=np.float64).copy()
        prn = [str(x) for x in pwdf.index]
        pk = np.full((18, len(prn)), np.nan)
        unmapped = 0
        pwoff: List[str] = []
        nop = str(e.macros.get("wdid_sgnopre", "")).split()
        nopr = str(e.macros.get("wdid_sgnoprerow", "")).split()
        for rr, rn in enumerate(prn):
            eq, _, nm = rn.partition(":")
            ispre = "pre" in eq
            item = eq.replace("pre", "", 1).replace("_", "", 1) if ispre else eq
            eqwant = "pretreatment" if ispre else "main"
            ok = 0
            found = _PAIR_RE.match(nm)
            if found:
                sga, sgb = found.group(1), found.group(3)
                ka = kb = None
                for k, m in enumerate(meta):
                    if m["eq"] == eqwant and m["nm"] == item and m["sg"] == sga:
                        ka = k
                    if m["eq"] == eqwant and m["nm"] == item and m["sg"] == sgb:
                        kb = k
                if ka is not None and kb is not None:
                    if excl[ka] != 0 or excl[kb] != 0:
                        ok = 2
                elif ispre:
                    ok = 2
                    missing = ([sga] if ka is None else []) + ([sgb] if kb is None else [])
                    for s in missing:
                        nr = nopr[nop.index(s)] if (s in nop and nop.index(s) < len(nopr)) else ""
                        if not (nr == "all" or (nr == "ame" and item.startswith("ame"))):
                            ok = 0
                if ka is not None and kb is not None and ok == 0:
                    pk[:, rr] = _pairwise(acc, cmpb, ka, kb, pw[rr, 0], level, M, orow, absp,
                                          bool(getattr(o, "current_syntax", False)))
                    ok = 1
            if ts or not getattr(o, "current_syntax", False):
                pw[rr, 2] = np.nan
            if ok == 1 and pk[12, rr] == 1:
                pw[rr, 3] = pk[2, rr]
                pw[rr, 4] = pk[6, rr]
                pw[rr, 5] = pk[7, rr]
                if pk[9, rr] == 1:
                    pwoff.append(rn)
            else:
                pw[rr, 3:6] = np.nan
                if ok == 0:
                    unmapped += 1
        cols = _rename_columns(pwdf.columns, getattr(o, "current_syntax", False), ts)
        if level != 95:
            lt = _level_text(level)
            cols = [f"lb_{lt}ci" if c == "lb_95ci" else (f"ub_{lt}ci" if c == "ub_95ci" else c) for c in cols]
        e.matrix("perm_analytic_pwsgs", pwa)
        e.matrix("pwsgs", pd.DataFrame(pw, index=prn, columns=cols))
        e.matrix("perm_pwsgs_kernel", pk, rows=KERNEL_ROWS, cols=prn)
        if pwoff:
            allo = (str(e.macros.get("perm_offcentre", "")) + " " + " ".join(pwoff)).split()
            e.macro("perm_offcentre", " ".join(allo))
        if unmapped > 0:
            cautions.append(
                f"{unmapped} pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in "
                "wooldid, possibly related to the values used to identify subgroups"
            )
    for text in cautions:
        run.log.caution(f"Caution: {text}.")


def _cells_wire(run, cells: List[_Cells], done: int, level, M, orow, ts, absp) -> None:
    """Rewire the continuous-treatment plot matrices' cells (``wooldid_permcellsx``)."""
    e = run.e
    al, zc = _alpha(level)
    smp = bool(getattr(run.o, "current_syntax", False)) and np.isnan(M)
    nshort_all = 0
    nmin_all = np.nan
    for cell in cells:
        mat = e.matrices.get(cell.name)
        if mat is None or mat.shape[1] < 6:
            continue
        analytic = mat.copy()
        Mx = mat.to_numpy(dtype=np.float64).copy()
        where = {key: k for k, key in enumerate(cell.keys)}
        for i, key in enumerate(_cell_keys(mat)):
            Mx[i, 3] = np.nan
            Mx[i, 4] = np.nan
            Mx[i, 5] = np.nan
            k = where.get(key)
            if k is None:
                continue
            b = Mx[i, 0]
            if np.isnan(b):
                continue
            if not ts:
                s = cell.acc[:, k]
                sobs = cell.cmp[k]
                so = 1.0
            else:
                s = _studentized(cell.acc[:, k], cell.acc_se[:, k])
                so = cell.cmp_se[k]
                if np.isnan(so) or so <= 0 or np.isnan(cell.cmp[k]):
                    continue
                sobs = cell.cmp[k] / so
            exk = (not np.isnan(M)) and int(np.sum(~np.isnan(s))) == M
            memb = _member(s, sobs, M, orow)
            row = _tail(s, sobs, exk, memb, al, zc, absp, smp)
            if row[0] < done:
                nshort_all += 1
                if np.isnan(nmin_all) or row[0] < nmin_all:
                    nmin_all = row[0]
            if row[12] != 1:
                continue
            Mx[i, 3] = row[2]
            if row[9] == 1:
                continue
            Mx[i, 4] = b - row[4] * so
            Mx[i, 5] = b - row[3] * so
            if smp:
                Mx[i, 4] = _touch(Mx[i, 4], row[4], row[1])
                Mx[i, 5] = _touch(Mx[i, 5], row[3], row[1])
        if ts:
            # Mata's elementwise division: missing where the standard error is zero or missing
            with np.errstate(invalid="ignore", divide="ignore"):
                ratio = Mx[:, 0] / Mx[:, 1]
            Mx[:, 2] = np.where(np.isfinite(ratio), ratio, np.nan)
        else:
            Mx[:, 2] = np.nan
        e.matrix(cell.name, pd.DataFrame(Mx, index=list(mat.index), columns=list(mat.columns)))
        if _result_name_fits(run.o, f"perm_analytic_{cell.name}"):
            e.matrix(f"perm_analytic_{cell.name}", analytic)
        if _result_name_fits(run.o, f"permdist_{cell.name}"):
            e.matrix(f"permdist_{cell.name}", cell.acc, cols=cell.keys)
            e.matrix(f"permcmp_{cell.name}", cell.cmp[None, :], rows=["r1"], cols=cell.keys)
        if ts and _result_name_fits(run.o, f"permdistse_{cell.name}"):
            e.matrix(f"permdistse_{cell.name}", cell.acc_se, cols=cell.keys)
            e.matrix(f"permcmpse_{cell.name}", cell.cmp_se[None, :], rows=["r1"], cols=cell.keys)
    if nshort_all > 0 and getattr(run.o, "current_syntax", False):
        run.log.caution(
            f"Caution: {nshort_all} continuous-treatment plot cell(s) are based on fewer than the number of completed "
            f"rerandomizations (as few as {_fmt(nmin_all)})."
        )
    elif nshort_all > 0:
        run.log.caution(
            f"Caution: {nshort_all} continuous-treatment plot cell(s) are based on fewer than the number of completed "
            f"replicates (as few as {_fmt(nmin_all)})."
        )


def _save(run, acc, obsb, seacc, aseobs, A, design: _Design, seed: str, rng0: str) -> str:
    """``permsave()``: the replication draws, and each cluster's onset in each
    replication, written to ``<name>.dta`` in the working directory.  Returns the line
    the run prints about it."""
    o = run.o
    e = run.e
    fn = _save_stem(o.permsave)
    if "/" in fn or "\\" in fn or fn == "":
        _refuse(
            "Error: permsave() takes a plain file name (no directory part); the file is written to the current working "
            "directory."
        )
    current = getattr(o, "current_syntax", False)
    replace = bool(getattr(o, "risaverep", "")) if current else bool(o.replace)
    if os.path.exists(fn + ".dta") and not replace:
        if current:
            _refuse(
                f"Error: risave({fn}) - {fn}.dta already exists in the working directory; specify "
                f"risave({fn}, replace) to overwrite it.",
                rc=602,
            )
        _refuse(
            f"Error: permsave({fn}) - {fn}.dta already exists in the working directory; add the replace option to "
            "overwrite it.",
            rc=602,
        )
    names = [str(c) for c in e.matrices["b"].columns]
    R = acc.shape[0]
    cols: Dict[str, np.ndarray] = {"_rep": np.arange(R + 1, dtype=np.float64)}
    try:
        for k, nm in enumerate(names):
            key = strtoname(nm)
            if key in cols:
                raise ValueError(key)
            cols[key] = np.concatenate([[obsb[k]], acc[:, k]])
        if seacc is not None:
            for k, nm in enumerate(names):
                key = ("se_" + strtoname(nm))[:32]
                if key in cols:
                    raise ValueError(key)
                cols[key] = np.concatenate([[aseobs[k]], seacc[:, k]])
        if A is not None and A.shape == (design.clusvals.size, R):
            for c, cv in enumerate(design.clusvals):
                key = strtoname("onset_" + _fmt(cv, "%20.0g"))
                if key in cols:
                    continue
                cols[key] = np.concatenate([[design.ons[c]], A[c]])
        if design.cohort_draws is not None:
            for c, cv in enumerate(design.clusvals):
                key = strtoname("cohort_" + _fmt(cv, "%20.0g"))
                if key not in cols:
                    cols[key] = np.concatenate([[design.cohorts[c]], design.cohort_draws[c]])
        frame = pd.DataFrame(cols)
        existed = os.path.exists(fn + ".dta")
        if current:
            from ._bootstrap import _write_dta

            chars = [("_dta", "wooldid_rngstate", rng0), ("_dta", "wooldid_seed", seed),
                     ("_dta", "wooldid_engine", "randinf")]
            _write_dta(frame, fn + ".dta", {"_rep": "rerandomization (0 = observed estimates)"}, chars)
        else:
            frame.to_stata(
                fn + ".dta", write_index=False,
                variable_labels={"_rep": "permutation replication (0 = observed estimates)"},
            )
        # what Stata's save prints (the Stata command's risave() saves quietly)
        if not current:
            if not existed:
                run.log.note(f"(file {fn}.dta not found)")
            run.log.note(f"file {fn}.dta saved")
    except Exception as exc:  # a failed write is a caution, as in the Stata command
        rc = getattr(exc, "rc", 603)
        e.macro("perm_save_rc", str(rc))
        return f"Caution: permsave({fn}) could not save the file (rc={rc})."
    return (f"risave(): the randomization-inference draws were written to {fn}.dta." if current
            else f"permsave(): the permutation draws were written to {fn}.dta.")

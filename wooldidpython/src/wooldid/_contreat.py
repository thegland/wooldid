"""Continuous treatments: ``contreat()`` and the options that hang on it.

With a continuous treatment (a dose) the treated cells of the regression get, besides their
indicator, a dose slope: the cell term becomes ``i._i#i._t#i.targetflag##c.dose`` (with
``lattice()`` the slope is estimated piecewise, ``...##i.lattice##c.dose``; with
``contreatpoly(k)`` the dose enters as a polynomial).  The baseline effect of the dose
outside the treated cells is partialled out by ``contreatcontrols()`` through copies of the
dose (the "ringer" variables) that the marginal-effect calculations never move: absorbed
by default, explicit regressors under ``ccnoabsorb`` and on some poisson paths.
The pooled ``c.dose`` column should drop when it duplicates the dose controls.
The dose-term check flags a retained duplicate or a missing identifiable cell term.

The average marginal effect (ame) of the dose is the weighted average, over the treated
rows, of the derivative of the linear index with respect to the dose; under
``contreatelasticitytype(dyex)`` each row's derivative is multiplied by the row's dose.
Like every other effect it is a linear combination of the coefficients.

Entry points called by the pipeline
-----------------------------------
``setup(run)``
    Before the regression is assembled: option values, the dose-variation check (treated
    cells without dose variation are dropped), the lattice, the ringer copies, the model's
    term strings (``run.cell_term``, ``run.reg_head``, ``run.absorb_extra``) and the
    reference-pool screens. Small dose units can trigger an advisory on the observed fit.
``after_fit(run)``
    Right after the regression: the cell-containment screen (its refusal or caution).
``dose_drop(run)`` and ``dose_drop_say(run, found)``
    Check the fitted dose terms. An affected refit fails even when the observed
    fit would only receive a caution.
``dose_screens(run)``
    Inside the collinearity screens: the lattice within-piece refusal and the caution for a
    run whose every treated dose-slope term was dropped.
``effects(run)``
    After the binary effects: the ame rows, the ame event-study families, their joint
    pre-trend tests and the ``makecfxplots`` matrices.

What the subgroup code can use (set by ``effects``)
---------------------------------------------------
``run.D_ct``
    Sparse (n x K): row k is the derivative of observation k's linear index with respect to
    the dose (times the dose under ``dyex``), zero outside the estimation sample.  Set right
    after the regression (by ``after_fit``).  Use it exactly as ``run.D_tf`` is used:
    ``run.margin(run.D_ct, weights, mask)``, ``run.margin_over(run.D_ct, weights, mask,
    groups)``.
``run.amescrub``, ``run.amescrublo``, ``run.amevoid``
    The containment and void flags: under ``amescrub`` every reported ame quantity loses
    its columns from ``amescrublo`` (1-based; 2 keeps the estimate, 1 voids it too) to 6,
    the ame event-study covariance is withheld and the ame joint tests are not run.
``scrub(run, row)`` / ``scrub_rows(run, rows)``
    Apply that rule to a six-entry row or to a (rows x 6) block.
``ame_margin(run, weights, mask)``
    One scrubbed ame row.
``ame_joint(run, weights, extra_mask)``
    The ame pre-trend joint test (p-value), or ``None`` when it is not run.
``run.ct``
    The parsed options and constructed variables (``run.ct.latvar`` is the lattice
    variable's name in ``run.vars``, or ``None``).

For the resampling engines
--------------------------
A bootstrap replication that carries its draw as a weight (base weight times
multiplicity) and runs under ``latticeignoreweights`` should name the column holding the
multiplicity alone in the option override ``latticeweight``: the lattice quantiles of the
replication are then taken under that weight, as in the Stata command.
"""

from __future__ import annotations

from types import SimpleNamespace
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp

from ._errors import WooldidError
from ._fv import format_level, parse_terms
from ._prep import by_max, by_min, by_sum, group_codes, n_groups, tag_first

__all__ = [
    "setup",
    "after_fit",
    "dose_screens",
    "effects",
    "scrub",
    "scrub_rows",
    "ame_margin",
    "ame_joint",
    "LATTICE_TYPES",
    "CONTROL_TYPES",
]

CELL = "i._i#i._t#i.targetflag"
LATTICE_TYPES = (
    "all", "baseTreated", "baseTreatedPost", "baseTreatedPre", "baseTreatedRef",
    "byCohort", "byTime", "byCohortByTime", "byTreated", "byTreatedByTime", "byTtre", "byTtreByTime",
)
CONTROL_TYPES = ("byTreated", "byTtre", "byCohort", "byTime", "basic", "untreatedZero")
# relative tolerance of the reference-pool screens: a group's dose standard deviation at or
# below this fraction of the sample's counts as no variation
SCREEN_TOL = 1e-5


# ----------------------------------------------------------------------------------- options
def _parse_options(run) -> SimpleNamespace:
    """The values of the continuous-treatment options, with the command's refusals for
    malformed ones (the option checks normally catch them first)."""
    o = run.o
    st = SimpleNamespace()
    st.var = o.contreat
    # the name the dose has in the model's terms (an alias when the data column is named
    # like one of the model's own variables, such as _t or targetflag)
    st.term = run.user_name(o.contreat) if o.contreat else o.contreat
    st.cc = " ".join((o.contreatcontrols or "").split())
    st.poly = int(o.contreatpoly)
    st.etype = o.contreatelasticitytype or "dydx"
    words = (o.lattice or "").split()
    st.lattice_auto = len(words) == 2
    st.lattice_user = words[0] if len(words) == 1 else ""
    st.latticetype = ""
    st.latticenum_text = ""
    st.latticenum = 0
    if words and len(words) != 1:
        bad = (
            "Error: lattice incorrectly specified; lattice() requires a valid lattice type and an integer number "
            "of quantiles, or a pre-made lattice variable."
        )
        stop = "." if getattr(o, "current_syntax", False) else ""
        if len(words) >= 3:
            raise WooldidError(
                f"Error: lattice incorrectly specified; requires 2 arguments or a pre-made lattice variable{stop}",
                rc=198,
            )
        try:
            num = float(words[1])
        except ValueError:
            raise WooldidError(bad, rc=198) from None
        if not np.isfinite(num) or num != int(num):
            raise WooldidError(bad, rc=198)
        if num <= 1:
            raise WooldidError("Error: latticenum must be > 1.", rc=198)
        if words[0] not in LATTICE_TYPES:
            raise WooldidError(f"Error: {words[0]} is not a valid lattice type.", rc=198)
        st.latticetype = words[0]
        st.latticenum_text = words[1]
        st.latticenum = int(num)
    for word in st.cc.split():
        if word not in CONTROL_TYPES:
            raise WooldidError(f"Error: {word} is not a valid continuous treatment control type.", rc=198)
    if "untreatedZero" in st.cc and len(st.cc.split()) > 1:
        stop = "." if getattr(o, "current_syntax", False) else ""
        raise WooldidError(f"Error: untreatedZero cannot be paired with other control types{stop}", rc=198)
    if not st.cc:
        raise WooldidError(
            "Error: contreatcontrols type not specified; you must specify this - substantive judgement is required.",
            rc=198,
        )
    st.uz = st.cc == "untreatedZero"
    st.ndrop = 0
    st.latvar: Optional[str] = None
    st.cfx_names: List[str] = []
    st.cfx_mats: Dict[str, tuple] = {}
    st.cfx_titles: List[Tuple[str, str]] = []
    st.cfx_xtitle = ""
    st.cfx = _parse_cfx_types(run) if o.makecfxplots else None
    return st


def _parse_cfx_types(run) -> SimpleNamespace:
    """``cfxplottypes()``: whether the post and pre plots are made, and the relative periods
    asked for (kept as typed, a leading + removed, duplicates dropped)."""
    o = run.o
    esf = bool(o.esfixedbaseperiod)
    cases = SimpleNamespace(post=False, pre=False, relyr=[])
    tokens = (o.cfxplottypes or "").split() or ["post"]
    for item in tokens:
        if item == "post":
            cases.post = True
            continue
        if item == "pre":
            if esf or o.esprelength > 0:
                cases.pre = True
            continue
        try:
            value = float(item)
        except ValueError:
            raise WooldidError(
                f"Error: cfxplottypes() contains an unrecognized type: {item}\n"
                "Valid cfxplottypes() entries are post, pre, and/or integers specifying relative time periods.",
                rc=198,
            ) from None
        if item.startswith("+"):
            item = item[1:]
        if not np.isfinite(value) or value != int(value):
            raise WooldidError(
                f"Error: cfxplottypes() contains a missing or non-integer type: {item}\n"
                "Valid cfxplottypes() entries are post, pre, and/or integers specifying relative time periods.",
                rc=198,
            )
        if not esf or value != o.esrelativeto:
            if value >= 0 and (value <= o.espostlength or esf):
                cases.relyr.append(item)
            if value < 0 and (abs(value) <= o.esprelength or esf):
                cases.relyr.append(item)
    seen = []
    for item in cases.relyr:
        if item not in seen:
            seen.append(item)
    cases.relyr = seen
    return cases


# ------------------------------------------------------------------------------------ setup
def setup(run) -> None:
    """Prepare the continuous treatment before the regression is assembled.

    In the order of the Stata command: the dose-cell check (wooldid_dosecells), the
    lattice, under ``contreatcontrols(untreatedZero)`` its internal copy
    (wooldid_latuz), in a replication the lattice piece rules (wooldid_dosepieces),
    the model's terms, the subgroups the dose drops left without a treated
    post-treatment row (wooldid_sgleft), then the reference-pool screens.
    """
    o = run.o
    st = _parse_options(run)
    run.ct = st
    run.amescrub = False
    run.amescrublo = 2
    run.amevoid = False
    current = bool(getattr(o, "current_syntax", False))
    if current:
        _dose_cells_current(run, st)
        if not run.repmode:
            # Compare on the dose scale so a high power cannot underflow.
            peak = np.max(np.abs(run.var(st.var)[run.ifvar]), initial=0.0)
            if 0 < peak <= 10.0 ** (-6.0 / st.poly):
                run.log.caution(
                    f"Caution: the continuous treatment variable {st.var} or its powers have very small values "
                    "in the current units. This can make estimates and standard errors unreliable. "
                    f"Consider rescaling {st.var} to larger numerical values before estimation."
                )
    elif not st.uz:
        _dose_cells(run, st)
    _build_lattice(run, st)
    if current and st.latvar:
        if st.uz:
            _lattice_untreated_copy(run, st)
        if run.repmode:
            _dose_pieces(run, st)
    _build_terms(run, st)
    if current and o.subgroups and not run.repmode:
        from ._subgroups import subgroups_left

        subgroups_left(run)
    if current:
        # the progress line and the many-cohort-levels caution come before the reference screens
        run.fit_preamble()
    if "byCohort" in st.cc:
        _screen_bycohort(run, st)
    _screen_reference_pool(run, st)
    run.post_hooks.append(_post)


def _dose_cells_current(run, st) -> None:
    """wooldid_dosecells: drop the treated cohort-period cells that identify no dose slope.

    A cell is a candidate when its dose takes one nonzero value (not under
    ``untreatedZero``, where wooldid_ccscreen owns that case) or when it lies after
    onset and its dose is zero throughout.  Under ``untreatedZero`` such a zero cell is
    refused on the observed run unless ``safety(off)``.  Nothing is dropped when no cell
    after onset varies; a constant nonzero cell before onset is dropped only when some
    cell before onset varies.  The count is posted as ``e(contreat_ndropcells)``, and the
    drop is announced on the observed run unless ``safety(off)``.
    """
    x = run.var(st.var)
    nonzero_rule = not st.uz
    with np.errstate(invalid="ignore"):
        cell = run.ifvar & (run.targetflag == 1)
        dmin = by_min(x, [run._i, run._t], cell)
        dmax = by_max(x, [run._i, run._t], cell)
        post = run.t >= run.ttre
        zero = cell & (dmin == 0) & (dmax == 0) & post
        if st.uz:
            if not zero.any():
                return
            if not run.repmode and run.safetyinput != "off":
                raise WooldidError(
                    "Error: treated cohort-period cell contains all zero values for continuous treatment "
                    "variable; specify safety(off) to ignore this.",
                    rc=322,
                )
        const = cell & (dmin == dmax) & (dmin != 0) & ~np.isnan(dmin) & nonzero_rule
        if not np.any(const | zero):
            return
        varying = cell & (dmax > dmin)
        if not np.any(varying & post):
            return
        pre_varies = bool(np.any(varying & (run.t < run.ttre)))
    drop = (const & (post | pre_varies)) | zero
    ncells = n_groups([run._i, run._t], drop)
    if ncells == 0:
        return
    run.ifvar = run.ifvar & ~drop
    st.ndrop = ncells
    run.contreat_ndropcells = ncells
    if not run.repmode and run.safetyinput != "off":
        run.log.caution(
            f"Caution: estimability checks found {ncells} treated cohort-period cell(s) with no within-cell "
            f"variation in {st.var}, causing them to be dropped."
        )


def _lattice_untreated_copy(run, st) -> None:
    """wooldid_latuz: under ``contreatcontrols(untreatedZero)`` the lattice enters only
    through the treated pieces (cell#level, no lattice main effect), so a row outside the
    treated cells at a level other than the lowest carries a live column that the effects
    never switch.  The regression, the effects and the plots then read a copy of the
    lattice on which every in-sample row outside the treated cells sits at the lowest
    in-sample level; treated rows keep their levels.  Without such a row nothing changes.
    """
    lat = np.asarray(run.vars[st.latvar], dtype=np.float64)
    samp = run.ifvar
    with np.errstate(invalid="ignore"):
        vals = lat[samp & ~np.isnan(lat)]
        if vals.size == 0:
            return
        lmin = float(np.min(vals))
        outside = samp & (run.targetflag == 0)
        if not np.any(outside & (lat != lmin)):
            return
    run.vars["_ct_latuz"] = np.where(outside, lmin, lat)
    st.latvar = "_ct_latuz"


def _dose_pieces(run, st) -> None:
    """wooldid_dosepieces: inside a replication, drop the rows of the treated
    cohort-period-by-lattice-bin pieces the observed run would refuse.

    A piece whose rows hold a single dose value in a cell whose dose varies (under
    ``untreatedZero``: a single nonzero value whatever the cell holds), or, under
    ``contreatpoly(p)`` with p >= 2, 2 to p distinct values, cannot fit its own dose
    function and would take another bin's; its rows leave the replication's sample.
    The rules are read on the rows estimation can use, all at once, before the drop.
    """
    x = run.var(st.var)
    lat = run.vars[st.latvar]
    with np.errstate(invalid="ignore"):
        rows = run.ifvar & (run.targetflag == 1)
        keys = [run._i, run._t, lat]
        plo = by_min(x, keys, rows)
        phi = by_max(x, keys, rows)
        clo = by_min(x, [run._i, run._t], rows)
        chi = by_max(x, [run._i, run._t], rows)
        borrows = (clo < chi) | (plo != 0) if st.uz else clo < chi
        flag = rows & (plo == phi) & ~np.isnan(plo) & borrows
        if st.poly >= 2:
            first = tag_first([run._i, run._t, lat, x], rows)
            nvals = by_sum(first.astype(np.float64), keys, rows)
            flag |= rows & (nvals >= 2) & (nvals <= st.poly)
    if flag.any():
        run.ifvar = run.ifvar & ~flag


def _dose_cells(run, st) -> None:
    """Drop treated cohort-period cells whose dose takes a single nonzero value.

    Such a cell has no identified dose slope.  A cell whose dose is zero throughout is kept
    (its slope column is a structural zero).  Nothing is dropped when no post-onset cell
    varies, and pre-onset cells are kept when no pre-onset cell varies.
    """
    x = run.var(st.var)
    with np.errstate(invalid="ignore"):
        cell = run.ifvar & (run.targetflag == 1)
        dmin = by_min(x, [run._i, run._t], cell)
        dmax = by_max(x, [run._i, run._t], cell)
        const = cell & (dmin == dmax) & (dmin != 0)
        if not const.any():
            return
        varying = cell & (dmax > dmin)
        post = run.t >= run.ttre
        if not np.any(varying & post):
            return
        pre_varies = bool(np.any(varying & (run.t < run.ttre)))
    drop = const & (post | pre_varies)
    ncells = n_groups([run._i, run._t], drop)
    if ncells == 0:
        return
    run.ifvar = run.ifvar & ~drop
    st.ndrop = ncells
    if not run.repmode and run.safetyinput != "off":
        run.log.caution(
            f"Caution: estimability checks found {ncells} treated cohort-period cell(s) with no within-cell "
            f"variation in {st.var}, causing them to be dropped."
        )


# ---------------------------------------------------------------------------------- lattice
def _pctile(x: np.ndarray, w: Optional[np.ndarray], k: int, native: bool = False) -> np.ndarray:
    """The k-1 cut points of ``k`` quantiles, by the definition of Stata's ``_pctile``.

    With cumulative weights W(i) of the sorted values and P = W * j / k for the j-th cut,
    the cut is the average of x(i) and x(i+1) when W(i) equals P, and otherwise the first
    x(i) whose W(i) exceeds P.  With ``native`` a weighted W(i) within 1e-7 of the total
    weight of P counts as equal to it, as in official ``_pctile``
    (:func:`wooldid._summarystats.native_percentile`).
    """
    order = np.argsort(x, kind="mergesort")
    xs = x[order]
    n = xs.size
    if native:
        from ._summarystats import native_percentile

        ws = None if w is None else w[order]
        return np.array([native_percentile(xs, ws, float(j), float(k)) for j in range(1, k)], dtype=np.float64)
    cw = np.arange(1, n + 1, dtype=np.float64) if w is None else np.cumsum(w[order])
    total = cw[-1]
    cuts = np.empty(k - 1)
    for j in range(1, k):
        target = total * j / k
        pos = int(np.searchsorted(cw, target, side="left"))
        pos = min(pos, n - 1)
        if cw[pos] == target and pos + 1 < n:
            cuts[j - 1] = (xs[pos] + xs[pos + 1]) / 2.0
        else:
            cuts[j - 1] = xs[pos]
    return cuts


def _xtile(
    x: np.ndarray, w: Optional[np.ndarray], mask: np.ndarray, k: int, by: Sequence[np.ndarray], native: bool = False
) -> np.ndarray:
    """``xtile`` categories 1..k of ``x`` over the rows of ``mask``, within the groups of
    ``by`` (missing outside the mask): 1 plus the number of cut points below the value."""
    out = np.full(x.shape[0], np.nan)
    if not mask.any():
        return out
    if by:
        codes, ng = group_codes(by, mask)
    else:
        codes, ng = np.where(mask, 0, -1), 1
    for g in range(ng):
        rows = np.nonzero(codes == g)[0]
        cuts = _pctile(x[rows], None if w is None else w[rows], k, native)
        out[rows] = 1.0 + np.sum(x[rows][:, None] > cuts[None, :], axis=1)
    return out


def _build_lattice(run, st) -> None:
    """The lattice variable: the user's, or quantile bins of the dose."""
    o = run.o
    if not o.lattice:
        return
    if not st.lattice_auto:
        st.latvar = run.user_name(st.lattice_user)
        return
    x = run.var(st.var)
    w = run.w if (run.has_weights and not o.latticeignoreweights) else None
    rep_weight = getattr(o, "latticeweight", "")
    if o.latticeignoreweights and run.repmode and rep_weight:
        # a resampling replication that carries its draw as a weight: only the base weight is
        # ignored, the bins are the quantiles of the resample
        w = run.var(rep_weight)
    m = run.ifvar
    lt = st.latticetype
    k = st.latticenum
    native = bool(getattr(o, "current_syntax", False))
    ttre_known = ~np.isnan(run.ttre)
    with np.errstate(invalid="ignore"):
        if lt.startswith("base"):
            cond = {
                "baseTreated": ttre_known,
                "baseTreatedPost": (run.t >= run.ttre) & ttre_known,
                "baseTreatedPre": (run.t < run.ttre) & ttre_known,
                "baseTreatedRef": (run.t < run.ttre) & ttre_known & (run._t == 0),
            }[lt]
            rows = m & cond
            if not rows.any():
                raise WooldidError("no observations", rc=2000)
            cuts = _pctile(x[rows], None if w is None else w[rows], k, native)
            # a missing dose is larger than every cut, as in Stata
            xx = np.where(np.isnan(x), np.inf, x)
            lat = 1.0 + np.sum(xx[:, None] > cuts[None, :], axis=1)
        else:
            if lt == "all":
                by: List[np.ndarray] = []
            elif lt == "byCohort":
                by = [run.i]
            elif lt == "byTime":
                by = [run.t]
            elif lt == "byCohortByTime":
                by = [run.i, run.t]
            elif lt == "byTreated":
                by = [ttre_known.astype(float)]
            elif lt == "byTreatedByTime":
                by = [ttre_known.astype(float), run.t]
            elif lt == "byTtre":
                by = [_modified_ttre(run)]
            else:  # byTtreByTime
                by = [_modified_ttre(run), run.t]
            lat = _xtile(x, w, m, k, by, native)
    lat = np.where(m & np.isnan(lat), 0.0, lat)
    run.vars["_ct_lat"] = lat
    st.latvar = "_ct_lat"


def _modified_ttre(run) -> np.ndarray:
    """The onset, with the never-treated rows set to the first period observed."""
    return np.where(np.isnan(run.ttre), run.minyear, run.ttre)


# ------------------------------------------------------------------------------------ terms
def _build_terms(run, st) -> None:
    """The cell term with its dose injection, the dose controls (ringer terms) and where
    they go: absorbed, or explicit regressors placed first."""
    o = run.o
    ct = st.term
    lat = st.latvar
    p2 = f"##i.{lat}" if lat else ""
    p1 = f"#i.{lat}" if lat else ""

    x = run.var(st.var)
    ringers = ["_ct_r1"]
    run.vars["_ct_r1"] = np.array(x, dtype=np.float64)
    for k in range(2, st.poly + 1):
        run.vars[f"_ct_r{k}"] = x ** k
        ringers.append(f"_ct_r{k}")
    ringerpoly = "c.(" + " ".join(ringers) + ")"
    polypart = f"c.{ct}" + f"##c.{ct}" * (st.poly - 1)
    inj = f"{p2}##{polypart}"
    ringerinj = f"{p1}#{ringerpoly}"

    inserter = fe = absorbed = ""
    null_made = False
    counted: Dict[str, Dict[str, np.ndarray]] = {}
    cc = st.cc
    ltype = st.latticetype
    if cc:
        ev = mt = None
        if "byTreated" in cc:
            if "byTreated" not in ltype:
                ev = "_ct_ev"
                run.vars[ev] = np.isnan(run.ttre).astype(float)
            else:
                ev = "_ct_evl"
                run.vars[ev] = (~np.isnan(run.ttre)).astype(float)
        if "byTtre" in cc:
            mt = "_ct_mt"
            run.vars[mt] = _modified_ttre(run)
        head = headabs = tail = ""
        # an absorbed by-group term is counted on the dose standardised inside its groups
        # (see _standardised_ringers), except byTreated and byTtre when the onset is not
        # constant within i: the group constants are then not in the model, and the Stata
        # command keeps the raw powers there
        onset_varies = False
        if not lat and run.safetyinput == "off" and ("byTreated" in cc or "byTtre" in cc):
            onset = np.where(np.isnan(run.ttre), -np.finfo(float).max, run.ttre)
            onset_varies = bool(np.any(run.ifvar & (by_min(onset, [run.i], run.ifvar) != by_max(onset, [run.i], run.ifvar))))
        if "basic" in cc or o.poisson:
            run.vars["_ct_null"] = np.ones(run.n)
            null_made = True
            head = f"i._ct_null##{ringerpoly}"
            headabs = head
            if lat:
                head += f" i.{lat}##{ringerpoly}"
                headabs = f"i.{lat}##{ringerpoly}"
        for word, var in (
            ("byTreated", ev),
            ("byTtre", mt),
            ("byCohort", run.user_name(run.names["i"])),
            ("byTime", run.user_name(run.names["t"])),
        ):
            if word in cc:
                tail += f" i.{var}{ringerinj}"
                if lat:
                    tail += f" i.{var}{p2}"
                if not (onset_varies and word in ("byTreated", "byTtre")):
                    counted[f"i.{var}{ringerinj}"] = _standardised_ringers(run, st, var, ringers)
        fe = f"{head} {tail}"
        if tail.strip():
            headabs = ""
        absorbed = f"{headabs} {tail}"
        if st.uz:
            # each dose degree gets its own cell-interacted term, spelled with a single #, so
            # that no pooled dose column is created
            uzdeg = f"c.{ct}"
            inj = f"{p1}#{uzdeg}"
            for _ in range(2, st.poly + 1):
                uzdeg += f"#c.{ct}"
                inj += f" {CELL}{p1}#{uzdeg}"
            inj += f" {CELL}{p1}"
            inserter = fe = absorbed = ""
    if o.ccnoabsorb:
        inserter, fe, absorbed = fe, "", ""
    ccc_explicit = False
    if o.poisson and null_made and _norm(absorbed) == _norm(f"i._ct_null##{ringerpoly}"):
        # ppmlhdfe fails on the one-level pooled set inside absorb(): it goes in explicitly,
        # and the absorbed cell slopes of ccc_absorb() go in with it, right behind it
        inserter, fe, absorbed = f"{fe}", "", ""
        ccc_explicit = bool(o.ccc_absorb)
    if o.poisson and "c.(" in absorbed and _ppml_multislope(absorbed):
        # an absorbed factor with two or more dose slopes defeats ppmlhdfe's solver: the
        # whole dose-control set goes in explicitly
        inserter, fe, absorbed = fe, "", ""

    run.cell_term = CELL + inj
    st.inserter = _norm(inserter)
    st.absorbed = _norm(absorbed)
    # the full dose-control set; when it is absorbed, the poisson fallback refit enters it
    # as explicit regressors
    st.fe = _norm(fe)
    if st.inserter:
        run.reg_head.append(st.inserter)
    if ccc_explicit:
        # read by the coarse-controls step, which places the ccc_absorb() slopes here
        run.ccc_absorb_explicit_at = len(run.reg_head)
    if st.absorbed:
        run.absorb_extra.extend(_absorb_spelling(run, st.absorbed, counted))


def _norm(text: str) -> str:
    return " ".join(text.split())


def _tokens(text: str) -> List[str]:
    """Whitespace-separated tokens, a parenthesised group kept whole."""
    out: List[str] = []
    depth = 0
    cur = ""
    for ch in text:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch.isspace() and depth == 0:
            if cur:
                out.append(cur)
            cur = ""
            continue
        cur += ch
    if cur:
        out.append(cur)
    return out


def _ppml_multislope(text: str) -> bool:
    """Whether an absorbed term carries two or more slopes on a factor (``i.f#...c.(a b)``)."""
    for tok in _tokens(text):
        pos = tok.find("c.(")
        if pos <= 2:
            continue
        inside = tok[pos + 3 : -1]
        head = tok[:pos]
        if len(inside.split()) >= 2 and head.startswith("i.") and "#" in head:
            return True
    return False


def _standardised_ringers(run, st, var: str, ringers: Sequence[str]) -> Dict[str, np.ndarray]:
    """The columns the degrees-of-freedom count reads for the dose slopes of the absorbed
    term on ``var`` (and the lattice): the dose standardised inside each of the term's
    groups, one column per power, keyed by the raw power's name.

    The Stata command hands ``reghdfe`` these columns in place of the raw powers.  With the
    group constants they span the same space, so the fit is the same and the absorber here
    solves it on the raw powers, but ``reghdfe`` counts a slope where the column it is
    handed is not zero in a group.  That count differs from the raw powers' in three cases:
    a group whose dose takes two values of equal weight (the standardised square is zero
    there, and the square adds nothing to the fit in that group); a dose of very small
    magnitude (a raw power falls under the zero threshold, a standardised one does not);
    and a group whose dose is zero on every row the fit keeps but not on every row of the
    sample (the columns are built before singletons and separated rows are dropped, so
    its standardised dose is a nonzero constant and its slopes are counted, though they
    are not identified).  Variation is assessed within each group.  For a flat group
    the Stata command's sample-wide cutoff decides whether to count a nonzero constant.
    """
    from ._hdfe import level_standardised

    m = run.ifvar
    keys = [np.asarray(run.vars[var], dtype=np.float64)]
    if st.latvar:
        keys.append(np.asarray(run.vars[st.latvar], dtype=np.float64))
    codes, _ = group_codes(keys, m)
    x = np.asarray(run.vars[ringers[0]], dtype=np.float64)[m]
    cutoff = 1e-5 * float(np.std(x, ddof=1)) if x.size > 1 else 0.0
    if not np.isfinite(cutoff):
        cutoff = 0.0
    z = level_standardised(x, codes[m], np.asarray(run.w, dtype=np.float64)[m], len(ringers), cutoff)
    out: Dict[str, np.ndarray] = {}
    for k, name in enumerate(ringers):
        col = np.full(run.n, np.nan)
        col[m] = z[:, k]
        out[name] = col
    return out


def _absorb_spelling(run, text: str, counted: Optional[Dict[str, Dict[str, np.ndarray]]] = None) -> List[str]:
    """Translate absorbed terms as ``reghdfe`` reads them into the spelling the absorber
    takes.

    ``reghdfe`` reads each term on its own: the factor variables of its expansion form one
    grouping, which gets intercepts when some part of the expansion has no continuous
    variable, and the continuous variables are slopes on that grouping (``i.f##c.(a b)`` is
    intercepts and two slopes, ``i.f#i.g#c.a`` slopes only, ``i.f##i.g`` intercepts of
    ``f#g``).  Each term is a separate absorbed set, so a term whose grouping is already
    absorbed (``i.coh#c.r`` beside ``i.coh``) is given copies of its variables to keep
    the two sets apart.  A term with both intercepts and slopes is recorded in
    ``run.absorb_joined``: ``reghdfe`` counts it as one entry.  ``counted`` gives, for a
    term of ``text``, the columns its slopes are counted on; they are recorded in
    ``run.absorb_counts`` under the spelled grouping.
    """
    o = run.o
    base = f"i.{run.user_name(run.names['i'])} i.{run.user_name(run.names['t'])} {run.user_term(o.fe or '')}"
    taken = set()
    for term in parse_terms(base, default_kind="i"):
        cats = tuple(f.var for f in term.factors if f.kind == "i")
        if not cats:
            cats = tuple(f.var for f in term.factors)
        taken.add(cats)
    out: List[str] = []
    copies = 0
    for tok in _tokens(text):
        ivars: List[str] = []
        cvars: List[str] = []
        intercept = False
        for term in parse_terms(tok):
            cats = [f.var for f in term.factors if f.kind == "i"]
            if not cats:
                continue
            conts = [f.var for f in term.factors if f.kind == "c"]
            for v in cats:
                if v not in ivars:
                    ivars.append(v)
            cvars += conts
            if not conts:
                intercept = True
        key = tuple(ivars)
        if key in taken:
            copies += 1
            renamed = []
            for v in ivars:
                name = f"_ct_a{copies}_{v}"
                run.vars[name] = np.asarray(run.vars[v], dtype=np.float64)
                renamed.append(name)
            ivars = renamed
            key = tuple(ivars)
        taken.add(key)
        if counted and tok in counted:
            for cv in cvars:
                run.absorb_counts[(frozenset(ivars), cv)] = counted[tok][cv]
        group = "#".join(f"i.{v}" for v in ivars)
        if intercept:
            out.append(group)
            if cvars:
                # reghdfe reads i.g##c.(x ...) as one entry of intercepts and slopes
                run.absorb_joined.append("#".join(ivars))
        for cv in cvars:
            out.append(f"{group}#c.{cv}")
    return out


# ---------------------------------------------------------------------------------- screens
def _group_sd(x: np.ndarray, keys: Sequence[np.ndarray], mask: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Per-group sample standard deviation and count over ``mask`` (nan outside; the
    standard deviation of a one-row group is missing)."""
    cnt = by_sum(np.where(mask, 1.0, 0.0), keys, mask)
    tot = by_sum(x, keys, mask)
    mean = tot / cnt
    dev = np.where(mask, x - mean, np.nan)
    ss = by_sum(dev * dev, keys, mask)
    with np.errstate(divide="ignore", invalid="ignore"):
        sd = np.sqrt(ss / (cnt - 1.0))
    sd = np.where(cnt >= 2, sd, np.nan)
    return sd, cnt


def _sample_sd(v: np.ndarray) -> float:
    v = v[~np.isnan(v)]
    if v.size < 2:
        return np.nan
    return float(np.std(v, ddof=1))


def _screen_bycohort(run, st) -> None:
    """``contreatcontrols(byCohort)``: every treated cohort needs dose variation among its
    reference rows, or its baseline dose slope is not identified."""
    x = run.var(st.var)
    samp = run.ifvar
    treated = ~np.isnan(run.ttre) & samp
    ref = treated & (run._t == 0)
    has_ref = by_max(ref.astype(float), [run.i], treated)
    sd, cnt = _group_sd(x, [run.i], ref)
    sample = x[samp]
    total = _sample_sd(sample)
    if not (total > 0):
        total = 0.0
    # Summing the same decimal repeatedly can give both the cohort and
    # sample SDs a small positive value. Equal endpoints prove that no
    # treated cohort can have variation, regardless of those roundoff errors.
    constant = sample.size > 0 and sample.min() == sample.max()
    with np.errstate(invalid="ignore"):
        bad = np.any(treated & (has_ref == 0)) or np.any(
            ref & (constant | (cnt < 2) | np.isnan(sd) | (sd <= SCREEN_TOL * total))
        )
    if bad:
        raise WooldidError(
            f"Error: the continuous treatment variable {st.var} has no variation in the reference period for at least "
            "one treated cohort, or possibly in the control group. This specification is unidentified.",
            rc=459,
        )


def _screen_reference_pool(run, st) -> None:
    """Every ``contreatcontrols()`` type fits a baseline dose slope per group, identified only
    by dose variation among that group's reference rows; refuse a group without it."""
    if not st.cc:
        return
    x = run.var(st.var)
    samp = run.ifvar
    total = None
    ref = samp & (run._t == 0)
    for typ in ("basic", "byTreated", "byTtre", "byTime"):
        if typ not in st.cc:
            continue
        if total is None:
            total = _sample_sd(x[samp])
            if not (total > 0):
                return
        key = {
            "basic": np.ones(run.n),
            "byTreated": np.isnan(run.ttre).astype(float),
            "byTtre": run.ttre,
            "byTime": run.t,
        }[typ]
        sd, cnt = _group_sd(x, [key], ref)
        with np.errstate(invalid="ignore"):
            bad = ref & ((cnt < 2) | np.isnan(sd) | (sd <= SCREEN_TOL * total))
        if not bad.any():
            continue
        text = {
            "basic": (
                f"Error: the continuous treatment variable {st.var} has no usable variation in the reference period or "
                "in the control group, scuppering identification of treatment effects."
            ),
            "byTreated": (
                f"Error: the continuous treatment variable {st.var} has no usable variation in the reference period for "
                "either the treatment group or the control group. The specification is thus unidentified."
            ),
            "byTtre": (
                f"Error: the continuous treatment variable {st.var} has no usable variation in the reference period for "
                "at least one treatment onset group (or for the control group). The specification is thus unidentified."
            ),
            "byTime": (
                f"Error: the continuous treatment variable {st.var} has no usable variation in the control group for at "
                "least one period, or possibly in the reference period. This specification is not identified."
            ),
        }[typ]
        raise WooldidError(text, rc=459)


def after_fit(run) -> None:
    """The cell-containment screen: with a clustered variance, a treated cell of two or more
    rows lying in a single cluster leaves the ame standard errors without the within-cell
    dose variation they need.  The run is refused (default safety, no resampling) or the ame
    inference is withheld."""
    o = run.o
    st = run.ct
    st.ncontained = 0
    # available from here on to every stage that reads the dose effect
    run.D_ct = _derivative(run, st)
    if o.impvalues or run.fast or not o.cluster:
        return
    with np.errstate(invalid="ignore"):
        cells = run.esamp & (run.targetflag == 1)
    if not cells.any():
        return
    rows = by_sum(np.where(cells, 1.0, 0.0), [run._i, run._t], cells)
    fire = 0
    for cname in o.cluster.split():
        cv = run.var(cname)
        first = tag_first([run._i, run._t, cv], cells)
        nclus = by_sum(first.astype(float), [run._i, run._t], cells)
        contained = cells & (nclus == 1) & (rows >= 2)
        n = n_groups([run._i, run._t], contained)
        if n > 0:
            fire = n
            break
    if not fire:
        return
    run.amescrub = True
    st.ncontained = fire
    printed = False
    if not run.repmode:
        if getattr(o, "current_syntax", False):
            text = (
                f"{fire} treated i-t cell(s) lie completely within a single cluster, probably preventing valid "
                "analytic estimation of SEs for AME estimates."
            )
        else:
            text = (
                f"{fire} treated i-t cell(s) lie completely within a single cluster, probably preventing valid "
                "analytic estimation of SEs for AME estimates (and with some adverse implications for the ATTs as "
                "well). Consider switching to use of bootstrap SEs, IM p-values, or randomization inference if finer "
                "clustering levels are non-viable."
            )
        if run.safetyinput != "off" and not (o.bootstrap or o.permute):
            raise WooldidError(f"Error: {text} Specify safety(off) to proceed anyway.", rc=459)
        if not o.bootstrap or getattr(o, "boottstat", False):
            run.log.caution(f"Caution: {text}")
            printed = True
    run.containment_noted = printed or run.repmode


def dose_screens(run) -> None:
    """The dose-slope screens that read which terms the regression dropped: the lattice
    within-piece refusal and the caution (and voiding of the ame) when every treated
    dose-slope term was dropped."""
    o = run.o
    st = run.ct
    if not run.omitted.any():
        return
    if getattr(o, "current_syntax", False):
        _dose_screens_current(run, st)
        return
    x = run.var(st.var)
    if o.lattice and st.latvar and not st.uz and not run.repmode:
        lat = run.vars[st.latvar]
        with np.errstate(invalid="ignore"):
            rows = run.esamp & run.ifvar & (run.targetflag == 1) & (run.w > 0)
        lo = by_min(x, [run._i, run._t, lat], rows)
        hi = by_max(x, [run._i, run._t, lat], rows)
        with np.errstate(invalid="ignore"):
            flat = rows & (lo == hi) & (hi != 0)
        pieces = np.nonzero(tag_first([run._i, run._t, lat], flat))[0]
        if pieces.size:
            live = set()
            for block, k, ci, ct in run._cell_columns():
                if st.term in block.cont and not run.omitted[block.offset + k]:
                    live.add((ci, ct))
            count = sum(1 for r in pieces if (float(run._i[r]), float(run._t[r])) in live)
            if count > 0:
                raise WooldidError(
                    f"Error: {count} treated cohort-period-by-lattice-bin piece(s) have no within-piece variation in "
                    f"{st.var}.",
                    rc=322,
                )
    permfast = bool(o.permute) and not run.repmode and run.fast
    if (not run.fast or permfast) and run.safetyinput != "off":
        live = dropped = 0
        for block, k, _, _ in run._cell_columns():
            if st.term in block.cont:
                if run.omitted[block.offset + k]:
                    dropped += 1
                else:
                    live += 1
        if live == 0 and dropped > 0:
            run.log.caution(
                f"Caution: every treated cohort-period dose-slope term for the continuous treatment variable {st.var} "
                "was dropped."
            )
            run.amevoid = True
            run.amescrub = True
            run.amescrublo = 1


def _dose_screens_current(run, st) -> None:
    """The dose screens of wooldid_ccscreen, run when the regression dropped some term.

    On the observed run of a lattice fit, read on the estimation rows of the treated
    cells, in this order:

    * a cohort-period-by-lattice-bin piece whose dose takes one nonzero value, counted when
      its cell's dose varies (under ``untreatedZero``: whatever its cell holds), and a piece
      whose dose is zero throughout in a cell whose dose varies, are refused together;
    * under ``contreatpoly(p)``, p >= 2, a piece with 2 to p distinct dose values is refused;
    * except under ``untreatedZero`` and unless the working safety is off, a lattice level
      whose estimation rows all lie in treated cells is refused (its dose intercept and slope
      are fitted by its treated pieces alone).

    Then, on the observed run or without ``fastnose``, unless ``safety(off)``: when every
    treated dose-slope term was dropped the ame is voided, estimate included, with a caution.
    """
    o = run.o
    x = run.var(st.var)
    if o.lattice and st.latvar and not run.repmode:
        lat = run.vars[st.latvar]
        with np.errstate(invalid="ignore"):
            rows = run.esamp & run.ifvar & (run.targetflag == 1) & (run.w > 0)
            piece = [run._i, run._t, lat]
            lo = by_min(x, piece, rows)
            hi = by_max(x, piece, rows)
            clo = by_min(x, [run._i, run._t], rows)
            chi = by_max(x, [run._i, run._t], rows)
            cell_varies = clo < chi
            single = (lo == hi) & (hi != 0) & ~np.isnan(hi)
            if not st.uz:
                single &= cell_varies
            zero = (lo == 0) & (hi == 0) & cell_varies
        count = n_groups(piece, rows & single) + n_groups(piece, rows & zero)
        if count > 0:
            raise WooldidError(
                f"Error: {count} treated cohort-period-by-lattice-bin piece(s) have no within-piece variation in "
                f"{st.var}.",
                rc=322,
            )
        if st.poly >= 2:
            first = tag_first(piece + [x], rows)
            nvals = by_sum(first.astype(np.float64), piece, rows)
            with np.errstate(invalid="ignore"):
                few = rows & (nvals >= 2) & (nvals <= st.poly)
            count = n_groups(piece, few)
            if count > 0:
                raise WooldidError(
                    f"Error: {count} treated cohort-period-by-lattice-bin piece(s) have fewer than {st.poly + 1} "
                    f"distinct values of {st.var}, the minimum contreatpoly({st.poly}) needs.",
                    rc=322,
                )
        if not st.uz and run.safety != "off":
            with np.errstate(invalid="ignore"):
                samp = run.esamp & run.ifvar & (run.w > 0)
                untreated = np.where(samp, (run.targetflag == 0).astype(np.float64), np.nan)
            reach = by_max(untreated, [lat], np.ones(lat.shape[0], dtype=bool))
            with np.errstate(invalid="ignore"):
                bare = samp & (untreated == 0) & (reach == 0)
            count = n_groups([lat], bare)
            if count > 0:
                raise WooldidError(
                    f"Error: {count} level(s) of the lattice hold treated rows but no untreated rows, so their "
                    "dose effects are not identified. Specify safety(off) to proceed anyway.",
                    rc=322,
                )
    if (not run.fast or not run.repmode) and run.safetyinput != "off":
        live = dropped = 0
        for block, k, _, _ in run._cell_columns():
            if st.term in block.cont:
                if run.omitted[block.offset + k]:
                    dropped += 1
                else:
                    live += 1
        if live == 0 and dropped > 0:
            run.log.caution(
                f"Caution: every treated cohort-period dose-slope term for the continuous treatment variable {st.var} "
                "was dropped."
            )
            run.amevoid = True
            run.amescrub = True
            run.amescrublo = 1


def dose_drop(run) -> Tuple[int, List[Tuple[float, float]], List[str]]:
    """The dose-term screen (wooldid_dosedrop), read off the fitted design.

    The treated block is cell##[lattice##]dose polynomial, so at each power a treated
    cohort-period cell needs one live dose term per lattice bin it has rows in (one term
    without a lattice), and the block's pooled dose terms (the dose alone, or by lattice
    bin) duplicate the ``contreatcontrols()`` terms and are meant to be the ones dropped.
    A cell is short at a power when it has fewer live dose terms than bins holding more
    than ``contreatpoly()`` distinct dose values on its estimation rows with positive
    weight.  Returns the number of terms short, the short cells as (_i, _t) in the order
    Stata lists them, and the names of the pooled dose terms kept.  Only a term whose
    other factors are the cell's and the lattice's is read.
    """
    o = run.o
    st = run.ct
    lat = st.latvar if (o.lattice and st.latvar) else None
    allowed = {"_i", "_t", "targetflag"} | ({lat} if lat else set())
    kept: Dict[Tuple[float, float, int], int] = {}
    cand = set()
    pooled: List[str] = []
    for block in run.design.blocks:
        power = block.cont.count(st.term)
        if power == 0 or power != len(block.cont):
            continue
        cats = [f.var for f in block.cat]
        if any(v not in allowed for v in cats):
            continue
        cell = [v in cats for v in ("_i", "_t", "targetflag")]
        if not any(cell):
            pooled += [block.names[k] for k in range(len(block.names)) if not run.omitted[block.offset + k]]
            continue
        if not all(cell):
            continue
        pi, pt, pf = cats.index("_i"), cats.index("_t"), cats.index("targetflag")
        for k in range(len(block.names)):
            if block.combos[k, pf] != 1:
                continue
            key = (float(block.combos[k, pi]), float(block.combos[k, pt]))
            if run.omitted[block.offset + k]:
                cand.add(key)
            else:
                kept[key + (power,)] = kept.get(key + (power,), 0) + 1
    if not cand:
        return 0, [], pooled
    x = run.var(st.var)
    with np.errstate(invalid="ignore"):
        rows = run.esamp & run.ifvar & (run.targetflag == 1) & (run.w > 0)
    piece = [run._i, run._t] + ([run.vars[lat]] if lat else [])
    nvals = by_sum(tag_first(piece + [x], rows).astype(np.float64), piece, rows)
    with np.errstate(invalid="ignore"):
        rich = rows & (nvals > st.poly)
    bins: Dict[Tuple[float, float], int] = {}
    for r in np.nonzero(tag_first(piece, rich))[0]:
        key = (float(run._i[r]), float(run._t[r]))
        bins[key] = bins.get(key, 0) + 1
    nhit = 0
    cells = []
    for key in sorted(cand, key=lambda c: f"{format_level(c[0])}/{format_level(c[1])}"):
        short = sum(max(0, bins.get(key, 0) - kept.get(key + (w,), 0)) for w in range(1, st.poly + 1))
        if short > 0:
            nhit += short
            cells.append(key)
    return nhit, cells, pooled


def dose_drop_say(run, found: Tuple[int, List[Tuple[float, float]], List[str]]) -> None:
    """The message of the dose-term screen (wooldid_dosedropsay): a refusal, r(322), unless
    the working safety value is off, where the same text is a caution."""
    nhit, _, pooled = found
    if nhit == 0 and not pooled:
        return
    o = run.o
    text = (
        "estimated AMEs are probably wrong, as may be the ATTs. Issue: failed continuous treatment "
        "multicollinearity checks, usually generated when the continuous treatment variable has a large mean "
        f"relative to its variance (within i-t{' by lattice bin' if o.lattice else ''} cells)."
    )
    # shifting the dose changes what is estimated under these two: no centering sentence
    if not o.contreatelasticity and not o.contreatwithin:
        text += " Centering the continuous treatment variable might fix this."
    if run.safety != "off":
        raise WooldidError("Error: " + text, rc=322)
    run.log.caution("Caution: " + text)


# ---------------------------------------------------------------------------------- effects
def scrub(run, row: np.ndarray) -> np.ndarray:
    """A six-entry ame row with the inference columns (and under a void, the estimate)
    removed when the ame covariance is not usable."""
    row = np.array(row, dtype=np.float64)
    if getattr(run, "amescrub", False):
        row[run.amescrublo - 1 : 6] = np.nan
    return row


def scrub_rows(run, rows: np.ndarray) -> np.ndarray:
    rows = np.array(rows, dtype=np.float64)
    if getattr(run, "amescrub", False) and rows.size:
        rows[:, run.amescrublo - 1 : 6] = np.nan
    return rows


def ame_margin(run, weights: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """One ame row: the weighted average of the dose derivative over ``mask``."""
    return scrub(run, run.margin(run.D_ct, weights, mask))


def ame_joint(run, weights: np.ndarray, extra_mask: Optional[np.ndarray] = None) -> Optional[float]:
    """p-value of the joint test that the pre-treatment ame horizons equal the reference
    period's (zero), or ``None`` when the containment screen withheld the ame inference."""
    if getattr(run, "amescrub", False):
        return None
    return run._pre_joint(run.D_ct, weights, extra_mask)


def _derivative(run, st) -> sp.csr_matrix:
    D = run.design.derivative(st.term, run.vars, run.esamp)
    if st.etype == "dyex":
        x = np.where(run.esamp, run.var(st.var), 0.0)
        x = np.where(np.isnan(x), 0.0, x)
        D = sp.diags(x) @ D
    return sp.csr_matrix(D)


def effects(run) -> None:
    """The continuous-treatment effects: the ame rows of the main table, the ame
    event-study families and joint tests, and the ``makecfxplots`` matrices."""
    o = run.o
    st = run.ct
    if getattr(run, "D_ct", None) is None:
        run.D_ct = _derivative(run, st)
    im = None
    if o.impvalues:
        # Ibragimov-Muller inference: each ame is t-tested across the cluster-level estimates
        from . import _impvalues as im

    def row(weights: np.ndarray, mask: np.ndarray) -> np.ndarray:
        if im is not None:
            return im.im_row(run, run.D_ct, weights, mask)
        return ame_margin(run, weights, mask)

    main_rows = {}
    pre_rows = {}
    for item in run.items:
        run.progress(
            f"Wooldid is now working on {item}-weighted average marginal effect estimation and production of any "
            "requested continuous treatment effects plots, including plots by subgroup."
        )
        name = item.replace("att", "ame")
        main_rows[f"main:{name}"] = row(run.wts[item], run.m_post)
        if run.has_pre_average():
            pre_rows[f"pretreatment:{name}"] = row(run.wts[item], run.m_pre)
        if o.makecfxplots and (item == "att" or run.safety == "off"):
            _cfx_item(run, st, item)
        if run.espre + run.espl > 0:
            horizitem = "att" if item == "att" else "att_it"
            key = "ame" if item == "att" else "ame_it"
            if key in run.es:
                continue
            if im is not None:
                im.im_family(run, key, run.D_ct, run.wts[horizitem])
            else:
                run.event_study_family(key, run.D_ct, run.wts[horizitem])
                fam = run.es[key]
                fam["rows"] = scrub_rows(run, fam["rows"])
                if run.amescrub:
                    fam["withhold_V"] = True
                if o.adversarial:
                    # the family is tested as soon as it is estimated, so its cautions follow its own
                    from . import _advtest

                    _advtest.compute(run)
    run.rows.update(main_rows)
    run.rows.update(pre_rows)
    _joint(run)
    run.progress(
        "Wooldid has finished production of average continuous treatment effects plots and all full treatment "
        "sample average marginal effects."
    )


def _joint(run) -> None:
    """Joint tests that the pre-treatment ame horizons are zero (the binary tests' twins)."""
    o = run.o
    if getattr(o, "current_syntax", False):
        return
    if o.suppressjointtests or o.bootstrap or o.permute or run.fast or run.amescrub:
        return
    if not run.espre > 1:
        return
    if o.esfixedbaseperiod and not run.has_pre_average():
        return
    if len(run.relyr) < 2 or not run.relyr[1] < 0:
        return
    if o.att:
        run.joint["joint_Choriz"] = run._pre_joint(run.D_ct, run.wts["att"])
    if o.att_i or o.att_itime or o.att_it:
        run.joint["joint_Choriz_i"] = run._pre_joint(run.D_ct, run.wts["att_it"])


# ------------------------------------------------------------------------- makecfxplots
_YTEXT = {"att": "ATT", "att_it": "ATT_it", "att_itime": "ATT_itime", "att_i": "ATT_i"}


def _ceffecttype(run, st) -> str:
    if run.o.poisson and getattr(run.o, "current_syntax", False):
        # the current command names only the dyex operator; dydx effects are Effects
        return "Elasticities (dyex)" if st.etype == "dyex" else "Effects"
    if run.o.poisson:
        return "Elasticities (dyex)" if st.etype == "dyex" else "Semi-elasticities (dydx)"
    return "Semi-elasticities (dyex)" if st.etype == "dyex" else "Effects"


def _cfx_item(run, st, item: str) -> None:
    """The effects across the lattice for one estimand: for every plot case, the binary
    effect and the ame within each lattice bin (one row per bin)."""
    o = run.o
    cases = st.cfx
    endpoint = 6
    if o.cfxplotnose and not (o.permute or o.bootstrap):
        endpoint = 1
    if run.fast and not o.permute:
        endpoint = 1
    nose = bool(o.cfxplotnose) or run.fast
    if o.cfxlattice:
        st.cfx_xtitle = f'xtitle("estimation lattice: {o.cfxlattice}")'
    elif st.lattice_auto:
        st.cfx_xtitle = f'xtitle("{st.latticenum_text} quantiles (type: {st.latticetype})")'
    plotvar = run.var(o.cfxlattice) if o.cfxlattice else run.vars[st.latvar]
    caselist = (["cfxpost"] if cases.post else []) + (["cfxpre"] if cases.pre else []) + list(cases.relyr)
    groups: List[Tuple[Optional[str], Optional[np.ndarray]]] = [(None, None)]
    if o.makecfxplotsbysg and o.subgroups:
        sgv = run.var(o.subgroups)
        groups += [(sg, sgv == float(sg)) for sg in run.sglist]
    ceff = _ceffecttype(run, st)
    y = run.names["y"]
    ct = st.var
    for sg, sgmask in groups:
        for case in caselist:
            known = ~np.isnan(run.ttre)
            with np.errstate(invalid="ignore"):
                if case == "cfxpost":
                    cond = (run.t >= run.ttre) & known
                    nametext = "cfxpost"
                    title_att = "Post-treatment Effects Across the {} distribution"
                    title_ame = f"Post-treatment {ceff} Across the {{}} distribution"
                elif case == "cfxpre":
                    cond = (run.t < run.ttre) & known
                    nametext = "cfxpre"
                    title_att = "Pre-treatment Effects Across the {} distribution"
                    title_ame = f"Pre-treatment {ceff} Across the {{}} distribution"
                else:
                    cond = (run._t - run.min_t - 1 == float(case)) & known
                    nametext = "relyr" + case.replace("-", "n")
                    title_att = "Effects Across the {} distribution at Relative Time " + case
                    title_ame = f"{ceff} Across the {{}} distribution at Relative Time " + case
                mask = run.ifvar & (run.targetflag == 1) & cond
            suffix = ""
            tail = ""
            if sg is not None:
                mask = mask & sgmask
                suffix = f"_sg{sg}"
                tail = f" for {o.subgroups} = {sg}"
            att_name = f"cfx{item}_{nametext}{suffix}"
            ame_name = f"cfx{item.replace('att', 'ame')}_{nametext}{suffix}"
            att_tab = _cfx_table(run, run.D_tf, run.wts[item], mask, plotvar, endpoint, nose, ame=False)
            ame_tab = _cfx_table(run, run.D_ct, run.wts[item], mask, plotvar, endpoint, nose, ame=True)
            st.cfx_mats[ame_name] = ame_tab
            st.cfx_mats[att_name] = att_tab
            st.cfx_names += [ame_name, att_name]
            ytext = _YTEXT[item]
            st.cfx_titles.append((title_ame.format(ct) + tail, f"{ytext.replace('ATT', 'AME')} on {y}"))
            st.cfx_titles.append((title_att.format(ct) + tail, f"{ytext} on {y}"))


def _cfx_table(run, D, weights, mask, plotvar, endpoint: int, nose: bool, ame: bool):
    """Rows ``lattice_<bin>``, columns ``b se t pvalue ll ul`` (``b`` alone at endpoint 1).

    As wooldid_cfxone: a row with no estimate is missing in every column, both a row whose
    every term was dropped (margins' omission marker, which it sets when it computes standard
    errors) and a dose row whose estimate is exactly 0 with no standard error (the unmarked
    structural zero margins returns without them).  A subpopulation with a single lattice
    level keeps its one row under that level's name.
    """
    levels, C = run.margin_over(D, weights, mask, plotvar)
    live = ~run.omitted
    with_se = not (run.fast or nose)
    current = bool(getattr(run.o, "current_syntax", False))
    if ame and len(levels) == 1 and not current:
        # with a single bin in the subpopulation margins labels its one result by the dose
        # alone (o.dose when every dose term there was dropped), and the Stata command cannot
        # read a bin from that name; the binary effect's matrix of the same case follows it
        omitted = with_se and not np.any(C[0, live] != 0)
        name = ("o." if omitted else "") + run.ct.var
        raise WooldidError(
            "Error: something about your given data/specification has uncovered a novel wooldid bug; please "
            "report it with information about your situation and the following text:  wooldid could not parse "
            f"the CFX matrix row name '{name}' into a lattice level.",
            rc=498,
        )
    rows = []
    for c in C:
        if not with_se:
            row = np.full(6, np.nan)
            row[0] = float(c @ run.b)
        else:
            row = run.lincom(c)
            if not np.any(c[live] != 0):
                # margins marks a bin whose every term was dropped as omitted
                row = np.full(6, np.nan)
        if ame:
            row = scrub(run, row) if endpoint > 1 else row
            if current and row[0] == 0 and (endpoint < 2 or np.isnan(row[1])):
                row = np.full(6, np.nan)
        rows.append(row[:endpoint])
    body = np.vstack(rows) if rows else np.zeros((0, endpoint))
    names = [f"lattice_{format_level(v)}" for v in levels]
    # margins names the statistic z after a poisson fit; the Stata command names it t where it
    # pads the short table of margins' nose to six columns
    cols = ["b", "se", "z" if run.o.poisson and with_se else "t", "pvalue", "ll", "ul"][:endpoint]
    return body, names, cols


# ------------------------------------------------------------------------------- posting
def _post(run) -> None:
    """Stored results of the continuous treatment beyond the main table."""
    o = run.o
    st = run.ct
    e = run.e
    if st.ndrop > 0:
        e.scalar("contreat_ndropcells", st.ndrop)
    if not st.cfx_names:
        return
    e.macro("wdid_cfxmats", " ".join(st.cfx_names))
    if o.saveplots and not run.repmode and not (o.bootstrap or o.permute):
        e.macro("wdid_cfxsave", o.saveplots)
        replace = o.saveplotsrep if getattr(o, "current_syntax", False) else o.replace
        if replace:
            e.macro("wdid_cfxrepl", "replace")
    for name in st.cfx_names:
        body, rows, cols = st.cfx_mats[name]
        e.matrix(name, body, rows=rows, cols=cols)
    for k, (title, ytext) in enumerate(st.cfx_titles, start=1):
        e.macro(f"wdid_cfxttl{k}", title)
        e.macro(f"wdid_cfxytx{k}", ytext)
    e.macro("wdid_cfxxt", st.cfx_xtitle)
    latvar = o.cfxlattice or (st.lattice_user if st.lattice_user else "")
    e.macro("wdid_cfxlatvar", latvar)

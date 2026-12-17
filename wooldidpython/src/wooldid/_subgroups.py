"""Effects by subgroup: the ``subgroups()`` option.

The subgroup variable never enters the regression.  Every subgroup effect is the
same weighted average of the cell effects as the corresponding full-sample effect,
with the averaging restricted to the rows of one subgroup level, so each one is a
linear combination ``c'b`` of the regression coefficients (``Run.combo`` over the
subgroup's rows).  Pairwise comparisons are differences of two such combinations,
and the across-subgroup equality tests are Wald tests on stacked differences.

Entry points, called from :func:`wooldid._core.run_estimation` (the option's
parse-time rules, the ``impvalues`` refusal and the widening of a window with
pre-treatment horizons and no post-treatment horizon, live with the other option
checks in ``_options.py``):

* :func:`domain` right after the sample and relative time are built: the screens
  of the subgroup variable and the list of subgroup levels (``run.sglist``).
* :func:`effects` after the full-sample effects: the per-subgroup tables, event
  studies, joint tests, pairwise comparisons and equality tests, and a posting hook.

What other stages can read after :func:`effects` (all keyed by the subgroup level
as it appears in names, e.g. ``"1"``):

* ``run.sglist`` (level names) and ``run.sgvals`` (the same levels as floats);
  ``run.sg_values``: the subgroup variable row by row (nan where missing);
  ``run.sg_masks[sg]``: boolean row mask of the level (missing values belong to no
  level).
* ``run.es["<family>_s<sg>"]`` for families ``att``, ``att_it`` (and ``ame``,
  ``ame_it`` under ``contreat()``): the event-study family of one subgroup, with
  ``relyr``, ``names``, ``rows``, ``C`` (one coefficient combination per kept
  horizon), ``b``, ``V`` and ``ndrop`` (horizons dropped as not estimable).
* ``run.sg_level_C[(kind, item, period)]``: ``(levels, C)``, the combination of each
  realized subgroup level's overall (``period="post"``) or pre-treatment
  (``"pre"``) effect, ``kind`` being ``"att"`` or ``"ame"``.
* ``run.sg_pairs``: one entry per row of ``e(pwsgs)``, in order:
  ``(row name, combination, kind, item, period)``; the combination is the
  difference of the two level combinations.
* ``run.sg_equality``: for each across-subgroup equality test that was run, its
  stored-result name and the combination matrix of the levels it compares.
* :func:`pairwise_degeneracy` (detection of rank-deficient pairwise contrasts) and
  :func:`withhold_degenerate` (its analytic and permutation actions on ``e()``).

The continuous-treatment rows (``ame``) are produced by the same routines from
``run.D_ct``, the row-by-row derivative matrix of the continuous-treatment effect
that the ``contreat()`` stage provides.
"""

from __future__ import annotations

import re
from collections import OrderedDict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from ._errors import WooldidError, WooldidNotImplementedError
from ._fv import format_level
from ._prep import by_max, by_min, by_sum

__all__ = [
    "domain",
    "subgroups_left",
    "effects",
    "collapse_caution",
    "fast_collapse_on",
    "pairwise_degeneracy",
    "withhold_degenerate",
    "DEGENERACY_TOL",
    "FC_TOL",
]

# a pairwise row is withheld when the implied correlation of the two subgroup
# estimates exceeds 1 - DEGENERACY_TOL
DEGENERACY_TOL = 1e-2

# the degenerate-variance screen of the subgroup margins (see :func:`_fc_screen`): a
# variance at or below FC_TOL times the largest subgroup margin variance is taken to lie
# in a numerically singular direction of the covariance
FC_TOL = 1e-9
FC_CAUTION = (
    "Caution: some subgroup effect estimates seem to have degenerate variance. These estimates, including "
    "point estimates, may be numerically unreliable unless you specify nofastcollapse."
)


# ---------------------------------------------------------------------------- domain
def _same(lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """``lo == hi`` with Stata's missing values (missing equals missing)."""
    return (lo == hi) | (np.isnan(lo) & np.isnan(hi))


def domain(run) -> None:
    """Screen the subgroup variable and set ``run.sglist``.

    The levels are those of the treated rows at or after onset.  Values must be
    non-negative on treated units' rows and integers on the rows that become
    levels; a unit of ``i`` must not be split across levels (within a cell, over
    time, or by a label missing on some of its rows).  Replications skip the
    screens and only rebuild the list.
    """
    o = run.o
    name = o.subgroups
    iname = run.names["i"]
    sg = run.var(name)
    rm = run.repmode
    current = bool(getattr(o, "current_syntax", False))
    ifv = run.ifvar
    with np.errstate(invalid="ignore"):
        treated = ifv & ~np.isnan(run.ttre)
        post = ifv & (run.t >= run.ttre)
    labelled = ~np.isnan(sg)
    if not rm:
        with np.errstate(invalid="ignore"):
            if np.any(treated & (sg < 0)):
                raise WooldidError("Error: the subgroup variable contains negative values.", rc=411)
    vals = np.unique(sg[post & labelled])
    if vals.size == 0:
        raise WooldidError(
            "Error: the subgroup variable contains only missing values within the treatment period.", rc=459
        )
    if not rm and np.any(post & labelled & (sg != np.trunc(sg))):
        raise WooldidError(
            "Error: the subgroup variable contains non-integer values; it should take only non-negative "
            "integers and missing values.",
            rc=411,
        )
    if run.safetyinput != "off" and not rm:
        lo = by_min(sg, [run.i, run.t], treated)
        hi = by_max(sg, [run.i, run.t], treated)
        if np.any(treated & ~_same(lo, hi)):
            if current:
                raise WooldidError(
                    "Error: the subgroup variable varies within i. To ignore this error, specify safety(off).", rc=459
                )
            raise WooldidError(
                "Error: the subgroup variable varies within i. Treatment effects are estimated at the i-t level, "
                "so cross-subgroup variation is mechanically being shut down in this specification. Consider "
                "replacing the i variable with an i X subgroup variable. To ignore this error, specify safety(off).",
                rc=459,
            )
    if not rm:
        lo = by_min(sg, [run.i], treated)
        hi = by_max(sg, [run.i], treated)
        if np.any(treated & ~_same(lo, hi)):
            if run.safetyinput != "off":
                raise WooldidError(
                    "Error: some cohorts of the i variable take on multiple subgroup variable levels. To ignore "
                    "this error, specify safety(off).",
                    rc=459,
                )
            tail = "" if current else ", but we are proceeding anyway because you set safety(off)"
            run.log.caution(
                f"Caution: the subgroup variable {name} splits some units of {iname} across multiple subgroups "
                f"over time. This probably will produce invalid results{tail}."
            )
        # a unit labelled on some of its rows that carry a treatment dummy and missing
        # on others would enter its subgroup with a share of its weight
        partial = ifv & (run._t != 0) & ~np.isnan(lo) & ~labelled
        if partial.any():
            if run.safetyinput != "off":
                raise WooldidError(
                    f"Error: the subgroup variable {name} is missing for some in-sample row(s) of treated units of "
                    f"{iname} that carry a subgroup value on their other rows. This plausibly is an error, and is "
                    "not compatible with non-att estimands. Specify safety(off) to proceed anyway.",
                    rc=459,
                )
            tail = "" if current else " Check if this is correct."
            run.log.caution(
                f"Caution: treated cohorts of {iname} are partially assigned to subgroups; the subgroup variable "
                f"{name} is missing on {int(partial.sum())} in-sample row(s) of cohorts which have at least some "
                f"observations assigned a subgroup value.{tail}"
            )
    sglist = [format_level(v) for v in vals]
    longest = max(len(s) for s in sglist)
    if longest >= 8 or (longest == 7 and o.makecfxplotsbysg):
        run.log.caution(
            f"Caution: the subgroup variable takes values up to {longest} digits long, which can make wooldid "
            "fail with an invalid-name error; recode it to smaller integers."
        )
    run.sglist = sglist
    run.sgvals = vals.astype(np.float64)


def subgroups_left(run) -> None:
    """Refuse a subgroup that the continuous treatment's dose drops left with no treated
    post-treatment row (wooldid_sgleft).

    The subgroup list is read before those drops, which can take every treated
    post-treatment cell of one subgroup; its margins would then have nothing to average.
    Called on the observed run of a fit with ``subgroups()`` and ``contreat()``, after the
    drops and before the regression.
    """
    name = run.o.subgroups
    sg = run.var(name)
    with np.errstate(invalid="ignore"):
        dom = run.ifvar & (run.targetflag == 1) & (run.t >= run.ttre)
    present = sg[dom]
    for text, value in zip(run.sglist, run.sgvals):
        if not np.any(present == value):
            raise WooldidError(
                f"Error: subgroup {name} == {text} has no treated post-treatment cells left after the estimability "
                "checks.",
                rc=459,
            )


# ---------------------------------------------------------------------------- helpers
def _not_estimable(run, c: Optional[np.ndarray]) -> bool:
    """Whether margins marks this margin as not estimable (its omission marker): the
    combination puts no weight on any coefficient the regression estimated, so its
    value and variance are both exactly zero."""
    if c is None:
        return True
    return not np.any(c[~run.omitted] != 0)


def _horizon_label(run, level: float) -> str:
    rel = int(level - run.min_t - 1)
    return run.horizon_name(rel)


def _stat_name(run) -> str:
    return "z" if run.o.poisson else "t"


def _item_text(kind: str, item: str) -> str:
    """The stored-result spelling of an estimand: ``att_it`` or, for the
    continuous treatment, ``ame_it``."""
    return item if kind == "att" else item.replace("att", "ame")


class _Kind:
    """What distinguishes the binary-treatment rows from the continuous-treatment ones."""

    def __init__(self, run, kind: str) -> None:
        self.kind = kind
        if kind == "att":
            self.D = run.D_tf
            self.label = ""  # the wording of the estimability cautions
            self.families = {"att": "att", "att_it": "att_it"}
            self.joint_keys = ("joint_horiz", "joint_horiz_i")
            self.scrub_from = None
            # margins never marks a subgroup level of the binary effect as not estimable
            # (the subgroup variable is not in the model): a level whose cells were all
            # dropped is reported as an exact zero
            self.marks_levels = False
        else:
            D = getattr(run, "D_ct", None)
            if D is None:
                raise WooldidNotImplementedError(
                    "option subgroups() with contreat() needs the continuous-treatment derivative (run.D_ct), "
                    "which is not available in this implementation"
                )
            self.D = D
            self.label = "continuous-treatment "
            self.families = {"att": "ame", "att_it": "ame_it"}
            self.joint_keys = ("joint_Choriz", "joint_Choriz_i")
            # a level of the continuous-treatment effect with no live dose slope is marked
            # as not estimable by its own level call, which carries no marker in fast mode
            # (no variance is computed there)
            self.marks_levels = not run.fast
            # the continuous-treatment covariance is withheld when its cells lie inside clusters
            self.scrub_from = int(getattr(run, "amescrublo", 2)) if getattr(run, "amescrub", False) else None

    def scrub(self, row: np.ndarray) -> np.ndarray:
        if self.scrub_from is None:
            return row
        row = np.array(row, dtype=np.float64)
        row[self.scrub_from - 1 : 6] = np.nan
        return row


# ---------------------------------------------------------------------------- effects
def effects(run) -> None:
    """Every subgroup result: the per-subgroup tables, event studies and joint tests,
    the pairwise comparisons and the equality tests; registers the posting hook."""
    o = run.o
    run.progress(
        "Wooldid is now producing the final set of required margins calculations - those specific to particular "
        "subgroups."
    )
    sg = run.var(o.subgroups)
    if run.has_pre_average():
        # the pre-treatment subgroup averages are taken over the subgroup variable's values on
        # the pre-treatment treated rows, where the domain screen does not look; the Stata
        # command's margins call stops on a non-integer value there
        with np.errstate(invalid="ignore"):
            pre = run.m_pre & run.esamp & ~np.isnan(sg)
        if np.any(sg[pre] != np.trunc(sg[pre])):
            raise WooldidError("only integer values are allowed in over() and within() variables", rc=198)
    run.sg_values = sg
    run.sg_masks = OrderedDict((name, sg == val) for name, val in zip(run.sglist, run.sgvals))
    run.sg_level_C = {}
    run.sg_pairs = []
    run.sg_equality = OrderedDict()
    # the degenerate-variance screen: armed on the observed fit when the Stata command
    # would collapse the data and a covariance is computed; ``fc_calls`` records each
    # screened read as (mode, number of margins, flagged)
    run.fcguard = False
    run.fc_calls = []
    run.fc_armed = fast_collapse_on(run) and not run.repmode and not run.fast and run.V is not None
    state = _State(run)
    kinds = [_Kind(run, "att")]
    if o.contreat:
        kinds.append(_Kind(run, "ame"))
    for kind in kinds:
        state.marks[kind.kind] = kind.marks_levels
        _levels_and_event_studies(run, state, kind)
        _pretrend_joint_tests(run, state, kind)
        if len(run.sglist) > 1:
            _comparisons(run, state, kind)
    _tables(run, state)
    _composition(run, state)
    run.sg_state = state
    run.post_hooks.append(_post)


class _State:
    """Intermediate results of the subgroup stage."""

    def __init__(self, run) -> None:
        # (kind, estimand, "post"|"pre") -> realized levels, their combinations, their rows
        self.level_rows: Dict[Tuple[str, str, str], Tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
        self.skipped: Dict[str, bool] = {}
        self.last_relyr: Dict[Tuple[str, str], Optional[List[int]]] = {}
        self.pw_rows: "OrderedDict[str, List[Tuple[str, np.ndarray]]]" = OrderedDict()
        self.equality: Dict[str, Optional[float]] = OrderedDict()
        self.nopre: List[Tuple[str, str, str]] = []
        # whether margins marks a subgroup level of this kind as not estimable
        self.marks: Dict[str, bool] = {}
        # the subgroups realized by the pre-treatment cells of the data (not of the
        # estimation sample), which names the one level margins leaves unnamed
        with np.errstate(invalid="ignore"):
            pre_rows = run.m_pre & ~np.isnan(run.sg_values)
        self.prelist = [format_level(v) for v in np.unique(run.sg_values[pre_rows])]


def _level_rows(run, kind: _Kind, item: str, mask: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The realized subgroup levels of one subpopulation, their combinations and rows."""
    levels, C = run.margin_over(kind.D, run.wts[item], mask, run.sg_values)
    rows = np.vstack([kind.scrub(run.lincom(c)) for c in C]) if len(C) else np.zeros((0, 6))
    return levels, C, rows


def _levels_and_event_studies(run, state: _State, kind: _Kind) -> None:
    has_pre = run.has_pre_average()
    # with more than one subgroup the level margins are screened with the pairwise pass
    # (:func:`_comparisons`), which reads them
    own_pass = kind.kind == "att" and len(run.sglist) == 1
    for item in run.items:
        levels, C, rows = _level_rows(run, kind, item, run.m_post)
        state.level_rows[(kind.kind, item, "post")] = (levels, C, rows)
        run.sg_level_C[(kind.kind, item, "post")] = (levels, C)
        if own_pass:
            _fc_screen(run, C, "levels")
        if has_pre:
            levels, C, rows = _level_rows(run, kind, item, run.m_pre)
            state.level_rows[(kind.kind, item, "pre")] = (levels, C, rows)
            run.sg_level_C[(kind.kind, item, "pre")] = (levels, C)
            if own_pass:
                _fc_screen(run, C, "levels")
        if run.espre + run.espl > 0:
            horizitem = "att" if item == "att" else "att_it"
            for name in run.sglist:
                key = f"{kind.families[horizitem]}_s{name}"
                if key in run.es or state.skipped.get(key):
                    continue
                _event_study(run, state, kind, horizitem, name, key)


def _event_study(run, state: _State, kind: _Kind, horizitem: str, name: str, key: str) -> None:
    """One subgroup's event study: the horizons its treated rows realize, less those
    whose margin is not estimable (each dropped one is named in a caution)."""
    mask = run.m_window & run.sg_masks[name]
    levels, C = run.margin_over(kind.D, run.wts[horizitem], mask, run._t)
    if not levels.size:
        # margins refuses a subgroup with no observation in the window
        from ._screens import require_subpop

        require_subpop(run, mask)
    keep = [k for k in range(levels.size) if not _not_estimable(run, C[k])]
    dropped = [k for k in range(levels.size) if k not in keep]
    if kind.kind == "att":
        _fc_screen(run, C, "levels", marked=bool(dropped))
    # the subgroup's relative-period column is recorded even when every horizon goes
    state.last_relyr[(kind.kind, name)] = None
    if dropped:
        labels = " ".join(_horizon_label(run, levels[k]) for k in dropped)
        run.log.caution(
            f"Caution: the {kind.label}relative period effect(s) {labels} are not estimable for subgroup {name} "
            f"and are dropped from its {kind.label}event study."
        )
        if not keep:
            run.log.caution(
                f"Caution: no {kind.label}relative period effect is estimable for subgroup {name}, so its "
                f"{kind.label}event study was skipped."
            )
            state.skipped[key] = True
            return
    Ck = C[keep]
    relyr = [int(levels[k] - run.min_t - 1) for k in keep]
    rows = np.vstack([kind.scrub(run.lincom(c)) for c in Ck])
    state.last_relyr[(kind.kind, name)] = relyr
    run.es[key] = {
        "relyr": relyr,
        "names": [run.horizon_name(r) for r in relyr],
        "rows": rows,
        "C": Ck,
        "b": Ck @ run.b,
        "V": None if (run.fast or run.V is None) else Ck @ run.V @ Ck.T,
        "ndrop": len(dropped),
        "subgroup": name,
    }
    if kind.scrub_from is not None:
        run.es[key]["withhold_V"] = True
    if run.o.adversarial:
        # each family is tested as soon as it is estimated, so its cautions follow its own
        from . import _advtest

        _advtest.compute(run)


def _pretrend_joint_tests(run, state: _State, kind: _Kind) -> None:
    """Per subgroup, the joint test that every pre-treatment horizon effect is zero."""
    o = run.o
    if o.suppressjointtests or o.bootstrap or o.permute or run.fast or kind.scrub_from is not None:
        return
    if not (run.espre > 1 and run.has_pre_average()):
        return
    key_att, key_it = kind.joint_keys
    for name in run.sglist:
        mask = run.m_jointpre & run.sg_masks[name]
        relyr = state.last_relyr.get((kind.kind, name))
        if o.att:
            run.joint[f"{key_att}_s{name}"] = _pretrend_p(run, kind, run.wts["att"], mask, relyr)
        if o.att_it or o.att_itime or o.att_i:
            run.joint[f"{key_it}_s{name}"] = _pretrend_p(run, kind, run.wts["att_it"], mask, relyr)


def _pretrend_p(run, kind: _Kind, weights: np.ndarray, mask: np.ndarray, relyr) -> Optional[float]:
    """The joint test of the pre-treatment horizons against the reference period
    (``None`` when it is not reported: a single level, or a test of one coefficient)."""
    levels, C = run.margin_over(kind.D, weights, mask, run._t)
    if levels.size < 2:
        return None
    if kind.kind == "att":
        # the joint read returns the contrasts of each level with the first beside its test
        _fc_screen(run, C[1:] - C[0], "joint")
    p, rank = run.wald(C[1:] - C[0])
    second_pre = relyr is not None and len(relyr) >= 2 and relyr[1] < 0
    if rank > 1 or second_pre:
        return p
    return None


def _pair_names(run, levels: np.ndarray) -> List[Tuple[int, int, str]]:
    """The pairwise comparisons margins makes, in its order and with its names:
    every later level against each earlier one, the earlier level outer.

    The first name marks its base level ``bn`` when the subgroup variable takes three
    or more values on the treated-cell rows of the estimation sample and the base
    level is the lowest of them (measured: values found only on never-treated rows or
    on reference-period rows do not count, values on treated cells outside the
    comparison's own subpopulation do)."""
    sgvar = run.o.subgroups
    with np.errstate(invalid="ignore"):
        cells = run.esamp & (run.targetflag == 1) & ~np.isnan(run.sg_values)
    seen = np.unique(run.sg_values[cells])
    marked = seen.size >= 3 and levels.size > 0 and levels[0] == seen[0]
    out = []
    for a in range(levels.size):
        for b in range(a + 1, levels.size):
            base = format_level(levels[a]) + ("bn" if (a == 0 and b == 1 and marked) else "")
            out.append((b, a, f"{format_level(levels[b])}vs{base}.{sgvar}"))
    return out


def _equality_p(run, levels: np.ndarray, C: np.ndarray) -> Optional[float]:
    """The test that every subgroup's effect is the same: a chain of equalities over
    the levels; when that test is not of full rank, the joint contrast test instead.
    ``None`` with fewer than two levels.

    The chain is built from the pairwise pass, whose levels never carry the
    not-estimable marker (measured: a continuous-treatment level whose dose slopes
    were all dropped, which its own level call marks, still enters the chain)."""
    if levels.size < 2:
        return None
    # the chain test when it is of full rank, the joint contrast test otherwise: the
    # same constraints, so the same statistic
    p, _ = run.wald(C[1:] - C[0])
    return p


def _comparisons(run, state: _State, kind: _Kind) -> None:
    """Pairwise differences between subgroups and the equality tests, overall and
    (where pre-treatment averages are reported) before treatment."""
    has_pre = run.has_pre_average()
    post_test = not (run.fast or kind.scrub_from is not None)
    screened = kind.kind == "att"
    for item in run.items:
        text = _item_text(kind.kind, item)
        levels, C, _ = state.level_rows[(kind.kind, item, "post")]
        if screened:
            _fc_screen(run, C, "full", pairs=True)
        state.pw_rows[text] = _pair_rows(run, kind, item, "post", text, levels, C)
        state.equality[f"joint_{text}_allsgssame"] = _equality_p(run, levels, C) if post_test else None
        if post_test:
            run.sg_equality[f"joint_{text}_allsgssame"] = (levels, C)
        if has_pre:
            levels, C, _ = state.level_rows[(kind.kind, item, "pre")]
            # the pairwise command refuses a subpopulation that realizes one level; the
            # level margins are then read (and screened) on their own
            if levels.size < 2:
                if screened:
                    _fc_screen(run, C, "levels")
                state.equality[f"joint_pre_{text}_allsgssame"] = None
                continue
            if screened:
                _fc_screen(run, C, "full", pairs=True)
            state.pw_rows[f"pre_{text}"] = _pair_rows(run, kind, item, "pre", f"pre_{text}", levels, C)
            state.equality[f"joint_pre_{text}_allsgssame"] = _equality_p(run, levels, C) if post_test else None
            if post_test:
                run.sg_equality[f"joint_pre_{text}_allsgssame"] = (levels, C)


def _pair_rows(run, kind: _Kind, item: str, period: str, eq: str, levels: np.ndarray, C: np.ndarray):
    rows = []
    for b, a, nm in _pair_names(run, levels):
        c = C[b] - C[a]
        rows.append((nm, kind.scrub(run.lincom(c))))
        run.sg_pairs.append((f"{eq}:{nm}", c, kind.kind, item, period))
    return rows


# ---------------------------------------------------------------------------- tables
def _find_pre(
    run, state: _State, kind: str, marks: bool, levels: np.ndarray, C: np.ndarray, name: str
) -> Optional[int]:
    """The row of ``name`` among a pre-treatment level table, as the Stata command
    finds it by the names margins returned: a level margins marks as not estimable
    is not found, and when margins realized one level only (it then names the row
    without the level) the row is taken when the data's pre-treatment cells realize
    exactly this subgroup.

    The lone row's name must also not contain the subgroup variable's name (the
    Stata command's test that the name carries no level).  For the
    continuous-treatment rows that name is the treatment variable's, so a subgroup
    variable whose name is part of it (``os`` beside ``dose``) loses its
    pre-treatment ame rows there, as in the Stata command."""
    if levels.size == 1:
        if state.prelist != [name]:
            return None
        if kind == "ame" and run.o.subgroups in run.o.contreat:
            return None
        return 0
    for k, lv in enumerate(levels):
        if format_level(lv) == name:
            return None if (marks and _not_estimable(run, C[k])) else k
    return None


def _tables(run, state: _State) -> None:
    """``e(wdidsgresults_<sg>)``: the overall and pre-treatment rows of every
    estimand, then the event-study rows, for each subgroup."""
    o = run.o
    has_pre = run.has_pre_average()
    stat = _stat_name(run)
    from ._core import level_text

    lt = level_text(run.level)
    cols = ["estimate", "se", stat, "p", f"lb_{lt}ci", f"ub_{lt}ci", "relyr"]
    for sgnum, name in enumerate(run.sglist):
        names: List[str] = []
        body: List[np.ndarray] = []
        has = True
        rounds = [("main", "att")]
        if has_pre:
            rounds.append(("pre", "att"))
        if o.contreat:
            rounds.append(("main", "ame"))
            if has_pre:
                rounds.append(("pre", "ame"))
        for period, kind in rounds:
            for item in run.items:
                text = _item_text(kind, item)
                if period == "main":
                    # the overall rows are taken by position among the realized levels
                    _, _, rows = state.level_rows[(kind, item, "post")]
                    if sgnum >= len(rows):
                        raise WooldidError("conformability error", rc=503)
                    names.append(f"main:{text}")
                    body.append(np.append(rows[sgnum], np.nan))
                    continue
                if not has:
                    continue
                levels, C, rows = state.level_rows[(kind, item, "pre")]
                k = _find_pre(run, state, kind, state.marks[kind], levels, C, name)
                if k is None:
                    has = False
                    why = "nocells" if name not in state.prelist else "omitted"
                    state.nopre.append((name, why, "ame" if kind == "ame" else "all"))
                    continue
                names.append(f"pretreatment:{text}")
                body.append(np.append(rows[k], np.nan))
        if run.espre + run.espl > 0:
            fams = []
            if o.att:
                fams.append(("ES_att", "att"))
            if o.att_i or o.att_it or o.att_itime:
                fams.append(("ES_att_it", "att_it"))
            if o.contreat:
                if o.att:
                    fams.append(("ES_ame", "ame"))
                if o.att_i or o.att_it or o.att_itime:
                    fams.append(("ES_ame_it", "ame_it"))
            for eq, fam_key in fams:
                fam = run.es.get(f"{fam_key}_s{name}")
                if fam is None:
                    continue
                for nm, row, ry in zip(fam["names"], fam["rows"], fam["relyr"]):
                    names.append(f"{eq}:{nm}")
                    body.append(np.append(row, ry))
        table = pd.DataFrame(np.vstack(body), index=names, columns=cols)
        run.sg_tables[name] = (table, None)


def _composition(run, state: _State) -> None:
    """``e(escomp_s<sg>)``: who contributes to each of a subgroup's event-study
    horizons (the horizons of its last event-study family)."""
    if run.espre + run.espl <= 0 or run.repmode:
        return
    o = run.o
    es = run.esamp
    cwm = run.var(o.customweightmultiplier) if o.customweightmultiplier else 1.0
    wa = run.w * cwm
    wpit = by_sum(np.where(es, run.w, 0.0), [run.i, run.t], np.ones(run.n, dtype=bool))
    with np.errstate(divide="ignore", invalid="ignore"):
        wit = wa / wpit
    wit = np.where(np.isfinite(wit), wit, 0.0)
    clus = run.var(o.cluster) if (o.cluster and len(o.cluster.split()) == 1) else None
    with np.errstate(invalid="ignore"):
        inwin = es & (run.targetflag == 1) & (run._t >= run.horizonstarter) & (run._t <= run.horizonend)
    tables = OrderedDict()
    for name in run.sglist:
        relyr = state.last_relyr.get(("att", name))
        if relyr is None:
            continue
        tables[name] = run._composition_table(relyr, inwin & run.sg_masks[name], wa, wit, clus)
    run.e_escomp_sg = tables


# ---------------------------------------------------------------------------- posting
def _post(run) -> None:
    """Stored results the general posting does not write: the pairwise table, the
    equality tests and the withheld pre-treatment rows; then the degeneracy screen."""
    o = run.o
    e = run.e
    state: _State = run.sg_state
    if len(run.sglist) > 1 and state.pw_rows:
        from ._core import level_text

        lt = level_text(run.level)
        names, body = [], []
        for eq, rows in state.pw_rows.items():
            for nm, row in rows:
                names.append(f"{eq}:{nm}")
                body.append(row)
        cols = ["estimate", "se", _stat_name(run), "p", f"lb_{lt}ci", f"ub_{lt}ci"]
        e.matrix("pwsgs", pd.DataFrame(np.vstack(body), index=names, columns=cols))
        for key, value in state.equality.items():
            if value is not None:
                e.scalar(key, value)
    if state.nopre:
        e.macro("wdid_sgnopre", " ".join(n for n, _, _ in state.nopre))
        e.macro("wdid_sgnoprewhy", " ".join(w for _, w, _ in state.nopre))
        e.macro("wdid_sgnoprerow", " ".join(r for _, _, r in state.nopre))
    if not (o.bootstrap or o.permute or run.fast) and len(run.sglist) > 1:
        withhold_degenerate(e, mode="blank")


# ------------------------------------------------------------- fast-collapse screen
def _expand_name(token: str, columns: List[str]) -> Optional[List[str]]:
    """The variables a name, an abbreviation or a wildcard pattern stands for (Stata's
    ``unab``), or ``None`` when it stands for none or for several by abbreviation."""
    if token in columns:
        return [token]
    if re.search(r"[*?~]", token):
        pattern = re.compile("^" + re.escape(token).replace(r"\*", ".*").replace(r"\?", ".").replace("~", ".*") + "$")
        found = [c for c in columns if pattern.match(c)]
        return found or None
    found = [c for c in columns if c.startswith(token)]
    return found if len(found) == 1 else None


def fast_collapse_on(run) -> bool:
    """Whether the Stata command evaluates this run's effects on one row per cell (its
    default; this implementation always uses every row).

    The collapse is off under ``nofastcollapse`` and for a request it cannot reproduce
    exactly: ``interactivecontrols()``, ``contreatpoly()`` above 1, or the
    continuous-treatment variable inside ``controls()``, ``coarsecohortcontrols()``,
    ``fe()`` or ``ccc_absorb()`` (each word of those options is reduced to the name after
    its last dot and expanded as a name, abbreviation or pattern).  The decision only
    gates the degenerate-variance caution (:func:`collapse_caution`)."""
    o = run.o
    if o.nofastcollapse or o.interactivecontrols:
        return False
    if o.contreat:
        if int(o.contreatpoly or 1) > 1:
            return False
        text = " ".join(str(v or "") for v in (o.controls, o.coarsecohortcontrols, o.fe, o.ccc_absorb))
        columns = [str(c) for c in run.data.columns]
        for word in re.sub(r"[#(),]", " ", text).split():
            name = word[word.rfind(".") + 1 :]
            if not name:
                continue
            expanded = _expand_name(name, columns)
            if (expanded is not None and o.contreat in expanded) or (expanded is None and name == o.contreat):
                return False
    return True


def _fc_screen(run, C: np.ndarray, mode: str, *, marked: bool = False, pairs: bool = False) -> None:
    """Screen one read of subgroup margins for a numerically singular direction of
    their covariance (the Stata command's check of each subgroup margins call when it
    runs on collapsed data, where a variance that is zero in exact arithmetic can land
    on either side of zero).  Sets ``run.fcguard`` when the read is flagged.

    ``C`` holds one coefficient combination per margin of the read.  The read is
    flagged when a margin is not estimable (``marked``); when a margin variance is
    missing, all are zero, or one is at most :data:`FC_TOL` times the largest; outside
    ``mode="levels"``, when the covariance of the adjacent differences of the margins
    has its largest eigenvalue at most FC_TOL times the largest margin variance, or its
    smallest at most FC_TOL times the larger of the two; and with ``pairs`` (a pairwise
    read), when the variance of a pairwise difference is missing or at most FC_TOL times
    the largest margin variance.  Only the first flag counts, as in the Stata command,
    which stops screening there."""
    if not getattr(run, "fc_armed", False) or run.fcguard:
        return
    n = int(C.shape[0])
    flagged = _fc_flagged(run.V, C, levels=(mode == "levels"), marked=marked, pairs=pairs)
    run.fc_calls.append((mode, n, flagged))
    if flagged:
        run.fcguard = True


def _fc_flagged(V: np.ndarray, C: np.ndarray, *, levels: bool, marked: bool, pairs: bool) -> bool:
    if C.shape[0] == 0:
        return False
    if marked:
        return True
    Vl = C @ V @ C.T
    Vl = (Vl + Vl.T) / 2.0
    d = np.diag(Vl).copy()
    if np.any(np.isnan(d)) or d.max() <= 0:
        return True
    dmax = float(d.max())
    if d.min() <= FC_TOL * dmax:
        return True
    n = d.size
    if n >= 2 and not levels:
        L = np.eye(n - 1, n) - np.eye(n - 1, n, k=1)
        ev = np.linalg.eigvalsh(L @ Vl @ L.T)
        if ev.max() <= FC_TOL * dmax or ev.min() <= FC_TOL * max(dmax, float(ev.max())):
            return True
    if pairs and n >= 2:
        a, b = np.triu_indices(n, k=1)
        dv = d[a] + d[b] - 2.0 * Vl[a, b]
        if np.any(np.isnan(dv)) or dv.min() <= FC_TOL * dmax:
            return True
    return False


def collapse_caution(run) -> None:
    """The caution of the degenerate-variance screen, at the end of the observed fit:
    not on a run whose subgroup pairwise inference was withheld (that caution says the
    same), and not when ``nofastcollapse`` (or an ineligible request) turned the Stata
    command's collapse off.  Posts the hidden ``e(wdid_fcguard)``."""
    if run.repmode or not getattr(run, "fcguard", False):
        return
    run.e.macro("wdid_fcguard", "caution")
    if run.e.macros.get("wdid_sgdegenact") != "blank":
        run.log.caution(FC_CAUTION)


# ---------------------------------------------------------------------------- degeneracy
def pairwise_degeneracy(e) -> Tuple[List[int], List[str]]:
    """Rows of ``e(pwsgs)`` whose analytic contrast covariance is numerically
    rank-deficient, and the equality tests that cover them.

    The level covariance of two subgroups is rebuilt from the standard errors in
    hand: the implied correlation of the two estimates is
    ``(se_a^2 + se_b^2 - se_ab^2) / (2 se_a se_b)``; a row is flagged when it
    exceeds ``1 - DEGENERACY_TOL`` or when the contrast's standard error is missing
    (rows whose level standard errors are missing or not positive are skipped).
    Returns the 0-based row positions and the stored-result names of the tests.
    """
    if "pwsgs" not in e.matrices:
        return [], []
    sgl = str(e.macros.get("wdid_sglist", "")).split()
    if len(sgl) < 2:
        return [], []
    pw = e.matrices["pwsgs"]
    tables = {sg: e.matrices.get(f"wdidsgresults_{sg}") for sg in sgl}
    rows: List[int] = []
    fams: List[str] = []
    for r, full in enumerate(pw.index):
        eq, _, nm = str(full).partition(":")
        ispre = "pre" in eq
        item = eq.replace("pre", "", 1).replace("_", "", 1) if ispre else eq
        want = f"{'pretreatment' if ispre else 'main'}:{item}"
        found = re.match(r"^([0-9]+)(bn?)?vs([0-9]+)(bn?)?([.].*)?$", nm)
        if not found:
            continue
        ses = []
        for sg in (found.group(1), found.group(3)):
            tab = tables.get(sg)
            se = np.nan
            if tab is not None and want in tab.index:
                se = float(tab.loc[want].iloc[1]) if np.ndim(tab.loc[want]) == 1 else float(tab.loc[want].iloc[-1, 1])
            ses.append(se)
        sea, seb = ses
        if not (sea > 0 and seb > 0):
            continue
        sed = float(pw.iloc[r, 1])
        rho = 2.0 if np.isnan(sed) else (sea ** 2 + seb ** 2 - sed ** 2) / (2.0 * sea * seb)
        if rho <= 1.0 - DEGENERACY_TOL:
            continue
        rows.append(r)
        fam = f"joint_pre_{item}_allsgssame" if ispre else f"joint_{item}_allsgssame"
        if fam not in fams:
            fams.append(fam)
    return rows, fams


def withhold_degenerate(e, mode: str = "blank") -> int:
    """Withhold the inference of the flagged pairwise rows (see
    :func:`pairwise_degeneracy`): columns 2-6 of each flagged row of ``e(pwsgs)``
    are set to missing.  ``mode="blank"`` (the analytic path) also sets the
    equality tests covering them to missing; ``mode="perm"`` (the observed fit of a
    permutation run) leaves them alone.  Posts the hidden ``wdid_sgdegen`` (the
    count) and ``wdid_sgdegenact``; returns the count."""
    rows, fams = pairwise_degeneracy(e)
    if not rows:
        return 0
    e.scalar("wdid_sgdegen", len(rows))
    pw = e.matrices["pwsgs"].copy()
    for r in rows:
        pw.iloc[r, 1:6] = np.nan
    e.matrix("pwsgs", pw)
    e.macro("wdid_sgdegenact", "perm" if mode == "perm" else "blank")
    if mode != "perm":
        for fam in fams:
            if fam in e.scalars:
                e.scalar(fam, np.nan)
    return len(rows)

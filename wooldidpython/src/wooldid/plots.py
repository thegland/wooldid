"""Figures of a wooldid run, drawn from its stored results.

The Stata command draws four kinds of graph, and this module draws the same
ones with matplotlib:

* event-study plots (``makeplots``): for each event-study family of
  ``e(wdidmainresults)`` (and of each ``e(wdidsgresults_<sg>)``), the estimates by
  relative period joined by a line, their pointwise interval as a shaded area, the
  simultaneous band of ``e(esband_<family>)`` as a dashed pair when one is stored,
  the reference period(s) as zeros marked ``*`` on the axis, a dashed vertical
  line at -0.5 when there are pre-treatment periods, and a footnote naming the
  interval (``95% confidence interval``, ``95% confidence interval - percentile
  bootstrap``, ``95% randomization inference interval``; with a band ``Shaded: <the
  interval>; dashed: simultaneous band``), which ``noplotnote`` leaves out.  A
  subgroup figure shows the horizons of the full-sample family that the subgroup's
  table lacks: as a 0 joined by the line where the subgroup's dose effect there is a
  structural zero, else as a gap in the line and the shading.  Figures
  ``<family>_fullmodel`` and ``<family>_sg<sg>``;
* pre-test plots (``makeplots`` with ``pretrendtest()``): for each family whose
  expected event study after pre-testing ``e(roth_path_<family>)`` is stored, the
  estimates and their interval as in its event-study plot, and for each power level
  the hypothesized trend (dashed) and the expected path after passing the
  individual-coefficient pre-test (solid).  Figures ``<family>_pretest``;
* continuous-treatment effect plots (``makecfxplots``): one figure per matrix named
  in ``e(wdid_cfxmats)`` that realizes more than one lattice level (a dose matrix
  needs two estimated levels), the effect in each lattice bin with its interval,
  under the title and axis titles the run stored; a dose level that is a structural
  zero (its ATT was estimated) is drawn as a 0 with no interval;
* histograms of the cohort effects (``histogramcohorteffects``): one figure per
  column of ``e(histogramestimates)`` (``hist_att_i``, ``hist_ame_i``,
  ``hist_att_itime``, ``hist_ame_itime``), binned as Stata's ``histogram`` bins.

During estimation the figures are stored in ``results.figures`` under the Stata
graph names; with ``saveplots(stem)`` each is also written to a PNG file named as
the Stata command names its graph file (``.png`` for ``.gph``):
``<stem>_ES_<family>.png``, ``<stem>_ES_<family>_pretest.png`` and
``<stem>_ES_<family>_sg<sg>.png`` for the event-study plots, ``<stem>_<name>.png``
for the others, and the data behind the event-study, pre-test and
continuous-treatment plots go to ``<stem>_ES.dta``, ``<stem>_ES_pretest.dta``,
``<stem>_ES_<sgvar>_<sg>.dta`` and ``<stem>_cfx.dta``, as the Stata command writes
them.  Without ``replace`` a file that already exists is an error (``r(602)``).

The public functions (:func:`plot_event_study`, :func:`plot_pretest`,
:func:`plot_cfx`, :func:`plot_histogram`, :func:`plot_all`) draw the same figures
after the fact from any results object, including results whose inference was
replaced by ``bootstrap()`` or ``randinf()``.  matplotlib is imported only when a
figure is drawn; the figures are :class:`matplotlib.figure.Figure` objects that
belong to the results (no pyplot state), so ``fig.savefig(...)`` saves one and a
notebook shows one when it is the value of a cell.
"""

from __future__ import annotations

import os
import re
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ._errors import WooldidError
from .results import _subgroup_key

__all__ = [
    "plot_event_study",
    "plot_pretest",
    "plot_cfx",
    "plot_histogram",
    "plot_all",
    "event_study_data",
    "pretest_data",
    "cfx_data",
    "histogram_bins",
]

NAVY = "#1a476f"  # Stata's navy (RGB 26 71 111)
# the pre-test figure's colour per power level, in order (Stata's maroon, dkorange,
# forest_green, purple, teal and cranberry)
PTP_COLORS = ("#90353b", "#e37e00", "#55752f", "#800080", "#6e8e84", "#c10534")
FIGSIZE = (7.5, 4.5)
SAVE_DPI = 150
ES_XTITLE = "Time Relative to Time of Initial Treatment"
GAP = "__wdesgaprow"


# --------------------------------------------------------------------------- helpers
def _figure_class():
    """matplotlib's Figure, imported on first use."""
    try:
        from matplotlib.figure import Figure
    except ImportError as exc:  # pragma: no cover - depends on the installation
        raise ImportError("drawing the wooldid figures needs matplotlib, which is not installed") from exc
    return Figure


def _current(e) -> bool:
    """Whether the results come from the current interface (replay contract 3)."""
    return _mac(e, "wdid_replayv") == "3"


def _strofreal(v: float) -> str:
    """Stata's ``strofreal(v)`` (format ``%9.0g``) for the values a level takes."""
    if not np.isfinite(v):
        return "."
    text = f"{float(v):.7g}"
    if "e" not in text and "." in text:
        text = text.rstrip("0").rstrip(".")
    return text


def _have_matplotlib() -> bool:
    try:
        import matplotlib  # noqa: F401
    except ImportError:  # pragma: no cover - depends on the installation
        return False
    return True


def _store(results: Any):
    """The stored results (an :class:`~wooldid.results.EReturn`) of a results object."""
    return getattr(results, "e", results)


def _mac(e, name: str) -> str:
    return str(e.macros.get(name, "") or "")


def _new_axes(ax, name: str):
    """A new figure with one axes, or the figure of ``ax`` when one is given."""
    if ax is not None:
        return ax.figure, ax
    fig = _figure_class()(figsize=FIGSIZE, layout="constrained")
    fig.set_label(name)
    return fig, fig.add_subplot()


def _add_note(ax, text: str, below=None) -> None:
    """The figure's footnote (Stata's ``note()``), at the left edge of the plot area
    under the x-axis title, or under ``below`` (the legend) when given."""
    if not text:
        return
    anchor = below if below is not None else ax.xaxis.label
    note = ax.annotate(
        text,
        xy=(0, 0),
        xycoords=("axes fraction", anchor),
        xytext=(0, -6),
        textcoords="offset points",
        ha="left",
        va="top",
        fontsize="small",
        annotation_clip=False,
    )
    note.set_gid("note")


def _style(ax) -> None:
    ax.grid(True, linestyle="--", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)


def _finite(*cols: np.ndarray) -> np.ndarray:
    keep = np.ones(len(cols[0]), dtype=bool)
    for c in cols:
        keep &= np.isfinite(np.asarray(c, dtype=float))
    return keep


def _layer_line(ax, x, y, gid: str, *, break_missing: bool = False, **kw) -> None:
    """Join finite points, or retain missing ordinates to break the line at gaps."""
    keep = _finite(x) if break_missing else _finite(x, y)
    (line,) = ax.plot(np.asarray(x, float)[keep], np.asarray(y, float)[keep], **kw)
    line.set_gid(gid)
    line.set_label(gid)


def _layer_area(ax, x, lo, hi, gid: str, *, break_missing: bool = False) -> None:
    keep = _finite(x) if break_missing else _finite(x, lo, hi)
    coll = ax.fill_between(
        np.asarray(x, float)[keep],
        np.asarray(lo, float)[keep],
        np.asarray(hi, float)[keep],
        color=NAVY,
        alpha=0.5,
        linewidth=0.8,
    )
    coll.set_gid(gid)
    coll.set_label(gid)


def _isolated_intervals(lo, hi, x=None):
    """Intervals with no valid neighbor, in the plotted figure's row order."""
    valid = _finite(lo, hi)
    if x is not None:
        # Event-study reference rows may tie a horizon. Stata checks neighbors
        # among distinct horizons, and regards any interval there as sufficient.
        levels, inverse = np.unique(np.asarray(x), return_inverse=True)
        grouped = np.zeros(len(levels), dtype=bool)
        np.logical_or.at(grouped, inverse, valid)
        isolated = grouped & ~np.r_[False, grouped[:-1]] & ~np.r_[grouped[1:], False]
        return valid & isolated[inverse]
    return valid & ~np.r_[False, valid[:-1]] & ~np.r_[valid[1:], False]


def _layer_caps(ax, x, lo, hi, mask, gid: str, *, dashed: bool = False) -> None:
    """Capped interval spikes make an isolated interval visible without bridging it."""
    mask = np.asarray(mask, bool) & _finite(x, lo, hi)
    if not mask.any():
        return
    x, lo, hi = (np.asarray(v, float)[mask] for v in (x, lo, hi))
    midpoint = (lo + hi) / 2
    container = ax.errorbar(x, midpoint, yerr=np.vstack([midpoint - lo, hi - midpoint]),
                           fmt="none", capsize=3, ecolor=NAVY, alpha=1 if dashed else .5,
                           linestyle="--" if dashed else "-", zorder=1)
    for artist in container.lines[2]:
        artist.set_gid(gid)
        if dashed:
            artist.set_linestyle("--")
    for artist in container.lines[1]:
        artist.set_gid(gid + "_ends")


def _check_new(path: str, replace: bool) -> None:
    """Stata's ``confirm new file``: an existing file needs ``replace``."""
    if not replace and os.path.exists(path):
        raise WooldidError(f"file {path} already exists", rc=602)


def _es_file_name(fam: str, subgroup: Any) -> str:
    """The file name (without stem and extension) of an event-study figure, as the
    Stata command names its graph file: ``ES_<family>`` or ``ES_<family>_sg<sg>``."""
    return f"ES_{fam}" if subgroup is None else f"ES_{fam}_sg{subgroup}"


def _save_figure(fig, stem: str, name: str, replace: bool) -> None:
    """Write ``fig`` to ``<stem>_<name>.png``."""
    path = f"{stem}_{name}.png"
    _check_new(path, replace)
    try:
        fig.savefig(path, dpi=SAVE_DPI)
    except OSError as exc:
        raise WooldidError(f"file {path} could not be opened", rc=603) from exc


def _save_data(frame: pd.DataFrame, path: str, replace: bool) -> None:
    _check_new(path, replace)
    try:
        frame.to_stata(path, write_index=False)
    except OSError as exc:
        raise WooldidError(f"file {path} could not be opened", rc=603) from exc


def _int_text(v: float) -> str:
    return str(int(v)) if float(v).is_integer() else f"{v:g}"


# ------------------------------------------------------------------- event studies
def _interval_column(columns: Sequence[str], side: str) -> str:
    """The interval column of one side: ``lb_95ci``, else the only ``lb_<level>ci`` (a run
    at another level), as Stata's event-study plot finds it."""
    want = f"{side}_95ci"
    if want in columns:
        return want
    found = [c for c in columns if re.fullmatch(fr"{side}(?:_.*ci|[0-9]+(?:p[0-9]+)?)(?:_ri)?", str(c))]
    if len(found) == 1:
        return found[0]
    raise WooldidError(f"variable {want} not found", rc=111)


def _row_equations(mat: pd.DataFrame) -> np.ndarray:
    return np.array([str(r).split(":", 1)[0] if ":" in str(r) else "_" for r in mat.index], dtype=object)


# the order in which the horizons a subgroup table lacks are planted, and each dose
# family's ATT partner (Stata's wooldid_esplant)
_PLANT_ORDER = (("ES_ame", "ES_att"), ("ES_ame_it", "ES_att_it"), ("ES_att", None), ("ES_att_it", None))


def _plant(frame: pd.DataFrame, pool: pd.DataFrame) -> pd.DataFrame:
    """The horizons of the full-sample table ``pool`` that a subgroup's plot dataset
    lacks, added as rows of the families the subgroup has (Stata's
    ``wooldid_esplant``).  A dose family's horizon where the subgroup's ATT partner
    has an estimate is a structural zero (every dose-slope term there was dropped):
    its row holds the estimate 0 with no interval.  Any other such horizon is a gap,
    a row with no estimate marked in the ``__wdesgaprow`` column.  The dose families
    are done first, so a gap planted in an ATT family is never read as an estimate."""
    if "relyr" not in pool.columns:
        return frame
    peq = _row_equations(pool)
    prel = pool["relyr"].to_numpy(dtype=float)
    for fam, partner in _PLANT_ORDER:
        names = frame["rownamesvar"].to_numpy(dtype=object)
        if not np.any(names == fam):
            continue
        rel = frame["relyr"].to_numpy(dtype=float)
        have = set(rel[names == fam].tolist())
        if partner is not None:
            est = frame["estimate"].to_numpy(dtype=float)
            zero_at = set(rel[(names == partner) & np.isfinite(est)].tolist())
        else:
            zero_at = set()
        add = []
        for h in prel[(peq == fam) & np.isfinite(prel)]:
            if float(h) in have:
                continue
            have.add(float(h))
            add.append(float(h))
        if not add:
            continue
        zero = np.array([h in zero_at for h in add])
        rows = pd.DataFrame({c: np.full(len(add), np.nan) for c in frame.columns if c not in ("rownamesvar", GAP)})
        rows["relyr"] = add
        rows["estimate"] = np.where(zero, 0.0, np.nan)
        rows["rownamesvar"] = [fam] * len(add)
        rows["postperiod"] = (np.asarray(add) >= 0).astype(np.float32)
        rows[GAP] = ~zero
        frame = pd.concat([frame, rows[frame.columns]], ignore_index=True)
    frame[GAP] = frame[GAP].astype(bool)
    return frame


def _es_frame(mat: pd.DataFrame, esf: bool, esrel: int, timetrends: bool, pool: Optional[pd.DataFrame] = None):
    """The event-study plot dataset of one results matrix, as the Stata command builds
    it: the rows with a relative period, plus the reference period(s) as zeros.  With
    ``pool`` (the full-sample table, for a subgroup's table under the current
    interface) the horizons the subgroup lacks are planted first (:func:`_plant`), so
    that they count toward the axis and the reference period.

    Returns ``(frame, families, ticks, labels, lbname, ubname)``; ``frame`` holds the
    columns of the saved data file in its column order (with the interval columns
    under their stored names), then the gap marker ``__wdesgaprow``, and is sorted by
    relative period.
    """
    if "relyr" not in mat.columns:
        raise WooldidError("variable relyr not found", rc=111)
    lbname = _interval_column(list(mat.columns), "lb")
    ubname = _interval_column(list(mat.columns), "ub")
    eqs = _row_equations(mat)
    relyr = mat["relyr"].to_numpy(dtype=float)
    keep = np.isfinite(relyr)
    families = sorted(set(eqs[keep]))
    order = [c for c in mat.columns if c in ("estimate", lbname, ubname, "relyr")]
    frame = pd.DataFrame({c: mat[c].to_numpy(dtype=float)[keep] for c in order})
    frame["rownamesvar"] = list(eqs[keep])
    with np.errstate(invalid="ignore"):
        frame["postperiod"] = (frame["relyr"].to_numpy() >= 0).astype(np.float32)
    frame[GAP] = np.zeros(len(frame), dtype=bool)
    if pool is not None:
        frame = _plant(frame, pool)
    rel = frame["relyr"].to_numpy(dtype=float)
    present = bool(len(rel))
    if present:
        lo, hi = float(np.min(rel)), float(np.max(rel))
    else:
        lo = hi = np.nan
    if not esf:
        refs = [lo - 1]
        ticks = [lo - 1] + (list(np.arange(lo, hi + 1)) if present else [])
        labels = ["*"] + [_int_text(v) for v in ticks[1:]]
    else:
        refs = [float(esrel) - 1, float(esrel)] if timetrends else [float(esrel)]
        start = min([lo] + refs) if present else min(refs)
        ticks = list(np.arange(start, hi + 1)) if present else []
        labels = [_int_text(v) + ("*" if v in refs else "") for v in ticks]
    extra = pd.DataFrame({c: [0.0] * len(refs) for c in order})
    extra["relyr"] = refs
    extra["rownamesvar"] = ["reference"] * len(refs)
    extra["postperiod"] = np.full(len(refs), np.nan, dtype=np.float32)
    extra[GAP] = np.zeros(len(refs), dtype=bool)
    frame = pd.concat([frame, extra], ignore_index=True)
    frame["postperiod"] = frame["postperiod"].astype(np.float32)
    frame[GAP] = frame[GAP].astype(bool)
    frame = frame.sort_values("relyr", kind="stable").reset_index(drop=True)
    return frame, families, ticks, labels, lbname, ubname


def _saved(frame: pd.DataFrame) -> pd.DataFrame:
    """A plot dataset as the saved file holds it: without the working gap marker."""
    return frame.drop(columns=[GAP], errors="ignore")


def _es_texts(e, subgroup: Any = None) -> Dict[str, str]:
    """The y-axis text of each family (``ATT Effects``, ``AME Semi-elasticities (dyex)`` ...)."""
    poisson = _mac(e, "wdid_poisson") == "poisson"
    current = _mac(e, "wdid_replayv") == "3"
    if current:
        cet = _mac(e, "wdid_cetype")
        effects = "Effects (log points)" if poisson and subgroup is None else "Effects"
        dose = ("Elasticities (dyex)" if poisson else "Semi-elasticities (dyex)") if cet == "dyex" else effects
        return {"att": f"ATT {effects}", "att_it": f"ATT_it {effects}", "ame": f"AME {dose}", "ame_it": f"AME_it {dose}"}
    elas = "Effects (log points)" if poisson else "Effects"
    if _mac(e, "wdid_vcespec").startswith("Ibragimov-Muller"):
        elas = (elas + " (equal-weighted cluster means)").replace(") (", "; ", 1)
    cet = _mac(e, "wdid_cetype")
    elas2 = "Semi-elasticities (dyex)" if cet == "dyex" else "Effects"
    if poisson:
        elas2 = "Elasticities (dyex)" if cet == "dyex" else "Semi-elasticities (dydx)"
    return {"att": f"ATT {elas}", "att_it": f"ATT_it {elas}", "ame": f"AME {elas2}", "ame_it": f"AME_it {elas2}"}


def _es_settings(e) -> Tuple[bool, int, bool]:
    esf = _mac(e, "estimate_type") == "fixed_reference_period"
    try:
        esrel = int(float(_mac(e, "wdid_esrel") or -1))
    except ValueError:
        esrel = -1
    return esf, esrel, _mac(e, "wdid_timetrends") == "timetrends"


def _es_xline(e) -> bool:
    """Whether the dashed line at -0.5 is drawn: when the main table's plot data,
    reference rows included, reach below zero (the subgroup figures share it)."""
    main = e.matrices.get("wdidmainresults")
    if main is None:
        return False
    frame = _es_frame(main, *_es_settings(e))[0]
    rel = frame["relyr"].to_numpy(dtype=float)
    rel = rel[np.isfinite(rel)]
    return bool(rel.size and rel.min() < 0)


def _band(e, fam: str, sfx: str, frame: pd.DataFrame) -> Optional[Tuple[np.ndarray, np.ndarray]]:
    """The stored simultaneous band of a family on the plot rows, or None without one."""
    wsb = e.matrices.get(f"esband_{fam}{sfx}")
    if wsb is None or wsb.shape[0] < 3:
        return None
    w = wsb.to_numpy(dtype=float)
    lo = np.full(len(frame), np.nan)
    hi = np.full(len(frame), np.nan)
    rows = (frame["rownamesvar"] == f"ES_{fam}").to_numpy()
    rel = frame["relyr"].to_numpy(dtype=float)
    for c in range(w.shape[1]):
        hit = rows & (rel == w[2, c])
        lo[hit] = w[0, c]
        hi[hit] = w[1, c]
    if not np.any(np.isfinite(lo) & np.isfinite(hi)):
        return None
    ref = (frame["rownamesvar"] == "reference").to_numpy()
    lo[ref] = 0.0
    hi[ref] = 0.0
    return lo, hi


def _es_table(e, subgroup: Any) -> Tuple[pd.DataFrame, str, str]:
    """(results matrix, band suffix, title) of the full sample or of one subgroup."""
    def public_columns(mat):
        if _mac(e, "wdid_replayv") != "3":
            return mat
        return mat.rename(columns=lambda c: re.sub(r"^(lb|ub)_([0-9p]+)ci", r"\1\2", str(c)))

    if subgroup is None:
        mat = e.matrices.get("wdidmainresults")
        if mat is None:
            raise WooldidError("Error: compatible stored results not found.", rc=301)
        return public_columns(mat), "", ""
    sg = _subgroup_key(subgroup)
    mat = e.matrices.get(f"wdidsgresults_{sg}")
    if mat is None:
        raise ValueError(f"no stored results for subgroup {sg}")
    return public_columns(mat), f"_s{sg}", f"{_mac(e, 'wdid_sgvar')} == {sg}"


def _es_plot_frame(e, subgroup: Any):
    """The plot dataset of the full sample or of one subgroup, with the horizons a
    subgroup's table lacks planted under the current interface: ``(frame, families,
    ticks, labels, lbname, ubname, band suffix, title)``."""
    mat, sfx, title = _es_table(e, subgroup)
    pool = _es_table(e, None)[0] if subgroup is not None and _current(e) else None
    return _es_frame(mat, *_es_settings(e), pool=pool) + (sfx, title)


def event_study_data(results: Any, subgroup: Any = None) -> pd.DataFrame:
    """The data behind the event-study plots of the full sample (or of one subgroup):
    the rows of every family with a relative period plus the reference period(s), and
    in a subgroup's data the horizons of the full sample that the subgroup lacks, as
    ``saveplots()`` writes them to ``<stem>_ES.dta`` (``<stem>_ES_<sgvar>_<sg>.dta``)."""
    e = _store(results)
    return _saved(_es_plot_frame(e, subgroup)[0])


def _interval_text(e) -> str:
    """What the shaded interval is: ``95% confidence interval``, ``90% confidence
    interval - percentile bootstrap``, ``95% randomization inference interval`` ..."""
    level = _strofreal(e.scalars.get("level", np.nan))
    # randinf() draws its figures before its results take their public ri_ names
    if _mac(e, "ri_method") or _mac(e, "perm_method"):
        return f"{level}% randomization inference interval"
    method = _mac(e, "boot_method")
    if not method:
        return f"{level}% confidence interval"
    kind = "Bayesian bootstrap" if method == "bayes" else "bootstrap"
    citype = _mac(e, "boot_citype")
    if citype == "bc":
        kind = f"bias-corrected {kind}"
    elif citype == "bca":
        kind = f"bias-corrected and accelerated {kind}"
    elif citype == "wald":
        kind = f"{kind} standard error"
    else:
        kind = f"percentile {kind}"
    return f"{level}% confidence interval - {kind}"


def _es_note(e, lo: np.ndarray, hi: np.ndarray, famrows: np.ndarray, band: bool, show: bool) -> str:
    """The footnote of an event-study figure (Stata's ``wooldid_esnote``): the shaded
    interval, and the simultaneous band when the figure draws one; empty under
    ``noplotnote``, before the current interface, and when no row of the family has
    both bounds (so a figure that draws no interval names none)."""
    if not show or not _current(e) or not np.any(np.asarray(famrows, bool) & _finite(lo, hi)):
        return ""
    text = _interval_text(e)
    return f"Shaded: {text}; dashed: simultaneous band" if band else text


def _es_layers(ax, x, b, lo, hi, famrows, gaprows, band, current: bool) -> None:
    """The estimate, interval and band layers of an event-study figure.  A family
    with an interval at some horizon and, at another, an estimate without one (or a
    planted gap) is drawn broken (Stata's ``wooldid_esgap``): line, shading and band
    stop at each horizon without the value, and an interval with no neighbouring
    interval gets a capped spike (the band one too, dashed)."""
    estimated = famrows & _finite(b)
    valid = _finite(lo, hi)
    gap = bool(np.any(estimated & ~valid)) or (current and bool(np.any(gaprows)))
    mixed = current and bool(np.any(estimated & valid)) and gap
    isolated = _isolated_intervals(lo, hi, x) & famrows
    if mixed:
        _layer_caps(ax, x, lo, hi, isolated, "interval_caps")
        if band is not None:
            _layer_caps(ax, x, band[0], band[1], isolated, "band_caps", dashed=True)
    _layer_line(ax, x, b, "estimate", break_missing=mixed, color=NAVY, marker="o", markersize=4, zorder=3)
    _layer_area(ax, x, lo, hi, "interval", break_missing=mixed)
    if band is not None:
        _layer_line(ax, x, band[0], "band_lower", break_missing=mixed, color=NAVY, linestyle="--", linewidth=1.2)
        _layer_line(ax, x, band[1], "band_upper", break_missing=mixed, color=NAVY, linestyle="--", linewidth=1.2)


def _es_axes(ax, e, fam: str, subgroup: Any, xline: bool, ticks, labels, title: str) -> None:
    if xline:
        line = ax.axvline(-0.5, linestyle="--", color="black", linewidth=1.0)
        line.set_gid("onset_line")
    ax.set_xlabel(ES_XTITLE)
    text = _es_texts(e, subgroup).get(fam, "")
    ax.set_ylabel(f"{text} on {_mac(e, 'depvar')} by Horizon")
    if ticks:
        ax.set_xticks([float(t) for t in ticks])
        ax.set_xticklabels(labels)
    if title:
        ax.set_title(title)
    _style(ax)


def _draw_es(e, fam: str, subgroup: Any, xline: bool, name: str, ax=None, note: bool = True):
    frame, families, ticks, labels, lbname, ubname, sfx, title = _es_plot_frame(e, subgroup)
    if f"ES_{fam}" not in families:
        raise ValueError(f"no event-study rows for {fam}" + ("" if subgroup is None else f" in subgroup {subgroup}"))
    owned = ax is None
    fig, ax = _new_axes(ax, name)
    band = _band(e, fam, sfx, frame)
    sel = frame["rownamesvar"].isin(["reference", f"ES_{fam}"]).to_numpy()
    sub = frame[sel]
    x = sub["relyr"].to_numpy(dtype=float)
    b = sub["estimate"].to_numpy(dtype=float)
    lo, hi = sub[lbname].to_numpy(dtype=float), sub[ubname].to_numpy(dtype=float)
    famrows = sub["rownamesvar"].eq(f"ES_{fam}").to_numpy()
    gaprows = sub[GAP].to_numpy(dtype=bool) & famrows
    if band is not None:
        band = (band[0][sel], band[1][sel])
    _es_layers(ax, x, b, lo, hi, famrows, gaprows, band, _current(e))
    _es_axes(ax, e, fam, subgroup, xline, ticks, labels, title)
    _place_note(fig, ax, _es_note(e, lo, hi, famrows, band is not None, note), owned)
    return fig


NOTE_STRIP = 0.22  # inches kept free at the bottom of a figure for its footnote


def _note_strip(fig, text: str) -> float:
    """Keep a strip at the bottom of a figure this module created free of the layout,
    for the footnote ``text`` (none when it is empty); returns its height as a fraction
    of the figure."""
    if not text:
        return 0.0
    strip = NOTE_STRIP / fig.get_figheight()
    engine = fig.get_layout_engine()
    if engine is not None and hasattr(engine, "set"):
        engine.set(rect=(0, strip, 1, 1 - strip))
    return strip


def _place_note(fig, ax, text: str, owned: bool, below=None) -> None:
    """The footnote: at the bottom of a figure this module created, in the strip
    :func:`_note_strip` keeps free; under the x-axis title (or ``below``) on a
    caller's axes."""
    if not text:
        return
    if not owned:
        _add_note(ax, text, below=below)
        return
    _note_strip(fig, text)
    note = ax.annotate(
        text,
        xy=(0, 0.012),
        xycoords=("axes fraction", "figure fraction"),
        ha="left",
        va="bottom",
        fontsize="small",
        annotation_clip=False,
    )
    note.set_in_layout(False)
    note.set_gid("note")


def plot_event_study(results: Any, estimand: str = "att", subgroup: Any = None, ax=None, note: bool = True):
    """The event-study plot of one family (``att``, ``att_it``, ``ame``, ``ame_it``) of
    the full sample or, with ``subgroup``, of one subgroup.

    Draws what the Stata command's ``makeplots`` draws: the estimates by relative
    period with their intervals as stored (bootstrap or randomization inference
    intervals when the run used them), the simultaneous band when one is stored, the
    reference period(s) as zeros marked ``*``, the dashed line at -0.5, and the
    footnote naming the interval (``note=False`` leaves it out, as ``noplotnote``
    does).  Returns the figure (the figure of ``ax`` when an axes is given).
    """
    e = _store(results)
    if subgroup is not None:
        subgroup = _subgroup_key(subgroup)
    name = f"{estimand}_fullmodel" if subgroup is None else f"{estimand}_sg{subgroup}"
    return _draw_es(e, estimand, subgroup, _es_xline(e), name, ax=ax, note=note)


# --------------------------------------------------------------- pre-test plots
def _ptp_frame(e, fam: str) -> Optional[pd.DataFrame]:
    """The plot data of one family's pre-test figure, from ``e(roth_path_<family>)``:
    ``rownamesvar`` (the family's row equation on every row), then the matrix's columns
    (``relyr estimate lb ub trend_p<level> after_p<level> ...``).  Under timetrends
    the second normalized period, the one before the reference, is added as a zero
    when the matrix lacks it, as the event-study figure draws it."""
    path = e.matrices.get(f"roth_path_{fam}")
    if path is None:
        return None
    cols = [str(c) for c in path.columns]
    m = path.to_numpy(dtype=float)
    _, esrel, timetrends = _es_settings(e)
    ref = float(esrel)
    if timetrends and m.shape[0] and m.shape[1] >= 4:
        r0 = np.flatnonzero(m[:, 0] == ref)
        if r0.size and not np.any(m[:, 0] == ref - 1):
            zero = np.full((1, m.shape[1]), np.nan)
            zero[0, 0] = ref - 1
            zero[0, 1:4] = 0.0
            k = int(r0[-1])
            m = np.vstack([m[:k], zero, m[k:]])
    frame = pd.DataFrame(m, columns=cols)
    frame.insert(0, "rownamesvar", f"ES_{fam}")
    return frame


def _ptp_families(e) -> List[str]:
    """The families with a pre-test figure, in the order the figures are drawn."""
    main = e.matrices.get("wdidmainresults")
    if main is None or "relyr" not in main.columns:
        return []
    rel = main["relyr"].to_numpy(dtype=float)
    eqs = sorted(set(_row_equations(main)[np.isfinite(rel)]))
    fams = [eq[3:] if eq.startswith("ES_") else eq for eq in eqs]
    return [f for f in fams if f"roth_path_{f}" in e.matrices]


def pretest_data(results: Any) -> pd.DataFrame:
    """The data behind the pre-test plots, one block of rows per family in drawing
    order, as ``saveplots()`` writes it to ``<stem>_ES_pretest.dta``: ``rownamesvar``
    (the family's row equation, ``ES_att`` ...), ``relyr``, ``estimate``, ``lb``,
    ``ub`` and the trend and expected-path columns of each power level."""
    e = _store(results)
    blocks = [_ptp_frame(e, f) for f in _ptp_families(e)]
    blocks = [b for b in blocks if b is not None]
    if not blocks:
        return pd.DataFrame({"rownamesvar": pd.Series(dtype=object)})
    return pd.concat(blocks, ignore_index=True)


def _legend_rows(entries: List[Tuple[Any, str]], holes: Sequence[int], cols: int):
    """Handles and labels in matplotlib's column-major legend order for a legend that
    Stata fills row by row in ``cols`` columns with empty slots at the 1-based
    positions ``holes``."""
    from matplotlib.lines import Line2D

    def blank():
        return Line2D([], [], linestyle="none", marker="none")

    slots: List[Tuple[Any, str]] = list(entries)
    for h in sorted(holes):
        if h - 1 <= len(slots):
            slots.insert(h - 1, (blank(), ""))
    rows = -(-len(slots) // cols)
    slots += [(blank(), "")] * (rows * cols - len(slots))
    ordered = [slots[r * cols + c] for c in range(cols) for r in range(rows)]
    return [h for h, _ in ordered], [t for _, t in ordered]


def _draw_ptp(e, fam: str, xline: bool, name: str, ax=None, note: bool = True):
    """One family's pre-test figure (Stata's ``wooldid_esptp``)."""
    data = _ptp_frame(e, fam)
    if data is None:
        raise ValueError(f"no expected event study after pre-testing for {fam} (pretrendtest())")
    _, esrel, timetrends = _es_settings(e)
    frame = data.copy()
    x = frame["relyr"].to_numpy(dtype=float)
    ref = (x == esrel) | (timetrends & (x == esrel - 1))
    frame.loc[ref, "rownamesvar"] = "reference"
    frame[GAP] = False
    ticks, labels = _es_frame(_es_table(e, None)[0], *_es_settings(e))[2:4]
    owned = ax is None
    fig, ax = _new_axes(ax, name)
    band = _band(e, fam, "", frame)
    b = frame["estimate"].to_numpy(dtype=float)
    lo, hi = frame["lb"].to_numpy(dtype=float), frame["ub"].to_numpy(dtype=float)
    famrows = (frame["rownamesvar"] == f"ES_{fam}").to_numpy()
    _es_layers(ax, x, b, lo, hi, famrows, np.zeros(len(frame), bool), band, True)
    estimate = next(a for a in ax.get_lines() if a.get_gid() == "estimate")
    entries: List[Tuple[Any, str]] = [(estimate, "Estimate")]
    q = 0
    for col in frame.columns:
        if not str(col).startswith("trend_p"):
            continue
        lev = str(col)[7:]
        color = PTP_COLORS[q % len(PTP_COLORS)]
        q += 1
        for kind, style, label in (("trend", "--", "Trend"), ("after", "-", "Expected after passing")):
            col_name = f"{kind}_p{lev}"
            if col_name not in frame.columns:
                continue
            y = frame[col_name].to_numpy(dtype=float)
            if not np.any(np.isfinite(y)):
                continue
            _layer_line(ax, x, y, col_name, color=color, linestyle=style, linewidth=1.2)
            line = next(a for a in ax.get_lines() if a.get_gid() == col_name)
            entries.append((line, f"{label} ({lev}% power)"))
    _es_axes(ax, e, fam, None, xline, ticks, labels, "")
    handles, texts = _legend_rows(entries, holes=[2], cols=2)
    text = _es_note(e, lo, hi, famrows, band is not None, note)
    if owned:
        # the legend below the plot, lifted clear of the footnote's strip
        import matplotlib as mpl
        from matplotlib.font_manager import FontProperties

        strip = _note_strip(fig, text) * fig.get_figheight() * 72
        size = FontProperties(size=mpl.rcParams["legend.fontsize"]).get_size_in_points()
        legend = fig.legend(handles, texts, loc="outside lower center", ncols=2, frameon=False,
                            borderaxespad=max(strip / size, mpl.rcParams["legend.borderaxespad"]))
    else:
        legend = ax.legend(handles, texts, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=2, frameon=False)
    legend.set_gid("legend")
    _place_note(fig, ax, text, owned, below=legend)
    return fig


def plot_pretest(results: Any, estimand: str = "att", ax=None, note: bool = True):
    """The pre-test plot of one family (``att``, ``att_it``, ...) of a run with
    ``pretrendtest()``: the estimates and their interval (and the simultaneous band
    when one is stored) as in the family's event-study plot, and for each power level
    the hypothesized trend at its minimum detectable trend (dashed) and the expected
    event study after passing the individual-coefficient pre-test (solid), drawn from
    ``e(roth_path_<family>)``, with a legend below and the footnote naming the
    interval (``note=False`` leaves it out).  Returns the figure."""
    e = _store(results)
    return _draw_ptp(e, estimand, _es_xline(e), f"{estimand}_pretest", ax=ax, note=note)


def _es_figures(e, note: bool = True) -> List[Tuple[str, str, Any, Optional[pd.DataFrame], Optional[str]]]:
    """Every event-study figure in the Stata command's order, with the data file each
    table's figures are followed by: (graph name, file name, figure or None, data, data
    file suffix).  A family's pre-test figure follows its full-sample figure, and the
    pre-test data file follows the full-sample data file."""
    out: List[Tuple[str, str, Any, Optional[pd.DataFrame], Optional[str]]] = []
    main = e.matrices.get("wdidmainresults")
    if main is None:
        return out
    xline = _es_xline(e)
    tables: List[Any] = [None]
    sgvar = _mac(e, "wdid_sgvar")
    if sgvar:
        for sg in _mac(e, "wdid_sglist").split():
            if e.matrices.get(f"wdidsgresults_{sg}") is not None:
                tables.append(sg)
    ptp = _ptp_families(e) if _current(e) else []
    for sg in tables:
        frame, families = _es_plot_frame(e, sg)[:2]
        for eq in families:
            fam = eq[3:] if eq.startswith("ES_") else eq
            name = f"{fam}_fullmodel" if sg is None else f"{fam}_sg{sg}"
            out.append((name, _es_file_name(fam, sg), _draw_es(e, fam, sg, xline, name, note=note), None, None))
            if sg is None and fam in ptp:
                pname = f"{fam}_pretest"
                out.append((pname, f"ES_{fam}_pretest", _draw_ptp(e, fam, xline, pname, note=note), None, None))
        out.append(("", "", None, _saved(frame), "ES" if sg is None else f"ES_{sgvar}_{sg}"))
        if sg is None and ptp:
            out.append(("", "", None, pretest_data(e), "ES_pretest"))
    return out


def _has_event_study(e) -> bool:
    b = e.matrices.get("b")
    return b is not None and any("ES_" in str(c) for c in b.columns)


# --------------------------------------------------------- continuous-treatment plots
_LATTICE_ROW = re.compile(r"^lattice_([0-9]+)$")


def cfx_data(results: Any) -> pd.DataFrame:
    """The data behind the continuous-treatment effect plots, one block of rows per
    matrix of ``e(wdid_cfxmats)`` sorted by lattice bin, as ``saveplots()`` writes it
    to ``<stem>_cfx.dta`` (columns ``matname lattice b se p ll ul``)."""
    e = _store(results)
    blocks = [_cfx_block(e, nm) for nm in _mac(e, "wdid_cfxmats").split()]
    blocks = [b for b in blocks if b is not None]
    cols = ["matname", "lattice", "b", "se", "p", "ll", "ul"]
    if not blocks:
        return pd.DataFrame({c: pd.Series(dtype=object if c == "matname" else float) for c in cols})
    return pd.concat(blocks, ignore_index=True)[cols]


def _cfxfig(mat: pd.DataFrame, ame: bool) -> int:
    """Whether a continuous-treatment plot matrix gets a figure (Stata's
    ``wooldid_cfxfig``), from its row count and its estimates: 0 for none (one row, a
    plot that realizes a single lattice level; or a dose matrix with fewer than two
    estimates), 2 for a dose matrix with at least two estimated rows and at least one
    without (drawn with gaps), 1 otherwise."""
    if mat.shape[0] <= 1:
        return 0
    if not ame:
        return 1
    b = mat.to_numpy(dtype=float)[:, 0] if mat.shape[1] else np.full(mat.shape[0], np.nan)
    estimated = int(np.sum(np.isfinite(b)))
    if estimated < 2:
        return 0
    return 2 if estimated < mat.shape[0] else 1


def _cfx_zero(e, nm: str, mat: pd.DataFrame, b: np.ndarray) -> np.ndarray:
    """A dose plot's estimates with each structural-zero level set to 0 (Stata's
    ``wooldid_cfxsz``): in a dose matrix drawn with gaps, a level with no estimate
    whose ATT (the same row of ``cfxatt<suffix>``) was estimated had its dose margin
    computed and left out because no dose-slope term there survived.  A level whose
    ATT has no estimate either stays a gap."""
    if not nm.startswith("cfxame") or _cfxfig(mat, True) != 2:
        return b
    att = e.matrices.get("cfxatt" + nm[6:])
    if att is None or not att.shape[1]:
        return b
    atb = dict(zip((str(r) for r in att.index), att.to_numpy(dtype=float)[:, 0]))
    b = b.copy()
    for r, rt in enumerate(mat.index):
        if not np.isfinite(b[r]) and np.isfinite(atb.get(str(rt), np.nan)):
            b[r] = 0.0
    return b


def _cfx_block(e, nm: str) -> Optional[pd.DataFrame]:
    mat = e.matrices.get(nm)
    if mat is None:
        return None
    m = mat.to_numpy(dtype=float)
    n = m.shape[0]
    lattice = np.full(n, np.nan)
    for r, rt in enumerate(mat.index):
        hit = _LATTICE_ROW.match(str(rt))
        if hit:
            lattice[r] = float(hit.group(1))
    full = m.shape[1] >= 6
    nan = np.full(n, np.nan)
    b = m[:, 0] if m.shape[1] else nan
    if _current(e):
        b = _cfx_zero(e, nm, mat, b)
    frame = pd.DataFrame(
        {
            "matname": [nm] * n,
            "lattice": lattice,
            "b": b,
            "se": m[:, 1] if full else nan,
            "p": m[:, 3] if full else nan,
            "ll": m[:, 4] if full else nan,
            "ul": m[:, 5] if full else nan,
        }
    )
    return frame.sort_values("lattice", kind="stable", na_position="last").reset_index(drop=True)


def _cfx_xtitle(e, data: Optional[pd.DataFrame] = None) -> str:
    """The x-axis title: the one the run stored, else the lattice variable's name."""
    hit = re.fullmatch(r'\s*xtitle\("(.*)"\)\s*', _mac(e, "wdid_cfxxt"))
    if hit:
        return hit.group(1)
    latvar = _mac(e, "wdid_cfxlatvar")
    if latvar and (data is None or latvar in data.columns):
        return latvar
    return "lattice"


def _cfx_levels(e) -> List[float]:
    levels = set()
    for nm in _mac(e, "wdid_cfxmats").split():
        mat = e.matrices.get(nm)
        if mat is None:
            continue
        for rt in mat.index:
            hit = _LATTICE_ROW.match(str(rt))
            if hit:
                levels.add(float(hit.group(1)))
    return sorted(levels)


def _draw_cfx(e, nm: str, k: int, xtitle: str, levels: List[float], labels: Optional[Mapping[float, str]], ax=None):
    block = _cfx_block(e, nm)
    if block is None:
        raise ValueError(f"matrix e({nm}) not found")
    fig, ax = _new_axes(ax, nm)
    x = block["lattice"].to_numpy(dtype=float)
    b = block["b"].to_numpy(dtype=float)
    ll = block["ll"].to_numpy(dtype=float)
    ul = block["ul"].to_numpy(dtype=float)
    valid = _finite(ll, ul)
    estimated = _finite(b)
    mixed = _mac(e, "wdid_replayv") == "3" and (
        np.any(~estimated) or (np.any(estimated & valid) and np.any(estimated & ~valid))
    )
    if mixed:
        _layer_caps(ax, x, ll, ul, _isolated_intervals(ll, ul), "interval_caps")
    if np.any(_finite(ll, ul, b)):
        _layer_area(ax, x, ll, ul, "interval", break_missing=mixed)
    _layer_line(ax, x, b, "estimate", break_missing=mixed, color=NAVY, marker="o", markersize=4, zorder=3)
    ax.set_xlabel(xtitle)
    ax.set_ylabel(_mac(e, f"wdid_cfxytx{k}"))
    ax.set_title(_mac(e, f"wdid_cfxttl{k}"))
    if levels:
        ax.set_xticks(levels)
        ax.set_xticklabels([(labels or {}).get(v, _int_text(v)) for v in levels])
    _style(ax)
    return fig


def plot_cfx(results: Any, name: Optional[str] = None, value_labels: Optional[Mapping[float, str]] = None, ax=None):
    """One continuous-treatment effect plot: the effects in each lattice bin stored in
    ``e(<name>)`` (one of ``e(wdid_cfxmats)``, for example ``cfxatt_cfxpost`` or
    ``cfxame_relyr1_sg2``; the first ATT plot when ``name`` is omitted), with their
    interval when the matrix has one, under the titles the run stored.

    ``value_labels`` maps lattice bins to tick labels (the Stata command uses the
    lattice variable's value labels, which a data frame does not carry: a column read
    with ``pandas.read_stata(..., convert_categoricals=False)`` holds the values alone).
    Returns the figure.
    """
    e = _store(results)
    names = _mac(e, "wdid_cfxmats").split()
    if not names:
        raise ValueError("the results hold no continuous treatment effects plot data (makecfxplots)")
    if name is None:
        name = next((n for n in names if n.startswith("cfxatt")), names[0])
    if name not in names:
        raise ValueError(f"{name} is not one of the plot matrices: {' '.join(names)}")
    k = names.index(name) + 1
    return _draw_cfx(e, name, k, _cfx_xtitle(e), _cfx_levels(e), value_labels, ax=ax)


def _cfx_plan(e, mode: str) -> List[Tuple[str, int, bool]]:
    """The continuous-treatment figures in drawing order, as ``(matrix name, position
    in e(wdid_cfxmats), drawn now)``.

    ``mode`` is ``"engine"`` (after ``bootstrap()`` or ``randinf()``, and after the
    fact: every posted matrix that gets a figure, in matrix order) or ``"analytic"``
    (during an analytic run: each case's ATT plot, then its AME plot; under the
    current interface a dose plot with gaps is drawn after the event-study figures,
    and is listed with ``drawn now`` False at the place where its file is checked).
    """
    names = _mac(e, "wdid_cfxmats").split()
    current = _current(e)
    plan: List[Tuple[str, int, bool]] = []
    if mode == "analytic":
        order: List[int] = []
        for j in range(0, len(names), 2):
            order += [j + 1, j] if j + 1 < len(names) else [j]
    else:
        order = list(range(len(names)))
    for j in order:
        nm = names[j]
        mat = e.matrices.get(nm)
        if mat is None:
            continue
        if not current:
            plan.append((nm, j + 1, True))
            continue
        fig = _cfxfig(mat, nm.startswith("cfxame"))
        if fig == 0:
            continue
        plan.append((nm, j + 1, not (mode == "analytic" and fig == 2)))
    return plan


def _cfx_figures(e, data: Optional[pd.DataFrame], analytic: bool) -> List[Tuple[str, Any]]:
    """Every continuous-treatment figure in drawing order (see :func:`_cfx_plan`)."""
    xtitle = _cfx_xtitle(e, data)
    levels = _cfx_levels(e)
    plan = _cfx_plan(e, "analytic" if analytic else "engine")
    return [(nm, _draw_cfx(e, nm, k, xtitle, levels, None)) for nm, k, _ in plan]


# --------------------------------------------------------------------- histograms
_HIST_TITLES = {
    "att_i": "Cohort-Specific Average Treatment Effects",
    "ame_i": "Cohort-Specific Average Marginal Treatment {}",
    "att_itime": "Cohort-Specific i-t Cell Average Treatment Effects",
    "ame_itime": "Cohort-Specific i-t Cell Average Marginal Treatment {}",
}


def _ceffecttype(e) -> str:
    cet = _mac(e, "wdid_cetype")
    text = "Semi-elasticities (dyex)" if cet == "dyex" else "Effects"
    if _mac(e, "wdid_poisson") == "poisson" and _mac(e, "wdid_contreat"):
        text = "Elasticities (dyex)" if cet == "dyex" else "Semi-elasticities (dydx)"
        if _mac(e, "wdid_replayv") == "3" and cet != "dyex":
            text = "Effects"  # the current command names only the dyex operator
    return text


def histogram_bins(values: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float]:
    """Stata's ``histogram v, frequency`` bins as wooldid asks for them (20 bins below 100
    values, else the default ``int(min(sqrt(N), 10 log10(N)))``; a single distinct value
    gets one bin of width 1): ``(centers, counts, width)`` of the non-empty bins."""
    v = np.asarray(values, dtype=float)
    # wooldid asks for 20 bins when the matrix has fewer than 100 rows (missing ones
    # included, as Stata's _N counts them); histogram's own default counts the values
    rows = v.size
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.zeros(0), np.zeros(0), 0.0
    n = v.size
    lo, hi = float(v.min()), float(v.max())
    if lo == hi:
        width, nbin = 1.0, 1
    else:
        nbin = 20 if rows < 100 else max(1, int(min(np.sqrt(n), 10 * np.log10(n))))
        width = (hi - lo) / nbin
    k = np.floor((v - lo) / width)
    k[k < 0] = 0
    k[k == nbin] = nbin - 1
    bins, counts = np.unique(k, return_counts=True)
    return lo + width / 2 + width * bins, counts.astype(float), width


def _draw_hist(e, col: str, ax=None):
    mat = e.matrices.get("histogramestimates")
    if mat is None or col not in mat.columns:
        raise ValueError(f"no stored cohort effects for {col} (histogramcohorteffects)")
    name = f"hist_{col}"
    fig, ax = _new_axes(ax, name)
    centers, counts, width = histogram_bins(mat[col].to_numpy(dtype=float))
    bars = ax.bar(centers, counts, width=width * 0.95, color=NAVY, edgecolor=NAVY, linewidth=0.5, label="frequency")
    for patch in bars.patches:
        patch.set_gid("bar")
    ax.set_xlabel(_HIST_TITLES[col].format(_ceffecttype(e)))
    ax.set_ylabel("Frequency")
    _style(ax)
    return fig


def plot_histogram(results: Any, column: str = "att_i", ax=None):
    """The histogram of the cohort effects in one column of ``e(histogramestimates)``
    (``att_i``, ``ame_i``, ``att_itime``, ``ame_itime``), with Stata's bins and
    frequency scale.  Returns the figure."""
    if column not in _HIST_TITLES:
        raise ValueError(f"column must be one of {', '.join(_HIST_TITLES)}")
    return _draw_hist(_store(results), column, ax=ax)


def _hist_figures(e) -> List[Tuple[str, Any]]:
    mat = e.matrices.get("histogramestimates")
    if mat is None:
        return []
    return [(f"hist_{c}", _draw_hist(e, c)) for c in _HIST_TITLES if c in mat.columns]


def plot_all(results: Any, note: bool = True) -> Dict[str, Any]:
    """Every figure the stored results support, under the Stata graph names: the
    histograms, the continuous-treatment effect plots and the event-study plots with
    the pre-test plots (``note=False`` leaves out the event-study footnotes)."""
    e = _store(results)
    figs: Dict[str, Any] = {}
    for name, fig in _hist_figures(e):
        figs[name] = fig
    for name, fig in _cfx_figures(e, None, analytic=False):
        figs[name] = fig
    if _has_event_study(e):
        for name, _, fig, _, _ in _es_figures(e, note=note):
            if fig is not None:
                figs[name] = fig
    return figs


# ------------------------------------------------------------ during estimation
def _explicit(o) -> bool:
    return bool(o.makeplots or o.makecfxplots or o.saveplots)


def _replace(o) -> bool:
    return bool(o.saveplotsrep) if getattr(o, "current_syntax", False) else bool(o.replace)


def _show_note(o) -> bool:
    return not getattr(o, "noplotnote", False)


def draw(run) -> None:
    """Draw (and with ``saveplots()`` save) the figures of an estimation, in the order
    of the Stata command.  The histograms are drawn on every observed run; under
    ``bootstrap()`` and ``randinf()`` the event-study and continuous-treatment figures
    wait for the replications (:func:`draw_after_replications`), so that they show the
    replaced intervals.  On an analytic run a dose plot with gaps is drawn after the
    event-study figures (its file is checked at its place among the others)."""
    o = run.o
    if not _explicit(o) and not _have_matplotlib():
        # histogramcohorteffects alone: the matrix is the result, the figure is extra
        return
    e = run.e
    figures = run.res.figures
    stem = o.saveplots or ""
    replace = _replace(o)
    if o.histogramcohorteffects:
        for name, fig in _hist_figures(e):
            figures[name] = fig
            if stem:
                _save_figure(fig, stem, name, replace)
    if o.bootstrap or o.permute:
        return
    later: List[Tuple[str, int]] = []
    if o.makecfxplots:
        xtitle = _cfx_xtitle(e, run.data)
        levels = _cfx_levels(e)
        for name, k, now in _cfx_plan(e, "analytic"):
            if not now:
                if stem:
                    _check_new(f"{stem}_{name}.png", replace)
                later.append((name, k))
                continue
            fig = _draw_cfx(e, name, k, xtitle, levels, None)
            figures[name] = fig
            if stem:
                _save_figure(fig, stem, name, replace)
    if o.makeplots and _has_event_study(e):
        _draw_event_studies(e, figures, stem, replace, _show_note(o))
    if later:
        xtitle = _cfx_xtitle(e, run.data)
        levels = _cfx_levels(e)
        for name, k in later:
            fig = _draw_cfx(e, name, k, xtitle, levels, None)
            figures[name] = fig
            if stem:
                _save_figure(fig, stem, name, replace)
    if stem and o.makecfxplots and _mac(e, "wdid_cfxsave"):
        _write_cfx_data_analytic(run, stem, replace)


def _draw_event_studies(e, figures: Dict[str, Any], stem: str, replace: bool, note: bool = True) -> None:
    for name, fname, fig, frame, dfile in _es_figures(e, note=note):
        if fig is not None:
            figures[name] = fig
            if stem:
                _save_figure(fig, stem, fname, replace)
        elif stem:
            _save_data(frame, f"{stem}_{dfile}.dta", replace)


def _write_cfx_data_analytic(run, stem: str, replace: bool) -> None:
    """``<stem>_cfx.dta`` after an analytic run: a failure to write it is a caution, not
    an error, and its return code is kept in ``e(wdid_cfxsave_rc)``."""
    path = f"{stem}_cfx.dta"
    try:
        _save_data(cfx_data(run.res), path, replace)
    except WooldidError as exc:
        if _current(run.e):
            text = f"Caution: the continuous-treatment plot-data file {path} could not be written (r({exc.rc}))."
        else:
            text = (
                f"Caution: the continuous-treatment plot-data file {path} could not be written (r({exc.rc})), "
                "usually because a file of that name exists and replace was not specified."
            )
        run.log.caution(text)
        run.e.macro("wdid_cfxsave_rc", str(exc.rc))


def _pretest_files_predicted(e, o, fams: List[str]) -> List[str]:
    """The families whose pre-test figure the run will draw, as listed before the
    replications (Stata's ``wooldid_plotpre``): those whose expected path is posted,
    and with ``pretrendtest()`` given every family with a pre-treatment coefficient
    whose pooled estimate the run requests (its ``main:<family>`` row), since under
    ``bootstrap()`` the path is posted only after the replications."""
    main = e.matrices.get("wdidmainresults")
    rows = {str(r) for r in main.index} if main is not None else set()
    asked = bool(getattr(o, "pretrendpower", None))
    out = []
    for fam in fams:
        drawn = f"roth_path_{fam}" in e.matrices
        bes = e.matrices.get(f"b_es_{fam}")
        if not drawn and asked and bes is not None and f"main:{fam}" in rows:
            drawn = any(str(c).startswith("pre") for c in bes.columns)
        if drawn:
            out.append(fam)
    return out


def before_replications(run) -> None:
    """Checks made after the observed fit and before the replications of
    ``bootstrap()`` or ``randinf()``: matplotlib is there when a figure was asked
    for, and with ``saveplots()`` but not ``replace`` none of the files the figures
    drawn after the replications will write exists yet (the replications would
    otherwise be lost to a name clash at the end)."""
    o = run.o
    if (o.makeplots or o.makecfxplots) and not _have_matplotlib():
        _figure_class()
    if not o.saveplots or _replace(o):
        return
    e = run.e
    stem = o.saveplots
    current = _current(e)
    if o.makecfxplots and _mac(e, "wdid_cfxmats"):
        for nm, _, _ in _cfx_plan(e, "engine"):
            _check_new(f"{stem}_{nm}.png", False)
        _check_new(f"{stem}_cfx.dta", False)
    if o.makeplots and _has_event_study(e):
        tables: List[Tuple[Any, Optional[pd.DataFrame], str]] = [(None, e.matrices.get("wdidmainresults"), "ES")]
        sgvar = _mac(e, "wdid_sgvar")
        if sgvar:
            for sg in _mac(e, "wdid_sglist").split():
                tables.append((sg, e.matrices.get(f"wdidsgresults_{sg}"), f"ES_{sgvar}_{sg}"))
        for sg, mat, dfile in tables:
            if mat is None or "relyr" not in mat.columns:
                continue
            rel = mat["relyr"].to_numpy(dtype=float)
            fams: List[str] = []
            for r, rt in enumerate(mat.index):
                eq = str(rt).split(":", 1)[0] if ":" in str(rt) else "_"
                if np.isfinite(rel[r]) and eq not in fams:
                    fams.append(eq)
            names = [eq[3:] if eq.startswith("ES_") else eq for eq in fams]
            for fam in names:
                _check_new(f"{stem}_{_es_file_name(fam, sg)}.png", False)
            _check_new(f"{stem}_{dfile}.dta", False)
            if sg is None and current:
                ptp = _pretest_files_predicted(e, o, names)
                for fam in ptp:
                    _check_new(f"{stem}_ES_{fam}_pretest.png", False)
                if ptp:
                    _check_new(f"{stem}_ES_pretest.dta", False)


def draw_after_replications(run) -> None:
    """The figures ``bootstrap()`` and ``randinf()`` draw once the stored inference has
    been replaced: the continuous-treatment plots (``<stem>_cfx.dta`` with them) and
    then the event-study plots, both showing the replaced intervals."""
    o = run.o
    e = run.e
    figures = run.res.figures
    stem = o.saveplots or ""
    replace = _replace(o)
    if o.makecfxplots and _mac(e, "wdid_cfxmats"):
        for name, fig in _cfx_figures(e, run.data, analytic=False):
            figures[name] = fig
            if stem:
                _save_figure(fig, stem, name, replace)
        if stem:
            _save_data(cfx_data(run.res), f"{stem}_cfx.dta", replace)
    if o.makeplots and _has_event_study(e):
        _draw_event_studies(e, figures, stem, replace, _show_note(o))

"""Regular controls, Wooldridge covariate terms and the earlier coarse-control compatibility API.

``wool_controls`` implements the current ``woolcontrols()`` layouts, including
cohort and period slopes, centred cell slopes and final-sample recentering.
The older ``coarse_controls`` implementation is retained for callers using
``coarsecohortcontrols()`` and ``ccc_absorb()``.

Both options give every treated cohort-by-period cell its own slope on each
control, while the reference period and the control group share one pooled
slope.  Each control enters the regression once as a pooled regressor on its
raw values, and the cells are interacted with a copy of it that is 0 on
reference rows (``_t == 0``) and, on the rows of a cell (``_t > 0``, every cell
of the event window, pre-treatment cells included), equals the control less its
weighted mean within the (``_i``, ``_t``) cell.  The weights are the regression
weights.  The column space is that of the uncentred interaction, so the fit is
the same, but each cell coefficient reads the cell's average outcome less its
predicted untreated outcome at the pooled slope rather than the effect at a
control value of zero: the reported effects do not move when a constant is
added to a control or its units change.  The copies are not interacted with the
treatment indicator, so they cancel from every reported effect.

``coarsecohortcontrols()`` takes factor-variable terms.  Each word of the option
is expanded on its own, on the usable rows, and every column it produces becomes
its own centred copy, except the base level of a pure factor term (centred
indicators of every level would sum to zero inside a cell).  A factor
interacted with a continuous variable keeps its base-level slope, as the
expansion of such a term does.  A copy that is zero on every usable row (a
control that does not vary inside any cell) is left out.

``ccc_absorb()`` takes plain variables: each enters as an explicit pooled
regressor, and its centred cell slopes are absorbed (``i._i#i._t#c.(copies)``
in ``absorb()``) rather than estimated as coefficients.

Placement follows the Stata command: the pooled terms and the
``coarsecohortcontrols()`` slopes come after the ``controls()`` and
``interactivecontrols()`` terms, the absorbed slopes after the other absorbed
terms.
"""

from __future__ import annotations

from collections import Counter
from typing import Dict, List

import numpy as np

from ._errors import WooldidError
from ._fv import Design, parse_terms, term_variables
from ._prep import by_max, by_min, by_sum
from ._syntax import split_words

__all__ = [
    "control_screen", "coarse_controls", "wool_controls", "wool_absorb",
    "wool_refit", "wool_screen", "cell_slope_varies",
]


def control_screen(run) -> None:
    """Flag omission of a standalone continuous control by the final regression.

    Read the expanded controls one word at a time. The design merges duplicates,
    and the main effect from i.g##c.x looks just like a standalone x there.
    """
    if not run.omitted.any():
        return
    o = run.o
    excluded = set(term_variables(o.fe or ""))
    excluded.update(o.woolcontrols.split())
    excluded.add(o.contreat)
    plain = Counter()
    for word in split_words(o.controls):
        for term in parse_terms(word, keep_omitted=True):
            f = term.factors[0]
            if len(term.factors) == 1 and f.kind == "c" and not f.omit:
                plain[f.var] += 1
            else:
                excluded.update(part.var for part in term.factors)

    omitted = {name for name, drop in zip(run.design.names, run.omitted) if drop}
    omitted.difference_update(name for name, drop in zip(run.design.names, run.omitted) if not drop)
    lost = [
        name for name, count in plain.items()
        if count == 1 and name not in excluded and run.user_name(name) in omitted
    ]
    if not lost:
        return
    names = " ".join(lost)
    observed = "the regression omitted the following from controls(): "
    if run.repmode:
        # Give one notice on the observed log, naming the first affected draw's
        # controls, unless we already reported an omission in the original fit.
        replicated = "a replication omitted the following from controls(): "
        prefixes = ("Caution: " + observed, "Caution: " + replicated)
        if not any(m.startswith(prefixes) for m in run.observed_log.messages):
            run.observed_log.caution(
                f"Caution: {replicated}{names}. Check for collinearity and consider centering the affected controls."
            )
        if run.safetyinput != "off":
            raise WooldidError("", rc=322)
        return
    text = (
        f"{observed}{names}. "
        "This can reflect collinearity or a large level relative to variation within the fixed effects. "
        "If the omission is unexpected, consider centering the affected controls."
    )
    if run.safetyinput != "off":
        raise WooldidError("Error: " + text, rc=322)
    run.log.caution("Caution: " + text)


def _varying_levels(values, groups, sample):
    lo = by_min(values, [groups], sample)
    hi = by_max(values, [groups], sample)
    return np.unique(groups[sample & (lo < hi)])


def _wool_center(run, sample):
    """Centre on the rows actually used by the regression, including resample weights."""
    cell = sample & (run.targetflag == 1)
    keys = [run._i, run._t]
    den = by_sum(np.where(cell, run.w, np.nan), keys, cell)
    live, zero = [], []
    for j, name in enumerate(run.o.woolcontrols.split(), 1):
        x = run.var(name)
        num = by_sum(np.where(cell, run.w * x, np.nan), keys, cell)
        lo, hi = by_min(x, keys, cell), by_max(x, keys, cell)
        vary = cell & (lo < hi)
        p = np.zeros(run.n)
        p[vary] = x[vary] - num[vary] / den[vary]
        pname = f"_wc_p{j}"
        run.vars[pname] = p
        if np.any(p[cell] != 0):
            live.append(pname)
        else:
            zero.append(name)
    return live, zero


def wool_controls(run):
    """Build the current Stata Wooldridge control layouts in their omission order.

    The default absorbs cohort, period and centred cell slopes. A read over only
    part of a cell keeps the cell slopes explicit. ``noabsorb`` puts cell,
    period, then cohort slopes after the other regressors: that order matters
    when untreated observations cannot identify a cohort's slope.
    """
    o, sample = run.o, run.ifvar
    live, run.wool_zero = _wool_center(run, sample)
    run.interlist = [f"_wc_p{j}" for j, _ in enumerate(o.woolcontrols.split(), 1)]
    split = False
    if o.subgroups:
        sg = np.nan_to_num(run.var(o.subgroups), nan=-np.finfo(float).max)
        cell = sample & (run.targetflag == 1)
        split = np.any(cell & (by_min(sg, [run._i, run._t], cell) != by_max(sg, [run._i, run._t], cell)))
    run.wool_layout = "noabsorb" if o.woolcabs else ("fallback" if o.makecfxplots or split else "full")
    ui, ut = run.user_name(run.names["i"]), run.user_name(run.names["t"])
    cohort, period = [], []
    for j, name in enumerate(o.woolcontrols.split(), 1):
        x = run.var(name)
        zname = f"_wc_z{j}"
        z = x.copy()
        run.vars[zname] = z
        if run.wool_layout == "noabsorb":
            cohort.append(zname)
            period.append(zname)
            continue
        ti = _varying_levels(x, run.t, sample)
        ii = _varying_levels(x, run.i, sample)
        if ti.size:
            period.append(zname)
            z[run.t == ti[0]] = 0
        if ii.size:
            spanned = False
            for token in (o.fe or "").split():
                f = token.removeprefix("i.")
                if f not in run.data:
                    continue
                group = run.var(f)
                if not _varying_levels(run.i, group, sample).size and not _varying_levels(x, group, sample).size:
                    spanned = True
                    break
            if not spanned:
                if ti.size:
                    cohort.append(run.user_name(name))
                else:
                    cohort.append(zname)
                    z[run.i == ii[0]] = 0
    cellterm = f"i._i#i._t#1.targetflag#c.({' '.join(live)})" if live else ""
    run.wool_absorb_specs = []
    if run.wool_layout == "noabsorb":
        run.reg_tail.extend(filter(None, [cellterm, f"i.{ut}#c.({' '.join(period)})", f"i.{ui}#c.({' '.join(cohort)})"]))
        return
    run.wool_absorb_specs = [(ui, cohort, True), (ut, period, True)]
    if run.wool_layout == "fallback":
        if cellterm:
            run.reg_tail.insert(0, cellterm)
    elif live:
        cell = sample & (run.targetflag == 1)
        anyvary = np.any(np.column_stack([run.vars[p] != 0 for p in live]), axis=1)
        vary = by_max(anyvary.astype(float), [run._i, run._t], cell) == 1
        cid = np.zeros(run.n)
        keys = np.column_stack([run._i[cell & vary], run._t[cell & vary]])
        _, codes = np.unique(keys, axis=0, return_inverse=True)
        cid[cell & vary] = codes + 1
        reference = sample & (run.targetflag == 0)
        cid[reference] = np.arange(reference.sum()) % (int(cid.max()) + 1)
        run.vars["_wc_cell"] = cid
        run.wool_absorb_specs.append(("_wc_cell", live, False))


def wool_absorb(run, sample):
    """Preserve raw absorb-entry semantics, including intercept/slope DOF counts."""
    from ._fv import absorb_terms
    from ._hdfe import AbsorbTerm, factorize, level_standardised

    specs = run.wool_absorb_specs
    joined = getattr(run, "absorb_joined", ())
    counts = getattr(run, "absorb_counts", None)
    if not specs:
        return absorb_terms(run.absorb_varlist(), run.vars, sample, joined=joined, counts=counts)

    def build(spec):
        group, names, intercept = spec
        codes, levels = factorize(run.vars[group][sample])
        slopes = np.column_stack([run.vars[n][sample] for n in names]) if names else None
        if run.o.poisson and len(names) > 1:
            # the Stata command gives ppmlhdfe one term per slope, and where the first holds
            # the group intercepts it writes each later slope on the control standardised
            # inside the groups (on the rows of the first fit, not rebuilt for a refit).
            # the fit is the same; the degrees-of-freedom count reads those columns
            out = []
            for j, n in enumerate(names):
                count = None
                if intercept and j > 0:
                    m = run.ifvar
                    x = np.asarray(run.vars[n], dtype=np.float64)[m]
                    cutoff = 1e-5 * float(np.std(x, ddof=1)) if x.size > 1 else 0.0
                    by, _ = factorize(run.vars[group][m])
                    full = np.full(run.n, np.nan)
                    full[m] = level_standardised(x, by, run.w[m], 1, cutoff if np.isfinite(cutoff) else 0.0)[:, 0]
                    count = full[sample]
                out.append(AbsorbTerm(codes, levels, slopes[:, j:j + 1], intercept and j == 0, group, count_slopes=count))
            return out
        return [AbsorbTerm(codes, levels, slopes, intercept, group)]

    out = build(specs[0]) + build(specs[1])
    extra = " ".join(([run.user_term(run.o.fe)] if run.o.fe else []) + run.absorb_extra)
    out.extend(absorb_terms(extra, run.vars, sample, joined=joined, counts=counts))
    for spec in specs[2:]:
        out.extend(build(spec))
    # _entries must not reinterpret only part of this list: preserve each existing
    # factor entry before combining it with the raw generated woolcontrols terms.
    from ._hdfe import _entries
    normalized = []
    for term in out:
        normalized.extend(_entries([term]) if term.factors is not None else [term])
    return normalized


def wool_refit(run, fit, sample):
    """Re-centre once if singleton removal or separation changed a surviving cell."""
    if run.wool_layout != "full" and not run.o.gteffects:
        return False
    esample = np.zeros(run.n, dtype=bool)
    esample[np.flatnonzero(sample)[fit.sample]] = True
    cell = run.ifvar & (run.targetflag == 1)
    survives = by_max(esample.astype(float), [run._i, run._t], cell) == 1
    if not np.any(cell & ~esample & survives):
        return False
    _wool_center(run, esample)
    run._fit_sample = esample
    return True


def cell_slope_varies(run, cname: str, cell_i: float, cell_t: float) -> bool:
    """Whether the woolcontrols() cell-slope variable ``cname`` (a de-meaned copy x')
    takes more than one value on the estimation rows of the treated cell
    (``_i``, ``_t``) = (``cell_i``, ``cell_t``).

    A slope whose x' holds a single value there (or that has no such row) is a
    structurally zero column, or a multiple of the cell's own dummy, rather than a
    rank failure; wooldid_ccscreen neither counts nor cautions such a dropped slope.
    """
    with np.errstate(invalid="ignore"):
        rows = (run._i == cell_i) & (run._t == cell_t) & (run.targetflag == 1) & run.esamp & run.ifvar
    if not rows.any():
        return False
    x = run.vars[cname][rows]
    x = x[~np.isnan(x)]
    return bool(x.size) and bool(np.min(x) != np.max(x))


def wool_screen(run):
    """Name inert controls and nonidentified noabsorb cohort/period slopes
    (wooldid_icscreen).

    Under the current interface the screen runs under ``fastnose`` too (it reads no
    standard error) and is skipped under ``safety(off)``; a replication reaches only the
    inert-control line.
    """
    current = getattr(run.o, "current_syntax", False)
    if current:
        if run.safetyinput == "off":
            return
    elif run.safetyinput == "off" or (run.fast and not (run.o.permute and not run.repmode)):
        return
    for name in run.wool_zero:
        run.log.caution(f"Caution: the woolcontrols() control {name} does not vary within any treated cohort-period cell, so it adds no cell slope terms.")
    if run.wool_layout != "noabsorb" or (current and run.repmode):
        return
    sample = run.esamp & (run.w > 0)
    ui, ut = run.user_name(run.names["i"]), run.user_name(run.names["t"])
    for j, name in enumerate(run.o.woolcontrols.split(), 1):
        zname, z = f"_wc_z{j}", run.vars[f"_wc_z{j}"]
        levels = _varying_levels(z, run.i, sample)
        for token in (run.o.fe or "").split():
            f = token.removeprefix("i.")
            if f not in run.data:
                continue
            group = run.var(f)
            if _varying_levels(run.i, group, sample).size:
                continue
            varies = by_min(z, [group], sample) < by_max(z, [group], sample)
            active = by_max(varies.astype(float), [run.i], sample) == 1
            levels = np.intersect1d(levels, np.unique(run.i[sample & active]))
        counts = {ui: 0, ut: 0}
        for block in run.design.blocks:
            for group in counts:
                if block.cont == [zname] and tuple(f.var for f in block.term.factors if f.kind == "i") == (group,):
                    counts[group] += int((~run.omitted[block.offset:block.offset + len(block.names)]).sum())
        k = len(levels) - 1 - counts[ui]
        p = len(_varying_levels(z, run.t, sample)) - counts[ut] - (not len(levels))
        if p > 0:
            from ._engine import EngineSpec
            from ._errors import WooldidError
            from ._fv import absorb_terms
            from ._ols import fit_ols
            zlist = " ".join(f"_wc_z{q}" for q in range(1, j + 1))
            design = Design(parse_terms(f"i.{ut}#c.({zlist})"), run.vars, sample)
            base = f"i.{ui} i.{ut} {run.user_term(run.o.fe or '')}"
            spec = EngineSpec(
                np.sin(np.arange(run.n)[sample] + 1),
                design.matrix(run.vars, sample)[sample].toarray(),
                list(design.names), absorb_terms(base, run.vars, sample),
                compute_vce=False, tol=1e-12,
            )
            try:
                fit = fit_ols(spec)
            except WooldidError:
                # Stata captures this diagnostic fit: its failure leaves the
                # conservative count intact and cannot invalidate estimation.
                fit = None
            if fit is not None:
                estimated = sum(not omitted and nm.endswith(f"#c.{zname}")
                                for nm, omitted in zip(fit.xnames, fit.omitted))
                if estimated >= counts[ut]:
                    p = estimated - counts[ut]
        if k > 0 and p > 0:
            detail = f"the cohort slope on {name} for {k} cohort(s) or the period slope for {p} period(s); effects for those cohorts and periods"
        elif k > 0:
            detail = f"the cohort slope on {name} for {k} cohort(s); effects for those cohorts"
        elif p > 0:
            detail = f"the period slope on {name} for {p} period(s); effects for those periods"
        else:
            continue
        run.log.caution(f"Caution: woolcontrols() could not estimate {detail} depend on which slopes Stata omitted.")


def _token_columns(run, token: str) -> List[np.ndarray]:
    """The columns the expansion of one factor-variable word gives on the usable rows
    (all rows, zero outside them), base levels of pure factor terms left out."""
    ifvar = run.ifvar
    masked: Dict[str, np.ndarray] = {}
    for name in term_variables(token):
        masked[name] = np.where(ifvar, run.vars[name], np.nan)
    design = Design(parse_terms(token), masked, ifvar)
    if design.k == 0:
        return []
    X = design.matrix(masked).tocsc()
    return [np.asarray(X[:, j].toarray()).ravel() for j in range(design.k)]


def _centred_copies(run, sources: List[np.ndarray]) -> List[np.ndarray]:
    """Each source centred at its weighted mean within the (``_i``, ``_t``) cells,
    0 off the cells and in a cell where it does not vary; ``None`` for a copy that
    is zero on every usable row."""
    with np.errstate(invalid="ignore"):
        cell = run.ifvar & (run._t > 0)
    keys = [run._i, run._t]
    w = run.w
    den = by_sum(np.where(cell, w, np.nan), keys, cell)
    out: List[np.ndarray] = []
    for src in sources:
        src = np.asarray(src, dtype=np.float64)
        num = by_sum(np.where(cell, w * src, np.nan), keys, cell)
        lo = by_min(src, keys, cell)
        hi = by_max(src, keys, cell)
        copy = np.zeros(run.n)
        vary = cell & (lo != hi)
        copy[vary] = src[vary] - num[vary] / den[vary]
        out.append(copy if np.any(copy[run.ifvar] != 0) else None)
    return out


def coarse_controls(run) -> None:
    """Add the pooled controls, the centred cell slopes of ``coarsecohortcontrols()``
    and the absorbed centred cell slopes of ``ccc_absorb()`` to the model.

    Sets ``run.ccc_terms`` (the regressor terms appended to ``run.reg_tail``) and
    ``run.ccc_absorb_term`` (the term appended to ``run.absorb_extra``, or "").
    """
    o = run.o
    coarse = (o.coarsecohortcontrols or "").strip()
    absorbed = (o.ccc_absorb or "").split()

    # the user's terms name data columns; one named like a variable of the model's own is
    # read under its alias
    alias = getattr(run, "user_term", lambda text: text)
    sources: List[np.ndarray] = []
    for token in coarse.split():
        sources += _token_columns(run, alias(token))
    n_coarse = len(sources)
    sources += [run.var(name) for name in absorbed]

    copies = _centred_copies(run, sources)
    explicit: List[str] = []
    absorbed_copies: List[str] = []
    for k, copy in enumerate(copies):
        if copy is None:
            continue
        if k < n_coarse:
            name = f"__ccc{k + 1}"
            explicit.append(name)
        else:
            name = f"__ccca{k + 1}"
            absorbed_copies.append(name)
        run.vars[name] = copy

    terms: List[str] = []
    if coarse:
        terms.append(alias(coarse))
    if absorbed:
        terms.append(f"c.({' '.join(alias(name) for name in absorbed)})")
    if explicit:
        terms.append(f"i._i#i._t#c.({' '.join(explicit)})")
    run.reg_tail.extend(terms)
    run.ccc_terms = terms
    run.ccc_absorb_term = f"i._i#i._t#c.({' '.join(absorbed_copies)})" if absorbed_copies else ""
    if run.ccc_absorb_term:
        # the continuous-treatment setup asks for the absorbed slopes as explicit regressors
        # (poisson with the plain basic dose controls) by naming the position in
        # ``run.reg_head`` they take, right after its own dose-control terms
        at = getattr(run, "ccc_absorb_explicit_at", None)
        if at is not None:
            run.reg_head.insert(int(at), run.ccc_absorb_term)
        else:
            run.absorb_extra.append(run.ccc_absorb_term)

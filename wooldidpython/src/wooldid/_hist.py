"""Cohort-level treatment effects behind ``histogramcohorteffects``.

For each treated cohort the effect is averaged over the cohort's
post-treatment treated observations: once under the observation weights (the
``att`` / ``att_i`` column, which coincide here because within one cohort's
post-treatment rows the ``att_i`` weight is a constant multiple of the
``att`` weight) and once under the cell weights (the ``att_it`` /
``att_itime`` column, which coincide for the same reason).  Each effect is a
linear combination of the regression coefficients; the matrix holds the point
estimates, one row per cohort, and is stored as ``e(histogramestimates)``.
With ``contreat()`` each of the two columns is followed by the same average of
the dose's marginal effect (``ame_i``, ``ame_itime``).  Drawing the histograms is
left to the plotting functions.

Row names.  The Stata command names the rows after the internal temporary
variables of its ``margins`` call, which change from run to run; here each row is
named after its cohort, ``<level>.<cohort variable>``.
"""

from __future__ import annotations

from typing import List, Tuple

import numpy as np

from ._errors import WooldidError, WooldidNotImplementedError
from ._fv import format_level

__all__ = ["compute"]


def _blocks(run) -> List[Tuple[str, np.ndarray]]:
    """The column groups: (binary column name, weights)."""
    o = run.o
    blocks = []
    if o.att_i or o.att:
        blocks.append(("att_i", run.wts["att"] if o.att else run.wts["att_i"]))
    if o.att_itime or o.att_it:
        blocks.append(("att_itime", run.wts["att_it"]))
    return blocks


def _column(run, D, weights: np.ndarray, levels) -> Tuple[np.ndarray, np.ndarray]:
    """Cohort averages of ``D``'s rows over the cohorts' post-treatment treated rows."""
    with np.errstate(invalid="ignore"):
        mask = run.m_post & (run._i != 0)
    lv, C = run.margin_over(D, weights, mask, run._i)
    if levels is not None and lv.size != levels.size:
        raise WooldidError("conformability error", rc=503)
    return lv, C @ run.b


def compute(run) -> None:
    """Build ``e(histogramestimates)``, posted after the standard results.

    With a continuous treatment each column group gains the cohort averages of the
    dose's marginal effect (``ame_i``, ``ame_itime``); those use the derivative the
    continuous-treatment stage builds, so they are added when the results are posted.
    """
    run.progress("Wooldid is now producing histograms.")
    levels = None
    groups = []
    for name, weights in _blocks(run):
        levels, values = _column(run, run.D_tf, weights, levels)
        groups.append((name, weights, values))
    run.progress("Wooldid has finished producing histograms.")
    if levels is None:
        return
    run.hist_parts = (levels, groups)
    run.post_hooks.append(_post)


def _post(run) -> None:
    levels, groups = run.hist_parts
    columns: List[np.ndarray] = []
    names: List[str] = []
    for name, weights, values in groups:
        columns.append(values)
        names.append(name)
        if run.o.contreat:
            D = getattr(run, "D_ct", None)
            if D is None:
                raise WooldidNotImplementedError(
                    "option histogramcohorteffects with contreat(): the marginal-effect columns need the "
                    "continuous-treatment derivative, which this run did not build"
                )
            _, ame = _column(run, D, weights, levels)
            columns.append(ame)
            names.append(name.replace("att", "ame"))
    rows = [f"{format_level(g)}.{run.names['i']}" for g in levels]
    run.e.matrix("histogramestimates", np.column_stack(columns), rows=rows, cols=names)

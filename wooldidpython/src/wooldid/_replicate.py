"""Re-estimation on altered data: the building block of bootstrap and
randomization inference.

A replication is a full estimation on a modified copy of the data (resampled
clusters, re-drawn weights, re-assigned treatment onsets) under the observed
run's specification.  It runs quietly, skips the diagnostics that only the
observed run reports, and by default computes no variances.
"""

from __future__ import annotations

from types import SimpleNamespace
from typing import Any, Dict, Optional

import numpy as np
import pandas as pd

from ._core import Run, run_estimation
from ._errors import MessageLog
from ._options import finalize_options
from ._syntax import OPTION_SPECS
from .results import WooldidResults

__all__ = ["REPLICATION_DROPS", "replication_options", "refit"]

# options that belong to the observed run only and are removed from a replication
REPLICATION_DROPS = (
    "randinf", "riexact", "ritstat", "ristrata", "riprobs", "risave", "riabs", "riside",
    "bootcitype", "pretrendtest", "iteffects",
    "permute", "permreps", "permexact", "permtstat", "permtci", "permstrata", "permprobs",
    "permsave", "permanalyticse", "permabsp", "permside", "permstepdown", "permonsetcohorts",
    "bootstrap", "reps", "dots", "rseed", "bootdf", "bootdisplay", "boottstat", "bootsave",
    "simultaneousbands", "makeplots", "makecfxplots", "saveplots", "summarystats",
    "histogramcohorteffects", "pretrendpower", "verbose", "replace",
    # tests of the observed run: neither engine's replication command carries them, and
    # the analytic ones cannot be made in a replication that computes no variance
    "jointtests", "adversarial", "altmethod_adversarial", "impvalues",
)


def replication_options(run: Run, overrides: Optional[Dict[str, Any]] = None, fast: bool = True) -> SimpleNamespace:
    """The observed run's options as a replication uses them."""
    o = run.o
    opts: Dict[str, Any] = {}
    for name, spec in OPTION_SPECS.items():
        opts[name] = spec.default if name in REPLICATION_DROPS else getattr(o, name)
    opts["esprelength"] = o.esprelengthraw
    # espostlength(-999) is read again as such, so subgroups() does not raise the window
    if getattr(o, "esposttrip", "") == "no":
        opts["espostlength"] = -999
    opts["safety"] = "off" if o.safetyinput == "off" else ""
    opts["level"] = run.level
    # Alias expansion must not turn a nested fit back into its parent engine.
    # Preserve the syntax generation independently of which options are stripped.
    opts["current_syntax"] = getattr(o, "current_syntax", False)
    opts["reps"] = -1 if opts["current_syntax"] else 0
    opts["woolcabs"] = getattr(o, "woolcabs", "")
    if fast:
        opts["fastnose"] = True
    if overrides:
        opts.update(overrides)
    out = finalize_options(opts, None, repmode=True)
    # coarsecohortcontrols() as typed: the sample marks out on its words read as
    # expressions, in the replications as in the observed run
    typed = getattr(o, "coarsecohortcontrols_typed", None)
    if typed is not None and "coarsecohortcontrols" not in (overrides or {}):
        out.coarsecohortcontrols_typed = typed
    return out


def refit(
    run: Run,
    data: Optional[pd.DataFrame] = None,
    *,
    names: Optional[Dict[str, str]] = None,
    weight_type: Optional[str] = "inherit",
    weight_exp: Optional[str] = "inherit",
    if_values: Optional[np.ndarray] = None,
    use_if: bool = True,
    overrides: Optional[Dict[str, Any]] = None,
    fast: bool = True,
    return_run: bool = False,
    options: Optional[SimpleNamespace] = None,
):
    """Estimate the observed run's specification on ``data``.

    Parameters
    ----------
    run : the observed run.
    data : the replication's data (defaults to the observed data); it must carry
        every column the specification names.
    names : replacements for the y/i/t/ttre column names (for instance a
        re-drawn onset column).
    weight_type, weight_exp : the weights of the replication; ``"inherit"``
        keeps the observed run's.
    if_values : a row mask to use instead of the observed ``if`` condition;
        ``use_if=False`` drops the condition altogether.
    overrides : option values to change.
    fast : compute point estimates only.
    return_run : also return the replication's :class:`Run`.
    options : the replication's options, built once by :func:`replication_options`
        for a loop of replications (``overrides`` and ``fast`` are then not read); each
        call works on its own copy.
    """
    data = run.data if data is None else data
    if options is not None:
        o = SimpleNamespace(**{k: (list(v) if isinstance(v, list) else v) for k, v in vars(options).items()})
    else:
        o = replication_options(run, overrides, fast)
    use_names = dict(run.names)
    if names:
        use_names.update(names)
    rep = Run(
        data,
        use_names,
        o,
        weight_type=run.weight_type if weight_type == "inherit" else weight_type,
        weight_exp=run.weight_exp if weight_exp == "inherit" else weight_exp,
        if_exp=run.if_exp if (use_if and if_values is None) else None,
        if_values=if_values,
        cmdline="",
        log=MessageLog(quiet=True),
        observed_log=run.log,
        repmode=True,
        column_texts=run.column_texts,
    )
    res = run_estimation(rep)
    return (res, rep) if return_run else res

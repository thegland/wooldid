"""The object a wooldid run returns.

Stored results keep the names the Stata command posts in ``e()``: scalars,
macros (strings) and matrices, the last as DataFrames whose row and column
labels are the Stata row and column names.  ``results.e["wdidmainresults"]`` is
therefore the same table as ``e(wdidmainresults)`` in Stata, and
``results.e["N"]`` the same number as ``e(N)``.

Pythonic views (``params``, ``cov``, ``bse``, ``main``, ``table``, ``tidy()``,
``event_study()``, ``subgroup()``) sit on top of the same storage and return
copies, so changing a view never changes the stored results or what
``summary()`` prints.
"""

from __future__ import annotations

import numbers
from typing import Any, Dict, Iterator, List, Optional

import numpy as np
import pandas as pd

__all__ = ["EReturn", "WooldidResults", "Summary"]


class EReturn:
    """Stata-style stored results: ``scalars``, ``macros`` and ``matrices``.

    Indexing looks a name up in all three (``e["N"]``, ``e["cmdline"]``,
    ``e["b"]``); ``in``, ``len()``, iteration and ``keys()`` work as on a mapping.
    Scalars are floats (``nan`` for Stata's missing), macros strings and matrices
    DataFrames labelled with the Stata row and column names.  The hidden results
    the Stata command keeps for its own redisplay (``e(wdid_*)``) are included.
    """

    def __init__(self) -> None:
        self.scalars: Dict[str, float] = {}
        self.macros: Dict[str, str] = {}
        self.matrices: Dict[str, pd.DataFrame] = {}

    # -- setters ---------------------------------------------------------------
    def scalar(self, name: str, value: Any) -> None:
        """Post a scalar (``nan`` stands for Stata's missing)."""
        self.scalars[name] = float(value) if value is not None else np.nan

    def macro(self, name: str, value: Any) -> None:
        """Post a string; as in Stata, an empty string posts nothing."""
        text = "" if value is None else str(value)
        if text == "":
            self.macros.pop(name, None)
        else:
            self.macros[name] = text

    def matrix(self, name: str, values: Any, rows: Optional[List[str]] = None, cols: Optional[List[str]] = None) -> None:
        """Post a matrix with Stata row and column names."""
        if isinstance(values, pd.DataFrame) and rows is None and cols is None:
            self.matrices[name] = values.copy()
            return
        arr = np.asarray(values, dtype=np.float64)
        if arr.ndim == 1:
            arr = arr[None, :]
        if rows is None:
            rows = [f"r{k + 1}" for k in range(arr.shape[0])]
        if cols is None:
            cols = [f"c{k + 1}" for k in range(arr.shape[1])]
        self.matrices[name] = pd.DataFrame(arr, index=list(rows), columns=list(cols))

    def drop(self, name: str) -> None:
        """Remove a stored result of any kind."""
        self.scalars.pop(name, None)
        self.macros.pop(name, None)
        self.matrices.pop(name, None)

    # -- mapping interface -----------------------------------------------------
    def __getitem__(self, name: str) -> Any:
        if name in self.scalars:
            return self.scalars[name]
        if name in self.macros:
            return self.macros[name]
        if name in self.matrices:
            return self.matrices[name]
        raise KeyError(name)

    def get(self, name: str, default: Any = None) -> Any:
        """The stored result ``name``, or ``default`` when there is none."""
        try:
            return self[name]
        except KeyError:
            return default

    def __contains__(self, name: object) -> bool:
        return name in self.scalars or name in self.macros or name in self.matrices

    def keys(self) -> List[str]:
        """Every stored name: the scalars, then the macros, then the matrices."""
        return list(self.scalars) + list(self.macros) + list(self.matrices)

    def __iter__(self) -> Iterator[str]:
        return iter(self.keys())

    def __len__(self) -> int:
        return len(self.scalars) + len(self.macros) + len(self.matrices)

    def __repr__(self) -> str:
        return (
            f"EReturn(scalars={sorted(self.scalars)}, macros={sorted(self.macros)}, "
            f"matrices={sorted(self.matrices)})"
        )


class Summary(str):
    """The printed results of a run: a ``str`` that shows as the text itself (not as
    a quoted string) when it is the value of an expression at the prompt or in a
    notebook cell.  ``print(results.summary())`` prints it anywhere."""

    __slots__ = ()

    def __repr__(self) -> str:
        return str(self)

    def _repr_pretty_(self, p: Any, cycle: bool) -> None:
        p.text(str(self))


def _subgroup_key(level: Any) -> str:
    """The subgroup level as it appears in the stored names (``wdidsgresults_<level>``):
    a whole number written without a decimal point, so that ``1``, ``1.0``,
    ``numpy.float32(1)`` and ``"1"`` all name subgroup 1."""
    if isinstance(level, (bool, np.bool_)):
        return str(int(level))
    if isinstance(level, numbers.Real) and np.isfinite(float(level)) and float(level) == int(float(level)):
        return str(int(float(level)))
    return str(level).strip()


def _split(full: str):
    """(equation, name) of a Stata row name ``eq:name``."""
    full = str(full)
    if ":" in full:
        eq, name = full.split(":", 1)
        return eq, name
    return "", full


class WooldidResults:
    """Results of :func:`wooldid.wooldid`.

    Attributes
    ----------
    e : :class:`EReturn`
        Everything the Stata command stores in ``e()``, under the same names:
        ``results.e["N"]``, ``results.e["cmdline"]``, ``results.e["wdidmainresults"]``.
    messages : list of str
        The cautions and notes issued during the run, in order (each caution was also
        issued as a :class:`~wooldid.WooldidWarning`; notes, such as the ``verbose``
        progress lines, were not).
    sample : numpy.ndarray of bool
        The estimation sample (``e(sample)``), one entry per row of the data, in the
        order of the rows.
    figures : dict
        The figures the run drew (``makeplots``, ``makecfxplots``,
        ``histogramcohorteffects``), as :class:`matplotlib.figure.Figure` objects keyed
        by the Stata graph names: ``att_fullmodel``, ``att_sg1``, ``cfxatt_cfxpost``,
        ``hist_att_i`` ...  :mod:`wooldid.plots` draws them again from any results.
    model : object or None
        The underlying regression (coefficients, covariance, residual degrees of
        freedom), kept under ``verbose``; None otherwise.
    bootstrap : object or None
        After ``bootstrap()``, the replications' accumulators (each replication's
        coefficients and, where the run needs them, standard errors); None otherwise.
    """

    def __init__(self) -> None:
        self.e = EReturn()
        self.messages: List[str] = []
        self.sample: Optional[np.ndarray] = None
        self.model: Any = None
        self.figures: Dict[str, Any] = {}
        self.bootstrap: Any = None

    # -- convenience views -----------------------------------------------------
    @property
    def params(self) -> pd.Series:
        """Point estimates (``e(b)``) as a Series named ``estimate``, indexed by the
        ``e(b)`` names (``main_att``, ``ES_att_pre2``, ``main_SG1_att`` ...)."""
        b = self.e.matrices.get("b")
        if b is None:
            return pd.Series(dtype=float, name="estimate")
        out = b.iloc[0].copy()
        out.name = "estimate"
        return out

    @property
    def cov(self) -> Optional[pd.DataFrame]:
        """The posted covariance matrix (``e(V)``), if any (a copy)."""
        V = self.e.matrices.get("V")
        return None if V is None else V.copy()

    @property
    def bse(self) -> pd.Series:
        """Standard errors of ``params``: the square roots of the diagonal of ``e(V)``
        (the bootstrap ones after ``bootstrap()``), nan where no covariance is posted
        (for example under ``randinf()`` with ``fastnose``).  The tables' own columns,
        such as ``se`` or ``se_ana``, are in :attr:`main` and :meth:`tidy`."""
        params = self.params
        V = self.e.matrices.get("V")
        out = pd.Series(np.nan, index=params.index, dtype=float, name="se")
        if V is None:
            return out
        diag = pd.Series(np.diag(V.to_numpy(dtype=np.float64)), index=[str(c) for c in V.columns])
        diag = diag[~diag.index.duplicated()]
        with np.errstate(invalid="ignore"):
            se = np.sqrt(diag.reindex([str(c) for c in params.index]).to_numpy(dtype=np.float64))
        out[:] = se
        return out

    @property
    def main(self) -> Optional[pd.DataFrame]:
        """The main results table (``e(wdidmainresults)``): rows ``main:att``,
        ``pretreatment:att``, ``ES_att:pre2`` ...; columns as Stata prints them."""
        m = self.e.matrices.get("wdidmainresults")
        return None if m is None else m.copy()

    @property
    def table(self) -> Optional[pd.DataFrame]:
        """Every reported estimate: the main table followed by each subgroup's, whose
        rows are suffixed `` [sg <level>]``."""
        main = self.main
        if main is None:
            return None
        frames = [main]
        for name, mat in self.e.matrices.items():
            if name.startswith("wdidsgresults_"):
                frames.append(mat.rename(index=lambda r, s=name[len("wdidsgresults_"):]: f"{r} [sg {s}]"))
        return pd.concat(frames) if len(frames) > 1 else main

    def _tables(self) -> List[tuple]:
        """(subgroup level or None, table) for the full sample and each subgroup, in
        the order the Stata command prints them."""
        out = []
        main = self.e.matrices.get("wdidmainresults")
        if main is not None:
            out.append((None, main))
        levels = str(self.e.macros.get("wdid_sglist", "")).split()
        names = [f"wdidsgresults_{s}" for s in levels]
        names += [n for n in self.e.matrices if n.startswith("wdidsgresults_") and n not in names]
        for name in names:
            mat = self.e.matrices.get(name)
            if mat is not None:
                out.append((name[len("wdidsgresults_"):], mat))
        return out

    def tidy(self) -> pd.DataFrame:
        """Every reported estimate in long form, one row per table row: columns
        ``subgroup`` (None for the full sample, else the subgroup level as a string),
        ``equation`` (``main``, ``pretreatment``, ``ES_att`` ...) and ``term`` (``att``,
        ``pre2``, ``post0`` ...), followed by the table's own columns (``estimate``,
        ``se``, ``t``, ``p``, ``lb95``, ``ub95``, ``relyr`` on an analytic run)."""
        frames = []
        for level, mat in self._tables():
            parts = [_split(r) for r in mat.index]
            frame = mat.reset_index(drop=True).copy()
            frame.insert(0, "term", [p[1] for p in parts])
            frame.insert(0, "equation", [p[0] for p in parts])
            frame.insert(0, "subgroup", pd.Series([level] * len(parts), dtype=object))
            frames.append(frame)
        if not frames:
            return pd.DataFrame(columns=["subgroup", "equation", "term"])
        return pd.concat(frames, ignore_index=True)

    def event_study(self, estimand: str = "att", subgroup: Any = None) -> Optional[pd.DataFrame]:
        """The event-study rows of one family (``att``, ``att_it``, ``ame``,
        ``ame_it``) of the main table, or of one subgroup's table (``subgroup`` is the
        subgroup's value, as a number or a string); None when the run has no such rows."""
        name = "wdidmainresults" if subgroup is None else f"wdidsgresults_{_subgroup_key(subgroup)}"
        mat = self.e.matrices.get(name)
        if mat is None:
            return None
        prefix = f"ES_{estimand}:"
        rows = [r for r in mat.index if str(r).startswith(prefix)]
        return mat.loc[rows].copy() if rows else None

    def subgroup(self, level: Any) -> Optional[pd.DataFrame]:
        """The results table of one subgroup (``e(wdidsgresults_<level>)``); ``level`` is
        the subgroup's value, as a number or a string."""
        m = self.e.matrices.get(f"wdidsgresults_{_subgroup_key(level)}")
        return None if m is None else m.copy()

    @property
    def nobs(self) -> float:
        """The number of observations used (``e(N)``)."""
        return self.e.scalars.get("N", np.nan)

    @property
    def df_resid(self) -> float:
        """The residual degrees of freedom (``e(df_r)``; nan when none is posted, as
        under ``poisson``)."""
        return self.e.scalars.get("df_r", np.nan)

    # -- display -----------------------------------------------------------------
    def summary(self, linesize: int = 79) -> Summary:
        """The results as text: the block the Stata command prints for the same run
        (as typing ``wooldid`` alone redisplays it), followed by the cautions and notes
        of the run that the block does not already contain.

        ``linesize`` is the width Stata's ``c(linesize)`` would give: wide tables are
        split into blocks of columns that fit in it, and the cautions, notes and other
        sentences are wrapped between words to it, each continuation line indented by
        four blanks, as the Stata command wraps them.  Stata's batch default is 79.
        The text is returned (a ``str``); at the prompt or in a notebook it shows as
        the block itself, and ``print(results.summary())`` prints it.
        """
        from ._display import render

        return Summary(render(self, linesize=linesize))

    def __str__(self) -> str:
        return str(self.summary())

    def __repr__(self) -> str:
        e = self.e
        cmd = str(e.macros.get("cmdline", "")).strip()
        lines = ["<WooldidResults" + (f": {cmd}" if cmd else "")]
        n = e.scalars.get("N")
        if n is not None:
            text = f"  N = {n:g}"
            nclus = e.scalars.get("Nclus")
            if nclus is not None and np.isfinite(nclus):
                text += f"; N clusters = {nclus:g}"
            if e.macros.get("wdid_replayv") == "3":
                from ._display import standard_errors_field

                spec = standard_errors_field(e)
            else:
                spec = e.macros.get("wdid_vcespec")
            if spec:
                text += f"; Standard Errors: {spec}"
            lines.append(text)
        main = e.matrices.get("wdidmainresults")
        if main is not None:
            se_col = next((c for c in ("se", "se_ana", "se_analytic") if c in main.columns), None)
            rows = [r for r in main.index if str(r).startswith("main:")][:6]
            width = max([len(str(r)) for r in rows] + [0])
            for r in rows:
                est = main.loc[r, "estimate"] if "estimate" in main.columns else np.nan
                text = f"  {str(r):<{width}}  {est:.6g}"
                if se_col is not None:
                    text += f" ({se_col} {main.loc[r, se_col]:.6g})"
                lines.append(text)
        lines.append(
            f"  e(): {len(e.scalars)} scalars, {len(e.macros)} macros, {len(e.matrices)} matrices; "
            "summary() for the full results>"
        )
        return "\n".join(lines)

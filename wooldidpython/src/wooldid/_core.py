"""One estimation run: sample, regression, treatment effects, stored results.

The run follows the Stata command's two steps.  Step 1 is a two-way fixed
effects regression with one indicator per treated cohort-by-period cell.  Step 2
turns the cell coefficients into treatment effects: every reported effect is a
weighted average, over some set of treated observations, of the change in the
fitted linear index when the treatment indicator is switched off (or when the
continuous treatment is nudged).  Because the index is linear in the
coefficients, each effect is a linear combination ``c'b`` with delta-method
variance ``c'Vc``; the different estimands differ only in the weights and in the
set of observations averaged over.
"""

from __future__ import annotations

import re
from collections import OrderedDict
from types import SimpleNamespace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from . import _prep
from ._engine import EngineFit, EngineSpec
from ._errors import MessageLog, WooldidError
from ._expr import evaluate, infinite_error, names_column, numeric_column, plain_name
from ._fv import Design, absorb_terms, format_level, parse_terms, term_variables
from ._prep import by_sum, n_groups, tag_first
from .results import WooldidResults

__all__ = ["Run", "run_estimation", "ESTIMANDS", "level_text", "generalized_inverse_columns"]

ESTIMANDS = ("att", "att_it", "att_i", "att_itime")
CELL_TERM = "i._i#i._t#i.targetflag"

# names the model gives its own variables (the cell identifiers, the centred trend, the
# centred interactive and coarse controls, the continuous-treatment helpers); a data
# column with such a name is read under an alias wherever the user's terms name it
_INTERNAL_NAME = re.compile(r"_i|_t|targetflag|_tcen|_ic\d+|__ccca?\d+|_ct_\w*|_wc_\w*")


def _internal_aliases(columns: Sequence[object]) -> Dict[str, str]:
    """For every data column whose name the model also uses for a variable of its own,
    a fresh name to read it under (``{column: alias}``)."""
    taken = {str(c) for c in columns}
    out: Dict[str, str] = {}
    for c in columns:
        if isinstance(c, str) and _INTERNAL_NAME.fullmatch(c):
            k = 1
            while f"__wdu{k}_{c}" in taken:
                k += 1
            out[c] = f"__wdu{k}_{c}"
            taken.add(out[c])
    return out


def level_text(level: float) -> str:
    """The confidence level as it appears in column names (95, 90, 97p5)."""
    if level == int(level):
        return str(int(level))
    return f"{level:.9g}".replace(".", "p")


def generalized_inverse_columns(a: np.ndarray) -> List[int]:
    """The rows and columns Stata's ``invsym()`` keeps when it inverts ``a``.

    The matrix is swept one column at a time, each time on the remaining column
    with the largest current diagonal entry (the first of them when several are
    equal).  A column is left out, its row and column of the inverse set to
    zero, when its current diagonal entry is below 1e-19 in absolute terms or
    no more than 1e-9 of its original diagonal entry.  Both thresholds, and the
    order, were measured against Stata.
    """
    a = np.asarray(a, dtype=np.float64)
    n = a.shape[0]
    work = a.copy()
    original = np.diag(a).copy()
    live = np.ones(n, dtype=bool)
    kept: List[int] = []
    while live.any():
        diag = np.where(live, np.diag(work), -np.inf)
        j = int(np.argmax(diag))
        pivot = work[j, j]
        live[j] = False
        if not (pivot >= 1e-19) or pivot <= 1e-9 * original[j]:
            continue
        kept.append(j)
        work = work - np.outer(work[:, j], work[j, :]) / pivot
    return sorted(kept)


class VarSpace(Mapping):
    """Variables visible to the model: generated ones first, then the data's."""

    def __init__(self, run: "Run") -> None:
        self._run = run
        self._own: Dict[str, np.ndarray] = {}

    def __getitem__(self, name: str) -> np.ndarray:
        if name in self._own:
            return self._own[name]
        source = self._run.alias_source.get(name)
        return self._run.var(source if source is not None else name)

    def __setitem__(self, name: str, value: np.ndarray) -> None:
        self._own[name] = np.asarray(value, dtype=np.float64)

    def __iter__(self):
        yield from self._own
        for name in self._run.alias_source:
            if name not in self._own:
                yield name
        for name in self._run.data.columns:
            if name not in self._own:
                yield name

    def __len__(self) -> int:
        return sum(1 for _ in self)

    def __contains__(self, name: object) -> bool:
        return name in self._own or name in self._run.alias_source or name in self._run.data.columns


class Run:
    """State of one estimation, built up stage by stage."""

    def __init__(
        self,
        data: pd.DataFrame,
        names: Dict[str, str],
        o: SimpleNamespace,
        *,
        weight_type: Optional[str] = None,
        weight_exp: Optional[str] = None,
        if_exp: Optional[str] = None,
        if_values: Optional[np.ndarray] = None,
        cmdline: str = "",
        log: Optional[MessageLog] = None,
        observed_log: Optional[MessageLog] = None,
        repmode: bool = False,
        column_texts: Optional[Dict[str, bool]] = None,
    ) -> None:
        self.data = data
        self.n = len(data)
        # whether the weight and the condition, as typed, name a column (True, or the
        # column's full name where the text abbreviates it) or are an expression: decided
        # once, on the observed data, and reused by every replication (whose data carries
        # columns of the engines' own)
        self.column_texts: Dict[str, Any] = {} if column_texts is None else column_texts
        self.names = names  # y, i, t, ttre -> column names
        self.o = o
        self.weight_type = weight_type
        self.weight_exp = weight_exp
        self.if_exp = if_exp
        self.cmdline = cmdline
        self.log = log if log is not None else MessageLog()
        self.observed_log = observed_log if observed_log is not None else self.log
        self.repmode = repmode
        self.safety = o.safety
        self.safetyinput = o.safetyinput
        self.level = float(o.level)
        self.esprelength = int(o.esprelength_eff)
        self._cache: Dict[str, np.ndarray] = {}
        # data columns named like one of the model's own variables, and their aliases
        self.user_alias = _internal_aliases(list(data.columns))
        self.alias_source = {alias: name for name, alias in self.user_alias.items()}
        self._alias_pattern = (
            re.compile(r"(?<!\w)(" + "|".join(re.escape(n) for n in self.user_alias) + r")(?![\w.])")
            if self.user_alias
            else None
        )

        self.y = self.var(names["y"])
        self.i = self.var(names["i"])
        self.t = self.var(names["t"])
        self.ttre_given = self.var(names["ttre"])
        self.has_weights = weight_exp is not None
        if self.has_weights:
            self.w = self.expr(weight_exp)
        else:
            self.w = np.ones(self.n)
        # margins weight type: the user's, with frequency weights read as analytic
        self.mweight = "iweight" if not self.has_weights else ("aweight" if weight_type == "fweight" else weight_type)
        if if_values is not None:
            self.if_values = np.asarray(if_values, dtype=np.float64)
        elif if_exp:
            self.if_values = self.expr(if_exp)
        else:
            self.if_values = None

        self.vars = VarSpace(self)
        self.reg_head: List[str] = []  # regressor terms placed before the cell term
        self.cell_term: str = CELL_TERM
        self.reg_tail: List[str] = []  # regressor terms placed after it
        self.absorb_extra: List[str] = []  # absorbed terms beyond i, t and fe()
        # groupings of absorb_extra spelled from one i.g##c.(x) term, which the regression
        # command reads as a single absorbed entry of intercepts and slopes
        self.absorb_joined: List[str] = []
        # for a slope of absorb_extra, the column its degrees of freedom are counted on
        # when that is not the slope's own: keyed by (grouping variables, slope variable)
        self.absorb_counts: dict = {}
        self.rows: "OrderedDict[str, np.ndarray]" = OrderedDict()  # main-table rows
        self.es: "OrderedDict[str, dict]" = OrderedDict()  # event-study families
        self.sg_tables: "OrderedDict[str, tuple]" = OrderedDict()
        self.res = WooldidResults()
        self.e = self.res.e
        self.fast = bool(o.fastnose)
        self.joint: Dict[str, float] = {}
        self.sglist: List[str] = []

    # ------------------------------------------------------------------ data access
    def var(self, name: str) -> np.ndarray:
        """A data column as float64 (nan for missing).

        A column holding an infinite value is refused: Stata stores no infinities
        (``DataFrame.to_stata`` refuses such a column, ``import delimited`` reads it as
        text), so the Stata command never sees one.
        """
        if name not in self._cache:
            col = numeric_column(self.data, name)
            if np.isinf(col).any():
                raise infinite_error(name)
            self._cache[name] = col
        return self._cache[name]

    def user_name(self, name: str) -> str:
        """The name a data column is read under in the model's terms (its alias when
        the model uses the name for a variable of its own)."""
        return self.user_alias.get(name, name)

    def user_term(self, text: str) -> str:
        """A factor varlist written by the user, with every data column whose name the
        model uses for a variable of its own replaced by its alias."""
        if not text or self._alias_pattern is None:
            return text
        return self._alias_pattern.sub(lambda m: self.user_alias[m.group(1)], text)

    def expr(self, text: str) -> np.ndarray:
        """A Stata expression evaluated on the data."""
        text = text.strip()
        as_column = self.column_texts.get(text)
        if as_column is None:
            as_column = names_column(text, self.data)
            if not self.repmode:
                self.column_texts[text] = as_column
        if as_column:
            return self.var(text if as_column is True else as_column)
        return evaluate(text, self.data)

    def progress(self, text: str) -> None:
        """A progress line, recorded under ``verbose`` on the observed run."""
        if self.o.verbose and not self.repmode:
            self.log.note(text)

    # ------------------------------------------------------------------ stage 1
    def prepare(self) -> None:
        o = self.o
        # the parser's notes come before the first progress line, the rules' cautions after
        for text in getattr(o, "syntax_notes", ()):
            self.log.caution(text)
        self.progress("Wooldid is processing input in preparation for regression estimation.")
        # the cautions of the parse-time rules (_options.finalize_options), in their order
        for text in getattr(o, "parse_messages", ()):
            self.log.caution(text)
        # the event-study diagnostics' own option checks, where the Stata command makes them
        for flag, module in (("adversarial", "_advtest"), ("pretrendpower", "_ptp"), ("simultaneousbands", "_esband")):
            if getattr(o, flag):
                _feature(module, "screen", flag)(self)
        _prep.build_sample(self)
        _prep.build_reltime(self)
        if o.adversarial:
            _feature("_advtest", "gate", "adversarial")(self)
        self.vars["_i"] = self._i
        self.vars["_t"] = self._t
        self.vars["targetflag"] = self.targetflag

    def build_terms(self) -> None:
        """Assemble the regressor list in the order of the Stata command."""
        o = self.o
        if o.timetrends:
            tcen = self.t - float(np.mean(self.t[self.ifvar]))
            self.vars["_tcen"] = tcen
            self.reg_head.append(f"i.{self.user_name(self.names['i'])}##c._tcen")
        if o.controls:
            self.reg_tail.append(self.user_term(o.controls))
        if o.interactivecontrols:
            self._interactive_controls()

    def _interactive_controls(self) -> None:
        """Controls interacted with the treated cells (demeaned within cohort) and
        with the period indicators (raw)."""
        o = self.o
        names = o.interactivecontrols.split()
        centred = []
        w = self.w if self.has_weights else np.ones(self.n)
        for k, name in enumerate(names, start=1):
            x = self.var(name)
            sw = by_sum(np.where(self.ifvar, w, np.nan), [self.i], self.ifvar)
            swx = by_sum(np.where(self.ifvar, w * x, np.nan), [self.i], self.ifvar)
            cname = f"_ic{k}"
            self.vars[cname] = np.where(self.ifvar, x - swx / sw, np.nan)
            centred.append(cname)
        self.interlist = centred
        raw = " ".join(self.user_name(name) for name in names)
        self.reg_tail.append(
            f"i._i#i._t#1.targetflag#c.({' '.join(centred)}) i.{self.user_name(self.names['t'])}#c.({raw})"
        )

    def regression_varlist(self) -> str:
        return " ".join(self.reg_head + [self.cell_term] + self.reg_tail)

    def absorb_varlist(self) -> str:
        parts = [f"i.{self.user_name(self.names['i'])}", f"i.{self.user_name(self.names['t'])}"]
        specs = getattr(self, "wool_absorb_specs", [])
        if specs:
            parts = [piece for group, names, intercept in specs[:2]
                     for piece in ([f"i.{group}"] if intercept else []) + [f"i.{group}#c.{name}" for name in names]]
        if self.o.fe:
            parts.append(self.user_term(self.o.fe))
        parts += self.absorb_extra
        parts += [f"i.{group}#c.{name}" for group, names, _ in specs[2:] for name in names]
        return " ".join(parts)

    def fit_preamble(self) -> None:
        """The progress line that opens the regression stage and the many-cohort-levels
        caution.  The current command issues them after the woolcontrols() setup and
        before the continuous-treatment reference screens and the impvalues cluster
        screen; earlier releases issued them just before the regression."""
        if getattr(self, "_preamble_done", False):
            return
        self._preamble_done = True
        o = self.o
        samp = self.ifvar
        self.progress("Wooldid is now estimating its regression.")
        current = getattr(o, "current_syntax", False)
        if self.safetyinput != "off" and not self.repmode:
            nlev = n_groups([self.i], samp)
            if current and nlev > 250:
                iname = self.names["i"]
                self.log.caution(
                    f"Caution: the cohort (i) variable {iname} takes {nlev} distinct values, which can severely "
                    "slow wooldid and consume lots of memory. Consider using treatment onset groups as your i "
                    f"variable, and specifying fe({iname})."
                )
            elif not current and nlev >= 25:
                iname = self.names["i"]
                self.log.caution(
                    f"Caution: the cohort (i) variable {iname} takes {nlev} distinct values. wooldid estimates "
                    "at least one coefficient per i-t cell, so i variables with many levels can severely slow "
                    "wooldid and consume lots of memory. To address staggered onset issues, i need only be set "
                    "at the treatment onset level (i.e., one value of i per treatment onset plus one value for "
                    "untreated). Consider using treatment onset groups as your i variable, and specifying "
                    f"fe({iname}) as an alternative."
                )

    def pre_fit_notes(self) -> None:
        """Cautions the command issues just before the regression."""
        o = self.o
        samp = self.ifvar
        current = getattr(o, "current_syntax", False)
        self.fit_preamble()
        # a joint test on a covariance clustered at the cohort variable or coarser
        joint_requested = o.pretrendpower if current else (o.jointtests or o.pretrendpower)
        if joint_requested and not (o.bootstrap or o.permute) and o.cluster:
            with np.errstate(invalid="ignore"):
                cells = samp & (self.targetflag == 1)
            n_i = n_groups([self.i], cells)
            for cname in o.cluster.split():
                if n_i > 0 and n_groups([self.i, self.var(cname)], cells) == n_i:
                    if current:
                        self.log.caution(
                            "Caution: pretrendtest() with analytic SEs clustered at or above the level of the "
                            "cohort variable i; the joint test's covariance will probably be degenerate."
                        )
                        break
                    asked = "jointtests" if o.jointtests else "pretrendpower()"
                    self.log.caution(
                        f"Caution: {asked} was combined with analytic SEs clustered at the level of the cohort "
                        "variable i or at an apparently higher level of aggregation. The joint test's covariance "
                        "will probably be degenerate. Consider using permute(), bootstrap(), or a cluster() "
                        "variable finer than your cohort variable i."
                    )
                    break

    def _weight_variable(self) -> None:
        """Refuse a weight that is not a single variable.

        The regression commands read the weight as a list of variables, not as an
        expression: ``w*2`` is a name pattern that matches nothing, an operator is an
        invalid name, a function call is refused, and only a name (or a name in
        parentheses) goes through.  The sample has been built from the expression's
        values by then, so the sample checks come first, as in the Stata command.
        """
        text = typed = (self.weight_exp or "").strip()
        if self.column_texts.get(text) or names_column(text, self.data):
            return
        if text.startswith("(") and text.endswith(")"):
            # a name in parentheses; a column only Python can name is read by its whole name
            text = text[1:-1].strip()
            if plain_name(text) and text in self.data.columns:
                return

        def refuse(message: str, rc: int) -> None:
            raise WooldidError("invalid syntax" if self.o.poisson else message, rc=rc)

        if re.match(r"^[A-Za-z_]\w*\s*\(", text):
            refuse("factor-variable and time-series operators not allowed", 101)
        found: List[str] = []
        wild = False
        pos = 0
        while pos < len(text):
            if text[pos].isspace():
                pos += 1
                continue
            piece = re.match(r"[\w*?~]+", text[pos:])
            if piece is None:
                lead = re.match(r"\.\w*", text[pos:])  # .5
                refuse(f"{lead.group(0) if lead else text[pos]} invalid name", 198)
            token = piece.group(0)
            if token[0].isdigit() and not re.search(r"[*?~]", token):
                # a name cannot start with a digit, and 1.5 reads as a factor-variable operator
                if text[pos + len(token):pos + len(token) + 1] == ".":
                    refuse("factor-variable and time-series operators not allowed", 101)
                refuse(f"{token} invalid name", 198)
            pos += len(token)
            if re.search(r"[*?~]", token):
                pattern = re.compile("^" + re.escape(token).replace(r"\*", ".*").replace(r"\?", ".").replace("~", ".*") + "$")
                # only a column named as Stata names variables can be matched or abbreviated
                names = [c for c in self.data.columns if plain_name(c) and pattern.match(c)]
                wild = True
            else:
                names = [token] if plain_name(token) and token in self.data.columns else []
                if not names:
                    from ._syntax import _ALLOW_VARIABLE_ABBREVIATIONS

                    if _ALLOW_VARIABLE_ABBREVIATIONS:
                        names = [c for c in self.data.columns if plain_name(c) and c.startswith(token)]
                        if len(names) > 1:
                            refuse(f"{token} ambiguous abbreviation", 111)
                        if token in ("_n", "_N"):
                            # the row number and the row count are never short for a variable
                            names = []
            if not names:
                refuse(f"variable {token} not found", 111)
            found += names
        if len(found) != 1:
            refuse("too many variables specified", 103)
        if wild:
            # one column matches the pattern (w*2 and a column w2).  The Stata command then
            # weights the regression by that column and everything else by the expression's
            # value (w times 2), which is no estimator; the weight is refused here as it is
            # where no column matches
            refuse(f"variable {text} not found", 111)
        if not self.repmode:
            # the column the text names or abbreviates, for the replications
            self.column_texts[typed] = found[0]

    def fit_model(self) -> None:
        o = self.o
        self.pre_fit_notes()
        if self.has_weights and not self.repmode:
            self._weight_variable()
        try:
            fit, samp = self._fit_once()
        except WooldidError as exc:
            # ppmlhdfe stops with r(3200) on an absorbed slope term whose grouping has a
            # single level; the command then refits once with the continuous-treatment dose
            # controls and the ccc_absorb() slopes as explicit regressors, keeping only i, t
            # and fe() absorbed
            if not (o.poisson and exc.rc == 3200):
                raise
            if not self.repmode:
                moved = (
                    "any continuous treatment controls"
                    if getattr(o, "current_syntax", False)
                    else "any ccc_absorb() controls and continuous treatment controls"
                )
                self.log.caution(
                    "Caution: initial estimation of ppmlhdfe failed, possibly due to inclusion of an absorbed "
                    "categorical fixed effect with only 1 level.\n"
                    f"Falling back to estimation with ppmlhdfe, with {moved} moved out of the absorb() statement "
                    "and into the main regression.\n"
                    "In principle, this fallback solution should usually yield the same results, but will be "
                    "computationally less efficient."
                )
            self._unabsorb_controls()
            fit, samp = self._fit_once()
        if getattr(o, "woolcontrols", ""):
            from ._controls import wool_refit
            if wool_refit(self, fit, samp):
                fit, samp = self._fit_once()
        self.fit = fit
        if o.verbose and not self.repmode:
            self.res.model = fit
        self.progress("Wooldid has finished regression estimation and is preparing to begin margins calculations.")
        self.b = np.asarray(fit.b, dtype=np.float64)
        self.V = None if fit.V is None else np.asarray(fit.V, dtype=np.float64)
        self.omitted = np.asarray(fit.omitted, dtype=bool)
        esamp = np.zeros(self.n, dtype=bool)
        esamp[np.nonzero(samp)[0][np.asarray(fit.sample, dtype=bool)]] = True
        self.esamp = esamp
        # the poisson regression has no residual degrees of freedom: its tests are
        # normal and chi-squared
        self.df_r = np.nan if o.poisson else float(fit.df_r)
        if o.cluster:
            self.vcespec = f"cluster({o.cluster})"
        elif o.robust or o.poisson or self.weight_type == "pweight":
            self.vcespec = "vce(robust)"
        else:
            self.vcespec = "conventional (iid)"
        self.dropped_obs = int(np.sum(self.dropcount & ~esamp)) + self.ifexcl
        if o.poisson:
            with np.errstate(invalid="ignore"):
                lost = int(np.sum(~esamp & self.ifvar & (self.targetflag == 1) & (self.w > 0)))
            if lost > 0:
                self.log.caution(
                    f"Caution: ppmlhdfe excluded {lost} treated observation(s) from the estimation sample."
                )
        if not self.fast:
            nclust = fit.N_clust
            if (not np.isnan(self.df_r) and self.df_r < 1) or (not np.isnan(nclust) and nclust < 2):
                if not np.isnan(nclust) and nclust < 2:
                    raise WooldidError("Error: too few clusters.", rc=459)
                raise WooldidError(
                    f"Error: the model leaves no residual degrees of freedom (e(df_r) = {self.df_r:g}).", rc=459
                )
        if o.contreat:
            # the continuous treatment's cell-containment screen comes before the covariance check
            _feature("_contreat", "after_fit", "contreat()")(self)
        self._degenerate_vce_note()
        # the effect of switching the treatment indicator, row by row
        self.D_tf = self.design.switch("targetflag", 1.0, 0.0, self.vars, self.esamp)

    def _unabsorb_controls(self) -> None:
        """Move the absorbed dose controls and ccc_absorb() slopes into the regressors, in
        the order of the command's fallback regression: the continuous treatment's explicit
        controls, its full dose-control set, the ccc_absorb() slopes, then the rest."""
        ct = getattr(self, "ct", None)
        moved = []
        full = getattr(ct, "fe", "") if ct is not None else ""
        if full:
            moved.append(full)
        ccc = getattr(self, "ccc_absorb_term", "")
        if ccc and ccc not in self.reg_head:
            moved.append(ccc)
        at = 1 if (ct is not None and getattr(ct, "inserter", "")) else 0
        self.reg_head[at:at] = moved
        self.absorb_extra = []
        self.absorb_joined = []
        self.absorb_counts = {}

    def _fit_once(self) -> Tuple[EngineFit, np.ndarray]:
        """Build the design from the current term lists and fit the regression; returns
        the fit and the rows handed to the engine."""
        o = self.o
        if o.regtol < 0:
            # the command passes tol(1e-<regtol>) to the regression command, which reads
            # 1e--1 as no number: reghdfe refuses the option, and ppmlhdfe (run under
            # capture) leaves only its return code
            raise WooldidError("invalid syntax" if o.poisson else "option tol not allowed", rc=198)
        samp = getattr(self, "_fit_sample", self.ifvar)
        terms = parse_terms(self.regression_varlist())
        # the regression command leaves out the rows where a variable of the model is
        # missing; the sample construction has already removed nearly all of them, but a
        # coarsecohortcontrols() range is marked out on its end variables only
        complete = np.ones(self.n, dtype=bool)
        for name in term_variables(self.regression_varlist()) + term_variables(self.absorb_varlist()):
            complete &= ~np.isnan(self.vars[name])
        if not complete[samp].all():
            samp = samp & complete
        if getattr(o, "woolcontrols", ""):
            from ._controls import wool_absorb
            absorb = wool_absorb(self, samp)
        else:
            absorb = absorb_terms(
                self.absorb_varlist(), self.vars, samp, joined=self.absorb_joined, counts=self.absorb_counts
            )
        # the regression command removes singleton groups (and, under poisson, groups
        # with an all-zero outcome) before it expands the factor variables, so the
        # model's columns are those of the rows that remain
        if o.poisson:
            first = _prep.first_pass_rows(absorb, outcome=self.y[samp])
        else:
            fw = self.w[samp] if (self.has_weights and self.weight_type == "fweight") else None
            first = _prep.first_pass_rows(absorb, fweights=fw)
        if not first.all():
            samp = samp.copy()
            samp[np.nonzero(samp)[0][~first]] = False
            absorb = [term.subset(first) for term in absorb]
        try:
            self.design = Design(terms, self.vars, samp)
        except WooldidError as exc:
            # a factor variable outside its domain: the poisson command reports it its own way
            if o.poisson and exc.rc in (452, 3598):
                raise WooldidError("Mata run-time error", rc=3598) from None
            raise
        X = self.design.matrix(self.vars, samp)[samp]
        # the variance the regression command computes: clustered when asked, otherwise
        # heteroskedasticity-robust when asked and also, unasked, under sampling weights
        # and under poisson
        if o.cluster:
            vce = "cluster"
            cnames = o.cluster.split()
            clusters = [self.var(c)[samp] for c in cnames]
        else:
            cnames, clusters = [], []
            vce = "robust" if (o.robust or o.poisson or self.weight_type == "pweight") else "unadjusted"
        spec = EngineSpec(
            y=self.y[samp],
            X=X.toarray(),
            xnames=list(self.design.names),
            absorb=absorb,
            weights=self.w[samp] if self.has_weights else None,
            weight_type=self.weight_type if self.has_weights else None,
            vce=vce,
            clusters=clusters,
            cluster_names=cnames,
            tol=10.0 ** (-o.regtol),
            # fast mode skips the variances of the effects, not the regression's own (its
            # summary statistics are still reported); a replication is read for its
            # coefficients alone
            compute_vce=not (self.fast and self.repmode),
        )
        if o.poisson:
            from ._ppml import fit_ppml

            fit = fit_ppml(spec)
        else:
            from ._ols import fit_ols

            fit = fit_ols(spec)
        return fit, samp

    def _degenerate_vce_note(self) -> None:
        """Say so when the regression's covariance carries no identified variance:
        exactly zero, or rounding residue below a floor relative to the largest
        coefficient.

        The Stata command reads the regression's posted coefficients and covariance,
        which include the constant.  The constant is in ``fit.cons``; its row of the
        covariance is used when the engine supplies it (``fit.V_cons``: its covariance
        with each coefficient, then its own variance).
        """
        o = self.o
        self.vzero = False
        v_cons = getattr(self.fit, "V_cons", None)
        # a model whose only regressor is the constant (no treated cell at all) is screened
        # on the constant's variance
        if self.fast or o.impvalues or self.V is None or (self.V.size == 0 and v_cons is None):
            return
        vmax = float(np.max(np.abs(self.V), initial=0.0))
        if v_cons is not None:
            v_cons = np.abs(np.asarray(v_cons, dtype=np.float64))
            vmax = float(np.nanmax(np.append(v_cons, vmax)))
        coefs = np.append(self.b, getattr(self.fit, "cons", np.nan))
        bmax = float(np.max(np.abs(np.where(np.isnan(coefs), 0.0, coefs)), initial=0.0))
        if not vmax <= (1e-12 * bmax) ** 2:
            return
        self.vzero = True
        if getattr(o, "current_syntax", False):
            self.log.caution(
                "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard "
                "errors could be estimated."
            )
            return
        # a cell-containment caution, when one was shown, already names the cause
        if not getattr(self, "containment_noted", False):
            if o.contreat and o.cluster:
                self.log.caution(
                    "Caution: standard error estimation failed in wooldid's underlying regression - its VCV "
                    "matrix is degenerate for some reason. Check for an overly coarse clustering variable or "
                    "an overly fine cohort (i) variable - analytic clustered SEs tend to perform poorly with "
                    "continuous treatments when clustering is at or above the i-level."
                )
            elif o.cluster:
                self.log.caution(
                    "Caution: standard error estimation failed for wooldid's underlying regression; its VCV "
                    "matrix was degenerate for some reason. Probably, you should check your clustering scheme."
                )
            else:
                tail = (
                    " With lattice(), a cause may be that the lattice is trying to split i-t cells into too "
                    "many groups."
                    if o.lattice
                    else ""
                )
                self.log.caution(
                    "Caution: standard error estimation failed for wooldid's underlying regression; its VCV "
                    "matrix was degenerate for some reason." + tail
                )
        noun = "an all-zero variance-covariance matrix" if vmax == 0 else "a degenerate variance-covariance matrix"
        self.log.caution(f"Caution: the estimation command returned {noun}; no standard errors could be estimated.")

    # ------------------------------------------------------------------ weights
    def build_weights(self) -> None:
        """The weights that turn the cell effects into each estimand."""
        o = self.o
        w = self.w
        es = self.esamp
        cwm = self.var(o.customweightmultiplier) if o.customweightmultiplier else 1.0
        wts: Dict[str, np.ndarray] = {}
        need_cells = o.att_it or o.att_itime or o.att_i
        with np.errstate(invalid="ignore"):
            post = np.where(es, (self.t >= self.ttre).astype(float), np.nan)
            post = np.where(es & (self.t < self.ttre) & ~np.isnan(self.ttre) & (self._t != 0), 2.0, post)
        post = np.where(es & np.isnan(self.ttre), 3.0, post)
        post = np.where(np.isnan(post), 4.0, post)
        everyone = np.ones(self.n, dtype=bool)
        if need_cells:
            w_per_it = by_sum(np.where(es, w, 0.0), [self.i, self.t], everyone)
        if o.att_i:
            w_per_i = by_sum(np.where(es, w, 0.0), [post, self.i], everyone)
            with np.errstate(divide="ignore", invalid="ignore"):
                v = w * cwm / w_per_i
            wts["att_i"] = np.where(np.isfinite(v), v, 0.0)
        if o.att_itime:
            tag = tag_first([self.i, self.t], es).astype(float)
            t_per_i = by_sum(tag, [post, self.i], everyone)
            with np.errstate(divide="ignore", invalid="ignore"):
                v = w * cwm / (w_per_it * t_per_i)
            wts["att_itime"] = np.where(np.isfinite(v), v, 0.0)
        if need_cells:
            with np.errstate(divide="ignore", invalid="ignore"):
                v = w * cwm / w_per_it
            wts["att_it"] = np.where(np.isfinite(v), v, 0.0)
        if o.att:
            wts["att"] = w * cwm * np.ones(self.n)
        self.wts = wts
        self.items = [k for k in ESTIMANDS if getattr(o, k)]

    # ------------------------------------------------------------------ linear combinations
    def combo(self, D: sp.csr_matrix, weights: np.ndarray, mask: np.ndarray) -> Optional[np.ndarray]:
        """Coefficient combination of the weighted average of ``D``'s rows over ``mask``."""
        m = np.asarray(mask, dtype=bool) & self.esamp
        if not m.any():
            return None
        ww = np.where(m, weights, 0.0)
        ww = np.where(np.isnan(ww), 0.0, ww)
        tot = ww.sum()
        if not tot > 0:
            return None
        return np.asarray(D.T @ ww).ravel() / tot

    def critical(self, df: Optional[float] = None) -> float:
        df = self.df_r if df is None else df
        alpha = (100.0 - self.level) / 200.0
        if df is None or np.isnan(df):
            return float(stats.norm.isf(alpha))
        return float(stats.t.isf(alpha, df))

    def stat_row(self, est: float, var: float, df: Optional[float] = None) -> np.ndarray:
        """``[estimate, se, t, p, lb, ub]`` from an estimate and its variance."""
        row = np.full(6, np.nan)
        row[0] = est
        if self.fast or var is None or np.isnan(var):
            return row
        df = self.df_r if df is None else df
        if not var > 0:
            return row
        se = float(np.sqrt(var))
        row[1] = se
        tstat = est / se
        row[2] = tstat
        if df is None or np.isnan(df):
            row[3] = 2.0 * stats.norm.sf(abs(tstat))
        else:
            row[3] = 2.0 * stats.t.sf(abs(tstat), df)
        crit = self.critical(df)
        row[4] = est - crit * se
        row[5] = est + crit * se
        return row

    def lincom(self, c: Optional[np.ndarray]) -> np.ndarray:
        """The six-entry row of one linear combination of the coefficients."""
        if c is None:
            return np.full(6, np.nan)
        est = float(c @ self.b)
        var = None if (self.fast or self.V is None) else float(c @ self.V @ c)
        return self.stat_row(est, var)

    def margin(self, D: sp.csr_matrix, weights: np.ndarray, mask: np.ndarray) -> np.ndarray:
        return self.lincom(self.combo(D, weights, mask))

    def margin_over(
        self, D: sp.csr_matrix, weights: np.ndarray, mask: np.ndarray, groups: np.ndarray
    ) -> Tuple[np.ndarray, np.ndarray]:
        """Averages within each level of ``groups``: (levels, combination matrix)."""
        m = np.asarray(mask, dtype=bool) & self.esamp
        levels = np.unique(groups[m])
        levels = levels[~np.isnan(levels)]
        C = np.zeros((levels.size, self.design.k))
        for r, lv in enumerate(levels):
            c = self.combo(D, weights, m & (groups == lv))
            if c is not None:
                C[r] = c
        return levels, C

    def wald(self, C: np.ndarray) -> Tuple[float, int]:
        """p-value and rank of the Wald test that ``C b = 0``.

        The covariance of the constraints is inverted the way Stata inverts a
        symmetric matrix (:func:`generalized_inverse_columns`): when it is singular,
        whole constraints are set aside rather than directions, so the statistic
        is the Wald statistic of the constraints that are kept and its degrees of
        freedom their number.  A test with no constraint left has no p-value.
        """
        if self.V is None or C.shape[0] == 0:
            return np.nan, 0
        est = C @ self.b
        cov = C @ self.V @ C.T
        cov = (cov + cov.T) / 2.0
        if not np.all(np.isfinite(cov)) or not np.all(np.isfinite(est)):
            return np.nan, 0
        kept = generalized_inverse_columns(cov)
        rank = len(kept)
        if rank == 0:
            return np.nan, 0
        sub = cov[np.ix_(kept, kept)]
        stat = float(est[kept] @ np.linalg.solve(sub, est[kept]))
        if np.isnan(self.df_r):
            return float(stats.chi2.sf(stat, rank)), rank
        return float(stats.f.sf(stat / rank, rank, self.df_r)), rank

    # ------------------------------------------------------------------ stage 2
    def relative_periods(self) -> None:
        """The event-study horizons that have at least one estimated cell."""
        self.horizlist: List[int] = []
        self.relyr: List[int] = []
        from ._screens import unresolved_window

        unresolved_window(self)
        if self.espre + self.espl <= 0:
            return
        # a horizon is reported when the fitted model keeps some coefficient of a treated
        # cell at that horizon (the cell indicator itself, or a term built on it)
        # (a cohort whose code is the lowest level of ``_i``, which only a cohort coded 0
        # can be, is that factor's base level and is not read here, as in the Stata command)
        live_t = set()
        levels_i = self.design._levels.get("_i", np.zeros(0))
        base_i = float(levels_i[0]) if levels_i.size else np.nan
        for block, k, cell_i, cell_t in self._cell_columns(adjacent=True):
            if not self.omitted[block.offset + k] and cell_i != base_i:
                live_t.add(cell_t)
        for horiz in range(self.horizonstarter, self.horizonend + 1):
            if float(horiz) in live_t:
                self.horizlist.append(horiz)
                self.relyr.append(horiz - self.min_t - 1)
        if not self.relyr:
            realized = np.unique(self._t[self.ifvar & (self._t > 0)])
            hit = np.any((realized >= self.horizonstarter) & (realized <= self.horizonend))
            end = "" if getattr(self.o, "current_syntax", False) else " "
            if hit:
                raise WooldidError(
                    "Error: the fitted model carries no estimable treatment-effect coefficient at any of the "
                    "requested event-study relative periods. Check your specified controls and fixed effects." + end,
                    rc=459,
                )
            raise WooldidError(
                "Error: no treated unit is observed at any of the requested event-study relative periods." + end,
                rc=459,
            )

    def _cell_columns(self, adjacent: bool = False):
        """The design columns built on a treated cell.

        Yields ``(block, column, cohort level, period level)`` for every column whose
        term carries ``_i``, ``_t`` and ``targetflag`` as factors, with ``targetflag``
        at 1.  With ``adjacent`` the three must also stand next to one another in that
        order, as they do in the cell term and in every term built by extending it.
        """
        for block in self.design.blocks:
            cats = [f.var for f in block.cat]
            if not all(v in cats for v in ("_i", "_t", "targetflag")):
                continue
            pi, pt, pf = cats.index("_i"), cats.index("_t"), cats.index("targetflag")
            if adjacent:
                order = [f.var for f in block.term.factors]
                a = order.index("_i")
                if order[a : a + 3] != ["_i", "_t", "targetflag"]:
                    continue
            for k in range(len(block.names)):
                if block.combos[k, pf] == 1:
                    yield block, k, float(block.combos[k, pi]), float(block.combos[k, pt])

    def _stata_base_marked(self, block, k: int) -> List[str]:
        """The factors of column ``k`` of ``block`` whose level Stata writes as ``...0b.``
        in the coefficient name: the factor's base level, when the level's printed form
        ends in 0 (the screen of wooldid_ccscreen skips a name containing ``0b.``)."""
        out = []
        for j, f in enumerate(block.cat):
            level = float(block.combos[k, j])
            base = self.design.base_level(f, self.vars)
            if base is not None and level == base and format_level(level).endswith("0"):
                out.append(f.var)
        return out

    def _omitted_name(self, block, k: int) -> str:
        """Column ``k`` of ``block`` spelled as Stata names an omitted coefficient: each
        factor's level marked ``b`` at the factor's base level and ``o`` elsewhere, each
        continuous variable as ``co.<name>`` (``4o._i#1o._t#1o.targetflag#co.dose``)."""
        parts = []
        for j, f in enumerate(block.cat):
            level = float(block.combos[k, j])
            base = self.design.base_level(f, self.vars)
            mark = "b" if base is not None and level == base else "o"
            parts.append(f"{format_level(level)}{mark}.{f.var}")
        parts += [f"co.{v}" for v in block.cont]
        return "#".join(parts)

    def _dose_order(self) -> int:
        """The polynomial order of the dose: the most ``c.<dose>`` factors in one term."""
        name = self.user_name(self.o.contreat)
        return max([b.cont.count(name) for b in self.design.blocks] + [1])

    def _piece_takes_cell(self, block, k: int, rows: np.ndarray, latv: str, poly: int) -> bool:
        """Under untreatedZero with a lattice, whether a dropped piece dummy (cell#level)
        is a dropped treated dummy: its piece has estimation rows, and it holds more than
        ``poly`` distinct dose values or its cell's dose is zero throughout.  Any other
        piece is left to the lattice within-piece refusal."""
        lev = float(block.combos[k, [f.var for f in block.cat].index(latv)])
        dose = self.var(self.o.contreat)
        cell = rows & self.esamp
        piece = cell & (self.vars[latv] == lev)
        if not piece.any():
            return False
        if np.unique(dose[piece]).size > poly:
            return True
        vals = dose[cell]
        return bool(vals.min() == 0 and vals.max() == 0)

    def _dose_in_user_terms(self) -> bool:
        """Whether fe() or controls() carries a term on the dose (``fe(i#t#c.dose)``).  Such
        a term can take the treated cells' dose terms out of the fit by construction, so
        the dose-term screen does not read the fit."""
        o = self.o
        # the options hold the user's own spelling, not the model's alias for the column
        names = {o.contreat, self.user_name(o.contreat)}
        for word in f"{o.fe or ''} {o.controls or ''}".replace("#", " ").split():
            word = word.replace("(", "").replace(")", "")
            if word.rsplit(".", 1)[-1] in names:
                return True
        return False

    def collinearity_screen(self) -> None:
        """Screens for treated-cell terms the regression dropped (wooldid_ccscreen).

        A dropped cell indicator whose cell has observations is refused (the cell's
        effect is not estimated); a dropped term that interacts a cell with something
        else gets a caution.  Under ``contreatcontrols(untreatedZero)`` a dropped dose or
        woolcontrols() slope of a cell carrying a nonzero dose is refused, and with a
        lattice a dropped piece dummy that stands for its cell is a dropped treated
        dummy.  A column Stata names with a ``0b.`` level is not examined.  Under
        ``interactivecontrols()`` a control whose every cell slope was dropped is named.
        """
        o = self.o
        current = bool(getattr(o, "current_syntax", False))
        # the dose-term screen reads the fit first; the loop below leaves the dose terms
        # of the cells it names to its message (under verbose the loop lists them as
        # before).  The message follows every refusal here and the woolcontrols() screen:
        # run_estimation issues it from dose_found
        found = None
        self.dose_found = None
        if (
            current
            and o.contreat
            and o.contreatcontrols != "untreatedZero"
            and not self._dose_in_user_terms()
        ):
            found = _feature("_contreat", "dose_drop", "contreat()")(self)
            # A draw can lose a dose term even when the observed fit was sound.
            # Each engine handles a failed fit and reports its count, including
            # under safety(off).  Only the observed run issues the full message.
            short, _, pooled = found
            if self.repmode and (short or pooled):
                raise WooldidError("", rc=322)
        named = set(found[1]) if (found and not o.verbose) else set()
        self.dose_found = found
        if not self.omitted.any():
            return
        ivar, tvar = self.names["i"], self.names["t"]
        cautions = 0
        n_uz = 0
        refuse: Optional[WooldidError] = None
        if self.safety != "off":
            names = self.design.names
            live_names = {nm for nm, om in zip(names, self.omitted) if not om}
            with np.errstate(invalid="ignore"):
                tf1 = self.ifvar & (self.targetflag == 1) & (self.w > 0)
            uz = bool(o.contreat) and o.contreatcontrols == "untreatedZero"
            latv = getattr(getattr(self, "ct", None), "latvar", None) if (o.contreat and o.lattice) else None
            piece_rules = current and uz and bool(latv)
            poly = self._dose_order() if piece_rules else 1
            interlist = getattr(self, "interlist", [])
            if current:
                from ._controls import cell_slope_varies
            for block, k, cell_i, cell_t in self._cell_columns():
                col = block.offset + k
                if not self.omitted[col] or names[col] in live_names:
                    continue
                piece = (
                    piece_rules
                    and len(block.term.factors) == 4
                    and not block.cont
                    and block.term.factors[3].var == latv
                )
                base0 = self._stata_base_marked(block, k) if current else []
                # a piece dummy whose only base-marked factor is the lattice at level 0
                # (Stata's ``#0b.<lattice>`` ending) goes on to the piece rule below
                level0 = piece and float(block.combos[k, [f.var for f in block.cat].index(latv)]) == 0
                if base0 and not (level0 and base0 == [latv]):
                    continue
                extra = len(block.term.factors) > 3
                if extra and o.lattice and not o.verbose and o.contreatcontrols != "untreatedZero":
                    continue
                rows = tf1 & (self._i == cell_i) & (self._t == cell_t)
                if not rows.any():
                    continue
                if piece:
                    if self._piece_takes_cell(block, k, rows, latv, poly):
                        extra = False
                    elif base0:
                        continue
                relyr = format_level(cell_t - self.min_t - 1)
                where = f"{ivar} == {format_level(cell_i)}, relative-{tvar} == {relyr}"
                dose = bool(o.contreat) and self.user_name(o.contreat) in block.cont
                if extra and uz:
                    # every such term is cell-interacted there, so a dropped slope in a
                    # cell that carries a dose leaves the cell's effect unidentified; a
                    # woolcontrols() slope whose x' takes one value in the cell is a
                    # structurally zero column, not a rank failure
                    if current:
                        slope = dose or any(
                            c in block.cont and cell_slope_varies(self, c, cell_i, cell_t) for c in interlist
                        )
                    else:
                        slope = dose or any(c in block.cont for c in interlist)
                    if slope and np.any(rows & self.esamp & (self.var(o.contreat) != 0)):
                        n_uz += 1
                        refuse = refuse or WooldidError("", rc=322)
                if not extra:
                    separated = bool(o.poisson) and not np.any(rows & self.esamp)
                    if separated:
                        lines = [
                            f"Error: ppmlhdfe dropped every observation of the treated i-t cell {where}. "
                            "Specify safety(off) to proceed anyway."
                        ]
                    else:
                        hint = "; with woolcontrols(), the noabsorb suboption may avoid this" if getattr(self, "wool_layout", "noabsorb") != "noabsorb" else ""
                        lines = [f"Error: a treated cohort-period dummy coefficient was dropped for multicollinearity{hint}."]
                    if o.verbose:
                        if current:
                            lines.append(f"The specific problematic coefficient is: {self._omitted_name(block, k)}")
                        else:
                            lines.append(f"The specific problematic coefficient is: {names[col]}")
                    if not separated:
                        if current:
                            lines.append(f"The problem seems to be with the treatment dummy for {where}.")
                            if o.contreat:
                                lines.append(
                                    "Specify contreatwithin if you have a continuous treatment intensity variable "
                                    "and wish to partial out any level effect of treatment when the treatment "
                                    "intensity is 0."
                                )
                        else:
                            lines.append(f"The problem seems to be with the treatment dummy for {where}")
                            if o.contreat:
                                lines.append(
                                    "Specify contreatwithin if you have a continuous treatment intensity variable and "
                                    "wish to partial out any level effect of treatment when the treatment intensity "
                                    "is 0 (e.g., like when including i-t FE in such a specification)."
                                )
                    lines.append("You can ignore this check if you specify safety(off), but be careful.")
                    error = WooldidError("\n".join(lines), rc=322)
                    if not o.verbose:
                        raise error
                    self.log.note("\n".join(lines))
                    refuse = refuse or error
                    continue
                # a dose slope in a cell whose dose is zero throughout is a structurally
                # zero column, not a rank failure
                if dose and not np.any(rows & self.esamp & (self.var(o.contreat) != 0)):
                    continue
                if dose and (cell_i, cell_t) in named:
                    continue
                if o.lattice and not o.verbose:
                    continue
                # so is a woolcontrols() slope whose x' takes one value in the cell
                if current and any(
                    c in block.cont and not cell_slope_varies(self, c, cell_i, cell_t) for c in interlist
                ):
                    continue
                if cautions == 0:
                    if current:
                        text = (
                            "Caution: a treatment period coefficient interacted with something (likely, a term "
                            "implementing a continuous treatment variable or a woolcontrols() control) was "
                            "dropped for multicollinearity.\n"
                            "This could imply your results are not identified, depending on exactly what was dropped."
                        )
                    else:
                        text = (
                            "Caution: a treatment period coefficient interacted with something (likely, a term "
                            "implementing a continuous treatment variable or an interactive control variable) was "
                            "dropped for multicollinearity.\n"
                            "This could imply your results are not identified, depending on exactly what was dropped."
                        )
                    if not o.verbose:
                        text += "\nRe-estimate with option verbose for details on what was dropped."
                    self.log.caution(text)
                if o.verbose:
                    if current:
                        self.log.note(
                            f"The specific problematic coefficient is: {self._omitted_name(block, k)}\n"
                            "Given we are looking at something with an _i _t (other items here) structure, "
                            f"the problem values of {ivar} and relative-{tvar} are {format_level(cell_i)}, {relyr}."
                        )
                    else:
                        self.log.note(
                            f"The specific problematic coefficient is: {names[col]}\n"
                            "Given we are looking at something with an _i _t (other items here) structure,\n"
                            f"the problem values of {ivar} and relative-{tvar} are {format_level(cell_i)}, {relyr}."
                        )
                cautions += 1
        if cautions > 0:
            self.log.caution(f"Note: the multicollinearity caution above was triggered {cautions} times total.")
        if current and n_uz > 0:
            tail = (
                "Specify safety(off) to proceed anyway."
                if o.verbose
                else "Re-estimate with option verbose for details on what was dropped, or specify safety(off) to "
                "proceed anyway."
            )
            raise WooldidError(
                f"Error: under contreatcontrols(untreatedZero), {n_uz} dose-slope or woolcontrols() slope term(s) "
                f"of treated cohort-period cells with nonzero {o.contreat} were dropped for multicollinearity. "
                + tail,
                rc=322,
            )
        if refuse is not None:
            # under verbose every dropped dummy has been listed above, and the command
            # stops with no further text
            if refuse.message and not current:
                raise refuse
            raise WooldidError("", rc=322)
        if o.contreat:
            # the lattice within-piece refusal and the all-dose-slopes-dropped caution
            _feature("_contreat", "dose_screens", "contreat()")(self)

        # a control with no variation inside any treated cell loses every cell slope
        permfast = bool(o.permute) and not self.repmode and self.fast
        if o.interactivecontrols and (not self.fast or permfast) and self.safetyinput != "off":
            for cname, user in zip(getattr(self, "interlist", []), o.interactivecontrols.split()):
                live = dropped = 0
                for block, k, _, _ in self._cell_columns():
                    if cname in block.cont:
                        if self.omitted[block.offset + k]:
                            dropped += 1
                        else:
                            live += 1
                if live == 0 and dropped > 0:
                    self.log.caution(
                        f"Caution: every treated cohort-period slope term for the interactive control {user} was "
                        f"dropped for multicollinearity: {user} does not vary within the cohort-period cells."
                    )

    @staticmethod
    def horizon_name(relyr: int) -> str:
        return f"pre{abs(relyr)}" if relyr < 0 else f"post{relyr}"

    def has_pre_average(self) -> bool:
        o = self.o
        if not o.esfixedbaseperiod:
            return self.espre > 0
        return o.esrelativeto < -1 or (self.min_t > 2 or (self.min_t > 1 and not o.timetrends))

    def masks(self) -> None:
        with np.errstate(invalid="ignore"):
            tf1 = self.ifvar & (self.targetflag == 1)
            self.m_post = tf1 & (self.t >= self.ttre)
            self.m_pre = tf1 & (self.t < self.ttre) & (self._t != 0)
            self.m_window = tf1 & (self._t >= self.horizonstarter) & (self._t <= self.horizonend)
            self.m_jointpre = (
                self.ifvar
                & (self.t < self.ttre)
                & ~np.isnan(self.ttre)
                & ((self._t == 0) | (self._t >= self.horizonstarter))
            )

    def main_effects(self) -> None:
        """Overall effects, pre-treatment averages and event-study rows."""
        from ._screens import require_subpop

        self.mainpre = False
        pre_rows: "OrderedDict[str, np.ndarray]" = OrderedDict()
        for item in self.items:
            self.progress(
                f"Wooldid is now computing {item} estimates for the full sample, including event study estimates."
            )
            require_subpop(self, self.m_post)
            self.rows[f"main:{item}"] = self.margin(self.D_tf, self.wts[item], self.m_post)
            if self.has_pre_average():
                require_subpop(self, self.m_pre)
                pre_rows[f"pretreatment:{item}"] = self.margin(self.D_tf, self.wts[item], self.m_pre)
                self.mainpre = True
            if self.espre + self.espl > 0:
                horizitem = "att" if item == "att" else "att_it"
                if horizitem not in self.es:
                    require_subpop(self, self.m_window)
                    self.event_study_family(horizitem, self.D_tf, self.wts[horizitem])
        self.rows.update(pre_rows)

    def event_study_family(self, key: str, D: sp.csr_matrix, weights: np.ndarray) -> None:
        levels, C = self.margin_over(D, weights, self.m_window, self._t)
        relyr = [int(lv - self.min_t - 1) for lv in levels]
        if relyr != list(self.relyr):
            # the horizons realized by the treated rows and those the fitted model keeps a
            # coefficient for cannot be laid side by side (the Stata command stops here too)
            raise WooldidError("conformability error", rc=503)
        rows = np.vstack([self.lincom(c) for c in C]) if len(C) else np.zeros((0, 6))
        fam = {
            "relyr": relyr,
            "names": [self.horizon_name(r) for r in relyr],
            "rows": rows,
            "C": C,
            "b": C @ self.b,
            "V": None if (self.fast or self.V is None) else C @ self.V @ C.T,
        }
        self.es[key] = fam

    def joint_tests(self) -> None:
        """Joint test that every reported pre-treatment coefficient is zero."""
        o = self.o
        if getattr(o, "current_syntax", False):
            return
        if o.suppressjointtests or o.bootstrap or o.permute or self.fast:
            return
        if not (self.espre > 1):
            return
        if o.esfixedbaseperiod and not self.has_pre_average():
            return
        if len(self.relyr) < 2 or not self.relyr[1] < 0:
            return
        self.progress("Wooldid is now computing pre-treatment horizon effect joint tests.")
        if o.att:
            self.joint["joint_horiz"] = self._pre_joint(self.D_tf, self.wts["att"])
        if o.att_i or o.att_itime or o.att_it:
            self.joint["joint_horiz_i"] = self._pre_joint(self.D_tf, self.wts["att_it"])

    def _pre_joint(self, D: sp.csr_matrix, weights: np.ndarray, extra_mask: Optional[np.ndarray] = None) -> float:
        mask = self.m_jointpre if extra_mask is None else (self.m_jointpre & extra_mask)
        levels, C = self.margin_over(D, weights, mask, self._t)
        if levels.size < 2:
            return np.nan
        contrasts = C[1:] - C[0]
        p, _ = self.wald(contrasts)
        return p

    # ------------------------------------------------------------------ diagnostics
    def composition(self) -> None:
        """Event-study composition table: who contributes to each horizon."""
        if self.espre + self.espl <= 0 or self.repmode:
            return
        o = self.o
        es = self.esamp
        cwm = self.var(o.customweightmultiplier) if o.customweightmultiplier else 1.0
        wa = self.w * cwm
        wpit = by_sum(np.where(es, self.w, 0.0), [self.i, self.t], np.ones(self.n, dtype=bool))
        with np.errstate(divide="ignore", invalid="ignore"):
            wit = wa / wpit
        wit = np.where(np.isfinite(wit), wit, 0.0)
        clus = None
        if o.cluster and len(o.cluster.split()) == 1:
            clus = self.var(o.cluster)
        with np.errstate(invalid="ignore"):
            inwin = es & (self.targetflag == 1) & (self._t >= self.horizonstarter) & (self._t <= self.horizonend)
        if not inwin.any():
            return
        self.e_escomp = self._composition_table(self.relyr, inwin, wa, wit, clus)
        with np.errstate(invalid="ignore"):
            ref = es & (self._t == 0) & ~np.isnan(self.ttre)
            trt = es & ~np.isnan(self.ttre)
        self.escomp_scalars = {
            "escomp_refN": float(ref.sum()),
            "escomp_refnunits": float(n_groups([self.i], ref)),
            "escomp_refncoh": float(n_groups([self.ttre], ref)),
            "escomp_refW": float(wa[ref].sum()) if ref.any() else 0.0,
            "escomp_trtN": float(trt.sum()),
            "escomp_trtW": float(wa[trt].sum()) if trt.any() else 0.0,
        }

    def _composition_table(self, relyr: Sequence[int], inwin: np.ndarray, wa, wit, clus) -> pd.DataFrame:
        out = np.zeros((len(relyr), 8))
        wtot = witot = 0.0
        for r, ry in enumerate(relyr):
            h = ry + self.min_t + 1
            m = inwin & (self._t == h)
            out[r, 7] = ry
            if not m.any():
                continue
            out[r, 0] = n_groups([self.ttre], m)
            out[r, 1] = n_groups([self._i], m)
            out[r, 2] = n_groups([clus], m) if clus is not None else np.nan
            out[r, 3] = m.sum()
            out[r, 4] = wa[m].sum()
            out[r, 5] = wa[m].sum()
            out[r, 6] = wit[m].sum()
            wtot += out[r, 5]
            witot += out[r, 6]
        if wtot > 0:
            out[:, 5] /= wtot
        if witot > 0:
            out[:, 6] /= witot
        cols = ["ncohorts", "nunits", "nclusters", "nobs", "sumw_att", "wshare_att", "wshare_att_it", "relyr"]
        return pd.DataFrame(out, index=[self.horizon_name(r) for r in relyr], columns=cols)

    # ------------------------------------------------------------------ stored results
    def main_table(self) -> pd.DataFrame:
        o = self.o
        names: List[str] = []
        body: List[np.ndarray] = []
        for name, row in self.rows.items():
            names.append(name)
            body.append(np.append(row, np.nan))
        fams = []
        if o.att and "att" in self.es:
            fams.append(("ES_att", "att"))
        if (o.att_i or o.att_it or o.att_itime) and "att_it" in self.es:
            fams.append(("ES_att_it", "att_it"))
        if o.contreat:
            if o.att and "ame" in self.es:
                fams.append(("ES_ame", "ame"))
            if (o.att_i or o.att_it or o.att_itime) and "ame_it" in self.es:
                fams.append(("ES_ame_it", "ame_it"))
        for eq, key in fams:
            fam = self.es[key]
            for nm, row, ry in zip(fam["names"], fam["rows"], fam["relyr"]):
                names.append(f"{eq}:{nm}")
                body.append(np.append(row, ry))
        lt = level_text(self.level)
        stat = "t"
        if o.poisson and not o.impvalues:
            stat = "z"
        cols = ["estimate", "se", stat, "p", f"lb_{lt}ci", f"ub_{lt}ci", "relyr"]
        return pd.DataFrame(np.vstack(body), index=names, columns=cols)

    def post(self) -> None:
        o = self.o
        e = self.e
        fit = self.fit
        main = self.main_table()
        tables = [(None, main)]
        for sg, (table, _) in self.sg_tables.items():
            tables.append((sg, table))
        bnames: List[str] = []
        bvals: List[float] = []
        ses: List[float] = []
        for sg, table in tables:
            for name, est, se in zip(table.index, table["estimate"], table["se"]):
                bnames.append(name.replace(":", "_") if sg is None else name.replace(":", f"_SG{sg}_"))
                bvals.append(est)
                ses.append(se)
        bvals_arr = np.array(bvals, dtype=np.float64)
        var = np.array(ses, dtype=np.float64) ** 2
        has_v = not np.all(np.isnan(var))
        if getattr(self, "amevoid", False):
            bvals_arr = np.where(np.isnan(bvals_arr), 0.0, bvals_arr)
        if o.cluster and not getattr(self, "amescrub", False) and not self.fast:
            self._identical_se_note(bvals_arr, np.array(ses, dtype=np.float64))
        e.matrix("b", bvals_arr[None, :], rows=["y1"], cols=bnames)
        if has_v:
            n_missing = int(np.isnan(var).sum())
            if n_missing:
                var = np.where(np.isnan(var), -1e100, var)
                e.macro(
                    "caution_V",
                    f"e(V) contains placeholder values for the {n_missing} of {var.size} estimates for which "
                    "standard errors could not be estimated.",
                )
            e.matrix("V", np.diag(var), rows=bnames, cols=bnames)
        if not np.isnan(self.df_r):
            e.scalar("df_r", self.df_r)
        e.scalar("N", fit.N)
        e.macro("depvar", self.names["y"])
        e.macro("properties", "b V" if has_v else "b")

        # event-study vectors and covariance blocks
        vblocks: List[str] = []
        vblockn = 0
        vesheld: List[str] = []
        for key, fam in self.es.items():
            # the fast run that permute() makes by default posts no event-study vectors
            if not fam["names"] or (self.fast and o.permute):
                continue
            if not (getattr(self, "amevoid", False) and key.startswith("ame")):
                e.matrix(f"b_es_{key}", np.asarray(fam["b"])[None, :], rows=["r1"], cols=fam["names"])
            e.scalar(f"numpre_{key}", sum(1 for nm in fam["names"] if nm.startswith("pre")))
            Vf = fam.get("V")
            if Vf is None:
                continue
            diag = np.diag(Vf)
            good = (diag > 0) & np.isfinite(diag)
            if not good.any():
                continue
            if fam.get("withhold_V"):
                # withheld under cell containment; the bootstrap (without boottstat) posts its
                # replication covariance for these families, so they are named
                if o.bootstrap and not o.boottstat and not self.repmode and key.startswith("ame"):
                    vesheld.append(key)
                continue
            e.matrix(f"V_es_{key}", Vf, rows=fam["names"], cols=fam["names"])
            nbad = int((~good).sum())
            if nbad:
                e.macro(
                    f"caution_V_es_{key}",
                    f"e(V_es_{key}) contains placeholder and invalid values for {nbad} of {len(diag)} horizons.",
                )
                e.scalar(f"es_ndegen_{key}", nbad)
        if vesheld:
            e.macro("wdid_vesheld", " ".join(vesheld))

        if has_v and not self.repmode:
            order = ["att", "att_it", "ame", "ame_it"]
            for sg in self.sglist:
                order += [f"att_s{sg}", f"att_it_s{sg}", f"ame_s{sg}", f"ame_it_s{sg}"]
            for key in order:
                if f"V_es_{key}" not in e.matrices:
                    continue
                nspliced = self._splice(key, bnames)
                if nspliced:
                    vblocks.append(key)
                    vblockn += nspliced

        if getattr(self, "e_escomp", None) is not None:
            e.matrix("escomp", self.e_escomp)
            for key, table in getattr(self, "e_escomp_sg", {}).items():
                e.matrix(f"escomp_s{key}", table)
            for k, v in self.escomp_scalars.items():
                e.scalar(k, v)

        e.macro("cmdline", self.cmdline)
        e.macro("cmd", "wooldid")
        e.macro("estimate_type", "fixed_reference_period" if o.esfixedbaseperiod else "pooled_reference_period")
        if o.anticipation > 0:
            e.scalar("anticipation", o.anticipation)

        scalars = [("N", fit.N), ("Nclus", fit.N_clust), ("ll", fit.ll), ("ll_0", fit.ll_0)]
        if o.poisson:
            scalars += [("r2pseud", fit.r2_p), ("chi2", fit.chi2)]
        else:
            scalars += [
                ("r2", fit.r2),
                ("r2adj", fit.r2_a),
                ("r2_within", fit.r2_within),
                ("r2_withinadj", fit.r2_a_within),
                ("F", fit.F),
            ]
        scalars += [("rmse", fit.rmse), ("rss", fit.rss)]
        for name, value in scalars:
            if value is not None and not np.isnan(value):
                e.scalar(name, value)
        e.scalar("N_dropped", self.dropped_obs)

        e.macro("wdid_vcvstate", "analytic-diagonal" if has_v else "absent")
        if vblocks:
            e.macro("wdid_vcvstate", "analytic-blocks")
            e.macro("wdid_vblocks", " ".join(vblocks))
            e.scalar("wdid_vblockn", vblockn)
        if not np.isnan(fit.N_clust):
            e.scalar("N_clust", fit.N_clust)
        if o.cluster:
            e.macro("clustvar", o.cluster)
        if has_v:
            if o.impvalues and getattr(o, "current_syntax", False):
                # e(V) holds the Ibragimov-Muller variances (impvalues requires cluster())
                e.macro("vce", "impvalues")
                e.macro("vcetype", "IM")
            elif o.cluster or o.robust or o.poisson or self.weight_type == "pweight":
                e.macro("vce", "cluster" if o.cluster else "robust")
                e.macro("vcetype", "Robust")
            else:
                e.macro("vce", "ols")
        if not o.suppressjointtests:
            # a test that was made and has no p-value is posted as missing
            for key, value in self.joint.items():
                if value is not None:
                    e.scalar(key, value)
        for sg, (table, _) in self.sg_tables.items():
            e.matrix(f"wdidsgresults_{sg}", table)
        e.matrix("wdidmainresults", main)

        if o.impvalues:
            who = f"cluster({o.cluster})" if o.cluster else "the resampling groups"
            e.macro("wdid_vcespec", f"Ibragimov-Muller p-values over {who} (t on G-1 df)")
        else:
            e.macro("wdid_vcespec", self.vcespec)
        e.macro("wdid_poisson", "poisson" if o.poisson else "")
        e.macro("wdid_contreat", o.contreat)
        e.macro("wdid_sgvar", o.subgroups)
        e.macro("wdid_sglist", " ".join(self.sglist))
        flags = [name if getattr(o, name) else "" for name in ESTIMANDS]
        e.macros["wdid_estimands"] = " ".join(flags)
        e.macro("wdid_cwm", o.customweightmultiplier)
        e.scalar("level", self.level)
        e.macro("wdid_cetype", o.contreatelasticitytype)
        e.macro("wdid_suppressjt", "suppressjointtests" if o.suppressjointtests else "")
        e.macro("wdid_adversarial", "adversarial" if getattr(self, "adversarial_on", False) else "")
        if o.summarystats:
            e.macro("wdid_sumstats", "summarystats")
        e.macro("wdid_espre", str(self.espre))
        e.macro("wdid_esrel", str(o.esrelativeto))
        e.macro("wdid_timetrends", "timetrends" if o.timetrends else "")
        e.macro("wdid_fastnose", "fastnose" if o.fastnose else "")
        e.macro("wdid_replayv", "3" if getattr(o, "current_syntax", False) else "2")

    def _identical_se_note(self, est: np.ndarray, se: np.ndarray) -> None:
        """Caution when three or more reported standard errors coincide although their
        estimates differ, the mark of a clustered variance that failed."""
        n = est.size
        most = 0
        if n >= 3:
            usable = ~np.isnan(se) & (se != 0)
            for a in range(n - 1):
                if not usable[a]:
                    continue
                later = slice(a + 1, n)
                same_se = np.abs(se[a] - se[later]) / (np.abs(se[later]) + 1.0) <= 1e-12
                other_b = np.abs(est[a] - est[later]) / (np.abs(est[later]) + 1.0) > 1e-9
                most = max(most, 1 + int(np.sum(usable[later] & same_se & other_b)))
        if most >= 3 and getattr(self.o, "current_syntax", False):
            self.log.caution(
                f"Caution: {most} standard errors appear to be identical under a cluster-type VCE. This usually "
                "indicates a failure of analytic clustered standard error estimation."
            )
        elif most >= 3:
            self.log.caution(
                f"Caution: {most} standard errors appear to be identical under a cluster-type VCE. This usually "
                "indicates a failure of analytic clustered standard error estimation. You should investigate this "
                "and/or consider either using a different approach to SE estimation or changing your cluster "
                "and/or i variables so that clustering occurs at a finer level of aggregation than i."
            )

    def _splice(self, key: str, bnames: List[str]) -> int:
        """Write a family's event-study covariance block into e(V); returns the number
        of off-diagonal pairs written.

        The family is left alone unless every horizon with a variance in e(V) is found
        by name and agrees with the block's own diagonal (the two are the same number
        computed twice whenever e(V) holds the analytic variances).  Rows whose e(V)
        variance is not positive keep a zero row and column.
        """
        V = self.e.matrices["V"]
        block = self.e.matrices[f"V_es_{key}"]
        E = block.to_numpy(dtype=np.float64)
        m = E.shape[0]
        if V.shape[0] < 2 or m < 2:
            return 0
        base, sg = key, None
        found = re.match(r"^(.+)_s([0-9]+)$", key)
        if found:
            base, sg = found.group(1), found.group(2)
        prefix = f"ES_{base}_" if sg is None else f"ES_{base}_SG{sg}_"
        idx = [bnames.index(prefix + str(nm)) if (prefix + str(nm)) in bnames else -1 for nm in block.columns]
        diag = np.diag(V.to_numpy(dtype=np.float64))

        def positive(x: float) -> bool:
            return bool(x > 0 and np.isfinite(x))

        for j in range(m):
            if idx[j] < 0:
                if positive(E[j, j]):
                    return 0
                continue
            if positive(diag[idx[j]]):
                if not positive(E[j, j]) or abs(diag[idx[j]] - E[j, j]) > 1e-8 * abs(E[j, j]):
                    return 0
        count = 0
        for j in range(m):
            if idx[j] < 0 or not positive(diag[idx[j]]):
                continue
            for i in range(j + 1, m):
                if idx[i] < 0 or not positive(diag[idx[i]]) or np.isnan(E[j, i]):
                    continue
                V.iat[idx[j], idx[i]] = E[j, i]
                V.iat[idx[i], idx[j]] = E[j, i]
                count += 1
        return count


def _feature(module: str, func: str, option: str):
    """A feature module's entry point; an option whose module is not available is
    refused rather than ignored."""
    import importlib

    try:
        mod = importlib.import_module(f"wooldid.{module}")
    except ModuleNotFoundError as exc:
        if exc.name != f"wooldid.{module}":
            raise
        from ._errors import WooldidNotImplementedError

        raise WooldidNotImplementedError(f"option {option} is not available in this implementation") from None
    return getattr(mod, func)


def run_estimation(run: Run) -> WooldidResults:
    """Carry one prepared :class:`Run` through estimation and posting.

    The stages run in the order of the Stata command; each optional feature
    lives in its own module and is called at the point where the Stata program
    does the corresponding work.
    """
    o = run.o
    run.post_hooks = []  # callables run at the end of post(), in order
    if o.impvalues:
        _feature("_impvalues", "validate", "impvalues")(run)
    run.prepare()
    if o.subgroups:
        _feature("_subgroups", "domain", "subgroups()")(run)
    if o.contreat:
        # the dose-cell check (wooldid_dosecells) runs inside the continuous treatment's setup
        _feature("_contreat", "setup", "contreat()")(run)
    run.build_terms()
    # the coarse controls enter the regression after controls() and interactivecontrols()
    if o.coarsecohortcontrols or o.ccc_absorb:
        _feature("_controls", "coarse_controls", "coarsecohortcontrols()")(run)
    if getattr(o, "woolcontrols", ""):
        _feature("_controls", "wool_controls", "woolcontrols()")(run)
    if getattr(o, "current_syntax", False):
        run.fit_preamble()
    if o.impvalues:
        _feature("_impvalues", "screen", "impvalues")(run)
    run.fit_model()
    run.build_weights()
    run.relative_periods()
    run.collinearity_screen()
    if getattr(o, "woolcontrols", ""):
        _feature("_controls", "wool_screen", "woolcontrols()")(run)
    if getattr(run, "dose_found", None):
        _feature("_contreat", "dose_drop_say", "contreat()")(run, run.dose_found)
    if o.controls and getattr(o, "current_syntax", False):
        _feature("_controls", "control_screen", "controls()")(run)
    run.masks()
    if o.gteffects:
        _feature("_gteffects", "compute", "gteffects")(run)
    if o.summarystats:
        _feature("_summarystats", "compute", "summarystats")(run)
    if o.histogramcohorteffects:
        _feature("_hist", "compute", "histogramcohorteffects")(run)
    if o.impvalues:
        _feature("_impvalues", "main_effects", "impvalues")(run)
    else:
        run.main_effects()
    if o.adversarial:
        # the overall families are tested as they are estimated; the others further below
        _feature("_advtest", "compute", "adversarial")(run)
    run.joint_tests()
    run.progress("Wooldid has completed production of all main average treatment effects for the full sample.")
    if o.contreat:
        _feature("_contreat", "effects", "contreat()")(run)
    if o.subgroups:
        _feature("_subgroups", "effects", "subgroups()")(run)
    run.progress(
        "Wooldid has completed estimation of all main effects and is now preparing to present them, as well as "
        "preparing to produce event study estimates."
    )
    run.composition()
    if o.adversarial:
        _feature("_advtest", "compute", "adversarial")(run)
    run.post()
    if o.contreat and getattr(o, "current_syntax", False):
        run.e.scalar("contreat_ndropcells", getattr(run, "contreat_ndropcells", 0))
    for hook in run.post_hooks:
        hook(run)
    if o.simultaneousbands and not o.bootstrap:
        _feature("_esband", "analytic", "simultaneousbands")(run)
    if o.pretrendpower:
        _feature("_ptp", "compute", "pretrendpower()")(run)
    if o.subgroups:
        _feature("_subgroups", "collapse_caution", "subgroups()")(run)
    # the histograms are drawn whenever histogramcohorteffects is given, as in Stata
    for name in ("makeplots", "makecfxplots", "saveplots", "histogramcohorteffects"):
        if getattr(o, name) and not run.repmode:
            _feature("plots", "draw", name)(run)
            break
    run.res.messages = list(run.log.messages)
    run.res.sample = run.esamp
    return run.res

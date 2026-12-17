"""Factor-variable terms: parsing, expansion into design columns, derivatives.

The Stata command writes its regression in factor-variable notation
(``i.a#i.b#c.x``, ``i.a##c.x``) and lets Stata expand it.  This module performs
the same expansion, so that the regression has the columns Stata would give it
(including which base-level columns are left out), and so that the effect of
switching a factor or nudging a continuous variable can be read off as a linear
combination of coefficients, the way ``margins, dydx()`` does for a linear index.

Rules reproduced here:

* ``a##b`` expands to ``a b a#b`` (and so on for longer chains).
* Levels of a factor are its distinct values in the sample, the lowest being the
  base unless ``ib#.`` names another.
* An interaction column is left out as a base column when some of its factors sit
  at their base level and the term made of its remaining factors is itself in the
  model (the constant counts as in the model).  So ``i.a#i.b`` alone omits only
  the cell where both are at base, while ``i.a##i.b`` omits every cell with
  either at base; ``i.g#c.x`` alone keeps a slope for every level, ``i.g##c.x``
  drops the base level's.
* Interaction cells with no observations are not created (``set emptycells drop``).
* The levels of a factor must be nonnegative integers (absorbed terms are free of
  that rule: they are groupings, not expanded factors).
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp

from ._errors import WooldidError
from ._hdfe import AbsorbTerm, factorize
from ._syntax import split_words

__all__ = [
    "Factor",
    "Term",
    "parse_terms",
    "term_variables",
    "Design",
    "absorb_terms",
    "format_level",
]


@dataclass(frozen=True)
class Factor:
    """One variable inside a term: ``i.var`` (kind ``"i"``) or ``c.var`` (``"c"``)."""

    var: str
    kind: str
    # None (the lowest level), "n" (no base), a level as text, or "first", "last" or
    # "freq" (the most frequent level)
    base: Optional[str] = None
    only: Optional[float] = None  # ``1.var``, ``i1.var``, ``1bn.var``: a single level
    omit: bool = False  # ``o.var``: an omitted variable, which gives no column
    dropped: Optional[float] = None  # ``io2.var``: every level but this one (the base still applies)

    def label(self) -> str:
        return ("c." if self.kind == "c" else "i.") + self.var


@dataclass(frozen=True)
class Term:
    """An interaction of factors (``#``-joined)."""

    factors: Tuple[Factor, ...]

    def key(self) -> Tuple[Tuple[str, str], ...]:
        """Identity of the term up to the order of its factors."""
        return tuple(sorted((f.kind, f.var) for f in self.factors))

    def label(self) -> str:
        return "#".join(f.label() for f in self.factors)


# a variable name starts with a letter (any script, as Stata allows Unicode letters) or an
# underscore, followed by letters, digits and underscores
_FACTOR = re.compile(
    r"^(?:(i|c|ibn|ib(-?[\d.]+)|b(-?[\d.]+)|(-?\d+)(?:bn|b)?|o|ib\((first|last|freq)\)|io(\d+)|i(\d+))\.)?"
    r"([^\W\d]\w*)$"
)
# one level with its own base: ``i2b2.x`` (the level is the base, so it gives no column
# where the term's lower-order part is in the model)
_LEVEL_BASE = re.compile(r"^i(\d+)b(-?[\d.]+)\.([^\W\d]\w*)$")
# a prefix that can stand before a parenthesised group of variables: ``i.(x1 x2)``
_GROUP = re.compile(r"^(i|c|o|ibn|ib-?[\d.]+|ib\((?:first|last|freq)\))\.\((.*)\)$")

# the largest level a factor variable may take: Stata refuses a larger value (as a
# noninteger one)
_MAX_LEVEL = 2147483647.0

# the codes of several factors are combined into one int64 key only while the product of
# their level counts stays below this bound; beyond it the rows are compared directly
_KEY_LIMIT = 1 << 62


def _parse_factor(text: str, default_kind: str) -> List[Factor]:
    """``i.x``, ``c.x``, ``ib3.x``, ``ib(last).x``, ``o.x``, ``io2.x``, ``1.x``,
    ``2bn.x``, ``i2.x``, ``i2b2.x``, ``x``, and the grouped ``c.(x1 x2)``."""
    text = text.strip()
    m = _LEVEL_BASE.match(text)
    if m:
        return [Factor(m.group(3), "i", base=m.group(2), only=float(m.group(1)))]
    m = _GROUP.match(text)
    if m:
        prefix, inside = m.group(1), m.group(2)
        return [f for part in inside.split() for f in _parse_factor(f"{prefix}.{part}", default_kind)]
    m = _FACTOR.match(text)
    if not m:
        raise WooldidError(f"invalid factor-variable term: {text}", rc=198)
    op, ibbase, bbase, level, ibword, olevel, ilevel, var = m.groups()
    if op is None:
        return [Factor(var, default_kind)]
    if op == "c":
        return [Factor(var, "c")]
    if op == "o":
        return [Factor(var, default_kind, omit=True)]
    if op == "i":
        return [Factor(var, "i")]
    if op == "ibn":
        return [Factor(var, "i", base="n")]
    if ibword is not None:
        return [Factor(var, "i", base=ibword)]
    if ilevel is not None:
        return [Factor(var, "i", only=float(ilevel))]
    if olevel is not None:
        return [Factor(var, "i", dropped=float(olevel))]
    if ibbase is not None or bbase is not None:
        return [Factor(var, "i", base=ibbase if ibbase is not None else bbase)]
    return [Factor(var, "i", only=float(level))]


def _split_hash(text: str) -> List[Tuple[str, str]]:
    """Split a term on ``#``/``##`` outside parentheses: [(operator_before, piece)]."""
    pieces: List[Tuple[str, str]] = []
    depth = 0
    cur: List[str] = []
    op = ""
    k = 0
    while k < len(text):
        ch = text[k]
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "#" and depth == 0:
            pieces.append((op, "".join(cur)))
            cur = []
            if text[k : k + 2] == "##":
                op = "##"
                k += 2
            else:
                op = "#"
                k += 1
            continue
        cur.append(ch)
        k += 1
    pieces.append((op, "".join(cur)))
    return pieces


def parse_terms(varlist: str, default_kind: str = "c", keep_omitted: bool = False) -> List[Term]:
    """Parse a factor varlist into its terms, expanding ``##`` and grouped factors.

    ``default_kind`` is how a bare name is read: continuous in a list of
    regressors, categorical inside ``absorb()``.  A term with an omitted (``o.``)
    variable gives no column and is left out unless ``keep_omitted``.
    """
    terms: List[Term] = []
    for word in split_words(varlist):
        pieces = _split_hash(word)
        # each piece may itself be several alternatives (``c.(x1 x2)``)
        current: List[Tuple[Factor, ...]] = []
        produced: List[Tuple[Factor, ...]] = []
        for op, piece in pieces:
            alts = _parse_factor(piece, default_kind)
            if not current and op == "":
                current = [(a,) for a in alts]
                produced = list(current)
                continue
            if op == "#":
                # extend the most recent interaction(s) only
                last_len = max(len(p) for p in produced)
                extended = [p + (a,) for p in produced if len(p) == last_len for a in alts]
                produced = [p for p in produced if len(p) != last_len] + extended
            else:  # "##": everything so far, the new factor, and their interactions
                new_main = [(a,) for a in alts]
                inter = [p + (a,) for p in produced for a in alts]
                produced = produced + new_main + inter
        # a term with an omitted (``o.``) variable gives no column
        terms.extend(Term(p) for p in produced if keep_omitted or not any(f.omit for f in p))
    # a term given twice counts once
    seen = set()
    unique: List[Term] = []
    for t in terms:
        ident = tuple((f.kind, f.var, f.base, f.only, f.dropped) for f in t.factors)
        if ident not in seen:
            seen.add(ident)
            unique.append(t)
    return unique


def _key_fits(sizes: Sequence[int]) -> bool:
    """Whether codes with these numbers of values combine into an int64 key."""
    total = 1
    for s in sizes:
        total *= max(int(s), 1)
        if total >= _KEY_LIMIT:
            return False
    return True


def _unique_rows(cols: np.ndarray) -> np.ndarray:
    """``np.unique(cols, axis=0)`` for a float matrix without missing values, through
    one integer key per row (per-column codes combined in lexicographic order)."""
    cols = np.asarray(cols, dtype=np.float64)
    n, k = cols.shape
    if n == 0:
        return cols.reshape(0, k)
    levels = []
    codes = []
    for j in range(k):
        lv, inv = np.unique(cols[:, j], return_inverse=True)
        levels.append(lv)
        codes.append(np.asarray(inv, dtype=np.int64).reshape(-1))
    if not _key_fits([lv.size for lv in levels]):
        return np.unique(cols, axis=0)
    key = np.zeros(n, dtype=np.int64)
    for lv, inv in zip(levels, codes):
        key = key * lv.size + inv
    uk = np.unique(key)
    out = np.empty((uk.size, k))
    for j in range(k - 1, -1, -1):
        size = levels[j].size
        out[:, j] = levels[j][uk % size]
        uk = uk // size
    return out


def term_variables(varlist: str) -> List[str]:
    """The variable names a factor varlist refers to, in order of appearance."""
    names: List[str] = []
    for t in parse_terms(varlist, keep_omitted=True):
        for f in t.factors:
            if f.var not in names:
                names.append(f.var)
    return names


def format_level(value: float) -> str:
    """A level as Stata prints it in a coefficient name."""
    if float(value) == int(value):
        return str(int(value))
    return repr(float(value))


class _Override(Mapping):
    """A variable mapping with one variable replaced (the rest is looked up in the
    underlying mapping on demand, so nothing is copied)."""

    def __init__(self, base: Mapping[str, np.ndarray], name: str, values: np.ndarray) -> None:
        self._base = base
        self._name = name
        self._values = values

    def __getitem__(self, name: str) -> np.ndarray:
        if name == self._name:
            return self._values
        return self._base[name]

    def __iter__(self):
        yield self._name
        for key in self._base:
            if key != self._name:
                yield key

    def __len__(self) -> int:
        return len(self._base) + (0 if self._name in self._base else 1)

    def __contains__(self, name: object) -> bool:
        return name == self._name or name in self._base


@dataclass
class _Block:
    """The columns of one term."""

    term: Term
    cat: List[Factor]  # the factor (indicator) variables, in term order
    cont: List[str]  # continuous variables, with repeats for powers
    combos: np.ndarray  # (ncols, len(cat)) level values of each column
    names: List[str]
    offset: int = 0


class Design:
    """The expanded columns of a list of terms on a given sample.

    Parameters
    ----------
    terms : the model's terms, in the order they appear in the command.
    data : mapping from variable name to a float array (one entry per row).
    sample : boolean mask of the rows the model is estimated on; levels and
        non-empty cells are determined on these rows.
    """

    def __init__(self, terms: Sequence[Term], data: Mapping[str, np.ndarray], sample: np.ndarray) -> None:
        self.terms = list(terms)
        self.sample = np.asarray(sample, dtype=bool)
        self.n = self.sample.shape[0]
        self._levels: Dict[str, np.ndarray] = {}
        present = {t.key() for t in self.terms}
        present.add(())
        self.blocks: List[_Block] = []
        offset = 0
        for term in self.terms:
            block = self._expand(term, data, present)
            block.offset = offset
            offset += len(block.names)
            self.blocks.append(block)
        self.k = offset
        self.names: List[str] = [nm for b in self.blocks for nm in b.names]

    # ------------------------------------------------------------------ expansion
    def _factor_levels(self, f: Factor, data: Mapping[str, np.ndarray]) -> np.ndarray:
        """The levels of a factor on the sample.

        The values must be nonnegative integers no larger than 2147483647, as Stata
        requires of a factor variable among the regressors, and on every row: a bad
        value on a sample row stops the regression command with return code 452, one
        that sits only on rows outside the sample stops it later, with 3598 under the
        same message.  A value above the largest level is refused as a noninteger one,
        with Stata's wording.
        """
        if f.var not in self._levels:
            every = np.asarray(data[f.var], dtype=np.float64)
            for rows, rc in ((self.sample, 452), (~self.sample, 3598)):
                vals = every[rows]
                vals = vals[~np.isnan(vals)]
                if np.any(vals != np.trunc(vals)) or np.any(vals > _MAX_LEVEL):
                    raise WooldidError(f"{f.var}:  factor variables may not contain noninteger values", rc=rc)
                if vals.size and vals.min() < 0:
                    raise WooldidError(f"{f.var}:  factor variables may not contain negative values", rc=rc)
            vals = every[self.sample]
            self._levels[f.var] = np.unique(vals[~np.isnan(vals)])
        return self._levels[f.var]

    def _base_level(self, f: Factor, lv: np.ndarray, data: Mapping[str, np.ndarray]) -> Optional[float]:
        """The base level of a factor among its levels ``lv`` on the sample (None for no
        base): the lowest by default, or as ``ib#.``, ``ib(first)``, ``ib(last)`` or
        ``ib(freq)`` (the most frequent level, the lowest among equally frequent ones)
        says."""
        if f.base == "n" or lv.size == 0:
            return None
        if f.base is None or f.base == "first":
            return float(lv[0])
        if f.base == "last":
            return float(lv[-1])
        if f.base == "freq":
            vals = np.asarray(data[f.var], dtype=np.float64)[self.sample]
            counts = np.searchsorted(lv, vals[~np.isnan(vals)])
            return float(lv[int(np.argmax(np.bincount(counts, minlength=lv.size)))])
        return float(f.base)

    def base_level(self, f: Factor, data: Mapping[str, np.ndarray]) -> Optional[float]:
        """The base level of factor ``f`` on the design's sample (None for no base): the
        level Stata marks ``b`` in a coefficient name."""
        return self._base_level(f, self._factor_levels(f, data), data)

    def _expand(self, term: Term, data: Mapping[str, np.ndarray], present: set) -> _Block:
        cat = [f for f in term.factors if f.kind == "i"]
        cont = [f.var for f in term.factors if f.kind == "c"]
        if not cat:
            name = "#".join("c." + v for v in cont) if len(cont) > 1 else cont[0]
            return _Block(term, cat, cont, np.zeros((1, 0)), [name])
        level_sets = []
        bases = []
        for f in cat:
            lv = self._factor_levels(f, data)
            if f.only is not None:
                lv_use = np.array([f.only])
                base = self._base_level(f, lv, data) if f.base is not None else None
            else:
                lv_use = lv
                if f.dropped is not None:
                    lv_use = lv_use[lv_use != f.dropped]
                base = self._base_level(f, lv, data)
            level_sets.append(lv_use)
            bases.append(base)
        # observed cells
        cols = np.column_stack([np.asarray(data[f.var], dtype=np.float64)[self.sample] for f in cat])
        ok = ~np.isnan(cols).any(axis=1)
        observed = _unique_rows(cols[ok]) if ok.any() else np.zeros((0, len(cat)))
        keep_rows = []
        names = []
        for combo in observed:
            at_base = [b is not None and v == b for v, b in zip(combo, bases)]
            if any(f.only is not None and v != f.only for f, v in zip(cat, combo)):
                continue
            if any(f.dropped is not None and v == f.dropped for f, v in zip(cat, combo)):
                continue
            if any(at_base):
                rest = tuple(
                    sorted(
                        [("i", f.var) for f, ab in zip(cat, at_base) if not ab]
                        + [("c", v) for v in cont]
                    )
                )
                if rest in present:
                    continue
            keep_rows.append(combo)
            parts = [f"{format_level(v)}.{f.var}" for f, v in zip(cat, combo)]
            parts += [f"c.{v}" for v in cont]
            names.append("#".join(parts))
        combos = np.array(keep_rows, dtype=np.float64).reshape(len(keep_rows), len(cat))
        return _Block(term, cat, cont, combos, names)

    # ------------------------------------------------------------------ matrices
    def _block_index(self, block: _Block, data: Mapping[str, np.ndarray]) -> np.ndarray:
        """For every row, the column of this block it falls in (-1 for none).

        Each factor's value is located among that factor's levels in the block's
        columns, the positions are combined into one integer key per row, and the key
        is looked up among the keys of the columns.  When the key could overflow, the
        rows are matched against the columns directly.
        """
        if not block.cat:
            return np.zeros(self.n, dtype=np.int64)
        ncol = block.combos.shape[0]
        if ncol == 0:
            return np.full(self.n, -1, dtype=np.int64)
        levels = [np.unique(block.combos[:, j]) for j in range(len(block.cat))]
        if _key_fits([lv.size + 1 for lv in levels]):
            ok = np.ones(self.n, dtype=bool)
            key = np.zeros(self.n, dtype=np.int64)
            ckey = np.zeros(ncol, dtype=np.int64)
            for j, f in enumerate(block.cat):
                col = np.asarray(data[f.var], dtype=np.float64)
                lv = levels[j]
                pos = np.clip(np.searchsorted(lv, col), 0, lv.size - 1)
                hit = ~np.isnan(col) & (lv[pos] == col)
                ok &= hit
                key = key * (lv.size + 1) + np.where(hit, pos, 0)
                ckey = ckey * (lv.size + 1) + np.searchsorted(lv, block.combos[:, j])
            order = np.argsort(ckey, kind="stable")
            sorted_keys = ckey[order]
            loc = np.clip(np.searchsorted(sorted_keys, key), 0, ncol - 1)
            found = ok & (sorted_keys[loc] == key)
            out = np.full(self.n, -1, dtype=np.int64)
            out[found] = order[loc[found]]
            return out
        cols = np.column_stack([np.asarray(data[f.var], dtype=np.float64) for f in block.cat])
        stacked = np.vstack([block.combos, np.where(np.isnan(cols), np.inf, cols)])
        _, inverse = np.unique(stacked, axis=0, return_inverse=True)
        inverse = np.asarray(inverse).reshape(-1)
        ncol = block.combos.shape[0]
        lookup = np.full(inverse.max() + 1, -1, dtype=np.int64)
        lookup[inverse[:ncol]] = np.arange(ncol)
        return lookup[inverse[ncol:]]

    @staticmethod
    def _cont_value(block: _Block, data: Mapping[str, np.ndarray], n: int, drop: Optional[str] = None) -> np.ndarray:
        """Product of the block's continuous variables; with ``drop`` the derivative
        with respect to that variable."""
        conts = list(block.cont)
        mult = 1.0
        if drop is not None:
            mult = float(conts.count(drop))
            if mult == 0:
                return np.zeros(n)
            conts.remove(drop)
        val = np.full(n, mult)
        for v in conts:
            val = val * np.asarray(data[v], dtype=np.float64)
        return val

    def _assemble(self, data: Mapping[str, np.ndarray], rows: Optional[np.ndarray], drop: Optional[str]) -> sp.csr_matrix:
        rmask = np.ones(self.n, dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
        ri: List[np.ndarray] = []
        ci: List[np.ndarray] = []
        vv: List[np.ndarray] = []
        for block in self.blocks:
            if not block.names:
                continue
            if drop is not None and drop not in block.cont:
                continue
            idx = self._block_index(block, data)
            val = self._cont_value(block, data, self.n, drop)
            use = rmask & (idx >= 0) & ~np.isnan(val) & (val != 0)
            r = np.nonzero(use)[0]
            ri.append(r)
            ci.append(idx[r] + block.offset)
            vv.append(val[r])
        if not ri:
            return sp.csr_matrix((self.n, self.k))
        return sp.csr_matrix(
            (np.concatenate(vv), (np.concatenate(ri), np.concatenate(ci))), shape=(self.n, self.k)
        )

    def matrix(self, data: Mapping[str, np.ndarray], rows: Optional[np.ndarray] = None) -> sp.csr_matrix:
        """The design matrix (all rows; rows outside ``rows`` are empty)."""
        return self._assemble(data, rows, None)

    def switch(self, var: str, hi: float, lo: float, data: Mapping[str, np.ndarray], rows: Optional[np.ndarray] = None) -> sp.csr_matrix:
        """Row by row, the design at ``var = hi`` minus the design at ``var = lo``:
        the discrete effect of a factor on the linear index, as a combination of
        coefficients.  Only the terms that contain ``var`` are assembled: every other
        term is the same at both values and its difference is exactly zero."""
        rmask = np.ones(self.n, dtype=bool) if rows is None else np.asarray(rows, dtype=bool)
        ri: List[np.ndarray] = []
        ci: List[np.ndarray] = []
        vv: List[np.ndarray] = []
        for block in self.blocks:
            if not block.names or not (any(f.var == var for f in block.cat) or var in block.cont):
                continue
            for value, sign in ((hi, 1.0), (lo, -1.0)):
                d = _Override(data, var, np.full(self.n, float(value)))
                idx = self._block_index(block, d)
                val = self._cont_value(block, d, self.n, None)
                use = rmask & (idx >= 0) & ~np.isnan(val) & (val != 0)
                r = np.nonzero(use)[0]
                ri.append(r)
                ci.append(idx[r] + block.offset)
                vv.append(sign * val[r])
        if not ri:
            return sp.csr_matrix((self.n, self.k))
        out = sp.csr_matrix((np.concatenate(vv), (np.concatenate(ri), np.concatenate(ci))), shape=(self.n, self.k))
        out.sum_duplicates()
        out.eliminate_zeros()
        return out

    def derivative(self, var: str, data: Mapping[str, np.ndarray], rows: Optional[np.ndarray] = None) -> sp.csr_matrix:
        """Row by row, the derivative of the linear index with respect to the
        continuous variable ``var``, as a combination of coefficients."""
        return self._assemble(data, rows, var)


def absorb_terms(
    varlist: str,
    data: Mapping[str, np.ndarray],
    sample: np.ndarray,
    joined: Sequence[str] = (),
    counts: Optional[Mapping[Tuple[frozenset, str], np.ndarray]] = None,
) -> List[AbsorbTerm]:
    """Translate an ``absorb()`` varlist into absorbed terms on the sample rows.

    A bare name or ``i.a#i.b`` is a grouping; ``i.g#c.x`` adds a slope without
    intercepts.  ``i.g##c.x`` reaches the regression command expanded into ``i.g``,
    ``x`` and ``i.g#c.x``, and a variable standing alone there is a grouping whatever
    its prefix, so the middle term absorbs one level per distinct value of ``x``.
    The returned terms are restricted to the rows of ``sample``.

    Entries on the same grouping are combined into one term (an entry given twice
    counts once in the projection), and each term records the entries it stands
    for (``AbsorbTerm.factors``): ``reghdfe`` keeps every entry, a repeated one
    included, and counts degrees of freedom entry by entry.

    ``joined`` names groupings (``"g"``, or ``"a#b"`` for ``i.a#i.b``) whose entries in
    ``varlist`` are the expansion of one ``i.g##c.(x ...)`` term that reaches the
    regression command unexpanded: ``reghdfe`` reads such a term as a single entry of
    intercepts and slopes, so a slope is redundant where its variable is constant in a
    group rather than only where it is zero.  The entries of a joined grouping are
    recorded as one, at the position of the first.

    ``counts`` gives, for a slope on one variable, the column the degrees-of-freedom
    count reads in its place (``AbsorbTerm.count_slopes``): keyed by the grouping's
    variables (a frozenset) and the slope variable, one value per row of the data.
    """
    sample = np.asarray(sample, dtype=bool)
    groups: Dict[Tuple[str, ...], dict] = {}
    order: List[Tuple[str, ...]] = []

    def split(term: Term) -> Tuple[Tuple[str, ...], List[str]]:
        cats = tuple(f.var for f in term.factors if f.kind == "i")
        conts = [f.var for f in term.factors if f.kind == "c"]
        if not cats:
            cats, conts = tuple(conts), []
        return cats, conts

    for term in parse_terms(varlist, default_kind="i"):
        cats, conts = split(term)
        g = groups.get(cats)
        if g is None:
            g = {"intercept": False, "slopes": [], "factors": []}
            groups[cats] = g
            order.append(cats)
        if conts:
            g["slopes"].append(conts)
        else:
            g["intercept"] = True
    # the entries, word by word, so that a repeated entry is kept
    pos = 0
    complete = True
    for word in split_words(varlist):
        for term in parse_terms(word, default_kind="i"):
            cats, conts = split(term)
            g = groups.get(cats)
            if g is not None and not conts and g["intercept"]:
                g["factors"].append((pos, True, ()))
            elif g is not None and conts and conts in g["slopes"]:
                g["factors"].append((pos, False, (g["slopes"].index(conts),)))
            else:
                complete = False
            pos += 1
    out: List[AbsorbTerm] = []
    for cats in order:
        g = groups[cats]
        key = np.column_stack([np.asarray(data[v], dtype=np.float64)[sample] for v in cats])
        codes, n_levels = factorize(key if key.shape[1] > 1 else key[:, 0])
        slopes = None
        count = None
        if g["slopes"]:
            cols = []
            count_cols = []
            counted = False
            for conts in g["slopes"]:
                val = np.ones(int(sample.sum()))
                for v in conts:
                    val = val * np.asarray(data[v], dtype=np.float64)[sample]
                cols.append(val)
                other = counts.get((frozenset(cats), conts[0])) if counts and len(conts) == 1 else None
                if other is None:
                    count_cols.append(val)
                else:
                    count_cols.append(np.asarray(other, dtype=np.float64)[sample])
                    counted = True
            slopes = np.column_stack(cols)
            if counted:
                count = np.column_stack(count_cols)
        name = "#".join(cats)
        factors = tuple(g["factors"]) if complete else None
        if factors and name in joined and len(factors) > 1:
            cols = tuple(c for _, _, fc in factors for c in fc)
            factors = ((factors[0][0], any(ic for _, ic, _ in factors), cols),)
        out.append(AbsorbTerm(codes, n_levels, slopes, g["intercept"], name, factors, count))
    return out

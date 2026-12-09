"""The printed output of a wooldid run, laid out as the Stata command prints it.

Everything here reads the stored results (``results.e``) only, as the Stata
program ``wooldid_display`` reads ``e()`` only, so a results object prints the same
block whether it was just estimated or rebuilt from stored results: the block
Stata prints when ``wooldid`` is typed alone after an estimation (replay).

The output is assembled by one function per part of the Stata program.  Stored
results of the current command (``e(wdid_replayv)`` 3) print with
:func:`_part1_current` (the header, the iteffects table, the summary block with
the event-study composition tables, the main table), :func:`_ptpshow` (the
pre-trend testing block, ``wooldid_ptpshow``), :func:`_part2_current` (subgroup
tables, pairwise comparisons, subgroup equality tests) and the
randomization-inference and bootstrap footers; stored results of the earlier
contract (``e(wdid_replayv)`` 2) print with :func:`_part1`, :func:`_part_roth`,
:func:`_part2`, :func:`_part_perm` and :func:`_part_boot`.  Tables go through
:func:`matlist`, a port of Stata's ``matlist`` for the two ways wooldid calls it
(``cspec()``/``rspec()`` from :func:`mlfmt`, and ``format()``), including its
wrapping of wide tables into column blocks at the line size.  Sentences go through
:func:`smcl_paragraph`, a port of SMCL's ``{p}`` paragraphs with ``{bind:}``, and
the cautions and notes ``summary()`` lists after the block through
:func:`message_lines`.  Numbers are written with :func:`stata_format`, which
reproduces Stata's display formats.
"""

from __future__ import annotations

import math
import re
from decimal import ROUND_HALF_EVEN, ROUND_HALF_UP, Context, Decimal
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from ._errors import WooldidError

__all__ = ["render", "render_lines", "stata_format", "matlist", "mlfmt", "smcl_paragraph", "message_lines",
           "standard_errors_field", "LINESIZE"]

#: Stata's default line size in batch mode (``c(linesize)``).
LINESIZE = 79

_MISSING = "."
# enough precision to hold any double exactly, so rounding is done once, on the exact value
_EXACT = Context(prec=1200)

# ---------------------------------------------------------------------------------------
# number formats
# ---------------------------------------------------------------------------------------

_FMT_RE = re.compile(r"^%(-?)(\d+)\.(\d+)(g|f|e)(c?)$")


def _is_missing(x: Any) -> bool:
    if x is None:
        return True
    try:
        return math.isnan(float(x))
    except (TypeError, ValueError):
        return True


def _round_fixed(a: float, decimals: int, half_even: bool = False) -> str:
    """``a`` (non-negative) rounded to ``decimals`` places, working on the exact binary
    value.  Stata's general formats round ties away from zero (``%18.0g`` of
    53278617865052.625 is ``53278617865052.63``); its fixed formats round them to even,
    as C's printf does (``%8.2f`` of 0.125 is ``0.12``)."""
    q = Decimal(1).scaleb(-decimals) if decimals > 0 else Decimal(1)
    mode = ROUND_HALF_EVEN if half_even else ROUND_HALF_UP
    return format(Decimal(a).quantize(q, rounding=mode, context=_EXACT), "f")


def _strip_fixed(s: str) -> str:
    """Drop trailing zeros after the decimal point and Stata's leading zero (``0.5`` ->
    ``.5``)."""
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    if s.startswith("0.") and len(s) > 1:
        s = s[1:]
    if s == "":
        s = "0"
    return s


def _exp_parts(a: float, places: int) -> Tuple[Decimal, int]:
    """Mantissa (rounded to ``places``, ties away from zero) and exponent of ``a`` > 0."""
    dec = Decimal(a)
    q = Decimal(1).scaleb(-places) if places > 0 else Decimal(1)
    ex = dec.adjusted()
    mant = dec.scaleb(-ex, context=_EXACT).quantize(q, rounding=ROUND_HALF_UP, context=_EXACT)
    if mant >= 10:
        ex += 1
        mant = dec.scaleb(-ex, context=_EXACT).quantize(q, rounding=ROUND_HALF_UP, context=_EXACT)
    return mant, ex


def _exp_text(a: float, places: int, fill: bool = False) -> str:
    """``a`` > 0 in exponential notation with ``places`` mantissa places
    (``1.235e+08``).  With ``fill`` the mantissa gives up one place to a three-digit
    exponent, down to none (``1.e+300``), as the width-filling exponential forms of
    ``%w.0g`` and of an overflowing ``%w.df`` do."""
    mant, ex = _exp_parts(a, places)
    if fill and abs(ex) >= 100:
        places = max(places - 1, 0) if places > 1 else 0
        mant, ex = _exp_parts(a, places)
    text = format(mant, "f")
    if places == 0:
        text += "."
    return f"{text}e{'-' if ex < 0 else '+'}{abs(ex):02d}"


def _decimal_exponent(a: float) -> int:
    """floor(log10(a)) for a > 0, exactly."""
    return Decimal(a).adjusted()


def _int_digits(s: str) -> int:
    return len(s.split(".")[0])


def _fmt_g(a: float, w: int, d: int) -> Tuple[str, bool]:
    """Stata's ``%w.dg`` of ``a`` > 0, without sign or padding; the flag says whether
    the result is in exponential notation.

    The rules, read off Stata's output: fixed notation is chosen from the magnitude of
    the unrounded value.  ``%w.0g`` shows as many decimals as fit in ``w - 2``
    characters (one is kept for the sign), down to 1e-5 or, for narrow widths, as far
    as two significant digits stay visible; ``%w.dg`` shows ``d`` significant digits,
    and integers in full while they fit.  Otherwise the mantissa has ``w - 7`` places
    (``%w.0g``: at least one, one fewer beside a three-digit exponent) or ``d - 1``
    places (``%w.dg``).  When rounding to an integer adds a digit (9999.5 -> 10000),
    Stata switches to exponential notation with ``e - 5`` mantissa places (at least
    one), ``e`` being the new exponent.
    """
    e10 = _decimal_exponent(a)
    fill = d == 0
    e_places = max(1, w - 7) if d == 0 else d - 1
    if d == 0:
        if e10 < 0:
            if e10 < max(-5, 3 - w):
                return _exp_text(a, e_places, fill), True
            return _strip_fixed(_round_fixed(a, w - 2)), False
        intd = e10 + 1
        if intd > w - 2:
            return _exp_text(a, e_places, fill), True
        dec = w - 2 - intd
    else:
        if e10 < -5:
            return _exp_text(a, e_places), True
        if e10 <= d - 1:
            dec = d - 1 - e10
        else:
            dec = 0
            if e10 + 1 > w - 2:
                return _exp_text(a, e_places), True
    s = _round_fixed(a, dec)
    if dec == 0 and _int_digits(s) > max(e10, 0) + 1:
        return _exp_text(a, max(1, e10 + 1 - 5)), True
    return _strip_fixed(s), False


def _fmt_f(a: float, w: int, d: int, neg: bool, comma: bool = False) -> Tuple[str, bool]:
    """Stata's ``%w.df`` of ``a`` >= 0, without sign or padding.

    Fixed notation is used while the unrounded value, with its sign, needs at most
    ``max(w, 8)`` characters (so ``%5.3f`` of -999.995 is ``-999.995``, wider than its
    format); beyond that the number is shown in exponential notation, as ``%w.0g``
    does.
    """
    intd = max(_decimal_exponent(a), 0) + 1 if a > 0 else 1
    if (1 if neg else 0) + intd + 1 + d > max(w, 8) and not comma:
        return _exp_text(a, max(1, w - 7), fill=True), True
    s = _round_fixed(a, d, half_even=True)
    if comma:
        head, _, tail = s.partition(".")
        s = f"{int(head):,}" + ("." + tail if tail else "")
    return s, False


def stata_format(x: Any, fmt: str) -> str:
    """``x`` written in the Stata display format ``fmt`` (``%10.0g``, ``%-6.4f``,
    ``%9.2g``, ``%12.0fc`` ...), padded to its width as ``display`` pads it.

    Missing values (None, nan) print as ``.``; negative zero prints as ``0``, as
    Stata stores no negative zero.  A number in exponential notation keeps a blank
    for its sign when right-aligned, so it can be wider than a narrow format
    (``%6.0g`` of 2.8e-13 is `` 2.8e-13``), as in Stata.
    """
    m = _FMT_RE.match(fmt)
    if not m:
        raise ValueError(f"unsupported display format {fmt}")
    left, w, d, kind, comma = m.group(1) == "-", int(m.group(2)), int(m.group(3)), m.group(4), m.group(5)
    if _is_missing(x):
        body, expo = _MISSING, False
    else:
        v = float(x)
        neg = v < 0
        a = abs(v)
        if kind == "g":
            body, expo = ("0", False) if a == 0 else _fmt_g(a, w, d)
            if body == "0":
                neg = False
        elif kind == "f":
            body, expo = _fmt_f(a, w, d, neg, comma=bool(comma))
        else:
            body, expo = ("0." + "0" * d + "e+00" if a == 0 else _exp_text(a, d)), True
        if neg:
            body = "-" + body
        elif expo and not left:
            body = " " + body
    return body.ljust(w) if left else body.rjust(w)


def stata_string(x: Any, fmt: str = "%9.0g") -> str:
    """Stata's ``string(x, fmt)`` (and ``strofreal()``): the formatted number without
    leading or trailing blanks."""
    return stata_format(x, fmt).strip()


def di_number(x: Any) -> str:
    """A number as ``display`` writes it without a format: ``%10.0g`` without blanks."""
    return stata_format(x, "%10.0g").strip()


def macro_number(x: Any) -> str:
    """A number as ``local m = exp`` stores it (and as an ``e()`` scalar expands in a
    string): ``%18.0g`` without blanks."""
    return stata_format(x, "%18.0g").strip()


def _stata_gt(x: Any, y: float) -> bool:
    """``x > y`` with Stata's rule that missing is larger than every number."""
    return True if _is_missing(x) else float(x) > y


def _stata_ne(x: Any, y: float) -> bool:
    return True if _is_missing(x) else float(x) != y


def _present(x: Any) -> bool:
    """``x < .`` in Stata: the value exists and is not missing."""
    return not _is_missing(x)


# ---------------------------------------------------------------------------------------
# matlist
# ---------------------------------------------------------------------------------------


def abbrev(s: str, n: int) -> str:
    """Stata's ``abbrev(s, n)``: names longer than ``n`` keep their first ``n - 2``
    characters, a tilde and their last character."""
    if len(s) <= n:
        return s
    if n < 5:
        n = 5
    return s[: n - 2] + "~" + s[-1]


_FV_BN = re.compile(r"^(\d+(?:vs\d+)?)bn\.(.+)$")


def _shown_name(name: str) -> str:
    """A row or column name as matlist shows it: the base-level marker of a
    factor-variable name is dropped (the pairwise row ``1vs0bn.sg`` shows as
    ``1vs0.sg``)."""
    return _FV_BN.sub(r"\1.\2", name)


def _split_name(full: str) -> Tuple[str, str]:
    """(equation, name) of a Stata row or column full name; the equation of a name
    without one is ``_``."""
    full = str(full)
    if ":" in full:
        eq, name = full.split(":", 1)
        return eq, name
    return "_", full


def _fmt_width(fmt: str) -> int:
    m = re.match(r"^%-?(\d+)", fmt)
    return int(m.group(1)) if m else 0


def _cell(value: Any, fmt: str) -> str:
    return stata_format(value, fmt)


def matlist(
    mat: pd.DataFrame,
    *,
    cspec: Optional[Tuple[int, List[str]]] = None,
    rspec: Optional[str] = None,
    fmt: Optional[str] = None,
    linesize: int = LINESIZE,
) -> List[str]:
    """Lines of Stata's ``matlist`` for a matrix with row and column names.

    Two call forms are supported, the two wooldid uses: ``cspec=(label_width,
    column_formats)`` with ``rspec`` (the string of ``&``/``-`` row separators) for
    ``matlist M, cspec(& %-Ws | %f1 & %f2 & ... &) rspec(...)``, and ``fmt`` for
    ``matlist M, format(fmt)``.  Wide tables are split into blocks of columns that fit
    in ``linesize``, as matlist does.  The first line is the blank line matlist prints
    before every table.
    """
    rows = [str(r) for r in mat.index]
    cols = [str(c) for c in mat.columns]
    values = mat.to_numpy(dtype=np.float64, na_value=np.nan) if len(rows) and len(cols) else np.zeros((len(rows), len(cols)))
    r, c = len(rows), len(cols)
    reqs = [_split_name(x)[0] for x in rows]
    rnames = [_split_name(x)[1] for x in rows]
    cnames = [_split_name(x)[1] for x in cols]
    show_roweq = sorted(set(reqs)) != ["_"]

    bsep = [0] * (c + 2)
    sep = [0] * (c + 2)
    asep = [0] * (c + 2)
    rsep = [0] * (r + 2)
    if cspec is not None:
        if rspec is None or len(rspec) != r + 2:
            raise ValueError("rspec() needs one character per row plus two")
        label_w, colfmts = cspec
        if len(colfmts) != c:
            raise ValueError("cspec() needs one format per column")
        # "& %-Ws |": the label column has no space before; every later separator has
        # one space on each side; the closing "&" has none
        fmts = [f"%-{label_w}s"] + list(colfmts)
        bsep[0], sep[0], asep[0] = 0, 0, 0
        for j in range(1, c + 1):
            bsep[j], asep[j] = 1, 1
            sep[j] = 1 if j == 1 else 0
        bsep[c + 1], sep[c + 1], asep[c + 1] = 0, 0, 0
        for i, ch in enumerate(rspec):
            rsep[i] = 0 if ch == "&" else 1
        wcol = [label_w] + [len(stata_format(1, f)) for f in colfmts]
        linesize_eff = linesize
        plain = False
    else:
        if fmt is None:
            raise ValueError("matlist needs cspec() or format()")
        twidth = 12
        fmts = [f"%{twidth}s"] + [fmt] * c
        lstyle = "eq" if show_roweq else "oneline"
        bsep[0], sep[0], asep[0] = 0, 0, 0
        for j in range(1, c + 1):
            bsep[j], sep[j], asep[j] = 1, 0, 1
        bsep[c + 1], sep[c + 1], asep[c + 1] = 1, 0, 0
        asep[0] = 0
        sep[1] = 1
        rsep[1] = 1
        if lstyle == "eq":
            for i in range(2, r + 1):
                if reqs[i - 1] != reqs[i - 2]:
                    rsep[i] = 1
        wcol = [twidth] + [len(stata_format(1, fmt))] * c
        linesize_eff = linesize - 1
        plain = True

    Wcol = [0] * (c + 1)
    Wcol[0] = asep[0] + wcol[0] + bsep[1]
    for j in range(1, c + 1):
        Wcol[j] = asep[j] + wcol[j] + bsep[j + 1]
    if plain:
        Wcol[c] -= 1

    rlabels = [abbrev(_shown_name(n), wcol[0]) for n in rnames]
    clabels = [abbrev(n, wcol[j + 1]) if wcol[j + 1] > 4 else n[: wcol[j + 1]] for j, n in enumerate(cnames)]
    vch = lambda s: "|" if s else ""  # noqa: E731
    cch = lambda s: "+" if s else ""  # noqa: E731

    out: List[str] = [""]
    j2 = 0
    while j2 < c:
        if j2 > 0:
            out.append("")
        j1 = j2 + 1
        j2 = j1
        jwidth = bsep[0] + sep[0] + Wcol[j1] + sep[c + 1] + asep[c + 1] + Wcol[0] + sep[1]
        trymore = j2 < c and jwidth < linesize_eff
        while trymore:
            j2p = j2 + 1
            jwidthp = jwidth + sep[j2p] + Wcol[j2p]
            if jwidthp <= linesize_eff:
                j2, jwidth = j2p, jwidthp
                trymore = j2 < c
            else:
                trymore = False
        block = range(j1, j2 + 1)

        def vsep(j: int) -> str:
            return vch(sep[c + 1]) if j == j2 else vch(sep[j + 1])

        # top rule
        if rsep[0]:
            line = " " * bsep[0] + ("+" if sep[0] else "") + "-" * Wcol[0] + cch(sep[1])
            line += "".join("-" * Wcol[j] + (cch(sep[j + 1]) if j < j2 else cch(sep[c + 1])) for j in block)
            out.append(line)
        # column names
        head = " " * bsep[0] + vch(sep[0]) + " " * asep[0] + "".rjust(wcol[0]) + " " * bsep[1] + vch(sep[1])
        for j in block:
            head += " " * asep[j] + clabels[j - 1].rjust(wcol[j]) + " " * bsep[j + 1] + vsep(j)
        out.append(head)
        reqhold: Optional[str] = None
        for i in range(1, r + 1):
            if rsep[i] and (i != 1 or True):
                line = " " * bsep[0] + ("+" if sep[0] else "") + "-" * Wcol[0] + cch(sep[1])
                for j in block:
                    if j < j2:
                        line += "-" * Wcol[j] + cch(sep[j + 1])
                    else:
                        line += "-" * Wcol[j] + cch(sep[c + 1])
                out.append(line)
            if show_roweq and reqs[i - 1] != reqhold:
                eq = reqs[i - 1]
                eqab = abbrev(eq, wcol[0]) if wcol[0] > 4 else eq[: wcol[0]]
                line = " " * bsep[0] + vch(sep[0]) + eqab.ljust(Wcol[0]) + vch(sep[1])
                for j in block:
                    line += " " * Wcol[j] + vsep(j)
                out.append(line)
                reqhold = eq
            line = " " * bsep[0] + vch(sep[0]) + " " * asep[0] + rlabels[i - 1].rjust(wcol[0]) + " " * bsep[1] + vch(sep[1])
            for j in block:
                line += " " * asep[j] + _cell(values[i - 1, j - 1], fmts[j]).rjust(wcol[j]) + " " * bsep[j + 1] + vsep(j)
            out.append(line)
        if rsep[r + 1]:
            line = " " * bsep[0] + ("+" if sep[0] else "") + "-" * Wcol[0] + cch(sep[1])
            line += "".join("-" * Wcol[j] + (cch(sep[j + 1]) if j < j2 else cch(sep[c + 1])) for j in block)
            out.append(line)
    return out


def mlfmt(mat: pd.DataFrame) -> Tuple[Tuple[int, List[str]], str]:
    """The ``cspec()`` and ``rspec()`` that ``wooldid_mlfmt`` builds for a results table:
    a row-label column 12 to 26 characters wide, p-values in ``%8.3f``, t and z
    statistics in ``%8.2f``, relative periods in ``%7.0g`` and everything else in
    ``%10.0g``; a rule under the header and at every change of row equation."""
    width = 12
    for full in mat.index:
        full = str(full)
        name = full.split(":", 1)[1] if ":" in full else full
        width = max(width, len(name))
    width = min(width, 26)
    fmts: List[str] = []
    for col in mat.columns:
        c1 = _split_name(str(col))[1].lower()
        if c1 == "relyr" or c1[:6] == "numpre":
            fmts.append("%7.0g")
        elif c1 == "p" or c1 == "pvalue" or c1[:2] == "p_":
            fmts.append("%8.3f")
        elif c1 == "t" or c1 == "z" or c1[:2] == "t_" or c1[:2] == "z_":
            fmts.append("%8.2f")
        else:
            fmts.append("%10.0g")
    rule = "&-"
    prev = None
    for k, full in enumerate(mat.index):
        full = str(full)
        eq = full.split(":", 1)[0] if ":" in full else ""
        if k > 0:
            rule += "-" if eq != prev else "&"
        prev = eq
    rule += "&"
    return (width, fmts), rule


def _results_table(mat: pd.DataFrame, linesize: int) -> List[str]:
    spec, rule = mlfmt(mat)
    return matlist(mat, cspec=spec, rspec=rule, linesize=linesize)


# ---------------------------------------------------------------------------------------
# the blocks of wooldid_display
# ---------------------------------------------------------------------------------------


class _Store:
    """Read access to the stored results with Stata's expansion rules."""

    def __init__(self, e) -> None:
        self.e = e

    def mac(self, name: str) -> str:
        """``"`e(name)'"``: a macro's text, a scalar's value as a string, or empty."""
        if name in self.e.macros:
            return str(self.e.macros[name])
        if name in self.e.scalars:
            return macro_number(self.e.scalars[name])
        return ""

    def sca(self, name: str) -> float:
        """``e(name)`` as a number: missing when absent."""
        v = self.e.scalars.get(name)
        return float("nan") if v is None else float(v)

    def has_sca(self, name: str) -> bool:
        return name in self.e.scalars

    def local(self, name: str) -> str:
        """``local x = e(name)``: missing prints as ``.``."""
        return macro_number(self.sca(name))

    def lnum(self, name: str) -> float:
        """The number a display reads back from ``local x = e(name)`` (or from the
        expansion of ``e(name)``): the value as the macro holds it, to 17 digits."""
        return _reparse(self.local(name))

    def mat(self, name: str) -> Optional[pd.DataFrame]:
        m = self.e.matrices.get(name)
        return m


def _state(s: _Store) -> Dict[str, Any]:
    """The display state wooldid_display rebuilds from e() at its top."""
    st: Dict[str, Any] = {}
    st["current"] = s.mac("wdid_replayv") == "3"
    st["y"] = s.mac("depvar")
    st["vcespec"] = s.mac("wdid_vcespec")
    st["poisson"] = s.mac("wdid_poisson")
    st["contreat"] = s.mac("wdid_contreat")
    st["subgroups"] = s.mac("wdid_sgvar")
    st["sglist"] = s.mac("wdid_sglist").split()
    st["sgnopre"] = s.mac("wdid_sgnopre").split()
    st["sgnoprewhy"] = s.mac("wdid_sgnoprewhy").split()
    st["sgnoprerow"] = s.mac("wdid_sgnoprerow").split()
    st["estimands"] = s.mac("wdid_estimands").split()
    st["cetype"] = s.mac("wdid_cetype")
    st["suppressjt"] = s.mac("wdid_suppressjt")
    st["adversarial"] = s.mac("wdid_adversarial")
    st["fastnose"] = s.mac("wdid_fastnose")
    st["summarystats"] = s.mac("wdid_sumstats")
    st["espre"] = s.mac("wdid_espre")
    st["nptb"] = s.mac("wdid_nptb")
    st["nprat"] = s.mac("wdid_nprat")
    st["wprat"] = s.mac("wdid_wprat")
    st["esf"] = s.mac("estimate_type") == "fixed_reference_period"
    poisson = st["poisson"] == "poisson"
    elasinj = ""
    if st["cetype"] == "dyex":
        elasinj = "Marginal Treatment Effects Presented as Semi-elasticities (dyex)"
    if poisson and st["contreat"] != "":
        elasinj = "Marginal Treatment Effects Presented as " + (
            "Elasticities (dyex)" if st["cetype"] == "dyex" else "Semi-elasticities (dydx)"
        )
    if poisson:
        elasinj = ("Effects in Log Points" + (f"; {elasinj}" if elasinj != "" else "")).strip()
    if st["vcespec"].startswith("Ibragimov-Muller"):
        elasinj = ((f"{elasinj}; " if elasinj != "" else "") + "Equal-Weighted Means of Cluster-Level Estimates").strip()
    st["elasinj"] = elasinj
    if st["current"]:
        subgroup = "Marginal Treatment Effects Presented as Semi-elasticities (dyex)" if st["cetype"] == "dyex" else ""
        if poisson and st["contreat"] and st["cetype"] == "dyex":
            subgroup = "Marginal Treatment Effects Presented as Elasticities (dyex)"
        main = ("Effects in Log Points" + (f"; {subgroup}" if subgroup else "")) if poisson else subgroup
        if st["vcespec"].startswith("Ibragimov-Muller"):
            suffix = "Equal-Weighted Means of Cluster-Level Estimates"
            subgroup = (subgroup + "; " if subgroup else "") + suffix
            main = (main + "; " if main else "") + suffix
        st["elasinj"], st["elasinjm"] = subgroup, main
    return st


def _reparse(text: str) -> float:
    """A number written into a macro and read back (``.`` and empty are missing)."""
    try:
        return float(text)
    except ValueError:
        return float("nan")


def _pval_line(text: str, value: Any) -> str:
    return text + stata_format(value, "%-6.4f")


def _pfloor(s: _Store, mat: Optional[pd.DataFrame]) -> List[str]:
    """``wooldid_pfloor``: under a rank-based bootstrap p, say what a printed 0 means."""
    if s.mac("boot_completed") == "":
        return []
    if s.mac("boot_display") in ("wald", "bc", "bca") and s.mac("boot_tstat") != "1":
        return []
    res = 2.0 / s.sca("boot_completed")
    if mat is None:
        return []
    cols = [_split_name(str(c))[1] for c in mat.columns]
    pc = cols.index("p") if "p" in cols else 3
    if pc >= mat.shape[1]:
        return []
    col = mat.iloc[:, pc].to_numpy(dtype=np.float64, na_value=np.nan)
    if int(np.sum(col == 0)) > 0:
        return ["  p = 0 above means p < " + stata_string(float(macro_number(res)), "%9.2g")]
    return []


def _part1(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    out: List[str] = [" "]
    if st["fastnose"] == "":
        out.append(f"Wooldid Estimation for Outcome: {st['y']}; Standard Errors: {st['vcespec']}")
    else:
        out.append(f"Wooldid Estimation for Outcome: {st['y']}; Standard Errors: not computed (fast mode)")
    out.append(" ")
    nclus = s.local("Nclus")
    n = s.local("N")
    dropped = s.local("N_dropped")
    if nclus not in (".", ""):
        out.append(f"N clusters = {nclus}; N = {n} ({dropped} obs dropped from initial sample)")
    else:
        out.append(f"N = {n} ({dropped} obs dropped from initial sample)")
    if st["poisson"] == "":
        r2, r2adj = s.lnum("r2"), s.lnum("r2adj")
        if s.local("r2_within") != ".":
            out.append(
                "R2 = " + stata_format(r2, "%-6.4f") + ";  R2adj = " + stata_format(r2adj, "%-6.4f")
                + ";  R2-within = " + stata_format(s.lnum("r2_within"), "%-6.4f")
                + ";  R2-withinadj = " + stata_format(s.lnum("r2_withinadj"), "%-6.4f")
            )
        else:
            out.append("R2 = " + stata_format(r2, "%-6.4f") + ";  R2adj = " + stata_format(r2adj, "%-6.4f"))
    else:
        out.append("pseudo-R2 = " + stata_format(s.lnum("r2pseud"), "%-6.4f"))
    out.append(" ")

    if st["summarystats"] != "":
        espre = float(st["espre"]) if st["espre"] not in ("", ".") else float("inf")
        if not st["esf"] and espre > 0:
            out.append(" ")
            out.append(f"Treatment group reference period size: N = {st['nptb']}.")
            out.append(f"{st['nprat']}% of pre-treatment treatment group observations are in the reference period.")
            out.append(f"The reference period contains {st['wprat']}% of the pre-treatment treatment group by sample weight.")
            out.append(" ")
        inj = " and Continuous Treatment Variable (c)" if st["contreat"] != "" else ""
        out.append(f"Summary Stats on Outcome Variable (y){inj}:")
        ss = s.mat("summarystats")
        if ss is not None:
            out += _results_table(ss, linesize)

    out.append(" ")
    poistext = " Poisson Regression" if st["poisson"] == "poisson" else ""
    out.append(f"Main{poistext} Results (Full Estimation Sample): {st.get('elasinjm', st['elasinj'])}")
    main = s.mat("wdidmainresults")
    out += _results_table(main, linesize)
    out += _pfloor(s, main)

    escomp = s.mat("escomp")
    if st["summarystats"] != "" and escomp is not None:
        out.append(" ")
        out.append("Event-Study Composition by Horizon (Full Estimation Sample; also in e(escomp)):")
        out += matlist(escomp, fmt="%12.4g", linesize=linesize)
        if s.has_sca("escomp_refN"):
            out.append(
                "  Reference-normalization pool: N = " + stata_format(s.sca("escomp_refN"), "%-9.0g")
                + " ; treated levels of i = " + stata_format(s.sca("escomp_refnunits"), "%-6.0g")
                + " ; onset cohorts = " + stata_format(s.sca("escomp_refncoh"), "%-6.0g")
                + " ; att-style weight = " + stata_format(s.sca("escomp_refW"), "%-9.0g")
            )
            out.append(
                "  Entire treated estimation sample: N = " + stata_format(s.sca("escomp_trtN"), "%-9.0g")
                + " ; att-style weight = " + stata_format(s.sca("escomp_trtW"), "%-9.0g")
            )

    if st["suppressjt"] == "":
        out.append(" ")
        for key, fam in (("joint_horiz", "att"), ("joint_horiz_i", "att_it"), ("joint_Choriz", "ame"), ("joint_Choriz_i", "ame_it")):
            if s.mac(key) != "":
                out.append(_pval_line(f"p-value for joint test that all pre-treatment {fam} horizon estimates are 0: ", s.sca(key)))
    out.append(" ")

    if st["adversarial"] != "":
        perm = s.mac("perm_method") != ""
        for t in ("att", "att_it", "ame", "ame_it"):
            v = s.sca(f"adversarial_pval_{t}")
            if _present(v):
                if not perm:
                    out.append(_pval_line(f"p-value for joint test of null that the {t} coefficients and the reference period are on a single line: ", v))
                else:
                    out.append(_pval_line(f"permutation p-value (sharp null of no effect at any horizon) of the adversarial line-fit statistic on the {t} coefficients: ", v))
    return out


def _part_roth(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    """The pre-trend power block, rebuilt from the stored ``e(roth_*)`` results."""
    out: List[str] = []
    types = ("att", "att_it", "ame", "ame_it")
    rothany = any(s.mat(f"roth_power_{t}") is not None for t in types)
    ok = s.sca("roth_ok")
    if rothany and _stata_ne(ok, 1):
        out.append("Caution: the stored pretrendpower() diagnostics are incomplete; re-run wooldid to recompute them.")
        return out
    if not rothany and not _is_missing(ok) and ok == 1:
        out.append("Caution: pretrendpower() was skipped for want of event study coefficients with valid variance-covariance matrix information.")
        return out
    if not rothany:
        return out
    dfr = s.local("df_r")
    dfok = dfr not in ("", ".") and 0 < float(dfr) < float("inf")
    ref = s.mac("wdid_esrel")
    header = False
    for t in types:
        power = s.mat(f"roth_power_{t}")
        if power is None:
            continue
        k_txt = s.local(f"roth_npre_{t}")
        keff_txt = s.local(f"roth_keff_{t}")
        k = s.sca(f"roth_npre_{t}")
        keff = s.sca(f"roth_keff_{t}")
        level = s.sca("level")
        lvl = stata_string(level) if _present(level) else "95"
        nisok = s.mac(f"roth_nissize_{t}") != ""
        if _stata_gt(k, keff) and not _is_missing(keff):
            out.append(
                f"Caution: the {t} pre-period variance-covariance block is rank-deficient (rank {keff_txt} of {k_txt}), "
                f"so the slope, its CI, the joint test and the detectable-trend columns use only {keff_txt} of the pre-period coefficients."
            )
        if not header:
            out.append(" ")
            out.append("Pre-Trend Power Diagnostics (Roth 2022):")
            header = True
        out.append(f"  {t}: GLS linear pre-trend fit on {k_txt} pre-treatment coefficient(s); reference relative period = {ref}")
        out.append(
            "    slope = " + stata_format(s.lnum(f"roth_slope_{t}"), "%-9.0g")
            + " (se " + stata_format(s.lnum(f"roth_slope_se_{t}"), "%-9.0g")
            + f"; {lvl}% CI " + stata_format(s.lnum(f"roth_slope_ll_{t}"), "%-9.0g")
            + " to " + stata_format(s.lnum(f"roth_slope_ul_{t}"), "%-9.0g") + ")"
        )
        W = s.lnum(f"roth_W_{t}")
        prep = s.lnum(f"roth_prep_{t}")
        if dfok and _stata_gt(k, 1):
            stat = _reparse(macro_number(W / keff)) if _present(W) and _present(keff) else float("nan")
            out.append(f"    joint pre-trend test: F({keff_txt}, {dfr}) = " + stata_format(stat, "%-8.0g") + ", p = " + stata_format(prep, "%-6.4f"))
        elif _stata_gt(k, 1):
            out.append(f"    joint pre-trend test: chi2({keff_txt}) = " + stata_format(W, "%-8.0g") + ", p = " + stata_format(prep, "%-6.4f"))
        if nisok:
            out.append("    size of the any-pre-period-individually-significant pre-test: " + stata_format(_reparse(s.mac(f"roth_nissize_{t}")), "%-6.4f"))
        if not nisok and _stata_gt(k, 4):
            out.append(
                f"    note: mdt_nis and the NIS-test size are omitted ({k_txt} pre-periods exceed the exact-quadrature budget of 4); "
                f"mdt_wald is unaffected. For the NIS convention at larger k, feed e(b_es_{t})/e(V_es_{t})/e(numpre_{t}) to Roth's pretrends package."
            )
        out.append("    weighted mean post-treatment relative period (hbar) = " + stata_format(s.lnum(f"roth_hbar_{t}"), "%-9.0g"))
        out.append("    minimum detectable linear trend, and the bias such a trend would imply for the")
        out.append(f"    {t} pooled estimand if it continued into the post-treatment period:")
        if t in ("att_it", "ame_it"):
            surr: List[str] = []
            if "att_i" in st["estimands"]:
                surr.append("att_i")
            if "att_itime" in st["estimands"]:
                surr.append("att_itime")
            if surr:
                text = " ".join(surr)
                if t == "ame_it":
                    text = text.replace("att", "ame")
                out.append(f"    note: this {t}-weighted diagnostic stands in for the requested {text} estimand(s); its hbar and bias columns use {t} post-period weights.")
        out += matlist(power, fmt="%12.4g", linesize=linesize)
        out.append("    Both pre-tests are at the 5% level, whatever level() is in force; level() moves the slope CI only.")
        if st["poisson"] == "poisson":
            out.append("    note: poisson event-study coefficients are on the linear-index (xb) scale, and so are these diagnostics.")
    return out


# ---------------------------------------------------------------------------------------
# SMCL paragraphs
# ---------------------------------------------------------------------------------------

_NBSP = "\N{NO-BREAK SPACE}"
_BIND = re.compile(r"\{bind:([^{}]*)\}")
# values a message keeps on one line, as the Stata command binds them: a comparison such as
# "sg == 1", "relative-t == 2" or "esprelength > 0", the residual degrees of freedom, and a
# rank statement such as "(rank 2 of 3)"
_MESSAGE_BINDS = (
    re.compile(r"\S+ (?:==|>) \S*[^\s,.;:]"),
    re.compile(r"e\(df_r\) = \S*[^\s,.;:)]"),
    re.compile(r"\(rank \d+ of \d+\)"),
)


def smcl_paragraph(text: str, linesize: int = LINESIZE, first: int = 0, rest: int = 4,
                   right: int = 2) -> List[str]:
    """The lines of the SMCL paragraph ``{p first rest right}text{p_end}`` at the line
    size ``linesize``.

    Words are separated by blanks and filled greedily: the first line starts ``first``
    columns in, every later one ``rest`` columns in, and no line extends into the last
    ``right`` columns while a word can be moved to the next line.  A run of blanks
    becomes one blank, or two after a word that ends a sentence or a clause with ``.``,
    ``:``, ``?`` or ``!``.  Text inside ``{bind:...}`` is one word, so its blanks never
    break a line.  A word wider than a whole line starts a line of its own, is cut at
    the margin and continues on lines that open with ``> ``.
    """
    marked = _BIND.sub(lambda m: m.group(1).replace(" ", _NBSP), text)
    tokens = re.findall(r"([^ \t\n]+)([ \t\n]*)", marked)
    lines: List[str] = []
    current = ""
    gap = 1
    indent = first
    for word, blanks in tokens:
        if not current:
            current = word
        elif indent + len(current) + gap + len(word) <= linesize - right:
            current += " " * gap + word
        else:
            lines.append(" " * indent + current)
            indent = rest
            current = word
        # a word wider than the line is cut at the margin and continued on lines that
        # open with "> "
        room = linesize - right - indent
        while len(current) > room > 2:
            lines.append(" " * indent + current[:room])
            current = "> " + current[room:]
            indent = rest
            room = linesize - right - indent
        gap = 2 if len(blanks) >= 2 and word[-1] in ".:?!" else 1
    if current or not lines:
        lines.append(" " * indent + current)
    return [line.replace(_NBSP, " ") for line in lines]


def _p(text: str, linesize: int) -> List[str]:
    """``{p 0 4 2}text{p_end}``."""
    return smcl_paragraph(text, linesize)


def message_lines(text: str, linesize: int = LINESIZE) -> List[str]:
    """A caution or note as the Stata command prints it: every line of the message is a
    ``{p 0 4 2}`` paragraph, wrapped between words with an indented continuation, and a
    value such as ``sg == 1`` or ``(rank 2 of 3)`` is never split."""
    out: List[str] = []
    for line in str(text).split("\n"):
        bound = line
        for pattern in _MESSAGE_BINDS:
            bound = pattern.sub(lambda m: m.group(0).replace(" ", _NBSP), bound)
        out += smcl_paragraph(bound, linesize)
    return out


def _part2(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    out: List[str] = [" "]
    perm = s.mac("perm_method") != ""
    if st["subgroups"] != "":
        sgvar = st["subgroups"]
        for sg in st["sglist"]:
            out.append(" ")
            poistext = "Poisson Regression " if st["poisson"] == "poisson" else ""
            out.append(f"{poistext}Results for Subgroup {sgvar} == {sg}: {st['elasinj']}")
            tab = s.mat(f"wdidsgresults_{sg}")
            if tab is not None:
                out += _results_table(tab, linesize)
            out += _pfloor(s, tab)
            if sg in st["sgnopre"]:
                k = st["sgnopre"].index(sg)
                why = st["sgnoprewhy"][k] if k < len(st["sgnoprewhy"]) else ""
                row = st["sgnoprerow"][k] if k < len(st["sgnoprerow"]) else ""
                ref = (
                    "The subgroups withheld this way are named in e(wdid_sgnopre), with the reason for each in "
                    "e(wdid_sgnoprewhy) and the rows withheld in e(wdid_sgnoprerow)."
                )
                if why == "nocells":
                    out.append(f"Caution: subgroup {sgvar} == {sg} has no usable pre-treatment observations outside the reference period, so it has no pre-treatment row. {ref}")
                elif row == "ame":
                    out.append(f"Caution: the pre-treatment ame of {st['contreat']} for subgroup {sgvar} == {sg} is not estimable, so its pre-treatment ame row is omitted. {ref}")
                else:
                    out.append(f"Caution: the pre-treatment average(s) for subgroup {sgvar} == {sg} are not estimable. {ref}")
            out.append(" ")
            comp = s.mat(f"escomp_s{sg}")
            if st["summarystats"] != "" and comp is not None:
                out.append(f"Event-Study Composition by Horizon, Subgroup {sgvar} == {sg} (also in e(escomp_s{sg})):")
                out += matlist(comp, fmt="%12.4g", linesize=linesize)
                out.append(" ")
            if st["suppressjt"] == "":
                for key, fam in (("joint_horiz", "att"), ("joint_horiz_i", "att_it"), ("joint_Choriz", "ame"), ("joint_Choriz_i", "ame_it")):
                    name = f"{key}_s{sg}"
                    if s.mac(name) != "":
                        out.append(_pval_line(f"p-value for joint test that sg={sg} pre-treatment {fam} horizon estimates are 0: ", _reparse(s.mac(name))))
                out.append(" ")
            if st["adversarial"] != "":
                for t in ("att", "att_it", "ame", "ame_it"):
                    v = s.sca(f"adversarial_pval_{t}_s{sg}")
                    if _present(v):
                        if not perm:
                            out.append(_pval_line(f"p-value for joint test of null that the {t} coefficients for sg={sg} and the reference period are on a single line: ", v))
                        else:
                            out.append(_pval_line(f"permutation p-value (sharp null of no effect at any horizon) of the adversarial line-fit statistic on the {t} coefficients for sg={sg}: ", v))
            out.append(" ")
        if len(st["sglist"]) > 1:
            out.append(f"Pairwise Comparisons of Different Subgroups' Estimates: {st['elasinj']}")
            pw = s.mat("pwsgs")
            if pw is not None:
                out += _results_table(pw, linesize)
            out += _pfloor(s, pw)
            if s.mac("wdid_sgdegenact") == "blank":
                out.append(
                    f"Caution: degenerate covariance for subgroup effect estimates. The contrast for {s.mac('wdid_sgdegen')} pairwise row(s), "
                    "and related subgroup equality tests, have had SEs and inference withheld."
                )
            out.append(" ")
            out += _equality_lines(s, st["estimands"], perm, ame=False)
            out.append(" ")
            if st["contreat"] != "":
                out += _equality_lines(s, st["estimands"], perm, ame=True)
                out.append(" ")
    gt = s.mat("gteffects")
    if gt is not None:
        out.append(" ")
        out.append("Cohort-by-Relative-Period Effects (regression scale; full table incl. weight totals in e(gteffects)):")
        if gt.shape[0] <= 200:
            out += _results_table(gt.iloc[:, :9], linesize)
        else:
            out.append(f"  ({gt.shape[0]} rows; table not printed - see e(gteffects))")
    return out


def _equality_lines(s: _Store, estimands: Sequence[str], perm: bool, ame: bool) -> List[str]:
    out: List[str] = []
    for item in estimands:
        text = item.replace("att", "ame") if ame else item
        v = s.sca(f"joint_{text}_allsgssame")
        if _present(v):
            if not perm:
                out.append(_pval_line(f"p-value for joint test that all SGs have the same {text}: ", v))
            else:
                prefix = "permutation p-value (sharp null of no effect at any horizon)"
                out.append(_pval_line(f"{prefix} for joint test that all SGs have the same {text}: ", v))
        v = s.sca(f"joint_pre_{text}_allsgssame")
        if _present(v):
            if not perm:
                out.append(_pval_line(f"p-value for joint test that all SGs have the same pre-treatment {text}: ", v))
            else:
                prefix = "permutation p-value (sharp null of no effect at any horizon)"
                out.append(_pval_line(f"{prefix} for joint test that all SGs have the same pre-treatment {text}: ", v))
    return out


_STEPDOWN = (
    "perm_stepdown", "perm_stepdown_i", "perm_Cstepdown", "perm_Cstepdown_i",
    "perm_stepdown_pre", "perm_stepdown_i_pre", "perm_Cstepdown_pre", "perm_Cstepdown_i_pre",
)


def _part_perm(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    """The randomization-inference footer."""
    out: List[str] = []
    method = s.mac("perm_method")
    if method == "":
        return out
    out.append(
        f"Randomization Inference (permute({method})): {s.mac('perm_completed')} of {s.mac('perm_reps')} replications completed; "
        f"{s.mac('perm_npossible_str')} possible assignments."
    )
    plv = s.mac("perm_level") or "95"
    pconv = s.mac("perm_pconv")
    side = f"P-values of the estimates are one-sided ({pconv})" if pconv in ("left", "right") else "P-values are two-sided"
    out.append(f"  {side} permutation p-values; intervals are shift intervals.")
    if s.mac("perm_exact") == "1":
        out.append("  The assignments are enumerated, so the p-values are exact.")
    for name in _STEPDOWN:
        m = s.mat(name)
        if m is None:
            continue
        base = name.replace("_pre", "", 1)
        which = "pre-treatment" if "_pre" in name else "post-treatment"
        fam = {"perm_stepdown": "att", "perm_stepdown_i": "att_it", "perm_Cstepdown": "ame"}.get(base, "ame_it")
        out.append(
            f"  Step-down p-values (Romano-Wolf) across the {which} {fam} horizons, two-sided on |estimate|/SD of the null draws "
            "(the step-down's own metric, not the table's convention), as horizon: p_raw -> step-down p:"
        )
        vals = m.to_numpy(dtype=np.float64, na_value=np.nan)
        items = []
        for k, col in enumerate(m.columns):
            h = _split_name(str(col))[1].replace(f"ES_{fam}_", "", 1)
            items.append(f"{h}: {stata_string(vals[1, k], '%5.3f')} -> {stata_string(vals[3, k], '%5.3f')};")
        out.append("    " + " ".join(items))
    if len(s.mac("wdid_sglist").split()) > 1:
        out.append("  Subgroup contrasts and equality tests test the sharp null of no effect: a common nonzero effect can reject them.")
    if s.mac("perm_precaveat") == "1":
        out.append("  Pre-treatment rows test the sharp null of no effect at any horizon; in staggered designs their p-values rise with the true effect.")
    if s.mac("perm_gt_blank") == "1":
        out.append("  The gteffects cells have no permutation distribution: their inference columns are blank.")
    if s.mac("perm_offcentre") != "":
        out.append(f"  Shift intervals left blank because the permutation distribution is not centred at zero (the p-values stand): {s.mac('perm_offcentre')}")
    tscale = ", on the t-ratio scale" if s.mac("perm_stat") == "t" else ""
    out.append(f"  Pooled estimand summaries (p, {plv}% null band and SD of the permutation distribution{tscale}):")
    b = s.mat("b")
    for est in s.mac("wdid_permest").split():
        est_b = float("nan")
        if b is not None:
            names = [_split_name(str(c))[1] for c in b.columns]
            if f"main_{est}" in names:
                est_b = float(b.iloc[0, names.index(f"main_{est}")])
        out.append(
            f"    {est}: estimate " + stata_format(est_b, "%10.0g")
            + "   p " + stata_format(s.sca(f"perm_p_{est}"), "%6.4f")
            + "   null band [" + stata_format(s.sca(f"perm_bandlo_{est}"), "%10.0g")
            + ", " + stata_format(s.sca(f"perm_bandhi_{est}"), "%10.0g")
            + "]   SD " + stata_format(s.sca(f"perm_sd_{est}"), "%10.0g")
        )
        if _present(s.sca(f"perm_tlb_{est}")):
            out.append(
                f"        inverted-|t| {plv}% CI (permtci) [" + stata_format(s.sca(f"perm_tlb_{est}"), "%10.0g")
                + ", " + stata_format(s.sca(f"perm_tub_{est}"), "%10.0g") + "]"
            )
    out.append(" ")
    return out


def _part_boot(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    """The bootstrap footer."""
    out: List[str] = []
    method = s.mac("boot_method")
    if method == "":
        return out
    obs = "observation-level" in s.mac("wdid_vcespec")
    if method == "bayes":
        kind = "Bayesian bootstrap (Dirichlet reweighting over observations)" if obs else "Bayesian cluster bootstrap (Dirichlet reweighting)"
    else:
        kind = "observation-level bootstrap (resampling with replacement)" if obs else "cluster bootstrap (resampling with replacement)"
    out.append(f"Bootstrap Inference ({kind}):")
    line = "  " + di_number(s.sca("boot_completed")) + " of " + di_number(s.sca("boot_reps")) + " replications completed"
    if _stata_gt(s.sca("boot_failed"), 0):
        line += " (" + di_number(s.sca("boot_failed")) + " failed and excluded)"
    out.append(line + ".")
    disp = s.mac("boot_display") or "percentile"
    tstat = s.mac("boot_tstat") == "1"
    if not tstat and disp != "wald" and disp == "bca":
        acc = s.mat("boot_accel")
        has_acc = acc is not None and bool(np.any(~np.isnan(acc.to_numpy(dtype=np.float64, na_value=np.nan))))
        if not has_acc:
            out.append(
                "  No BCa acceleration could be computed (" + di_number(s.sca("boot_jk_completed"))
                + " jackknife fits completed), so the BCa p-values and intervals are blank."
            )
        else:
            cellfam = s.mac("boot_gteffects_family") != ""
            for name in s.mac("wdid_cfxmats").split():
                m = s.mat(name)
                if m is not None and m.shape[1] >= 6:
                    cellfam = True
            if cellfam:
                out.append("  The gteffects/cfx cells carry the bias-corrected family.")
    vposted = s.sca("boot_v_posted")
    if _stata_ne(vposted, 1):
        out.append("  The bootstrap covariance is stored in e(V_boot); no covariance is posted to e(V) for this run.")
    if not _stata_ne(vposted, 1) and (disp != "wald" or tstat):
        fam = "studentized" if tstat else {"bc": "bias-corrected", "bca": "BCa"}.get(disp, "percentile")
        out.append(
            f"  The table shows {fam} p-values and intervals; test, lincom and coefplot use e(V), the bootstrap covariance, "
            "and so give the bootdisplay(wald) results."
        )
    if s.mac("boot_jt_absent") != "" or s.mac("boot_sgjt_absent") != "" or s.mac("boot_adv_absent") != "":
        out.append("  Some joint, equality or adversarial tests are not reported: no usable replication statistic.")
    return out


# ---------------------------------------------------------------------------------------
# the blocks of the current display contract (e(wdid_replayv) 3)
# ---------------------------------------------------------------------------------------


def _weight_clause(cmdline: str) -> bool:
    """``wooldid_wtcl``: whether a stored command line carries a weight clause, a bracket
    outside quotes and parentheses and before the options' comma that opens with a word
    and an equals sign (``[aw=w]``, ``[pweight = w]``)."""
    depth, quoted, kept = 0, False, []
    for ch in str(cmdline):
        if ch == '"':
            quoted = not quoted
            continue
        if quoted:
            continue
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        elif ch == "," and depth <= 0:
            break
        if depth == 0:
            kept.append(ch)
    return re.search(r"\[\s*[A-Za-z]+\s*=", "".join(kept)) is not None


def _iteffects_rows(table: pd.DataFrame) -> pd.DataFrame:
    """The printed slice of ``e(iteffects)``: its first nine columns, each row named by
    its cohort (equation ``i<value of i>``) and horizon (``pre<k>`` or ``post<k>``)."""
    shown = table.iloc[:, :9].copy()
    vals = table.to_numpy(dtype=np.float64, na_value=np.nan)
    names = []
    for k in range(len(table)):
        h = vals[k, 3]
        horizon = "pre" + stata_string(-h, "%9.0g") if h < 0 else "post" + stata_string(h, "%9.0g")
        names.append(f"i{stata_string(vals[k, 0], '%18.0g')}:{horizon}")
    shown.index = names
    return shown


def _title(text: str, suffix: str) -> str:
    """A table title: ``text`` ends at its colon, followed by the suffix when there is one."""
    return text + (" " + suffix if suffix else "")


def standard_errors_field(e) -> str:
    """The "Standard Errors:" field of the results header for the stored results ``e``:
    ``e(wdid_vcespec)``, with the interval type of a bootstrap run appended
    (``, bootcitype(bc)``), in the header's own form under randinf()
    (``analytic, cluster(id), with randomization inference``), and ``not computed (fast
    mode)`` under fastnose."""
    s = _Store(e)
    if s.mac("wdid_fastnose") != "":
        return "not computed (fast mode)"
    vcespec = s.mac("wdid_vcespec")
    if s.mac("boot_method") != "" and s.mac("boot_citype") != "":
        vcespec = f"{vcespec}, bootcitype({s.mac('boot_citype')})"
    if vcespec == "Analytic with Randomization Inference":
        vcespec = f"analytic, cluster({s.mac('clustvar')}), with randomization inference"
    if vcespec == "Not Computed (Fast Mode) with Randomization Inference":
        vcespec = "not computed (fast mode), with randomization inference"
    return vcespec


def _part1_current(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    """``wooldid_display, part(1)``: the header, the iteffects block, the summary block
    (summary statistics, reference-period lines and the event-study composition tables) and
    the main table."""
    out: List[str] = [" "]
    out.append(f"Wooldid Estimation for Outcome: {st['y']}; Standard Errors: {standard_errors_field(s.e)}")
    out.append(" ")
    nclus = s.local("Nclus")
    n = s.local("N")
    dropped = s.local("N_dropped")
    if nclus not in (".", ""):
        out.append(f"N clusters = {nclus}; N = {n} ({dropped} obs dropped from initial sample)")
    else:
        out.append(f"N = {n} ({dropped} obs dropped from initial sample)")
    if st["poisson"] == "":
        r2 = "R2 = " + stata_string(s.lnum("r2"), "%6.4f") + "; R2adj = " + stata_string(s.lnum("r2adj"), "%6.4f")
        if s.local("r2_within") != ".":
            r2 += ("; R2-within = " + stata_string(s.lnum("r2_within"), "%6.4f")
                   + "; R2-withinadj = " + stata_string(s.lnum("r2_withinadj"), "%6.4f"))
        out.append(r2)
    else:
        out.append("pseudo-R2 = " + stata_format(s.lnum("r2pseud"), "%-6.4f"))
    out.append(" ")

    iteffects = s.mat("iteffects")
    if iteffects is not None:
        out.append("Cohort-by-Relative-Period Effects:")
        if len(iteffects) <= 200:
            out += _results_table(_iteffects_rows(iteffects), linesize)
        else:
            out += smcl_paragraph(f"({len(iteffects)} rows; table not printed - see e(iteffects))", linesize, 2, 4, 2)
        if s.mac("ri_it_blank") == "1":
            out += _p("Note: iteffects table cells not subjected to randomization inference.", linesize)
        if st["summarystats"] != "":
            out += [" ", " "]

    if st["summarystats"] != "":
        inj = " and Continuous Treatment Variable (c)" if st["contreat"] != "" else ""
        out.append(f"Summary Stats on Outcome Variable (y){inj}:")
        ss = s.mat("summarystats")
        if ss is not None:
            out += _results_table(ss, linesize)
        espre = _reparse(st["espre"]) if st["espre"] not in ("", ".") else float("inf")
        if not st["esf"] and espre > 0:
            out += _p(f"Treatment group reference period size: N = {st['nptb']}.", linesize)
            out += _p(f"{st['nprat']}% of pre-treatment treatment group observations are in the reference period.", linesize)
            if _weight_clause(s.mac("cmdline")):
                out += _p(f"The reference period contains {st['wprat']}% of the pre-treatment treatment group by sample weight.", linesize)
        escomp = s.mat("escomp")
        if escomp is not None:
            out += [" ", "Event-Study Composition by Horizon (Full Estimation Sample):"]
            out += matlist(escomp, fmt="%13.4g", linesize=linesize)
            if s.has_sca("escomp_refN"):
                def g(name: str, fmt: str = "%9.0g") -> str:
                    return stata_string(s.sca(name), fmt)
                out += smcl_paragraph(
                    f"Reference-normalization pool: {{bind:N = {g('escomp_refN')};}} "
                    f"{{bind:treated levels of i = {g('escomp_refnunits')};}} "
                    f"{{bind:onset cohorts = {g('escomp_refncoh')};}} "
                    f"{{bind:att-style weight = {g('escomp_refW', '%9.4g')}}}", linesize, 2, 4, 2)
                out += smcl_paragraph(
                    f"Entire treated estimation sample: {{bind:N = {g('escomp_trtN')};}} "
                    f"{{bind:att-style weight = {g('escomp_trtW', '%9.4g')}}}", linesize, 2, 4, 2)
        if st["subgroups"] != "":
            for sg in st["sglist"]:
                comp = s.mat(f"escomp_s{sg}")
                if comp is not None:
                    out += [" ", f"Event-Study Composition by Horizon, Subgroup {st['subgroups']} == {sg}:"]
                    out += matlist(comp, fmt="%13.4g", linesize=linesize)

    if iteffects is not None or st["summarystats"] != "":
        out += [" ", " "]
    poistext = " Poisson Regression" if st["poisson"] == "poisson" else ""
    out.append(_title(f"Main{poistext} Results (Full Estimation Sample):", st["elasinjm"]))
    out += _results_table(s.mat("wdidmainresults"), linesize)
    out.append(" ")
    return out


_PTP_FAMILIES = ("att", "att_it", "ame", "ame_it")


def _ptpshow(s: _Store, linesize: int) -> List[str]:
    """``wooldid_ptpshow``: the pre-trend testing block, from ``e(roth_*)``, ``e(df_r)``
    and ``e(level)``."""
    out: List[str] = []
    skip = s.mac("wdid_ptpskip").split()
    families = [f for f in _PTP_FAMILIES if s.mat(f"roth_power_{f}") is not None]
    if families and _stata_ne(s.sca("roth_ok"), 1):
        out += _p("Caution: the stored pretrendtest() diagnostics are incomplete; re-run wooldid to recompute them.", linesize)
        return out + [" "]
    for fam in _PTP_FAMILIES:
        for item in skip:
            if item == f"{fam}:bootv":
                out += _p(f"Caution: the bootstrap event-study covariance is unavailable for {fam}; pretrendtest() skipped for {fam}.", linesize)
            if item == f"{fam}:nopre":
                out += _p(f"Caution: pretrendtest() skipped for {fam}, for want of pre-treatment coefficients.", linesize)
            if item == f"{fam}:bad":
                out += _p(f"Caution: pretrendtest() skipped for {fam} - pre-treatment variance-covariance block contains missing or problematic values.", linesize)
    if not families:
        main = s.mat("wdidmainresults")
        requested = 4
        if main is not None:
            rows = [str(r) for r in main.index]
            requested = sum(f"main:{f}" in rows for f in _PTP_FAMILIES)
        if not _stata_ne(s.sca("roth_ok"), 1) and requested > 0:
            out += _p("Caution: pretrendtest() was skipped for want of event study coefficients with valid variance-covariance matrix information.", linesize)
            out.append(" ")
        return out
    dfr = s.local("df_r")
    dfok = dfr not in ("", ".") and 0 < _reparse(dfr) < float("inf")
    level = s.sca("level")
    lvl = stata_string(level) if _present(level) else "95"
    for q, fam in enumerate(families, start=1):
        k, keff = s.lnum(f"roth_npre_{fam}"), s.lnum(f"roth_keff_{fam}")
        k_txt, keff_txt = s.local(f"roth_npre_{fam}"), s.local(f"roth_keff_{fam}")
        out.append(" ")
        if q > 1:
            out.append(" ")
        out.append(f"Pre-trend Testing Suite, {fam}:" if len(families) > 1 else "Pre-trend Testing Suite:")
        if _present(keff) and (not _present(k) or keff < k):
            out += _p(f"Caution: the {fam} pre-period variance-covariance block is rank-deficient "
                      f"{{bind:(rank {keff_txt} of {k_txt})}}, so the slope, its CI, the joint test and the "
                      f"detectable-trend columns use only {keff_txt} of the pre-period coefficients.", linesize)
        if _stata_gt(k, 1):
            pjt = stata_string(s.sca(f"roth_prep_{fam}"), "%8.3f")
            W = s.sca(f"roth_W_{fam}")
            if dfok:
                stat = W / keff if _present(W) and _present(keff) else float("nan")
                jt = f"F({keff_txt}, {dfr}) = {stata_string(stat, '%32.2f')}, p = {pjt}"
            else:
                jt = f"chi2({keff_txt}) = {stata_string(W, '%32.2f')}, p = {pjt}"
            out += _p(f"Joint test of pre-treatment relative period coefficients: {{bind:{jt}}}", linesize)
        sl, se, ll, ul = [stata_string(s.sca(f"roth_{field}_{fam}"), "%9.0g")
                          for field in ("slope", "slope_se", "slope_ll", "slope_ul")]
        out += _p(f"Pre-trend slope fit on pre-treatment coefficients: {{bind:{sl} ({se}); {lvl}% CI {ll} to {ul}}}", linesize)
        sim = ""
        if s.mac(f"roth_nissize_{fam}") != "":
            nis = stata_string(s.sca(f"roth_nissize_{fam}"), "%6.4f")
            if _stata_gt(k, 4):
                sim = " (simulated)"
        else:
            nis = "not computed"
        out += _p(f"Probability{sim} that a pre-treatment coefficient is statistically significant given no pre-trend: {{bind:{nis}}}", linesize)
        ubias = s.mat(f"roth_ubias_{fam}")
        lead = f"Minimum detectable trends by power level and implied biases in post-treatment {fam}"
        out += _p(lead + (", given the pre-test is passed:" if ubias is not None else ":"), linesize)
        power = s.mat(f"roth_power_{fam}")
        out += matlist(power, fmt="%10.4g", linesize=linesize)
        why = s.mac(f"wdid_ptpwhy_{fam}")
        if why == "acc":
            out += _p("Not computed: poor simulation accuracy (above 1e-4).", linesize)
        if why == "sing":
            out += _p("Not computed: singular pre-treatment covariance matrix.", linesize)
        if s.mac(f"wdid_ptpvsrc_{fam}") == "none":
            missing_cov = False
            if ubias is not None:
                U = ubias.to_numpy(dtype=np.float64, na_value=np.nan)
                P = power.to_numpy(dtype=np.float64, na_value=np.nan)
                for r in range(U.shape[0]):
                    if not np.isnan(U[r, 0]) and np.isnan(P[r, 3]):
                        missing_cov = True
                    if not np.isnan(U[r, 1]) and np.isnan(P[r, 4]):
                        missing_cov = True
            if missing_cov:
                out += _p(f"Not computed: covariance of the pre-treatment coefficients with the {fam} unavailable.", linesize)
        evid = s.mat(f"roth_evid_{fam}")
        if evid is not None:
            out.append(" ")
            out += _p("Likelihood ratios and Bayes factors at those trends:", linesize)
            out += matlist(evid, fmt="%12.4g", linesize=linesize)
            out += _p("Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend.", linesize)
            out += _p("Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject.", linesize)
        path = s.mat(f"roth_path_{fam}")
        if path is not None:
            shown = path.iloc[:, :2]
            if path.shape[1] > 4:
                shown = pd.concat([shown, path.iloc[:, 4:]], axis=1)
            out.append(" ")
            out += _p("Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:", linesize)
            out += matlist(shown, fmt="%9.4g", linesize=linesize)
    out.append(" ")
    return out


def _part2_current(s: _Store, st: Dict[str, Any], linesize: int) -> List[str]:
    """``wooldid_display, part(2)``: the subgroup tables with their cautions, the pairwise
    comparisons and the subgroup equality tests."""
    out: List[str] = []
    if st["subgroups"] == "":
        return out
    sgvar = st["subgroups"]
    for sg in st["sglist"]:
        out.append(" ")
        poistext = "Poisson Regression " if st["poisson"] == "poisson" else ""
        out.append(_title(f"{poistext}Results for Subgroup {sgvar} == {sg}:", st["elasinj"]))
        out += _results_table(s.mat(f"wdidsgresults_{sg}"), linesize)
        if sg in st["sgnopre"]:
            k = st["sgnopre"].index(sg)
            why = st["sgnoprewhy"][k] if k < len(st["sgnoprewhy"]) else ""
            row = st["sgnoprerow"][k] if k < len(st["sgnoprerow"]) else ""
            who = f"{{bind:{sgvar} == {sg}}}"
            if why == "nocells":
                out += _p(f"Caution: subgroup {who} has no usable pre-treatment observations outside the reference period, so it has no pre-treatment row.", linesize)
            elif row == "ame":
                out += _p(f"Caution: the pre-treatment ame of {st['contreat']} for subgroup {who} is not estimable, so its pre-treatment ame row is omitted.", linesize)
            else:
                out += _p(f"Caution: the pre-treatment average(s) for subgroup {who} are not estimable.", linesize)
        out.append(" ")
    if len(st["sglist"]) > 1:
        out.append(" ")
        out.append(_title("Pairwise Comparisons of Different Subgroups' Estimates:", st["elasinj"]))
        out += _results_table(s.mat("pwsgs"), linesize)
        if s.mac("wdid_sgdegenact") == "blank":
            out += _p(f"Caution: degenerate covariance for subgroup effect estimates. The contrast for {s.mac('wdid_sgdegen')} "
                      "pairwise row(s), and related subgroup equality tests, have had SEs and inference withheld.", linesize)
        out.append(" ")
        lead = "p-value" if s.mac("ri_method") == "" else "Randomization inference p-value"

        def equality(items: Sequence[str]) -> List[str]:
            lines: List[str] = []
            for item in items:
                for pre, name in (("", f"joint_{item}_allsgssame"), ("pre-treatment ", f"joint_pre_{item}_allsgssame")):
                    v = s.sca(name)
                    if _present(v):
                        lines += _p(f"{lead} for joint test that all SGs have the same {pre}{item}: "
                                    f"{{bind:{stata_string(v, '%5.3f')}}}", linesize)
            return lines + ([" "] if lines else [])

        out += equality(st["estimands"])
        if st["contreat"] != "":
            out += equality([item.replace("att", "ame") for item in st["estimands"]])
    return out


def _part_ri_current(s: _Store, linesize: int) -> List[str]:
    """``wooldid_display, part(ri)``: the enumeration statement under riexact and the count
    of failed rerandomizations."""
    out: List[str] = []
    if s.mac("ri_method") == "":
        return out
    reps = stata_string(s.sca("ri_reps"), "%20.0f")
    exact = s.mac("ri_exact") == "1"
    failed = s.sca("ri_failed")
    some_failed = _present(failed) and failed > 0
    if exact:
        out += _p(f"Randomization inference conducted with all {reps} possible alternative assignments.", linesize)
    if some_failed:
        out += _p(f"Caution: {stata_string(failed, '%20.0f')}/{reps} rerandomizations failed to estimate; "
                  "randomization inference is based only on the successful rerandomizations.", linesize)
    if exact or some_failed:
        out.append(" ")
    return out


def _part_boot_current(s: _Store, linesize: int) -> List[str]:
    """``wooldid_display, part(boot)``: the count of failed bootstrap replicates."""
    out: List[str] = []
    if s.mac("boot_method") == "":
        return out
    failed = s.sca("boot_failed")
    if _present(failed) and failed > 0:
        out += _p(f"Caution: {stata_string(failed, '%20.0f')}/{stata_string(s.sca('boot_reps'), '%20.0f')} "
                  "replicates failed to estimate; bootstrap inference is based only on the successful replicates.", linesize)
        out.append(" ")
    return out


# ---------------------------------------------------------------------------------------
# entry point
# ---------------------------------------------------------------------------------------


def render_lines(e, linesize: int = LINESIZE) -> List[str]:
    """The lines Stata prints when ``wooldid`` is typed alone after an estimation whose
    stored results are ``e`` (an :class:`~wooldid.results.EReturn`)."""
    s = _Store(e)
    if s.mac("wdid_replayv") not in ("2", "3") or s.mat("wdidmainresults") is None:
        raise WooldidError("Error: compatible stored results not found.", rc=301)
    st = _state(s)
    if st["current"]:
        return (_part1_current(s, st, linesize) + _ptpshow(s, linesize) + _part2_current(s, st, linesize)
                + _part_ri_current(s, linesize) + _part_boot_current(s, linesize))
    lines: List[str] = []
    lines += _part1(s, st, linesize)
    lines += _part_roth(s, st, linesize)
    lines += _part2(s, st, linesize)
    lines += _part_perm(s, st, linesize)
    lines += _part_boot(s, st, linesize)
    lines.append(" ")
    return lines


def render(results, linesize: int = LINESIZE) -> str:
    """The printed results: the block Stata prints for the stored results, followed by
    the cautions and notes the run issued that the block does not already contain.

    For results of the current command each line of a caution or note is wrapped at
    ``linesize`` as the Stata command wraps it (:func:`message_lines`), and a message
    the block already prints (the same wrapped lines, in order) is not repeated."""
    lines = render_lines(results.e, linesize=linesize)
    messages = list(getattr(results, "messages", []))
    if _Store(results.e).mac("wdid_replayv") == "3":
        block = [ln.rstrip() for ln in lines]
        extra = []
        for text in messages:
            parts = [message_lines(part, linesize) for part in str(text).split("\n") if part.strip()]
            if parts and all(_contains(block, [ln.rstrip() for ln in part]) for part in parts):
                continue
            extra += [ln for part in parts for ln in part]
        if extra:
            lines += extra + [" "]
        return "\n".join(ln.rstrip() for ln in lines)
    shown = {ln.strip() for ln in lines}
    extra = [m for m in messages if m.strip() not in shown]
    if extra:
        lines += extra + [" "]
    return "\n".join(ln.rstrip() for ln in lines)


def _contains(lines: List[str], part: List[str]) -> bool:
    """Whether ``part`` occurs in ``lines`` as consecutive lines."""
    n = len(part)
    return any(lines[k:k + n] == part for k in range(len(lines) - n + 1))

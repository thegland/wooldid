"""Stata's default random-number stream, reproduced.

Stata (version 14 and later) draws from the 64-bit Mersenne Twister of Matsumoto
and Nishimura (``set rng mt64``, the default).  ``set seed s`` (Mata ``rseed(s)``)
initialises the generator with the reference ``init_genrand64(s)``, and each
``runiform()`` is ``((x >> 12) + 0.5) * 2**-52`` of the next tempered 64-bit
output ``x``: a double strictly inside (0, 1) whose lowest set bit is 2**-53.
A Stata session that never set a seed draws as if ``set seed 123456789`` had run.

:class:`StataRNG` reproduces that stream exactly, together with the draws Stata
builds on it, each consuming the stream exactly as Stata does:

``set_seed(s)`` / ``seed(s)``
    Stata's ``set seed s``.
``runiform(n)`` / ``uniform(n)``
    the next ``n`` values of ``runiform()`` (``raw(n)``: the 64-bit outputs).
``rgamma1(n)``
    ``rgamma(1, 1, 1, 1)``, the unit exponential: ``-ln(runiform())``, one uniform
    per draw.
``unorder(n)`` / ``jumble(x)``
    Mata's ``unorder(n) = order(uniform(n, 1), 1)`` (returned 0-based) and
    ``jumble(x) = x[unorder(rows(x)), .]``; ``n`` uniforms each.
``bsample_cluster(codes)``
    ``bsample, cluster() idcluster()`` (``bsample.ado``, program ``ClustSRSWR``):
    ``2 * C`` uniforms for ``C`` clusters.
``bsample_obs(n)``
    plain ``bsample`` (``2 * n`` uniforms), or ``bsample if`` (``2 * _N``).
``getstate()`` / ``setstate(state)``
    save and restore the stream (Stata's ``c(rngstate)`` / ``set rngstate``).
``rngstate()`` / ``set_rngstate(text)``
    the same as Stata's ``c(rngstate)`` string (also :func:`rngstate_string`,
    :func:`parse_rngstate`), e.g. for ``e(perm_rngstate)`` / ``e(boot_rngstate)``.

Two helpers reproduce wooldid's own draw kernels on top of these:
:func:`dirichlet_weights` (``wooldid_bootdw``, the Bayesian bootstrap's draw
matrix) and :func:`permutation_draws` (``wooldid_permx`` / ``wooldid_permxp``,
the assignment matrix of ``permute(shuffle)`` and ``permute(probabilities)``).

``SESSION`` is the stream of the Python session, the counterpart of Stata's
session stream: :func:`set_seed` (exported as ``wooldid.set_seed``) seeds it in
place, and code that draws on the user's behalf reads ``SESSION`` (never rebind the
name).  Normal and chi-squared draws are not reproduced.
"""

from __future__ import annotations

import numbers
from typing import NamedTuple, Optional, Sequence, Tuple

import numpy as np

from ._errors import WooldidError

__all__ = [
    "StataRNG",
    "SESSION",
    "set_seed",
    "seed_word",
    "BsampleDraw",
    "DEFAULT_SEED",
    "dirichlet_weights",
    "permutation_draws",
    "rngstate_string",
    "parse_rngstate",
]

#: the stream of a Stata session in which no seed was set starts as ``set seed 123456789``
DEFAULT_SEED = 123456789
#: the range of the numbers ``set seed`` accepts (Stata's ``integer < 2^31``, of either sign)
MIN_SEED = -2147483648
MAX_SEED = 2147483647

_NN = 312
_MM = 156
_MATRIX_A = np.uint64(0xB5026F5AA96619E9)
_UM = np.uint64(0xFFFFFFFF80000000)
_LM = np.uint64(0x7FFFFFFF)
_ONE = np.uint64(1)
_ZERO = np.uint64(0)


def _twist(mt: np.ndarray) -> None:
    """Regenerate the 312-word state in place (the reference ``genrand64_int64`` refill)."""
    n_lo = _NN - _MM
    x = (mt[:n_lo] & _UM) | (mt[1 : n_lo + 1] & _LM)
    mt[:n_lo] = mt[_MM:] ^ (x >> _ONE) ^ np.where((x & _ONE) == _ONE, _MATRIX_A, _ZERO)
    x = (mt[n_lo : _NN - 1] & _UM) | (mt[n_lo + 1 : _NN] & _LM)
    mt[n_lo : _NN - 1] = mt[: _MM - 1] ^ (x >> _ONE) ^ np.where((x & _ONE) == _ONE, _MATRIX_A, _ZERO)
    x = (mt[_NN - 1] & _UM) | (mt[0] & _LM)
    mt[_NN - 1] = mt[_MM - 1] ^ (x >> _ONE) ^ (_MATRIX_A if (x & _ONE) == _ONE else _ZERO)


def _temper(x: np.ndarray) -> np.ndarray:
    x = x ^ ((x >> np.uint64(29)) & np.uint64(0x5555555555555555))
    x = x ^ ((x << np.uint64(17)) & np.uint64(0x71D67FFFEDA60000))
    x = x ^ ((x << np.uint64(37)) & np.uint64(0xFFF7EEE000000000))
    return x ^ (x >> np.uint64(43))


def _init_genrand64(seed: int) -> np.ndarray:
    mt = [0] * _NN
    mt[0] = seed & 0xFFFFFFFFFFFFFFFF
    for i in range(1, _NN):
        prev = mt[i - 1]
        mt[i] = (6364136223846793005 * (prev ^ (prev >> 62)) + i) & 0xFFFFFFFFFFFFFFFF
    return np.array(mt, dtype=np.uint64)


def _run_counts(keys: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """For a sorted key vector: the 1-based position of each element within its run of
    equal keys (Stata's ``cond(r == r[_n-1], w[_n-1] + 1, 1)``) and whether it ends its run."""
    n = keys.shape[0]
    start = np.ones(n, dtype=bool)
    start[1:] = keys[1:] != keys[:-1]
    idx = np.arange(n)
    run_start = np.maximum.accumulate(np.where(start, idx, 0))
    count = idx - run_start + 1
    last = np.ones(n, dtype=bool)
    last[:-1] = start[1:]
    return count, last


class BsampleDraw(NamedTuple):
    """One ``bsample, cluster() idcluster()`` draw.

    ``levels``: the distinct cluster values in the resample's universe, ascending (the
    order ``bsample`` sorts them in).  ``mult``: how many copies of each cluster the
    resample holds (sums to ``len(levels)``).  ``idorder``: for the new cluster ids
    ``1, 2, ...`` that ``idcluster()`` creates, the 0-based index into ``levels`` of the
    cluster each id is a copy of; the ids number the copies by (cluster, copy) ascending, so
    ``idorder == np.repeat(np.arange(len(levels)), mult)``.
    """

    levels: np.ndarray
    mult: np.ndarray
    idorder: np.ndarray

    def expand(self, codes: Sequence[float], mask: Optional[Sequence[bool]] = None) -> Tuple[np.ndarray, np.ndarray]:
        """The resampled rows of data whose cluster variable is ``codes``.

        Returns ``(rows, newid)``: 0-based indices into ``codes`` of the rows of the resample,
        one entry per copy, and the ``idcluster()`` value of each, in the order ``bsample``
        leaves the data in (new id ascending, then the original row order).  Rows outside
        ``mask`` are not resampled.
        """
        codes = np.asarray(codes, dtype=float)
        keep = np.ones(codes.shape[0], dtype=bool) if mask is None else np.asarray(mask, dtype=bool)
        rows_in = np.flatnonzero(keep)
        cidx = np.searchsorted(self.levels, codes[rows_in])
        cidx[np.isnan(codes[rows_in])] = self.levels.shape[0] - 1
        first_id = np.concatenate(([0], np.cumsum(self.mult)[:-1])) + 1
        reps = self.mult[cidx]
        rows = np.repeat(rows_in, reps)
        cl = np.repeat(cidx, reps)
        # copy number of each repeated row: 0 .. mult - 1
        offs = np.arange(rows.shape[0]) - np.repeat(np.cumsum(reps) - reps, reps)
        newid = first_id[cl] + offs
        order = np.lexsort((rows, newid))
        return rows[order], newid[order].astype(float)


class StataRNG:
    """Stata's ``mt64`` stream.

    ``StataRNG(seed)`` is the stream after ``set seed seed``; ``StataRNG()`` is a fresh
    Stata session's stream: not yet initialised (its ``c(rngstate)`` has all-zero words),
    and seeded with 123456789 by its first draw.

    >>> rng = StataRNG(12345)
    >>> rng.runiform(2)                     # Stata: runiform() twice after set seed 12345
    array([0.35762972, 0.40044262])
    """

    def __init__(self, seed: Optional[int] = None) -> None:
        if seed is None:
            # the reference generator's "not initialised" state (mti = NN + 1)
            self._mt = np.zeros(_NN, dtype=np.uint64)
            self._pos = _NN + 1
            self._block: Optional[np.ndarray] = None
        else:
            self.set_seed(seed)

    # ---- state ---------------------------------------------------------------------------
    def set_seed(self, seed: float) -> None:
        """Reinitialise as ``set seed seed`` does: ``init_genrand64`` of :func:`seed_word`."""
        self._mt = _init_genrand64(seed_word(seed))
        self._pos = _NN
        self._block: Optional[np.ndarray] = None

    def seed(self, seed: int) -> None:
        """Alias of :meth:`set_seed`."""
        self.set_seed(seed)

    def getstate(self) -> Tuple[np.ndarray, int]:
        """The stream's state (a copy of the 312 words and the position), for
        :meth:`setstate`."""
        return self._mt.copy(), int(self._pos)

    def setstate(self, state: Tuple[np.ndarray, int]) -> None:
        """Restore a state returned by :meth:`getstate`."""
        mt, pos = state
        mt = np.array(mt, dtype=np.uint64)
        if mt.shape != (_NN,) or not 0 <= int(pos) <= _NN + 1:
            raise ValueError("not a StataRNG state")
        self._mt = mt
        self._pos = int(pos)
        self._block = _temper(mt.copy()) if self._pos < _NN else None

    def rngstate(self) -> str:
        """Stata's ``c(rngstate)`` string for the current state."""
        return rngstate_string(self.getstate())

    def set_rngstate(self, text: str) -> None:
        """Stata's ``set rngstate text``: restore a ``c(rngstate)`` string."""
        self.setstate(parse_rngstate(text))

    # ---- uniform draws -------------------------------------------------------------------
    def raw(self, n: int) -> np.ndarray:
        """The next ``n`` tempered 64-bit outputs (``genrand64_int64``) as uint64."""
        n = int(n)
        out = np.empty(n, dtype=np.uint64)
        filled = 0
        if n > 0 and self._pos > _NN:
            self.set_seed(DEFAULT_SEED)
        while filled < n:
            if self._pos >= _NN:
                _twist(self._mt)
                self._block = _temper(self._mt.copy())
                self._pos = 0
            take = min(n - filled, _NN - self._pos)
            out[filled : filled + take] = self._block[self._pos : self._pos + take]
            self._pos += take
            filled += take
        return out

    def runiform(self, n: int = 1) -> np.ndarray:
        """The next ``n`` values of ``runiform()`` (Mata ``runiform(1, n)``, ``uniform()``)."""
        x = self.raw(n)
        return ((x >> np.uint64(12)).astype(np.float64) + 0.5) * 2.0**-52

    def uniform(self, n: int = 1) -> np.ndarray:
        """Alias of :meth:`runiform`."""
        return self.runiform(n)

    def rgamma1(self, n: int = 1) -> np.ndarray:
        """The next ``n`` values of ``rgamma(1, 1, 1, 1)``: ``-ln(runiform())``, one uniform each."""
        return -np.log(self.runiform(n))

    # ---- permutations --------------------------------------------------------------------
    def unorder(self, n: int) -> np.ndarray:
        """Mata's ``unorder(n)`` as a 0-based permutation: the ranks of ``n`` fresh uniforms."""
        return np.argsort(self.runiform(n), kind="stable")

    def jumble(self, x: np.ndarray) -> np.ndarray:
        """Mata's ``jumble(x)``: the rows of ``x`` in the order ``unorder(rows(x))`` gives."""
        x = np.asarray(x)
        return x[self.unorder(x.shape[0])]

    # ---- bsample -------------------------------------------------------------------------
    def bsample_cluster(self, codes: Sequence[float], mask: Optional[Sequence[bool]] = None) -> BsampleDraw:
        """``bsample [if mask], cluster(codes) idcluster(newid)``: a resample of the clusters.

        ``codes`` holds the cluster variable on every row; ``mask`` (default: all rows) is the
        ``if`` condition.  The draw depends only on the number ``C`` of clusters among the
        rows in ``mask``, not on the rows' order or the clusters' sizes, and consumes ``2 * C``
        uniforms (``C`` cluster draws, then ``C`` tie-breaking draws).  Without
        ``idcluster()`` the multiplicities and the consumption are the same.

        Raises ``WooldidError`` (r(460)) when there is a single cluster, as ``bsample`` does.
        """
        codes = np.asarray(codes, dtype=float)
        if mask is not None:
            codes = codes[np.asarray(mask, dtype=bool)]
        levels = np.unique(codes)
        n = levels.shape[0]
        if n == 1:
            raise WooldidError("singleton cluster detected", rc=460)
        if n == 0:
            raise WooldidError("no observations", rc=2000)
        mult = self._clust_srswr(n)
        return BsampleDraw(levels, mult, np.repeat(np.arange(n), mult))

    def _clust_srswr(self, n: int) -> np.ndarray:
        # ClustSRSWR on rows 1..n (obsid 1..n): r = int(u*n + 1), w = u, sort r w obsid,
        # w = run counter kept only at the end of each run of r, then the cluster with rank c
        # takes w at sorted position obsid[c] (`replace r = w[obsid]', `replace w = r[clid]')
        r = np.floor(self.runiform(n) * n + 1.0)
        w = self.runiform(n)
        order = np.lexsort((np.arange(n), w, r))
        count, last = _run_counts(r[order])
        w_sorted = np.where(last, count, 0)
        return w_sorted[order].astype(np.int64)

    def bsample_obs(self, n: int, mask: Optional[Sequence[bool]] = None) -> np.ndarray:
        """Plain ``bsample`` on ``n`` rows (``bsample if mask`` with ``mask``).

        Returns how many copies of each row (in the order given) the resample holds.  Row
        ``j`` draws a value ``r_j`` in ``1..N`` and a tie-breaker; of the rows that drew the
        same ``r``, the one with the largest tie-breaker is kept, once per row in the group.
        Without ``mask`` (``bsample`` with no arguments, the fast path) it consumes ``2 * n``
        uniforms.  With ``mask`` (program ``SRSWR``) the rows in ``mask`` are resampled
        among themselves, and it still consumes ``2 * n`` uniforms: both draws run over every
        row in memory, in-sample rows first.
        """
        n = int(n)
        if mask is None:
            keep = np.ones(n, dtype=bool)
        else:
            keep = np.asarray(mask, dtype=bool)
            if keep.shape[0] != n:
                raise ValueError("mask must have n elements")
        rows_in = np.flatnonzero(keep)
        nmax = rows_in.shape[0]
        # `sort touse, stable': in-sample rows first, in their order; the draws fill rows 1.._N
        r = np.floor(self.runiform(n)[:nmax] * nmax + 1.0)
        w = self.runiform(n)[:nmax]
        out = np.zeros(n, dtype=np.int64)
        if nmax == 0:
            return out
        order = np.lexsort((w, r))
        count, last = _run_counts(r[order])
        out[rows_in[order[last]]] = count[last]
        return out


#: the Python session's stream (Stata's session stream); seed it with :func:`set_seed`
SESSION = StataRNG()


def seed_word(seed: float) -> int:
    """The state word ``set seed seed`` initialises the generator with.

    Stata takes any number from -2,147,483,648 to 2,147,483,647, truncates it toward zero
    and keeps its absolute value as a 32-bit integer: ``set seed -1``, ``set seed 1.5`` and
    ``set seed -1.9`` are all ``set seed 1``, and -2,147,483,648, whose absolute value does
    not fit, gives the word 0xFFFFFFFF80000000 (its 32-bit pattern, sign-extended).  Any
    other value, a missing value included, Stata refuses with r(198), and so does this.
    """
    bad = WooldidError(f"'{seed}' found where integer < 2^31 expected", rc=198)
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (numbers.Real, np.integer, np.floating)):
        raise bad
    if isinstance(seed, (numbers.Integral, np.integer)):
        whole = int(seed)
        if not MIN_SEED <= whole <= MAX_SEED:
            raise bad
    else:
        value = float(seed)
        if not (np.isfinite(value) and MIN_SEED <= value <= MAX_SEED):
            raise bad
        whole = int(value)
    word = abs(whole)
    if word > MAX_SEED:
        word = whole & 0xFFFFFFFFFFFFFFFF
    return word


def set_seed(seed: float) -> None:
    """Stata's ``set seed seed``: seed the session stream ``SESSION`` in place.

    ``seed`` is a number from -2,147,483,648 to 2,147,483,647, used as Stata uses it (see
    :func:`seed_word`: a fraction is dropped and the sign ignored); any other value raises
    :class:`WooldidError` with Stata's message and return code 198.  ``rseed()`` is
    stricter, as in Stata: an integer from 0 to 2,147,483,647.  A session that never calls
    this draws as if ``set seed 123456789`` had run, as a fresh Stata session does.
    """
    SESSION.set_seed(seed)


def _rngstate_check(text: str) -> int:
    """The four hex digits that end ``c(rngstate)``: the base-31 polynomial hash of the
    preceding characters in 32-bit unsigned arithmetic, modulo 20009."""
    h = 0
    for ch in text:
        h = (31 * h + ord(ch)) & 0xFFFFFFFF
    return h % 20009


def rngstate_string(state: Tuple[np.ndarray, int]) -> str:
    """Stata's ``c(rngstate)`` for a :meth:`StataRNG.getstate` state: ``XAA``, the 312 words
    (16 hex digits each), ``0001``, the position (8 hex digits) and a check (4 hex digits)."""
    mt, pos = state
    body = "XAA" + "".join("%016x" % int(w) for w in np.asarray(mt, dtype=np.uint64)) + "0001" + "%08x" % int(pos)
    return body + "%04x" % _rngstate_check(body)


def parse_rngstate(text: str) -> Tuple[np.ndarray, int]:
    """The :meth:`StataRNG.getstate` state of a ``c(rngstate)`` string (``set rngstate``);
    raises ``ValueError`` on a string Stata would refuse."""
    text = str(text).strip()
    n = 3 + 16 * _NN + 4 + 8 + 4
    ok = len(text) == n and text.startswith("XAA") and text[3 + 16 * _NN : 7 + 16 * _NN] == "0001"
    if ok:
        try:
            words = [int(text[3 + 16 * k : 19 + 16 * k], 16) for k in range(_NN)]
            pos = int(text[n - 12 : n - 4], 16)
            check = int(text[n - 4 :], 16)
        except ValueError:
            ok = False
    if not ok or check != _rngstate_check(text[: n - 4]) or not 0 <= pos <= _NN + 1:
        raise ValueError("invalid rngstate")
    return np.array(words, dtype=np.uint64), pos


def dirichlet_weights(n_clusters: int, reps: int, rng: Optional[StataRNG] = None) -> np.ndarray:
    """``wooldid_bootdw``: the Bayesian bootstrap's ``C x R`` matrix of Dirichlet masses.

    Draws ``rgamma(1, 1, 1, 1)`` replication by replication (outer) and cluster by cluster
    (inner, clusters ascending), ``C * R`` uniforms in all, and divides each column by its
    sum.  ``rng`` defaults to the session stream.
    """
    rng = SESSION if rng is None else rng
    e = rng.rgamma1(int(n_clusters) * int(reps)).reshape(int(reps), int(n_clusters)).T
    # Mata's colsum adds the rows in order
    total = np.cumsum(e, axis=0)[-1] if e.shape[0] else np.zeros(e.shape[1])
    return e / total


def permutation_draws(onsets: Sequence[float], strata: Optional[Sequence[float]], reps: int,
                      probs: Optional[np.ndarray] = None, levels: Optional[Sequence[float]] = None,
                      rng: Optional[StataRNG] = None) -> np.ndarray:
    """The sampled assignment matrix of ``wooldid_permx`` (``C x reps``; NaN = never treated).

    ``onsets``/``strata``: one entry per cluster, in the cluster map's (stratum, cluster)
    order.  Shuffle (``probs`` None): each replication jumbles the onsets within each stratum,
    strata ascending; a stratum of ``n`` clusters consumes ``n`` uniforms (one for a
    single-cluster stratum).  ``permute(probabilities)`` (``probs`` a ``C x K`` matrix whose
    rows sum to 1, ``levels`` the K onset levels): each replication draws one uniform per
    cluster in order and takes the first level whose cumulative probability, plus 1e-12, is
    at least the draw.  ``rng`` defaults to the session stream.  The exact enumeration
    (``permexact``) draws nothing and is not produced here.
    """
    rng = SESSION if rng is None else rng
    ons = np.asarray(onsets, dtype=float)
    c = ons.shape[0]
    reps = int(reps)
    a = np.full((c, reps), np.nan)
    if probs is not None:
        p = np.asarray(probs, dtype=float)
        lvl = np.asarray(levels, dtype=float)
        cum = np.cumsum(p, axis=1) + 1e-12
        for r in range(reps):
            u = rng.runiform(c)
            hit = u[:, None] <= cum
            first = np.argmax(hit, axis=1)
            found = hit[np.arange(c), first]
            a[found, r] = lvl[first[found]]
        return a
    st = np.zeros(c) if strata is None else np.asarray(strata, dtype=float)
    # uniqrows() order: ascending, a missing stratum last (missing == missing in Mata)
    groups = [np.flatnonzero(np.isnan(st) if np.isnan(s) else st == s) for s in np.unique(st)]
    for r in range(reps):
        v = ons.copy()
        for ix in groups:
            v[ix] = rng.jumble(ons[ix])
        a[:, r] = v
    return a

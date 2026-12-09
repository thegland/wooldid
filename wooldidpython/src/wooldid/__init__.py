"""wooldid: difference-in-differences with staggered treatment onset.

A Python implementation of the Stata command ``wooldid`` by Thomas A. Hegland: the
heterogeneity-robust two-way fixed effects estimator of Wooldridge (2025), with
event studies and pre-trend tests, subgroup effects, continuous treatments, poisson
estimation, and clustered, Ibragimov-Muller, bootstrap and randomization inference.
It takes the Stata syntax and returns the command's stored results under their
``e()`` names::

    from wooldid import wooldid
    res = wooldid("y cohort year onset, att cluster(id) fe(id) esprelength(2) espostlength(3)", data=df)
    print(res.summary())   # the block the Stata command prints
    res.e["N"]             # any stored result, under its Stata name
    res.main               # e(wdidmainresults) as a DataFrame

The options are those of the Stata command, documented in its help file
(``help wooldid``); the package's README covers the Python side and the
differences from Stata.

Public names: :func:`wooldid`; :func:`set_seed`, Stata's ``set seed`` for the draws
of ``randinf()`` and ``bootstrap()``; :class:`WooldidResults` and :class:`EReturn`,
the results; :class:`WooldidError` (its ``rc`` is Stata's return code),
:class:`WooldidNotImplementedError` and :class:`WooldidWarning`.
"""

from ._errors import WooldidError, WooldidNotImplementedError, WooldidWarning
from ._stata_rng import set_seed
from .api import wooldid
from .results import EReturn, WooldidResults

__all__ = [
    "wooldid",
    "set_seed",
    "WooldidResults",
    "EReturn",
    "WooldidError",
    "WooldidNotImplementedError",
    "WooldidWarning",
]

__version__ = "1.4.2"

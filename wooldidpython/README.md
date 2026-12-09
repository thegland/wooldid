# wooldid for Python: Difference-in-Differences with Staggered Treatment Onset

This package implements the Stata command **wooldid**, version 1.4.2, in Python. It takes a
pandas DataFrame and the Stata command's syntax (or the same options as Python keyword
arguments) and returns the command's stored results under their `e()` names. Neither Stata nor
its packages are needed.

wooldid offers a suite of tools for implementing difference-in-differences style analyses with
staggered treatment onset using the two-way fixed effects approach proposed in Wooldridge (2025).
Features include:

- Estimation of multiple types of overall average treatment effects
- Estimation of event study style estimates of treatment effects in particular years relative to treatment using the user's choice of a pooled or fixed reference period
- Estimation of various pre-trend tests: various types of average pre-treatment effects and testing the hypothesis that all pre-treatment relative time period specific effects are zero
- Estimation of subgroup/treatment-arm specific effects, including comparisons of effects across subgroups, tests for homogeneity of treatment effects across subgroups, and subgroup specific pre-trend tests
- Estimation of the average marginal treatment effect of a continuous treatment variable (experimental)
- Production of event study plots, histograms of treatment effects by cohorts, and plots of treatment effects across the distribution of a continuous treatment variable
- Inference using clustered standard errors, using Ibragimov and Muller (2010) style cluster-robust inference, using randomization inference over the assignment of treatment onset for settings with few treated clusters, and using cluster bootstrap inference (resampling or Bayesian)
- Roth (2022) pre-trend power diagnostics and a table of cohort-period (i-t) level effects (iteffects)
- Estimation of treatment effect elasticities and of treatment effects using poisson estimation

The options, the estimator and the output are documented in the Stata command's
[README](../README.md), [help file](../wooldidinstall/wooldid.sthlp) and
[usage guide](../wooldidinstall/wooldid_agent_guide.md). This file covers what is specific to
Python.

## Author Information and Contact

*Author:* Thomas A. Hegland, [thomashegland.com](https://thomashegland.com)

*Citation:* Thomas A. Hegland, 2023. "WOOLDID: Stata module to estimate Difference-in-Differences
Treatment Effects with Staggered Treatment Onset Using Heterogeneity-Robust Two-Way Fixed Effects
Regressions," Statistical Software Components S459238, Boston College Department of Economics,
revised 06 Oct 2023. https://ideas.repec.org/c/boc/bocode/s459238.html

*Disclaimer:* This document reflects only the views of the author and does not necessarily
represent the views of the United States federal government or any of its departments or
agencies. The program with which this file is associated is the work of the author and does not
come with any endorsement by or warranty from the United States government.

*License:* [MIT](LICENSE.txt)

## How to Install

```sh
pip install "git+https://github.com/thegland/wooldid.git#subdirectory=wooldidpython"
```

For figures, add the `plots` extra (matplotlib):

```sh
pip install "wooldid[plots] @ git+https://github.com/thegland/wooldid.git#subdirectory=wooldidpython"
```

From a clone of the repository: `pip install ./wooldidpython` (or `pip install "./wooldidpython[plots]"`).
The package needs Python 3.9 or later, NumPy, SciPy and pandas (versions in
[pyproject.toml](pyproject.toml)).

## Quick Start

This example constructs a panel of 60 units over 2011–2018. Treatment starts in 2014, in 2016,
or never. The cohort variable groups units by treatment onset; individual unit fixed effects
are included separately through `fe(id)`.

```python
import numpy as np
import pandas as pd
from wooldid import wooldid

rng = np.random.default_rng(11)
df = pd.DataFrame({
    "id": np.repeat(np.arange(1, 61), 8),
    "year": np.tile(np.arange(2011, 2019), 60),
})
df["onset"] = np.repeat(rng.choice([2014, 2016, np.nan], size=60), 8)
df["cohort"] = df.groupby("onset", dropna=False).ngroup() + 1
effect = np.where(
    df["year"] >= df["onset"],
    1 + 0.25 * (df["year"] - df["onset"]),
    0.0,
)
df["y"] = (
    np.repeat(rng.normal(size=60), 8)
    + 0.1 * (df["year"] - 2011)
    + effect
    + rng.normal(scale=0.5, size=len(df))
)

res = wooldid(
    "y cohort year onset, att cluster(id) fe(id) "
    "esprelength(2) espostlength(3)",
    data=df,
)
print(res.summary())
```

`res.summary()` is the block the Stata command prints. `res.e` holds every stored result under
its `e()` name, and `res.main` is `e(wdidmainresults)` as a DataFrame.

## Short Guide to Syntax

```text
wooldid y i t ttre [if] [aw/pw=weights], options
```

- y is the outcome variable
- i identifies cohorts, which should contain multiple observations per cohort-period (minimally, cohorts should group units by period of treatment onset)
- t is the time variable
- ttre is a variable containing cohort-specific dates of treatment onset; missing indicates never-treated cohorts

The cohort variable i must consist only of integers greater than 0, and t of non-negative
integers.

Pass the command as a string, with or without the leading `wooldid`, together with `data=`; or
give the variables and options as keyword arguments under the options' full names. These three
calls are the same:

```python
cmd = wooldid(
    "y cohort year onset if year >= 2012, att cluster(id) fe(id)", data=df,
)
kw = wooldid(
    data=df, y="y", i="cohort", t="year", ttre="onset",
    subset="year >= 2012", att=True, cluster="id", fe="id",
)
mixed = wooldid(
    "y cohort year onset", data=df,
    subset=df["year"] >= 2012, att=True, cluster="id", fe="id",
)
print(cmd.nobs, kw.nobs, mixed.nobs)
```

| In the command | As keyword arguments |
| --- | --- |
| `att`, `esfixedbaseperiod` | `att=True`, `esfixedbaseperiod=True` |
| `esprelength(2)`, `level(90)` | `esprelength=2`, `level=90` |
| `cluster(state year)`, `controls(x1 i.region)` | `cluster=["state", "year"]`, `controls="x1 i.region"` |
| `pretrendtest(80 90)` | `pretrendtest=[80, 90]` |
| `woolcontrols(x1 x2, noabsorb)`, `saveplots(fig, replace)` | `woolcontrols="x1 x2, noabsorb"`, `saveplots="fig, replace"` |
| `if year >= 2012` | `subset="year >= 2012"`, or a Boolean Series (aligned on the index) or array |
| `[pw=w]`, `[aw=w]` | `weights="w", weight_type="pweight"` or `"aweight"` (the default) |

A command string is read as Stata reads it, abbreviations of options and variables included.

### Selected Options by Purpose

#### Choice of Estimand(s):
- att - average treatment effect within the treated group
- att_i - simple average of all cohort-specific treatment effects
- att_it - simple average of all cohort-period-specific treatment effects
- att_itime - simple average of all cohort-specific treatment effects, where cohort-specific treatment effects are simple averages of each cohort's cohort-period-specific treatment effects

#### Standard Errors and Inference:
- cluster(_varlist_) - specify the clustering variable(s)
- impvalues - implement Ibragimov and Muller-style inference
- randinf(_shuffle|probabilities_) - randomization inference: re-randomizes which clusters carry which treatment-onset dates (shuffle or user-supplied probabilities, sampled or exact enumeration, optional strata), re-estimates under each counterfactual assignment, and compares the observed estimate to the resulting null distribution (reps(), riexact, ristrata(), riprobs(), ritstat, riside(), riabs, risave())
- bootstrap(_mode_) - bootstrap standard errors, replacing the reported inference (standard errors, t or z statistics, p-values, confidence intervals, joint tests, and subgroup contrasts) with bootstrap quantities: bootstrap(standard) resamples clusters with replacement, bootstrap(bayes) reweights them with cluster-level Dirichlet draws; also uses reps(), level(), and rseed()

#### Event Study:
- esfixedbaseperiod - specifies use of a fixed reference period, rather than a pooled one
- esprelength(_int>=0_) - number of pre-treatment coefficients
- espostlength(_int>=0_) - number of post-treatment coefficients
- pretrendtest(_powerlevels_) - pre-trend testing suite, including Roth (2022)-inspired pre-trend power diagnostics. Presents: the slope of the line fit through the pre-treatment period-specific event horizon coefficients, the joint test of the hypothesis that all pre-treatment coefficients are zero, the probability that at least one pre-treatment coefficient would be statistically significant (at the 5% level) in the absence of a pre-trend, the minimum detectable trend (mdt) that causes a given pre-trend test to reject, the biases in the main treatment effect implied by those smallest detectable pre-trends, the Bayes factors and likelihood ratios associated with those mdts, and simulated event studies given those mdts in the absence of treatment effects. Requires esfixedbaseperiod.
- makeplots - produce event study plots
- noplotnote - disables display of plot footnote specifying CI type
- esrelativeto(_-int_) - choice of reference period if a fixed period is being used; default: period immediately prior to treatment
- oostreatedcontrols(_int>=0_) - determines how cohorts treated after the end of the sample are handled

#### Subgroup Effects:
- subgroups(_variable_) - variable whose levels specify subgroups for which estimates are to be produced

#### Controls and Fixed Effects:
- controls(_fv varlist_) - specify control variables
- fe(_fv varlist_) - specify additional fixed effects
- timetrends - include cohort-specific time trends, and make adjustments to estimation process and identification checks to accommodate these trends
- woolcontrols(_varlist_[, noabsorb]) - implements the specified controls following Wooldridge (2025): for each control x specified, includes cohort i X x interaction terms, period t X x interaction terms, and interactions between the indicators for all non-reference-period cohort-period cells and a version of x that has been de-meaned within i-t cells; if suboption noabsorb is specified, all are placed in the main regression statement. Requires coarse cohorts (many observations per cohort-period)

#### Supporting Features:
- poisson - switch to poisson estimation
- histogramcohorteffects - present histograms of cohort-specific effects
- summarystats - produce summary statistics on the outcome variable and any included continuous treatment variables
- saveplots(_prefix_[, replace]) - save all graphs produced to files with a specified prefix; replace overwrites graphs on disk when saving graph files

#### Continuous Treatments:
- contreat(_variable_) - specifies the continuous treatment variable
- contreatelasticity - report continuous treatment effects as semi-elasticities in the dose (dyex) rather than as marginal effects (dydx)
- lattice(), contreatpoly(), and latticeignoreweights - tools for enabling the continuous treatment variable to affect the outcome variable within cohort-periods using a flexible, stepwise function (see help file for details)
- contreatcontrols(_untreatedZero OR one or more of: basic, byTreated, byTtre, byCohort, byTime_) - specifies what controls for the effect of the continuous treatment outside treated cohort-periods are included; akin to specifying the fixed effects to be included in the binary treatment case
- contreatwithin - enables estimation of marginal effect of treatment using only within-treated cohort variation in the continuous treatment variable
- makecfxplots - produce plots showing the effect of treatment across the distribution of the continuous treatment variable
- cfxlattice() - specifies a variable containing the bins in which treatment effects are to be produced for makecfxplots; if not specified, the variable in lattice() will be used
- cfxplottypes(_post, pre, and/or integers specifying relative time periods_) - specifies whether the plots showing the effect of treatment across the distribution of the continuous treatment variable will show post-treatment effects, pre-treatment effects, or effects in specific years relative to treatment

#### Technical Features:
- fastnose - fast exploratory mode: point estimates only (no SEs, CIs, p-values, or joint tests)
- verbose - keep progress reports in `res.messages` and the underlying regression in `res.model`
- iteffects - produce the full table of cohort-period (i-t) level effects, labelled by cohort, period, etc.
- safety() - if set to "off", turns off various safety features that block estimation when wooldid detects a situation where it may yield unreliable results
- Other features documented in the help file.

Replay is `res.summary()`. `rseed()` seeds a run, and `from wooldid import set_seed` is Stata's
`set seed`; the port reproduces Stata's default random-number generator, so a seed gives the
bootstrap and randomization-inference draws Stata gives.

### Examples

```python
boot = wooldid(
    "y cohort year onset, att cluster(id) fe(id) "
    "bootstrap(standard) reps(49) rseed(12345)",
    data=df,
)
print(boot.main)
print(boot.e["boot_completed"], boot.e["boot_failed"])
```

Randomization-inference intervals are shift intervals, the duals of the p-values; with fewer than
39 completed draws at level 95 (19 under `riabs`) their endpoints are missing.

```python
ri = wooldid(
    data=df, y="y", i="cohort", t="year", ttre="onset",
    att=True, cluster="id", fe="id",
    randinf="shuffle", reps=49, rseed=12345,
)
print(ri.main)
```

`pretrendtest()` has the Stata command's requirements (the help file lists them). Besides the
printed tables it stores, for each estimand type, `e(roth_power_att)` (the minimum detectable
trends and the biases they leave after the pre-test is passed), `e(roth_ubias_att)` (the
unconditional biases), `e(roth_evid_att)` (likelihood ratios and Bayes factors) and
`e(roth_path_att)` (the expected event study after pre-testing).

```python
pretrends = wooldid(
    "y cohort year onset, att cluster(id) fe(id) "
    "esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80 90)",
    data=df,
)
print(pretrends.e["roth_power_att"])
print(pretrends.e["roth_evid_att"])
```

The help file's Examples section has more specifications; the estimation approach is described in
the Stata command's [README](../README.md#description-of-estimation-approach) and help file.

## Working with Results

| Python | Contents |
| --- | --- |
| `res.summary()` | The printed results, followed by the run's cautions and notes |
| `res.e["name"]` | Any stored result: scalars as floats, macros as strings, matrices as labelled DataFrames |
| `res.main`, `res.event_study("att")`, `res.subgroup(1)` | `e(wdidmainresults)`, its event-study rows, a subgroup's table |
| `res.table`, `res.tidy()` | The main table with each subgroup's below it, or every estimate in long form |
| `res.params`, `res.cov`, `res.bse` | `e(b)`, `e(V)`, and the square roots of the diagonal of `e(V)` |
| `res.nobs`, `res.df_resid`, `res.sample` | `e(N)`, `e(df_r)`, and `e(sample)` as a Boolean array in row order |
| `res.messages`, `res.figures`, `res.model` | Cautions and notes; figures; the underlying regression under `verbose` |

```python
print(res.event_study("att")[["estimate", "lb95", "ub95"]])
print(res.tidy().head())
```

Table columns are named as in Stata (`estimate`, `se`, `t`, `p`, `lb95`, `ub95`, `relyr` at
level 95, with `_ana` and `_ri` variants under `randinf()`).

**Data.** `data` is a pandas DataFrame, one row per observation, whose columns are the variables:
numeric or Boolean where Stata needs a numeric variable (text and datetime columns are refused).
`NaN` and `pd.NA` are missing values, so a missing onset marks a never-treated cohort. Read a
Stata dataset with `pd.read_stata(path, convert_categoricals=False, convert_dates=False)` to keep
its stored values. Weights name a column: as in Stata, an expression such as `[aw=w*2]` is
refused.

**Errors and cautions.** An error raises `WooldidError` with Stata's message and return code
(`.rc`); its `.messages` holds what the run issued before it. Cautions are issued as
`WooldidWarning` during the run and kept, with the run's notes, in `res.messages`.

**Figures.** With matplotlib installed, `makeplots`, `makecfxplots` and `histogramcohorteffects`
store matplotlib figures in `res.figures` under Stata's graph names (`att_fullmodel`, and
`att_pretest` for the pre-test figure of `pretrendtest()`), and `saveplots()` writes them as PNG
files, with the plotted data as `.dta` files. `wooldid.plots` draws them again from any results:

```python
from wooldid.plots import plot_event_study

figure = plot_event_study(res, estimand="att")
figure.savefig("event_study.png", dpi=150, bbox_inches="tight")
```

`plot_pretest`, `plot_cfx`, `plot_histogram` and `plot_all` draw the other figures;
`event_study_data`, `pretest_data` and `cfx_data` return the plotted data.

## Checking against Stata

The port was checked against Stata wooldid 1.4.2. In 76 test configurations, with Stata's random
draws replayed exactly, and in a separate comparison of 622 configurations, every stored result
agrees with Stata's within a relative 1e-6 (for entries near zero, 1e-9 of the result's scale) and
every refusal has Stata's message and return code, apart from the differences listed below.
Printed results and messages were compared with Stata's line by line in live runs.

## Differences from Stata

- `e(histogramestimates)` names its rows `<cohort>.<cohort variable>`; Stata names them after temporary variables of its `margins` call.
- The analytic simultaneous band (`simultaneousbands` without `bootstrap()`) simulates its critical value with numpy's generator, not Stata's `rnormal()` and `rchi2()`, so the critical value and the band's endpoints differ within simulation error.
- Figures are drawn with matplotlib and saved as PNG, not `.gph`; a DataFrame carries no value labels, so `cfxlattice()` bins are labelled by value (`plot_cfx` takes `value_labels=`).
- `verbose` prints nothing during the run (no regression command; its progress reports go to `res.messages`), and `res.model` names the coefficients with the port's own names (`_i`, `_t`) where Stata's `___wooldidfullmodel` uses temporary variable names. Two of Stata's `verbose` lines have no counterpart: the one giving the temporary variable names of its collinearity listing, and the one on evaluating `margins` on one row per cell.
- When `bootsave()` cannot write its file, the port gives wooldid's caution but not the file error Stata itself prints (`file ... could not be opened`).
- Stata's `reghdfe` gives different results for an outcome of order 1e-13 than for the same outcome rescaled; the port does not. Rescale such outcomes before estimating in Stata.
- A quantity that is zero in exact arithmetic (a variance, an exact fit's residual sum of squares) can be an exact zero in one program and rounding residue (around 1e-31) in the other, or different residue in each; statistics formed from it, and which caution fires, can then differ.
- A bootstrap or randomization-inference replication whose covariance sits at Stata's `ereturn post` screen can fail in one program and complete in the other; the replication counts and the statistics built from them then differ.
- Where Stata approximates (some `margins` Jacobians; `reghdfe` with absorbed slopes, as in `fe(i#c.t)`, or on a nearly exact fit) the port computes exactly, so variances can differ by up to about 2e-4 relative; `e(F)` can differ where the regression's covariance is nearly singular.
- Effects are computed over the observations without Stata's cell collapse: `nofastcollapse` changes nothing, and `e(wdid_fcol)`, `e(wdid_fcskip)` and `e(wdid_fcncell)` are not posted.
- `res.summary()` prints the run's cautions and notes after the tables; Stata prints them as they arise, before its results.
- An `if` condition comparing a string variable with a quoted string that contains a blank (`if lab == "c 1"`) runs here; Stata refuses it with r(109).
- `update` is not available (r(198)); update the package with pip.

## Citations

Correia, Sergio. reghdfe: Stata module for linear and instrumental-variable/gmm regression absorbing multiple levels of fixed effects. Statistical Software Components s457874, 2017. Boston College Department of Economics. https://ideas.repec.org/c/boc/bocode/s457874.html

Ibragimov, Rustam and Muller, Ulrich K. t-Statistic Based Correlation and Heterogeneity Robust Inference. Journal of Business & Economic Statistics, 2010.

Roth, Jonathan. Pretest with Caution: Event-Study Estimates after Testing for Parallel Trends. American Economic Review: Insights, 2022.

Wooldridge, Jeffrey M. Two-Way Fixed Effects, the Two-Way Mundlak Regression, and Difference-in-differences Estimators. Empirical Economics, 2025.

# wooldid for Python: Difference-in-Differences with Staggered Treatment Onset

This package implements the Stata command **wooldid** in Python. It takes a
pandas DataFrame and the Stata command's syntax (or the same options as Python keyword
arguments) and returns the command's stored results under their `e()` names. 
Note that this Python implementation was 100% produced using AI and has been less 
extensively tested than the Stata version, though the package does appear to produce 
results that match those from the Stata version across a wide array of cases. 

The options, the estimator and the output are documented in the Stata command's
[README](../README.md), [help file](../wooldidinstall/wooldid.sthlp) and
[usage guide](../wooldidinstall/wooldid_agent_guide.md). This file covers what is specific to
the Python build.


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

An `if` condition (or a `subset=` string) is a Stata expression over the columns. It knows
`_n`, `_N` and these functions; any other function, a subscript (`x[_n-1]`) and a date literal
(`td(1jan2020)`; write `mdy(1, 1, 2020)`) are refused.

| Kind | Functions |
| --- | --- |
| Logic and missing values | `cond`, `inlist`, `inrange`, `missing`, `mi` |
| Numbers | `abs`, `ceil`, `exp`, `float`, `floor`, `int`, `invlogit`, `invnormal`, `ln`, `log`, `log10`, `logit`, `max`, `min`, `mod`, `normal`, `round`, `sign`, `sqrt`, `trunc` |
| Text | `itrim`, `length`, `lower`, `ltrim`, `real`, `regexm`, `rtrim`, `string`, `stritrim`, `strlen`, `strlower`, `strltrim`, `strofreal`, `strpos`, `strrtrim`, `strtrim`, `strupper`, `subinstr`, `substr`, `trim`, `upper`, `word`, `wordcount`, and `ustrlen`, `ustrlower`, `ustrpos`, `ustrregexm`, `ustrtrim`, `ustrupper`, `usubinstr`, `usubstr` |
| Dates | `day`, `dofh`, `dofm`, `dofq`, `dofw`, `dofy`, `dow`, `doy`, `halfyear`, `hofd`, `mdy`, `mofd`, `month`, `qofd`, `quarter`, `week`, `wofd`, `year`, `yh`, `ym`, `yofd`, `yq`, `yw` |

The date functions take Stata's numeric dates (a daily date counts days from 1 January 1960).
`string()` and `strofreal()` take the default format, most `%w.df` and `%w.de` formats up to
width 22 and `%w.dg` formats up to width 21, and give `""` for an empty or blank format, as in
Stata; the others (such as `%9.3g`, `%30.2f` or `%9.2gc`) are refused. As in Stata, `strlen()`, `length()`,
`substr()` and `strpos()` count bytes and `lower()`, `upper()`, `strlower()` and `strupper()`
convert ASCII letters only, while the `u` functions count characters and convert every letter.
`regexm()` and `ustrregexm()` read a pattern with Python's `re` module; a class inside brackets,
such as `[[:digit:]]`, matches what it matches in Stata. `real()` reads `.a` to `.z` as the plain
missing value.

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
- bootstrap(_mode_) - use bootstrap inference for coefficients, subgroup contrasts and joint tests. `bootstrap(standard)` resamples clusters with replacement and `bootstrap(bayes)` uses cluster-level Dirichlet weights. Related options include `reps()`, `level()` and `rseed()`.
- bootcitype(_percentile|bc|bca|wald_) - choose the intervals and p-values for coefficients and pairwise subgroup contrasts. The default is `percentile`. The joint test of subgroup equality always uses recentered draws, so the pairwise and joint p-values can differ even with two subgroups.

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
- controls(_fv varlist_) - specify control variables. If the regression omits a standalone numeric control, wooldid names it in a `WooldidWarning` and continues estimation, even with `safety(on)`. If the omission is unexpected, check for collinearity and consider centering the control. The check skips factor terms, explicit omissions, repeated names and variables also used in interactions, `fe()`, `contreat()` or `woolcontrols()`. The omission alone does not cause a bootstrap, jackknife or randomization fit to fail. If it occurs only during resampling, wooldid issues one caution naming the controls omitted in the first affected fit.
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
its stored values. Weights name a column: an expression such as `[aw=w*2]` is refused.

A DataFrame has one missing value. Stata's extended missing values (`.a` to `.z`) arrive as
`NaN` when a dataset is read, and the codes `.a` to `.z` are refused in a condition
(`real(".a")` is `.` here and `.a` in Stata).

Column names can be longer than Stata's 32 characters. A column whose name Stata could not hold
(a character other than letters, digits and underscores, or a leading digit) can be the outcome or
the onset, or be named in `cluster()` or `subgroups()`, unless the name has a blank (or, in an
option, a comma). A quote in such a name, or a comma in the outcome's or the onset's, works only
by keyword, and with `saveplots()` and `makeplots` a `subgroups()` name that cannot be part of a
file name (with `/`, `\`, `:`, `*`, `?`, `"`, `<`, `>` or `|`) is refused. In those four places
a column of exactly the name given comes first, even where Stata would read the text as a range
or a pattern (`cluster(a-b)` beside a column named `a-b`). Elsewhere such a name is refused, and
so is a wildcard or range that would take it, but text that Stata reads as notation (`i.g`,
`c.x#c.z`, `x1-x3`) is read as notation first, whatever the columns. In a command string a blank
separates names, as in Stata: `controls(log wage)` names `log` and `wage`.
A weight or an `if` condition that is exactly a column's name is that column when Stata could
hold the name, and also when the text does not read as an expression on the data: it does not
parse, or it names a variable or a function that is not there (`subset="in sample"`,
`weights="my w"`). Such a name works only by keyword when it has a parenthesis or a quote. Text
that can be evaluated is the expression: `subset="x-1"` is `x` minus 1 even beside a column named
`x-1`. In a condition `_n` and `_N` are always the row number and the row count, and as a weight
they are refused. Integers
beyond 2^53, which a floating-point number cannot hold exactly, are grouped exactly where they
only group rows (`cluster()`, the factor terms of `fe()`, `ristrata()`) and are refused where
their values are used, shown or saved. Complex columns are refused. A column the command does not
use matters only as in Stata, where it can make an abbreviation ambiguous, unless Stata could not
hold its name: a wildcard or range that would take it is refused, and so can be a keyword value
equal to its name when the name has a blank or a comma. The DataFrame is never modified.

**Errors and cautions.** An error raises `WooldidError` with Stata's message and return code
(`.rc`); its `.messages` holds what the run issued before it. Cautions are issued as
`WooldidWarning` during the run and kept, with the run's notes, in `res.messages`. The cautions
and notes that Stata prints with its results (on failed replications, for example) are in
`res.summary()` only.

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

**Broad comparisons used Stata wooldid 1.4.3.** Python matched all 76 configurations
that replayed Stata's random draws. A separate comparison of 622 configurations found
541 numerical matches, 73 matching refusals (message and return code) and 8 known
differences. The tolerance for stored results was 1e-6 relative, or 1e-9 of the
result's scale for entries near zero. The review also compared printed output line
by line and ran 2,028 additional checks on fresh data.

**Comparisons with Stata wooldid 2.0 covered specific changes.** Both programs evaluate
an `if` condition once per run, including when resampling. Direct comparisons covered
this behaviour and eight configurations of the continuous treatment controls.
The results agreed in those eight configurations. On 21 additional designs, the
absorbed degrees of freedom (`df_a`) agreed in every case.

Stata wooldid 2.0 standardises the dose within groups for the `byTreated`, `byTtre`,
`byCohort` and `byTime` controls in `contreatcontrols()`. Under `poisson` it also
standardises the absorbed `woolcontrols()` slopes after the first. Python solves
for these terms using the original variables and counts absorbed degrees of freedom
using the standardised columns.

Both programs also check `fe()` syntax and warn if the regression omits a
standalone numeric control. Both check the scale and identification of dose
terms using their own regression fits. Differences in which dose terms the
programs retain can affect whether a fit passes or which replications contribute
to inference. The next section describes these cases.

## Differences from Stata

- `e(histogramestimates)` names its rows `<cohort>.<cohort variable>`; Stata names them after temporary variables of its `margins` call.
- The analytic simultaneous band (`simultaneousbands` without `bootstrap()`) simulates its critical value with numpy's generator, not Stata's `rnormal()` and `rchi2()`, so the critical value and the band's endpoints differ within simulation error.
- Figures are drawn with matplotlib and saved as PNG, not `.gph`; a DataFrame carries no value labels, so `cfxlattice()` bins are labelled by value (`plot_cfx` takes `value_labels=`).
- `verbose` prints nothing during the run (no regression command; its progress reports go to `res.messages`), and `res.model` names the coefficients with the port's own names (`_i`, `_t`) where Stata's `___wooldidfullmodel` uses temporary variable names. Two of Stata's `verbose` lines have no counterpart: the one giving the temporary variable names of its collinearity listing, and the one on evaluating `margins` on one row per cell.
- When `bootsave()` cannot write its file, the port gives wooldid's caution but not the file error Stata itself prints (`file ... could not be opened`).
- Stata's `reghdfe` gives different results for an outcome of order 1e-13 than for the same outcome rescaled; the port does not. Rescale such outcomes before estimating in Stata.
- A quantity that is zero in exact arithmetic (a variance, an exact fit's residual sum of squares) can be an exact zero in one program and rounding residue (around 1e-31) in the other, or different residue in each; statistics formed from it, and which caution fires, can then differ.
- A covariance that sits at Stata's `ereturn post` screen (coefficients whose variances are zero, or whose correlation is one, in exact arithmetic) can be refused in one program and posted in the other, as rounding decides. A bootstrap or randomization-inference replication then fails in one program and completes in the other, and the replication counts and the statistics built from them differ; in the run itself, one program reports standard errors and the other reports none.
- Stata also reports no standard errors (its caution of a degenerate variance-covariance matrix) when rounding leaves the two triangles of `reghdfe`'s clustered covariance unequal beyond about 1e-8, which happens on ill-conditioned designs such as `lattice()` with `contreatpoly(3)`, or two nearly identical controls. The port reports the standard errors.
- Where Stata approximates (some `margins` Jacobians; `reghdfe` with absorbed slopes, as in `fe(i#c.t)` or `woolcontrols()`, or on a nearly exact fit) the port computes exactly, so variances can differ by up to about 2e-4 relative, and estimates too where absorbed slopes are nearly collinear; `e(F)` and `e(chi2)` can differ where the regression's covariance is nearly singular.
- With `contreatpoly()` above 1 in a linear model, Stata absorbs the dose controls unless `ccnoabsorb` is given. Stata wooldid 1.4.3 and earlier could solve them inexactly, most often with `lattice()`, and its estimates could then differ from the port's by any amount, with or without a caution. Stata wooldid 2.0 hands `reghdfe` the `byTreated`, `byTtre`, `byCohort` and `byTime` controls on a dose standardised within each group, which `reghdfe` solves accurately; the port solves the absorbed part exactly from the dose as given. What remains is a dose far from zero relative to its spread: the powers of the dose are then nearly collinear, each program drops terms by its own numerical screen, with `ccnoabsorb` too, and the estimates can differ. At ordinary doses the two programs' estimates under `ccnoabsorb` agree.
- With `contreat()` (except under `untreatedZero`, or when `fe()` or `controls()` names the dose), both programs check the fit for treated cohort-period cells that lost a dose term their rows identify and for pooled dose terms the regression kept, and refuse the observed fit with r(322) if either occurs. The observed fit receives a caution under `safety(off)` or `contreatwithin`. A bootstrap, jackknife or randomization refit that fails this check is excluded even under those settings. This problem usually arises when the dose has a large mean relative to its variance within cells. Each program reads its own fit, so one can refuse where the other runs: Stata's regression can keep pooled dose terms that the port's drops, and on such a design Stata refuses and the port runs.
- Both programs caution once about small dose units before the observed fit, even under `safety(off)`. Let M be the maximum absolute dose after sample restrictions and cell drops, and p the degree (default 1). The caution fires when M is positive and M^p is at most 1e-6. The programs leave units unchanged. In tests with very small doses, the Python fit was stable across changes of units, while Stata sometimes retained different dose terms or failed to converge. Stata's separate rank checks can stop the fit with r(322). Under `safety(off)`, even a completed fit can give unreliable AMEs. Consider changing units manually. If you multiply the dose by K > 0, multiply the ordinary AME and its standard error by K to return to the original units.
- The degrees of freedom of those absorbed dose slopes are `reghdfe`'s count on the standardised columns (a slope is counted in each group where its column is not zero), in Stata wooldid 2.0 and in the port alike. Against 1.4.3 the count differs in three cases. A group whose dose takes two values of equal weight has one slope fewer under `contreatpoly(2)` or `contreatpoly(3)`: the square of the dose adds nothing there, and 1.4.3 counted it (standard errors that were too large, by 2% and by 14% in two designs with two rows per group). A dose of very small magnitude no longer leaves slopes uncounted. And where the regression drops rows after the columns are built (singletons, separated observations under `poisson`) and a group keeps only rows with a dose of zero, that group's slopes are counted though they are not identified, which 1.4.3 did not do. The count is not a rank: a group whose dose takes two values of unequal weight is counted in full, as in 1.4.3. The standardization treats a group as flat if its dose is constant or its weighted standard deviation is at most 1e-12 times the largest absolute dose within that group. The separate reference-sample checks retain their own tolerance.
- Under `poisson`, on outcomes that are nearly all zero, the estimation samples can differ. `ppmlhdfe`'s search for separated observations stops by one of two rules or at its iteration limit. Its second rule can drop observations that are not separated. The port drops them only when a further check confirms that they are separated, and otherwise searches on. If that search then reaches the limit, a linear program decides on small problems (at most 20,000 nonzero entries in the regressors and the absorbed terms). On larger ones, and where the program's answer does not pass a check of its own, every observation is kept. The program's solver works to tolerances: a regressor with values a millionth the size of its largest takes no part in the program, and on such data the sample can also depend on the versions of scipy and numpy. The first rule, which can also drop observations that are not separated, is the same in both programs. So is the limit when the second rule has not fired, at which every observation is kept, separated ones too. But the port solves each step exactly, so the two programs can stop at different steps. The number of observations, the count in the caution on excluded observations and the estimates then differ.
- Under `poisson`, `ppmlhdfe` can stop short of convergence at the default `regtol()`, most on sparse data, with differences of up to about 1e-4 that vanish at `regtol(12)`.
- `makecfxplotsbysg` completes when a subgroup has no treated observations at one of the plotted relative periods, with empty matrices for it; Stata stops with r(461).
- Effects are computed over the observations without Stata's cell collapse: `nofastcollapse` changes nothing, and `e(wdid_fcol)`, `e(wdid_fcskip)` and `e(wdid_fcncell)` are not posted.
- `res.summary()` prints the run's cautions and notes after the tables; Stata prints them as they arise, before its results.
- Malformed input can be refused under another text, and sometimes another return code, than Stata's (an invalid `if` expression or weight, a path in `saveplots()`), and some spellings are read differently: `cluster((id))` is refused here and runs in Stata, a quoted name in the variable list (`wooldid "y" ...`) runs here and is refused in Stata, and Stata accepts the uncommon factor prefix in `fe(ib(1)i.g#c.z)` while the port refuses it.
- In `regexm()` and `ustrregexm()` some patterns are refused (r(198)) where Stata gives a value: in `ustrregexm()` the classes `[:alpha:]`, `[:alnum:]`, `[:upper:]`, `[:lower:]`, `[:graph:]`, `[:print:]` and `[:word:]`, a set inside a set and the set operations `&&` and `--`; in `regexm()` `[.a.]`, `[=a=]` and `[[:<:]]`; in both a class beside `-` in a set. A few results differ: on text with a line break or another control character (`.`, `^`, `$`, `\s`), for `\w` on combining marks, and for patterns Stata takes as invalid and Python reads (`a{,2}`, `[a-c-e]`). Atomic groups, possessive quantifiers and a flag in mid-pattern depend on the Python version, and a pattern with nested repeats, such as `(a+)+$`, can take very long. `ustrlower()` and `ustrupper()` follow Python's Unicode version, which differs from Stata 19's on letters added to Unicode since version 13.
- An `if` condition is evaluated once, on the data as given, as in Stata wooldid 2.0. Python uses Stata's default single-precision storage for the result. For a numeric flag very close to 1, `if flag == 1` compares the original values before the result is stored. Stata wooldid 1.4.3 and earlier evaluated the typed condition again on each bootstrap resample (`bootstrap(standard)` with estimands other than `att`), so a condition that depends on the row number (`_n`) gave different standard errors there. They also refused a condition with a quoted string that contains a blank, a bracket or brace, or one of `- + * / < > & | ^ , =` (`if lab == "c 1"`), or ignored it when the string was written first.
- A weight written as a product, such as `[aw=w*2]`, is refused. Stata refuses it too unless exactly one variable matches it as a name pattern (`w2`). It then weights the regression by that variable and the rest of the command (the summary statistics, the averaging of the effects) by the product. The same holds for `[aw=_n]` beside a variable that `_n` abbreviates.
- `update` is not available (r(198)); update the package with pip.

## Citations

Correia, Sergio. reghdfe: Stata module for linear and instrumental-variable/gmm regression absorbing multiple levels of fixed effects. Statistical Software Components s457874, 2017. Boston College Department of Economics. https://ideas.repec.org/c/boc/bocode/s457874.html

Ibragimov, Rustam and Muller, Ulrich K. t-Statistic Based Correlation and Heterogeneity Robust Inference. Journal of Business & Economic Statistics, 2010.

Roth, Jonathan. Pretest with Caution: Event-Study Estimates after Testing for Parallel Trends. American Economic Review: Insights, 2022.

Wooldridge, Jeffrey M. Two-way fixed effects, the two-way Mundlak regression, and difference-in-differences estimators. Empirical Economics, 69(5): 2545-2587, 2025. https://doi.org/10.1007/s00181-025-02807-z

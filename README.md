# wooldid: Estimation of Difference-in-Differences Treatment Effects with Staggered Treatment Onset Using Heterogeneity-Robust Two-Way Fixed Effects Regressions

This program offers a suite of tools in Stata for implementing difference-in-differences style analyses with staggered treatment onset using the two-way fixed effects approach proposed in Wooldridge (2025) and the high dimensional fixed effects estimators developed by Correia (2017). Features include:

- Estimation of multiple types of overall average treatment effects
- Estimation of event study style estimates of treatment effects in particular years relative to treatment using the user's choice of a pooled or fixed reference period
- Estimation of various pre-trend tests, including Roth (2022)-inspired pre-trend by test power level diagnostics
- Estimation of subgroup/treatment-arm specific effects, including comparisons of effects across subgroups 
- Estimation of the average marginal treatment effect of a continuous treatment variable  
- Production of event study plots, histograms of treatment effects by cohorts, and plots of treatment effects across the distribution of a continuous treatment variable
- Inference using clustered standard errors, randomization inference, the bootstrap, the Bayesian bootstrap, and Ibragimov and Muller (2010) style cluster-robust inference
- Estimation of treatment effect elasticities and of treatment effects using poisson estimation 

A Python implementation of wooldid is also available in [wooldidpython/](wooldidpython/). See its [README](wooldidpython/README.md) for more information. It should match wooldid's Stata output in almost all cases, but is less extensively tested than the Stata version of the program.

<ins>Summary of Changes Since First Release:</ins> wooldid version 2.0 introduces bootstrap inference, randomization inference, simultaneous band estimation for event study plots, an improved pre-trend testing suite, automated implementation of Wooldridge (2025)-style controls, and a number of other minor features.  Additionally, program speed has been substantially improved, a number of bugs have been fixed, wooldid's ability to identify multicollinearity problems and other errors has increased, and estimation of heteroskedasticity robust SEs is now the wooldid default.


&nbsp;

### Author Information and Contact

*Author:* Thomas A. Hegland, thomashegland.com

*Citation:* Thomas A. Hegland, 2023. "WOOLDID: Stata module to estimate Difference-in-Differences Treatment Effects with Staggered Treatment Onset Using Heterogeneity-Robust Two-Way Fixed Effects Regressions," Statistical Software Components S459238, Boston College Department of Economics, revised 06 Oct 2023. https://ideas.repec.org/c/boc/bocode/s459238.html
 
*Disclaimer:* This document reflects only the views of the author and does not necessarily represent the views of the United States federal government or any of its departments or agencies. The program with which this file is associated is the work of the author and does not come with any endorsement by or warranty from the United States government.  

&nbsp;

### How to Install
 ```
 ssc install wooldid
```
or
  ```
 net install wooldid, from(https://raw.githubusercontent.com/thegland/wooldid/main/wooldidinstall/) replace
  ```
Note: _wooldid_ requires _reghdfe_, _ftools_, and (for Poisson estimation) _ppmlhdfe_.


For the Python implementation:
```
pip install "git+https://github.com/thegland/wooldid.git#subdirectory=wooldidpython"
```

&nbsp;
    
### Short Guide to Syntax

_For maximal detail on syntax and program features, please refer to wooldid's included Stata help file._

```
wooldid y i t ttre [if] [aw/pw=weights], options
```

- y is the outcome variable
- i identifies cohorts, which should contain multiple observations per cohort-period (minimally, cohorts should group units by period of treatment onset)
- t is the time variable
- ttre is a variable containing cohort-specific dates of treatment onset; missing indicates never-treated cohorts

&nbsp;

#### Selected Options by Purpose:

##### Choice of Estimand(s): 
- att - average treatment effect within the treated group
- att_i - simple average of all cohort-specific treatment effects 
- att_it - simple average of all cohort-period-specific treatment effects
- att_itime - simple average of all cohort-specific treatment effects, where cohort-specific treatment effects are simple averages of each cohort's cohort-period-specific treatment effects  

##### Standard Errors and Inference: 
- cluster(_varlist_) - specify the clustering variable(s)
- impvalues - implement Ibragimov and Muller-style inference
- randinf(_shuffle|probabilities_) - randomization inference: re-randomizes which clusters carry which treatment-onset dates (shuffle or user-supplied probabilities, sampled or exact enumeration, optional strata), re-estimates under each counterfactual assignment, and compares the observed estimate to the resulting null distribution (reps(), riexact, ristrata(), riprobs(), ritstat, riside(), riabs, risave())
- bootstrap(_mode_) - bootstrap standard errors, replacing the reported inference (standard errors, t or z statistics, p-values, confidence intervals, joint tests, and subgroup contrasts) with bootstrap quantities: bootstrap(standard) resamples clusters with replacement, bootstrap(bayes) reweights them with cluster-level Dirichlet draws; also uses reps(), level(), and rseed()

##### Event Study: 
- esfixedbaseperiod - specifies use of a fixed reference period, rather than a pooled one
- esprelength(_int>=0_) - number of pre-treatment coefficients
- espostlength(_int>=0_) - number of post-treatment coefficients
- pretrendtest(_powerlevels_) - reports suite of pre-trend testing results, including Roth (2022)-inspired diagnostics for each requested test power level 
- makeplots - produce event study plots
- esrelativeto(_-int_) - choice of reference period if a fixed period is being used; default: period immediately prior to treatment
- oostreatedcontrols(_int>=0_) - determines how cohorts treated after the end of the sample are handled

##### Subgroup Effects: 
- subgroups(_variable_) - variable whose levels specify subgroups for which estimates are to be produced

##### Controls and Fixed Effects: 
- controls(_fv varlist_) - specify control variables
- fe(_fv varlist_) - specify additional fixed effects
- timetrends - include cohort-specific time trends, and make adjustments to estimation process and identification checks to accommodate these trends
- woolcontrols(_varlist_[, noabsorb]) - implements the specified controls following Wooldridge (2025): for each control x specified, includes cohort i X x interaction terms, period t X x interaction terms, and interactions between the indicators for all non-reference-period cohort-period cells and a version of x that has been de-meaned within i-t cells 

##### Supporting Features: 
- poisson - switch to poisson estimation
- histogramcohorteffects - present histograms of cohort-specific effects
- summarystats - produce summary statistics on the outcome variable and any included continuous treatment variables
- saveplots(_prefix_[, replace]) - save all graphs produced to files with a specified prefix; replace overwrites graphs on disk when saving graph files

##### Continuous Treatments: 
- contreat(_variable_) - specifies the continuous treatment variable
- contreatcontrols(_untreatedZero OR one or more of: basic, byTreated, byTtre, byCohort, byTime_) - specifies what controls for the effect of the continuous treatment outside treated cohort-periods are included; akin to specifying the fixed effects to be included in the binary treatment case
- contreatwithin - enables estimation of marginal effect of treatment using only within-treated cohort variation in the continuous treatment variable; also allows use of cohort-period fixed effects
- contreatelasticity - report continuous treatment effects as semi-elasticities in the dose (dyex) rather than as marginal effects (dydx)
- lattice(), contreatpoly(), and latticeignoreweights - tools for enabling the continuous treatment variable to affect the outcome variable within cohort-periods using a flexible, stepwise function (see help file for details)
- makecfxplots - produce plots showing the effect of treatment across the distribution of the continuous treatment variable
- cfxlattice() - specifies a variable containing the bins in which treatment effects are to be produced for makecfxplots; if not specified, the variable in lattice() will be used
- cfxplottypes(_post, pre, and/or integers specifying relative time periods_) - specifies whether the plots showing the effect of treatment across the distribution of the continuous treatment variable will show post-treatment effects, pre-treatment effects, or effects in specific years relative to treatment

##### Technical Features: 
- fastnose - fast exploratory mode: point estimates only (no SEs, CIs, p-values, or joint tests)
- update - update your local installation of wooldid using the most recent version of wooldid available on GitHub
- verbose - print updates as estimation progresses and save the results from the underlying regression estimated to a model called ___wooldidfullmodel
- iteffects - produce the full table of cohort-period (i-t) level effects, labelled by cohort, period, etc.
- safety() - if set to "off", turns off various safety features that block estimation when wooldid detects a situation where it may yield unreliable results
- Other features documented in the help file.
 

&nbsp;

### Description of Estimation Approach

**wooldid** estimates various types of difference-in-differences treatment effects in the vein of Wooldridge (2025), with extensions to handle continuous treatments and estimation of effects by subgroup or treatment arm.

Broadly speaking, *wooldid* estimates difference-in-differences treatment effects using a two-step procedure. In step 1, *wooldid* estimates the underlying two-way fixed effects regression, which consists of (at baseline) a regression of the outcome variable on cohort fixed effects, time fixed effects, and a set of indicator variables used to flexibly capture the effect of treatment. Each indicator variable is 1 in a specific cohort-period (i-t) cell, and 0 otherwise. The slate of indicator variables spans all cohort-periods for which treatment effects are to be estimated. In step 2, *wooldid* completes a set of calculations using the margins command that convert the large slate of coefficients on the treatment indicator variables from the underlying regression in step 1 into treatment effects of interest. These margins calculations proceed by computing, for all treated observations, the difference between the predicted values from the underlying regression and the counterfactual predicted values that would be observed given each observation was not treated. Various averages of these differences are then presented to obtain user-specified types of average treatment effects. To flesh this out, the underlying regression used is as follows:

Step 1 (Underlying Regression): Y_jt = fe_i + fe_t + sum_over_it_in_Z(beta_it * TreatedFlag_it * Tz_it)

where i indexes cohorts, t indexes time periods, j indexes individual units, and where Z is the set of all (i,t) pairs where i is a treated cohort and t is a treated period for cohort i. In the above regression, Tz_it is a dummy variable that is 1 if, for a given z=(iz,tz) in Z, i==iz and t==tz, TreatedFlag_it is a variable that is 1 if an observation is part of an (i,t) cell in Z and 0 otherwise, fe_i is a cohort fixed effect, fe_t is a time fixed effect, and Y_jt is the outcome variable.

The results from the above step 1 regression are then used in step 2 to produce the final average treatment effects. The exact calculations used depend on the estimand specified by the user, but for an average treatment effect on the treated group (ATT), the margins calculation proceeds by computing fitted values for each treated observation (those where TreatedFlag_it is equal to 1), subtracting the counterfactual fitted values for these observations when they are untreated (obtained by setting TreatedFlag_it to 0), and then taking the average of these differences (applying any sample weights). To target other estimands, such as simple averages of the i-t level treatment effects, averages of cohort-specific treatment effects, or relative-time-period-specific treatment effects, this procedure is modified by either computing the average only over the relevant subsample (e.g., for period-specific effects) or by reweighting the sample (e.g., for averages of cohort effects). 

With respect to inference, there are several approaches available. The default estimates heteroskedasticity-robust standard errors in the underlying regression and then obtains standard errors for the average treatment effects using the delta method. Given these standard errors, p-values are then obtained using a t-distribution of the same degrees of freedom as the residual number of degrees of freedom in the underlying regression model (under *poisson*, a normal distribution is used instead). Inference is also available using analytic clustered standard errors, the bootstrap, the Bayesian bootstrap, and randomization inference. When treatment effects can be estimated independently within clusters, inference via the method of Ibragimov and Muller (2010) is also available, in which case inference is done by t-testing the set of cluster-specific estimates against 0 (possibly changing the requested estimand). Finally, note that to speed estimation of analytic SEs, the delta method calculations are done at the cohort-period (i-t) level, rather than at the observation-level - except in cases where the two methods might be reasonably expected to diverge. This speed-up trick can be disabled using the option *nofastcollapse* if necessary.

This overall approach can be extended to cover many additional use cases with little or no modification. The user can switch from standard regression to poisson regression, or can add controls and fixed effects to the underlying regression, without any essential modification to the margins calculation stage of estimation. Effects specific to particular subgroups may be estimated simply by averaging the individual-level effects for observations within a specified subgroup; *wooldid* can then compare the subgroup-specific effects pairwise and jointly. This can be useful for tests of differences in treatment efficacy across treatment arms and can be used to replicate functionality that interaction terms in a traditional difference-in-differences would have provided. 

In a similar vein, event study style estimates are obtained by averaging effects within the subsample of observations corresponding to particular periods relative to treatment. Effects in periods prior to treatment require adding to Z the (i,t) pairs of treated cohorts that correspond with the relative time period of interest; the regression equation itself remains the same. *wooldid* offers two approaches for this. The default pooled reference period approach is conceptually similar to estimating results like normal, but with the treatment onset date for all treated cohorts pulled earlier in time by just enough periods to estimate all requested relative time period effects: no more (i,t) pairs are added to Z than necessary, the reference period may pool multiple periods for each cohort, and the earliest period reported (the pooled reference period) always has a normalized effect of 0. With a fixed reference period, Z includes all (i,t) pairs for treated cohorts except the pair corresponding with the period immediately prior to treatment (or with some other user-specified period), so the regression is saturated with i-t indicator variables and all treatment effects are estimated relative to that single reference period. 

With greater modification, this approach extends to continuous treatment variables and to treatments that come with an associated measure of treatment intensity or dosage. When cohorts are coarse -- i.e., there are multiple units within each cohort-period cell -- and the continuous treatment variable varies within i-t cells, its effect can be estimated within each treated i-t cell, using a flexible function of it if needed:

Step 1 (Continuous): Y_jt = fe_i + fe_t + sum_over_it_in_Z(beta_it * TreatedFlag_it * Tz_it + TreatedFlag_it * Tz_it * f(Contreat_jt)) + g(f(Contreat_jt))

where Contreat_jt is a continuous treatment variable that potentially varies arbitrarily across observations, f() is a flexible function of Contreat_jt, and g() consists of interactions between various fixed effects-like indicator variables and f(Contreat_jt). Average treatment effects are computed using the same margins calculation as before. The average marginal effect of the continuous treatment variable is computed similarly, but comparing differences in fitted values after modifying Contreat_jt rather than TreatedFlag_it. *wooldid* can also compute average treatment effect estimates at varying points along the distribution of the continuous treatment variable. 

*Comment on Sample Formation, Cohorts Treated Prior to Sample Start:* The estimation sample *wooldid* uses may be more restricted than your overall sample: *wooldid* will drop observations with missing data, observations with 0-valued weights, observations from treated cohorts not observed prior to treatment (or not observed in the user-specified reference year if *esfixedbaseperiod* is specified), and observations from time periods where no untreated (including not yet treated) units are observed. Under continuous treatment designs, treated i-t cells with no variation in the continuous treatment variable are also dropped. With *timetrends*, so are cohorts not observed enough times to estimate a time trend using the pre-treatment data. Additionally, by default, *wooldid* handles cohorts treated after the end of the sample identically to cohorts that have never been treated.

_Note: greater detail on the program's implementation can be found in wooldid's help file, including greater detail on how continuous treatments are handled, tips for working with wooldid output, etc._

&nbsp;

### Citations

Correia, Sergio. reghdfe: Stata module for linear and instrumental-variable/gmm regression absorbing multiple levels of fixed effects. Statistical Software Components s457874, 2017. Boston College Department of Economics. https://ideas.repec.org/c/boc/bocode/s457874.html 

Ibragimov, Rustam and Muller, Ulrich K. t-Statistic Based Correlation and Heterogeneity Robust Inference. Journal of Business & Economic Statistics, 2010. 

Roth, Jonathan. Pretest with Caution: Event-Study Estimates after Testing for Parallel Trends. American Economic Review: Insights, 2022. 

Wooldridge, Jeffrey M. Two-way fixed effects, the two-way Mundlak regression, and difference-in-differences estimators. Empirical Economics, 69(5): 2545-2587, 2025. https://doi.org/10.1007/s00181-025-02807-z


* oracle_poisson_controls.do - poisson, the controls family and timetrends against hand-built
* oracles (plain ppmlhdfe / reghdfe with explicit cell dummies, then lincom; no wooldid code), plus
* one known-truth check.
*
* Design: 300 units, 10 periods, three onset waves of unequal random size plus never-treated, 5% of rows
* missing, a unit-level and a time-varying covariate. Geometry: i = onset cohort, fe(unit),
* cluster(unit). Measured agreement: 8-9 digits on every leg.
*
* Run from test/oracle/:  "<stata>" -e do oracle_poisson_controls.do  -> expect ORACLE_PC_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
do "../../wooldidinstall/wooldid.ado"

cap program drop a4_panel
program define a4_panel
    syntax [, units(integer 300) periods(integer 10) attrit(real 0) shift(integer 0)]
    drop _all
    qui set obs `units'
    gen long id = _n
    gen double u_ = runiform()
    gen double ttre = cond(u_<.25, 4, cond(u_<.45, 6, cond(u_<.6, 8, .))) + `shift'
    gen double coh = cond(ttre<., ttre, 99)
    gen double ai = rnormal(0,.5)
    gen double xb = rnormal() + .4*(ttre<.)
    gen double w = .5 + 1.5*runiform()
    qui expand `periods'
    bys id: gen int t = _n
    gen byte treated = t>=ttre & ttre<.
    gen double x = .5*xb + rnormal()
    if `attrit'>0 qui drop if runiform()<`attrit'
    drop u_
    qui egen long cell = group(coh t) if treated
    qui replace cell = 0 if cell==.
    sort id t
end

* oc_lin wv [xvars]: after an explicit regression with ib0.cell (and i.cell#c.x slopes for each x named),
* leaves scalars o_att o_att_se o_it o_it_se: the weight-share and the equal-cell averages of the cell
* effects, each cell effect = cell coefficient + cell slope(s) x the cell's weighted mean of x.
cap program drop oc_lin
program define oc_lin
    gettoken wv xs : 0
    qui levelsof cell if cell>0 & e(sample), local(cells)
    qui sum `wv' if cell>0 & e(sample)
    local tot = r(sum)
    local nc : word count `cells'
    local L 0
    local L2 0
    foreach c of local cells {
        qui sum `wv' if cell==`c' & e(sample)
        local ws = r(sum)
        local term `c'.cell
        foreach xv of local xs {
            qui sum `xv' [aw=`wv'] if cell==`c' & e(sample)
            local term `term' + `=r(mean)'*`c'.cell#c.`xv'
        }
        local L `L' + (`=`ws'/`tot'')*(`term')
        local L2 `L2' + (1/`nc')*(`term')
    }
    qui lincom `L'
    scalar o_att = r(estimate)
    scalar o_att_se = r(se)
    qui lincom `L2'
    scalar o_it = r(estimate)
    scalar o_it_se = r(se)
end
* oc_chk tag tolb tolse: compare matrix R_ (wooldid's main att and att_it rows) with the oracle scalars
cap program drop oc_chk
program define oc_chk, rclass
    args tag tolb tolse
    local db  = max(abs(R_[rownumb(R_,"main:att"),1] - o_att), abs(R_[rownumb(R_,"main:att_it"),1] - o_it))
    local dse = max(abs(R_[rownumb(R_,"main:att"),2]/o_att_se - 1), abs(R_[rownumb(R_,"main:att_it"),2]/o_it_se - 1))
    local ok = `db' < `tolb' & `dse' < `tolse'
    dis as txt "  `tag': max|db| " %8.1e `db' "  max rel|dse| " %8.1e `dse'
    if !`ok' dis as error "FAIL `tag'"
    return scalar fail = !`ok'
end

local fails 0
timer clear
timer on 1

* ---- P1. poisson, unweighted and pweighted
set seed 44011
a4_panel, attrit(.05)
gen double delta = cond(treated, cond(coh==4,.2,cond(coh==6,.4,.6)) + .03*(t-ttre), 0)
gen double yc = rpoisson(exp(.8 + ai + .05*t + delta))
gen double one = 1
foreach wt in none pw {
    local ww = cond("`wt'"=="pw", "[pw=w]", "")
    local wv = cond("`wt'"=="pw", "w", "one")
    qui wooldid yc coh t ttre `ww', att att_it fe(id) cluster(id) poisson
    mat R_ = e(wdidmainresults)
    qui ppmlhdfe yc ib0.cell `ww', absorb(id t) cluster(id) tol(1e-10)
    oc_lin `wv'
    oc_chk "P1 poisson `wt'" 1e-6 1e-5
    local fails = `fails' + r(fail)
}

* ---- P2-P4. linear outcome with covariate-driven effects
set seed 44021
a4_panel, attrit(.05)
gen double tau = cond(treated, .5 + .1*(t-ttre) + .2*(coh==6) + .6*x + .4*xb, 0)
gen double e = rnormal()
qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n>1
gen double y = ai + .3*t + .8*x + .5*xb*t/10 + tau + e
* P2 controls() is passed straight through
qui wooldid y coh t ttre [pw=w], att att_it fe(id) cluster(id) controls(x c.xb#i.t)
mat R_ = e(wdidmainresults)
qui reghdfe y ib0.cell x c.xb#i.t [pw=w], absorb(coh t id) cluster(id)
oc_lin w
oc_chk "P2 controls()" 1e-8 1e-7
local fails = `fails' + r(fail)
* P3-P4 woolcontrols(x xb) under noabsorb and the default against one explicit regression: each
* control by cohort, by period and by treated cell (the cell slope on the control zeroed off the
* cells), every slope a regressor; each cell's effect read at the cell's weighted mean of the control
foreach v in x xb {
    gen double `v'z = `v'*treated
}
qui reghdfe y ib0.cell i.cell#c.(xz xbz) i.coh#c.(x xb) i.t#c.(x xb) [pw=w], absorb(coh t id) cluster(id)
oc_lin w xz xbz
local k 2
foreach m in ", noabsorb" "" {
    local ++k
    qui wooldid y coh t ttre [pw=w], att att_it fe(id) cluster(id) woolcontrols(x xb`m')
    mat R_ = e(wdidmainresults)
    oc_chk "P`k' woolcontrols(x xb`m')" 1e-8 1e-7
    local fails = `fails' + r(fail)
}

* ---- P6. timetrends: known truth on noise-free data, and the oracle on noisy data
set seed 44051
a4_panel, periods(12) attrit(.05) shift(2)
gen double tau = cond(treated, .5 + .15*(t-ttre) + .2*(coh==8), 0)
gen double trend = cond(coh==6, .10, cond(coh==8, -.08, cond(coh==10, .05, 0)))*t
gen double e = rnormal()
qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n>1
gen double y = ai + .3*t + trend + tau + e
gen double yex = ai + .3*t + trend + tau
qui sum tau [aw=w] if treated
local truth = r(mean)
qui wooldid yex coh t ttre [pw=w], att fe(id) cluster(id) timetrends
mat R_ = e(wdidmainresults)
local d7 = abs(R_[1,1] - `truth')
dis as txt "  P6a timetrends recovers the true att on noise-free data: |b - truth| " %8.1e `d7'
if !(`d7' < 1e-7) {
    dis as error "FAIL P6a timetrends truth"
    local ++fails
}
qui wooldid y coh t ttre [pw=w], att att_it fe(id) cluster(id) timetrends
mat R_ = e(wdidmainresults)
qui reghdfe y ib0.cell [pw=w], absorb(coh t id i.coh#c.t) cluster(id)
oc_lin w
oc_chk "P6b timetrends" 1e-8 1e-3
local fails = `fails' + r(fail)

timer off 1
qui timer list
dis "ORACLE_PC seconds=" %5.0f r(t1)
if `fails' == 0 dis "ORACLE_PC_ALL_PASS"
else dis as error "ORACLE_PC_FAILS=`fails'"
exit, clear

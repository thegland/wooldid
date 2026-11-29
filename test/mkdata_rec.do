* mkdata_rec.do - builds data/dta_rec.dta, the RECOMMENDED-DESIGN fixture of the regression battery.
* Run from test/. It writes that one file and touches no other dataset (mkdata.do rebuilds the older
* fixtures and would invalidate their baselines).
*
* Design: 150 units in 30 states, 8 periods; treatment assigned by unit; onset waves at 4 and 6, half
* the units never treated; effects that grow with exposure and differ by wave and by unit. Variables:
*   id (unit), st (state, units nested), t, ttre (missing = never treated), coh (onset cohort; 99 =
*   never), y (linear outcome), yc (count outcome), w (unit weight), x (time-varying covariate),
*   g (unit-level subgroup 0/1), cg (cohort x subgroup), dose (defined everywhere), y3 (outcome with a
*   dose effect), dose0 (zero outside treated cells), y2 (outcome with a dose0 effect), keep90
*   (1 on a random 90% of rows, for unbalanced runs).
* The recommended command shape is:  wooldid y coh t ttre, cluster(id) fe(id) ...
clear all
set more off
set seed 20261110
set sortseed 20261110
set obs 150
gen long id = _n
gen long st = 1 + mod(id, 30)
gen double u_ = runiform()
sort u_
gen double ttre = cond(_n <= 38, 4, cond(_n <= 75, 6, .))
gen double coh = cond(ttre < ., ttre, 99)
gen double ai = rnormal()
gen double taui = .5*rnormal()
gen double w = .5 + 1.5*runiform()
gen byte g = runiform() < .5
drop u_
expand 8
bysort id: gen int t = _n
gen byte treated = t >= ttre & ttre < .
gen double e = rnormal()
bysort id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
gen double x = rnormal() + .2*t
gen double tau = cond(treated, 1 + .5*(coh == 6) + .3*(t - ttre) + taui + .4*g, 0)
gen double y = ai + .3*t + .5*x + tau + e
gen double yc = floor(exp(.2*y + 1) + 3*runiform())
gen double dose = .5 + 2*runiform()
gen double y3 = y + .3*dose + treated*.5*dose
gen double dose0 = cond(treated, .6 + 2*runiform(), 0)
gen double y2 = y + treated*.5*dose0
gen byte keep90 = runiform() < .9
egen long cg = group(coh g)
drop ai taui e tau treated
sort id t
compress
save "data/dta_rec", replace
dis "MKDATA_REC_DONE"

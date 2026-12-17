* test_numerical_warnings.do - diagnostics without altering the requested model.
* C: an omitted standalone control prompts a caution at every safety setting.
* D: small dose units prompt a caution, including before a dose-term refusal.
* R: check the same rules inside the bootstrap and exact randomization inference.
* Run from test/: "<stata>" -e do test_numerical_warnings.do
* Expect NUMERICAL_WARNINGS_ALL_PASS
clear all
set more off
set graphics off
set linesize 255
do "../wooldidinstall/wooldid.ado"

global NW_FAILS 0
global NW_N 0
prog def nwfail
  di as error `"`0'"'
  global NW_FAILS = $NW_FAILS + 1
end

* Capture the actual output of one command and join wrapped lines.
prog def nwrun
  gettoken colon 0 : 0
  tempfile output
  tempname handle
  qui log using `"`output'"', text replace name(`handle')
  cap noi `0'
  global NW_RC = _rc
  qui log close `handle'
  mata: nwtxt = stritrim(subinstr(subinstr(subinstr(cat(st_local("output")), char(13), ""), char(9), " "), "> ", ""))
  mata: nwtxt = stritrim(invtokens(nwtxt', " "))
end

* nwsee leg rc occurrences "text"
prog def nwsee
  args leg want times msg
  global NW_N = $NW_N + 1
  mata: st_local("hits", strofreal((strlen(nwtxt) - strlen(subinstr(nwtxt, st_local("msg"), ""))) / strlen(st_local("msg"))))
  di "`leg' rc=$NW_RC want=`want' printed=`hits' want=`times'"
  if $NW_RC != `want' | `hits' != `times' nwfail `"`leg' FAIL: unexpected return code or count for `msg'"'
end

* nwcheck leg : expression
prog def nwcheck
  gettoken leg 0 : 0
  gettoken colon 0 : 0
  global NW_N = $NW_N + 1
  cap assert `0'
  if _rc nwfail `"`leg' FAIL: `0'"'
end

local omitted "the regression omitted the following from controls()"
local draw "Caution: a replication omitted the following from controls()"
local advice "If the omission is unexpected, consider centering the affected controls."
local tiny "Caution: the continuous treatment variable d or its powers have very small values in the current units."
local rescale "Consider rescaling d to larger numerical values before estimation."

* C. The shifted and original x span the same model under fe(id). In the
* shifted case ppmlhdfe posts o.xbig and gives the fit without x.
use "data/dta_rec.dta", clear
gen double xbig = x + 10000
gen double trend = (coh == 4)*(t + 2000)
gen double xlin = x + 1e6
gen double yl = .4*yc + 2*x
gen double absorbed = 10000 + id
gen byte nwgroup = 1 + mod(id, 3)
local opts att att_it cluster(id) fe(id) esprelength(1) espostlength(2)
local pp wooldid yc coh t ttre, `opts' poisson
local ols wooldid yl coh t ttre, `opts'
qui `pp'
tempname b0 v0
matrix `b0' = e(b)
matrix `v0' = e(V)
nwrun : `pp' controls(x)
nwsee C1 0 0 "`omitted'"
nwcheck C2 : abs(_b[main_att] - el(`b0',1,1)) > .01
nwrun : `pp' controls(xbig)
nwsee C3 0 1 "Caution: `omitted': xbig."
nwsee C4 0 1 "`advice'"
nwcheck C4b : mreldif(e(b), `b0') < 1e-8 & mreldif(e(V), `v0') < 1e-8
nwrun : `pp' controls(xbig) safety(off)
nwsee C5 0 1 "Caution: `omitted': xbig."
nwsee C6 0 1 "`advice'"
nwcheck C7 : mreldif(e(b), `b0') < 1e-8 & mreldif(e(V), `v0') < 1e-8
nwrun : `pp' controls(trend)
nwsee C8 0 1 "Caution: `omitted': trend."
nwrun : `ols' controls(c.xlin)
nwsee C9 0 1 "Caution: `omitted': xlin."

* Genuine redundancy can produce the same marker. The diagnostic names
* the omitted controls together and leaves the interpretation to the user.
nwrun : `ols' controls(absorbed) safety(on)
nwsee C10 0 1 "Caution: `omitted': absorbed."
nwrun : `ols' controls(xlin absorbed) safety(off)
nwsee C11 0 1 "Caution: `omitted': xlin absorbed."

* With two identical columns, keep the same estimates and covariance as with x alone.
clonevar xcopy = x
qui `ols' controls(x)
matrix `b0' = e(b)
matrix `v0' = e(V)
nwrun : `ols' controls(x xcopy) safety(on)
nwsee C11b 0 1 "Caution: `omitted': xcopy."
nwcheck C11c : mreldif(e(b), `b0') < 1e-8 & mreldif(e(V), `v0') < 1e-8

* The ## form expands to a bare xlin and interactions. Only standalone
* controls qualify. Base levels, explicit omissions and repeats do not.
local k 11
foreach term in "i.nwgroup" "i.nwgroup##c.xlin" "i.nwgroup#c.xlin" "o.xlin" "xlin xlin" "id" {
  local ++k
  nwrun : `ols' controls(`term')
  nwsee C`k' 0 0 "`omitted'"
}

* D. One strictly negative endpoint sets max(abs(x)) to 1. The remaining
* values have absolute magnitude below .99, so using only max(x) would
* incorrectly trigger the warning just above the cutoff.
clear
set seed 8812
qui set obs 100
gen int id = _n
gen int co = cond(id <= 50, 2, 99)
gen int onset = cond(co == 99, ., co)
qui expand 2
bysort id: gen t = _n
gen byte post = (t >= onset)
gen double x = runiform(-.99,.99)
qui replace x = -1 if id == 1 & post
gen double y = 1 + .2*x + .2*t + post*(.5 + .4*x + x^2) + .02*rnormal()
gen double d = x
local opts cluster(id) contreatcontrols(byTime) contreat(d)
local fit wooldid y co t onset, `opts'

nwrun : `fit' contreatpoly(2)
nwsee D1 0 0 "`tiny'"
tempname ame
scalar `ame' = _b[main_ame]
qui replace d = x*.001
nwrun : `fit' contreatpoly(2)
nwsee D2 0 1 "`tiny'"
nwsee D3 0 1 "`rescale'"
nwcheck D4 : d == x*.001 & reldif(_b[main_ame]*.001, `ame') < 1e-6
nwrun : `fit'
nwsee D5 0 0 "`tiny'"
qui replace d = x*.001001
nwrun : `fit' contreatpoly(2)
nwsee D6 0 0 "`tiny'"
qui replace d = x*.01
nwrun : `fit' contreatpoly(3)
nwsee D7 0 1 "`tiny'"
qui replace d = x*1e-6
nwrun : `fit' safety(off)
nwsee D8 0 1 "`tiny'"
nwrun : `fit' contreatpoly(2)
nwsee D9 322 1 "`tiny'"
nwsee D10 322 1 "Error: estimated AMEs are probably wrong"
qui replace d = 0
nwrun : `fit' contreatpoly(2)
nwsee D11 0 0 "`tiny'"

* The three large doses are excluded by if, zero weight and missing y.
preserve
qui replace d = cond(id <= 3, 100, x*.0008)
gen double w = id != 2
qui replace y = . if id == 3
nwrun : wooldid y co t onset if id != 1 [aw=w], `opts' contreatpoly(2)
nwsee D12 0 1 "`tiny'"
restore

* Poisson uses the same scale check. Both diagnostics can fire on one fit.
qui replace d = x*1e-6
gen double yp = 1 + floor(5*runiform())
nwrun : wooldid yp co t onset, `opts' poisson
nwsee D13 0 1 "`tiny'"
gen double zcontrol = 1e7 + runiform()
nwrun : wooldid y co t onset, cluster(id) contreat(d) contreatcontrols(basic) controls(zcontrol)
nwsee D14 0 1 "`tiny'"
nwsee D15 0 1 "Caution: `omitted': zcontrol."

* R. Each caution prints once, even if the control is omitted in the
* observed fit and every draw. contreatwithin also keeps the caution.
qui replace d = x*.0008
local boot bootstrap(standard) reps(4) rseed(19)
nwrun : `fit' contreatpoly(2) `boot'
nwsee R1 0 1 "`tiny'"
nwcheck R2 : e(boot_completed) == 4
nwrun : wooldid y co t onset, cluster(id) controls(zcontrol) safety(on) `boot'
nwsee R3 0 1 "Caution: `omitted': zcontrol."
nwsee R3b 0 0 "`draw'"
nwcheck R4 : e(boot_completed) == 4
qui replace d = x
nwrun : wooldid y co t onset, cluster(id) controls(zcontrol) contreat(d) contreatcontrols(basic) contreatwithin
nwsee R5 0 1 "Caution: `omitted': zcontrol."

* Losing the one outlier makes the shifted control disappear only in
* some bootstrap draws. Keep those draws and report the omission once.
gen double rare = zcontrol
qui replace rare = -1e7 if id == 1 & post
nwrun : wooldid y co t onset, cluster(id) controls(rare) `boot'
nwcheck R6 : e(boot_completed) == 4 & e(boot_failed) == 0
nwsee R7 0 0 "`omitted'"
nwsee R7b 0 1 "`draw': rare."
nwrun : wooldid y co t onset, cluster(id) controls(rare) `boot' safety(off)
nwsee R8 0 0 "`omitted'"
nwsee R8b 0 1 "`draw': rare."
nwcheck R9 : e(boot_completed) == 4
nwrun : wooldid y co t onset, cluster(id) controls(x) `boot'
nwsee R10 0 0 "`draw'"

* In 3 of 12 assignments cohort 4 starts treatment at t=2, so the
* treatment dummy duplicates this control. It is live in the observed fit.
clear
set seed 384213
qui set obs 200
gen long id = _n
gen co = 1 + mod(id,4)
gen onset = cond(co == 1,2,cond(co == 2,3,.))
qui expand 3
bysort id: gen t = _n
gen x = (co == 4 & t == 2)
gen y = rnormal() + x + (t >= onset)
local ri wooldid y co t onset, controls(x) cluster(co) fastnose randinf(shuffle) riexact
nwrun : `ri'
nwsee R11 0 1 "`draw': x."
nwcheck R12 : e(ri_completed) == 12 & e(ri_failed) == 0
nwrun : `ri' safety(off)
nwsee R13 0 1 "`draw': x."
nwcheck R14 : e(ri_completed) == 12 & e(ri_failed) == 0

if $NW_N != 52 nwfail "checks run: $NW_N, want 52"
if $NW_FAILS == 0 di as result "NUMERICAL_WARNINGS_ALL_PASS"
else di as error "NUMERICAL_WARNINGS_FAILS=$NW_FAILS"

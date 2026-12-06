* Certification of the rule that pretrendtest() never reports a joint pre-trend test of a single
* coefficient.
* - P legs: pretrendtest()'s own line "Joint test of pre-treatment relative period coefficients: ..." is not printed for one pre-treatment
*   coefficient, live or on replay, and is printed for two, and for a rank-deficient block of several.
* - L legs: at linesize 80 the rank-deficiency caution wraps its paragraph around "(rank 1 of 5)", never
*   inside it, live and on replay.
* Run from test/: "<stata>" -e do test_prerows.do -> PREROWS_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
do "../wooldidinstall/wooldid.ado"
local fails 0

* consecutive periods 1..8, onsets `0' (one cohort per onset, plus never-treated)
cap prog drop mkpr
prog def mkpr
  clear
  set seed 20261112
  set sortseed 20261112
  local n : word count `0'
  qui set obs 240
  gen long id = _n
  gen int g = 1 + mod(_n, `n' + 1)
  qui gen double ttre = .
  forval k = 1/`n' {
    qui replace ttre = `: word `k' of `0'' if g == `k'
  }
  gen byte sg = 1 + mod(floor((_n - 1)/(`n' + 1)), 2)
  gen double a = rnormal()
  qui expand 8
  bysort id: gen int t = _n
  gen double dv = .5 + 2*runiform()
  gen double y = a + .1*t + cond(t >= ttre & ttre < ., (.3 + .05*(t - ttre))*dv/1.5, 0) + rnormal()
  gen long coh = cond(ttre < ., ttre, 99)
  egen long cohsg = group(coh sg)
end

* ================================================================ P: pretrendtest()'s own joint-test line
* ---- P1: one pre-treatment coefficient: the pre-trend block prints, its "Joint test of pre-treatment relative period
* coefficients" line does not, live or on
* replay; with two coefficients the line prints (F on 2 numerator degrees of freedom)
mkpr 4 6
qui log using prer_p1.txt, text replace name(prer)
cap noi wooldid y coh t ttre, att fe(id) cluster(id) esfixedbaseperiod esprelength(1) espostlength(2) pretrendtest(50)
local rc1 = _rc
qui log close prer
local s1 = fileread("prer_p1.txt")
qui log using prer_p1r.txt, text replace name(prer)
cap noi wooldid
local rc1r = _rc
qui log close prer
local s1r = fileread("prer_p1r.txt")
qui log using prer_p2.txt, text replace name(prer)
cap noi wooldid y coh t ttre, att fe(id) cluster(id) esfixedbaseperiod esprelength(2) espostlength(2) pretrendtest(50)
local rc2 = _rc
qui log close prer
local s2 = fileread("prer_p2.txt")
qui log using prer_p2r.txt, text replace name(prer)
cap noi wooldid
local rc2r = _rc
qui log close prer
local s2r = fileread("prer_p2r.txt")
local blk1 = strpos(`"`s1'"', "Pre-trend Testing Suite:") > 0 & strpos(`"`s1r'"', "Pre-trend Testing Suite:") > 0 & strpos(`"`s1'"', "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:") > 0
local ln1 = strpos(`"`s1'"', "Joint test of pre-treatment relative period coefficients:") > 0 | strpos(`"`s1r'"', "Joint test of pre-treatment relative period coefficients:") > 0
local ln2 = strpos(`"`s2'"', "Joint test of pre-treatment relative period coefficients: F(2, ") > 0 & strpos(`"`s2r'"', "Joint test of pre-treatment relative period coefficients: F(2, ") > 0
di "P1 rc=`rc1'/`rc1r'/`rc2'/`rc2r' one coefficient: block printed=`blk1' joint line printed=`ln1'  two coefficients: joint line printed live and on replay=`ln2'"
if `rc1' != 0 | `rc1r' != 0 | `rc2' != 0 | `rc2r' != 0 | !`blk1' | `ln1' | !`ln2' {
  di as error "P1 FAIL: pretrendtest() prints its joint pre-trend test line for two coefficients and not for one, live and on replay"
  local ++fails
}

* ---- P2: the line goes by the number of coefficients, not by the rank it shows. Five pre-treatment
* coefficients on four clusters (rank one): the block keeps its joint-test line, F on 1 numerator degree of freedom, beside the
* rank-deficiency caution that refers to it, live and on replay
clear
set seed 77
qui set obs 4
qui gen i = _n
qui gen ttre = cond(_n <= 2, 7, .)
qui expand 10
qui bysort i: gen t = _n
qui gen y = 1.5*(t >= ttre & ttre < .) + 0.07*i + rnormal()
qui log using prer_p3.txt, text replace name(prer)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local rc3 = _rc
qui log close prer
local k3 = e(roth_keff_att)
local n3 = e(roth_npre_att)
local s3 = fileread("prer_p3.txt")
qui log using prer_p3r.txt, text replace name(prer)
cap noi wooldid
local rc3r = _rc
qui log close prer
local s3r = fileread("prer_p3r.txt")
local ln3 = strpos(`"`s3'"', "Joint test of pre-treatment relative period coefficients: F(1, ") > 0 & strpos(`"`s3r'"', "Joint test of pre-treatment relative period coefficients: F(1, ") > 0
local cau3 = strpos(`"`s3'"', "rank-deficient (rank 1 of 5)") > 0 & strpos(`"`s3r'"', "rank-deficient (rank 1 of 5)") > 0
di "P2 rc=`rc3'/`rc3r' rank `k3' of `n3' coefficients: joint line printed live and on replay=`ln3' rank caution=`cau3'"
if `rc3' != 0 | `rc3r' != 0 | `k3' != 1 | `n3' != 5 | !`ln3' | !`cau3' {
  di as error "P2 FAIL: a rank-deficient pre-trend block of five coefficients keeps its joint pre-trend test line, live and on replay"
  local ++fails
}

* ================================================================ L: the rank caution at linesize 80
* ---- L1, L2: the P2 design (rank 1 of 5) again, at linesize 80, live (L1) and on replay (L2). Unbroken,
* "(rank" would end a line there; the caution keeps "(rank 1 of 5)" whole on the next line, so no log line
* ends in "(rank" and one line holds "(rank 1 of 5)"
set linesize 80
qui log using prer_l1.txt, text replace name(prer)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local rcl1 = _rc
qui log close prer
local kl = e(roth_keff_att)
local nl = e(roth_npre_att)
qui log using prer_l2.txt, text replace name(prer)
cap noi wooldid
local rcl2 = _rc
qui log close prer
set linesize 255
foreach k in l1 l2 {
  local s = subinstr(fileread("prer_`k'.txt"), char(13), "", .)
  local cut`k' = strpos(`"`s'"', "(rank" + char(10)) > 0 | strpos(`"`s'"', "(rank " + char(10)) > 0
  local whole`k' = strpos(`"`s'"', "(rank 1 of 5)") > 0
}
di "L1 rc=`rcl1' rank `kl' of `nl' at linesize 80, live: a line ends in (rank=`cutl1' (rank 1 of 5) on one line=`wholel1'"
if `rcl1' != 0 | `kl' != 1 | `nl' != 5 | `cutl1' | !`wholel1' {
  di as error "L1 FAIL: at linesize 80 the rank-deficiency caution keeps (rank 1 of 5) on one line, live"
  local ++fails
}
di "L2 rc=`rcl2' at linesize 80, on replay: a line ends in (rank=`cutl2' (rank 1 of 5) on one line=`wholel2'"
if `rcl2' != 0 | `cutl2' | !`wholel2' {
  di as error "L2 FAIL: at linesize 80 the rank-deficiency caution keeps (rank 1 of 5) on one line, on replay"
  local ++fails
}

foreach k in p1 p1r p2 p2r p3 p3r l1 l2 {
  cap erase prer_`k'.txt
}
if `fails' == 0 di as result "PREROWS_ALL_PASS"
else di as error "PREROWS: `fails' leg(s) failed"

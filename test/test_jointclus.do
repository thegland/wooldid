* test_jointclus.do - certification of the pre-trend test's cluster screen: pretrendtest() with
* analytic SEs clustered at the cohort-i level or above -> the test computes under a named caution
* rather than refusing (its joint pre-trend p-value is severely oversized there); safety(off) also
* cautions and proceeds with the test computed; finer clustering, the default robust variance and
* runs without pretrendtest() are untouched. A two-way cluster fires on ANY i-or-above member.
* Run from test/:  "<stata>" -e do test_jointclus.do   -> expect JOINTCLUS_ALL_PASS

clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 4411
set sortseed 4411

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global pf 0

cap program drop mkjc
program define mkjc
  clear
  set seed 4411
  qui set obs 12
  gen i = _n
  gen state = ceil(i/3)
  gen ttre = cond(_n <= 4, 5, cond(_n <= 8, 7, .))
  qui expand 4
  bysort i: gen unit = _n
  gen unitid = (i-1)*4 + unit
  qui expand 10
  bysort i unitid: gen t = _n
  gen y = 0.05*i + 0.04*t + 0.6*(ttre < . & t >= ttre) + rnormal()
  sort i unitid t
  ereturn clear
end

cap program drop scanlog
program define scanlog, rclass
  args lf needle
  tempname fh
  local found 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`needle'"') != 0 local found 1
    file read `fh' line
  }
  file close `fh'
  return scalar found = `found'
end

cap program drop runjc
program define runjc
  args tag opts wantrc wanterr wantcau
  mkjc
  qui log using jc_`tag'.txt, text replace name(jc)
  cap noi wooldid y i t ttre, att esfixedbaseperiod esprelength(2) espostlength(2) `opts'
  local rc = _rc
  qui log close jc
  scanlog jc_`tag'.txt "Error: pretrendtest() is not compatible with wooldid's analytic clustered SE"
  local fe = r(found)
  scanlog jc_`tag'.txt "Caution: pretrendtest() with analytic SEs clustered at or above the level of the cohort variable i; the joint test's covariance will probably be degenerate."
  local fc = r(found)
  cap erase jc_`tag'.txt
  if `rc' == `wantrc' & `fe' == `wanterr' & `fc' == `wantcau' dis as result "`tag' PASS"
  else {
    dis as error "`tag' FAIL: rc=`rc' (want `wantrc') err=`fe' (want `wanterr') cau=`fc' (want `wantcau')"
    global pf = $pf + 1
  }
end

* T1: cluster(i) + pretrendtest() -> computes with the caution (not a hard error, since the
* comparator packages run this test at panel-level
* clustering with no gate and wooldid's own help twice recommends the clustering that
* trips the condition; the caution states why the covariance is degenerate)
runjc T1 "cluster(i) pretrendtest(80)" 0 0 1

* T2: safety(off) -> caution + proceed, the joint pre-trend p actually computed
mkjc
qui log using jc_T2.txt, text replace name(jc)
cap noi wooldid y i t ttre, att esfixedbaseperiod esprelength(2) espostlength(2) cluster(i) pretrendtest(80) safety(off)
local rc2 = _rc
qui log close jc
scanlog jc_T2.txt "Caution: pretrendtest() with analytic SEs clustered at or above the level of the cohort variable i; the joint test's covariance will probably be degenerate."
local fc2 = r(found)
cap erase jc_T2.txt
if `rc2' == 0 & `fc2' == 1 & e(roth_prep_att) < . dis as result "T2 PASS (roth_prep_att = `e(roth_prep_att)')"
else {
  dis as error "T2 FAIL: rc=`rc2' cau=`fc2' roth_prep_att=[`e(roth_prep_att)']"
  global pf = $pf + 1
}

* T3: no cluster() (the default robust variance) + pretrendtest() -> clean (no screen text)
runjc T3 "pretrendtest(80)" 0 0 0

* T4: cluster(unitid) + pretrendtest() -> clean (clustering FINER than i)
runjc T4 "cluster(unitid) pretrendtest(80)" 0 0 0

* T5: cluster(state) + pretrendtest() -> computes with the caution (clustering ABOVE i)
runjc T5 "cluster(state) pretrendtest(80)" 0 0 1

* T6: two-way cluster(i unitid) + pretrendtest() -> computes with the caution (ANY member i-or-above)
runjc T6 "cluster(i unitid) pretrendtest(80)" 0 0 1

* T7: cluster(i) WITHOUT pretrendtest() -> screen entirely dormant
runjc T7 "cluster(i)" 0 0 0

* T9: the guide's idiom pools every never-treated unit under
* ONE i code, which then has a row in every cluster; every treated cohort still nests in
* cluster(state), so the caution must fire. The screen's nesting counts run over the treated
* event-window rows that carry the cell dummies (as the impvalues screen's do); counted over
* all rows the pooled code gives 9 i levels in 10 (i, state) pairs and the screen stays silent.
mkjc
qui replace i = 9999 if ttre == .
qui log using jc_T9.txt, text replace name(jc)
cap noi wooldid y i t ttre, att esfixedbaseperiod esprelength(2) espostlength(2) cluster(state) pretrendtest(80)
local rc9 = _rc
qui log close jc
scanlog jc_T9.txt "Caution: pretrendtest() with analytic SEs clustered at or above the level of the cohort variable i; the joint test's covariance will probably be degenerate."
local fc9 = r(found)
cap erase jc_T9.txt
if `rc9' == 0 & `fc9' == 1 dis as result "T9 PASS"
else {
  dis as error "T9 FAIL: rc=`rc9' (want 0) cau=`fc9' (want 1)"
  global pf = $pf + 1
}

if $pf == 0 dis as result "JOINTCLUS_ALL_PASS"
else dis as error "JOINTCLUS_FAILURES: $pf"
exit, clear

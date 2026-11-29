* test_valrepgate.do - the replication gate on validate's data asserts. In a replication
* (WOOLDID_REPMODE set, as wooldid_bootrun and wooldid_rirun set it around each nested call)
* the checks whose outcome a replication cannot change are skipped: the package lookups, the
* poisson outcome sign, the weight sign, the lattice() variable domain, the cfxlattice()
* missing-count caution (wooldid_validate) and the two subgroup-variable domain screens
* (wooldid_sgdom). One assert is kept per replicate: the cfxlattice() domain assert, because a
* rerandomization changes its domain.
* Run from test/: stata-mp -e do test_valrepgate.do -> VALREPGATE_ALL_PASS
*
* F   each gated check still fires on the observed run (marker empty)
* G   each gated check is skipped with the marker set: the call no longer stops at that
*     check's own error (it completes, or fails later in the fit)
* K   the cfxlattice() domain assert still fires with the marker set
* P   poisson + if() + a negative outcome only on a row outside if(): the observed run, and
*     bootstrap(standard), bootstrap(bayes) and bootcitype(bca), complete with every
*     replicate. The count, bayes and jackknife replicates pass no if(), so the outcome-sign
*     assert read every row there and failed each replicate
* A   the package lookups: missing packages error 198 on the observed run and are skipped
*     with the marker set (run last; skipped with a note when reghdfe resolves outside PLUS)
clear all
set more off
set graphics off
set linesize 255
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

* runs the command after the colon under a text log. r(rc) is its return code and r(hit) is 1
* when the cfxlattice() missing-count caution appears in what it printed
cap prog drop vg_logrun
prog def vg_logrun, rclass
  _on_colon_parse `0'
  local cmd `"`s(after)'"'
  tempfile lf
  qui log using "`lf'", text replace name(vglog)
  cap noi `cmd'
  local rc = _rc
  qui log close vglog
  local hit 0
  tempname fh
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', "variable is missing on") local hit 1
    file read `fh' line
  }
  file close `fh'
  return scalar rc = `rc'
  return scalar hit = `hit'
end

* ---- F: the observed run (marker empty): every gated check fires ----
global WOOLDID_REPMODE
use "`DATA'/dta_binary", clear
qui gen double yc = ycount
qui replace yc = -1 in 5
cap wooldid yc i t ttre, poisson cluster(i)
if _rc != 411 {
  dis as error "F1 FAIL: poisson with a negative outcome, observed run rc=" _rc " (expected 411)"
  local ++fails
}
use "`DATA'/dta_binary", clear
qui replace w = -1 in 5
cap wooldid y i t ttre [aw=w], cluster(i)
if _rc != 411 {
  dis as error "F2 FAIL: negative weight, observed run rc=" _rc " (expected 411)"
  local ++fails
}
use "`DATA'/dta_cont", clear
qui gen double clat = mod(i, 3)
qui replace clat = 0.5 in 5
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) lattice(clat)
if _rc != 411 {
  dis as error "F3 FAIL: non-integer lattice() variable, observed run rc=" _rc " (expected 411)"
  local ++fails
}
use "`DATA'/dta_cont", clear
qui gen double clat = mod(i, 3)
qui sum i if ttre < .
qui replace clat = . if i == r(min) & t == 1
vg_logrun : wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) safety(on)
if r(hit) != 1 {
  dis as error "F4 FAIL: the cfxlattice() missing-count caution did not print on the observed run (rc=" r(rc) ")"
  local ++fails
}
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
qui replace sg = -1 if i == r(min)
cap wooldid y i t ttre, cluster(i) subgroups(sg)
if _rc != 411 {
  dis as error "F6 FAIL: negative subgroup value, observed run rc=" _rc " (expected 411)"
  local ++fails
}
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
qui replace sg = 0.5 if i == r(min) & t >= ttre
cap wooldid y i t ttre, cluster(i) subgroups(sg) safety(off)
if _rc != 411 {
  dis as error "F7 FAIL: non-integer subgroup value, observed run rc=" _rc " (expected 411)"
  local ++fails
}
if `fails' == 0 dis as result "F PASS: every gated check fires on the observed run"

* ---- G: the marker set, as an engine sets it: each gated check is skipped ----
local gf 0
use "`DATA'/dta_binary", clear
qui gen double yc = ycount
qui replace yc = -1 in 5
global WOOLDID_REPMODE 1
cap wooldid yc i t ttre, poisson cluster(i) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' == 411 {
  dis as error "G1 FAIL: the poisson outcome-sign assert fired in a replication"
  local ++gf
}
use "`DATA'/dta_binary", clear
qui replace w = -1 in 5
global WOOLDID_REPMODE 1
cap wooldid y i t ttre [aw=w], cluster(i) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' != 0 {
  dis as error "G2 FAIL: the weight-sign assert in a replication, rc=`rc' (expected 0)"
  local ++gf
}
use "`DATA'/dta_cont", clear
qui gen double clat = mod(i, 3)
qui replace clat = 0.5 in 5
global WOOLDID_REPMODE 1
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) lattice(clat) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' == 411 {
  dis as error "G3 FAIL: the lattice() variable assert fired in a replication"
  local ++gf
}
use "`DATA'/dta_cont", clear
qui gen double clat = mod(i, 3)
qui sum i if ttre < .
qui replace clat = . if i == r(min) & t == 1
global WOOLDID_REPMODE 1
vg_logrun : wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) safety(on) fastnose
global WOOLDID_REPMODE
if r(hit) != 0 {
  dis as error "G4 FAIL: the cfxlattice() missing-count caution printed in a replication"
  local ++gf
}
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
qui replace sg = -1 if i == r(min)
global WOOLDID_REPMODE 1
cap wooldid y i t ttre, cluster(i) subgroups(sg) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' == 411 {
  dis as error "G5 FAIL: the subgroup-sign assert fired in a replication"
  local ++gf
}
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
qui replace sg = 0.5 if i == r(min) & t >= ttre
global WOOLDID_REPMODE 1
cap wooldid y i t ttre, cluster(i) subgroups(sg) safety(off) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' == 411 {
  dis as error "G6 FAIL: the subgroup-integer assert fired in a replication"
  local ++gf
}
if `gf' == 0 dis as result "G PASS: every gated check is skipped with the replication marker set"
local fails = `fails' + `gf'

* ---- K: the cfxlattice() domain assert is kept per replicate ----
use "`DATA'/dta_cont", clear
qui gen double clat = mod(i, 3)
qui sum i if ttre < .
qui replace clat = -1 if i == r(min) & t == 1
global WOOLDID_REPMODE 1
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) fastnose
local rc = _rc
global WOOLDID_REPMODE
if `rc' != 411 {
  dis as error "K FAIL: the cfxlattice() domain assert in a replication, rc=`rc' (expected 411)"
  local ++fails
}
else dis as result "K PASS: the cfxlattice() domain assert still fires with the marker set"

* ---- P: poisson, a negative outcome only on a row outside if() ----
local pf 0
use "`DATA'/dta_binary", clear
qui gen byte ok = 1
qui replace ok = 0 in 1
qui gen double yc = ycount
qui replace yc = -1 in 1
cap wooldid yc i t ttre if ok == 1, poisson cluster(i)
if _rc != 0 {
  dis as error "P0 FAIL: the observed run rc=" _rc " (expected 0)"
  local ++pf
}
local p1 bootstrap(standard)
local p2 bootstrap(bayes)
local p3 bootstrap(standard) bootcitype(bca)
forval k = 1/3 {
  cap wooldid yc i t ttre if ok == 1, poisson cluster(i) `p`k'' reps(3) rseed(1)
  local rc = _rc
  local nf = cond(`rc' == 0, e(boot_failed), .)
  if `rc' != 0 | `nf' != 0 {
    dis as error "P`k' FAIL: `p`k'' rc=`rc', failed replicates `nf' (expected rc 0 and none failed)"
    local ++pf
  }
}
if `pf' == 0 dis as result "P PASS: poisson + if() with a negative outcome outside if() completes under bootstrap(standard), bootstrap(bayes) and bootcitype(bca)"
local fails = `fails' + `pf'

* ---- A: the package lookups (last: it edits the adopath, restored right after) ----
local sado `"$S_ADO"'
adopath - PLUS
cap which reghdfe
if _rc == 0 {
  global S_ADO `"`sado'"'
  dis as text "A SKIPPED: reghdfe resolves outside PLUS on this machine, so the lookups cannot be made to fail"
}
else {
  use "`DATA'/dta_binary", clear
  cap wooldid y i t ttre, cluster(i)
  local rca = _rc
  global WOOLDID_REPMODE 1
  cap wooldid y i t ttre, cluster(i) fastnose
  local rcb = _rc
  global WOOLDID_REPMODE
  global S_ADO `"`sado'"'
  if `rca' != 198 {
    dis as error "A1 FAIL: packages missing, observed run rc=`rca' (expected 198)"
    local ++fails
  }
  if `rcb' == 198 {
    dis as error "A2 FAIL: the package lookups ran in a replication"
    local ++fails
  }
  if `rca' == 198 & `rcb' != 198 dis as result "A PASS: the package lookups fire on the observed run and are skipped with the marker set"
}

if `fails' == 0 dis as result "VALREPGATE_ALL_PASS"
else dis as error "VALREPGATE_FAILS=`fails'"

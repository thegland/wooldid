* Targeted suite for cfxplottypes() parsing, the onset-constancy message and the integer gate:
* - cfxplottypes() exact-token parse (garbage keyword-adjacent tokens and
*   fractional/missing numeric entries error loudly; + strip and window-drop
*   semantics kept; the 2.0 spelling passes the parse and fails downstream, C6)
* - the onset-constancy message uses group-defined-by-i terminology
* - fractional t and ttre are refused at the integer gate (r(411), the gate's text), on the
*   default path
* Run from test/: "<stata>" -e do test_cfxtok.do -> CFXTOK_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 13579
set sortseed 13579
local DATA "data"
* C1-C6 run on the suite's dense continuous fixture, where every lattice(all 3) piece carries
* dose variation (dta_cont has pieces with a single dose, which the lattice screen refuses).
* C3-C6 reach estimation, so they cluster at person_id: clustered at cohort every treated
* cell lies inside one cluster and an analytic contreat() run is refused under default
* safety before the token's downstream behaviour is seen. C1 and C2 refuse at parse and
* keep cluster(cohort)
local CCD "suite/data/continuous_control_dense.dta"
do "../wooldidinstall/wooldid.ado"
local fails 0

* ---- C1: fractional cfxplottypes entry -> loud r(198), not a silent no-op ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) esprelength(2) espostlength(2) makecfxplots cfxplottypes(1.5)
if _rc != 198 {
  dis as error "C1 FAIL: cfxplottypes(1.5) rc=" _rc " (expected 198)"
  local ++fails
}

* ---- C2: postpost is not substring-matched as post -> unrecognized r(198) ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) esprelength(2) espostlength(2) makecfxplots cfxplottypes(postpost)
if _rc != 198 {
  dis as error "C2 FAIL: cfxplottypes(postpost) rc=" _rc " (expected 198)"
  local ++fails
}

* ---- C3: valid tokens unchanged ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(person_id) esprelength(2) espostlength(2) makecfxplots cfxplottypes(post pre 1 -1)
if _rc != 0 {
  dis as error "C3 FAIL: valid cfxplottypes rc=" _rc
  local ++fails
}

* ---- C4: a leading + is stripped ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(person_id) esprelength(2) espostlength(2) makecfxplots cfxplottypes(+2)
if _rc != 0 {
  dis as error "C4 FAIL: cfxplottypes(+2) rc=" _rc " (the + strip must survive the parser rewrite)"
  local ++fails
}

* ---- C5: pre without esf/pre-periods still silently dropped (documented precondition) ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(person_id) espostlength(2) makecfxplots cfxplottypes(pre post)
if _rc != 0 {
  dis as error "C5 FAIL: cfxplottypes(pre post) without espre rc=" _rc " (pre should drop silently)"
  local ++fails
}

* ---- C6: the 2.0 spelling passes the parse by design, then
* fails loudly downstream at name construction ----
use "`CCD'", clear
cap wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(person_id) esprelength(2) espostlength(2) makecfxplots cfxplottypes(2.0)
if _rc != 198 {
  dis as error "C6 FAIL: cfxplottypes(2.0) rc=" _rc " (expected the loud downstream 198, status quo)"
  local ++fails
}

* ---- C7: the onset-constancy message terminology (onset not constant within i) ----
clear
qui set obs 30
qui gen i = _n
qui gen ttre = cond(_n <= 10, 5, .)
qui expand 10
qui bysort i: gen t = _n
qui replace ttre = 6 if i == 3 & t >= 6
qui gen y = 2*(t >= ttre & ttre < .) + 0.1*i + rnormal()
qui log using cfxtok_c7.txt, text replace name(cfxtok)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
local rc7 = _rc
qui log close cfxtok
if `rc7' != 459 {
  dis as error "C7 FAIL: split-onset rc=" `rc7' " (expected 459)"
  local ++fails
}
else if strpos(fileread("cfxtok_c7.txt"), "is not constant within") == 0 {
  dis as error "C7 FAIL: the onset-constancy message lacks onset-not-constant-within-i terminology"
  local ++fails
}

* ---- C8: fractional t and ttre on the default path are refused at the integer gate ----
use "`DATA'/dta_binary", clear
qui replace t = t + 0.5
qui replace ttre = ttre + 0.5
qui log using cfxtok_c8.txt, text replace name(cfxtok)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
local rc8 = _rc
qui log close cfxtok
local c8 = strpos(fileread("cfxtok_c8.txt"), "take on non-integer values") > 0
cap erase cfxtok_c8.txt
if `rc8' != 411 | `c8' != 1 {
  dis as error "C8 FAIL: fractional t and ttre rc=`rc8' (expected 411) gate text=`c8'"
  local ++fails
}

if `fails' == 0 dis as result "CFXTOK_ALL_PASS"
else dis as error "CFXTOK_FAILS=`fails'"

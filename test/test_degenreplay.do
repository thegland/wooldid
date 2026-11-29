* Targeted suite for the degenerate-V_es e(caution_V_es_*) local and e(es_ndegen_*) (W4, W5),
* the replay existence guard (W6, W7), stable CFX row keys (W8), and the e(caution_V) local for
* placeholder e(V) diagonals (W9).
* Run from test/: "<stata>" -e do test_degenreplay.do -> DEGENREPLAY_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 4321
set sortseed 4321
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

* ---- W4: partially degenerate V_es (untreatedZero: pre rows structurally zero) ->
* e(caution_V_es_ame) states the count e(es_ndegen_ame) holds, and nothing prints ----
use "suite/data/continuous_untreated_zero", clear
qui log using w3f_w4.txt, text replace name(w3f)
cap noi wooldid y_cont_zero cohort t ttre, att contreat(dose_common_zero) contreatcontrols(untreatedZero) esprelength(2) espostlength(2) safety(off)
local rc4 = _rc
qui log close w3f
if `rc4' != 0 {
  dis as error "W4 FAIL: rc=" `rc4'
  local ++fails
}
else {
  cap confirm matrix e(V_es_ame)
  if _rc != 0 {
    dis as text "W4 NOTE: no V_es_ame on this fixture; degenerate-row leg vacuous - check fixture varnames"
    dis as error "W4 FAIL: expected V_es_ame to post"
    local ++fails
  }
  else {
    local ndeg = e(es_ndegen_ame)
    if missing(`ndeg') | `ndeg' < 1 {
      dis as error "W4 FAIL: e(es_ndegen_ame)=" `ndeg' " (expected >= 1)"
      local ++fails
    }
    else if `"`e(caution_V_es_ame)'"' != "e(V_es_ame) contains placeholder and invalid values for `ndeg' of `=colsof(e(V_es_ame))' horizons." {
      dis as error `"W4 FAIL: e(caution_V_es_ame)=[`e(caution_V_es_ame)'] (expected the count `ndeg')"'
      local ++fails
    }
    if strpos(fileread("w3f_w4.txt"), "e(V_es_ame) contains") != 0 | strpos(fileread("w3f_w4.txt"), "structurally degenerate rows") != 0 {
      dis as error "W4 FAIL: the degenerate-V_es note printed to the terminal"
      local ++fails
    }
  }
}

* ---- W5: clean config posts NO es_ndegen_* and no e(caution_V_es_*) ----
use "`DATA'/dta_binary", clear
qui log using w3f_w5.txt, text replace name(w3f)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2)
qui log close w3f
if "`e(es_ndegen_att)'" != "" {
  dis as error "W5 FAIL: es_ndegen_att posted on a clean run"
  local ++fails
}
if `"`e(caution_V_es_att)'"' != "" {
  dis as error "W5 FAIL: e(caution_V_es_att) posted on a clean run"
  local ++fails
}

* ---- W6: replay guard - forged store without e(wdidmainresults) -> loud 301 ----
macro drop WOOLDID_LASTRC
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1)
local wrepv `e(wdid_replayv)'
tempname zb zv
matrix `zb' = e(b)
matrix `zv' = e(V)
tempvar zsmp
qui gen byte `zsmp' = e(sample)
cap program drop forge_nomain
program define forge_nomain, eclass
  args bb vv repv smp
  ereturn post `bb' `vv', esample(`smp')
  ereturn local cmd wooldid
  ereturn hidden local wdid_replayv `repv'
end
forge_nomain `zb' `zv' "`wrepv'" `zsmp'
qui log using w3f_w6.txt, text replace name(w3f)
cap noi wooldid
local rc6 = _rc
qui log close w3f
if `rc6' != 301 | strpos(fileread("w3f_w6.txt"), "compatible stored results not found") == 0 {
  dis as error "W6 FAIL: forged store rc=" `rc6' " (expected loud 301 with the targeted message)"
  local ++fails
}

* ---- W7: genuine store still replays after the guard ----
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1)
qui log using w3f_w7.txt, text replace name(w3f)
cap noi wooldid
local rc7 = _rc
qui log close w3f
if `rc7' != 0 | strpos(fileread("w3f_w7.txt"), "Results (Full Estimation Sample)") == 0 {
  dis as error "W7 FAIL: genuine replay rc=" `rc7'
  local ++fails
}

* ---- W8: stable CFX row keys - exact lattice_# sequence (incl. a multi-digit
* and a 0 level), null row equations, and run-to-run stripe stability. safety(off) carries
* the contained cluster(i) run past the containment refusal; clat holds valid integers, so
* the cfxlattice() content screens it skips are not in play ----
use "`DATA'/dta_cont", clear
qui gen clat = mod(i, 3)
qui su i if ttre < ., meanonly
qui replace clat = 12 if i == r(min)
qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) safety(off)
local rn1 : rowfullnames e(cfxatt_cfxpost)
foreach tok of local rn1 {
  if !regexm("`tok'", "^lattice_[0-9]+$") {
    dis as error "W8 FAIL: unexpected row key '`tok''"
    local ++fails
  }
}
if strpos("`rn1'", "lattice_0") == 0 | strpos("`rn1'", "lattice_12") == 0 {
  dis as error "W8 FAIL: expected lattice_0 and lattice_12 keys, got [`rn1']"
  local ++fails
}
local re1 : roweq e(cfxatt_cfxpost)
foreach tok of local re1 {
  if "`tok'" != "_" {
    dis as error "W8 FAIL: non-null row equation '`tok''"
    local ++fails
  }
}
use "`DATA'/dta_cont", clear
qui gen clat = mod(i, 3)
qui su i if ttre < ., meanonly
qui replace clat = 12 if i == r(min)
qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) safety(off)
local rn2 : rowfullnames e(cfxatt_cfxpost)
if "`rn1'" != "`rn2'" {
  dis as error "W8 FAIL: row keys differ across identical runs: [`rn1'] vs [`rn2']"
  local ++fails
}

* ---- W9: e(caution_V) records the placeholder diagonals of e(V), and prints nothing ----
* w9chk <tag>: e(caution_V) is present exactly when e(V) has a negative (placeholder) diagonal,
* and then states that count and colsof(e(V)). r(nph) is the count, r(ok) 1 when it holds
cap program drop w9chk
program define w9chk, rclass
  local nph 0
  cap confirm matrix e(V)
  if _rc == 0 mata: st_local("nph", strofreal(sum(diagonal(st_matrix("e(V)")) :< 0)))
  local ok 1
  if `nph' > 0 & `"`e(caution_V)'"' != "e(V) contains placeholder values for the `nph' of `=colsof(e(V))' estimates for which standard errors could not be estimated." local ok 0
  if `nph' == 0 & `"`e(caution_V)'"' != "" local ok 0
  return scalar nph = `nph'
  return scalar ok = `ok'
end
* (a) basic contreat(): the analytic e(V) carries placeholders for the contained ame rows. The leg
* needs the containment, so it cannot move to a finer cluster; safety(off) carries it past
* the refusal
use "`DATA'/dta_cont", clear
qui log using w3f_w9a.txt, text replace name(w3f)
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) esfixedbaseperiod esprelength(3) espostlength(3) cluster(i) safety(off)
local rc9a = _rc
qui log close w3f
w9chk
local nph9a = r(nph)
local ok9a = r(ok)
if `rc9a' != 0 | `nph9a' < 1 | `ok9a' != 1 | strpos(fileread("w3f_w9a.txt"), "standard errors were not identified") != 0 {
  dis as error `"W9a FAIL: rc=`rc9a' placeholders=`nph9a' e(caution_V)=[`e(caution_V)'] (expected a matching local and no terminal line)"'
  local ++fails
}
* (c) the local survives est store / est restore, and replay prints nothing about it
else {
  local cv9a `"`e(caution_V)'"'
  qui est store w9a
  ereturn clear
  qui est restore w9a
  qui log using w3f_w9c.txt, text replace name(w3f)
  cap noi wooldid
  local rc9c = _rc
  qui log close w3f
  if `"`e(caution_V)'"' != `"`cv9a'"' | `rc9c' != 0 | strpos(fileread("w3f_w9c.txt"), "placeholder") != 0 {
    dis as error `"W9c FAIL: after restore e(caution_V)=[`e(caution_V)'] replay rc=`rc9c'"'
    local ++fails
  }
  est drop w9a
}
* (b) the same spec under bootstrap(): the local describes the bootstrap e(V), which has no
* placeholder here, so the analytic run's local is cleared
use "`DATA'/dta_cont", clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) esfixedbaseperiod esprelength(3) espostlength(3) cluster(i) bootstrap(standard) reps(20) rseed(3)
local rc9b = _rc
w9chk
if `rc9b' != 0 | r(ok) != 1 | "`e(wdid_vcvstate)'" != "bootstrap" {
  dis as error `"W9b FAIL: rc=`rc9b' placeholders=`=r(nph)' e(caution_V)=[`e(caution_V)'] vcvstate=`e(wdid_vcvstate)'"'
  local ++fails
}
* (b2) a bootstrap e(V) that does carry placeholders, and a bootstrap V_es with degenerate
* rows: both locals and e(es_ndegen_ame) are recounted on the bootstrap matrices
use "suite/data/continuous_untreated_zero", clear
cap noi wooldid y_cont_zero cohort t ttre, att contreat(dose_common_zero) contreatcontrols(untreatedZero) esprelength(2) espostlength(2) safety(off) bootstrap(standard) reps(20) rseed(3)
local rc9b2 = _rc
w9chk
local nph9b2 = r(nph)
local ok9b2 = r(ok)
local nves9b2 0
cap confirm matrix e(V_es_analytic_ame)
local swap9b2 = _rc == 0
if `rc9b2' == 0 & `swap9b2' mata: st_local("nves9b2", strofreal(sum(!((diagonal(st_matrix("e(V_es_ame)")) :> 0) :& (diagonal(st_matrix("e(V_es_ame)")) :< .)))))
if `rc9b2' != 0 | `nph9b2' < 1 | `ok9b2' != 1 | !`swap9b2' | `nves9b2' < 1 | e(es_ndegen_ame) != `nves9b2' | `"`e(caution_V_es_ame)'"' != "e(V_es_ame) contains placeholder and invalid values for `nves9b2' of `=colsof(e(V_es_ame))' horizons." {
  dis as error `"W9b2 FAIL: rc=`rc9b2' placeholders=`nph9b2' swapped=`swap9b2' ves-bad=`nves9b2' ndegen=`=e(es_ndegen_ame)' e(caution_V)=[`e(caution_V)'] e(caution_V_es_ame)=[`e(caution_V_es_ame)']"'
  local ++fails
}
* (d) a clean run posts no e(caution_V)
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
w9chk
if r(nph) != 0 | `"`e(caution_V)'"' != "" {
  dis as error `"W9d FAIL: e(caution_V)=[`e(caution_V)'] on a clean run"'
  local ++fails
}
* (e) no identified standard error at all: no e(V), no local, nothing printed
use "suite/data/dta_s_imdegen", clear
qui log using w3f_w9e.txt, text replace name(w3f)
cap noi wooldid y i t ttre, att cluster(clus) esprelength(1) espostlength(1) impvalues
local rc9e = _rc
qui log close w3f
cap confirm matrix e(V)
local hasv9e = _rc == 0
if `rc9e' != 0 | `hasv9e' | "`e(wdid_vcvstate)'" != "absent" | `"`e(caution_V)'"' != "" | strpos(fileread("w3f_w9e.txt"), "e(V) was posted") != 0 | strpos(fileread("w3f_w9e.txt"), "could not post a variance") != 0 {
  dis as error `"W9e FAIL: rc=`rc9e' e(V) present=`hasv9e' vcvstate=`e(wdid_vcvstate)' e(caution_V)=[`e(caution_V)']"'
  local ++fails
}

if `fails' == 0 dis as result "DEGENREPLAY_ALL_PASS"
else dis as error "DEGENREPLAY_FAILS=`fails'"

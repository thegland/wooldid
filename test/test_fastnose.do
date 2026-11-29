* Targeted suite for fastnose: point estimates only, "." cells, no tests.
* Run from test/:  "<stata>" -e do test_fastnose.do   -> expect FASTNOSE_ALL_PASS
* Fast-vs-full point estimates agree to ~1e-12 (margins moves in the last ulp when
* it skips the VCE; accepted); shapes/absences per the documented contract.
clear all
set more off
set maxvar 20000
set graphics off
set seed 12345
set sortseed 12345
local DATA "data"
do "../wooldidinstall/wooldid.ado"

local fails 0

* ---- T1: fast-vs-full e(b) equality across representative configs ----
local cfgs `""att cluster(i) esprelength(2) espostlength(2)""'
local cfgs `"`cfgs' "att att_it att_i att_itime cluster(i)""'
local cfgs `"`cfgs' "att cluster(i) esprelength(2) espostlength(2) subgroups(sg)""'
local cfgs `"`cfgs' "att esprelength(2) espostlength(2)""'
local cfgs `"`cfgs' "att cluster(i) esfixedbaseperiod esrelativeto(-2) esprelength(3) espostlength(2)""'
local n 0
foreach c of local cfgs {
  local ++n
  use "`DATA'/dta_binary", clear
  cap noi wooldid y i t ttre [aw=w], `c'
  if _rc != 0 {
    dis as error "T1.`n' FAIL: full run rc=" _rc
    local ++fails
    continue
  }
  tempname bfull
  matrix `bfull' = e(b)
  use "`DATA'/dta_binary", clear
  cap noi wooldid y i t ttre [aw=w], `c' fastnose
  if _rc != 0 {
    dis as error "T1.`n' FAIL: fast run rc=" _rc
    local ++fails
    continue
  }
  if mreldif(`bfull', e(b)) > 1e-10 {
    dis as error "T1.`n' FAIL: mreldif(e(b)) = " mreldif(`bfull', e(b))
    local ++fails
  }
  if "`e(properties)'" != "b" {
    dis as error "T1.`n' FAIL: e(properties) = `e(properties)'"
    local ++fails
  }
}
* continuous twin. safety(off) on both legs: cluster(i) contains every treated cell of
* dta_cont, which refuses the analytic run under default safety, and it leaves e(b) unchanged
use "`DATA'/dta_cont", clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) safety(off)
tempname bfullc
matrix `bfullc' = e(b)
use "`DATA'/dta_cont", clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) fastnose safety(off)
if _rc != 0 | mreldif(`bfullc', e(b)) > 1e-10 {
  dis as error "T1.c FAIL: rc=" _rc " mreldif=" mreldif(`bfullc', e(b))
  local ++fails
}

* ---- T2: shape/absence contract on a subgroups fast run ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg) summarystats fastnose
if _rc != 0 {
  dis as error "T2 FAIL: rc=" _rc
  local ++fails
}
else {
  cap confirm matrix e(V)
  if _rc == 0 {
    dis as error "T2 FAIL: e(V) posted under fastnose"
    local ++fails
  }
  * fast mode posts the event-study COEFFICIENT vector and
  * e(numpre_*), as the help says, and no covariance. Both halves
  * are pinned here, on the main family and on a subgroup twin
  cap confirm matrix e(b_es_att)
  if _rc != 0 {
    dis as error "T2 FAIL: e(b_es_att) not posted under fastnose"
    local ++fails
  }
  cap confirm matrix e(b_es_att_s1)
  if _rc != 0 {
    dis as error "T2 FAIL: e(b_es_att_s1) not posted under fastnose"
    local ++fails
  }
  if e(numpre_att) != 2 {
    dis as error "T2 FAIL: e(numpre_att) = " e(numpre_att) " under fastnose, expected 2"
    local ++fails
  }
  foreach t2v in V_es_att V_es_att_it V_es_att_s1 V_es_att_it_s1 {
    cap confirm matrix e(`t2v')
    if _rc == 0 {
      dis as error "T2 FAIL: e(`t2v') posted under fastnose"
      local ++fails
    }
  }
  if "`e(joint_att_allsgssame)'" != "" {
    dis as error "T2 FAIL: joint-test results posted under fastnose"
    local ++fails
  }
  if "`e(wdid_fastnose)'" != "fastnose" {
    dis as error "T2 FAIL: e(wdid_fastnose) missing"
    local ++fails
  }
  tempname W M
  matrix `W' = e(pwsgs)
  matrix `M' = e(wdidmainresults)
  if colsof(`W') != 6 | !missing(`W'[1,2]) | missing(`W'[1,1]) {
    dis as error "T2 FAIL: e(pwsgs) shape/cells wrong under fastnose"
    local ++fails
  }
  if !missing(`M'[1,2]) | missing(`M'[1,1]) {
    dis as error "T2 FAIL: e(wdidmainresults) SE cell not missing / estimate missing"
    local ++fails
  }
  * escomp and summarystats are margins-free and must match the full run bit-for-bit
  tempname E1m
  matrix `E1m' = e(escomp)
  use "`DATA'/dta_binary", clear
  qui wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg) summarystats
  if mreldif(`E1m', e(escomp)) != 0 {
    dis as error "T2 FAIL: e(escomp) differs between fast and full"
    local ++fails
  }
}

* ---- T3: cfx matrices keep the cfxplotnose 1-column shape (on the suite's dense continuous
* fixture, where every lattice(all 3) piece carries dose variation) ----
use "suite/data/continuous_control_dense.dta", clear
cap noi wooldid y_cont_common cohort t ttre, contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) makecfxplots fastnose
if _rc != 0 {
  dis as error "T3 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname C
  cap matrix `C' = e(cfxatt_cfxpost)
  if _rc != 0 | colsof(`C') != 1 {
    dis as error "T3 FAIL: e(cfxatt_cfxpost) not 1-column under fastnose"
    local ++fails
  }
}

* ---- T4: the remaining incompatibility gate ----
* impvalues is not on this list: fastnose alongside impvalues cautions and is dropped
* rather than refused, because impvalues already runs every margins call with nose. T4b
* below pins that.
foreach g in "pretrendtest(80) esfixedbaseperiod esprelength(2)" {
  use "`DATA'/dta_binary", clear
  cap wooldid y i t ttre, att cluster(i) fastnose `g'
  if _rc != 198 {
    dis as error "T4 FAIL: fastnose + `g' gave rc=" _rc " (expected 198)"
    local ++fails
  }
}

* ---- T4b: fastnose + impvalues runs, cautions, and drops fast mode ----
use "`DATA'/dta_binary", clear
qui log using fn_t4b.txt, text replace name(fn4b)
cap noi wooldid y i t ttre, att cluster(i) fastnose impvalues
local rc4b = _rc
qui log close fn4b
if `rc4b' != 0 {
  dis as error "T4b FAIL: fastnose + impvalues gave rc=" `rc4b' " (expected 0)"
  local ++fails
}
else if strpos(fileread("fn_t4b.txt"), "Caution: fastnose ignored with impvalues.") == 0 {
  dis as error "T4b FAIL: the ignored-fastnose caution did not print"
  local ++fails
}
else if "`e(wdid_fastnose)'" != "" {
  dis as error "T4b FAIL: fastnose was carried into the run rather than dropped"
  local ++fails
}
cap erase fn_t4b.txt

* ---- T4c: under safety(off) fastnose + impvalues is dropped without the caution ----
use "`DATA'/dta_binary", clear
qui log using fn_t4c.txt, text replace name(fn4c)
cap noi wooldid y i t ttre, att cluster(i) fastnose impvalues safety(off)
local rc4c = _rc
qui log close fn4c
if `rc4c' != 0 {
  dis as error "T4c FAIL: fastnose + impvalues + safety(off) gave rc=" `rc4c' " (expected 0)"
  local ++fails
}
else if strpos(fileread("fn_t4c.txt"), "Caution: fastnose ignored with impvalues.") != 0 {
  dis as error "T4c FAIL: the ignored-fastnose caution printed under safety(off)"
  local ++fails
}
else if "`e(wdid_fastnose)'" != "" {
  dis as error "T4c FAIL: fastnose was carried into the run rather than dropped"
  local ++fails
}
cap erase fn_t4c.txt

* ---- T5: replay of a fast run is byte-identical from the banner onward ----
use "`DATA'/dta_binary", clear
qui log using fn_est.txt, text replace name(fn)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) fastnose
qui log close fn
local rc1 = _rc
qui log using fn_rep.txt, text replace name(fn)
cap noi wooldid
qui log close fn
if `rc1' != 0 | _rc != 0 {
  dis as error "T5 FAIL: rc est=" `rc1' " rep=" _rc
  local ++fails
}
* the actual replay comparison: the two logs must be LINE-IDENTICAL from the
* "Wooldid Estimation" banner to EOF. The only benign difference is the pre-banner
* region, which echoes the estimation command line in fn_est.txt but the bare
* `wooldid` replay call in fn_rep.txt (verified byte-identical from the banner onward
* on the certified build; both logs are written by the same session, so the wrap
* width is identical too).
local t5same 0
local t5n 0
cap confirm file fn_est.txt
local frc1 = _rc
cap confirm file fn_rep.txt
if `frc1' != 0 | _rc != 0 {
  dis as error "T5 FAIL: replay log files missing (rc `frc1'/" _rc ")"
  local ++fails
}
else {
  mata: a_ = cat("fn_est.txt") \ ""; b_ = cat("fn_rep.txt") \ ""
  mata: ia_ = selectindex(strpos(a_, "Wooldid Estimation") :== 1); ib_ = selectindex(strpos(b_, "Wooldid Estimation") :== 1)
  mata: hb_ = (rows(ia_) > 0) & (rows(ib_) > 0)
  mata: sa_ = a_[|(ia_ \ 1)[1] \ rows(a_)|]; sb_ = b_[|(ib_ \ 1)[1] \ rows(b_)|]
  mata: n_ = rows(sa_)
  mata: st_local("t5same", strofreal(hb_ & (n_ > 20) & (sa_ == sb_))); st_local("t5n", strofreal(n_))
  if `t5same' != 1 {
    dis as error "T5 FAIL: replay log differs from the estimation log from the banner onward (banner-to-EOF lines in fn_est: `t5n')"
    local ++fails
  }
  else dis "T5 info: replay byte-identical from the banner onward (`t5n' lines)"
}

* ---- T6: makeplots under fastnose - plots draw without bands, no rarea failure ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) makeplots saveplots(fnplot, replace) fastnose
if _rc != 0 {
  dis as error "T6 FAIL: rc=" _rc
  local ++fails
}
else {
  qui use fnplot_ES.dta, clear
  qui count if !missing(lb95) & rownamesvar != "reference"
  if r(N) != 0 {
    dis as error "T6 FAIL: non-reference CI bounds present under fastnose"
    local ++fails
  }
  qui count if missing(estimate)
  if r(N) != 0 {
    dis as error "T6 FAIL: missing point estimates in the saved ES data"
    local ++fails
  }
}

* ---- T7: an event-study family with no identified variance posts e(b_es_*) without ----
* ---- e(V_es_*), and nothing prints or is recorded about it: fastnose (T7a) and a ----
* ---- timetrends run whose covariance has no identified horizon (T7b) ----
use "`DATA'/dta_binary", clear
qui log using fn_t7a.txt, text replace name(fn7a)
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg) fastnose
local rc7a = _rc
qui log close fn7a
cap confirm matrix e(V_es_att)
local v7a = _rc == 0
local c7a `"`e(caution_V_es_att)'"'
qui log using fn_t7b.txt, text replace name(fn7b)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) timetrends
local rc7b = _rc
qui log close fn7b
cap confirm matrix e(b_es_att)
local b7b = _rc == 0
cap confirm matrix e(V_es_att)
local v7b = _rc == 0
local c7b `"`e(caution_V_es_att)'"'
if `rc7a' != 0 | `rc7b' != 0 {
  dis as error "T7 FAIL: rc fast=" `rc7a' " timetrends=" `rc7b'
  local ++fails
}
else if `v7a' | `"`c7a'"' != "" | strpos(fileread("fn_t7a.txt"), "has an identified variance") != 0 {
  dis as error `"T7a FAIL: fastnose V_es_att present=`v7a' e(caution_V_es_att)=[`c7a']"'
  local ++fails
}
else if !`b7b' | `v7b' | `"`c7b'"' != "" | strpos(fileread("fn_t7b.txt"), "has an identified variance") != 0 {
  dis as error `"T7b FAIL: timetrends b_es_att=`b7b' V_es_att=`v7b' e(caution_V_es_att)=[`c7b'] (expected b only, no local, no terminal line)"'
  local ++fails
}

if `fails' == 0 dis "FASTNOSE_ALL_PASS"
else dis as error "FASTNOSE_FAILS=`fails'"
exit, clear

* test_amescreen.do — certification of the screens that guard the ame inference.
* Scenarios: the structural cell-containment predicate fires (demo design, the
* partial-containment mixed-cluster design (frozen realization), subgroups, a randinf() observed
* run, byCohort under cluster(i), a two-row cell inside one cluster) and must NOT fire
* (no cluster(), so the robust variance, cluster(unitid), impvalues, fastnose, binary-only, a cluster finer than i with a
* treated cell thinned to one row). A firing run under default safety is refused with rc
* 459 and an error counting the contained cells, unless it uses bootstrap() or randinf()
* (A4, A12, A13); under safety(off) and under the engines it proceeds with a caution
* carrying the same count, except a plain bootstrap() run, whose ame rows carry bootstrap
* inference and which prints no caution. Assertions on the runs that proceed are on the e()
* surface: fired runs carry missing ame SEs with points intact, e(b_es_ame) WITHOUT
* e(V_es_ame); unfired runs carry real ame SEs and a
* posted V_es_ame. A fired plain bootstrap() run posts the replication covariance as
* e(V_es_ame), with no analytic twin (A13.1, A13.6).
* Group C is the dose-slope void screen, including under contreatwithin, where it and its
* woolcontrols() twin run while the dropped-dummy error stays skipped.
* Group D is the dose-variation estimability check: treated
* cohort-period cells with one dose value are dropped from the sample with a caution and
* e(contreat_ndropcells); untreatedZero is exempt, zero-dose cells are never dropped, and a
* pre- or post-onset block with no varying cell keeps its cells; the drop holds under
* safety(off), under contreatwithin, and in every bootstrap replication and rerandomization.
* Run from test/:  "<stata>" -e do test_amescreen.do   -> expect AMESCREEN_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 2010
set sortseed 2010

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global pf 0

cap program drop mkdemo
program define mkdemo
  clear
  set seed 2010
  qui set obs 30
  gen i = _n
  gen ttre = cond(mod(_n,2)==0, 6, .)
  qui expand 6
  bysort i: gen unit = _n
  gen unitid = (i-1)*6 + unit
  gen dose = exp(0.8*runiform() + 0.2*mod(i,5))
  qui expand 12
  bysort i unitid: gen t = _n
  gen y = 0.1*i + 0.05*t + rnormal()
  sort i unitid t
  ereturn clear
end

cap program drop assertfire
program define assertfire
  args tag wantfire
  local bad 0
  tempname W
  cap matrix `W' = e(wdidmainresults)
  if _rc != 0 {
    dis as error "`tag' FAIL: wdidmainresults absent"
    global pf = $pf + 1
    exit
  }
  local ra = rownumb(`W', "main:att")
  local rm = rownumb(`W', "main:ame")
  local attse = cond(`ra' < ., `W'[`ra', 2], .)
  local amese = cond(`rm' < ., `W'[`rm', 2], .)
  cap confirm matrix e(b_es_ame)
  local brc = _rc
  cap confirm matrix e(V_es_ame)
  local vrc = _rc
  if `wantfire' {
    if !missing(`attse') & `attse' > 0 & missing(`amese') & `brc' == 0 & `vrc' != 0 dis "`tag' ok"
    else {
      dis as error "`tag' FAIL (want fire): attse=`attse' amese=`amese' b_es rc=`brc' V_es rc=`vrc'"
      global pf = $pf + 1
    }
  }
  else {
    if !missing(`attse') & !missing(`amese') & `amese' > 0 & `brc' == 0 & `vrc' == 0 dis "`tag' ok"
    else {
      dis as error "`tag' FAIL (want no fire): attse=`attse' amese=`amese' b_es rc=`brc' V_es rc=`vrc'"
      global pf = $pf + 1
    }
  }
end

* counts the log lines that hold the needle
cap program drop scand5
program define scand5, rclass
  args lf needle
  tempname fh
  local n 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`needle'"') != 0 local ++n
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
end
local ccneedle "treated i-t cell(s) lie completely within a single cluster, probably preventing valid analytic estimation of SEs for AME estimates"

* A1: demo design + cluster(i) under safety(off) — fires, tests suppressed, points intact,
* and the caution counting the 165 contained cells prints exactly once
mkdemo
qui log using ames_a1.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) espost(2) safety(off)
local a1rc = _rc
qui log close ames
scand5 ames_a1.txt "Caution: 165 `ccneedle'"
local a1msg = r(n)
cap erase ames_a1.txt
if `a1rc' != 0 | `a1msg' != 1 {
  dis as error "A1 FAIL rc=`a1rc' containment cautions printed=`a1msg' (want rc 0 and exactly one)"
  global pf = $pf + 1
}
else assertfire A1 1

* A2: the same without cluster() (robust variance) — no fire
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "A2 FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire A2 0

* A3: cluster(unitid) strictly finer than cells — no fire
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(unitid) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "A3 FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire A3 0

* A4: the mixed-cluster data, a frozen realization (PARTIAL containment; unscreened, full-rank V,
* spurious p 1.2e-08) — the ANY-cell semantics must fire here: under default safety the
* run is refused with rc 459 and the containment error, and A4b, the same run under
* safety(off), proceeds with the ame inference withheld
use "data/dta_mixclus.dta", clear
ereturn clear
qui log using ames_a4.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(cmix) esprelength(4) espostlength(4) esfixedbaseperiod
local a4rc = _rc
qui log close ames
local a4msg = strpos(fileread("ames_a4.txt"), "treated i-t cell(s) lie completely within a single cluster, probably preventing valid analytic estimation of SEs for AME estimates") > 0
cap erase ames_a4.txt
if `a4rc' != 459 | !`a4msg' {
  dis as error "A4 FAIL: default safety must refuse partial containment with rc 459 and the containment error (rc=`a4rc' msg=`a4msg')"
  global pf = $pf + 1
}
else dis "A4 ok"
use "data/dta_mixclus.dta", clear
ereturn clear
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(cmix) esprelength(4) espostlength(4) esfixedbaseperiod safety(off)
if _rc != 0 {
  dis as error "A4b FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire A4b 1
* A4c: multiway clustering on the same data. cmix contains 110 treated cells and i contains
* 165; the screen stops at the first cluster variable that contains a cell, so the count it
* reports is that variable's, whichever order the variables are given in
foreach a4cl in "cmix i" "i cmix" {
  local a4want = cond(word("`a4cl'", 1) == "cmix", 110, 165)
  use "data/dta_mixclus.dta", clear
  ereturn clear
  qui log using ames_a4c.txt, text replace name(ames)
  cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(`a4cl') esprelength(4) espostlength(4) esfixedbaseperiod safety(off)
  local a4crc = _rc
  qui log close ames
  scand5 ames_a4c.txt "Caution: `a4want' `ccneedle'"
  local a4cn = r(n)
  cap erase ames_a4c.txt
  if `a4crc' != 0 | `a4cn' != 1 {
    dis as error "A4c FAIL: cluster(`a4cl') rc=`a4crc' (want 0), cautions counting `a4want' cells=`a4cn' (want 1)"
    global pf = $pf + 1
  }
  else dis "A4c ok: cluster(`a4cl') counts `a4want' cells"
}

* A5: byCohort + cluster(i) — Stata's V-zeroing screen fires, so the whole covariance
* comes back zero. No explicit-dummies refit rescues the surviving att SE (it would
* re-solve the specification over hundreds of collinear dummy columns to salvage part of
* an inference the containment has already invalidated, delaying the user's discovery that
* the specification is broken). Expect: rc 0, the run completes, EVERY standard error is
* missing, and the caution says so in as many words. safety(off) carries the run past the
* containment refusal; the degenerate-covariance caution prints at every safety setting, in the
* one wording used for an exactly-zero and a rounding-residue matrix alike (A5f: the residue
* case); the text "all-zero variance-covariance" prints on no run
mkdemo
qui log using ames_a5.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) cluster(i) esf espre(2) espost(2) safety(off)
local a5rc = _rc
qui log close ames
cap program drop scana5
program define scana5, rclass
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
scana5 ames_a5.txt "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated."
local a5msg = r(found)
scana5 ames_a5.txt "all-zero variance-covariance"
local a5az = r(found)
scana5 ames_a5.txt "re-estimating through the explicit-dummies fallback"
local a5old = r(found)
cap erase ames_a5.txt
tempname A5W
local a5attse .
local a5amese .
if `a5rc' == 0 {
  cap matrix `A5W' = e(wdidmainresults)
  if _rc == 0 {
    local a5ra = rownumb(`A5W', "main:att")
    local a5rm = rownumb(`A5W', "main:ame")
    local a5attse = cond(`a5ra' < ., `A5W'[`a5ra', 2], .)
    local a5amese = cond(`a5rm' < ., `A5W'[`a5rm', 2], .)
  }
}
dis "A5 rc=`a5rc' attse=`a5attse' amese=`a5amese' newcaution=`a5msg' oldrefit=`a5old' allzerotext=`a5az'"
if `a5rc' == 0 & missing(`a5attse') & missing(`a5amese') & `a5msg' == 1 & `a5old' == 0 & `a5az' == 0 {
  dis "A5 ok"
}
else {
  dis as error "A5 FAIL: the all-zero-VCE run should complete with every SE missing and the degenerate-covariance caution (not the all-zero wording), and must not refit"
  global pf = $pf + 1
}

* A5b-A5e: the degenerate-VCV caution on runs the containment predicate does not reach.
* timetrends on dta_binary (i is the unit) returns an all-zero e(V): under cluster(i) (A5b) and
* without cluster() (robust variance, A5c) the worker's degenerate-covariance caution prints exactly
* once and no line says "standard error estimation failed". dta_s_imdegen under impvalues returns a
* residue e(V) below the floor; an impvalues run prints no degenerate-covariance caution, so A5d
* checks the return code only; A5f is the same data without impvalues, where the residue e(V)
* prints the same caution exactly once
cap program drop vzchk
program define vzchk
  * want is the number of log lines that must hold the needle
  args tag lf needle want
  scand5 `lf' `"`needle'"'
  if r(n) != `want' {
    dis as error `"`tag' FAIL: expected `want' line(s), found `r(n)', for: `needle'"'
    global pf = $pf + 1
  }
end
use "data/dta_binary", clear
qui log using ames_a5b.txt, text replace name(ames)
cap noi wooldid y i t ttre, att cluster(i) timetrends esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(3)
local a5brc = _rc
qui log close ames
if `a5brc' != 0 {
  dis as error "A5b FAIL rc=`a5brc'"
  global pf = $pf + 1
}
vzchk A5b ames_a5b.txt "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated." 1
vzchk A5b ames_a5b.txt "all-zero variance-covariance" 0
vzchk A5b ames_a5b.txt "standard error estimation failed" 0
cap erase ames_a5b.txt
use "data/dta_binary", clear
qui log using ames_a5c.txt, text replace name(ames)
cap noi wooldid y i t ttre, att timetrends esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(3)
local a5crc = _rc
qui log close ames
if `a5crc' != 0 {
  dis as error "A5c FAIL rc=`a5crc'"
  global pf = $pf + 1
}
vzchk A5c ames_a5c.txt "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated." 1
vzchk A5c ames_a5c.txt "all-zero variance-covariance" 0
vzchk A5c ames_a5c.txt "standard error estimation failed" 0
cap erase ames_a5c.txt
use "suite/data/dta_s_imdegen", clear
qui log using ames_a5d.txt, text replace name(ames)
cap noi wooldid y i t ttre, att cluster(clus) esprelength(1) espostlength(1) impvalues
local a5drc = _rc
qui log close ames
if `a5drc' != 0 {
  dis as error "A5d FAIL rc=`a5drc'"
  global pf = $pf + 1
}
* no message checks on this leg: under impvalues the degenerate-covariance cautions do not
* print, since every reported standard error is the Ibragimov-Muller one
cap erase ames_a5d.txt
* A5f: the residue case, dta_s_imdegen without impvalues: e(V) is rounding residue, not exactly
* zero, and the same caution prints exactly once
use "suite/data/dta_s_imdegen", clear
qui log using ames_a5f.txt, text replace name(ames)
cap noi wooldid y i t ttre, att cluster(clus) esprelength(1) espostlength(1)
local a5frc = _rc
qui log close ames
if `a5frc' != 0 {
  dis as error "A5f FAIL rc=`a5frc'"
  global pf = $pf + 1
}
vzchk A5f ames_a5f.txt "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated." 1
vzchk A5f ames_a5f.txt "all-zero variance-covariance" 0
vzchk A5f ames_a5f.txt "standard error estimation failed" 0
cap erase ames_a5f.txt
* A5e: the same under lattice() (dta_cont,
* contreat with lattice(byCohort 2) and timetrends without cluster() returns an all-zero e(V);
* at this run's specification (unweighted, espre/espost 1) every piece of that lattice
* carries dose variation, so the within-piece refusal stays off; the same lattice on these
* data with [aw=w] at espre/espost 2 is refused)
use "data/dta_cont", clear
qui log using ames_a5e.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(intensity) contreatcontrols(basic) lattice(byCohort 2) timetrends esprelength(1) espostlength(1)
local a5erc = _rc
qui log close ames
if `a5erc' != 0 {
  dis as error "A5e FAIL rc=`a5erc'"
  global pf = $pf + 1
}
vzchk A5e ames_a5e.txt "Caution: the estimation command returned a degenerate variance-covariance matrix; no standard errors could be estimated." 1
vzchk A5e ames_a5e.txt "all-zero variance-covariance" 0
vzchk A5e ames_a5e.txt "standard error estimation failed" 0
cap erase ames_a5e.txt
* A5g: the A5 design (contained and all-zero e(V)) on every path that proceeds. The
* degenerate-covariance line prints once on every path, the all-zero wording on none, no replication adds a line, and no line says "standard error
* estimation failed". safety(off) analytic and a plain randinf() print the containment caution;
* a plain bootstrap(), standard or bayes, does not
local a5gvz "standard error estimation failed"
local a5gm0 "Caution: the estimation command returned a degenerate variance-covariance matrix"
local a5go1 "safety(off)"
local a5go2 "bootstrap(standard) reps(20) rseed(5)"
local a5go3 "bootstrap(bayes) reps(20) rseed(5)"
local a5go5 "randinf(shuffle) reps(20) rseed(5)"
foreach k in 1 2 3 5 {
  local a5gwc = cond(inlist(`k', 2, 3), 0, 1)
  local a5gwv 0
  mkdemo
  qui log using ames_a5g.txt, text replace name(ames)
  cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) cluster(i) esf espre(2) espost(2) `a5go`k''
  local a5grc = _rc
  qui log close ames
  scand5 ames_a5g.txt "`ccneedle'"
  local a5gc = r(n)
  scand5 ames_a5g.txt "`a5gvz'"
  local a5gv = r(n)
  scand5 ames_a5g.txt "`a5gm0'"
  local a5gm = r(n)
  scand5 ames_a5g.txt "all-zero variance-covariance"
  local a5gz = r(n)
  cap erase ames_a5g.txt
  if `a5grc' != 0 | `a5gc' != `a5gwc' | `a5gv' != `a5gwv' | `a5gm' != 1 | `a5gz' != 0 {
    dis as error "A5g.`k' FAIL: [`a5go`k''] rc=`a5grc' containment=`a5gc' (want `a5gwc') estimation-failed lines=`a5gv' (want `a5gwv') degenerate=`a5gm' (want 1) all-zero=`a5gz' (want 0)"
    global pf = $pf + 1
  }
  else dis "A5g.`k' ok: [`a5go`k''] containment=`a5gc' estimation-failed lines=`a5gv' degenerate=`a5gm' all-zero=`a5gz'"
}

* A6: fastnose — predicate must stay off (no SEs anywhere by design, rc 0)
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) espost(2) fastnose
if _rc != 0 {
  dis as error "A6 FAIL rc=" _rc
  global pf = $pf + 1
}
else dis "A6 ok"

* A7: randinf() end-to-end — the randomization-inference outputs intact while the observed
* run's ame display is scrubbed
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) randinf(shuffle) reps(25)
if _rc != 0 {
  dis as error "A7 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  if e(ri_completed) == 25 & !missing(e(ri_p_att)) dis "A7 ok"
  else {
    dis as error "A7 FAIL: ri_completed=" e(ri_completed) " ri_p=" e(ri_p_att)
    global pf = $pf + 1
  }
}

* A8: impvalues — never suppressed (cross-cluster dispersion inference is valid here)
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) impvalues
if _rc != 0 {
  dis as error "A8 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local rm = rownumb(`W', "main:ame")
  if `rm' < . & !missing(`W'[`rm', 2]) & `W'[`rm', 2] > 0 dis "A8 ok"
  else {
    dis as error "A8 FAIL: impvalues ame SE missing"
    global pf = $pf + 1
  }
}

* A9: binary-only cluster(i) — untouched (no contreat, no predicate)
mkdemo
cap noi wooldid y i t ttre, att cluster(i) esf espre(2) espost(2) safety(off)
if _rc != 0 {
  dis as error "A9 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local ra = rownumb(`W', "main:att")
  if `ra' < . & !missing(`W'[`ra', 2]) dis "A9 ok"
  else {
    dis as error "A9 FAIL: binary att SE missing"
    global pf = $pf + 1
  }
}

* A10: subgroups — fires cleanly (rc 0), sg ame surfaces scrubbed, att rows intact
mkdemo
gen sg = mod(i,2)+1
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
if _rc != 0 {
  dis as error "A10 FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire A10 1

* A11: cluster(unitid) strictly finer than cells, with one treated cell thinned to a
* single row (cohort 2 keeps one unit at t = 9). That row is fit exactly by its own cell
* intercept and adds nothing to the cluster-robust meat, so it is not containment: no
* fire, real ame SEs and a posted V_es_ame
mkdemo
drop if i == 2 & t == 9 & unit > 1
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(unitid) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "A11 FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire A11 0

* A12: the multi-row boundary of A11 - the same cell thinned to TWO rows whose units share
* one cluster is contained and must still fire. Under default safety that is a refusal: rc
* 459, the exact error text counting the one cell printed once (the message wraps at the
* line size, so the log is unwrapped before the whole text is sought and the count is taken
* on its opening), and the caller's e() preserved. A12b is the same run under safety(off):
* rc 0, the caution counting the one cell printed once, the ame inference withheld
mkdemo
drop if i == 2 & t == 9 & unit > 2
gen pc = unitid
qui replace pc = 7 if i == 2 & unit == 2
qui regress y t
local a12eN = e(N)
qui log using ames_a12.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(pc) esf espre(2) espost(2)
local a12rc = _rc
qui log close ames
local a12lg = subinstr(subinstr(fileread("ames_a12.txt"), char(10) + "> ", "", .), char(13), "", .)
local a12msg = strpos(`"`a12lg'"', `"Error: 1 treated i-t cell(s) lie completely within a single cluster, probably preventing valid analytic estimation of SEs for AME estimates. Specify safety(off) to proceed anyway."') > 0
local a12old = strpos(`"`a12lg'"', "Consider switching") > 0
scand5 ames_a12.txt "Error: 1 `ccneedle'"
local a12n = r(n)
cap erase ames_a12.txt
local a12keep = ("`e(cmd)'" == "regress" & e(N) == `a12eN')
if `a12rc' != 459 | !`a12msg' | `a12n' != 1 | !`a12keep' | `a12old' {
  dis as error "A12 FAIL: one contained cell must be refused with rc 459, the exact containment error counting 1 cell printed once, no 'Consider switching' sentence, and the caller's e() kept (rc=`a12rc' msg=`a12msg' n=`a12n' e() kept=`a12keep' consider=`a12old')"
  global pf = $pf + 1
}
else dis "A12 ok"
mkdemo
drop if i == 2 & t == 9 & unit > 2
gen pc = unitid
qui replace pc = 7 if i == 2 & unit == 2
qui log using ames_a12b.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(pc) esf espre(2) espost(2) safety(off)
local a12brc = _rc
qui log close ames
scand5 ames_a12b.txt "Caution: 1 `ccneedle'"
local a12bmsg = r(n)
cap erase ames_a12b.txt
if `a12brc' != 0 | `a12bmsg' != 1 {
  dis as error "A12b FAIL: safety(off) must proceed with the containment caution counting 1 cell printed once (rc=`a12brc' cautions=`a12bmsg')"
  global pf = $pf + 1
}
else assertfire A12b 1

* A13: the gate, on the demo design (165 contained cells under cluster(i)) at default safety.
* The engines are never refused. A plain bootstrap(), standard or bayes, prints no caution
* either: its ame rows carry bootstrap inference (A13.1, A13.6: a real ame se, and e(V_es_ame)
* posted from the replications - equal to the covariance of e(bootdist)'s ES_ame columns, with
* no e(V_es_analytic_ame) - and pretrendtest() runs on it). randinf() with fastnose never evaluates
* the predicate, since its observed run computes no standard errors (A13.2). A plain randinf()
* (A13.3) and ritstat (A13.8) proceed under the caution, printed once. A replication never raises the error: it
* runs under the user's safety value with the engine options stripped, so on the engine legs
* every completed replication is the pin of that gate (a replication that stopped would
* count as failed, and the 20% stop would end the run). contreatwithin (A13.5, which rewrites
* the working safety value but not the user's) is refused like cluster()
local a13s1 "bootstrap(standard) reps(20) rseed(5) pretrendtest(80)"
local a13s2 "randinf(shuffle) reps(20) rseed(5) fastnose"
local a13s3 "randinf(shuffle) reps(20) rseed(5)"
local a13s6 "bootstrap(bayes) reps(20) rseed(5) pretrendtest(80)"
local a13s8 "randinf(shuffle) reps(20) ritstat rseed(5)"
local a13c1 0
local a13c2 0
local a13c3 1
local a13c6 0
local a13c8 1
foreach k in 1 2 3 6 8 {
  mkdemo
  qui log using ames_a13.txt, text replace name(ames)
  cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) espost(2) `a13s`k''
  local a13rc = _rc
  qui log close ames
  scand5 ames_a13.txt "Caution: 165 `ccneedle'"
  local a13m = r(n)
  scand5 ames_a13.txt "Error: 165 `ccneedle'"
  local a13e = r(n)
  cap erase ames_a13.txt
  local a13done .
  if strpos("`a13s`k''", "bootstrap") local a13done = e(boot_completed)
  if strpos("`a13s`k''", "randinf") local a13done = e(ri_completed)
  if `a13rc' != 0 | `a13m' != `a13c`k'' | `a13e' != 0 | `a13done' != 20 {
    dis as error "A13.`k' FAIL: [`a13s`k''] rc=`a13rc' (want 0) cautions=`a13m' (want `a13c`k'') errors=`a13e' (want 0) completed=`a13done' (want 20)"
    global pf = $pf + 1
  }
  else dis "A13.`k' ok: [`a13s`k''] cautions=`a13m' completed=`a13done'"
  if inlist(`k', 1, 6) & `a13rc' == 0 {
    tempname W
    cap matrix `W' = e(wdidmainresults)
    local rm = cond(_rc == 0, rownumb(`W', "main:ame"), .)
    local a13se = cond(`rm' < ., `W'[`rm', 2], .)
    cap confirm matrix e(V_es_ame)
    local a13v = _rc
    cap confirm matrix e(V_es_analytic_ame)
    local a13tw = _rc
    cap confirm matrix e(roth_power_ame)
    local a13rp = _rc
    * e(V_es_ame) against the listwise covariance of e(bootdist)'s ES_ame columns, in the
    * stripe order of e(b_es_ame), read in Mata
    local a13d .
    if `a13v' == 0 {
      mata: a13B = st_matrix("e(bootdist)"); a13c = st_matrixcolstripe("e(bootdist)")[., 2]; a13n = "ES_ame_" :+ st_matrixcolstripe("e(b_es_ame)")[., 2]
      mata: a13i = J(1, rows(a13n), .); for (a13j = 1; a13j <= rows(a13n); a13j++) a13i[a13j] = select(1..rows(a13c), (a13c :== a13n[a13j])')[1]
      mata: a13C = a13B[., a13i]; a13C = select(a13C, rowmissing(a13C) :== 0); a13D = a13C :- mean(a13C); st_local("a13d", strofreal(mreldif(st_matrix("e(V_es_ame)"), a13D' * a13D / (rows(a13C) - 1))))
    }
    dis "A13.`k' plain bootstrap: ame se=`a13se' V_es_ame rc=`a13v' analytic twin rc=`a13tw' reldif to the draws' covariance=`a13d' roth_power_ame rc=`a13rp' caution_V_es_ame=[`e(caution_V_es_ame)']"
    if missing(`a13se') | `a13se' <= 0 | `a13v' != 0 | `a13tw' == 0 | `a13rp' != 0 | !(`a13d' < 1e-12) | `"`e(caution_V_es_ame)'"' != "" {
      dis as error "A13.`k' FAIL: a plain bootstrap() must carry a bootstrap ame se and post e(V_es_ame) from the replications, with no analytic twin, and run pretrendtest() on it (se=`a13se' V_es rc=`a13v' twin rc=`a13tw' reldif=`a13d' roth rc=`a13rp')"
      global pf = $pf + 1
    }
  }
  * the hidden handoff naming the withheld families is posted only where wooldid_bootwire reads
  * it: a bootstrap() run
  local a13vh "`e(wdid_vesheld)'"
  local a13vw = cond(inlist(`k', 1, 6), "ame", "")
  if `a13rc' == 0 & "`a13vh'" != "`a13vw'" {
    dis as error "A13.`k' FAIL: e(wdid_vesheld)=[`a13vh'] (want [`a13vw'])"
    global pf = $pf + 1
  }
}
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) contreatwithin cluster(i) esf espre(2) espost(2)
if _rc != 459 {
  dis as error "A13.5 FAIL: contreatwithin cluster(i) rc=" _rc " (want 459)"
  global pf = $pf + 1
}
else dis "A13.5 ok"

* ---- GROUP B: the byCohort point-identification screen ----

* B1: a treated cohort reduced to one unit (zero dose variation in its reference
* pool) must be REFUSED with r459, naming the cohort
mkdemo
drop if i == 2 & unit > 1
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) esf espre(2) espost(2)
if _rc == 459 dis "B1 ok"
else {
  dis as error "B1 FAIL: rc=" _rc " (want 459)"
  global pf = $pf + 1
}

* B2: thin variation just above the byCohort refusal cut -> the run completes, with no
* caution about the thin variation. The refusal cut is "sd <= 1e-5 * sd(dose)": at spread 1e-4
* the reference-pool sd is 5.27134e-5 against a sample sd of 0.920508, a ratio of 5.72655e-5,
* 5.7x above the cut, so the arm has margin and does not move if the cut is retuned a little.
* The run is deliberately near-degenerate, so it completes with an all-zero VCE and missing
* SEs; rc 0 is the contract being certified. The refusal side is B2b.
mkdemo
drop if i == 2 & unit > 2
qui replace dose = 1 + 1e-4*(unit == 2) if i == 2
qui log using ames_b2.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) esf espre(2) espost(2)
local b2rc = _rc
qui log close ames
local b2msg = strpos(fileread("ames_b2.txt"), "below 1/1000 of its sample standard deviation") > 0
cap erase ames_b2.txt
if `b2rc' == 0 & !`b2msg' dis "B2 ok"
else {
  dis as error "B2 FAIL: rc=`b2rc' thin-variation caution printed=`b2msg' (want rc 0 and no such caution)"
  global pf = $pf + 1
}

* B2b: a reference-pool sd BELOW 1e-5 of the sample sd is
* a refusal, not a caution. A predicate requiring the sd to be exactly 0 would let this
* whole band through, reporting the deterministically collinear ame with text blaming regtol()
* - false there, since the answer is not noisy. B1 fires at sd exactly 0, so this fixture
* is the only arm that tells the two predicates apart.
* Note dose is a float: 1 + 1e-7 stores as 1 + 1.1920929e-7 (one ulp), giving a reference-pool
* sd of 6.2829e-8, a ratio of 6.83e-8 - inside the refusal band by a factor of about 135.
mkdemo
drop if i == 2 & unit > 2
qui replace dose = 1 + 1e-7*(unit == 2) if i == 2
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) esf espre(2) espost(2)
if _rc == 459 dis "B2b ok"
else {
  dis as error "B2b FAIL: rc=" _rc " (want 459: sd/sd(dose) = 6.8e-8 is inside the 1e-5 hard band)"
  global pf = $pf + 1
}

* B2c: the ccref twin of B2. The other contreatcontrols types share the byCohort screen's 1e-5
* refusal cut. The design: five cohorts, onsets 4/6/8 plus two never treated, six units each;
* the never-treated dose is unit jitter of sd about 5.8e-4, so from the last onset on byTime's
* reference pool per period has a dose sd of about 4.4e-4 of the sample sd - above the cut, so
* the run must complete, and with no caution about the thin variation
cap program drop mkccb
program define mkccb
  clear
  set seed 7707
  set sortseed 7707
  qui set obs 5
  gen i = _n
  gen ttre = cond(i==1,4,cond(i==2,6,cond(i==3,8,.)))
  qui expand 6
  bysort i: gen k = _n
  gen unit = (i-1)*6 + k
  gen du = 1 + 2*runiform()
  gen jit = rnormal(0, 1e-3*0.577)
  qui expand 10
  bysort unit: gen t = _n
  gen post = (t >= ttre)
  gen e = rnormal(0, 0.05)
  gen y = 0.3*i + 0.2*t + 0.05*unit + post*(0.5 + 1.0*du) + e
  gen dJ = cond(ttre<., du, jit)
  gen dT = cond(ttre<., du, 1 + 2*runiform())
  sort unit t
  ereturn clear
end
mkccb
qui log using ames_b2c.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dJ) contreatcontrols(byTime) esprelength(2) espostlength(2)
local b2crc = _rc
qui log close ames
local b2cc = strpos(fileread("ames_b2c.txt"), "Caution: under contreatcontrols(") > 0
local b2cb = strpos(fileread("ames_b2c.txt"), "below 1/1000") > 0
cap erase ames_b2c.txt
if `b2crc' == 0 & !`b2cc' & !`b2cb' dis "B2c ok"
else {
  dis as error "B2c FAIL: rc=`b2crc' caution=`b2cc' body=`b2cb' (want rc 0 and no thin-variation caution)"
  global pf = $pf + 1
}

* B3: healthy byCohort without cluster() (robust variance) -> clean run, real ame inference, screen silent
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(byCohort) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "B3 FAIL rc=" _rc
  global pf = $pf + 1
}
else assertfire B3 0

* C1: cohort-constant dose -> named refusal of the ame
* block: the run completes rc 0, ame POINT estimates are voided to missing (never
* the regression's fabricated structural zeros), att untouched with real SEs
mkdemo
qui replace dose = 0.5 + 0.1*i
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "C1 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local ra = rownumb(`W', "main:att")
  local rm = rownumb(`W', "main:ame")
  local attb = cond(`ra' < ., `W'[`ra', 1], -99)
  local attse = cond(`ra' < ., `W'[`ra', 2], -99)
  local ameb = cond(`rm' < ., `W'[`rm', 1], -99)
  if !missing(`attb') & !missing(`attse') & `attse' > 0 & missing(`ameb') dis "C1 ok"
  else {
    dis as error "C1 FAIL: attb=`attb' attse=`attse' ameb=`ameb' (want ame b missing with att real)"
    global pf = $pf + 1
  }
}

* C2 (the untreatedZero exception): expected zero doses in the untreated periods
* must NOT trigger the void - the treated-cell slopes are live and the ame is real
mkdemo
qui replace dose = 0 if ttre >= . | t < ttre
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(untreatedZero) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "C2 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local rm = rownumb(`W', "main:ame")
  local ameb = cond(`rm' < ., `W'[`rm', 1], .)
  local amese = cond(`rm' < ., `W'[`rm', 2], .)
  if !missing(`ameb') & !missing(`amese') & `amese' > 0 dis "C2 ok"
  else {
    dis as error "C2 FAIL: ame b=`ameb' se=`amese' (want real ame under untreatedZero)"
    global pf = $pf + 1
  }
}

* C3: C1 under contreatwithin. contreatwithin sets the working safety value to off, but the
* dose-slope screen reads the user's own value, so the ame block is still voided to missing
* rather than printed as the regression's structural zeros
mkdemo
qui replace dose = 0.5 + 0.1*i
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) contreatwithin esf espre(2) espost(2)
if _rc != 0 {
  dis as error "C3 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local ra = rownumb(`W', "main:att")
  local rm = rownumb(`W', "main:ame")
  local attse = cond(`ra' < ., `W'[`ra', 2], -99)
  local ameb = cond(`rm' < ., `W'[`rm', 1], -99)
  if !missing(`attse') & `attse' > 0 & missing(`ameb') dis "C3 ok"
  else {
    dis as error "C3 FAIL: attse=`attse' ameb=`ameb' (want ame b missing with att real under contreatwithin)"
    global pf = $pf + 1
  }
}

* C4: C3 with an explicit safety(off) skips the screen: the ame row carries the structural 0
mkdemo
qui replace dose = 0.5 + 0.1*i
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) contreatwithin safety(off) esf espre(2) espost(2)
if _rc != 0 {
  dis as error "C4 FAIL rc=" _rc
  global pf = $pf + 1
}
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local rm = rownumb(`W', "main:ame")
  local ameb = cond(`rm' < ., `W'[`rm', 1], -99)
  if `ameb' == 0 dis "C4 ok"
  else {
    dis as error "C4 FAIL: ameb=`ameb' (want the structural 0 under contreatwithin safety(off))"
    global pf = $pf + 1
  }
}

* C5: the woolcontrols() twin also runs under contreatwithin: a period-level control
* has no within-cell variation, so it adds no cell slope terms and the named caution
* prints; the dose slopes are live, so the ame stays real
mkdemo
bysort t (i unitid): gen xt = 0.2*t + rnormal() if _n == 1
bysort t (i unitid): replace xt = xt[1]
sort i unitid t
qui log using ames_c5.txt, text replace name(ames)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) contreatwithin woolcontrols(xt) esf espre(2) espost(2)
local c5rc = _rc
qui log close ames
scana5 ames_c5.txt "Caution: the woolcontrols() control xt does not vary within any treated cohort-period cell, so it adds no cell slope terms."
local c5msg = r(found)
cap erase ames_c5.txt
local c5amese .
if `c5rc' == 0 {
  tempname W
  matrix `W' = e(wdidmainresults)
  local rm = rownumb(`W', "main:ame")
  local c5amese = cond(`rm' < ., `W'[`rm', 2], .)
}
if `c5rc' == 0 & `c5msg' == 1 & !missing(`c5amese') dis "C5 ok"
else {
  dis as error "C5 FAIL: rc=`c5rc' caution=`c5msg' amese=`c5amese' (want rc 0, the woolcontrols() caution, a real ame se)"
  global pf = $pf + 1
}

* C6: what contreatwithin relaxes stays relaxed. With no control group from period 9 on,
* the late treated cohort-period dummies drop for multicollinearity; under contreatwithin
* the run proceeds rather than stopping at the dropped-dummy error 322
mkdemo
qui replace ttre = 9 if ttre >= .
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) contreatwithin esf espre(2) espost(2)
if _rc == 0 dis "C6 ok"
else {
  dis as error "C6 FAIL: rc=" _rc " (want 0: contreatwithin skips the dropped-dummy error)"
  global pf = $pf + 1
}

* ---- Group D: the dose-variation estimability check ----
* the design: 200 units in 4 onset groups (0 never treated), i = group, true
* dose slope 1 everywhere, group 3's dose constant at 1.2. Its 5 post-onset cells hold 250
* rows. Without the check the ame would be .72 (the dropped slopes entering as zeros at full weight).
* The fixed tolerances below (D0's ame within .01 of 1, D5's bootstrap se under .01) rest on the
* seeds set here (12345) and in rseed(5150); a seed change can move them without a regression
cap program drop mkct
program define mkct
  clear
  set seed 12345
  qui set obs 200
  gen id = _n
  gen coh = mod(id,4)
  gen ttre = cond(coh==0, 0, 3+coh)
  qui replace ttre = . if coh==0
  gen ufe = rnormal()
  gen dbase = 0.5 + runiform()
  qui expand 10
  bysort id: gen t = _n
  gen post = !missing(ttre) & t >= ttre
  gen dose = dbase
  qui replace dose = 1.2 if coh==3
  gen y = ufe + 0.1*t + 1*dose*post + 0.01*rnormal()
  gen i = coh + 1
  ereturn clear
end
cap program drop ctget
program define ctget, rclass
  tempname W
  cap matrix `W' = e(wdidmainresults)
  if _rc != 0 {
    return scalar att = .
    return scalar ame = .
    return scalar amese = .
    exit
  }
  local ra = rownumb(`W', "main:att")
  local rm = rownumb(`W', "main:ame")
  return scalar att = cond(`ra' < ., `W'[`ra', 1], .)
  return scalar ame = cond(`rm' < ., `W'[`rm', 1], .)
  return scalar amese = cond(`rm' < ., `W'[`rm', 2], .)
end
local ctneedle "treated cohort-period cell(s) with no within-cell variation in dose, causing them to be dropped"
local ddneedle "Error: estimated AMEs are probably wrong"

* D0: the oracle, in this build: the same call with the constant cells' rows removed by if()
mkct
cap noi wooldid y i t ttre if !(coh==3 & t>=ttre), contreat(dose) contreatcontrols(basic) fe(id) cluster(id)
local d0rc = _rc
ctget
local d0att = r(att)
local d0ame = r(ame)
local d0N = e(N)
local d0ndc = e(contreat_ndropcells)
if `d0rc' == 0 & missing(`d0ndc') & `d0N' == 1750 & abs(`d0ame' - 1) < .01 dis "D0 ok"
else {
  dis as error "D0 FAIL: rc=`d0rc' N=`d0N' ame=`d0ame' ndc=`d0ndc' (want rc 0, N 1750, ame near 1, no e(contreat_ndropcells))"
  global pf = $pf + 1
}

* D1: the check drops the 5 cells, names the count, and reproduces the oracle
mkct
qui log using ames_d1.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id)
local d1rc = _rc
qui log close ames
scana5 ames_d1.txt "Caution: estimability checks found 5 `ctneedle'."
local d1msg = r(found)
cap erase ames_d1.txt
ctget
local d1att = r(att)
local d1ame = r(ame)
local d1N = e(N)
local d1ndc = e(contreat_ndropcells)
if `d1rc' == 0 & `d1msg' == 1 & `d1ndc' == 5 & `d1N' == 1750 & reldif(`d1ame', `d0ame') < 1e-10 & reldif(`d1att', `d0att') < 1e-10 dis "D1 ok"
else {
  dis as error "D1 FAIL: rc=`d1rc' caution=`d1msg' ndc=`d1ndc' N=`d1N' ame=`d1ame' (oracle `d0ame') att=`d1att' (oracle `d0att')"
  global pf = $pf + 1
}

* D2: safety(off) keeps the drop and silences the caution
mkct
qui log using ames_d2.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) safety(off)
local d2rc = _rc
qui log close ames
scana5 ames_d2.txt "`ctneedle'"
local d2msg = r(found)
cap erase ames_d2.txt
ctget
local d2ame = r(ame)
local d2ndc = e(contreat_ndropcells)
if `d2rc' == 0 & `d2msg' == 0 & `d2ndc' == 5 & reldif(`d2ame', `d0ame') < 1e-10 dis "D2 ok"
else {
  dis as error "D2 FAIL: rc=`d2rc' caution=`d2msg' ndc=`d2ndc' ame=`d2ame' (want the drop, no caution)"
  global pf = $pf + 1
}

* D3: contreatwithin rewrites the working safety value to off, but the caution reads the
* user's own value, so the drop is still announced
mkct
qui log using ames_d3.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) contreatwithin fe(id) cluster(id)
local d3rc = _rc
qui log close ames
scana5 ames_d3.txt "`ctneedle'"
local d3msg = r(found)
cap erase ames_d3.txt
local d3ndc = e(contreat_ndropcells)
if `d3rc' == 0 & `d3msg' == 1 & `d3ndc' == 5 dis "D3 ok"
else {
  dis as error "D3 FAIL: rc=`d3rc' caution=`d3msg' ndc=`d3ndc' (want the drop and the caution under contreatwithin)"
  global pf = $pf + 1
}

* D4: untreatedZero is exempt: its all-zero pre-treatment cells are the reference and stay
mkct
qui replace dose = dbase
qui replace dose = 0 if !post
qui log using ames_d4.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(untreatedZero) fe(id) cluster(id) esfixedbaseperiod esprelength(2) espostlength(2)
local d4rc = _rc
qui log close ames
scana5 ames_d4.txt "`ctneedle'"
local d4msg = r(found)
cap erase ames_d4.txt
local d4ndc = e(contreat_ndropcells)
local d4N = e(N)
if `d4rc' == 0 & `d4msg' == 0 & missing(`d4ndc') & `d4N' == 2000 dis "D4 ok"
else {
  dis as error "D4 FAIL: rc=`d4rc' caution=`d4msg' ndc=`d4ndc' N=`d4N' (want no drop under untreatedZero)"
  global pf = $pf + 1
}

* D5: bootstrap(standard) applies the drop in every replication (a replication that kept the
* cells would put its ame near .72 and inflate the bootstrap se far past .01); the caution
* prints once, for the observed run
mkct
qui log using ames_d5.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) bootstrap(standard) reps(20) rseed(5150)
local d5rc = _rc
qui log close ames
scand5 ames_d5.txt "`ctneedle'"
local d5msgn = r(n)
cap erase ames_d5.txt
ctget
local d5ame = r(ame)
local d5amese = r(amese)
local d5ndc = e(contreat_ndropcells)
if `d5rc' == 0 & `d5msgn' == 1 & `d5ndc' == 5 & reldif(`d5ame', `d0ame') < 1e-10 & `d5amese' > 0 & `d5amese' < .01 dis "D5 ok"
else {
  dis as error "D5 FAIL: rc=`d5rc' cautions=`d5msgn' ndc=`d5ndc' ame=`d5ame' amese=`d5amese' (want rc 0, one caution, the observed drop, a small real bootstrap se)"
  global pf = $pf + 1
}

* D6: randinf() completes with the drop applied on the observed run and in each rerandomization
mkct
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(i) randinf(shuffle) reps(20) rseed(5150)
local d6rc = _rc
ctget
local d6ame = r(ame)
local d6ndc = e(contreat_ndropcells)
if `d6rc' == 0 & `d6ndc' == 5 & reldif(`d6ame', `d0ame') < 1e-10 dis "D6 ok"
else {
  dis as error "D6 FAIL: rc=`d6rc' ndc=`d6ndc' ame=`d6ame' (want rc 0 and the observed drop)"
  global pf = $pf + 1
}

* D7: nothing to drop, nothing posted: a design with dose variation in every cell (the demo),
* and the all-constant design, which keeps the Group C outcome (ame voided, att reported)
* rather than losing every treated row
mkdemo
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) esf espre(2) espost(2)
local d7arc = _rc
local d7andc = e(contreat_ndropcells)
mkdemo
qui replace dose = 0.5 + 0.1*i
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) esf espre(2) espost(2)
local d7brc = _rc
local d7bndc = e(contreat_ndropcells)
ctget
local d7bame = r(ame)
local d7batt = r(att)
if `d7arc' == 0 & missing(`d7andc') & `d7brc' == 0 & missing(`d7bndc') & missing(`d7bame') & !missing(`d7batt') dis "D7 ok"
else {
  dis as error "D7 FAIL: rc=`d7arc'/`d7brc' ndc=`d7andc'/`d7bndc' all-constant ame=`d7bame' att=`d7batt'"
  global pf = $pf + 1
}

* D8: a dose written as zero before onset (the help's advice where the dose is not naturally
* defined) makes every pre-treatment cell of a treated unit constant at zero. Such cells are
* structural zeros, never dropped: under esfixedbaseperiod the run completes as before (a
* literal drop emptied the pretreatment block and died at margins with r(461)).
* With the unit fixed effects out, the dose control here is the sum of the treated cells' dose
* terms (the dose is zero before onset and fixed within the unit after), so one cell's term is
* dropped and the dose-term screen refuses the fit at the default setting (r(322), its message
* once); D8 to D10 hold that refusal, and under safety(off) what they held before
mkct
qui replace dose = dbase
qui replace dose = 0 if ttre < . & !post
qui log using ames_d8.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3)
local d8rcd = _rc
qui log close ames
scand5 ames_d8.txt "`ddneedle'"
local d8err = r(n)
cap erase ames_d8.txt
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3) safety(off)
local d8rc = _rc
local d8N = e(N)
local d8ndc = e(contreat_ndropcells)
ctget
local d8att = r(att)
if `d8rcd' == 322 & `d8err' == 1 & `d8rc' == 0 & `d8N' == 2000 & missing(`d8ndc') & !missing(`d8att') dis "D8 ok"
else {
  dis as error "D8 FAIL: default rc=`d8rcd' refusals=`d8err'; safety(off) rc=`d8rc' N=`d8N' ndc=`d8ndc' att=`d8att' (want r(322) once, then zero-dose pre cells kept, rc 0, N 2000)"
  global pf = $pf + 1
}

* D9: a constant NONZERO placeholder before onset (dose 1) leaves no pre-treatment cell with
* variation, so the pre-onset block keeps its cells (the per-block guard) and the pretreatment
* att is still reported
mkct
qui replace dose = dbase
qui replace dose = 1 if ttre < . & !post
qui log using ames_d9.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3)
local d9rcd = _rc
qui log close ames
scand5 ames_d9.txt "`ddneedle'"
local d9err = r(n)
cap erase ames_d9.txt
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3) safety(off)
local d9rc = _rc
local d9N = e(N)
local d9ndc = e(contreat_ndropcells)
local d9pre .
cap matrix d9W = e(wdidmainresults)
if _rc == 0 {
  local d9r = rownumb(d9W, "pretreatment:att")
  if `d9r' < . local d9pre = d9W[`d9r', 1]
  cap matrix drop d9W
}
if `d9rcd' == 322 & `d9err' == 1 & `d9rc' == 0 & `d9N' == 2000 & missing(`d9ndc') & !missing(`d9pre') dis "D9 ok"
else {
  dis as error "D9 FAIL: default rc=`d9rcd' refusals=`d9err'; safety(off) rc=`d9rc' N=`d9N' ndc=`d9ndc' pre att=`d9pre' (want r(322) once, then the pre block kept whole, rc 0)"
  global pf = $pf + 1
}

* D10: D8's zero pre-onset dose with group 3's post-onset dose constant at 1.2: the 5 post
* cells are dropped, the zero-dose pre cells stay
mkct
qui replace dose = 0 if ttre < . & !post
qui log using ames_d10.txt, text replace name(ames)
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3)
local d10rcd = _rc
qui log close ames
scand5 ames_d10.txt "`ddneedle'"
local d10err = r(n)
cap erase ames_d10.txt
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) fe(id) cluster(id) esfixedbaseperiod esprelength(3) espostlength(3) safety(off)
local d10rc = _rc
local d10ndc = e(contreat_ndropcells)
local d10N = e(N)
if `d10rcd' == 322 & `d10err' == 1 & `d10rc' == 0 & "`d10ndc'" == "5" & `d10N' == 1750 dis "D10 ok"
else {
  dis as error "D10 FAIL: default rc=`d10rcd' refusals=`d10err'; safety(off) rc=`d10rc' ndc=`d10ndc' N=`d10N' (want r(322) once, then the 5 post cells dropped and the zero pre cells kept)"
  global pf = $pf + 1
}

if $pf == 0 dis "AMESCREEN_ALL_PASS"
else dis as error "AMESCREEN_FAILS=$pf"
exit, clear

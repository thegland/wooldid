* test_preflight.do — certification of the granular-i caution + maxvar preflight and of
* the refusal of options that are not part of wooldid: poisexpresults and semielasticity;
* T1 pins that they are rejected by name. T1b pins three more refused options
* (cleanmatrices, suppresssgprimaryeffects, emptycellsoverride), T1c one more (ritci).
* Run from test/:  "<stata>" -e do test_preflight.do   -> expect PREFLIGHT_ALL_PASS

clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 813
set sortseed 813

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

* T5 and T5b need `clear mata' (set maxvar refuses without it). A gtools-free build appends
* Mata helpers to the ado, after the marker line below, that it cannot run without; that
* part alone is copied here and re-run after each set maxvar, so wooldid's own Mata kernels
* stay cleared there on every build. Without the marker the copy is empty and nothing is re-run.
tempfile wdxpart
mata:
cert_L = cat(st_local("REPO") + "/wooldidinstall/wooldid.ado")
cert_k = select(1::rows(cert_L), cert_L :== "* ======================== appended: wdx_mata.do ========================")
st_local("wdxn", strofreal(rows(cert_k)))
cert_f = fopen(st_local("wdxpart"), "w")
for (cert_i = (cert_k \ rows(cert_L))[1] + 1; cert_i <= rows(cert_L); cert_i++) fput(cert_f, cert_L[cert_i])
fclose(cert_f)
mata drop cert_L cert_k cert_f cert_i
end

global pf 0

cap program drop mkgran
program define mkgran
  args n
  clear
  set seed 813
  qui set obs `n'
  gen i = _n
  gen ttre = cond(mod(_n, 2) == 0, 6, .)
  qui expand 10
  bysort i: gen t = _n
  gen dose = exp(0.3*runiform())
  gen y = 0.02*i + 0.05*t + 0.4*(ttre < . & t >= ttre) + rnormal()
  sort i t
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

* ---- T1: the refused poisson-scale options are rejected by name (rc 198) ----
* Stata's own syntax parser raises 198 for an option not on the syntax line; this is
* the same r(198) clean break that fastcollapse gives. Both spellings are checked with
* AND without poisson, and both cases must give the same answer.
mkgran 30
local t1bad 0
foreach o in "poisexpresults" "poisson poisexpresults" "semielasticity" "poisson semielasticity" {
  cap wooldid y i t ttre, att `o'
  if _rc != 198 {
    dis as error "T1 FAIL: `o' -> rc " _rc " (wanted 198)"
    local t1bad = `t1bad' + 1
  }
}
if `t1bad' == 0 dis as result "T1 PASS: retired poisexpresults/semielasticity -> r(198) in all 4 forms"
else global pf = $pf + 1

* ---- T1b: cleanmatrices, suppresssgprimaryeffects and emptycellsoverride are rejected
* by name (rc 198). Stata's own parser raises 198 for an option not on the syntax line;
* the abbreviations clean and suppress are checked as well
local t1bbad 0
foreach o in "cleanmatrices" "clean" "suppresssgprimaryeffects" "suppress" "emptycellsoverride" {
  cap wooldid y i t ttre, att `o'
  if _rc != 198 {
    dis as error "T1b FAIL: `o' -> rc " _rc " (wanted 198)"
    local t1bbad = `t1bbad' + 1
  }
}
if `t1bbad' == 0 dis as result "T1b PASS: retired cleanmatrices/suppresssgprimaryeffects/emptycellsoverride -> r(198) in all 5 forms"
else global pf = $pf + 1

* ---- T1c: ritci is rejected by name (rc 198), typed alone and inside an otherwise valid
* randinf() command, so the 198 can come only from the name
local t1cbad 0
foreach o in "ritci" "cluster(i) randinf(shuffle) reps(20) rseed(1) ritci" {
  cap wooldid y i t ttre, att `o'
  if _rc != 198 {
    dis as error "T1c FAIL: `o' -> rc " _rc " (wanted 198)"
    local t1cbad = `t1cbad' + 1
  }
}
if `t1cbad' == 0 dis as result "T1c PASS: ritci -> r(198) in both forms"
else global pf = $pf + 1

* ---- T2: both dose-effect operators estimate: dydx (the default) and dyex
* (contreatelasticity) ----
use suite/data/continuous_control_compact.dta, clear
local t2bad 0
foreach v in dydx dyex {
  local t2el = cond("`v'" == "dyex", "contreatelasticity", "")
  ereturn clear
  cap wooldid y_positive_common cohort t ttre, att contreat(dose_common) contreatcontrols(basic) ///
      `t2el' safety(off)
  if _rc != 0 {
    dis as error "T2 FAIL: the `v' operator -> rc " _rc " (wanted 0)"
    local t2bad = `t2bad' + 1
  }
}
if `t2bad' == 0 dis as result "T2 PASS: dydx and dyex (contreatelasticity) estimate"
else global pf = $pf + 1

* ---- T3: more than 250 distinct i values -> many-levels caution, estimation proceeds ----
local granneedle "distinct values, which can severely slow wooldid and consume lots of memory."
mkgran 251
cap log close si89
qui log using si89_t3.txt, text replace name(si89)
cap noi wooldid y i t ttre, att
local rc3 = _rc
qui log close si89
scanlog si89_t3.txt "`granneedle'"
local f3 = r(found)
if `rc3' == 0 & `f3' == 1 dis as result "T3 PASS: 251-level i -> caution shown, run completes"
else {
  dis as error "T3 FAIL: rc = `rc3', caution found = `f3'"
  global pf = $pf + 1
}

* g5find <file> <needle>: r(found) is 1 when the needle occurs in the file once line breaks,
* spaces and the "> " continuation marks are removed from both, so a message the log wrapped
* still matches. Read only from logs closed before the call
cap program drop g5find
program define g5find, rclass
  args lf needle
  local h = fileread("`lf'")
  local h = subinstr(`"`macval(h)'"', char(13), "", .)
  local h = subinstr(`"`macval(h)'"', char(10), "", .)
  local h = subinstr(`"`macval(h)'"', ">", "", .)
  local h = subinstr(`"`macval(h)'"', " ", "", .)
  local n = subinstr(`"`needle'"', " ", "", .)
  return scalar found = strpos(`"`macval(h)'"', `"`n'"') > 0
end
* ---- T3b: the many-levels caution prints its full text, which points to treatment onset
* groups as i and to fe() ----
g5find si89_t3.txt "Caution: the cohort (i) variable i takes 251 distinct values, which can severely slow wooldid and consume lots of memory. Consider using treatment onset groups as your i variable, and specifying fe(i)."
local t3bnew = r(found)
if `t3bnew' == 1 dis as result "T3b PASS: the many-levels caution prints its full text"
else {
  dis as error "T3b FAIL: full caution text found = `t3bnew'"
  global pf = $pf + 1
}

* ---- T3c: the threshold is more than 250 distinct i values, never-treated values counted:
* 250 stays silent, 251 (T3) cautions ----
mkgran 250
qui log using si89_t3c.txt, text replace name(si89)
cap noi wooldid y i t ttre, att
local rc3c = _rc
qui log close si89
scanlog si89_t3c.txt "`granneedle'"
local f3c = r(found)
cap erase si89_t3c.txt
if `rc3c' == 0 & `f3c' == 0 & `rc3' == 0 & `f3' == 1 dis as result "T3c PASS: 250 levels silent, 251 levels caution"
else {
  dis as error "T3c FAIL: 250 levels rc=`rc3c' caution=`f3c'; 251 levels rc=`rc3' caution=`f3'"
  global pf = $pf + 1
}

* ---- T4: safety(off) suppresses the many-levels caution: 300 levels, above the threshold ----
mkgran 300
qui log using si89_t4.txt, text replace name(si89)
cap noi wooldid y i t ttre, att safety(off)
local rc4 = _rc
qui log close si89
scanlog si89_t4.txt "`granneedle'"
if `rc4' == 0 & r(found) == 0 dis as result "T4 PASS: safety(off) at 300 levels -> no caution, run completes"
else {
  dis as error "T4 FAIL: rc = `rc4', caution found = " r(found)
  global pf = $pf + 1
}

* ---- T5: maxvar preflight -> early r(907) with the raise-maxvar-or-reduce advice ----
* set maxvar refuses to run while data/matrices/stored estimates linger
clear
ereturn clear
estimates clear
matrix drop _all
clear mata
set maxvar 2500
if `wdxn' qui do "`wdxpart'"
* 300 treated cohorts x 5 post cells = 1500 treated cohort-by-period terms;
* demand = 1500*2 + 200 = 3200 > 2500 with real margin. the preflight charges two
* variables per treated cell plus a flat 200.
mkgran 600
qui log using si89_t5.txt, text replace name(si89)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic)
qui log close si89
local rc5 = _rc
scanlog si89_t5.txt "breach the current maxvar limit"
local f5a = r(found)
scanlog si89_t5.txt "Error: this specification will breach the current maxvar limit; at least 3200 variables are needed. Please either raise the maxvar limit or reduce the number of needed variables."
if `rc5' == 907 & `f5a' == 1 & r(found) == 1 dis as result "T5 PASS: maxvar preflight -> early r(907) + full error text"
else {
  dis as error "T5 FAIL: rc = `rc5' (wanted 907), demand line = `f5a', full error line = " r(found)
  global pf = $pf + 1
}
clear
ereturn clear
estimates clear
matrix drop _all
clear mata

* ---- T5b: the absorbing path's bound, both sides, at
* maxvar 2048. the preflight charges 2 per treated cell plus 200 there, a lower bound on the
* real demand, so it must never refuse a run that completes. on this design the real break at
* maxvar 2048 sits between 800 cells (runs) and 850 (reghdfe's own r(907)), measured.
* 160 treated cohorts x 5 post cells = 800 cells, demand 1800: the run must
* complete with no preflight refusal. 190 x 5 = 950 cells, demand 2100 > 2048: refused early ----
set maxvar 2048
if `wdxn' qui do "`wdxpart'"
mkgran 320
qui log using si89_t5b.txt, text replace name(si89)
cap noi wooldid y i t ttre, att
local rc5b = _rc
qui log close si89
scanlog si89_t5b.txt "breach the current maxvar limit"
local f5b = r(found)
cap erase si89_t5b.txt
mkgran 380
qui log using si89_t5b.txt, text replace name(si89)
cap noi wooldid y i t ttre, att
local rc5c = _rc
qui log close si89
scanlog si89_t5b.txt "breach the current maxvar limit"
local f5c = r(found)
cap erase si89_t5b.txt
if `rc5b' == 0 & `f5b' == 0 & `rc5c' == 907 & `f5c' == 1 dis as result "T5b PASS: absorbing path at maxvar 2048 - 800 cells run, 950 cells refused early"
else {
  dis as error "T5b FAIL: 800 cells rc = `rc5b' (wanted 0), preflight line = `f5b' (wanted 0); 950 cells rc = `rc5c' (wanted 907), preflight line = `f5c' (wanted 1)"
  global pf = $pf + 1
}
clear
ereturn clear
estimates clear
matrix drop _all
clear mata
set maxvar 20000

* ---- verdict ----
cap erase si89_t3.txt
cap erase si89_t4.txt
cap erase si89_t5.txt
if $pf == 0 dis as result "PREFLIGHT_ALL_PASS"
else dis as error "PREFLIGHT_FAILURES: $pf"
exit, clear

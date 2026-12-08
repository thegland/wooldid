* test_impvalues.do - the Ibragimov-Muller reference distribution in e().
* Run from test/: stata-mp -e do test_impvalues.do
* -> expect IMPVALUES_ALL_PASS
*
* Under impvalues every printed t, p and interval comes from a per-row ttest on t(q-1),
* where q is the number of clusters contributing to that row. e(df_r) carries the MINIMUM IM
* df across the reported rows, not the stage-1 regression's residual df, which can be larger
* (or missing, under poisson) and would then make a hand-run lincom, test or esttab report
* p-values too small and intervals too narrow against the table wooldid has just printed.
*
* I1  the printed p-values reproduce from e(df_r) when the df are common across rows
* I1b lincom agrees with the printed p and interval
* I2  a wide window makes the df not common: e(imdf_min)/e(imdf_max) bracket them and
*     e(df_r) is the minimum, so the posted reference is conservative, not exact, for the
*     rows that used a larger q
* I2b no footnote restates that under the table, live or on replay
* I3  the analytic df survives as hidden e(df_r_analytic)
* I5  e(df_r) is never missing, including on a degeneracy fixture
* I7  the header line names the Ibragimov-Muller p-values and the cluster variable, and the main
*     results title carries the equal-weighted-means suffix, live and on replay
* I6  the cluster geometry screen stands under every safety() setting: a cluster finer than i
*     and one crossing it are refused r(459) with and without safety(off), with the same
*     message; a cluster that nests the treated levels of i, beside a never-treated code that
*     spans it, runs
clear all
set more off
do "../wooldidinstall/wooldid.ado"
local fails 0

cap program drop scanIM
program define scanIM, rclass
  args lf needle
  * Stata wraps long display lines and continues them after "> "; rejoin before searching.
  * r(exact) counts the rejoined lines that equal the needle
  tempname fh
  local found 0
  local exact 0
  local acc
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 2) == "> " {
      * the continuation goes through its own local: an inline `=substr()' here appended nothing
      local cont = substr(`"`macval(line)'"', 3, .)
      local acc `"`macval(acc)'`macval(cont)'"'
    }
    else {
      if strpos(`"`macval(acc)'"', `"`needle'"') != 0 local found 1
      if `"`macval(acc)'"' == `"`needle'"' local ++exact
      local acc `"`macval(line)'"'
    }
    file read `fh' line
  }
  if strpos(`"`macval(acc)'"', `"`needle'"') != 0 local found 1
  if `"`macval(acc)'"' == `"`needle'"' local ++exact
  file close `fh'
  return scalar found = `found'
  return scalar exact = `exact'
end

* ---- I1 / I1b / I3: common degrees of freedom
use data/dta_binary.dta, clear
qui wooldid y i t ttre, att cluster(i) impvalues esprelength(2) espostlength(2)
local d1 = e(df_r)
local a1 = e(df_r_analytic)
local mn1 = e(imdf_min)
local mx1 = e(imdf_max)
matrix M1 = e(wdidmainresults)
local bad1 0
local n1 = rowsof(M1)
forval r = 1/`n1' {
  if M1[`r',2] < . & M1[`r',2] > 0 {
    local pr = 2*ttail(`d1', abs(M1[`r',1]/M1[`r',2]))
    if reldif(`pr', M1[`r',4]) > 1e-10 local ++bad1
  }
}
qui lincom main_att
local lp = r(p)
local llb = r(lb)
local lub = r(ub)
di "I1: df_r=`d1' analytic=`a1' imdf=[`mn1',`mx1'] rows checked=`n1' mismatches=`bad1' | lincom p=" %12.4e `lp' " vs printed " %12.4e M1[1,4] " lb=" %10.7f `llb' " vs " %10.7f M1[1,5]
if `d1' != 49 | `bad1' != 0 | `mn1' != 49 | `mx1' != 49 {
  di as error "I1 FAIL: e(df_r) does not reproduce the printed impvalues p-values (df_r=`d1', `bad1' mismatched row(s))"
  local ++fails
}
if reldif(`lp', M1[1,4]) > 1e-10 | abs(`llb' - M1[1,5]) > 1e-8 | abs(`lub' - M1[1,6]) > 1e-8 {
  di as error "I1b FAIL: lincom does not agree with the printed table"
  local ++fails
}
if `a1' != 79 {
  di as error "I3 FAIL: the stage-1 residual df is not preserved as e(df_r_analytic) (got `a1', want 79)"
  local ++fails
}

* ---- I2 / I2b: the degrees of freedom are not common across rows
use data/dta_binary.dta, clear
qui log using impv_i2.txt, text replace name(iv)
cap noi wooldid y i t ttre, att cluster(i) impvalues esprelength(6) espostlength(6)
local rc2 = _rc
local d2 = e(df_r)
local mn2 = e(imdf_min)
local mx2 = e(imdf_max)
matrix M2 = e(wdidmainresults)
cap noi wooldid
local rc2r = _rc
qui log close iv
scanIM impv_i2.txt "Ibragimov-Muller degrees of freedom are not common across the rows above"
local c2 = r(found)
scanIM impv_i2.txt "Main Results (Full Estimation Sample)"
local t2 = r(found)
* I7: the header line and the main results title, each the whole line, on the fit and the replay
scanIM impv_i2.txt "Wooldid Estimation for Outcome: y; Standard Errors: Ibragimov-Muller, cluster(i)"
local h7 = r(exact)
scanIM impv_i2.txt "Main Results (Full Estimation Sample): Equal-Weighted Means of Cluster-Level Estimates"
local m7 = r(exact)
cap erase impv_i2.txt
* rows that used the minimum q reproduce exactly under e(df_r); rows that used a larger q
* must NOT - that is what makes the posted value conservative rather than universal
local exact2 0
local loose2 0
forval r = 1/`=rowsof(M2)' {
  if M2[`r',2] < . & M2[`r',2] > 0 {
    local pr = 2*ttail(`d2', abs(M2[`r',1]/M2[`r',2]))
    if reldif(`pr', M2[`r',4]) < 1e-10 local ++exact2
    else if reldif(`pr', M2[`r',4]) > 1e-6 local ++loose2
  }
}
di "I2: rc=`rc2' (replay `rc2r') df_r=`d2' imdf=[`mn2',`mx2'] rows on the minimum=`exact2' rows on a larger q=`loose2' footnote=`c2' (want 0)"
if `rc2' != 0 | `mn2' != 24 | `mx2' != 49 | `d2' != 24 | `exact2' == 0 | `loose2' == 0 {
  di as error "I2 FAIL: the not-common-df case does not post the bracketing minimum (rc=`rc2' df_r=`d2' imdf=[`mn2',`mx2'] exact=`exact2' loose=`loose2')"
  local ++fails
}
if `c2' != 0 | `t2' != 1 | `rc2r' != 0 {
  di as error "I2b FAIL: the not-common-df footnote printed (`c2'), or the table or the replay did not (table `t2', replay rc `rc2r')"
  local ++fails
}

di "I7 header lines=`h7' main title lines=`m7' (want 2 each: fit and replay)"
if `h7' != 2 | `m7' != 2 {
  di as error "I7 FAIL: the impvalues header line or the main results title does not read as expected (header `h7', title `m7', want 2 each)"
  local ++fails
}

* ---- I5: never missing, including where the IM rows degenerate
use suite/data/dta_s_imdegen.dta, clear
cap qui wooldid y i t ttre, att cluster(clus) impvalues esprelength(1) espostlength(1)
local rc5 = _rc
local d5 = e(df_r)
di "I5: degeneracy fixture rc=`rc5' df_r=`d5'"
if `rc5' == 0 & (`d5' >= . | `d5' <= 0) {
  di as error "I5 FAIL: e(df_r) is missing or non-positive on the degeneracy fixture (got `d5')"
  local ++fails
}

* ---- I6: the cluster geometry screen. The admin panel's cohid holds 3 treated cohorts and one
* never-treated code; state (48) crosses it and fips (about 2,000 counties) is finer than it.
* A cohort-by-region i with the never-treated pooled under one code nests every treated level
* in cluster(region), so the screen, which counts treated rows only, lets it through
local ADMIN suite/data/dta_s_admin.dta
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(fips) impvalues
local r6a = _rc
use "`ADMIN'", clear
qui log using impv_i6.txt, text replace name(iv)
cap noi wooldid y cohid year ttre, att cluster(fips) impvalues safety(off)
local r6b = _rc
qui log close iv
scanIM impv_i6.txt "Error: impvalues cannot be used with cluster() variables finer than cohid"
local c6b = r(found)
cap erase impv_i6.txt
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) impvalues
local r6c = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) impvalues safety(off)
local r6d = _rc
use "`ADMIN'", clear
gen cohreg = cond(ttre == ., 1, (ttre - 2000)*10 + region)
cap qui wooldid y cohreg year ttre, att cluster(region) impvalues safety(off)
local r6e = _rc
di "I6 IM screen: finer rc=`r6a' (safety(off) `r6b', message `c6b') | crossing rc=`r6c' (safety(off) `r6d') | nested treated levels rc=`r6e'"
if `r6a' != 459 | `r6c' != 459 {
  di as error "I6a FAIL: a cluster finer than or crossing i was not refused under default safety (rc `r6a'/`r6c')"
  local ++fails
}
if `r6b' != 459 | `r6d' != 459 | `c6b' != 1 {
  di as error "I6b FAIL: safety(off) lifted the screen, or the refusal lost its message (rc `r6b'/`r6d', message `c6b')"
  local ++fails
}
if `r6e' != 0 {
  di as error "I6c FAIL: a cluster nesting every treated level of i was refused (rc `r6e')"
  local ++fails
}

if `fails' == 0 di as result "IMPVALUES_ALL_PASS"
else di as error "IMPVALUES_FAILS=`fails'"

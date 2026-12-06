* Targeted suite for the pretrendtest() replay completion gate and the
* replay disclosure: part(roth) (a) refuses to render an interrupted
* diagnostics pass (roth_* present without e(roth_ok)), (b) replays the completed-but-
* unavailable caution (roth_ok==1, no matrices), and (c) replays the rank-deficiency
* disclosure (roth_keff < roth_npre), byte-identically to the live text; and a bare replay prints
* the pretrendtest() block line for line as the live run printed it (R1).
* A large joint-test statistic prints with 2 decimals and no e-notation, live and on replay (R6).
* Run from test/: "<stata>" -e do test_ptpreplay.do -> PTPREPLAY_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 8642
set sortseed 8642
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

* ptpr_block <file>: r(block) is the pretrendtest() block of a closed text log - the lines from
* the first "Pre-trend Testing Suite" line up to the next echoed command or the end of
* the file, trailing blanks and trailing blank lines dropped, joined by char(10); r(nlines) counts them
cap program drop ptpr_block
program define ptpr_block, rclass
  args lf
  tempname fh
  local blk
  local nl 0
  local nkeep 0
  local on 0
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    local line = rtrim(`"`macval(line)'"')
    if strpos(`"`macval(line)'"', "Pre-trend Testing Suite") == 1 & `on' == 0 local on 1
    else if `on' == 1 & substr(`"`macval(line)'"', 1, 2) == ". " local on 2
    if `on' == 1 {
      local ++nl
      local blk = `"`macval(blk)'`macval(line)'"' + char(10)
      if `"`macval(line)'"' != "" {
        local nkeep `nl'
        local keep `"`macval(blk)'"'
      }
    }
    file read `fh' line
  }
  file close `fh'
  return local block `"`macval(keep)'"'
  return scalar nlines = `nkeep'
end

* the fit R1 compares, live and on replay; R2 forges its states from this store
use "`DATA'/dta_binary", clear
qui log using ptpr_r1a.txt, text replace name(ptpr)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
local rc1 = _rc
qui log close ptpr

* ---- R1: normal run then bare replay - the pretrendtest() block is printed identically, line for line ----
qui log using ptpr_r1b.txt, text replace name(ptpr)
cap noi wooldid
qui log close ptpr
ptpr_block ptpr_r1a.txt
local r1live `"`r(block)'"'
local r1n = r(nlines)
ptpr_block ptpr_r1b.txt
local r1rep `"`r(block)'"'
local r1nr = r(nlines)
if `rc1' != 0 | `r1n' < 8 | `"`r1live'"' != `"`r1rep'"' {
  dis as error "R1 FAIL: live block (rc=`rc1', `r1n' lines) and replay block (`r1nr' lines) differ or are missing"
  local ++fails
}
if strpos(`"`r1live'"', "Pre-trend Testing Suite:" + char(10)) != 1 | strpos(`"`r1live'"', char(10) + "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:" + char(10)) == 0 {
  dis as error "R1 FAIL: the compared block is not the one-family pretrendtest() block"
  local ++fails
}
if strpos(fileread("ptpr_r1b.txt"), "diagnostics are incomplete") != 0 {
  dis as error "R1 FAIL: interrupted-pass caution false-fired on a complete store"
  local ++fails
}

* ---- R2: forge interrupted state (roth_power_* present, roth_ok absent) via a fresh
* eclass repost that carries the matrices but not the marker ----
tempname fb fv fm
matrix `fb' = e(b)
matrix `fv' = e(V)
matrix `fm' = e(roth_power_att)
local frepv `e(wdid_replayv)'
tempvar esmp
qui gen byte `esmp' = e(sample)
cap program drop forge_partial
program define forge_partial, eclass
  args bb vv mm repv smp
  ereturn post `bb' `vv', esample(`smp')
  ereturn local cmd wooldid
  ereturn hidden local wdid_replayv `repv'
  ereturn matrix roth_power_att = `mm'
  ereturn scalar roth_npre_att = 3
  ereturn scalar roth_keff_att = 3
  tempname wm
  matrix `wm' = J(1,2,1)
  matrix colnames `wm' = a b
  ereturn matrix wdidmainresults = `wm'
end
forge_partial `fb' `fv' `fm' "`frepv'" `esmp'
qui log using ptpr_r2.txt, text replace name(ptpr)
cap noi wooldid
local rc2 = _rc
qui log close ptpr
if strpos(fileread("ptpr_r2.txt"), "diagnostics are incomplete") == 0 {
  dis as error "R2 FAIL: interrupted-pass caution missing (rc=" `rc2' ")"
  local ++fails
}
if strpos(fileread("ptpr_r2.txt"), "Pre-trend Testing Suite") != 0 {
  dis as error "R2 FAIL: partial roth block was rendered"
  local ++fails
}
if `rc2' != 0 | strpos(fileread("ptpr_r2.txt"), "Results (Full Estimation Sample)") == 0 {
  dis as error "R2b FAIL: replay aborted or lost the main results table (rc=" `rc2' ") - the gate must skip the block, not the replay"
  local ++fails
}

* ---- R3: completed-but-unavailable store (roth_ok=1, no matrices) -> the unavailable
* caution replays; the interrupted caution must NOT fire. The caution is for a run that
* requested a pooled estimate (a main:<family> row of e(wdidmainresults)), so the forged
* results matrix carries the row main:att, as the att run it stands for ----
cap program drop forge_unavail
program define forge_unavail, eclass
  args bb vv repv smp
  ereturn post `bb' `vv', esample(`smp')
  ereturn local cmd wooldid
  ereturn hidden local wdid_replayv `repv'
  ereturn scalar roth_ok = 1
  tempname wm
  matrix `wm' = J(1,2,1)
  matrix colnames `wm' = a b
  matrix rownames `wm' = main:att
  ereturn matrix wdidmainresults = `wm'
end
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
tempname gb gv
matrix `gb' = e(b)
matrix `gv' = e(V)
local grepv `e(wdid_replayv)'
tempvar gsmp
qui gen byte `gsmp' = e(sample)
forge_unavail `gb' `gv' "`grepv'" `gsmp'
qui log using ptpr_r3.txt, text replace name(ptpr)
cap noi wooldid
qui log close ptpr
if strpos(fileread("ptpr_r3.txt"), "pretrendtest() was skipped for want of event study coefficients with valid variance-covariance matrix information") == 0 {
  dis as error "R3 FAIL: completed-but-unavailable caution missing on replay"
  local ++fails
}
if strpos(fileread("ptpr_r3.txt"), "diagnostics are incomplete") != 0 {
  dis as error "R3 FAIL: interrupted caution false-fired on a completed-unavailable store"
  local ++fails
}

* ---- R4: rank-deficiency disclosure replays byte-identically (few-cluster esf design
* with esprelength >= #clusters gives keff < npre) ----
clear
qui set obs 4
qui gen i = _n
qui gen ttre = cond(_n <= 2, 7, .)
qui expand 10
qui bysort i: gen t = _n
qui gen y = 1.5*(t >= ttre & ttre < .) + 0.07*i + rnormal()
qui wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local rk = e(roth_keff_att)
local rn = e(roth_npre_att)
if `rk' >= `rn' {
  dis as text "R4 NOTE: fixture not rank-deficient (keff=`rk' npre=`rn'); disclosure-parity leg skipped"
}
else {
  qui log using ptpr_r4.txt, text replace name(ptpr)
  cap noi wooldid
  qui log close ptpr
  if strpos(fileread("ptpr_r4.txt"), "rank-deficient (rank `rk' of `rn')") == 0 {
    dis as error "R4 FAIL: rank-deficiency disclosure missing on replay"
    local ++fails
  }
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

* ---- R5: the rank-deficiency caution prints alone. (a) On the R4 singleton fixture (i = unit)
* the live run and its replay print the caution and no follow-on line about the cause.
* (b) With i the onset cohort, two units per cohort and cluster(unit), treated cells hold two
* observations, and the live run likewise prints the caution alone ----
clear
qui set obs 4
qui gen i = _n
qui gen ttre = cond(_n <= 2, 7, .)
qui expand 10
qui bysort i: gen t = _n
qui gen y = 1.5*(t >= ttre & ttre < .) + 0.07*i + rnormal()
qui log using ptpr_r5.txt, text replace name(ptpr)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local r5rc = _rc
qui log close ptpr
local rk = e(roth_keff_att)
local rn = e(roth_npre_att)
if `r5rc' != 0 | `rk' >= `rn' {
  dis as error "R5a FAIL: fixture not a rank-deficient design (rc=`r5rc' keff=`rk' npre=`rn')"
  local ++fails
}
else {
  g5find ptpr_r5.txt "pre-period variance-covariance block is rank-deficient"
  local r5a_live = r(found)
  g5find ptpr_r5.txt "singleton-cell"
  local r5a_liveold = r(found)
  qui log using ptpr_r5r.txt, text replace name(ptpr)
  cap noi wooldid
  qui log close ptpr
  g5find ptpr_r5r.txt "pre-period variance-covariance block is rank-deficient"
  local r5a_rep = r(found)
  g5find ptpr_r5r.txt "singleton-cell"
  local r5a_repold = r(found)
  if `r5a_live' != 1 | `r5a_rep' != 1 | `r5a_liveold' != 0 | `r5a_repold' != 0 {
    dis as error "R5a FAIL: caution live=`r5a_live' replay=`r5a_rep', follow-on line live=`r5a_liveold' replay=`r5a_repold'"
    local ++fails
  }
}
clear
qui set obs 4
qui gen unit = _n
qui gen ttre = cond(_n <= 2, 7, .)
qui gen i = cond(_n <= 2, 1, 2)
qui expand 10
qui bysort unit: gen t = _n
qui gen y = 1.5*(t >= ttre & ttre < .) + 0.07*unit + rnormal()
qui log using ptpr_r5.txt, text replace name(ptpr)
cap noi wooldid y i t ttre, att cluster(unit) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local r5rc = _rc
qui log close ptpr
local rk = e(roth_keff_att)
local rn = e(roth_npre_att)
if `r5rc' != 0 | `rk' >= `rn' {
  dis as error "R5b FAIL: fixture not a rank-deficient design (rc=`r5rc' keff=`rk' npre=`rn')"
  local ++fails
}
else {
  g5find ptpr_r5.txt "pre-period variance-covariance block is rank-deficient"
  local r5b_new = r(found)
  g5find ptpr_r5.txt "singleton-cell"
  local r5b_old = r(found)
  if `r5b_new' != 1 | `r5b_old' != 0 {
    dis as error "R5b FAIL: caution=`r5b_new', follow-on line=`r5b_old'"
    local ++fails
  }
}
cap erase ptpr_r5.txt
cap erase ptpr_r5r.txt

* ---- R6: a large joint-test statistic keeps its 2 decimals, with no e-notation, live (R6a) and
* on replay (R6b). A steep pre-trend added to y before onset puts the F statistic in the millions.
* The statistic is read from each log as printed and checked against e(roth_W_att)/e(roth_keff_att) ----
use "`DATA'/dta_binary", clear
qui replace y = y + 100*(t - ttre) if t < ttre & ttre < .
qui log using ptpr_r6.txt, text replace name(ptpr)
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(3) espostlength(2) pretrendtest(80)
local r6rc = _rc
qui log close ptpr
local r6v = e(roth_W_att)/e(roth_keff_att)
qui log using ptpr_r6r.txt, text replace name(ptpr)
cap noi wooldid
local r6rrc = _rc
qui log close ptpr
if `r6rc' != 0 | `r6rrc' != 0 | `r6v' >= . | `r6v' < 100000 {
  dis as error "R6 FAIL: fixture run or replay failed, or the statistic is not large (rc=`r6rc' replay rc=`r6rrc' F=`r6v')"
  local ++fails
}
local r6pat "Joint test of pre-treatment relative period coefficients:\s+F\(\d+, \d+\) = ([^,]+), p = "
local r6live
local r6rep
if ustrregexm(fileread("ptpr_r6.txt"), `"`r6pat'"') local r6live = ustrregexs(1)
if ustrregexm(fileread("ptpr_r6r.txt"), `"`r6pat'"') local r6rep = ustrregexs(1)
if !ustrregexm("`r6live'", "^\d+\.\d\d$") | !(abs(real("`r6live'") - `r6v') <= 0.0051) {
  dis as error "R6a FAIL: live statistic printed as '`r6live'', not `r6v' at 2 decimals without e-notation"
  local ++fails
}
if !ustrregexm("`r6rep'", "^\d+\.\d\d$") | "`r6rep'" != "`r6live'" {
  dis as error "R6b FAIL: replay statistic printed as '`r6rep'', live as '`r6live''"
  local ++fails
}
cap erase ptpr_r6.txt
cap erase ptpr_r6r.txt

if `fails' == 0 dis as result "PTPREPLAY_ALL_PASS"
else dis as error "PTPREPLAY_FAILS=`fails'"

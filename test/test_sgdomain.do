* Targeted suite for the subgroup sign-screen domain harmonization: the
* negative-sg check moved from wooldid_validate (raw if-domain, no markout knowledge)
* into the worker beside the integer screen, on `ifstatement & internal-ttre < .`.
* S7-S9 pin the partial-labelling screen in wooldid_sgdom; S11 its digit-length caution.
* Run from test/: "<stata>" -e do test_sgdomain.do -> SGDOM_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 24680
set sortseed 24680
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

cap program drop mksg
program define mksg
  use "data/dta_binary", clear
end

* ---- S1: no false positive - sg=-1 confined to one missing-y treated-period row:
* rc 0 (not r(411)) and bit-identical to the run with that row deleted ----
tempname B1 B2
mksg
qui su i if ttre < . & t >= ttre, meanonly
local i0 = r(min)
qui su t if ttre < . & t >= ttre & i == `i0', meanonly
local t0 = r(min)
qui replace y = . if i == `i0' & t == `t0'
qui replace sg = -1 if i == `i0' & t == `t0'
qui count if sg == -1
local npoison = r(N)
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 0 | `npoison' == 0 {
  dis as error "S1 FAIL: rc=" _rc " npoison=" `npoison' " (expected rc 0 on poisoned markout row)"
  local ++fails
}
else {
  matrix `B1' = e(b)
  mksg
  qui drop if i == `i0' & t == `t0'
  qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
  matrix `B2' = e(b)
  if mreldif(`B1', `B2') != 0 {
    dis as error "S1 FAIL: poisoned-markout-row twin not bit-identical, mreldif=" mreldif(`B1', `B2')
    local ++fails
  }
}

* ---- S2: sg=-1 on a live treated-post row still errors r(411) ----
mksg
qui replace sg = -1 if ttre < . & t >= ttre & _n < 50
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 411 {
  dis as error "S2 FAIL: live treated-post negative sg rc=" _rc " (expected 411)"
  local ++fails
}

* ---- S3: sg=-1 on a live PRE-onset row of a treated unit still errors r(411)
* (the SG pre-trend margins consume pre-onset rows; the t>=ttre domain would miss this) ----
mksg
qui replace sg = -1 if ttre < . & t < ttre & _n < 300
qui count if sg == -1
local npre = r(N)
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 411 | `npre' == 0 {
  dis as error "S3 FAIL: pre-onset negative sg rc=" _rc " npre=" `npre' " (expected 411)"
  local ++fails
}

* ---- S4: newly-tolerated class certification - sg=-1 confined to never-treated rows
* runs rc 0 bit-identical to the same run with sg=. on those rows ----
tempname B4 B5
mksg
qui replace sg = -1 if ttre >= . & mod(i, 7) == 0
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
matrix `B4' = e(b)
mksg
qui replace sg = . if ttre >= . & mod(i, 7) == 0
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
matrix `B5' = e(b)
if mreldif(`B4', `B5') != 0 {
  dis as error "S4 FAIL: never-treated sg=-1 vs sg=. twins differ, mreldif=" mreldif(`B4', `B5')
  local ++fails
}

* ---- S5: doubly-bad value (sg = -1.5) on a live treated-post row: negative message
* fires first (sign screen precedes the integer screen) ----
mksg
qui log using sgdom_s5.txt, text replace name(sgd)
qui replace sg = -1.5 if ttre < . & t >= ttre & _n < 50
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
local rc5 = _rc
qui log close sgd
if `rc5' != 411 {
  dis as error "S5 FAIL: doubly-bad sg rc=" `rc5' " (expected 411)"
  local ++fails
}
else if strpos(fileread("sgdom_s5.txt"), "contains negative values") == 0 {
  dis as error "S5 FAIL: negative-message-first precedence lost for doubly-bad values"
  local ++fails
}

* ---- S6: clean sg run unchanged (screen is domain-relaxation only) ----
mksg
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 0 {
  dis as error "S6 FAIL: clean sg run rc=" _rc
  local ++fails
}

* ---- S7-S9: the partial-labelling screen. A treated unit labelled on some of its
* in-sample rows and missing on others that carry a treatment dummy is refused r(459)
* under default safety (S7) and proceeds with the caution under safety(off) (S8). Unit 1
* (onset 2005, sg 2) loses its label on 2005 and 2006, relative periods 0 and 1, so 2 rows.
* Passing shapes (S9), all under default safety: fully labelled, a wholly unlabelled
* treated unit, and labels missing on some rows of never-treated units only ----
cap program drop sglog
program define sglog, rclass
  * run wooldid ${SGCMD} on the data in memory under a named log; return the rc, and leave
  * the log text, batch-wrap continuations removed, in the string scalar SGLOG
  args logf
  qui log using `logf', text replace name(sgd)
  cap noi wooldid ${SGCMD}
  local rc = _rc
  qui log close sgd
  scalar SGLOG = subinstr(subinstr(fileread("`logf'"), char(13), "", .), char(10) + "> ", "", .)
  cap erase `logf'
  return scalar rc = `rc'
end
local perr "Error: the subgroup variable sg is missing for some in-sample row(s) of treated units of i that carry a subgroup value on their other rows"
local pcau "Caution: treated cohorts of i are partially assigned to subgroups; the subgroup variable sg is missing on 2 in-sample row(s) of cohorts which have at least some observations assigned a subgroup value."
local pany "that carry a subgroup value on their other rows"
local pany2 "are partially assigned to subgroups"

mksg
qui replace sg = . if i == 1 & inlist(t, 2005, 2006)
global SGCMD y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) subgroups(sg)
sglog sgdom_s7.txt
if r(rc) != 459 | strpos(SGLOG, "`perr'") == 0 {
  dis as error "S7 FAIL: partially labelled treated unit rc=" r(rc) " (expected 459 with the partial-labelling error)"
  local ++fails
}

mksg
qui replace sg = . if i == 1 & inlist(t, 2005, 2006)
global SGCMD y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
sglog sgdom_s8.txt
if r(rc) != 0 | strpos(SGLOG, "`pcau'") == 0 {
  dis as error "S8 FAIL: partially labelled treated unit under safety(off) rc=" r(rc) " (expected 0 with the partial-labelling caution on 2 rows)"
  local ++fails
}

foreach shape in full unlabelled nevertreated {
  mksg
  if "`shape'" == "unlabelled" qui replace sg = . if i == 1
  if "`shape'" == "nevertreated" qui replace sg = . if ttre >= . & mod(i, 7) == 0 & t >= 2008
  global SGCMD y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) subgroups(sg)
  sglog sgdom_s9.txt
  if r(rc) != 0 | strpos(SGLOG, "`pany'") > 0 | strpos(SGLOG, "`pany2'") > 0 {
    dis as error "S9 FAIL: passing shape `shape' rc=" r(rc) " (expected 0 with no partial-labelling message)"
    local ++fails
  }
}
global SGCMD
scalar drop SGLOG

* ---- S10: the within-cell and split-unit screens run once, on the observed run, not in every
* replication. Like the onset, many-levels and maxvar
* screens and the partial-labelling screen above, they skip replication mode
* (`rm'): a replication cannot newly trip them (the bootstrap re-id leg makes i finer, and
* randinf()'s own screen refuses every design unit whose subgroup varies within a cluster).
* wooldid_sgdom is called directly, as the worker calls it, on a split unit (unit 1 moves from
* its subgroup to another from 2007) and on a within-cell split (unit 1's post-onset rows
* doubled with the copy in another subgroup): r(459) on the observed run (S10a, S10c), rc 0
* in replication mode (S10b, S10d). S10e-f: end to end, both engines still refuse the
* split-unit data on the observed run
mksg
qui gen relt = cond(ttre < ., t - ttre, 0)
qui replace sg = cond(sg == 1, 2, 1) if i == 1 & t >= 2007
cap noi wooldid_sgdom , sg(sg) ivar(i) tvar(t) ttrevar(ttre) ifs(1) relt(relt)
local s10a = _rc
cap noi wooldid_sgdom , sg(sg) ivar(i) tvar(t) ttrevar(ttre) ifs(1) relt(relt) rm(1)
local s10b = _rc
mksg
qui gen relt = cond(ttre < ., t - ttre, 0)
qui expand 2 if i == 1 & t >= ttre, generate(s10dup)
qui replace sg = cond(sg == 1, 2, 1) if s10dup
cap noi wooldid_sgdom , sg(sg) ivar(i) tvar(t) ttrevar(ttre) ifs(1) relt(relt)
local s10c = _rc
cap noi wooldid_sgdom , sg(sg) ivar(i) tvar(t) ttrevar(ttre) ifs(1) relt(relt) rm(1)
local s10d = _rc
mksg
qui replace sg = cond(sg == 1, 2, 1) if i == 1 & t >= 2007
cap wooldid y i t ttre, att cluster(i) subgroups(sg) bootstrap(standard) reps(5) rseed(1)
local s10e = _rc
cap wooldid y i t ttre, att cluster(i) subgroups(sg) randinf(shuffle) reps(20) rseed(1)
local s10f = _rc
dis "S10 info: split unit observed=`s10a' replication=`s10b'; within-cell observed=`s10c' replication=`s10d'; bootstrap=`s10e' randinf=`s10f'"
if `s10a' != 459 | `s10c' != 459 | `s10e' != 459 | `s10f' != 459 {
  dis as error "S10 FAIL: a subgroup screen no longer refuses on the observed run"
  local ++fails
}
if `s10b' != 0 | `s10d' != 0 {
  dis as error "S10 FAIL: the within-cell or split-unit screen still runs in replication mode"
  local ++fails
}

* ---- S11: the digit-length caution. Subgroup values 8 digits long print the one-line caution
* and nothing more; 7-digit values (without makecfxplotsbysg) print nothing ----
local dlcau "Caution: the subgroup variable takes values up to 8 digits long, which can make wooldid fail with an invalid-name error; recode it to smaller integers."
local dlany "digits long, which can make wooldid fail"
foreach w in 8 7 {
  mksg
  qui replace sg = sg + 10^(`w'-1)
  global SGCMD y i t ttre, att cluster(i) subgroups(sg)
  sglog sgdom_s11.txt
  local s11cau_`w' = strpos(SGLOG, "`dlcau'") > 0
  local s11any_`w' = strpos(SGLOG, "`dlany'") > 0
  local s11old_`w' = strpos(SGLOG, "If wooldid crashes") > 0
}
global SGCMD
scalar drop SGLOG
dis "S11 info: 8 digits caution=`s11cau_8' old line=`s11old_8'; 7 digits any=`s11any_7'"
if !`s11cau_8' | `s11old_8' | `s11any_7' | `s11old_7' {
  dis as error "S11 FAIL: the digit-length caution must print alone at 8 digits and not at 7"
  local ++fails
}

if `fails' == 0 dis as result "SGDOM_ALL_PASS"
else dis as error "SGDOM_FAILS=`fails'"

* Targeted suite for randinf() with a cluster() other than the cohort variable i. The program
* accepts three designs: (1) the cluster variable is i (same name): nothing is checked or
* rebuilt; (2) every level of i lies inside one cluster (a coarser cluster, or i under another
* name): nothing is rebuilt and e(ri_irebuilt) is 0; (3) every cluster lies inside one level of
* i and i is the treatment-onset grouping: (a) i constant within each cluster, (b1) the onset
* constant within each level of i, with no level mixing treated and never-treated rows, (b2) one
* level of i per treatment onset, the never-treated free to hold several (untreated cohorts).
* Anything else is refused r(459) with one message. In case (3) each replication rebuilds i
* from the onsets (or, with several untreated cohorts, the cohort codes) it drew, so ttre is
* single-valued within the rebuilt i by construction and a unit cannot straddle two onsets in
* one draw, and e(ri_irebuilt) is 1.
* Covered here: the refusal and its message on designs that are none of the three (Q1a, Q1d,
* Q9c, Q9d), that it does not pre-empt the no-never-treated design rejection (Q1e), the
* subgroups() refusal where i is rebuilt (Q2a), that a cluster finer than i runs (Q2c), that
* nothing is checked or posted at cluster() = i (Q1a3, Q1b, Q3, Q8), that nothing is rebuilt
* under i in another name (Q1a5, Q3b, Q9a), the column-set/denominator integrity of the
* accumulator (Q4), that the exact test's enumeration completes under the rebuild path (Q5),
* that the onset-to-cohort map is right, read off the replications that drew the observed
* assignment (Q5c), that a row whose i is missing stays out of every replication as it stays
* out of the observed run (Q5d, Q9e), the companions (Q6), that the check reads an onset after
* the last period as never-treated under a finer cluster() (Q7a) and that a never-treated group
* split over levels of i is rebuilt as untreated cohorts, each keeping its number of clusters
* (Q7b), that the check judges only rows with a non-missing i (Q9), and that a treatment-onset
* cohort with no row with a non-missing i is refused when i is rebuilt (Q10). wooldid_rirun
* itself runs no map check; Q5 below says why no column-set check could, and Q5c is the check
* that can.
* Run from test/:  "<stata>" -e do test_rifineclus.do   -> expect RIFINECLUS_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 13579
set sortseed 13579
do "../wooldidinstall/wooldid.ado"
global pf 0

cap program drop xrc
program define xrc
  args label want got
  if `got' != `want' {
    dis as error "`label' FAIL: rc=`got' (expected `want')"
    global pf = $pf + 1
  }
end

cap program drop xok
program define xok
  args label cond
  if `cond' != 1 {
    dis as error "`label' FAIL"
    global pf = $pf + 1
  }
  else dis as result "`label' PASS"
end

* the refusal of a design that is none of the three. It is 263 characters, longer than the
* 255-character log line, so a log is searched for it with its line breaks removed: Stata's
* line-wrap breaks ("> " at the start of a continuation line) and the paragraph breaks of
* wooldid's messages (a 4-column continuation, read as one space)
local R15 "Error: for randomization inference, one of the following must hold: (1) the cluster variable is the cohort variable i, (2) all cohorts i are contained within clusters, or (3) clusters are contained within cohorts i and cohorts represent treatment onset groupings."
cap program drop inlog
program define inlog
  * c_local inlog_hit 1 when the text log `file' holds `text', else 0
  args file text
  local hit = strpos(subinstr(subinstr(subinstr(fileread("`file'"), char(13), "", .), char(10) + "> ", "", .), char(10) + "    ", " ", .), `"`text'"') > 0
  c_local inlog_hit `hit'
end

* fixture: nclus units in 3 onset cohorts (onset 5, onset 7, never-treated), np periods.
*   i     = the unit, the level at which onset is randomized  -> cluster()
*   icoh  = the onset grouping, one level per distinct ttre   -> i
*   icoh2 = a relabelling of icoh (same partition, other codes)
*   icohbad = icoh with the never-treated split in two (two untreated cohorts)
*   sg    = a unit-level subgroup
cap program drop mkfc
program define mkfc
  args nclus ntr np eff
  clear
  set seed 4321
  set sortseed 4321
  qui set obs `nclus'
  qui gen i = _n
  qui gen u = runiform()
  sort u
  qui gen ttre = cond(_n <= `ntr', 5, cond(_n <= 2*`ntr', 7, .))
  sort i
  qui gen icoh = cond(ttre == 5, 1, cond(ttre == 7, 2, 3))
  qui gen icoh2 = icoh*7 + 3
  qui gen icohbad = cond(icoh == 3 & mod(i, 2) == 0, 4, icoh)
  qui gen sg = mod(i, 2)
  qui gen a = rnormal()
  qui expand `np'
  qui bysort i: gen t = _n
  qui gen y = a + .1*t + rnormal()
  if `eff' != 0 qui replace y = y + `eff'*(t >= ttre & ttre < .)
  drop a u
  sort i t
end

local ESO esprelength(2) espostlength(2)
local PO randinf(shuffle) reps(99) rseed(4242)

*=============================================================== Q1 the check
mkfc 12 3 10 0
qui gen double cl = i
qui gen double clh = i*10 + (t > 5)

* Q1a: i finer than the onset grouping (the unit itself) under a cluster() finer than i (each
* unit's first and last five periods): a level of i spans two clusters, so not (2); (a) and (b1)
* hold, but several i share an onset, so (b2) fails and the map has no unique image
qui log using pfc_q1a.txt, text replace name(q1)
cap noi wooldid y i t ttre, att cluster(clh) `ESO' `PO'
local rc1a = _rc
qui log close q1
xrc "Q1a i finer than the onset grouping, cluster() finer than i" 459 `rc1a'
inlog pfc_q1a.txt "`R15'"
xok "Q1a2 the refusal is the cluster-design check's" `inlog_hit'
cap erase pfc_q1a.txt
* Q1a3: at cluster() = i the same i is not checked: it runs and posts no e(ri_irebuilt)
cap noi qui wooldid y i t ttre, att cluster(i) `ESO' `PO'
local rc1a3 = _rc
xrc "Q1a3 the same i at cluster() = i" 0 `rc1a3'
if `rc1a3' == 0 xok "Q1a4 nothing rebuilt or posted at cluster() = i" `=("`e(ri_irebuilt)'" == "")'
* Q1a5: the same i with cluster() a copy of it under another name: every level of i lies in one
* cluster, case (2): it runs, nothing is rebuilt, and e(ri_irebuilt) is posted as 0
cap noi qui wooldid y i t ttre, att cluster(cl) `ESO' `PO'
local rc1a5 = _rc
xrc "Q1a5 the same i, cluster() a copy of it" 0 `rc1a5'
if `rc1a5' == 0 xok "Q1a6 nothing rebuilt under i in another name, e(ri_irebuilt) 0" `=("`e(ri_irebuilt)'" == "0")'

* Q1b: the never-treated split across two levels of i, at cluster() = i: not checked, runs
cap noi qui wooldid y icohbad t ttre, att cluster(icohbad) `ESO' `PO'
local rc1b = _rc
xrc "Q1b never-treated split across levels of i, at cluster() = i" 0 `rc1b'
if `rc1b' == 0 xok "Q1b2 nothing rebuilt or posted at cluster() = i" `=("`e(ri_irebuilt)'" == "")'

* Q1c: the honest case runs
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' `PO'
xrc "Q1c i IS the onset grouping, cluster finer" 0 `=_rc'

* Q1d: safety(off) does NOT buy past the check - it is a mechanical precondition
* (Q1a's design)
qui log using pfc_q1d.txt, text replace name(q1)
cap noi wooldid y i t ttre, att cluster(clh) `ESO' `PO' safety(off)
local rc1d = _rc
qui log close q1
xrc "Q1d safety(off) does not bypass the check" 459 `rc1d'
inlog pfc_q1d.txt "`R15'"
xok "Q1d2 the refusal under safety(off) is the cluster-design check's" `inlog_hit'
cap erase pfc_q1d.txt

* Q1e: a design with NO never-treated units. wooldid refuses such a design outright -
* a documented design rejection (r459), not a degeneracy - and the cohort check, which passes
* here, must not change WHICH refusal fires.
* The check runs before the data setup that rejects the design, so an over-broad one would
* replace an informative message with its own; assert the same return code and the data-setup
* message at cluster() = i and under a finer cluster.
* This is also why the rebuild's reserved never-treated code (the branch taken when the
* design sample holds no never-treated rows) is unreachable in practice: the observed run
* never reaches the replication loop on such a design.
mkfc 12 6 10 0
local ds1e "Error: cannot find at least one of a treated time period for any treated units or sufficient untreated periods for treated units."
qui log using pfc_q1e.txt, text replace name(q1)
cap noi wooldid y icoh t ttre, att cluster(icoh) `ESO' `PO'
local rce1 = _rc
qui log close q1
local mse1 = strpos(fileread("pfc_q1e.txt"), "`ds1e'") > 0
qui log using pfc_q1e.txt, text replace name(q1)
cap noi wooldid y icoh t ttre, att cluster(i) `ESO' `PO'
local rce2 = _rc
qui log close q1
local mse2 = strpos(fileread("pfc_q1e.txt"), "`ds1e'") > 0
inlog pfc_q1e.txt "`R15'"
local r15e2 = `inlog_hit'
cap erase pfc_q1e.txt
dis "Q1e no never-treated: rc at cluster() = i `rce1' (data-setup message `mse1'), under a finer cluster `rce2' (data-setup message `mse2', cohort-check message `r15e2')"
xok "Q1e the cohort check does not pre-empt the no-never-treated design rejection" `=(`rce1' == 459 & `rce2' == 459 & `mse1' & `mse2' & !`r15e2')'
mkfc 12 3 10 0

*=============================================================== Q2 subgroups(), and a finer cluster
* Q2a: subgroups() is refused where i is rebuilt, under a cluster() finer than i (the onset-constancy check would
* fire r411 in every replication)
qui log using pfc_q2a.txt, text replace name(q2)
cap noi wooldid y icoh t ttre, att cluster(i) subgroups(sg) `ESO' `PO'
local rc2a = _rc
qui log close q2
xrc "Q2a subgroups() refused under a cluster() finer than i" 198 `rc2a'
xok "Q2a2 the refusal names subgroups()" `=(strpos(fileread("pfc_q2a.txt"), "Error: randinf() with a cluster variable other than the cohort variable is not compatible with subgroups().") > 0)'
cap erase pfc_q2a.txt

* Q2c: a cluster finer than i runs with no option: the check is automatic
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' `PO'
xrc "Q2c finer clustering runs" 0 `=_rc'

*=============================================================== Q3 cluster() at i, and its relabelling
* cluster() at i: the straddling problem does not arise, so nothing is checked or rebuilt and
* e(ri_irebuilt) is not posted
cap noi qui wooldid y icoh t ttre, att cluster(icoh) `ESO' `PO'
local r3a = _rc
xrc "Q3 setup" 0 `r3a'
if `r3a' == 0 xok "Q3c e(ri_irebuilt) is absent at cluster() = i" `=("`e(ri_irebuilt)'" == "")'
* Q3b: icoh2, the same partition as i under another name and other codes: every level of i lies
* in one cluster, case (2), so nothing is rebuilt and e(ri_irebuilt) is posted as 0
cap noi qui wooldid y icoh t ttre, att cluster(icoh2) `ESO' `PO'
local r3b = _rc
xrc "Q3b setup (cluster() a relabelling of i)" 0 `r3b'
if `r3b' == 0 xok "Q3b e(ri_irebuilt) is 0 where the rebuild is a no-op" `=("`e(ri_irebuilt)'" == "0")'

*=============================================================== Q4 accumulator integrity
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' `PO'
xrc "Q4 setup" 0 `=_rc'
if _rc == 0 {
  tempname PN4 PP4
  matrix `PN4' = e(ri_n)
  matrix `PP4' = e(ri_p)
  local K4 = colsof(`PN4')
  local bad 0
  local nlive 0
  forval k = 1/`K4' {
    if `PN4'[1, `k'] != 99 local ++bad
    if `PP4'[1, `k'] < . {
      local ++nlive
      if `PP4'[1, `k'] < 0 | `PP4'[1, `k'] > 1 local ++bad
    }
  }
  dis "Q4 columns=`K4' live p=`nlive' bad=`bad' completed=" e(ri_completed) " failed=" e(ri_failed)
  xok "Q4a e(ri_n) equals reps() on EVERY accumulated column" `=(`bad' == 0 & `K4' > 0)'
  xok "Q4b every reported p is a live number in [0,1]" `=(`nlive' == `K4')'
  xok "Q4c no replication failed" `=(e(ri_completed) == 99 & e(ri_failed) == 0)'
  xok "Q4d the rebuild actually ran" `=(e(ri_irebuilt) == 1)'
}
else {
  dis as error "Q4 FAIL (VACUOUS): the run failed"
  global pf = $pf + 1
}

*=============================================================== Q5 an enumeration
* completes under the rebuild path. riexact enumerates every assignment; the observed one's
* column is filled from the comparator rather than fitted, and every other column runs on an i
* regrouped by the onsets it drew, so the leg pins that each of them estimates.
* This leg does not catch a wrong onset-to-cohort map, and wooldid_rirun runs no such check
* either. No column-set check could do it: no accumulated e(b) column name embeds an i code,
* so a wrong map reproduces the column set exactly and changes only the numbers. Q5c checks
* the numbers.
mkfc 6 2 10 0
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' randinf(shuffle) riexact rseed(31)
xrc "Q5 setup (riexact, cluster finer than i)" 0 `=_rc'
if _rc == 0 {
  dis "Q5 enumerated=" e(ri_reps) " completed=" e(ri_completed)
  xok "Q5b the enumeration completed" `=(e(ri_completed) == e(ri_reps) & e(ri_failed) == 0)'
}
else {
  dis as error "Q5 FAIL (VACUOUS): the riexact run failed"
  global pf = $pf + 1
}

*=============================================================== Q5c the onset-to-cohort map
* The check Q5 cannot make. A replication that draws the observed assignment must rebuild the
* observed i, so it reproduces the observed estimates exactly; a map that merged two cohorts,
* or sent a cohort to another one's code, changes that replication's numbers while keeping
* every column. Five clusters (two treated at 4, one at 6, two never treated) give 30
* assignments, so 240 sampled replications draw the observed one several times; risave()
* carries each replication's drawn onsets and its estimates, and its _rep 0 row the observed
* ones. Every replication whose drawn onsets equal row 0's must match row 0 at reldif 0. The run
* is in fast mode (fastnose), so the observed row is a fit of the same kind as a replication's.
* (A mutation that merged the two treated cohorts in wooldid_riirb fails this leg.)
clear
set seed 515
set sortseed 515
qui set obs 5
qui gen unit = _n
qui gen ttre = cond(_n <= 2, 4, cond(_n == 3, 6, .))
qui expand 8
qui bysort unit: gen t = _n
qui gen y = 2*(t >= ttre & ttre < .) + 0.2*unit + rnormal()
qui egen long icoh = group(ttre), missing
cap erase pfc_q5c.dta
cap noi qui wooldid y icoh t ttre, att cluster(unit) randinf(shuffle) reps(240) rseed(77) risave(pfc_q5c) fastnose
local rc5c = _rc
xrc "Q5c setup (sampled, cluster finer than i, risave())" 0 `rc5c'
if `rc5c' == 0 {
  local reb5c = e(ri_irebuilt)
  preserve
  use pfc_q5c, clear
  sort _rep
  qui ds onset_*
  local ov5c `r(varlist)'
  qui gen byte q5same = 1
  foreach v of local ov5c {
    qui su `v' if _rep == 0, meanonly
    if missing(r(mean)) qui replace q5same = 0 if !missing(`v')
    else qui replace q5same = 0 if `v' != r(mean)
  }
  qui count if q5same & _rep > 0
  local hit5c = r(N)
  qui ds _rep q5same onset_*, not
  local bv5c
  foreach v in `r(varlist)' {
    if substr("`v'", 1, 3) != "se_" local bv5c `bv5c' `v'
  }
  * read in Mata, so no number passes through a decimal local; a missing cell must be missing
  * on both sides (reldif would not see it)
  local d5c .
  local m5c .
  if `hit5c' > 0 {
    mata: q5X = st_data(., tokens(st_local("bv5c")), "q5same"); q5r = J(rows(q5X), 1, st_data(1, tokens(st_local("bv5c"))))
    mata: st_local("d5c", strofreal(max(reldif(q5X, q5r)))); st_local("m5c", strofreal(sum((q5X :>= .) :!= (q5r :>= .))))
  }
  restore
  dis "Q5c observed-assignment replications=`hit5c' columns=`: word count `bv5c'' max reldif against the observed row=`d5c' missing-pattern mismatches=`m5c'"
  xok "Q5c1 the rebuild ran and the observed assignment was drawn" `=(`reb5c' == 1 & `hit5c' >= 1)'
  xok "Q5c2 every replication at the observed assignment reproduces the observed estimates exactly" `=(`hit5c' >= 1 & `d5c' == 0 & `m5c' == 0)'
}
cap erase pfc_q5c.dta

*=============================================================== Q5d rows whose i is missing
* Q5c's design with icoh missing on rows of the onset-4 cohort, rows the observed run
* drops. A replication drops them too, so every replication that draws the observed assignment
* reproduces the observed estimates exactly, as in Q5c. Q5d1 puts the missing rows in the
* middle of the cohort; Q5d2 also makes one of them the cohort's first row in the data, the row
* the rebuild's onset-to-i map is read from. In fast mode, as Q5c.
cap program drop pfcq5d
program define pfcq5d
  args q
  clear
  set seed 515
  set sortseed 515
  qui set obs 5
  qui gen unit = _n
  qui gen ttre = cond(_n <= 2, 4, cond(_n == 3, 6, .))
  qui expand 8
  qui bysort unit: gen t = _n
  qui gen y = 2*(t >= ttre & ttre < .) + 0.2*unit + rnormal()
  qui egen long icoh = group(ttre), missing
  qui replace icoh = . if (unit == 1 & t == 5) | (unit == 2 & inlist(t, 2, 6))
  if `q' == 2 qui replace icoh = . if unit == 1 & t == 1
  sort unit t
  cap erase pfc_q5d.dta
  cap noi qui wooldid y icoh t ttre, att cluster(unit) randinf(shuffle) reps(240) rseed(77) risave(pfc_q5d) fastnose
  local rc5d = _rc
  xrc "Q5d`q' setup (rows with a missing i)" 0 `rc5d'
  if `rc5d' == 0 {
    local reb5d = e(ri_irebuilt)
    local n5d = e(N)
    preserve
    use pfc_q5d, clear
    sort _rep
    qui ds onset_*
    local ov5d `r(varlist)'
    qui gen byte q5same = 1
    foreach v of local ov5d {
      qui su `v' if _rep == 0, meanonly
      if missing(r(mean)) qui replace q5same = 0 if !missing(`v')
      else qui replace q5same = 0 if `v' != r(mean)
    }
    qui count if q5same & _rep > 0
    local hit5d = r(N)
    qui ds _rep q5same onset_*, not
    local bv5d
    foreach v in `r(varlist)' {
      if substr("`v'", 1, 3) != "se_" local bv5d `bv5d' `v'
    }
    local d5d .
    local m5d .
    if `hit5d' > 0 {
      mata: q5X = st_data(., tokens(st_local("bv5d")), "q5same"); q5r = J(rows(q5X), 1, st_data(1, tokens(st_local("bv5d"))))
      mata: st_local("d5d", strofreal(max(reldif(q5X, q5r)))); st_local("m5d", strofreal(sum((q5X :>= .) :!= (q5r :>= .))))
    }
    restore
    dis "Q5d`q' observed N=`n5d' observed-assignment replications=`hit5d' max reldif against the observed row=`d5d' missing-pattern mismatches=`m5d'"
    xok "Q5d`q'a the rebuild ran, the observed run dropped the rows with a missing i and the observed assignment was drawn" `=(`reb5d' == 1 & `n5d' == 37 - (`q' == 2) & `hit5d' >= 1)'
    xok "Q5d`q'b every replication at the observed assignment reproduces the observed estimates exactly" `=(`hit5d' >= 1 & `d5d' == 0 & `m5d' == 0)'
  }
  cap erase pfc_q5d.dta
end
pfcq5d 1
pfcq5d 2

*=============================================================== Q6 the companions compose
mkfc 12 3 10 0
qui gen str = 1 + (i > 6)

* Q6a: ristrata() - the generator is constrained, the rebuild is downstream of it
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' randinf(shuffle) reps(99) ///
    ristrata(str) rseed(77)
xrc "Q6a ristrata() composes" 0 `=_rc'
if _rc == 0 {
  tempname PN6
  matrix `PN6' = e(ri_n)
  local bad 0
  forval k = 1/`=colsof(`PN6')' {
    if `PN6'[1, `k'] != 99 local ++bad
  }
  xok "Q6a2 ristrata(): every column keeps its full denominator" `=(`bad' == 0)'
}

* Q6b: ritstat - the side benefit. At cluster() = i the help cautions that the
* studentized statistic is unprotected because the cluster-robust se cannot see the treated
* cells' variance; a finer cluster is what makes it informative, so it must at least run
cap noi qui wooldid y icoh t ttre, att cluster(i) `ESO' `PO' ritstat
xrc "Q6b ritstat with cluster() below i" 0 `=_rc'
if _rc == 0 xok "Q6b2 ritstat completed every replication" `=(e(ri_completed) == 99 & e(ri_failed) == 0)'

* Q6c: randinf(probabilities) - the one method whose drawn onset LEVEL SET can be a strict
* subset of the observed one, so the rebuilt i can have fewer levels in a replication. The
* accumulator must still keep every column: the level set of i moves the per-replication
* ESTIMAND (att_i averages over the cohorts the draw produced), not the column names
local PP (ttre 5 7 .)
forval c = 1/12 {
  local PP `PP' (`c' .25 .25 .5)
}
cap noi qui wooldid y icoh t ttre, att att_i cluster(i) `ESO' randinf(probabilities) ///
    reps(100) riprobs(`PP') rseed(9)
xrc "Q6c randinf(probabilities) composes" 0 `=_rc'
if _rc == 0 {
  tempname PN6c
  matrix `PN6c' = e(ri_n)
  local bad 0
  forval k = 1/`=colsof(`PN6c')' {
    if `PN6c'[1, `k'] != 100 local ++bad
  }
  dis "Q6c columns=" colsof(`PN6c') " short=`bad' completed=" e(ri_completed)
  xok "Q6c2 probabilities: a shrinking level set of i costs no accumulator column" `=(`bad' == 0)'
}

*=============================================================== Q7 onsets after the last period
* The randomization design reads an onset after the last period as never-treated
* (test_randinf.do P13), and under a cluster() finer than i, where the rebuild keys on that
* design onset, the cohort check reads it too. Fixture: 16 units x t = 1..10, units 1-4 first
* treated at 6, 5-8 at 12, 9-16 never treated; cluster() is the unit, finer than i.
*   icoha = 1 for onset 6, 2 for the late adopters and the never-treated together
*   icohb = 1 for onset 6, 2 for the late adopters, 3 for the never-treated
cap program drop mkfclate
program define mkfclate
  clear
  set seed 2468
  set sortseed 2468
  qui set obs 16
  qui gen i = _n
  qui gen double ttre = cond(_n <= 4, 6, cond(_n <= 8, 12, .))
  qui gen icoha = cond(ttre == 6, 1, 2)
  qui gen icohb = cond(ttre == 6, 1, cond(ttre == 12, 2, 3))
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = 1.5*(t >= ttre & ttre < .) + 0.1*i + rnormal()
end

* Q7a: icoha is the design's onset grouping, so it runs, the rebuild engages, and the count is
* the design's 16!/(4!12!) = 1,820
mkfclate
cap noi qui wooldid y icoha t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(71)
local rc7 = _rc
xrc "Q7a late adopters pooled with the never-treated in i" 0 `rc7'
if `rc7' == 0 xok "Q7a2 rebuild engaged over the 1,820 design assignments" `=(e(ri_irebuilt) == 1 & e(ri_npossible) == 1820 & e(ri_completed) == 20)'

* Q7b: icohb splits the design's never-treated rows over two levels of i, two untreated
* cohorts: it runs, and the unit of assignment is the cohort. The shuffle permutes the
* cluster-level cohort codes, so the count is 16!/(4!4!8!) = 900,900, and in every
* replication each cohort keeps its number of clusters (4, 4, 8) and cohort 1 carries onset 6,
* the untreated cohorts no onset. risave() writes the drawn cohort codes as cohort_<cluster>,
* row 0 the observed ones
mkfclate
cap erase pfc_q7b.dta
cap noi qui wooldid y icohb t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(71) risave(pfc_q7b)
local rc7b = _rc
xrc "Q7b late adopters in their own level of i" 0 `rc7b'
if `rc7b' == 0 {
  local reb7b = e(ri_irebuilt)
  local np7b = e(ri_npossible)
  local nc7b = e(ri_completed)
  preserve
  use pfc_q7b, clear
  sort _rep
  local bad7b 0
  local nco7b 0
  forval c = 1/16 {
    cap confirm variable cohort_`c' onset_`c'
    if _rc {
      local ++bad7b
      continue
    }
    local ++nco7b
    * row 0 is the observed cohort; a cohort-1 draw carries onset 6, an untreated one none
    if cohort_`c'[1] != cond(`c' <= 4, 1, cond(`c' <= 8, 2, 3)) local ++bad7b
    qui count if (cohort_`c' == 1 & onset_`c' != 6) | (cohort_`c' != 1 & !missing(onset_`c')) | !inlist(cohort_`c', 1, 2, 3)
    local bad7b = `bad7b' + r(N)
  }
  if `nco7b' == 16 {
    qui egen byte n7b1 = anycount(cohort_*), values(1)
    qui egen byte n7b2 = anycount(cohort_*), values(2)
    qui count if n7b1 != 4 | n7b2 != 4
    local bad7b = `bad7b' + r(N)
  }
  local nr7b = _N
  restore
  dis "Q7b rebuilt=`reb7b' npossible=`np7b' completed=`nc7b' risave rows=`nr7b' cohort columns=`nco7b' bad=`bad7b'"
  xok "Q7b2 rebuilt as cohorts over the 900,900 assignments of cohort codes" `=(`reb7b' == 1 & `np7b' == 900900 & `nc7b' == 20)'
  xok "Q7b3 every replication keeps each cohort's number of clusters and its onset" `=(`nr7b' == 21 & `nco7b' == 16 & `bad7b' == 0)'
}
cap erase pfc_q7b.dta

*=============================================================== Q8 onsets after the last period at cluster() = i
* At cluster() = i nothing is checked or rebuilt. Q7's fixture with cluster() at i, so each
* cluster is one cohort.
* Q8a: icohb gives the late adopters their own level of i: it runs and posts no e(ri_irebuilt)
mkfclate
cap noi qui wooldid y icohb t ttre, att cluster(icohb) randinf(shuffle) reps(20) rseed(71)
local rc8a = _rc
xrc "Q8a late adopters in their own level of i at cluster() = i" 0 `rc8a'
if `rc8a' == 0 xok "Q8a2 nothing rebuilt or posted at cluster() = i" `=("`e(ri_irebuilt)'" == "")'

* Q8b: icoha pools the late adopters with the never-treated in one level of i, which the onsets
* as given split in two: at cluster() = i this is not checked, and it runs
mkfclate
qui log using pfc_q8b.txt, text replace name(q8)
cap noi wooldid y icoha t ttre, att cluster(icoha) randinf(shuffle) reps(20) rseed(71)
local rc8 = _rc
qui log close q8
xrc "Q8b late adopters pooled with the never-treated in i at cluster() = i" 0 `rc8'
inlog pfc_q8b.txt "`R15'"
xok "Q8b2 no cluster-design refusal, nothing rebuilt or posted at cluster() = i" `=(`inlog_hit' == 0 & "`e(ri_irebuilt)'" == "")'
cap erase pfc_q8b.txt

*=============================================================== Q9 rows whose i is missing, at the check
* The cluster-design check judges only the rows with a non-missing i, the only rows the observed
* run can estimate on. On dta_binary, i is set missing on units 3 and 17 (onset 2005) and 40
* (onset 2008) at t = 2004; cluster() is cl, a copy of the unit id. Taken together those three
* rows would be one level of i straddling three clusters and two onsets.
cap program drop pfcq9
program define pfcq9
  args v
  use data/dta_binary, clear
  qui gen double cl = i
  if "`v'" == "i" qui replace i = . if inlist(cl, 3, 17, 40) & t == 2004
  else {
    qui egen long icoh = group(ttre), missing
    qui replace icoh = . if inlist(cl, 3, 17, 40) & t == 2004
  }
  sort cl t
end
local E9 esprelength(2) espostlength(2)
* Q9a: i the unit, cluster() its copy (case (2) on the rows with an i): runs, nothing rebuilt, on
* the rows the run without randinf() estimates on
pfcq9 i
cap noi qui wooldid y i t ttre, att cluster(cl) `E9'
local rc9a0 = _rc
local n9a0 = e(N)
tempname B9a0 B9a1
if `rc9a0' == 0 matrix `B9a0' = e(b)
cap noi qui wooldid y i t ttre, att cluster(cl) `E9' randinf(shuffle) reps(8) rseed(11)
local rc9a = _rc
xrc "Q9a randinf() with rows whose i is missing" 0 `rc9a'
if `rc9a' == 0 & `rc9a0' == 0 {
  matrix `B9a1' = e(b)
  * the observed run's estimates agree with the plain run's to rounding (bit for bit on this
  * design)
  mata: st_local("eq9a", strofreal(cols(st_matrix("`B9a0'")) == cols(st_matrix("`B9a1'")) & max(reldif(st_matrix("`B9a0'"), st_matrix("`B9a1'"))) < 1e-12))
  dis "Q9a N without randinf()=`n9a0' with=" e(N) " rebuilt=" e(ri_irebuilt) " completed=" e(ri_completed) " failed=" e(ri_failed)
  xok "Q9a2 same rows and estimates as without randinf(), nothing rebuilt, every replication completed" `=(`n9a0' == 957 & e(N) == 957 & "`eq9a'" == "1" & e(ri_irebuilt) == 0 & e(ri_completed) == 8 & e(ri_failed) == 0)'
}
* Q9b: i the onset grouping, cluster() the unit: runs, on the same rows
pfcq9 icoh
cap noi qui wooldid y icoh t ttre, att cluster(cl) `E9'
local rc9b0 = _rc
local n9b0 = e(N)
cap noi qui wooldid y icoh t ttre, att cluster(cl) `E9' randinf(shuffle) reps(8) rseed(11)
local rc9b = _rc
xrc "Q9b i the onset grouping with rows whose i is missing" 0 `rc9b'
if `rc9b' == 0 & `rc9b0' == 0 {
  dis "Q9b N without randinf()=`n9b0' with=" e(N) " rebuilt=" e(ri_irebuilt) " completed=" e(ri_completed) " failed=" e(ri_failed)
  xok "Q9b2 same rows as without randinf(), rebuilt, every replication completed" `=(`n9b0' == 957 & e(N) == 957 & e(ri_irebuilt) == 1 & e(ri_completed) == 8 & e(ri_failed) == 0)'
}
* Q9c, Q9d: the check still refuses on rows WITH an i. Q9c adds to Q9a's data a row of unit 5 in
* a cluster of its own, so that level of i straddles two clusters (not case (2)) and i, the unit,
* is not the onset grouping (not case (3)); Q9d adds to Q9b's data a row of the onset-2008 cohort
* carrying the onset-2005 cohort's i code, so cluster 41 holds two levels of i (not case (2),
* not (3)(a))
pfcq9 i
qui replace cl = 999 if i == 5 & t == 2010
qui log using pfc_q9c.txt, text replace name(q9c)
cap noi wooldid y i t ttre, att cluster(cl) `E9' randinf(shuffle) reps(8) rseed(11)
local rc9c = _rc
qui log close q9c
inlog pfc_q9c.txt "`R15'"
xok "Q9c a unit with an i straddling two clusters is still refused, by the cluster-design check" `=(`rc9c' == 459 & `inlog_hit')'
cap erase pfc_q9c.txt
pfcq9 icoh
qui su icoh if ttre == 2005, meanonly
qui replace icoh = r(min) if cl == 41 & t == 2010
qui su ttre if cl == 41, meanonly
local q9dok = (r(min) == 2008 & r(max) == 2008)
qui log using pfc_q9d.txt, text replace name(q9d)
cap noi wooldid y icoh t ttre, att cluster(cl) `E9' randinf(shuffle) reps(8) rseed(11)
local rc9d = _rc
qui log close q9d
inlog pfc_q9d.txt "`R15'"
xok "Q9d a level of i spanning two onsets on rows with an i is still refused, by the cluster-design check" `=(`q9dok' == 1 & `rc9d' == 459 & `inlog_hit')'
cap erase pfc_q9d.txt
* Q9e: the replications drop the rows the observed run drops. Q5d's five-cluster design with
* icoh missing on one row of the onset-4 cohort, one of the onset-6 cohort and one
* never-treated row: every replication that draws the observed assignment reproduces the
* observed estimates exactly (fast mode, as Q5c)
clear
set seed 515
set sortseed 515
qui set obs 5
qui gen unit = _n
qui gen ttre = cond(_n <= 2, 4, cond(_n == 3, 6, .))
qui expand 8
qui bysort unit: gen t = _n
qui gen y = 2*(t >= ttre & ttre < .) + 0.2*unit + rnormal()
qui egen long icoh = group(ttre), missing
qui replace icoh = . if (unit == 1 & t == 5) | (unit == 3 & t == 5) | (unit == 4 & t == 3)
sort unit t
cap erase pfc_q9e.dta
cap noi qui wooldid y icoh t ttre, att cluster(unit) randinf(shuffle) reps(240) rseed(77) risave(pfc_q9e) fastnose
local rc9e = _rc
xrc "Q9e setup (rows with a missing i in three onset groups)" 0 `rc9e'
if `rc9e' == 0 {
  local reb9e = e(ri_irebuilt)
  local n9e = e(N)
  preserve
  use pfc_q9e, clear
  sort _rep
  qui ds onset_*
  local ov9e `r(varlist)'
  qui gen byte q9same = 1
  foreach v of local ov9e {
    qui su `v' if _rep == 0, meanonly
    if missing(r(mean)) qui replace q9same = 0 if !missing(`v')
    else qui replace q9same = 0 if `v' != r(mean)
  }
  qui count if q9same & _rep > 0
  local hit9e = r(N)
  qui ds _rep q9same onset_*, not
  local bv9e
  foreach v in `r(varlist)' {
    if substr("`v'", 1, 3) != "se_" local bv9e `bv9e' `v'
  }
  local d9e .
  local m9e .
  if `hit9e' > 0 {
    mata: q9X = st_data(., tokens(st_local("bv9e")), "q9same"); q9r = J(rows(q9X), 1, st_data(1, tokens(st_local("bv9e"))))
    mata: st_local("d9e", strofreal(max(reldif(q9X, q9r)))); st_local("m9e", strofreal(sum((q9X :>= .) :!= (q9r :>= .))))
  }
  restore
  dis "Q9e observed N=`n9e' observed-assignment replications=`hit9e' max reldif against the observed row=`d9e' missing-pattern mismatches=`m9e'"
  xok "Q9e2 the rebuild ran, the observed run dropped the three rows and the observed assignment was drawn" `=(`reb9e' == 1 & `n9e' == 37 & `hit9e' >= 1)'
  xok "Q9e3 every replication at the observed assignment reproduces the observed estimates exactly" `=(`hit9e' >= 1 & `d9e' == 0 & `m9e' == 0)'
}
cap erase pfc_q9e.dta

*=============================================================== Q10 a cohort with no i
* Where i is rebuilt (case (3), here a cluster() finer than i), randinf() refuses a design in
* which some treatment-onset cohort has no row with a non-missing i: the rebuild has no i code
* for that cohort. On dta_binary with icoh missing on every row of the onset-2005 cohort the
* refusal names onset 2005 and nothing is estimated.
* The never-treated are not a cohort: Q10b blanks icoh on every never-treated row instead, and
* this refusal does not fire there
use data/dta_binary, clear
qui egen long icoh = group(ttre), missing
qui replace icoh = . if ttre == 2005
sort i t
ereturn clear
qui log using pfc_q10.txt, text replace name(q10)
cap noi wooldid y icoh t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(8) rseed(11)
local rc10 = _rc
qui log close q10
local cmd10 "`e(cmd)'"
local n10 = e(N)
xrc "Q10a a cohort with no row with an i is refused" 459 `rc10'
xok "Q10a2 the refusal names the onset, and nothing is estimated" `=(strpos(fileread("pfc_q10.txt"), "Error: randinf() requires at least one row with a non-missing i in every treatment-onset cohort (onset 2005 has none).") > 0 & "`cmd10'" == "" & `n10' >= .)'
cap erase pfc_q10.txt
use data/dta_binary, clear
qui egen long icoh = group(ttre), missing
qui replace icoh = . if ttre >= .
sort i t
qui log using pfc_q10b.txt, text replace name(q10b)
cap noi wooldid y icoh t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(8) rseed(11)
local rc10b = _rc
qui log close q10b
dis "Q10b rc=`rc10b'"
xok "Q10b the never-treated are not a cohort" `=(strpos(fileread("pfc_q10b.txt"), "in every treatment-onset cohort") == 0)'
cap erase pfc_q10b.txt

if $pf == 0 dis as result "RIFINECLUS_ALL_PASS"
else dis as error "RIFINECLUS_FAILS=$pf"

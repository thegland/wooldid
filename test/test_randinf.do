* Targeted suite for randomization inference (randinf()): validation gates (P6*), the engine's
* exact/sampled/strata inference (P1-P4), its e() surface and additivity (P7, P11),
* cautions (P8), replay (P9), and determinism (P10); onsets after the last period (P13);
* failing replications and the 20% monitor, including its late-crossing caution (P14); a
* failed loop keeps the caller's e(), and under safety(off) a run with few or no completed
* replications finishes (P15); all-or-nothing replications (P16); a riexact run with one
* completed assignment (P17); an element the observed run did not estimate (P18); the plot
* cells' short-draw count (P19).
* Run from test/:  "<stata>" -e do test_randinf.do   -> expect RANDINF_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 13579
set sortseed 13579
local DATA "data"
do "../wooldidinstall/wooldid.ado"

local fails 0

* the tie rule the hand reconstructions rank with: a draw within wdp1_tol(s) = 1e-12*|s| of
* the value s it is ranked against counts as equal to it (wooldid_tietol's rule, with its
* literal width, so a change to the engine's width is not absorbed here)
mata:
real scalar wdp1_tol(real scalar s) return(1e-12*abs(s))
end

* helper: expect a given rc
cap program drop xrc
program define xrc
  args label want got
  if `got' != `want' {
    dis as error "`label' FAIL: rc=`got' (expected `want')"
    global pf = $pf + 1
  }
end
global pf 0

use "`DATA'/dta_binary", clear

* ---- P6a: randinf() suboptions without randinf() are refused; reps() with neither engine gets
* the bootstrap options' stray refusal ----
cap wooldid y i t ttre, att cluster(i) reps(50)
xrc P6a1 198 _rc
cap wooldid y i t ttre, att cluster(i) riexact
xrc P6a2 198 _rc
cap wooldid y i t ttre, att cluster(i) ritstat
xrc P6a3 198 _rc

* ---- P6b: incompatible inference modes ----
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50) impvalues
xrc P6b1 198 _rc

* ---- P6c: reps/exact arithmetic. An omitted reps() runs 100 rerandomizations ----
cap wooldid y i t ttre, att cluster(i) randinf(shuffle)
xrc P6c1 0 _rc
if _rc == 0 & (e(ri_reps) != 100 | e(ri_completed) + e(ri_failed) != 100) {
  dis as error "P6c1 FAIL: randinf(shuffle) without reps() ran " e(ri_completed) "+" e(ri_failed) " of " e(ri_reps) " (want 100)"
  global pf = $pf + 1
}
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50) riexact
xrc P6c2 198 _rc
cap wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(50)
xrc P6c3 198 _rc
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50) riprobs((ttre 5 .) (1 .5 .5))
xrc P6c4 198 _rc
cap wooldid y i t ttre, att cluster(i) randinf(nonsense) reps(50)
xrc P6c5 198 _rc

* ---- P6d: randomization unit must be a single cluster variable: no cluster() and a
* multi-way cluster() are refused r(198), each with its own message ----
qui log using ri_p6d.txt, text replace name(pm)
cap noi wooldid y i t ttre, att randinf(shuffle) reps(50)
local rc6d1 = _rc
qui log close pm
xrc P6d1 198 `rc6d1'
if strpos(fileread("ri_p6d.txt"), "Error: randinf() requires cluster().") == 0 | strpos(fileread("ri_p6d.txt"), "multi-way clustering") > 0 {
  dis as error "P6d1 FAIL: randinf() without cluster() did not print its own refusal"
  global pf = $pf + 1
}
qui log using ri_p6d.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i t) randinf(shuffle) reps(50)
local rc6d2 = _rc
qui log close pm
xrc P6d2 198 `rc6d2'
if strpos(fileread("ri_p6d.txt"), "Error: randinf() does not support multi-way clustering.") == 0 | strpos(fileread("ri_p6d.txt"), "requires cluster()") > 0 {
  dis as error "P6d2 FAIL: randinf() with a multi-way cluster() did not print the multi-way refusal"
  global pf = $pf + 1
}
cap erase ri_p6d.txt

* ---- P6e: cluster nesting in onset groups (mixing clusters are refused) ----
qui gen badclus = mod(i, 3)
cap wooldid y i t ttre, att cluster(badclus) randinf(shuffle) reps(50)
xrc P6e1 459 _rc
qui drop badclus

* ---- P6f: strata must contain whole clusters ----
qui gen badstr = mod(t, 2)
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50) ristrata(badstr)
xrc P6f1 459 _rc
qui drop badstr

* ---- P6k: probabilities needs a numeric cluster; P6l: reps() has no floor ----
preserve
qui gen str8 sclus = "c" + string(i)
cap wooldid y i t ttre, att cluster(sclus) randinf(probabilities) reps(50) riprobs((ttre 5 .) (1 .5 .5))
xrc P6k1 109 _rc
restore
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(10)
xrc P6l1 0 _rc
if _rc == 0 & (e(ri_reps) != 10 | e(ri_completed) != 10) {
  dis as error "P6l1 FAIL: reps(10) ran " e(ri_completed) " of " e(ri_reps) " replications (want 10 of 10)"
  global pf = $pf + 1
}

* ---- P6j: extended missing codes in the timing variable are refused ----
preserve
qui replace ttre = .a if ttre >= . & mod(i, 2) == 0
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50)
xrc P6j1 459 _rc
restore

* ---- P6g: nothing to randomize ----
preserve
qui replace ttre = 5 if ttre < .
qui keep if ttre < .
cap wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50)
xrc P6g1 459 _rc
restore

* ---- P6i: an unsupported combination (riexact with probabilities) refuses loudly ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) randinf(probabilities) riexact riprobs((ttre 5 .) (1 .5 .5))
xrc P6i1 198 _rc
* ---- P6m: under ritstat a typed fastnose is ignored: the run prints the caution once (not
* under safety(off)) and equals the run without fastnose - same estimates, standard errors and
* randomization inference p-values - and the replications' own standard errors are posted ----
foreach o in ritstat {
  use "`DATA'/dta_binary", clear
  qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66) `o'
  tempname jb jv jp
  matrix `jb' = e(b)
  matrix `jp' = e(ri_p)
  cap matrix `jv' = e(V)
  local jvin = _rc == 0
  qui log using ri_p6m.txt, text replace name(pm)
  cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66) `o' fastnose
  local rc6m = _rc
  qui log close pm
  local lg6m = fileread("ri_p6m.txt")
  local n6m = (length(`"`lg6m'"') - length(subinstr(`"`lg6m'"', "Caution: fastnose ignored with randinf().", "", .))) / length("Caution: fastnose ignored with randinf().")
  local d6m = .
  cap local d6m = mreldif(`jb', e(b)) + mreldif(`jp', e(ri_p))
  cap confirm matrix e(V)
  if (_rc == 0) != `jvin' local d6m = .
  else if `jvin' {
    local d6mv = .
    cap local d6mv = mreldif(`jv', e(V))
    local d6m = `d6m' + `d6mv'
  }
  cap confirm matrix e(ridist_se)
  local se6m = _rc == 0
  local fn6m "`e(wdid_fastnose)'"
  qui log using ri_p6m.txt, text replace name(pm)
  cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66) `o' fastnose safety(off)
  local rc6mo = _rc
  qui log close pm
  local o6m = strpos(fileread("ri_p6m.txt"), "fastnose ignored") > 0
  dis "P6m info (`o'): rc=`rc6m'/`rc6mo' caution printed `n6m' time(s) (under safety(off): `o6m') mreldif(b, V, ri_p)=`d6m' replication se posted=`se6m' e(wdid_fastnose)=[`fn6m']"
  if `rc6m' != 0 | `rc6mo' != 0 | `n6m' != 1 | `o6m' != 0 | `d6m' != 0 | !`se6m' | "`fn6m'" != "" {
    dis as error "P6m FAIL (`o'): a typed fastnose was not ignored with its caution"
    global pf = $pf + 1
  }
}
* P6m (plain): on a plain randinf() run a typed fastnose is honoured, silently: no caution (nor
* under safety(off)) and no e(V), where the run without it posts e(V); the rerandomization
* draws are those of the run without it
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66)
tempname jd
matrix `jd' = e(ridist)
cap confirm matrix e(V)
local jv0 = _rc == 0
qui log using ri_p6m.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66) fastnose
local rc6m = _rc
qui log close pm
local n6m = strpos(fileread("ri_p6m.txt"), "fastnose ignored") > 0
cap confirm matrix e(V)
local jv1 = _rc == 0
local d6m = .
cap local d6m = mreldif(`jd', e(ridist))
qui log using ri_p6m.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(66) fastnose safety(off)
local rc6mo = _rc
qui log close pm
local o6m = strpos(fileread("ri_p6m.txt"), "fastnose ignored") > 0
dis "P6m info (plain): rc=`rc6m'/`rc6mo' caution printed `n6m' (under safety(off): `o6m') e(V) without/with fastnose=`jv0'/`jv1' mreldif(e(ridist))=`d6m'"
if `rc6m' != 0 | `rc6mo' != 0 | `n6m' != 0 | `o6m' != 0 | `jv0' != 1 | `jv1' != 0 | `d6m' != 0 {
  dis as error "P6m FAIL (plain): a typed fastnose on a plain randinf() run was not honoured silently"
  global pf = $pf + 1
}
cap erase ri_p6m.txt

* ---- helper panel: 6 clusters, 3 treated at t=4, strong effect ----
cap program drop mkperm
program define mkperm
  args nclus ntreat eff
  clear
  set seed 4242
  set sortseed 4242
  qui set obs `nclus'
  qui gen i = _n
  qui gen ttre = cond(_n <= `ntreat', 4, .)
  qui expand 8
  qui bysort i: gen t = _n
  qui gen y = `eff'*(t >= ttre & ttre < .) + 0.1*i + rnormal()
end

* ---- P2: exact enumeration, M = C(6,3) = 20; strong effect -> p = 2/20 (the
* observed assignment and its mirror complement) ----
mkperm 6 3 3
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
if _rc != 0 {
  dis as error "P2 FAIL: rc=" _rc
  global pf = $pf + 1
}
else {
  if e(ri_npossible) != 20 | e(ri_completed) != 20 {
    dis as error "P2 FAIL: npossible=" e(ri_npossible) " completed=" e(ri_completed)
    global pf = $pf + 1
  }
  if abs(e(ri_p_att) - 0.10) > 1e-12 {
    dis as error "P2 FAIL: exact p=" e(ri_p_att) " (expected 2/20)"
    global pf = $pf + 1
  }
  if abs(e(ri_p_att)*20 - round(e(ri_p_att)*20)) > 1e-9 {
    dis as error "P2 FAIL: exact p not a multiple of 1/M"
    global pf = $pf + 1
  }
}

* ---- P1: placebo (no effect) -> exact p large; the p-value machinery has power both ways ----
mkperm 6 3 0
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
if _rc != 0 | e(ri_p_att) < 0.2 {
  dis as error "P1 FAIL: rc=" _rc " placebo exact p=" e(ri_p_att)
  global pf = $pf + 1
}

* ---- P3: sampled p is Monte-Carlo consistent with the exact p on the same panel ----
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
local pex = e(ri_p_att)
set seed 31415
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(200)
if abs(e(ri_p_att) - `pex') > 0.08 {
  dis as error "P3 FAIL: sampled p=" e(ri_p_att) " vs exact `pex'"
  global pf = $pf + 1
}

* ---- P4: strata - M is the within-strata product; every level keeps its per-stratum count ----
clear
set seed 55
set sortseed 55
qui set obs 8
qui gen i = _n
qui gen st = cond(_n <= 4, 1, 2)
qui gen ttre = cond(mod(_n,2) == 1, 5, .)
qui expand 8
qui bysort i: gen t = _n
qui gen y = 2*(t >= ttre & ttre < .) + 0.3*st + rnormal()
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact ristrata(st)
if _rc != 0 | e(ri_npossible) != 36 | e(ri_completed) != 36 {
  dis as error "P4 FAIL: rc=" _rc " npossible=" e(ri_npossible) " completed=" e(ri_completed) " (expected 6x6)"
  global pf = $pf + 1
}

* ---- P5: randinf(probabilities) - grammar, draws, counts, cautions ----
mkperm 6 3 3
set seed 31415
cap noi wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(60) riprobs((ttre 4 .) (1 .5 .5) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (6 .5 .5))
if _rc != 0 | e(ri_npossible) != 64 | !(e(ri_p_att) >= 0 & e(ri_p_att) <= 1) {
  dis as error "P5a FAIL: rc=" _rc " npossible=" e(ri_npossible) " p=" e(ri_p_att)
  global pf = $pf + 1
}
mkperm 6 3 3
cap wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(20) riprobs((ttre 4 .) (1 .6 .5) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (6 .5 .5))
xrc P5b 198 _rc
cap wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(20) riprobs((ttre 4 .) (1 .5 .5) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (99 .5 .5))
xrc P5c 198 _rc
cap wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(20) riprobs((wrongvar 4 .) (1 .5 .5) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (6 .5 .5))
xrc P5d 198 _rc
qui log using ri_p5.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(30) riprobs((ttre 4 .) (1 0 1) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (6 .5 .5))
qui log close pm
if _rc != 0 | strpos(fileread("ri_p5.txt"), "zero probability under the specified design") == 0 {
  dis as error "P5e FAIL: rc=" _rc " or zero-probability caution missing"
  global pf = $pf + 1
}

* ---- P7: the full e() surface on a sampled run ----
mkperm 10 5 3
set seed 2718
cap noi wooldid y i t ttre, att att_it cluster(i) randinf(shuffle) reps(30)
if _rc != 0 {
  dis as error "P7 FAIL: rc=" _rc
  global pf = $pf + 1
}
else {
  local bad 0
  if "`e(ri_method)'" != "shuffle" local ++bad
  if e(ri_reps) != 30 local ++bad
  if e(ri_completed) + e(ri_failed) != 30 local ++bad
  if e(ri_npossible) != 252 local ++bad
  foreach ee in att att_it {
    if !(e(ri_p_`ee') >= 0 & e(ri_p_`ee') <= 1) local ++bad
    if !(e(ri_bandlo_`ee') <= e(ri_bandhi_`ee')) local ++bad
    if !(e(ri_sd_`ee') > 0 & e(ri_sd_`ee') < .) local ++bad
  }
  cap confirm matrix e(ridist)
  if _rc != 0 local ++bad
  else if rowsof(e(ridist)) != e(ri_completed) | colsof(e(ridist)) != 2 local ++bad
  if `bad' != 0 {
    dis as error "P7 FAIL: `bad' e() surface check(s)"
    global pf = $pf + 1
  }
}

* ---- P8: cautions - enumeration size and reps-vs-possible ----
qui log using ri_p8.txt, text replace name(pm)
mkperm 6 3 3
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(50)
local rc8 = _rc
qui log close pm
if `rc8' != 0 | strpos(fileread("ri_p8.txt"), "exceeds 10% of the") == 0 {
  dis as error "P8 FAIL: reps>10%-of-possible caution missing"
  global pf = $pf + 1
}

* ---- P9: replay reprints the randomization-inference block ----
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
qui log using ri_p9.txt, text replace name(pm)
cap noi wooldid
qui log close pm
if _rc != 0 | strpos(fileread("ri_p9.txt"), "with randomization inference") == 0 {
  dis as error "P9 FAIL: rc=" _rc " or replay block missing"
  global pf = $pf + 1
}

* ---- P9b: the replay is line-identical to the live run from the banner onward ----
* test_fastnose T5's method on a randinf() run. A blank line before the part(ri) footer
* that the live run does not print would fail it. No risave() and below the draw-matrix cap: the lines
* those print below the footer are, by design, not replayed
mkperm 6 3 3
qui log using ri_p9b_live.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(99)
qui log close pm
local rc9b1 = _rc
qui log using ri_p9b_rep.txt, text replace name(pm)
cap noi wooldid
qui log close pm
local rc9b2 = _rc
local p9bsame 0
local p9bn 0
mata: a_ = cat("ri_p9b_live.txt") \ ""; b_ = cat("ri_p9b_rep.txt") \ ""
mata: ia_ = selectindex(strpos(a_, "Wooldid Estimation") :== 1); ib_ = selectindex(strpos(b_, "Wooldid Estimation") :== 1)
mata: hb_ = (rows(ia_) > 0) & (rows(ib_) > 0)
mata: sa_ = a_[|(ia_ \ 1)[1] \ rows(a_)|]; sb_ = b_[|(ib_ \ 1)[1] \ rows(b_)|]
mata: st_local("p9bsame", strofreal(hb_ & (rows(sa_) > 20) & (sa_ == sb_))); st_local("p9bn", strofreal(rows(sa_)))
if `rc9b1' != 0 | `rc9b2' != 0 | `p9bsame' != 1 {
  dis as error "P9b FAIL: rc est=`rc9b1' rep=`rc9b2', or the replay differs from the live run from the banner onward (`p9bn' live lines)"
  global pf = $pf + 1
}
else dis "P9b info: replay line-identical from the banner onward (`p9bn' lines)"
cap erase ri_p9b_live.txt
cap erase ri_p9b_rep.txt

* ---- P10: determinism under a set seed ----
mkperm 6 3 3
set seed 777
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(25)
* held in a SCALAR: a local's decimal round-trip re-parses one ulp off (the equal-tailed
* p's k/13-type fractions do not survive it), which is not a determinism failure
tempname pd1
scalar `pd1' = e(ri_p_att)
set seed 777
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(25)
if `pd1' != e(ri_p_att) {
  dis as error "P10 FAIL: same seed gave different p"
  global pf = $pf + 1
}

* ---- P12: ritstat - t-ratio randomization; exact mirror symmetry pins p = 2/20 ----
mkperm 6 3 3
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact ritstat
if _rc != 0 {
  dis as error "P12 FAIL: rc=" _rc
  global pf = $pf + 1
}
else {
  if "`e(ri_stat)'" != "t" {
    dis as error "P12 FAIL: ri_stat=[`e(ri_stat)']"
    global pf = $pf + 1
  }
  * equal-tailed convention: the observed assignment is a member of its own
  * reference set, so an exact two-sided p has a floor of 2/M in both modes; require p a
  * positive multiple of 1/M at or above 2/20
  if !(e(ri_p_att) >= 0.10 - 1e-12 & abs(e(ri_p_att)*20 - round(e(ri_p_att)*20)) < 1e-9) {
    dis as error "P12 FAIL: exact t-stat p=" e(ri_p_att)
    global pf = $pf + 1
  }
}

* ---- P12b: the exact ritstat p RECONSTRUCTED from the posted draws on a
* placebo, where the observed t sits inside its 20-member reference set (P12 above only
* pins the 2/20 floor; no other leg reconstructs a ritstat p in exact mode) ----
mkperm 6 3 0
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact ritstat
if _rc != 0 {
  dis as error "P12b FAIL: rc=" _rc
  global pf = $pf + 1
}
else {
  mata:
    A_ = st_matrix("e(ridist_b)"); S_ = st_matrix("e(ridist_se)")
    k_ = selectindex(st_matrixcolstripe("e(ridist_b)")[., 2] :== "main_att")
    cb_ = st_matrix("e(ri_comparator_b)")[1, k_]; cs_ = st_matrix("e(ri_comparator_se)")[1, k_]
    ok_ = (A_[., k_] :< .) :& (S_[., k_] :< .) :& (S_[., k_] :> 0)
    tt_ = select(A_[., k_] :/ S_[., k_], ok_)
    n_ = rows(tt_)
    to_ = cb_/cs_
    lo_ = sum(tt_ :<= to_ + wdp1_tol(to_)); hi_ = sum(tt_ :>= to_ - wdp1_tol(to_))
    // exact mode: plain shares (the observed assignment is a member of its own reference
    // set), equal-tailed - the same operation order as the engine (test_randinf3 wdp3_reconx)
    p_ = min((1, 2*min((lo_/n_, hi_/n_))))
    st_numscalar("__p12bn", n_); st_numscalar("__p12btail", min((lo_, hi_))); st_numscalar("__p12bp", p_)
  end
  if "`e(ri_stat)'" != "t" | e(ri_exact) != 1 | __p12bn != 20 | e(ri_npossible) != 20 | e(ri_completed) != 20 {
    dis as error "P12b FAIL: stat=[`e(ri_stat)'] exact=" e(ri_exact) " complete t draws=" __p12bn " npossible=" e(ri_npossible) " completed=" e(ri_completed) " (want t/1/20/20/20)"
    global pf = $pf + 1
  }
  else if __p12btail < 2 {
    dis as error "P12b FAIL (VACUOUS): smaller tail = " __p12btail " of 20 - the placebo's observed t is at the extreme, so this leg would only re-derive the floor"
    global pf = $pf + 1
  }
  else if __p12bp != e(ri_p_att) {
    dis as error "P12b FAIL: exact ritstat p reconstructed from e(ridist_b)/e(ridist_se) = " %21x __p12bp " vs e(ri_p_att) = " %21x e(ri_p_att)
    global pf = $pf + 1
  }
  else dis as result "P12b PASS: exact ritstat p " e(ri_p_att) " reconstructs bitwise (smaller tail " __p12btail " of 20)"
}

* ---- P11: additivity - under fastnose the point estimates are those of the fast-mode run
* without randinf() and e(V) is absent; on a plain randinf() run the observed run equals the
* full-inference run bitwise ----
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) fastnose
tempname bb
matrix `bb' = e(b)
local nn = e(N)
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
tempname bf vf
matrix `bf' = e(b)
matrix `vf' = e(V)
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) fastnose
cap confirm matrix e(V)
if mreldif(`bb', e(b)) != 0 | e(N) != `nn' | _rc == 0 {
  dis as error "P11 FAIL: fast-mode point estimates moved under randinf() fastnose (b " mreldif(`bb', e(b)) ") or e(V) posted"
  global pf = $pf + 1
}
mkperm 6 3 3
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20)
if mreldif(`bf', e(b)) != 0 | mreldif(`vf', e(V)) != 0 {
  dis as error "P11b FAIL: observed results moved under randinf() (b " mreldif(`bf', e(b)) ", V " mreldif(`vf', e(V)) ")"
  global pf = $pf + 1
}
if "`e(cmd)'" != "wooldid" {
  dis as error "P11 FAIL: e(cmd)=[`e(cmd)']"
  global pf = $pf + 1
}

* ---- P6h: gates leave no residue - a normal run afterwards is clean ----
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
if _rc != 0 {
  dis as error "P6h FAIL: clean run after gate refusals rc=" _rc
  global pf = $pf + 1
}

* ---- P12: the riexact enumeration ceiling is the Stata matrix row limit ----
* The cap is 65,534, the largest number of rows a Stata matrix holds, not a round number
* chosen for the user's patience, because the replication accumulators
* (`res' and `accname' in wooldid_rirun) are Stata matrices with one row per replication. One
* more and the run dies r(915) after paying for the whole enumeration.
*
* These legs call wooldid_rix DIRECTLY. That is deliberate: the band above a round 10,000
* cap runs from 10,001 to 65,534 assignments, and going through the command would mean actually running
* 40,320 replications. The routine reads one row per cluster from a frame, so a synthetic frame
* exercises the cap in milliseconds while still enumerating for real.
*
* capP/capL are passed as unset TEMPNAMES, not as "", because the routine's probabilities
* branch reads `pname != "" & rows(st_matrix(pname)) > 0` and Mata does not short-circuit `&`:
* an empty pname reaches st_matrix("") and dies r(3300). Production always passes tempnames, so
* that arm is unreachable there, but a caller must not hand it an empty string.
tempname capfr capA capP capL
frame create `capfr'
frame `capfr' {
  qui set obs 8
  qui gen double ons = _n
  qui gen double str = 1
}
* 8 clusters, 8 distinct onsets = 8! = 40,320 assignments: ABOVE 10,000 and below
* the cap, so it must enumerate, not refuse.
local wdp_err
local wdp_R
mata: wooldid_rix("`capfr'", "ons", "str", 0, 1, "`capA'", "`capP'", "`capL'")
if "`wdp_err'" != "" {
  dis as error "P12a FAIL: 40,320 assignments refused: `wdp_err'"
  global pf = $pf + 1
}
else if "`wdp_R'" != "40320" {
  dis as error "P12a FAIL: wdp_R=`wdp_R' (expected 40320)"
  global pf = $pf + 1
}
else if colsof(`capA') != 40320 | rowsof(`capA') != 8 {
  dis as error "P12a FAIL: assignment matrix is " rowsof(`capA') " x " colsof(`capA') " (expected 8 x 40320)"
  global pf = $pf + 1
}
* 12 clusters, 12 distinct onsets = 12! assignments, far above the ceiling: refused, and the
* message must name the ceiling, which is Stata's matrix row limit c(max_matdim)
frame `capfr' {
  qui set obs 12
  qui replace ons = _n
  qui replace str = 1
}
local wdp_err
mata: wooldid_rix("`capfr'", "ons", "str", 0, 1, "`capA'", "`capP'", "`capL'")
if strpos("`wdp_err'", "(ceiling: `=c(max_matdim)')") == 0 {
  dis as error "P12b FAIL: over-ceiling refusal did not name c(max_matdim) = `=c(max_matdim)': [`wdp_err']"
  global pf = $pf + 1
}
frame drop `capfr'

* ---- P12c: end to end, an over-ceiling riexact run is refused by the command ----
* cheap because the count is computed and tested before anything is enumerated
clear
qui set obs 12
qui gen i = _n
* 8 treated with distinct onsets and 4 never-treated: 12!/4! = 19,958,400 assignments, far
* above the ceiling, and the never-treated give the design a control group
qui gen double ttre = cond(_n <= 8, 3 + _n, .)
qui expand 18
qui bysort i: gen t = _n
qui gen y = 2*(t >= ttre & ttre < .) + 0.1*i + rnormal()
cap noi qui wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
if _rc != 198 {
  dis as error "P12c FAIL: over-ceiling riexact rc=" _rc " (expected 198)"
  global pf = $pf + 1
}

* ---- P13: an onset after the last period is never-treated in the randomization design ----
* The worker makes an onset after max(t) + oostreatedcontrols() never-treated for the
* estimation, and the randomization design does the same: the cluster
* map, the level accounting, the freedom check, the riprobs() level set
* and the assignment count all read that design onset. No caution names the recoded clusters
* (the one that counted them was deleted). Fixture: 12 units x t = 1..10, units 1-2 first treated at 6,
* units 3-6 never treated, units 7-12 at the onset(s) passed. The outcome is drawn before the
* onsets of units 7-12 are set, so a late fixture and its hand-recoded twin (onset set to .)
* differ only in ttre.
cap program drop mklate
program define mklate
  args late
  clear
  set seed 1313
  set sortseed 1313
  qui set obs 12
  qui gen i = _n
  qui gen double ttre = cond(_n <= 2, 6, .)
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = 1.5*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
  if "`late'" == "distinct" qui replace ttre = 4 + i if i >= 7
  else if "`late'" == "oos" qui replace ttre = cond(i <= 9, 12, 13) if i >= 7
  else if "`late'" != "" qui replace ttre = `late' if i >= 7
end

* P13a: six late adopters at onset 12 under shuffle. The design has 2 treated clusters and 10
* never treated, so C(12,2) = 66 assignments (13,860 when the late label counted as a level);
* the 10% caution prints and the deleted recode caution does not. The p-values are
* those of the hand-recoded twin, and bitwise those of the build before the design onset
* existed (the %21x pin), because shuffle permutes positions rather than labels
tempname p13p p13b p13c
mklate 12
qui log using ri_p13a.txt, text replace name(p13)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(1313)
local rc13 = _rc
qui log close p13
xrc P13a1 0 `rc13'
if `rc13' == 0 {
  matrix `p13p' = e(ri_p)
  matrix `p13b' = e(b)
  matrix `p13c' = e(ri_ci)
  if e(ri_npossible) != 66 {
    dis as error "P13a2 FAIL: e(ri_npossible)=" e(ri_npossible) " (expected 66)"
    global pf = $pf + 1
  }
  if strpos(fileread("ri_p13a.txt"), "with onsets after the last period") != 0 {
    dis as error "P13a3 FAIL: the deleted recode caution printed"
    global pf = $pf + 1
  }
  if strpos(fileread("ri_p13a.txt"), "exceeds 10% of the 66 possible assignments") == 0 {
    dis as error "P13a5 FAIL: the 10% caution was not judged on the design's 66 assignments"
    global pf = $pf + 1
  }
  local p13hex
  forval k = 1/`=colsof(`p13p')' {
    local p13h : di %21x el(`p13p', 1, `k')
    local p13hex `p13hex' `p13h'
  }
  dis "P13a p hex: `p13hex'"
  if "`p13hex'" != "+1.8618618618618X-004 +1.8618618618618X-001 +1.e79e79e79e79eX-002 +1.e79e79e79e79eX-001 +1.5555555555555X-001 +1.e79e79e79e79eX-002" {
    dis as error "P13a6 FAIL: e(ri_p) moved against the pre-change build"
    global pf = $pf + 1
  }
}
mklate 12
qui replace ttre = . if ttre > 10
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(1313)
local rc13b = _rc
xrc P13a7 0 `rc13b'
if `rc13' == 0 & `rc13b' == 0 {
  if mreldif(`p13p', e(ri_p)) != 0 | mreldif(`p13c', e(ri_ci)) != 0 | mreldif(`p13b', e(b)) != 0 | e(ri_npossible) != 66 {
    dis as error "P13a8 FAIL: the late run differs from its hand-recoded twin (p " mreldif(`p13p', e(ri_p)) ", ci " mreldif(`p13c', e(ri_ci)) ", b " mreldif(`p13b', e(b)) ", M " e(ri_npossible) ")"
    global pf = $pf + 1
  }
}

* P13b: the six late adopters at distinct onsets 11..16. As labels they made 12!/(2!4!) =
* 9,979,200 assignments and riexact was refused above its 65,534 ceiling; as the
* never-treated they are, the design has P13a's 66 and enumerates them, with the exact
* p-values of the hand-recoded twin
mklate distinct
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
local rc13 = _rc
xrc P13b1 0 `rc13'
if `rc13' == 0 {
  matrix `p13p' = e(ri_p)
  if e(ri_reps) != 66 | e(ri_completed) != 66 {
    dis as error "P13b2 FAIL: riexact enumerated " e(ri_reps) " assignments, completed " e(ri_completed) " (expected 66)"
    global pf = $pf + 1
  }
  mklate distinct
  qui replace ttre = . if ttre > 10
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
  local rc13b = _rc
  xrc P13b3 0 `rc13b'
  if `rc13b' == 0 {
    if mreldif(`p13p', e(ri_p)) != 0 {
      dis as error "P13b4 FAIL: exact p-values differ from the hand-recoded twin by " mreldif(`p13p', e(ri_p))
      global pf = $pf + 1
    }
  }
}

* P13d: oostreatedcontrols(2) keeps onset 12 (units 7-9) a treated level and recodes onset 13
* (units 10-12): 12!/(2!3!7!) = 7,920 assignments where the labels gave 12!/(2!4!3!3!) =
* 277,200; the deleted recode caution does not print
mklate oos
qui log using ri_p13d.txt, text replace name(p13)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) oostreatedcontrols(2) rseed(1313)
local rc13 = _rc
qui log close p13
xrc P13d1 0 `rc13'
if `rc13' == 0 {
  if e(ri_npossible) != 7920 {
    dis as error "P13d2 FAIL: e(ri_npossible)=" e(ri_npossible) " (expected 7920)"
    global pf = $pf + 1
  }
  if strpos(fileread("ri_p13d.txt"), "with onsets after the last period") != 0 {
    dis as error "P13d3 FAIL: the deleted recode caution printed"
    global pf = $pf + 1
  }
}

* P13e: the riprobs() level set is the design's. With the late adopters at 12 the levels are
* 6 and never-treated, so (ttre 6 .) validates and (ttre 6 12 .) is refused r(198)
mklate 12
local PP2 (ttre 6 .)
local PP3 (ttre 6 12 .)
forval c = 1/12 {
  local PP2 `PP2' (`c' .5 .5)
  local PP3 `PP3' (`c' .4 .3 .3)
}
cap noi wooldid y i t ttre, att cluster(i) randinf(probabilities) riprobs(`PP2') reps(30) rseed(1313)
xrc P13e1 0 `=_rc'
cap noi wooldid y i t ttre, att cluster(i) randinf(probabilities) riprobs(`PP3') reps(30) rseed(1313)
xrc P13e2 198 `=_rc'
foreach f in ri_p13a ri_p13a2 ri_p13d {
  cap erase `f'.txt
}

* ---- P14: replications that fail to estimate, and the 20% failure monitor ----
* Six clusters, one treated at t 4, and clusters 5 and 6 carry no outcome: they stay in the
* design, so a draw that hands them the onset leaves the replication with no treated observation
* and it fails (10 of these 40 draws). Failures reach 20% of the 40 requested at the 8th, which
* lands at replication 35 of 40, so fewer than 20% remain and default safety cautions once and
* completes (P14a): every failure is counted and marked x on the dots line, and the end-of-run
* count prints once. P14c pins the boundary on an enumeration, where the failing columns are
* known: a crossing with 20% or more of the replications still to run stops the run, with e()
* left as the call before it. P14b is the safety(off) twin of P14c's early crossing: the same
* run cautions once and completes
clear
set seed 4242
set sortseed 4242
qui set obs 6
qui gen i = _n
qui gen ttre = cond(_n <= 1, 4, .)
qui expand 8
qui bysort i: gen t = _n
qui gen y = 3*(t >= ttre & ttre < .) + 0.1*i + rnormal()
qui replace y = . if i >= 5
local mon14 "Error: 20% of rerandomizations have failed to estimate. To proceed anyway, set safety(off)."
local cau14 "Caution: 20% of rerandomizations have failed to estimate"
* the footer caution after the tables, its counts from e(ri_failed) and e(ri_reps)
cap program drop riend
program define riend
  c_local riend "Caution: `=strtrim(string(e(ri_failed), "%20.0f"))'/`=strtrim(string(e(ri_reps), "%20.0f"))' rerandomizations failed to estimate; randomization inference is based only on the successful rerandomizations."
end
qui log using ri_p14a.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(1414)
local rc14a = _rc
qui log close pm
local p14af = e(ri_failed)
local p14ac = e(ri_completed)
riend
local end14 "`riend'"
local lg14 = fileread("ri_p14a.txt")
local s14 = strpos(`"`lg14'"', "Rerandomizations (")
local seg14 = substr(`"`lg14'"', `s14', .)
local seg14 = substr(`"`seg14'"', 1, strpos(`"`seg14'"', " done"))
local p14ax = length(`"`seg14'"') - length(subinstr(`"`seg14'"', "x", "", .))
local p14am = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`mon14'", "", .))) / length("`mon14'")
local p14ac2 = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`cau14'", "", .))) / length("`cau14'")
local p14ae = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`end14'", "", .))) / length("`end14'")
dis "P14a info: rc=`rc14a' completed=`p14ac' failed=`p14af' x-marks=`p14ax' monitor error printed `p14am' time(s), 20% caution printed `p14ac2' time(s), end count printed `p14ae' time(s)"
if `rc14a' != 0 | `p14am' != 0 | `p14ac2' != 1 | `p14ae' != 1 | `p14af' != 10 | `p14ac' != 30 | `p14ax' != `p14af' | `s14' == 0 {
  dis as error "P14a FAIL: under default safety a late 20% crossing did not caution once and complete"
  global pf = $pf + 1
}
cap erase ri_p14a.txt
* P14c: ten clusters, cluster 1 treated at t 4, riexact (column c treats cluster c, the
* observed assignment is column 1), the outcome missing on clusters b1 and b2. The second
* failure is the 20% crossing: at column 8 two columns remain (20%) and the run stops; at
* column 9 or 10 fewer remain and the run cautions once and completes
cap program drop mk14c
program define mk14c
  args b1 b2
  clear
  set seed 777
  set sortseed 777
  qui set obs 10
  qui gen i = _n
  qui gen ttre = cond(_n <= 1, 4, .)
  qui expand 8
  qui bysort i: gen t = _n
  qui gen y = 3*(t >= ttre & ttre < .) + 0.1*i + rnormal()
  qui replace y = . if inlist(i, `b1', `b2')
end
foreach bb in "7 8" "8 9" "9 10" {
  mk14c `bb'
  local lb = subinstr("`bb'", " ", "_", .)
  cap noi wooldid y i t ttre, att cluster(i)
  local rc14p = _rc
  local cl14 `"`e(cmdline)'"'
  qui frame dir
  local fr14 `r(frames)'
  qui log using ri_p14c.txt, text replace name(pm)
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
  local rc14c = _rc
  qui log close pm
  local cl14c `"`e(cmdline)'"'
  qui frame dir
  local fr14c `r(frames)'
  local p14cf = e(ri_failed)
  local p14cc = e(ri_completed)
  riend
  local end14x "`riend'"
  local lg14 = fileread("ri_p14c.txt")
  local p14cm = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`mon14'", "", .))) / length("`mon14'")
  local p14ca = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`cau14'", "", .))) / length("`cau14'")
  local p14ce = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`end14x'", "", .))) / length("`end14x'")
  dis `"P14c info [bad `bb']: rc=`rc14c' monitor error printed `p14cm' time(s), 20% caution printed `p14ca' time(s), end count printed `p14ce' time(s), completed=`p14cc' failed=`p14cf', e(cmdline) before=[`cl14'] after=[`cl14c'], frames before=[`fr14'] after=[`fr14c']"'
  if "`bb'" == "7 8" {
    if `rc14p' != 0 | `rc14c' != 459 | `p14cm' != 1 | `p14ca' != 0 | `"`cl14c'"' != `"`cl14'"' | "`fr14c'" != "`fr14'" {
      dis as error "P14c FAIL [bad `bb']: a crossing with 20% of the enumeration still to run did not stop the run once, leaving e() and the frames as they were"
      global pf = $pf + 1
    }
  }
  else {
    if `rc14p' != 0 | `rc14c' != 0 | `p14cm' != 0 | `p14ca' != 1 | `p14ce' != 1 | `p14cf' != 2 | `p14cc' != 8 {
      dis as error "P14c FAIL [bad `bb']: a crossing with fewer than 20% of the enumeration still to run did not caution once and complete"
      global pf = $pf + 1
    }
  }
}
cap erase ri_p14c.txt
* P14b: P14c's "7 8" enumeration under safety(off). The crossing at column 8 leaves 20% to run,
* which stops the run under default safety; under safety(off) the run cautions once, marks both
* failures x, prints the end-of-run count once and completes on the 8 assignments that estimated
mk14c 7 8
* a refused run keeps the caller's e(), and P14c's last call left the same counts this run
* should post, so e() is cleared first: the counts below can only come from this run
ereturn clear
qui log using ri_p14b.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact safety(off)
local rc14 = _rc
qui log close pm
local p14f = e(ri_failed)
local p14c = e(ri_completed)
riend
local end14x "`riend'"
local lg14 = fileread("ri_p14b.txt")
* the x marks are counted over the whole dots block: the monitor's caution breaks its line once
local s14 = strpos(`"`lg14'"', "Rerandomizations (")
local seg14 = substr(`"`lg14'"', `s14', .)
local seg14 = substr(`"`seg14'"', 1, strpos(`"`seg14'"', " done"))
local p14x = length(`"`seg14'"') - length(subinstr(`"`seg14'"', "x", "", .))
local p14e = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`mon14'", "", .))) / length("`mon14'")
local p14m = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`cau14'", "", .))) / length("`cau14'")
local p14n = (length(`"`lg14'"') - length(subinstr(`"`lg14'"', "`end14x'", "", .))) / length("`end14x'")
dis "P14b info: rc=`rc14' completed=`p14c' failed=`p14f' x-marks=`p14x' monitor error printed `p14e' time(s), 20% caution printed `p14m' time(s), end count printed `p14n' time(s)"
if `rc14' != 0 | `p14e' != 0 | `p14m' != 1 | `p14n' != 1 | `p14f' != 2 | `p14c' != 8 | `p14x' != `p14f' | `s14' == 0 {
  dis as error "P14b FAIL: under safety(off) an early 20% crossing did not caution once and complete"
  global pf = $pf + 1
}
cap erase ri_p14b.txt

* ---- P15: a replication loop that fails keeps the caller's e() (a call
* that fails, at any stage, leaves e() as it was before the call). P14's design with the
* outcome missing on clusters 4-8 of 8: a draw that hands the
* one onset to any of them fails, so the 20% failure monitor stops the loop. e() must be the
* plain run before it, and it must still replay (the loop failure leaves the replay marker
* clear). P15b: the same call under safety(off) runs past the monitor and finishes on the
* replications that completed, with the end-of-run count. P15c: a run in which no replication
* completes, under ritstat, finishes with missing randomization inference and the end-of-run
* count ----
clear
set seed 4243
set sortseed 4243
qui set obs 8
qui gen i = _n
qui gen ttre = cond(_n <= 1, 4, .)
qui expand 8
qui bysort i: gen t = _n
qui gen y = 3*(t >= ttre & ttre < .) + 0.1*i + rnormal()
qui replace y = . if i >= 4
cap noi wooldid y i t ttre, att cluster(i)
local rc15a = _rc
local cl15 `"`e(cmdline)'"'
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(1515)
local rc15 = _rc
local cl15b `"`e(cmdline)'"'
cap qui wooldid
local rc15r = _rc
dis `"P15 info: plain rc=`rc15a' | randinf() rc=`rc15' e(cmdline)=[`cl15b'] | replay rc=`rc15r'"'
if `rc15a' != 0 | `rc15' != 459 | `"`cl15b'"' != `"`cl15'"' | `rc15r' != 0 {
  dis as error "P15 FAIL: after the failed replication loop e() is not the earlier run's, or it does not replay"
  global pf = $pf + 1
}
qui log using ri_p15.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(1515) safety(off)
local rc15s = _rc
qui log close pm
local cl15s `"`e(cmdline)'"'
local lg15 = fileread("ri_p15.txt")
local p15c = e(ri_completed)
local p15x = e(ri_failed)
riend
local p15f = strpos(`"`lg15'"', "`riend'") > 0
local p15m = strpos(`"`lg15'"', "Caution: 20% of rerandomizations have failed to estimate") > 0
dis `"P15b info: rc=`rc15s' completed=`p15c' failed=`p15x' end count=`p15f' 20% caution=`p15m' e(cmdline)=[`cl15s']"'
if `rc15s' != 0 | !`p15f' | !`p15m' | `p15c' + `p15x' != 40 | !(`p15x' > 8) | `"`cl15s'"' == `"`cl15'"' {
  dis as error "P15b FAIL: under safety(off) a run with many failed replications did not finish on the completed ones"
  global pf = $pf + 1
}
cap erase ri_p15.txt
clear
set seed 4243
set sortseed 4243
qui set obs 40
qui gen i = _n
qui gen ttre = cond(_n <= 1, 4, .)
qui expand 8
qui bysort i: gen t = _n
qui gen y = 3*(t >= ttre & ttre < .) + 0.1*i + rnormal()
qui replace y = . if i >= 3
qui log using ri_p15c.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(4) safety(off) ritstat esprelength(2) espostlength(2)
local rc15c = _rc
qui log close pm
local lg15c = fileread("ri_p15c.txt")
local p15cn = strpos(`"`lg15c'"', "Caution: 20/20 rerandomizations failed to estimate; randomization inference is based only on the successful rerandomizations.") > 0
dis "P15c info: rc=`rc15c' completed=" e(ri_completed) " failed=" e(ri_failed) " p=" e(ri_p_att) " end count=`p15cn'"
if `rc15c' != 0 | e(ri_completed) != 0 | e(ri_failed) != 20 | e(ri_p_att) < . | !`p15cn' {
  dis as error "P15c FAIL: a run with no completed replication did not finish with missing randomization inference"
  global pf = $pf + 1
}
cap erase ri_p15c.txt

* ---- P16: all or nothing. Twelve clusters, three treated at t 4, a cluster-level subgroup:
* a draw that puts all three onsets in one subgroup cannot estimate the other subgroup's
* effects, though it estimates the pooled one. Such a replication fails whole: every element
* rests on the same completed replications (e(ri_n) equal to e(ri_completed) on every
* column), the posted draws have no partly-missing row, and the end-of-run count prints once.
* More than 20% of these draws fail, so the run is under safety(off). The same under ritstat
* with event-study horizons ----
cap program drop mkp16
program define mkp16
  clear
  set seed 4242
  set sortseed 4242
  qui set obs 12
  qui gen i = _n
  qui gen ttre = cond(_n <= 3, 4, .)
  qui gen sg = mod(i, 2)
  qui expand 8
  qui bysort i: gen t = _n
  qui gen y = 2*(t >= ttre & ttre < .)*(1 + 0.5*sg) + 0.1*i + rnormal()
end
foreach m in plain tstat {
  mkp16
  local mo = cond("`m'" == "tstat", "esprelength(2) espostlength(2) ritstat", "")
  qui log using ri_p16.txt, text replace name(pm)
  cap noi wooldid y i t ttre, att cluster(i) subgroups(sg) randinf(shuffle) reps(40) rseed(11) safety(off) `mo'
  local rc16 = _rc
  qui log close pm
  if `rc16' != 0 {
    dis as error "P16 FAIL (`m'): rc=`rc16'"
    global pf = $pf + 1
    continue
  }
  mata: N_ = st_matrix("e(ri_n)"); st_local("p16nu", strofreal(sum(N_ :!= st_numscalar("e(ri_completed)"))))
  mata: D_ = st_matrix("e(ridist_b)"); st_local("p16part", strofreal(sum(rowmissing(D_) :> 0))); st_local("p16rows", strofreal(rows(D_)))
  local p16se 0
  if "`m'" == "tstat" {
    mata: S_ = st_matrix("e(ridist_se)"); A_ = st_matrix("e(ri_ase_obs)"); st_local("p16se", strofreal(sum(rowmissing(select(S_, (A_ :> 0) :& (A_ :< .))) :> 0) + (rows(S_) != rows(D_))))
  }
  local lg16 = fileread("ri_p16.txt")
  riend
  local p16n = (length(`"`lg16'"') - length(subinstr(`"`lg16'"', "`riend'", "", .))) / length("`riend'")
  dis "P16 info (`m'): completed=" e(ri_completed) " failed=" e(ri_failed) " columns with n != completed=`p16nu' draw rows=`p16rows' partly-missing rows=`p16part' (se rows: `p16se') end count printed `p16n' time(s)"
  if !(e(ri_failed) > 0 & e(ri_failed) < .) | e(ri_completed) + e(ri_failed) != 40 | `p16nu' != 0 | `p16part' != 0 | `p16se' != 0 | `p16rows' != e(ri_completed) | `p16n' != 1 {
    dis as error "P16 FAIL (`m'): a replication that lost a subgroup's estimates did not fail whole"
    global pf = $pf + 1
  }
}
cap erase ri_p16.txt

* ---- P17: riexact with one completed assignment. Four clusters; the treated one and one
* other share a stratum and the other stratum is untreated, so there are exactly two
* assignments, and the second treats cluster 2, which has no outcome. Only the observed
* assignment completes: under safety(off) (the 20% monitor would stop it first) the run
* finishes, with the rerandomization caution ----
clear
set seed 4244
set sortseed 4244
qui set obs 4
qui gen i = _n
qui gen ttre = cond(_n == 1, 4, .)
qui gen st = 1 + (i >= 3)
qui expand 8
qui bysort i: gen t = _n
qui gen y = 3*(t >= ttre & ttre < .) + 0.1*i + rnormal()
qui replace y = . if i == 2
qui log using ri_p17.txt, text replace name(pm)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact ristrata(st) safety(off)
local rc17 = _rc
qui log close pm
local lg17 = fileread("ri_p17.txt")
local p17f = strpos(`"`lg17'"', "Caution: 1/2 rerandomizations failed to estimate; randomization inference is based only on the successful rerandomizations.") > 0
dis "P17 info: rc=`rc17' completed=" e(ri_completed) " failed=" e(ri_failed) " caution=`p17f'"
if `rc17' != 0 | !`p17f' | e(ri_completed) != 1 | e(ri_failed) != 1 {
  dis as error "P17 FAIL: a riexact run with one completed assignment did not finish with the rerandomization caution"
  global pf = $pf + 1
}
cap erase ri_p17.txt

* ---- P18: an element the observed run did not estimate is left out of inference and does not
* fail replications. The dose is constant within each cohort, so the observed run voids the ame
* block (its estimates are missing; e(b) carries placeholders) while the att side stands. Under
* ritstat every replication's ame entries have no usable standard error, yet no replication
* fails; and the ame rows get no randomization inference p ----
clear
set seed 2010
set sortseed 2010
qui set obs 12
qui gen i = _n
qui gen ttre = cond(mod(_n, 2) == 0, 6, .)
qui gen dose = exp(0.2*mod(i, 5))
qui expand 2
qui bysort i: gen unitid = (i-1)*2 + _n
qui expand 10
qui bysort i unitid: gen t = _n
qui gen y = 0.1*i + 0.05*t + rnormal()
sort i unitid t
qui log using ri_p18.txt, text replace name(pm)
cap noi wooldid y i t ttre, att contreat(dose) contreatcontrols(basic) cluster(i) esf espre(2) espost(1) randinf(shuffle) reps(20) ritstat rseed(3)
local rc18 = _rc
qui log close pm
if `rc18' != 0 {
  dis as error "P18 FAIL: rc=`rc18'"
  global pf = $pf + 1
}
else {
  * the ame columns: missing observed estimate, so no randomization inference p; the att columns
  * carry one
  mata: B_ = st_matrix("e(b)"); P_ = st_matrix("e(ri_p)"); cn_ = st_matrixcolstripe("e(b)"); am_ = strpos(cn_[., 2], "ame") :> 0
  mata: st_local("p18na", strofreal(sum(am_))); st_local("p18ap", strofreal(sum(select(P_', am_) :< .))); st_local("p18tp", strofreal(sum(select(P_', !am_) :>= .)))
  dis "P18 info: completed=" e(ri_completed) " failed=" e(ri_failed) " ame columns=`p18na' with a p=`p18ap', att columns without a p=`p18tp'"
  if e(ri_completed) != 20 | e(ri_failed) != 0 | `p18na' == 0 | `p18ap' != 0 | `p18tp' != 0 {
    dis as error "P18 FAIL: an element the observed run did not estimate failed replications or was inferred on"
    global pf = $pf + 1
  }
}
cap erase ri_p18.txt

* ---- P19: the continuous-treatment plot cells are outside the all-or-nothing rule, so a cell
* can rest on fewer draws than the completed replications. The cell kernel counts such cells
* and their fewest draws (which wooldid_ricellsx prints): three cells over ten completed
* replications, the second missing in two of them ----
matrix P19M = J(3, 6, 1)
matrix rownames P19M = c1 c2 c3
matrix P19A = J(10, 3, .)
mata: P19A_ = rnormal(10, 3, 0, 1); P19A_[(3 \ 7), 2] = J(2, 1, .); st_replacematrix("P19A", P19A_); st_matrixcolstripe("P19A", (J(3, 1, ""), wooldid_bootcellkey("P19M", 0)))
matrix P19C = J(1, 3, 0.1)
mata: st_matrixcolstripe("P19C", st_matrixcolstripe("P19A"))
mata: wooldid_ricellwire("P19M", "P19A", "P19C", "", "", 1, 2, 4, 5, 6, 95, ., 0, 0, 10)
dis "P19 info: short cells=`wdpcshort' fewest draws=`wdpcmin'"
if "`wdpcshort'" != "1" | "`wdpcmin'" != "8" {
  dis as error "P19 FAIL: the cell kernel did not count the one cell resting on 8 of 10 completed replications"
  global pf = $pf + 1
}
mata: wooldid_ricellwire("P19M", "P19A", "P19C", "", "", 1, 2, 4, 5, 6, 95, ., 0, 0, 8)
if "`wdpcshort'" != "0" {
  dis as error "P19 FAIL: a cell resting on every completed replication was counted short"
  global pf = $pf + 1
}

if $pf == 0 dis "RANDINF_ALL_PASS"
else dis as error "RANDINF_FAILS=$pf"
exit, clear

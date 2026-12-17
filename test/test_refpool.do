* test_refpool.do - certification of the reference-pool screen skip in replications
* (wooldid_refatom).
* A replication skips the bycoh and ccref screens only when a condition computed once per run
* proves no replicate pool can fail them (bayes: also after its first replication passes them).
*   R1  the verdict itself, called directly: 1 on design S (counties in states, clustered by state,
*       on the count and the physical universes, and in the randinf() form), 0 on S clustered by
*       unit or unclustered and on designs A and Z. Each part of the condition is pinned by a
*       design it alone decides: U (unbalanced clusters, one atom's spread between the count and
*       the physical bounds: 1 on the count universe, 0 on the physical one), M (S with one state
*       cut to a single county: single-row atoms), S with a dose constant within each
*       (state, i, t) but not over t, and S with one state's doses 1e-9 apart. Two designs the
*       atom bound passes must still be refused: H (safety(off), an i holding treated and
*       never-treated counties, so a replicate can leave its treated rows with no reference row:
*       the onset check) and G (randinf() with a cluster finer than i and a county whose i is
*       missing, out of the observed rows but back in every replication: wooldid_intgate's
*       verdict is 0).
*   R2  design A's hand-built byCohort replicate fails the reference check with r(459).
*       Forcing WOOLDID_REFSKIP lets it reach the separate dose-term check, which must
*       reject the unidentified fit with r(322).
*   R3  designs whose replicates the screens must still refuse (the verdict is 0 there):
*       A (count leg, all five contreatcontrols() types, default safety and safety(off), pinned
*       to the exact failure counts), P (randinf(), i rebuilt) and Z (all draws unidentified
*       with a constant reference-cell dose, only period-loss draws fail with a varying one).
*   R4  design S, where the skip is live: every e() matrix and scalar bit-identical with
*       WOOLDID_REFNOSKIP set (skip off) and unset, across bootstrap standard, bayes, the att_it
*       re-id leg, bootcitype(bca) and randinf() (i rebuilt), pooled and esf;
*       plus bayes on S clustered by unit (verdict 0, the replicate-1 rule alone). No replicate
*       fails in either arm, so identity is not two arms failing alike.
*   R5  byCohort's second failure path (a treated cohort with no reference row) stays out of
*       reach: cohorts cut across the clusters and their early or reference-period rows sit in
*       a few clusters, so replications move each cohort's first period or lose most of its
*       reference rows; skip on and off are bit-identical (the screens refuse nothing the skip
*       lets through), pooled and esf.
*   R6  (last, under a call-counting shim) the skip is taken: the screens run once per
*       replication with WOOLDID_REFNOSKIP set and only in the observed run without it, on the
*       count, re-id, jackknife, bayes and randinf() legs; under bayes clustered by unit (verdict
*       0), in the observed run and the first replication, and every time when the shim refuses
*       the first replication's call (the rule needs a first replication that passed); under
*       standard and randinf() by unit, every time.
*       Every time as well where the verdict must read the right universe: S under an if() that
*       keeps one county per state (the bootstrap universe is the if() sample, not the data),
*       U on the re-id leg (the physical bound), design H2 under safety(off), where onsets
*       differ inside a (state, i, t) cell (the atom carries the onset, and the onset check
*       withholds the leave as well), and design H, whose replicates byCohort's screen must see
*       (the onset check alone withholds it there).
* Run from test/:  "<stata>" -e do test_refpool.do   -> expect REFPOOL_ALL_PASS
clear all
set more off
set linesize 255
set graphics off

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global RP_FAILS 0
cap prog drop rpfail
prog def rpfail
  di as error `"`0'"'
  global RP_FAILS = ${RP_FAILS} + 1
end

* ---------------------------------------------------------------- designs
* A: 50 units = 50 clusters, T = 10. cohort 1 = units 1-10 (onset 6), cohort 2 = 11-20 (onset 8),
* never = 21-50. every reference row has dose 1 except three carriers (units 1, 11, 49) with dose 2
* in their pre-onset rows; a replicate that omits the carriers leaves the pools constant
cap prog drop mkA
prog def mkA
  clear
  set seed 101
  qui set obs 50
  gen unit = _n
  gen i = cond(unit <= 10, 1, cond(unit <= 20, 2, 3))
  gen ttre = cond(i == 1, 6, cond(i == 2, 8, .))
  gen byte carrier = inlist(unit, 1, 11, 49)
  qui expand 10
  bys unit: gen t = _n
  gen byte post = t >= ttre & ttre < .
  gen double dose = cond(post, 1 + runiform(), cond(carrier, 2, 1))
  gen double y = 0.02*unit + 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* P: 30 units = 30 clusters, dose fixed per unit; cohorts of two units (onsets 4, 6, 8), each
* pooling one dose-2 and one dose-1 unit; a rerandomization giving an onset to two dose-1 units
* leaves that cohort's pool constant
cap prog drop mkP
prog def mkP
  clear
  set seed 202
  qui set obs 30
  gen unit = _n
  gen ttre = cond(unit <= 2, 4, cond(unit <= 4, 6, cond(unit <= 6, 8, .)))
  gen i = cond(ttre == 4, 1, cond(ttre == 6, 2, cond(ttre == 8, 3, 4)))
  gen double dose = cond(inlist(unit, 1, 3, 5), 2, 1)
  qui expand 10
  bys unit: gen t = _n
  gen byte post = t >= ttre & ttre < .
  gen double y = 0.02*unit + 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* S: 40 states (clusters) x 25 counties x 10 periods, onset per state (5, 7, never), dose per
* county-period: every (state, i, t) atom carries 25 distinct doses
cap prog drop mkS
prog def mkS
  clear
  set seed 303
  qui set obs 40
  gen state = _n
  gen ttre = cond(mod(state, 3) == 0, 5, cond(mod(state, 3) == 1, 7, .))
  gen i = cond(ttre == 5, 1, cond(ttre == 7, 2, 3))
  qui expand 25
  bys state: gen cty = _n
  gen long unit = state*1000 + cty
  gen double ud = 0.5*rnormal()
  qui expand 10
  bys unit: gen t = _n
  gen byte post = t >= ttre & ttre < .
  gen double dose = exp(ud + 0.3*rnormal())
  gen double y = 0.001*unit/1000 + 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* Z: 30 states, 3 units each (cohort 5, cohort 9, never). reference doses are 1 except the
* cohort-9 unit's t = 8 row (dose 2), so each state's own reference rows hold two doses. the
* never-treated units are observed to t = 7 only, except state 30's, the only control for periods
* 8-10: a replicate without state 30 drops those periods and all reference doses above 1.
* In the original Z, the reference dose is constant within each cohort, so cohort effects
* absorb its variation. Varying the t = 8 reference dose across states identifies the
* common baseline slope. Omitting state 30 still removes all that variation.
cap prog drop mkZ
prog def mkZ
  clear
  set seed 505
  qui set obs 90
  gen state = ceil(_n/3)
  gen k = mod(_n - 1, 3) + 1
  gen unit = _n
  gen ttre = cond(k == 1, 5, cond(k == 2, 9, .))
  gen i = k
  qui expand 10
  bys unit: gen t = _n
  qui drop if k == 3 & t > 7 & state != 30
  gen byte post = t >= ttre & ttre < .
  gen double dose = cond(post, 1 + runiform(), cond(k == 2 & t == 8, 2, 1))
  if "`1'" == "varying" qui replace dose = 2 + state/100 if k == 2 & t == 8
  gen double y = 0.02*unit + 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* X: cohorts cut across the clusters. 40 states x 24 counties (8 per cohort: onset 5, onset 7,
* never), T = 10, dose per county-period. kind pooled: the onset-5 counties are observed from
* t = 1 in state 1 only and from t = 3 elsewhere, the onset-7 counties from t = 1 in state 2 only
* and from t = 4 elsewhere, so a replicate without state 1 or 2 moves that cohort's first period.
* kind esf: the onset-5 counties keep their t = 4 row (the esf reference period) in states 1-3
* only, the onset-7 counties their t = 6 row in states 4-6 only
cap prog drop mkX
prog def mkX
  args kind
  clear
  set seed 606
  qui set obs 40
  gen state = _n
  qui expand 24
  bys state: gen cty = _n
  gen long unit = state*1000 + cty
  gen ttre = cond(cty <= 8, 5, cond(cty <= 16, 7, .))
  gen i = cond(ttre == 5, 1, cond(ttre == 7, 2, 3))
  gen double ud = 0.5*rnormal()
  qui expand 10
  bys unit: gen t = _n
  if "`kind'" == "pooled" {
    qui drop if ttre == 5 & state != 1 & t < 3
    qui drop if ttre == 7 & state != 2 & t < 4
  }
  if "`kind'" == "esf" {
    qui drop if ttre == 5 & state > 3 & t == 4
    qui drop if ttre == 7 & !inrange(state, 4, 6) & t == 6
  }
  gen byte post = t >= ttre & ttre < .
  gen double dose = exp(ud + 0.3*rnormal())
  gen double y = 0.001*unit/1000 + 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* U: 10 states, state 1 with 25 county pairs and the rest with 3, one pair per (state, i) cell;
* every (state, i, t) atom is the pair, doses 1 and 2, except one atom whose doses are 1 and
* 1 + 8e-4. Its sum of squares, 3.2e-7, clears the bound on the count universe (1040 rows: 1.0e-7)
* and not on the physical one (10 clusters x 500 rows: 5.0e-7)
cap prog drop mkU
prog def mkU
  clear
  set seed 707
  qui set obs 10
  gen state = _n
  gen npair = cond(state == 1, 25, 3)
  qui expand npair
  bys state: gen pair = _n
  gen i = mod(pair - 1, 3) + 1
  gen ttre = cond(i == 1, 5, cond(i == 2, 7, .))
  qui expand 2
  bys state pair: gen m = _n
  gen long unit = state*1000 + pair*10 + m
  qui expand 10
  bys unit: gen t = _n
  gen double dose = cond(m == 1, 1, 2)
  qui replace dose = 1 + 8e-4 if state == 2 & i == 3 & t == 1 & m == 2 & pair == 3
  gen byte post = t >= ttre & ttre < .
  gen double y = 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* H2: 30 states, each with one onset-6 county and one never-treated county sharing i = 1 and two
* never-treated counties in i = 2 (onsets differ inside i: a safety(off) design). the (state, i, t)
* cells of i = 1 hold two doses, but each (state, i, t, onset) atom holds one row
cap prog drop mkH2
prog def mkH2
  clear
  set seed 909
  qui set obs 30
  gen state = _n
  qui expand 4
  bys state: gen cty = _n
  gen long unit = state*1000 + cty
  gen i = cond(cty <= 2, 1, 2)
  gen ttre = cond(cty == 1, 6, .)
  qui expand 10
  bys unit: gen t = _n
  gen byte post = t >= ttre & ttre < .
  gen double dose = exp(0.5*rnormal())
  gen double y = 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end

* H: 20 states x 14 counties. i = 1 holds 4 onset-6 counties (observed from t = 1 in state 1 only,
* from t = 3 elsewhere) and 4 never-treated counties observed from t = 1; i = 2 is 6 never-treated
* counties. under esprelength(4) a replicate without state 1 leaves i = 1's treated rows with no
* reference row, which the atom bound cannot see
cap prog drop mkH
prog def mkH
  clear
  set seed 808
  qui set obs 20
  gen state = _n
  qui expand 14
  bys state: gen cty = _n
  gen long unit = state*1000 + cty
  gen i = cond(cty <= 8, 1, 2)
  gen ttre = cond(cty <= 4, 6, .)
  gen double ud = 0.5*rnormal()
  qui expand 10
  bys unit: gen t = _n
  qui drop if cty <= 4 & state != 1 & t < 3
  gen byte post = t >= ttre & ttre < .
  gen double dose = exp(ud + 0.3*rnormal())
  gen double y = 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end
* G: 27 counties (clusters) x 3 establishments x 10 periods; onset 4 for county 1, 6 for counties
* 2-6, never for the rest; county 27's i is missing and its dose is 1 throughout. a rerandomization
* that hands onset 4 to county 27 rebuilds its i and leaves that cohort's pool constant
cap prog drop mkG
prog def mkG
  clear
  set seed 909
  qui set obs 27
  gen county = _n
  gen ttre = cond(county == 1, 4, cond(county <= 6, 6, .))
  gen i = cond(ttre == 4, 1, cond(ttre == 6, 2, 3))
  qui replace i = . if county == 27
  qui expand 3
  bys county: gen est = _n
  gen long unit = county*10 + est
  qui expand 10
  bys unit: gen t = _n
  gen double dose = exp(0.5*rnormal())
  qui replace dose = 1 if county == 27
  gen byte post = t >= ttre & ttre < .
  gen double y = 0.1*t + 0.3*dose + 0.5*dose*post + 0.5*rnormal()
  sort unit t
end

* every e() matrix (by name) vectorised and stacked, then every e() scalar, then the rc
cap prog drop dumpe
prog def dumpe
  args tag rc
  mata: V_`tag' = J(0, 1, .)
  if `rc' == 0 {
    local ms : e(matrices)
    local ms : list sort ms
    local ss : e(scalars)
    local ss : list sort ss
    foreach m of local ms {
      mata: V_`tag' = V_`tag' \ vec(st_matrix("e(`m')"))
    }
    foreach s of local ss {
      mata: V_`tag' = V_`tag' \ st_numscalar("e(`s')")
    }
  }
  mata: V_`tag' = V_`tag' \ `rc'
end

* one call twice, skip forced off (WOOLDID_REFNOSKIP, which the call's own exit clears) and
* left on; both must succeed with no failed replicate, and agree to the bit
cap prog drop onoff
prog def onoff
  args tag mk cmd
  foreach arm in off on {
    `mk'
    if "`arm'" == "off" global WOOLDID_REFNOSKIP 1
    cap noi wooldid `cmd'
    local rc_`arm' = _rc
    if "${WOOLDID_REFNOSKIP}${WOOLDID_REFSKIP}${WOOLDID_REFOKP}" != "" rpfail "`tag' FAIL: a flag outlived the call"
    local nf_`arm' = cond("`e(boot_failed)'" != "", e(boot_failed), e(ri_failed))
    dumpe `tag'_`arm' `rc_`arm''
  }
  if `rc_off' != 0 | `rc_on' != 0 rpfail "`tag' FAIL: rc off `rc_off', on `rc_on' (want 0, 0)"
  if `nf_off' != 0 | `nf_on' != 0 rpfail "`tag' FAIL: failed replicates off `nf_off', on `nf_on' (want 0, 0)"
  mata: st_local("same", strofreal(rows(V_`tag'_off) == rows(V_`tag'_on) && all(V_`tag'_off :== V_`tag'_on)))
  mata: st_local("nel", strofreal(rows(V_`tag'_on)))
  if `same' != 1 rpfail "`tag' FAIL: skip on and skip off differ"
  else di as text "`tag': `nel' elements bit-identical, skip on and off"
  mata: mata drop V_`tag'_off V_`tag'_on
end

* ---------------------------------------------------------------- R1 the verdict
cap prog drop verdict
prog def verdict
  args tag want clus ph
  cap noi wooldid_refatom , ct(dose) clus(`clus') ivar(i) tvar(t) ttrevar(ttre) ifs(1) phys(`ph')
  local rc = _rc
  if `rc' != 0 rpfail "R1 `tag' FAIL: wooldid_refatom rc `rc'"
  else if "`wdrefok'" != "`want'" rpfail "R1 `tag' FAIL: verdict `wdrefok', want `want'"
  else di as text "R1 `tag': verdict `wdrefok'"
end
mkS
verdict S_count 1 state 0
verdict S_phys 1 state 1
verdict S_unit 0 unit 0
verdict S_unclustered 0 "" 0
mkA
verdict A_unit 0 unit 0
mkZ
verdict Z_state 0 state 0
mkZ varying
verdict Z_varying_state 0 state 0
mkU
verdict U_count 1 state 0
verdict U_phys 0 state 1
mkS
qui drop if state == 1 & cty > 1
verdict M_single 0 state 0
mkS
qui replace dose = t + state
verdict S_tdose 0 state 0
mkS
qui replace dose = 1 + 1e-9*mod(cty, 2) if state == 1
verdict S_tiny 0 state 0
mkH
verdict H_atoms 1 state 0
cap noi wooldid_refatom , ct(dose) clus(state) ivar(i) tvar(t) ttrevar(ttre) ifs(1) onset
if _rc != 0 | "`wdrefok'" != "0" rpfail "R1 H_onset FAIL: rc `=_rc' verdict `wdrefok', want 0"
else di as text "R1 H_onset: verdict 0"
* G through the gate the observed randinf() run calls: 0 with county 27 present, 1 without it
foreach g in 0 1 {
  mkG
  if `g' qui drop if county == 27
  global WOOLDID_REFOKP
  cap noi wooldid_intgate , ivar(i) tvar(t) ttrevar(ttre) ifs(i < .) ri clus(county) ct(dose)
  if _rc != 0 | "${WOOLDID_REFOKP}" != "`g'" rpfail "R1 G`g' FAIL: rc `=_rc' WOOLDID_REFOKP ${WOOLDID_REFOKP}, want `g'"
  else di as text "R1 G`g': WOOLDID_REFOKP `g'"
  global WOOLDID_REFOKP
}
* P, clustered by unit, through the same gate: single-row atoms, so the verdict is 0 (R3's P run
* is refused with or without the skip, so it cannot show this)
mkP
global WOOLDID_REFOKP
cap noi wooldid_intgate , ivar(i) tvar(t) ttrevar(ttre) ifs(1) ri clus(unit) ct(dose)
if _rc != 0 | "${WOOLDID_REFOKP}" != "0" rpfail "R1 P_ri FAIL: rc `=_rc' WOOLDID_REFOKP ${WOOLDID_REFOKP}, want 0"
else di as text "R1 P_ri: WOOLDID_REFOKP 0"
global WOOLDID_REFOKP
* the randinf() form returns through the global the randomization-inference engine reads
mkS
cap noi wooldid_refatom , ct(dose) clus(state) ivar(i) tvar(t) ifs(1) ri
if "${WOOLDID_REFOKP}" != "1" rpfail "R1 S_ri FAIL: WOOLDID_REFOKP = ${WOOLDID_REFOKP}, want 1"
global WOOLDID_REFOKP

* ---------------------------------------------------------------- R2 the worker gate
* carriers 1, 11, 49 not drawn, units 2, 12, 48 drawn twice: the byCohort pools are constant
foreach sk in "" 1 {
  mkA
  gen double cnt = cond(inlist(unit, 1, 11, 49), 0, cond(inlist(unit, 2, 12, 48), 2, 1))
  global WOOLDID_REPMODE 1
  global WOOLDID_REFSKIP `sk'
  cap noi wooldid y i t ttre [aw=cnt], contreat(dose) contreatcontrols(byCohort) cluster(unit) fastnose
  local rc = _rc
  local want = cond("`sk'" == "", 459, 322)
  if `rc' != `want' rpfail "R2 FAIL: hand replicate with WOOLDID_REFSKIP `sk' rc `rc', want `want'"
  else di as text "R2 WOOLDID_REFSKIP `sk': rc `rc'"
  if "${WOOLDID_REPMODE}${WOOLDID_REFSKIP}" != "" rpfail "R2 FAIL: a flag outlived the call"
}

* ---------------------------------------------------------------- R3 the screens still refuse
* default safety: basic completes with one replicate excluded, the rest abort at the 20% monitor;
* safety(off): every type completes, excluding exactly the replicates the screens refuse
local a_basic 0 1 0 1
local a_byTreated 459 . 0 10
local a_byTtre 459 . 0 20
local a_byTime 459 . 0 7
local a_byCohort 459 . 0 18
foreach ty in basic byTreated byTtre byTime byCohort {
  forval s = 0/1 {
    mkA
    local so = cond(`s', "safety(off)", "")
    cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(`ty') cluster(unit) bootstrap(standard) reps(30) rseed(1) `so'
    local rc = _rc
    local wrc : word `=2*`s'+1' of `a_`ty''
    local wnf : word `=2*`s'+2' of `a_`ty''
    local nf = .
    if `rc' == 0 local nf = e(boot_failed)
    if `rc' != `wrc' | `nf' != `wnf' rpfail "R3 A `ty' `so' FAIL: rc `rc' failed `nf', want rc `wrc' failed `wnf'"
    else di as text "R3 A `ty' `so': rc `rc' failed `nf'"
  }
}
* P: the screens refuse every replicate. Default safety stops at the 20% monitor; under
* safety(off) the run finishes with all 30 replicates failed and no randomization inference
forval s = 0/1 {
  mkP
  local so = cond(`s', "safety(off)", "")
  cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) randinf(shuffle) reps(30) rseed(1) `so'
  local rc = _rc
  local wrc = cond(`s', 0, 459)
  local nf = .
  if `rc' == 0 local nf = e(ri_failed)
  local wnf = cond(`s', 30, .)
  if `rc' != `wrc' | `nf' != `wnf' rpfail "R3 P `so' FAIL: rc `rc' failed `nf', want rc `wrc' failed `wnf'"
  else di as text "R3 P `so': rc `rc' failed `nf'"
}
* Z with no within-cohort reference variation loses a treated dose slope even when
* state 30 is present. safety(off) allows the observed fit but cannot save any draw.
local zcmd wooldid y i t ttre, contreat(dose) contreatcontrols(basic) esfixedbaseperiod cluster(state)
local zboot bootstrap(standard) reps(30) rseed(1) safety(off)
mkZ
cap noi `zcmd'
local rc = _rc
if `rc' != 322 rpfail "R3 Z constant FAIL: observed rc `rc', want 322"
else di as text "R3 Z constant: observed rc 322"
cap noi `zcmd' `zboot'
local rc = _rc
if `rc' != 459 rpfail "R3 Z constant FAIL: bootstrap rc `rc', want 459"
else di as text "R3 Z constant: bootstrap rc 459"

* With variation in the reference cell, exactly the draws missing state 30 fail.
mkZ varying
cap noi `zcmd' `zboot'
local rc = _rc
local nf = .
if `rc' == 0 local nf = e(boot_failed)
if `rc' != 0 | `nf' != 13 rpfail "R3 Z varying FAIL: rc `rc' failed `nf', want rc 0 failed 13"
else di as text "R3 Z varying: rc `rc' failed `nf'"

* ---------------------------------------------------------------- R4 skip on = skip off
local cc1 contreat(dose) contreatcontrols(byCohort) cluster(state)
local cc2 contreat(dose) contreatcontrols(basic byTime) cluster(state)
local cc3 contreat(dose) contreatcontrols(byTreated byTtre) cluster(state)
forval k = 1/3 {
  onoff S`k'_std mkS "y i t ttre, `cc`k'' bootstrap(standard) reps(10) rseed(1)"
  onoff S`k'_bay mkS "y i t ttre, `cc`k'' bootstrap(bayes) reps(10) rseed(1)"
  onoff S`k'_reid mkS "y i t ttre, att_it `cc`k'' bootstrap(standard) reps(10) rseed(1)"
  onoff S`k'_bca mkS "y i t ttre, `cc`k'' bootstrap(standard) bootcitype(bca) reps(10) rseed(1)"
  onoff S`k'_prm mkS "y i t ttre, `cc`k'' randinf(shuffle) reps(20) rseed(1)"
  onoff S`k'_esf mkS "y i t ttre, `cc`k'' esfixedbaseperiod esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(1)"
}
onoff SU_bay mkS "y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) bootstrap(bayes) reps(10) rseed(1)"

* ---------------------------------------------------------------- R5 bchas out of reach
foreach kind in pooled esf {
  mkX `kind'
  verdict X_`kind' 1 state 0
}
local xc contreat(dose) contreatcontrols(byCohort) cluster(state)
onoff Xp_std "mkX pooled" "y i t ttre, `xc' bootstrap(standard) reps(20) rseed(1)"
onoff Xp_reid "mkX pooled" "y i t ttre, att_it `xc' bootstrap(standard) reps(20) rseed(1)"
onoff Xp_bca "mkX pooled" "y i t ttre, `xc' bootstrap(standard) bootcitype(bca) reps(20) rseed(1)"
onoff Xe_std "mkX esf" "y i t ttre, `xc' esfixedbaseperiod esprelength(2) espostlength(2) bootstrap(standard) reps(20) rseed(1)"
onoff Xe_bca "mkX esf" "y i t ttre, `xc' esfixedbaseperiod esprelength(2) espostlength(2) bootstrap(standard) bootcitype(bca) reps(20) rseed(1)"

* ---------------------------------------------------------------- R6 the skip is taken
* wooldid_amescreen is replaced, from here to the end, by a shim that counts the bycoh and ccref
* calls and hands every call to a copy of the real program (wooldid_amescreen_real, defined from
* the ado's own source), so it changes no number unless RP_FAILAT names a bycoh call for it to
* refuse (the bay1fail leg alone). the counts: 1 + replications (the jackknife fits included)
* with the skip forced off, 1 (the observed run) with it on, and 2 under the bayes replicate-1
* rule alone
mata:
  rpL = cat("`REPO'/wooldidinstall/wooldid.ado")
  rpa = selectindex(rpL :== "prog def wooldid_amescreen, rclass")
  rpe = selectindex(rpL :== "end")
  rpe = min(select(rpe, rpe :> rpa[1]))
  rpB = rpL[rpa[1]..rpe]
  rpB[1] = "prog def wooldid_amescreen_real, rclass"
  st_local("rpok", strofreal(rows(rpa) == 1 & rows(rpB) > 50))
end
if `rpok' != 1 rpfail "R6 FAIL: could not locate wooldid_amescreen in the ado"
tempfile rpsrc
mata: rpfh = fopen(st_local("rpsrc"), "w"); for (rpk = 1; rpk <= rows(rpB); rpk++) fput(rpfh, rpB[rpk]); fclose(rpfh)
cap prog drop wooldid_amescreen_real
qui do "`rpsrc'"
cap prog drop wooldid_amescreen
prog def wooldid_amescreen, rclass
  if strpos(`"`0'"', "mode(bycoh)") global RP_NBY = ${RP_NBY} + 1
  if strpos(`"`0'"', "mode(ccref)") global RP_NCC = ${RP_NCC} + 1
  if strpos(`"`0'"', "mode(bycoh)") & "${RP_FAILAT}" != "" & "${RP_NBY}" == "${RP_FAILAT}" error 459
  wooldid_amescreen_real `0'
  return add
end
cap prog drop screencount
prog def screencount
  args tag want nosk cmd
  mkS
  global RP_NBY 0
  global RP_NCC 0
  if "`nosk'" == "1" global WOOLDID_REFNOSKIP 1
  cap noi wooldid `cmd'
  local rc = _rc
  if `rc' != 0 | ${RP_NBY} != `want' | ${RP_NCC} != `want' rpfail "R6 `tag' FAIL: rc `rc', bycoh calls ${RP_NBY}, ccref calls ${RP_NCC}, want rc 0 and `want' each"
  else di as text "R6 `tag': bycoh and ccref calls `want' each"
end
local sc contreat(dose) contreatcontrols(byCohort) cluster(state)
screencount std_off 6 1 "y i t ttre, `sc' bootstrap(standard) reps(5) rseed(1)"
screencount std_on 1 0 "y i t ttre, `sc' bootstrap(standard) reps(5) rseed(1)"
screencount reid_off 6 1 "y i t ttre, att_it `sc' bootstrap(standard) reps(5) rseed(1)"
screencount reid_on 1 0 "y i t ttre, att_it `sc' bootstrap(standard) reps(5) rseed(1)"
screencount bca_off 46 1 "y i t ttre, `sc' bootstrap(standard) bootcitype(bca) reps(5) rseed(1)"
screencount bca_on 1 0 "y i t ttre, `sc' bootstrap(standard) bootcitype(bca) reps(5) rseed(1)"
screencount bay_off 6 1 "y i t ttre, `sc' bootstrap(bayes) reps(5) rseed(1)"
screencount bay_on 1 0 "y i t ttre, `sc' bootstrap(bayes) reps(5) rseed(1)"
screencount prm_off 21 1 "y i t ttre, `sc' randinf(shuffle) reps(20) rseed(1)"
screencount prm_on 1 0 "y i t ttre, `sc' randinf(shuffle) reps(20) rseed(1)"
screencount bayu_off 6 1 "y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) bootstrap(bayes) reps(5) rseed(1)"
screencount bayu_on 2 0 "y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) bootstrap(bayes) reps(5) rseed(1)"
* the replicate-1 rule takes the leave only from a first replication that passed the screens: the
* shim refuses replicate 1's bycoh call (call 2), so replicates 2-10 must still run them
mkS
global RP_NBY 0
global RP_NCC 0
global RP_FAILAT 2
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) bootstrap(bayes) reps(10) rseed(1)
local rc = _rc
global RP_FAILAT
if `rc' != 0 | ${RP_NBY} != 11 | e(boot_failed) != 1 rpfail "R6 bay1fail FAIL: rc `rc', bycoh calls ${RP_NBY}, failed `=e(boot_failed)', want rc 0, 11 and 1"
else di as text "R6 bay1fail: bycoh calls 11, one replicate failed"
screencount stdu_on 6 0"y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) bootstrap(standard) reps(5) rseed(1)"
screencount prmu_on 21 0 "y i t ttre, contreat(dose) contreatcontrols(byCohort) cluster(unit) randinf(shuffle) reps(20) rseed(1)"
screencount stdif_on 6 0 "y i t ttre if cty == 1, `sc' bootstrap(standard) reps(5) rseed(1)"
cap prog drop screenmk
prog def screenmk
  args tag want mk cmd
  `mk'
  global RP_NBY 0
  global RP_NCC 0
  cap noi wooldid `cmd'
  local rc = _rc
  if `rc' != 0 | ${RP_NBY} != `want' | ${RP_NCC} != `want' rpfail "R6 `tag' FAIL: rc `rc', bycoh calls ${RP_NBY}, ccref calls ${RP_NCC}, want rc 0 and `want' each"
  else di as text "R6 `tag': bycoh and ccref calls `want' each"
end
screenmk Ustd_on 1 mkU "y i t ttre, `sc' bootstrap(standard) reps(5) rseed(1)"
screenmk Ureid_on 6 mkU "y i t ttre, att_it `sc' bootstrap(standard) reps(5) rseed(1)"
screenmk H2_on 6 mkH2 "y i t ttre, `sc' safety(off) bootstrap(standard) reps(5) rseed(1)"
* H: a replicate the bycoh screen refuses never reaches ccref, so only the bycoh calls are counted
mkH
global RP_NBY 0
cap noi wooldid y i t ttre, `sc' esprelength(4) safety(off) bootstrap(standard) reps(5) rseed(1)
local rc = _rc
if `rc' != 0 | ${RP_NBY} != 6 rpfail "R6 H_on FAIL: rc `rc', bycoh calls ${RP_NBY}, want rc 0 and 6"
else di as text "R6 H_on: bycoh calls 6"

if ${RP_FAILS} == 0 di as result "REFPOOL_ALL_PASS"
else di as error "REFPOOL: ${RP_FAILS} failure(s)"

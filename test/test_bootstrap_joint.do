* test_bootstrap_joint.do - bootstrap subgroup contrasts, subgroup-equality tests and CI
* flavours. Run from test/: stata-mp -e do test_bootstrap_joint.do
* ET3 pwsgs z-column fill under bootcitype(wald), and the across-subgroup equality p posted;
* ET4 percentile AND bias-corrected CIs EXACT vs the bstat oracle fed our own replication matrix
* + the observed estimates (the odd-rep-count case that separates the classic percentile rule
* from interpolation); ET7 z0 convention == bstat; ET8 with three or more subgroups (base-level
* marker in the pairwise rownames) no pairwise row keeps an analytic value; ET9 no analytic
* across-subgroup equality p survives a bootstrap run; ET10r a replication that loses a subgroup's
* coefficients fails whole and every count is the completed count; ET12 the replication-failure monitor
* (ET12c a threshold crossed with under 20% of reps() left); ET17 the post-loop equality tests
* rest on exactly the completed replications; ET14 a replication-mode fit of the observed data
* agrees with the observed fit.
* Prints BOOTJOINT_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0
cap prog drop mkpan
prog def mkpan
  clear
  set obs 12
  gen unit = _n
  gen s = ceil(unit/4)
  gen sg = mod(unit, 2)
  gen ttre = cond(unit<=4, 4, cond(unit<=8, 6, .))
  expand 8
  bysort unit: gen t = _n
  set seed 11
  gen y = 2*(t>=ttre & ttre<.) + 0.3*(t>=ttre & ttre<.)*sg + 0.1*unit + 0.05*t + rnormal()
end

* ---- E-T3: pwsgs filled + allsgssame boot equality test
mkpan
* TWO RUNS: run B posts the across-subgroup equality scalar on bootstrap(standard),
* unclustered and att-only (att_it needs cluster() under bootstrap(standard)); run A is the
* contrast algebra: "z == est/se" is a property of the STANDARD-DEVIATION family, so it asks
* for bootcitype(wald), and it carries att alone: bootstrap(bayes) is refused with att_it under
* every safety() setting
qui wooldid y unit t ttre, att esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(30) rseed(7) safety(off)
scalar allsg_B = e(joint_att_allsgssame)
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(bayes) reps(30) rseed(7) bootcitype(wald)
matrix P = e(pwsgs)
local pc : colnames P
di "ET3_PWCOLS=[`pc'] se11=" P[1,2] " allsg(run B)=" allsg_B
if P[1,2] >= . | P[1,2] <= 0 | allsg_B >= . {
  di as error "ET3 FAIL"
  local ++fails
}
if reldif(P[1,3], P[1,1]/P[1,2]) > 1e-12 {
  di as error "ET3b FAIL: z != est/se"
  local ++fails
}

* ---- E-T4: CI trio vs bstat oracle on OUR bootdist + comparator
mkpan
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(35) rseed(12) level(90)
matrix BD = e(bootdist)
matrix CMP = e(boot_comparator)
matrix CIP = e(boot_ci_percentile)
matrix CIB = e(boot_ci_bc)
preserve
clear
qui svmat double BD, names(bsv)
local nb = colsof(BD)
forval c = 1/`nb' {
  rename bsv`c' _bs_`c'
}
local cn : colfullnames BD
local k 0
foreach nm of local cn {
  local ++k
  label var _bs_`k' "[x]`nm'"
}
matrix OBSST = CMP
matrix colnames OBSST = `cn'
qui bstat _bs_*, stat(OBSST) n(96) level(90)
matrix OCIP = e(ci_percentile)
matrix OCIB = e(ci_bc)
restore
di "ET4_CIP_DIFF=" mreldif(CIP, OCIP) " CIB_DIFF=" mreldif(CIB, OCIB)
if mreldif(CIP, OCIP) > 1e-12 | mreldif(CIB, OCIB) > 1e-12 {
  di as error "ET4 FAIL"
  local ++fails
}

* ---- E-T8: with THREE OR MORE subgroups Stata marks the
* base level in the pairwise rownames (1vs0bn.sg, not 1vs0.sg). A mapping that does
* not tolerate the marker leaves those rows carrying ANALYTIC se/t/p/CI inside a
* table the display attributes to the bootstrap covariance - measured at 46x too
* small, z=-67, p=2e-33. No row may retain the analytic value, and any row that
* cannot be mapped must be blank rather than analytic. The fixture is the binary panel
* without cluster(), so robust, whose analytic contrast standard errors are usable, so every
* row is live on the analytic side and the comparison has something to compare. The bootstrap
* run's observed fit uses the same robust variance, so a leaked analytic row would equal PA
* exactly; the premise is checked on the hidden e(V_analytic) of the bootstrap run.
use "`REPO'/test/data/dta_binary.dta", clear
cap drop sg3
gen sg3 = mod(i, 3)
tempfile d3sg
save `d3sg'
qui wooldid y i t ttre, att esprelength(3) espostlength(2) subgroups(sg3) safety(off)
matrix PA = e(pwsgs)
matrix ET8_VA = e(V)
use `d3sg', clear
qui wooldid y i t ttre, att esprelength(3) espostlength(2) subgroups(sg3) safety(off) bootstrap(bayes) reps(30) rseed(21)
matrix PB = e(pwsgs)
local nr = rowsof(PB)
local et8vrel .
cap matrix ET8_VB = e(V_analytic)
if _rc == 0 cap local et8vrel = mreldif(ET8_VA, ET8_VB)
di "ET8 premise: mreldif(V_analytic of the bootstrap run, V of the analytic run)=`et8vrel'"
if `et8vrel' != 0 {
  di as error "ET8 FAIL (VACUOUS): the bootstrap run's observed fit does not carry the analytic run's variance, so a leaked row could not be recognised"
  local ++fails
}
* the premise: the base-level marker is in the row names
local et8rn : rowfullnames PB
if strpos("`et8rn'", "bn.sg3") == 0 {
  di as error "ET8 FAIL (VACUOUS): no pairwise row name carries the base-level marker"
  local ++fails
}
local et8leak 0
local et8halfblank 0
local et8live 0
forval r = 1/`nr' {
  if PA[`r',2] < . & PB[`r',2] < . {
    if reldif(PA[`r',2], PB[`r',2]) == 0 local ++et8leak
  }
  if PB[`r',2] >= . & PB[`r',4] < . local ++et8halfblank
  if PA[`r',2] < . & PB[`r',2] < . local ++et8live
}
di "ET8_rows=" `nr' " analytic_leaks=" `et8leak' " half_blank=" `et8halfblank' " live_both=" `et8live'
if `et8live' == 0 {
  di as error "ET8 FAIL (VACUOUS): no contrast row is live on both the analytic and bootstrap side"
  local ++fails
}
if `et8leak' > 0 | `et8halfblank' > 0 {
  di as error "ET8 FAIL: analytic inference survived into e(pwsgs)"
  local ++fails
}

* ---- E-T7: the z0 convention pinned vs bstat, on draws that tie the comparator
clear
set seed 77
set obs 30
gen double s1 = round(rnormal(2, .5), .25)
* comparator value planted to tie with several reps
count if s1 == 2
local nties = r(N)
di "PLANTED_TIES=" `nties'
rename s1 _bs_1
label var _bs_1 "[a]x"
matrix OBS = (2)
matrix colnames OBS = a:x
qui bstat _bs_1, stat(OBS) n(50) level(90)
scalar z0plain = el(e(z0),1,1)
* our formulas
qui sum _bs_1
mata: v = st_data(., "_bs_1"); c = 2
mata: st_numscalar("ourplain", invnormal(sum(v :<= c)/rows(v)))
di "ET7_TIESPIN plain: bstat=" z0plain " ours=" ourplain " diff=" reldif(z0plain, ourplain)

if reldif(z0plain, ourplain) > 0 {
  di as error "ET7 FAIL: z0 convention diverges from bstat"
  local ++fails
}

* ---- E-T9: NO ANALYTIC across-subgroup equality p-value survives a bootstrap run.
* REGRESSION TEST for a leak: the worker posts contreat twins via subinstr(item,"att","ame"),
* which yields ame_i and ame_itime, so a blanking loop in wooldid_bootjnt over a STATIC
* six-name item list would miss both. Under bootstrap(bayes) + contreat() + subgroups() with
* att_i/att_itime, four ANALYTIC equality p-values would print while the footer asserted they
* were absent and e(boot_sgjt_absent) was set - the disclosure contradicting the output.
*
* This test is written to FAIL LOUDLY RATHER THAN VACUOUSLY: it first checks that the
* ANALYTIC baseline actually produces the ame_* scalars, because a fixture that does not
* would let the bootstrap leg pass while checking nothing.
*
* NB: `clear', NOT `clear all'. `clear all' drops loaded PROGRAMS, which would discard the
* working-tree wooldid this file `do'-loaded at the top and silently fall through to the
* INSTALLED copy on the adopath - the test would then be exercising a different version of
* the package than the one under test, and its rc would be meaningless.
clear
set more off
set seed 777
set sortseed 777
set obs 12
gen grp = _n
gen ttre = .
replace ttre = 4 if mod(grp,3) == 0
replace ttre = 6 if mod(grp,3) == 1
gen gfe = rnormal()
expand 4
bysort grp: gen person = _n + 100*grp
gen sg = 1 + mod(_n,2)
gen pfe = rnormal()
expand 8
bysort person: gen t = _n
gen w = 0.5 + rchi2(3)
gen c = 0.3 + 1.5*runiform()
gen post = (t >= ttre & ttre != .)
gen eff = cond(sg==1, 1.0, 0.5)
gen y = 2 + gfe + pfe + 0.04*(t-1) + eff*post + 0.6*c*post + rnormal(0, 0.6)
tempfile fxeq
save `fxeq'
local EQB att att_i att_itime cluster(person) subgroups(sg) contreat(c) ///
    contreatcontrols(basic) esprelength(2) espostlength(2) safety(off)
use `fxeq', clear
cap qui wooldid y grp t ttre [aw=w], `EQB'
local eq_rc0 = _rc
local eq_present 0
foreach nm in ame ame_i ame_itime pre_ame pre_ame_i pre_ame_itime att att_i att_itime pre_att pre_att_i pre_att_itime {
  local eqa_`nm' = e(joint_`nm'_allsgssame)
  if e(joint_`nm'_allsgssame) < . & strpos("`nm'", "ame") > 0 local ++eq_present
}
use `fxeq', clear
* the bootstrap leg runs bootstrap(standard): bootstrap(bayes) is refused with att_i and
* att_itime whatever safety() is set to, and the blanking loop is the same for both modes
cap qui wooldid y grp t ttre [aw=w], `EQB' bootstrap(standard) reps(12) rseed(101)
local eq_rc1 = _rc
* the equality tests are PRESENT under bootstrap as fixed-metric rank tests;
* a "leak" is an equality p that EQUALS its analytic baseline
* value (an add-one share of at most 13 replications cannot coincide with a chi2 tail
* probability except by construction), or an analytic value standing where the bootstrap
* produced none
local eq_leaked 0
local eq_bootpresent 0
foreach nm in ame ame_i ame_itime pre_ame pre_ame_i pre_ame_itime att att_i att_itime pre_att pre_att_i pre_att_itime {
  if e(joint_`nm'_allsgssame) < . {
    local ++eq_bootpresent
    if "`eqa_`nm''" != "" & "`eqa_`nm''" != "." {
      if reldif(e(joint_`nm'_allsgssame), `eqa_`nm'') < 1e-12 {
        local ++eq_leaked
        di as error "ET9 leaked: joint_`nm'_allsgssame = " e(joint_`nm'_allsgssame) " equals the analytic value"
      }
    }
  }
}
di "ET9_rc0=`eq_rc0' rc1=`eq_rc1' analytic_ame_present=`eq_present' boot_present=`eq_bootpresent' leaked=`eq_leaked' sgjt_absent=[`e(boot_sgjt_absent)']"
if `eq_rc0' != 0 | `eq_rc1' != 0 {
  di as error "ET9 FAIL (VACUOUS): a run errored, so the leak check proved nothing"
  local ++fails
}
else if `eq_present' == 0 {
  di as error "ET9 FAIL (VACUOUS): the analytic baseline posts no ame_* equality scalars, so this fixture cannot exhibit the leak it guards"
  local ++fails
}
else if `eq_leaked' > 0 {
  di as error "ET9 FAIL: `eq_leaked' analytic equality p-value(s) survived a bootstrap run"
  local ++fails
}

* ---- ET10r: the replicate rule on an unclustered resample. A resample can lose every unit of one
* subgroup's cohort, so a replication comes back without that subgroup's coefficients. Such a
* replication fails whole (measured: 6 of 40 on this seed), and every per-estimate count -
* e(boot_navail), e(boot_N_V) and the rows of e(bootdist) - is the completed count; the run's
* across-subgroup equality test rests on those replications and is posted, in (0,1]
mkpan
cap qui wooldid y unit t ttre, att esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(40) rseed(7)
local rc10 = _rc
local p10 = e(joint_att_allsgssame)
di "ET10r_run rc=`rc10' allsgssame=" `p10'
if `rc10' == 0 {
  local et10d = e(boot_completed)
  matrix ET10_NA = e(boot_navail)
  mata: st_local("et10u", strofreal(all(st_matrix("ET10_NA") :== `et10d') & rows(st_matrix("e(bootdist)")) == `et10d'))
  di "ET10r completed=`et10d' failed=" e(boot_failed) " N_V=" e(boot_N_V) " uniform counts=`et10u'"
  if e(boot_failed) != 6 | `et10d' != 34 | e(boot_N_V) != 34 | !`et10u' {
    di as error "ET10r FAIL: replications that lost a subgroup's coefficients must fail whole and leave every count at the completed count (want 6 failed, 34 completed)"
    local ++fails
  }
}
if `rc10' != 0 | `p10' >= . | `p10' <= 0 | `p10' > 1 {
  di as error "ET10r FAIL: the subgroup-equality test is not posted (in (0,1]) on the unclustered resample"
  local ++fails
}

* ---- ET12: the replication-failure monitor. 12 units, a one-unit subgroup that a cluster
* resample often loses, reps(2): a replication that lacks that subgroup's coefficients fails
* whole, so one failure is already 20% of reps(). Measured: seeds 1, 3 and 6 lose one of the
* two replications, seed 2 both.
* (a) default safety stops at the first failure with r(459) and the monitor's error, and the
*     caller's e() is the one it had before the call (the store left by the run before it);
* (b) safety(off) prints the monitor's caution once and carries on: on seeds 1, 3 and 6 one
*     replication completes, the end-of-run count says 1 of 2 failed, and the equality tests
*     that cannot be formed from one replication are blank, flagged in e() with their reason,
*     nostatistic, and named by no caution; on seed 2 nothing completes
*     and the run ends in the no-replication error
clear
set obs 12
gen unit = _n
gen ttre = cond(unit <= 3, 4, cond(unit <= 8, 6, .))
gen sgc = cond(unit == 1, 2, 1)
expand 10
bysort unit: gen t = _n
set seed 4242
gen y = 1.2*(t >= ttre & ttre < .) + 0.1*unit + 0.05*t + rnormal()
tempfile et12d
qui save `et12d'
cap prog drop et12run
prog def et12run
  * et12run <tag> <wooldid arguments>: runs with a linesize-255 text log and hands back the rc
  * and the number of times each needle printed
  gettoken tag 0 : 0
  local ls0 = c(linesize)
  set linesize 255
  qui log using boot_joint_et12.txt, text replace name(et12)
  cap noi wooldid `0'
  local rc = _rc
  qui log close et12
  set linesize `ls0'
  local lg = fileread("boot_joint_et12.txt")
  cap erase boot_joint_et12.txt
  local k 0
  foreach nd in "Error: 20% of bootstrap replicates have failed to estimate. To proceed anyway, set safety(off)." "Caution: 20% of bootstrap replicates have failed to estimate" "Caution: 1/2 replicates failed to estimate; bootstrap inference is based only on the successful replicates." "Error: none of the 2 bootstrap replications estimated successfully." "subgroup-equality test could not be reported" {
    local ++k
    c_local et12n`k'_`tag' = (length(`"`lg'"') - length(subinstr(`"`lg'"', "`nd'", "", .))) / length("`nd'")
  }
  c_local et12rc_`tag' `rc'
end
local et12bad 0
foreach S in 1 2 3 6 {
  use `et12d', clear
  qui wooldid y unit t ttre, att cluster(unit) esprelength(2) espostlength(1)
  matrix ET12_B0 = e(b)
  et12run d`S' y unit t ttre, att cluster(unit) esprelength(2) espostlength(1) subgroups(sgc) bootstrap(standard) reps(2) rseed(`S')
  local et12keep = ("`e(boot_method)'" == "" & mreldif(e(b), ET12_B0) == 0)
  di "ET12a seed `S': rc=`et12rc_d`S'' stop error printed `et12n1_d`S'' caller e() kept=`et12keep'"
  if `et12rc_d`S'' != 459 | `et12n1_d`S'' != 1 | `et12n2_d`S'' != 0 | !`et12keep' local ++et12bad
  use `et12d', clear
  et12run o`S' y unit t ttre, att cluster(unit) esprelength(2) espostlength(1) subgroups(sgc) bootstrap(standard) reps(2) rseed(`S') safety(off)
  di "ET12b seed `S': rc=`et12rc_o`S'' stop error `et12n1_o`S'' monitor caution `et12n2_o`S'' end count `et12n3_o`S'' none-completed error `et12n4_o`S''"
  if `et12n1_o`S'' != 0 | `et12n2_o`S'' != 1 local ++et12bad
  if `S' == 2 {
    if `et12rc_o`S'' != 459 | `et12n4_o`S'' != 1 local ++et12bad
  }
  else {
    di "ET12b seed `S': completed=" e(boot_completed) " failed=" e(boot_failed) " absent=[`e(boot_sgjt_absent)'] reason=[`e(boot_sgjt_reason)'] equality p=[`e(joint_att_allsgssame)'] per-test caution `et12n5_o`S''"
    if `et12rc_o`S'' != 0 | `et12n3_o`S'' != 1 | e(boot_completed) != 1 | e(boot_failed) != 1 | "`e(boot_sgjt_absent)'" != "1" | "`e(boot_sgjt_reason)'" != "nostatistic" local ++et12bad
    if "`e(joint_att_allsgssame)'" != "." | `et12n5_o`S'' != 0 local ++et12bad
  }
}
if `et12bad' != 0 {
  di as error "ET12 FAIL: `et12bad' check(s) of the failure monitor failed (default safety must stop with the caller's e() kept; safety(off) must caution once and finish)"
  local ++fails
}
else di as result "ET12 PASS: the failure monitor stops at 20% under default safety and cautions once under safety(off)"

* ---- ET12c: a failure threshold crossed with fewer than 20% of reps() still to run does not stop the
* run. On this fixture seed 10 fails replication 2 of 2 only: 1 failure is 20% of reps(2) and nothing is
* left to run, so default safety prints the monitor's caution once and finishes with one replication
use `et12d', clear
et12run d10 y unit t ttre, att cluster(unit) esprelength(2) espostlength(1) subgroups(sgc) bootstrap(standard) reps(2) rseed(10)
di "ET12c: rc=`et12rc_d10' stop error `et12n1_d10' monitor caution `et12n2_d10' end count `et12n3_d10' completed=" e(boot_completed) " failed=" e(boot_failed) " equality absent=[`e(boot_sgjt_absent)'] per-test caution `et12n5_d10'"
if `et12rc_d10' != 0 | `et12n1_d10' != 0 | `et12n2_d10' != 1 | `et12n3_d10' != 1 | e(boot_completed) != 1 | e(boot_failed) != 1 | "`e(boot_sgjt_absent)'" != "1" | `et12n5_d10' != 0 {
  di as error "ET12c FAIL: a late crossing of the 20% threshold must caution once and finish under default safety, its unformable tests blank and flagged with no per-test caution"
  local ++fails
}

* ---- ET17: the tests that are formed after the loop from listwise-complete accumulator rows rest on
* exactly the completed replications: randinf()'s equality tests (with and without ritstat) and
* the bootstrap's fixed-metric equality tests. Nothing here is computed inside a replication, so the replicate rule needs no test-statistic clause for them; an
* in-replication statistic added to either engine would break this count
local et17bad 0
foreach leg in "ri randinf(shuffle)_reps(20)_rseed(11235) esfixedbaseperiod_esrelativeto(-1)" "rits randinf(shuffle)_reps(20)_rseed(11235)_ritstat esfixedbaseperiod_esrelativeto(-1)" "boot bootstrap(standard)_reps(10)_rseed(14142) " "bayes bootstrap(bayes)_reps(10)_rseed(14142) " {
  local tag : word 1 of `leg'
  local eng = subinstr("`: word 2 of `leg''", "_", " ", .)
  local xo = subinstr("`: word 3 of `leg''", "_", " ", .)
  use "data/dta_binary", clear
  qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
  cap qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) `xo' subgroups(sg) `eng'
  if _rc != 0 {
    di as error "ET17 `tag': rc=" _rc
    local ++et17bad
    continue
  }
  local pre = cond("`tag'" == "ri" | "`tag'" == "rits", "ri", "boot")
  local done = e(`pre'_completed)
  local mats `pre'_sgW
  local ncols 0
  foreach m of local mats {
    cap confirm matrix e(`m')
    if _rc != 0 {
      di as error "ET17 `tag': e(`m') not posted"
      local ++et17bad
      continue
    }
    matrix ET17M = e(`m')
    mata: M = st_matrix("ET17M"); st_local("et17x", strofreal(sum(colsum(M :< .) :!= st_numscalar("e(`pre'_completed)")))); st_local("et17c", strofreal(cols(M)))
    local ncols = `ncols' + `et17c'
    if `et17x' != 0 local ++et17bad
    di "ET17 `tag' e(`m'): `et17c' column(s), `et17x' with a count other than the `done' completed"
  }
  if `ncols' == 0 local ++et17bad
}
if `et17bad' != 0 {
  di as error "ET17 FAIL: a test formed after the loop rests on a count other than the completed replications (or the fixture posted no test)"
  local ++fails
}

* ---- ET14: the premise of taking the comparator from the observed run. A replication-mode fit
* of the observed data (what each replication runs, with every weight 1) must agree with the
* observed fit on every surface the engine reads off the observed run: the e(b) column set and
* values, the event-study coefficients, the iteffects cell keys and the pairwise row names. A test, not a runtime check. The
* replication option strings after the colon are written out by hand to match the ones the
* shell builds for each command (fastnose, esrelativeto(), no display or test options), so a change to the shell's string must be mirrored here
mkpan
cap prog drop et14
prog def et14
  * et14 <tag> <bootstrap command options> : <replication options>
  gettoken tag 0 : 0
  gettoken bo 0 : 0, parse(":")
  gettoken colon 0 : 0, parse(":")
  qui wooldid y unit t ttre, `bo' reps(2) rseed(1) safety(off)
  matrix ET14_b = e(b)
  local n0 : colfullnames e(b)
  local p0
  cap confirm matrix e(pwsgs)
  if _rc == 0 local p0 : rowfullnames e(pwsgs)
  local es0
  foreach fk in att att_s0 att_s1 {
    cap confirm matrix e(b_es_`fk')
    if _rc == 0 {
      matrix ET14_es_`fk' = e(b_es_`fk')
      local es0 `es0' `fk'
    }
  }
  local gt0 = 0
  cap confirm matrix e(iteffects)
  if _rc == 0 {
    matrix ET14_gt = e(iteffects)
    local gt0 1
  }
  global WOOLDID_REPMODE 1
  cap qui wooldid y unit t ttre, `0'
  local rc = _rc
  global WOOLDID_REPMODE
  local bad = (`rc' != 0)
  if !`bad' {
    local bad = ("`n0'" != "`: colfullnames e(b)'") | (mreldif(ET14_b, e(b)) > 1e-12)
    local p1
    cap confirm matrix e(pwsgs)
    if _rc == 0 local p1 : rowfullnames e(pwsgs)
    if "`p0'" != "`p1'" local bad 1
    foreach fk of local es0 {
      cap confirm matrix e(b_es_`fk')
      if _rc local bad 1
      else if mreldif(ET14_es_`fk', e(b_es_`fk')) > 1e-12 local bad 1
    }
    if `gt0' {
      mata: G0 = st_matrix("ET14_gt"); G1 = st_matrix("e(iteffects)"); st_local("gtok", strofreal(rows(G0) == rows(G1) ? (all(G0[., (1, 2, 4)] :== G1[., (1, 2, 4)]) & mreldif(G0[., 5], G1[., 5]) <= 1e-12) : 0))
      if !`gtok' local bad 1
    }
  }
  * vacuity: the leg must carry the event-study block and the pairwise table, and the fast leg
  * the iteffects cells, or it checks nothing
  if "`es0'" == "" | "`p0'" == "" | ("`tag'" == "fast" & !`gt0') local bad 1
  di "ET14 `tag': rc=`rc' agree=" !`bad' " es=[`es0'] iteffects=`gt0' pairwise rows=`: word count `p0''"
  c_local et14bad_`tag' `bad'
end
et14 fast att cluster(unit) esprelength(2) espostlength(1) subgroups(sg) iteffects bootstrap(standard) : att fastnose cluster(unit) iteffects subgroups(sg) esprelength(2) espostlength(1) esrelativeto(-1) safety(off)
if `et14bad_fast' {
  di as error "ET14 FAIL: a replication-mode fit of the observed data does not reproduce the observed fit"
  local ++fails
}

if `fails' == 0 di as result "BOOTJOINT_ALL_PASS"
else di as error "BOOTJOINT_FAILS=`fails'"

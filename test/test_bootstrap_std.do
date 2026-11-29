* test_bootstrap_std.do - engine validation: standard (resampling) mode.
* Run from test/: stata-mp -e do test_bootstrap_std.do
* DO1: rep-by-rep matching proof vs the OFFICIAL bootstrap prefix, same seed (count
* path; weight-injection == physical resampling ULP class). DO2: count path == re-id
* path for att (same-seed coherence across the split-engine legs). DO3: att_it under the
* re-id leg yields a usable se, and bootstrap(bayes) with att_it is refused under safety(off).
* DO4 failed-rep counting; DO5 observation-level; DO6 weighted + points never move;
* DO7 subgroups under the re-id leg; DO8 latticeignoreweights bins each replication's
* resample on the count and bayes legs. DO9 and DO10 the bias-correction z0 under ties with the
* estimate (a Mata leg on hand-built draws and a data leg on a 6-cluster re-id panel). Prints
* BOOTSTD_ALL_PASS iff all pass.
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
  gen w0 = 0.5 + mod(unit, 3)
end

* ---- D-O1: MATCHING PROOF vs the official prefix, same seed, att, count path
mkpan
tempfile offsav
qui bootstrap _b, reps(15) seed(31459) cluster(unit) idcluster(ni) nowarn saving(`offsav', double every(1)): wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) fastnose
preserve
use `offsav', clear
mkmat _b_*, matrix(OFF)
restore
mkpan
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(15) rseed(31459)
matrix ENG = e(bootdist)
local w1 0
forval r = 1/15 {
  forval c = 1/`=colsof(OFF)' {
    local w1 = max(`w1', reldif(ENG[`r',`c'], OFF[`r',`c']))
  }
}
di "DO1_OFFICIAL_MATCH_MAXRELDIF=" `w1'
if `w1' > 1e-10 {
  di as error "DO1 FAIL"
  local ++fails
}

* ---- D-O2: count path == re-id path for att (same seed; weight==duplication)
mkpan
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(12) rseed(777)
matrix CNT = e(bootdist)
mkpan
qui wooldid y unit t ttre, att att_it cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(12) rseed(777)
matrix RID = e(bootdist)
local rn : colfullnames RID
local k 0
local attcol 0
foreach nm of local rn {
  local ++k
  if "`nm'" == "main_att" local attcol `k'
}
local w2 0
forval r = 1/12 {
  local w2 = max(`w2', reldif(CNT[`r',1], RID[`r',`attcol']))
}
di "DO2_COUNT_VS_REID_ATT_MAXRELDIF=" `w2'
if `w2' > 1e-10 {
  di as error "DO2 FAIL"
  local ++fails
}

* ---- D-O3: att_it under re-id runs and yields a usable se; bootstrap(bayes) with att_it,
* whose reweighting cannot resample the cells, is refused, safety(off) included
mkpan
cap qui wooldid y unit t ttre, att_it cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(12) rseed(777) safety(off)
local do3b = _rc
mkpan
qui wooldid y unit t ttre, att_it cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(12) rseed(777)
scalar itse_s = el(e(wdidmainresults),1,2)
di "DO3_ATTIT_SE_standard_reid=" itse_s " bayes_safetyoff_rc=`do3b'"
if itse_s >= . | itse_s <= 0 | `do3b' != 198 {
  di as error "DO3 FAIL: re-id att_it se missing (" itse_s "), or bootstrap(bayes) with att_it under safety(off) was not refused (rc `do3b')"
  local ++fails
}

* ---- D-O4: failed-rep counting (draws losing all never-treated -> r459 reps)
clear
set obs 4
gen unit = _n
gen ttre = cond(unit<=2, 4, .)
expand 8
bysort unit: gen t = _n
set seed 5
gen y = 1.5*(t>=ttre & ttre<.) + 0.2*unit + rnormal()
cap noi wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(40) rseed(9)
di "DO4_RC=" _rc " completed=" e(boot_completed) " failed=" e(boot_failed)
if _rc != 0 {
  di as error "DO4 FAIL rc"
  local ++fails
}
else if e(boot_failed) == 0 {
  di as error "DO4 FAIL: expected some failed reps on a 4-cluster design"
  local ++fails
}

* ---- D-O5: obs-level (no cluster) standard bootstrap
mkpan
cap qui wooldid y unit t ttre, att esprelength(1) espostlength(1) bootstrap(standard) reps(15) rseed(21)
di "DO5_OBSLEVEL_RC=" _rc " completed=" e(boot_completed)
if _rc != 0 {
  di as error "DO5 FAIL"
  local ++fails
}

* ---- D-O6: weighted standard run + points never move
mkpan
qui wooldid y unit t ttre [aw=w0], att cluster(unit) esprelength(1) espostlength(1)
matrix OB = e(b)
mkpan
cap qui wooldid y unit t ttre [aw=w0], att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(12) rseed(3)
di "DO6_RC=" _rc " bdiff=" mreldif(OB, e(b))
if _rc != 0 | mreldif(OB, e(b)) > 0 {
  di as error "DO6 FAIL"
  local ++fails
}

* ---- D-O7: SG + standard re-id
mkpan
cap qui wooldid y unit t ttre, att att_it cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(12) rseed(6)
di "DO7_SG_REID_RC=" _rc " completed=" e(boot_completed)
if _rc != 0 {
  di as error "DO7 FAIL"
  local ++fails
}

* ---- D-O8: latticeignoreweights ignores the SAMPLE
* weight, not the resample. The count leg and bayes carry a replicate as [aw = base weight x
* multiplicity], and the lattice under latticeignoreweights keeps the multiplicity: dropping
* the whole weight would bin the distinct drawn rows (bayes: the original sample) rather
* than the resample. On unweighted data the option is then a no-op on both legs, draw for draw, as
* it is analytically; with a sample weight the count leg equals the re-id leg (which bins the
* physically expanded resample) as DO2's att column does.
* The fixture is the suite's dense continuous panel, clustered at its cohort i, where every
* lattice(all 3) piece carries dose variation. Its dose_common puts the same value grid in every
* cohort, so the pooled tercile cut points are the same under any reweighting of the cohorts and
* the leg could not see whether the multiplicity reached the lattice. dose_d8 shifts the grid
* by 0, 0.03 or 0.06 with the cohort, so the cut points depend on which cohorts a replication
* drew and how often, while each cohort still spans all three bins
use "suite/data/continuous_control_dense.dta", clear
gen double dose_d8 = dose_common + 0.03*mod(cohort, 3)
local do8L contreat(dose_d8) contreatcontrols(basic) cluster(cohort) lattice(all 3)
qui wooldid y_cont_common cohort t ttre, `do8L' bootstrap(standard) reps(12) rseed(4242)
matrix D8CN = e(bootdist)
qui wooldid y_cont_common cohort t ttre, `do8L' latticeignoreweights bootstrap(standard) reps(12) rseed(4242)
matrix D8CL = e(bootdist)
qui wooldid y_cont_common cohort t ttre, `do8L' bootstrap(bayes) reps(12) rseed(4242)
matrix D8BN = e(bootdist)
qui wooldid y_cont_common cohort t ttre, `do8L' latticeignoreweights bootstrap(bayes) reps(12) rseed(4242)
matrix D8BL = e(bootdist)
qui wooldid y_cont_common cohort t ttre [aw=analytic_weight], `do8L' latticeignoreweights bootstrap(standard) reps(12) rseed(4242)
matrix D8WC = e(bootdist)
qui wooldid y_cont_common cohort t ttre [aw=analytic_weight], `do8L' att att_it latticeignoreweights bootstrap(standard) reps(12) rseed(4242)
matrix D8WR = e(bootdist)
local w8c = mreldif(D8CN, D8CL)
local w8b = mreldif(D8BN, D8BL)
local w8w 0
foreach nm in main_att main_ame {
  local kc = colnumb(D8WC, "`nm'")
  local kr = colnumb(D8WR, "`nm'")
  if `kc' >= . | `kr' >= . local w8w = 1
  else {
    forval r = 1/12 {
      local w8w = max(`w8w', reldif(D8WC[`r', `kc'], D8WR[`r', `kr']))
    }
  }
}
di "DO8_LIW count noLIW-vs-LIW=" `w8c' " bayes noLIW-vs-LIW=" `w8b' " weighted count-vs-reid=" `w8w'
if `w8c' != 0 | `w8b' != 0 | `w8w' > 1e-10 {
  di as error "DO8 FAIL: under latticeignoreweights a replication did not bin its own resample"
  local ++fails
}
matrix drop D8CN D8CL D8BN D8BL D8WC D8WR

* ---- D-O9: the bias-correction z0 counts a draw tied with the estimate b (within 1e-12*|b|,
* the width of wooldid_tietol) half below and half above, at every z0 site: wooldid_bootci
* (coefficients), wooldid_bootpp (subgroup contrasts), wooldid_bootcellwire (cells),
* wooldid_bootbca and wooldid_bootppa (BCa). Hand-built draws around b = 0.5, whose ulp is
* 2^-53 above and 2^-54 below. 1e-12*b is 4503.6 ulps above and 9007.2 below, so no double sits
* on the boundary: the draws at the tolerance are b + 4503*2^-53 and b - 9007*2^-54 (the last
* doubles inside it), and b + 4504*2^-53 and b - 9008*2^-54 the first outside. The 19 draws:
* three far below, b*(1 - 2e-12) and b - 9008*2^-54 outside below, tied b - 9007*2^-54,
* b*(1 - 0.5e-12), b, b*(1 + 0.5e-12) and b + 4503*2^-53 three times, then b + 4504*2^-53 twice
* and b*(1 + 2e-12) twice outside above and three far above. Under the rule the share is
* (5 + 7/2)/19 = 8.5/19. Counting every draw at or below b gives 8/19, exact ties alone counting
* half 7.5/19 (as does any band narrower than 0.5e-12*b, or one that stops short of the last
* double inside), the band on one side of b only 9.5/19 (above) or 6.5/19
* (below), a band reaching the first doubles outside 9/19 and one reaching b*(1 +/- 2e-12) 9.5/19:
* no other width gives 8.5/19. The BC and BCa p and the BC interval follow from z0 by the
* kernels' own formulas, so each site is checked on what it posts. The same draws negated
* around b = -0.5 (share 10.5/19) check bootci with a negative estimate, where the tolerance is
* |b|-relative
mata:
do9_b = 0.5
do9_ua = 2^(-53)
do9_ub = 2^(-54)
do9_v = (-0.5 \ -0.2 \ 0.05 \ do9_b*(1 - 2e-12) \ do9_b - 9008*do9_ub \ do9_b - 9007*do9_ub \ do9_b*(1 - 0.5e-12) \ do9_b \ do9_b*(1 + 0.5e-12) \ do9_b + 4503*do9_ua \ do9_b + 4503*do9_ua \ do9_b + 4503*do9_ua \ do9_b + 4504*do9_ua \ do9_b + 4504*do9_ua \ do9_b*(1 + 2e-12) \ do9_b*(1 + 2e-12) \ 0.9 \ 1.2 \ 1.4)
do9_n = rows(do9_v)
do9_z0 = invnormal(8.5/19)
do9_al = 0.025
do9_r0 = 2/19
do9_q = normal(invnormal(do9_r0) - 2*do9_z0)
do9_pbc = min((1, 2*min((do9_q, 1 - do9_q))))
do9_sv = sort(do9_v, 1)
do9_x = do9_n*normal(2*do9_z0 + invnormal(do9_al))
do9_lo = (do9_x == floor(do9_x) & do9_x >= 1 ? (do9_sv[do9_x] + do9_sv[min((do9_x + 1, do9_n))])/2 : do9_sv[max((min((ceil(do9_x), do9_n)), 1))])
do9_x = do9_n*normal(2*do9_z0 + invnormal(1 - do9_al))
do9_hi = (do9_x == floor(do9_x) & do9_x >= 1 ? (do9_sv[do9_x] + do9_sv[min((do9_x + 1, do9_n))])/2 : do9_sv[max((min((ceil(do9_x), do9_n)), 1))])
do9_jk = (0.25 \ 0.31 \ 0.28 \ 0.36 \ 0.22)
do9_a = sum((mean(do9_jk) :- do9_jk):^3) / (6*sum((mean(do9_jk) :- do9_jk):^2)^1.5)
do9_zr = invnormal(do9_r0) - do9_z0
do9_q = normal(do9_zr/(1 + do9_a*do9_zr) - do9_z0)
do9_pbca = min((1, 2*min((do9_q, 1 - do9_q))))
st_matrix("DO9_A", do9_v)
st_matrix("DO9_OB", do9_b)
st_matrix("DO9_A2", (do9_v, J(do9_n, 1, 0)))
st_matrix("DO9_OB2", (do9_b, 0))
st_matrix("DO9_JK", do9_jk)
st_matrix("DO9_JK2", (do9_jk, J(rows(do9_jk), 1, 0)))
st_matrix("DO9_M", (do9_b, 1, ., ., ., .))
st_matrixrowstripe("DO9_M", ("", "c1"))
st_matrixcolstripe("DO9_A", ("", "r_c1"))
st_numscalar("do9_z0", do9_z0)
st_numscalar("do9_pbc", do9_pbc)
st_numscalar("do9_lo", do9_lo)
st_numscalar("do9_hi", do9_hi)
st_numscalar("do9_pbca", do9_pbca)
st_matrix("DO9_NA", -do9_v)
st_matrix("DO9_NOB", -do9_b)
st_matrixcolstripe("DO9_NA", ("", "r_c1"))
st_numscalar("do9_nz0", invnormal(10.5/19))
// the boundary pairs straddle the width 1e-12*b (precondition, in this file's own arithmetic)
st_numscalar("do9_pre", (do9_v[6] - do9_b >= -1e-12*do9_b) & (do9_v[5] - do9_b < -1e-12*do9_b) & (do9_v[10] - do9_b <= 1e-12*do9_b) & (do9_v[13] - do9_b > 1e-12*do9_b))
st_numscalar("do9_bd", do9_v[6] - do9_b)
st_numscalar("do9_ad", do9_v[10] - do9_b)
st_numscalar("do9_tol", 1e-12*do9_b)
end
tempname d9n d9p d9b d9pp d9bp d9z d9ci d9cp d9ca
mata: wooldid_bootci("DO9_A", "DO9_OB", 95, "`d9n'", "`d9p'", "`d9b'", "`d9pp'", "`d9bp'", "`d9z'", .)
mata: wooldid_bootpp("DO9_A2", 1, 2, 95, "DO9_OB2", "p9lb", "p9ub", "p9p", "p9c", "p9blb", "p9bub", "p9bp", "p9z0")
mata: wooldid_bootcellwire("DO9_M", 0, "DO9_A", 1, 2, 4, 5, 6, "bc", 95, invnormal(0.975), .)
mata: wooldid_bootbca("DO9_A", "DO9_OB", "DO9_JK", 95, "`d9ci'", "`d9cp'", "`d9ca'")
mata: wooldid_bootppa("DO9_A2", 1, 2, 95, "DO9_OB2", "DO9_JK2", "p9alb", "p9aub", "p9ap")
tempname d9nn d9np d9nb d9npp d9nbp d9nz
mata: wooldid_bootci("DO9_NA", "DO9_NOB", 95, "`d9nn'", "`d9np'", "`d9nb'", "`d9npp'", "`d9nbp'", "`d9nz'", .)
local do9bad 0
if do9_pre != 1 local do9bad = `do9bad' + 1000000
if `d9z'[1,1] != do9_z0 | `d9bp'[1,1] != do9_pbc | `d9b'[1,1] != do9_lo | `d9b'[2,1] != do9_hi local do9bad = `do9bad' + 1
if `p9z0' != do9_z0 | `p9bp' != do9_pbc | `p9blb' != do9_lo | `p9bub' != do9_hi local do9bad = `do9bad' + 10
if DO9_M[1,4] != do9_pbc | DO9_M[1,5] != do9_lo | DO9_M[1,6] != do9_hi local do9bad = `do9bad' + 100
if `d9cp'[1,1] != do9_pbca local do9bad = `do9bad' + 1000
if `p9ap' != do9_pbca local do9bad = `do9bad' + 10000
if `d9nz'[1,1] != do9_nz0 local do9bad = `do9bad' + 100000
di "DO9_Z0_TIES bootci z0=" %21x `d9z'[1,1] " p_bc=" %21x `d9bp'[1,1] " bootpp z0=" %21x `p9z0' " p_bc=" %21x `p9bp' " cell p_bc=" %21x DO9_M[1,4] " bca p=" %21x `d9cp'[1,1] " ppa p=" %21x `p9ap' " want z0=" %21x do9_z0 " p_bc=" %21x do9_pbc " p_bca=" %21x do9_pbca " negative-b bootci z0=" %21x `d9nz'[1,1] " want=" %21x do9_nz0 " d(b-9007*2^-54)=" %21x do9_bd " d(b+4503*2^-53)=" %21x do9_ad " tol=" %21x do9_tol " bad=`do9bad'"
if `do9bad' != 0 {
  di as error "DO9 FAIL: a z0 site does not count a draw within 1e-12*|b| of b half below and half above (bad=`do9bad': 1 bootci, 10 bootpp, 100 cellwire, 1000 bca, 10000 ppa, 100000 bootci at a negative b, 1000000 the boundary draws do not straddle 1e-12*b)"
  local ++fails
}
cap mata: mata drop do9_*
matrix drop DO9_A DO9_OB DO9_A2 DO9_OB2 DO9_JK DO9_JK2 DO9_M DO9_NA DO9_NOB
scalar drop do9_nz0 do9_pre do9_bd do9_ad do9_tol

* ---- D-O10: the same rule on data. The 6-cluster re-id panel (120 units, 6 clusters, treatment,
* cohort and subgroup varying inside each cluster): under reps(100) rseed(9), 3 replications draw
* every cluster once (bootsave's w_ multiplicities all 1) and reproduce the data with the units
* re-coded. On every coefficient their draws land within 0.121e-12 of e(b) (0.93 ulps below on
* main_att, 0.63 above on ES_att_SG2_pre2, 488 below on pretreatment_att, 544 below on
* ES_att_SG1_pre1), so each is a tie: main_att has 41 draws below the tolerance, 3 tied, z0 =
* invnormal(42.5/100) (counting the ties below gives 44/100); ES_att_SG2_pre2 has 53 below, 3
* tied, z0 = invnormal(54.5/100) (53/100 with the ties counted above) and a BC p of 0.5145
* (0.4670); pretreatment_att 43 below, 3 tied, z0 = invnormal(44.5/100) and a BC p of 0.7629
* (46/100 and 0.8213 with the ties counted below); ES_att_SG1_pre1 64 below, 3 tied, z0 =
* invnormal(65.5/100) and a BC p of 0.8299 (67/100 and 0.7665 with the ties counted below)
clear
set seed 303
qui set obs 120
gen unit = _n
gen cl = 1 + mod(unit - 1, 6)
gen sg = 1 + mod(floor((unit - 1)/4), 2)
gen u = mod(floor((unit - 1)/8), 3)
gen ttre = cond(u == 0, ., cond(u == 1, 4, 5))
gen double ue = rnormal()
qui expand 8
bysort unit: gen t = _n
gen double y = ue + 0.1*t + cond(t >= ttre & ttre < ., 1, 0) + rnormal()
drop u
cap erase bootstd_do10.dta
qui wooldid y unit t ttre, att cluster(cl) subgroups(sg) esprelength(2) espostlength(2) bootstrap(standard) reps(100) rseed(9) bootsave(bootstd_do10)
matrix DO10Z = e(boot_z0)
matrix DO10P = e(boot_p_bc)
local d10a = colnumb(DO10Z, "main_att")
local d10s = colnumb(DO10Z, "ES_att_SG2_pre2")
local d10p = colnumb(DO10Z, "pretreatment_att")
local d10q = colnumb(DO10Z, "ES_att_SG1_pre1")
preserve
use bootstd_do10, clear
qui ds w_*
local d10w `r(varlist)'
egen d10n1 = anycount(`d10w'), values(1)
qui count if _rep > 0 & d10n1 == `: word count `d10w''
local d10id = r(N)
restore
cap erase bootstd_do10.dta
di "DO10_Z0_TIES identity=`d10id' z0 main_att=" %21x DO10Z[1,`d10a'] " ES_att_SG2_pre2=" %21x DO10Z[1,`d10s'] " pretreatment_att=" %21x DO10Z[1,`d10p'] " ES_att_SG1_pre1=" %21x DO10Z[1,`d10q'] " p_bc ES_att_SG2_pre2=" %21x DO10P[1,`d10s'] " (" %8.6f DO10P[1,`d10s'] ") pretreatment_att=" %21x DO10P[1,`d10p'] " (" %8.6f DO10P[1,`d10p'] ") ES_att_SG1_pre1=" %21x DO10P[1,`d10q'] " (" %8.6f DO10P[1,`d10q'] ")"
if `d10id' != 3 | DO10Z[1,`d10a'] != invnormal(42.5/100) | DO10Z[1,`d10s'] != invnormal(54.5/100) | DO10Z[1,`d10p'] != invnormal(44.5/100) | DO10Z[1,`d10q'] != invnormal(65.5/100) | DO10P[1,`d10s'] != 1.076ee0b5700d8X-001 | DO10P[1,`d10p'] != 1.869a92f1e6896X-001 | DO10P[1,`d10q'] != 1.a8e4b006b2e18X-001 {
  di as error "DO10 FAIL: on the 6-cluster re-id panel the identity draws within 1e-12*|e(b)| of e(b) are not counted half below and half above in e(boot_z0) and e(boot_p_bc)"
  local ++fails
}
matrix drop DO10Z DO10P

if `fails' == 0 di as result "BOOTSTD_ALL_PASS"
else di as error "BOOTSTD_FAILS=`fails'"

* wooldid regression battery. Run from a fresh subdirectory of test/ (see test/README.md):
*   mkdir test/run1 && cd test/run1 && "<stata>" -e do ../runbattery.do
* Loads the CURRENT repo wooldid.ado, runs 84 configs (55 older ones, 18 on the recommended design, then 3 more, then 8 byX dose-control ones on the recommended design), dumps all e() content
* (exact %21x hex) + rc + post-run varlist + saved-file names to <cfg>.csv in cwd.
clear all
* one Stata-MP processor, whatever launched this file: the dumps are compared bit for bit, and the
* last bits of reghdfe's sums (and with them the simulated band critical value of band_analytic)
* depend on the processor count. The baseline was blessed at one processor.
cap set processors 1
set more off
set maxvar 20000
set graphics off
set seed 98765
set sortseed 98765

local REPO "../.."
local DATA "../data"
* the lattice configs run on the suite's dense continuous fixture, where every lattice(all 3)
* piece carries dose variation (dta_cont has single-dose pieces, which the lattice screen refuses).
* the analytic contreat() configs clustered at i or at cohort (cont_basic, cont_lat, cont_ss)
* carry safety(off): every treated cell there lies inside one cluster, which refuses such a run
* under default safety, and safety(off) moves nothing in their dumps but e(cmdline). cont_sg_tidose
* and cont_sg_gap do not get it: their cells hold one row, the predicate never fires, and
* safety(off) would switch off the dose-slope void screen and print structural zeros
local CCD "../suite/data/continuous_control_dense"

do "`REPO'/wooldidinstall/wooldid.ado"

cap program drop dumpres
program define dumpres
  gettoken cfg 0 : 0
  gettoken rc  0 : 0
  * every remaining token is a file prefix to pin (see the files| note below)
  local svpre `0'
  tempname fh
  file open `fh' using "`cfg'.csv", write replace
  file write `fh' "rc|`rc'" _n
  qui ds
  file write `fh' `"varlist|`r(varlist)'"' _n
  local escalars : e(scalars)
  foreach s of local escalars {
    local v : di %21x e(`s')
    file write `fh' "scalar|`s'|`v'" _n
  }
  local emacros : e(macros)
  foreach m of local emacros {
    file write `fh' `"macro|`m'|`e(`m')'"' _n
  }
  local emats : e(matrices)
  foreach m of local emats {
    tempname M
    cap matrix `M' = e(`m')
    if _rc != 0 continue
    local R = rowsof(`M')
    local C = colsof(`M')
    local rn : rowfullnames `M'
    local cn : colfullnames `M'
    file write `fh' `"matnames|`m'|`R'x`C'|`rn'|`cn'"' _n
    forval r = 1/`R' {
      forval c = 1/`C' {
        local v : di %21x `M'[`r',`c']
        file write `fh' "mat|`m'|`r'|`c'|`v'" _n
      }
    }
    cap matrix drop `M'
  }
  * files|: every file in cwd whose name
  * starts with one of the prefixes given after cfg and rc. A config that writes files -
  * risave(pfx), bootsave(pfx), saveplots(pfx) - names its prefixes on its dumpres line
  * (`dumpres ri_save `rc' pfx'); the sorted names are pinned and the files are erased so the
  * next config's glob is clean. Default prefix svp. compare.py reads a dump without
  * this line as an empty list, so baseline files that lack it stay comparable as they are.
  if "`svpre'" == "" local svpre svp
  local svfiles
  foreach sp of local svpre {
    local sp1 : dir . files "`sp'*"
    local svfiles `svfiles' `sp1'
  }
  local svfiles : list uniq svfiles
  local svfiles : list sort svfiles
  file write `fh' `"files|`svfiles'"' _n
  foreach svf of local svfiles {
    cap erase `svf'
  }
  file close `fh'
end

* helper to reset state between configs
cap program drop freshstart
program define freshstart
  args dtafile
  ereturn clear
  use "`dtafile'", clear
end

* ---------------- configs ----------------

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(3) summarystats safety(off)
local rc = _rc
dumpres basic `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre [aw=w], att att_it att_i att_itime cluster(i) esprelength(2) espostlength(2)
local rc = _rc
dumpres allest_aw `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(3) esfixedbaseperiod esrelativeto(-2)
local rc = _rc
dumpres esf_rel2 `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
local rc = _rc
dumpres sg_attit `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att_itime cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
local rc = _rc
dumpres sg_attitime `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) impvalues
local rc = _rc
dumpres impv `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid ycount i t ttre, att cluster(i) poisson
local rc = _rc
dumpres pois `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre [pw=w], att cluster(i) esprelength(2) espostlength(2) summarystats
local rc = _rc
dumpres pw_ss `rc'

freshstart "`DATA'/dta_tiny"
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1)
local rc = _rc
dumpres tiny `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) subgroups(sg) esprelength(2) espostlength(-999)
local rc = _rc
dumpres esptrip `rc'

freshstart "`DATA'/dta_cont"
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) esfixedbaseperiod esprelength(3) espostlength(3) cluster(i) safety(off)
local rc = _rc
dumpres cont_basic `rc'

freshstart "`DATA'/dta_cont"
cap noi wooldid y i t ttre, contreat(intensity_uz) contreatcontrols(untreatedZero) safety(off) cluster(i) esprelength(2) espostlength(2)
local rc = _rc
dumpres cont_uz `rc'

freshstart "`DATA'/dta_cont"
cap noi wooldid y i t ttre, contreat(intensity_uz) contreatcontrols(untreatedZero) safety(off) cluster(i) esprelength(2) espostlength(2) summarystats
local rc = _rc
dumpres cont_uz_ss `rc'

freshstart "`CCD'"
cap noi wooldid y_cont_common cohort t ttre [aw=analytic_weight], contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) esprelength(2) espostlength(2) safety(off)
local rc = _rc
dumpres cont_lat `rc'

freshstart "`DATA'/dta_cont"
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) summarystats safety(off)
local rc = _rc
dumpres cont_ss `rc'

freshstart "`DATA'/dta_simple1"
cap noi wooldid y i t ttre, att cluster(i) subgroup(ttre)
local rc = _rc
dumpres simple1 `rc'

freshstart "`DATA'/dta_simple1"
cap noi wooldid y i t ttre, att cluster(i) subgroup(ttre) esprelength(3) espostlength(3) esfixedbaseperiod
local rc = _rc
dumpres simple_esf `rc'

* the battery's cover for the contreat SG-comparison block; sg_missif pins
* missing-sg + bare-flag-if through the SG block;
* sg_degpre pins the degenerate no-pre-period state (no pre-period subgroup tests, post-only pwsgs)
freshstart "`DATA'/dta_cont"
qui gen sg = mod(i,2)+1
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
local rc = _rc
dumpres cont_sg `rc'

freshstart "`DATA'/dta_binary"
qui gen sgm = mod(i,3)
qui replace sgm = . if mod(i,11) == 0
cap noi wooldid y i t ttre if w > 0, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sgm) safety(off)
local rc = _rc
dumpres sg_missif `rc'

freshstart "`DATA'/dta_binary"
qui sum t, meanonly
local t2 = r(min) + 1
qui gen sgd2 = 1
qui replace sgd2 = 2 if mod(i,7) == 0
qui replace ttre = `t2' if mod(i,7) == 0
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sgd2) safety(off)
local rc = _rc
dumpres sg_degpre `rc'

* the fixed-base event study with the reference period just below the window (esrelativeto one
* below the earliest pre horizon) and on gap-year data, where some window slots hold no realized
* horizon: esf_below3 and esf_below2 on dta_binary (two and one pre horizons), esf_gap1 (reference
* inside the window) and esf_gap4 (reference just below it) on dta_path_relyrgap
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-3) esprelength(2) espostlength(2)
local rc = _rc
dumpres esf_below3 `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-2) esprelength(1) espostlength(2)
local rc = _rc
dumpres esf_below2 `rc'

freshstart "`DATA'/dta_path_relyrgap"
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-1) esprelength(4) espostlength(4)
local rc = _rc
dumpres esf_gap1 `rc'

freshstart "`DATA'/dta_path_relyrgap"
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-4) esprelength(3) espostlength(3)
local rc = _rc
dumpres esf_gap4 `rc'

* dupcol coverage: continuous + subgroups where the time-invariant dose makes the per-sg
* continuous pre-treatment margins come back all-omitted, which can trip the sg rowname
* filter (the failure pinned against: silently shifted/duplicated colnames in
* e(b)/e(V)/e(wdidsgresults_*), 45 columns, 42 unique names)
clear
set seed 447102
set obs 50
gen i = _n
gen ttre = cond(_n<=13, 5, cond(_n<=26, 8, cond(_n<=38, 10, .)))
expand 13
bysort i: gen t = _n
gen dose = 0.5 + mod(i,6) + 0.25*mod(i,7)/7
gen post = (t >= ttre & ttre < .)
gen y = 0.4*dose*post + 0.02*i + 0.08*t + sin(3*i + 2*t)
gen sg = mod(i,3)
drop post
ereturn clear
cap noi wooldid y i t ttre, contreat(dose) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) subgroups(sg)
local rc = _rc
dumpres cont_sg_tidose `rc'

freshstart "`DATA'/dta_path_relyrgap"
gen dose2 = 0.5 + mod(i,5) + 0.2*mod(i,3)
gen sgr = mod(i,3)
cap noi wooldid y i t ttre, contreat(dose2) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) subgroups(sgr)
local rc = _rc
dumpres cont_sg_gap `rc'

* pins e(iteffects) content
* and the off-state e() surface of a weighted two-estimand run
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre [aw=w], att att_it cluster(i) esprelength(2) espostlength(2) iteffects
local rc = _rc
dumpres it_basic `rc'

* pins the randomization-inference
* e() surface; the seed is set INSIDE the config so the dump is independent of
* battery ordering (draws consume the session RNG stream)
freshstart "`DATA'/dta_binary"
set seed 246813
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20)
local rc = _rc
dumpres ri_basic `rc'

* att_i under randinf() on the full panel (ri_strata_aw pins att_it under randinf() on the
* 18-cluster subset). At cluster(i) the cohort check does not run and i is never rebuilt; under
* randinf(shuffle) the onset labels are permuted, so the level set of i is preserved by
* construction and every rerandomization has the observed cohort count (ri_cohortcheck below is
* the rebuilt case). reps(20) because the engine floors it there; the seed is set INSIDE the
* config and passed as rseed(), as the RULES of the replication block below require.
freshstart "`DATA'/dta_binary"
set seed 173205
cap noi wooldid y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(17320)
local rc = _rc
dumpres ri_atti `rc'

* the automatic cohort check with cluster() below i: icoh is the treatment-onset grouping (3
* levels, the never-treated rows one of them) and cluster(i) has 80 units, so the check passes and
* each rerandomization rebuilds i from the onsets it drew (e(ri_irebuilt) = 1). reps(20) because
* the engine floors it there
freshstart "`DATA'/dta_binary"
qui egen long icoh = group(ttre), missing
set seed 409160
cap noi wooldid y icoh t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(40916)
local rc = _rc
dumpres ri_cohortcheck `rc'

* pins for fastnose, pretrendtest(), ritstat and randinf(probabilities); each randinf()
* config sets its own seed, as ri_basic does
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) fastnose iteffects
local rc = _rc
dumpres fn_it `rc'

freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(3) esfixedbaseperiod pretrendtest(50 80)
local rc = _rc
dumpres pretrend_two `rc'

freshstart "`DATA'/dta_binary"
set seed 135791
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) ritstat
local rc = _rc
dumpres ri_tstat `rc'

* 10-cluster subset spanning all three onset blocks (2005: i 1-25, 2008: 26-50,
* never: 51-80); riprobs() needs one row per in-sample cluster value
freshstart "`DATA'/dta_binary"
qui keep if inlist(i, 1, 2, 3, 26, 27, 28, 51, 52, 53, 54)
set seed 975310
cap noi wooldid y i t ttre, att cluster(i) randinf(probabilities) reps(30) riprobs((ttre 2005 2008 .) (1 .3 .3 .4) (2 .3 .3 .4) (3 .3 .3 .4) (26 .3 .3 .4) (27 .3 .3 .4) (28 .3 .3 .4) (51 .3 .3 .4) (52 .3 .3 .4) (53 .3 .3 .4) (54 .3 .3 .4))
local rc = _rc
dumpres ri_probs `rc'

* ---- bit-exact cover for three paths whose options are all new since v1.3.
* The battery pins them cell by cell: the per-family seed of the analytic band, the
* iteffects cell p-values under bootstrap(), and cfxplotnose under randinf().

* the ANALYTIC simultaneous band. Pins the sup-t critical value and both endpoints per family.
* The seed is derived per family from the family's NAME, so these numbers are also
* the regression test for that derivation - and att_it is here precisely because it is the
* family whose draws would depend on att having drawn first under one shared seed.
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) simultaneousbands
local rc = _rc
dumpres band_analytic `rc'

* iteffects under bootstrap(standard): the per-cell percentile inference rewired into e(iteffects)
* (se = the bootstrap SD, p = 2*min(m0,m1)/n with no add-one, so most cells here are an exact
* zero, and the percentile bounds)
freshstart "`DATA'/dta_binary"
set seed 246810
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects bootstrap(standard) reps(20) rseed(24680)
local rc = _rc
dumpres boot_it `rc'

* randinf() + cfxplotnose + makecfxplots: the continuous-treatment plot cells. Under randinf()
* cfxplotnose keeps the cfx matrices at full width (missing-padded), so the cell rewiring
* reaches every one of them and the cells are rerandomized rather than left analytic under a
* randomization-inference header; this pins their p and shift interval.
freshstart "`CCD'"
set seed 864209
cap noi wooldid y cohort t ttre, att contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) esprelength(1) espostlength(1) makecfxplots cfxplotnose randinf(shuffle) reps(20) rseed(86420)
local rc = _rc
dumpres ri_cfxnose `rc'

* ---- bit-exact cover for the randinf()/bootstrap()
* surfaces that no other battery config pins. Every option here is new since v1.3; the cert
* suites either reconstruct these numbers from the posted draws (identities) or, on a few att-only
* unweighted fixtures, match the draw generators to an external oracle (DO1, O2, G32,
* ri_crosscheck Sd); neither sees the weighted, poisson, stratified, re-identified, observation-level
* or subgroup-wired paths bit-exactly. The battery pins those. RULES for this block: (1) every
* replication engine call sets its seed INSIDE the config AND passes rseed() - without rseed() the
* engine leaves the session stream alone and dumps c(rngstate) as e(ri_rngstate)/e(boot_rngstate),
* so the dump would pass a full battery run and fail any single-config rerun; (2) most
* configs run on an 18-cluster subset of dta_binary (6 units from each onset block, both subgroups
* in every block - the ri_probs precedent) so a replication costs ~1/5 of a full-panel one. These
* are regression pins of the code paths, NOT realistic-data evidence; the full-panel behaviour is
* the cert suites' business.

* randinf() + subgroups: the fixed-metric subgroup equality tests and the rerandomized pairwise
* contrasts - e(ri_sgW) and e(ri_sgWobs), e(pwsgs) with its ri_pwsgs_kernel, and the per-subgroup
* tables. The largest randomization-inference surface with no bit pin anywhere (test_randinf3 Q5
* reconstructs it from the draws; nothing pins the draws).
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 112358
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) esfixedbaseperiod esrelativeto(-1) subgroups(sg) randinf(shuffle) reps(20) rseed(11235)
local rc = _rc
dumpres ri_sg `rc'

* riexact + riabs + level(90) on the tiny panel (C(8,3) = 56 assignments): the exact plain-share
* convention (no add-one, e(ri_p_se)/e(ri_p_ci) missing), the absolute-value p with its
* symmetric dual interval, and lb90_ri columns under randinf(). No draws are sampled, but
* e(ri_rngstate) is still posted, so the seed is set.
freshstart "`DATA'/dta_tiny"
set seed 314159
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(2) randinf(shuffle) riexact riabs level(90) rseed(31415)
local rc = _rc
dumpres ri_exact_abs `rc'

* weights + ristrata() + riside() + two estimands under randinf(): the weighted rerandomization
* fits ([aw] only; a user [fw] is refused at the shell), the within-strata shuffle, the one-sided
* add-one share, and the multi-column kernel (att and att_it side by side).
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 271828
cap noi wooldid y i t ttre [aw=w], att att_it cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) ristrata(sg) riside(right) rseed(27182)
local rc = _rc
dumpres ri_strata_aw `rc'

* poisson under randinf(): fast-mode ppmlhdfe rerandomizations, att-only (this pins the
* rerandomization KERNEL, not poisson event-study or subgroup wiring under randinf()).
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 161803
cap noi wooldid ycount i t ttre, att cluster(i) poisson randinf(shuffle) reps(20) rseed(16180)
local rc = _rc
dumpres ri_pois `rc'

* bootstrap(bayes) + subgroups + bootdf(5) + level(90) + simultaneousbands: the Dirichlet
* reweighting path (no other battery config runs bayes), the subgroup rewiring (per-sg tables,
* their family twins, e(pwsgs) from the contrast draws), an integer reference df and the
* bootstrap band engine including the per-subgroup families.
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 141421
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) bootstrap(bayes) reps(10) bootdf(5) level(90) simultaneousbands rseed(14142)
local rc = _rc
dumpres boot_bayes_sg `rc'

* bootstrap(standard) + subgroups + esfixedbaseperiod + simultaneousbands: the subgroup rewiring
* under the standard bootstrap (per-sg tables, e(pwsgs) from the contrast draws, the
* across-subgroup equality tests) and the bootstrap band engine with a fixed base period, under
* safety(off)
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 173205
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) esfixedbaseperiod esrelativeto(-1) subgroups(sg) bootstrap(standard) reps(10) simultaneousbands rseed(17320) safety(off)
local rc = _rc
dumpres boot_sg_band `rc'

* bootcitype(bca) on a coarse cluster that nests i in pairs inside one onset block (9 clusters, so
* 9 jackknife fits): e(boot_accel), e(boot_z0), e(boot_ci_bca)/e(boot_p_bca), the bca mainresults
* twin and e(boot_jk_completed). Also the first battery run of the bootstrap with cluster() above i.
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
qui gen c2 = ceil(i/2)
set seed 223607
cap noi wooldid y i t ttre, att cluster(c2) esprelength(1) espostlength(1) bootstrap(standard) reps(10) bootcitype(bca) rseed(22360)
local rc = _rc
dumpres boot_bca_c2 `rc'

* weights + att_it + bootdf(normal) under bootstrap(standard): the physical re-identification leg
* (a cell-weighted estimand duplicates resampled clusters as whole units) under aweights, with the
* normal reference distribution overriding the clustered t(G-1) default. [aw] only: the [pw] twin,
* where the re-identified clusters carry their weights, has a collapse-vs-full identity
* (test_fastcollapse F10c) but no bit pin.
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
set seed 244949
cap noi wooldid y i t ttre [aw=w], att att_it cluster(i) esprelength(1) espostlength(1) bootstrap(standard) reps(10) bootdf(normal) rseed(24494)
local rc = _rc
dumpres boot_aw_reid `rc'

* att_i on the re-id leg under nesting: without this config att_it is the
* deck's ONLY cell-weighted estimand under bootstrap(standard) - boot_std_reid and boot_aw_reid both
* carry att_it and nothing else carries att_i. att_i averages cohort-specific effects equally, so it is the
* estimand whose weights a replication must rebuild from its own data; this pins that rebuild on
* the branch where cluster() nests i, which changes to the finer-than-i branch must leave byte-identical.
freshstart "`DATA'/dta_binary"
set seed 314159
cap noi wooldid y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(31415926)
local rc = _rc
dumpres boot_reid_atti `rc'

* the re-id leg with cluster() STRICTLY COARSER than i, which nothing in the deck reached: every
* other config that lands on the leg clusters at cluster(i), where the cluster IS the cohort and
* group(__wdbns, i) degenerates to the drawn id alone. With 4 cohorts inside each drawn cluster the
* re-identification genuinely mints four new units per drawn copy, which is the behaviour the
* nesting branch must preserve (keeping i there instead would let the
* equal-cell weighting count a twice-drawn cluster once). cl4 is generated, as sg/sgm/sgd2 are.
freshstart "`DATA'/dta_binary"
qui gen cl4 = ceil(i/4)
set seed 161803
cap noi wooldid y i t ttre, att att_i cluster(cl4) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(16180339)
local rc = _rc
dumpres boot_reid_coarse `rc'

* att_itime on the re-id leg: no other config in the deck gives it bootstrap coverage (13
* configs use att_itime, none under bootstrap()), so without this one the third member of the
* cell-weighted family would take the physical re-id leg entirely untested. It is subject to the same
* bootctl gate and the same two-regime re-identification as att_it and att_i.
freshstart "`DATA'/dta_binary"
set seed 141421
cap noi wooldid y i t ttre, att att_itime cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(14142136)
local rc = _rc
dumpres boot_itime_reid `rc'

* ---- the keep-i regime ----
* Everything above reaches the re-identification leg with cluster() at or above i, where a drawn
* copy becomes a fresh set of units. These three pin the OTHER branch, where the cluster does not
* nest i and the units are kept whole, so a twice-drawn cluster arrives as duplicate rows inside
* its own cell. icoh = group(ttre) is the treatment-onset grouping (3 levels), so cluster(i) at
* the 80 units is STRICTLY FINER than i - the pairing the analytic path recommends.
freshstart "`DATA'/dta_binary"
qui egen long icoh = group(ttre), missing
set seed 902100
cap noi wooldid y icoh t ttre, att att_i cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(90210)
local rc = _rc
dumpres boot_keepi_fine `rc'

* CROSS-CUTTING rather than merely finer: xc cuts across the onset cohorts, so neither variable
* nests the other. It takes the same keep-i branch as the finer case
freshstart "`DATA'/dta_binary"
qui egen long icoh = group(ttre), missing
qui gen long xc = mod(i,20)+1
set seed 333330
cap noi wooldid y icoh t ttre, att att_i cluster(xc) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(33333)
local rc = _rc
dumpres boot_keepi_xcut `rc'

* a cell-weighted estimand with NO cluster() at all: the resampling is observation-level, bsample
* runs without idcluster, and every downstream reference to the resampled cluster identity must
* be guarded. boot_obs is this command minus att_i
freshstart "`DATA'/dta_binary"
set seed 444440
cap noi wooldid y i t ttre, att att_i esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(44444)
local rc = _rc
dumpres boot_keepi_noclus `rc'

* the same observation-level path with a cell-weighted estimand under [aw]: no re-identification
* leg (e(boot_reid) is not posted)
freshstart "`DATA'/dta_binary"
set seed 808080
cap noi wooldid y i t ttre [aw=w], att att_it esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(80808)
local rc = _rc
dumpres boot_obs_aw `rc'

* poisson under bootstrap(standard) on the full panel: ppmlhdfe replications on the count path,
* att-only (the replication kernel, not poisson event-study or subgroup wiring under bootstrap).
* bootstrap + poisson has no content-judged coverage anywhere (test_bootstrap_bayes O5 is rc-only).
freshstart "`DATA'/dta_binary"
set seed 264575
cap noi wooldid ycount i t ttre, att cluster(i) poisson bootstrap(standard) reps(10) rseed(26457)
local rc = _rc
dumpres boot_pois `rc'

* the observation-level bootstrap (no cluster()) on the full panel: the resampling unit is the row,
* and bootdf defaults to normal (z).
freshstart "`DATA'/dta_binary"
set seed 282842
cap noi wooldid y i t ttre, att esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(28284)
local rc = _rc
dumpres boot_obs `rc'

* level(90) on the analytic path: lb90/ub90 columns, e(level) = 90 and the t critical value
* at .05 (test_level L1 hand-checks the formula; nothing pins the numbers). No RNG is consumed.
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) level(90)
local rc = _rc
dumpres level_analytic `rc'

* ---------------- the recommended design ----------------
* i = onset cohort, unit fixed effects in fe(), cluster at the unit: the design the help recommends
* and the one the oracle tier (test/oracle) checks against hand-built regressions. Fixture:
* data/dta_rec.dta (mkdata_rec.do). The configs above run almost entirely on a unit-level i with
* cluster(i), which the help warns against; these pin the main path.
local R "`DATA'/dta_rec"
local RC cluster(id) fe(id)
foreach cfg in ///
  "rec_att|y coh t ttre|att att_it att_i att_itime `RC'" ///
  "rec_es_pooled|y coh t ttre|att `RC' esprelength(2) espostlength(3) summarystats" ///
  "rec_es_fixed|y coh t ttre|att att_it `RC' esfixedbaseperiod esprelength(3) espostlength(3) iteffects" ///
  "rec_aw|y coh t ttre [aw=w]|att att_it `RC' esprelength(2) espostlength(2)" ///
  "rec_pw|y coh t ttre [pw=w]|att `RC' esprelength(2) espostlength(2)" ///
  "rec_unbal|y coh t ttre if keep90|att att_i `RC' esprelength(2) espostlength(2)" ///
  "rec_state|y coh t ttre|att cluster(st) fe(id) esprelength(2) espostlength(2)" ///
  "rec_sg|y cg t ttre|att `RC' subgroups(g) esprelength(2) espostlength(2)" ///
  "rec_ctrl|y coh t ttre|att `RC' controls(x) esprelength(1) espostlength(1)" ///
  "rec_wc|y coh t ttre|att `RC' woolcontrols(x)" ///
  "rec_tt|y coh t ttre|att `RC' timetrends" ///
  "rec_pois|yc coh t ttre|att `RC' poisson esprelength(2) espostlength(2)" ///
  "rec_cont|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(basic) esprelength(2) espostlength(2)" ///
  "rec_cont_uz|y2 coh t ttre|att `RC' contreat(dose0) contreatcontrols(untreatedZero) esprelength(2) espostlength(2)" ///
  "rec_band|y coh t ttre|att `RC' esprelength(2) espostlength(3) simultaneousbands" ///
  "rec_fast|y coh t ttre|att `RC' esprelength(2) espostlength(2) fastnose" ///
  "rec_boot|y coh t ttre|att `RC' esprelength(1) espostlength(1) bootstrap(standard) reps(20) rseed(7)" ///
  "rec_ri|y coh t ttre|att `RC' esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(7)" {
  tokenize `"`cfg'"', parse("|")
  freshstart "`R'"
  cap noi wooldid `3', `5'
  local rc = _rc
  dumpres `1' `rc'
}

* ---------------- appended after the recommended design ----------------

* randinf() fast mode: ri_basic's command and seed plus fastnose. The observed run computes no
* analytic variance: no e(V), blank se_ana and t_ana columns, e(properties) = b,
* e(wdid_vcvstate) = absent, and the header's "analytic standard errors not computed" form.
freshstart "`DATA'/dta_binary"
set seed 246813
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) fastnose
local rc = _rc
dumpres ri_basic_fn `rc'

* randinf() with cluster() coarser than i: c2 pairs the units of the 18-cluster subset inside
* their onset block (9 clusters, as in boot_bca_c2), so every level of i lies inside one cluster.
* The clusters are rerandomized as wholes (1680 possible assignments), i is not rebuilt
* (e(ri_irebuilt) = 0), and subgroups() runs.
freshstart "`DATA'/dta_binary"
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
qui gen c2 = ceil(i/2)
set seed 577215
cap noi wooldid y i t ttre, att cluster(c2) esprelength(1) espostlength(1) subgroups(sg) randinf(shuffle) reps(20) rseed(57721)
local rc = _rc
dumpres ri_coarse `rc'

* rseed() beside the analytic simultaneousbands (neither bootstrap() nor randinf()): band_analytic's
* command with rseed(4242), which seeds each family's simulated band and is posted as
* e(esband_seed); the critical values and band endpoints are the only results that differ from
* band_analytic's.
freshstart "`DATA'/dta_binary"
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) simultaneousbands rseed(4242)
local rc = _rc
dumpres band_rseed `rc'

* ---------------- byX dose controls on the recommended design ----------------
* contreat() with a byX control, which interacts the dose polynomial with the levels of a factor
* (and with a lattice with the factor by the lattice bins) inside absorb(). byTime and byTreated at
* degree 1 with and without lattice(all 3), byCohort and byTtre at degree 1 with it, byTime and
* byTreated at degree 2 without it. Degree 2 or more with a lattice is left out: on a raw dose its
* variance matrix can be degenerate or e(F) can move with the parametrization of the dose, so a
* bit pin there would track rounding rather than the program.
foreach cfg in ///
  "rec_cc_time|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTime) esprelength(2) espostlength(2)" ///
  "rec_cc_time_lat|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTime) lattice(all 3) esprelength(2) espostlength(2)" ///
  "rec_cc_trt|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTreated) esprelength(2) espostlength(2)" ///
  "rec_cc_trt_lat|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTreated) lattice(all 3) esprelength(2) espostlength(2)" ///
  "rec_cc_coh_lat|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byCohort) lattice(all 3) esprelength(2) espostlength(2)" ///
  "rec_cc_ttre_lat|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTtre) lattice(all 3) esprelength(2) espostlength(2)" ///
  "rec_cc_time_p2|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTime) contreatpoly(2) esprelength(2) espostlength(2)" ///
  "rec_cc_trt_p2|y3 coh t ttre|att `RC' contreat(dose) contreatcontrols(byTreated) contreatpoly(2) esprelength(2) espostlength(2)" {
  tokenize `"`cfg'"', parse("|")
  freshstart "`R'"
  cap noi wooldid `3', `5'
  local rc = _rc
  dumpres `1' `rc'
}

di "BATTERY_DONE"
exit, clear

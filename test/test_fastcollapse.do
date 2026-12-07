* test_fastcollapse.do - the cell collapse: default-on behaviour, its off-switch, and
* the eligibility gate. Run from test/: stata-mp -e do test_fastcollapse.do
*
* The collapse hands every margins call one row per (_i,_t,targetflag) cell carrying the
* cell's SUMMED weight, keeping the cell's FIRST row. Inside the gate the treatment
* derivative is constant within a cell, so the retained row's other values never enter
* the estimand.
*
* IT IS ON BY DEFAULT. That inverts the usual test polarity: an equivalence
* check written against "the command without an off-switch" would compare the collapsed
* path to ITSELF and pass for free. Every comparison below therefore uses
* {nofastcollapse} as the uncollapsed reference, and G1/G2 assert the default is really
* engaging.
*
* NOT BIT-IDENTICAL BY DESIGN. The controls cancel algebraically between xb(tf=1) and
* xb(tf=0) but not bitwise, leaving a residue of order ULP(|xb|). Thresholds below
* separate that (~1e-13) from the breakages the ineligible options produce (7e-4 to
* 4.5e-1) - four orders of headroom either side.
*
* NON-VACUITY IS ASSERTED, NOT ASSUMED. test/data/dta_binary.dta is DEGENERATE for the
* collapse (its main-site subpop cells are singletons, so the collapse is a measured no-op
* there and equality is free). F0 pins that the equivalence work runs on aggregating data.
*
* F0 the test data actually aggregates (subpop rows per cell >> 1)
* G1 the default ENGAGES: default != nofastcollapse, and e(wdid_fcol) reports it
* G2 THE CLEAN BREAK: the two retired spellings are refused r(198); nofastcollapse takes no
*    abbreviation (nofastc, nofastcollaps and nofas are refused r(198)); nofast is Stata's off
*    form of fastnose and changes nothing; fast is still fastnose
* G2b the other abbreviation rules: l(), ite, bootd(), bootsa(), riab, ripr(), risa() and
*    ris() are refused r(198) where the full spelling runs, and rit is ritstat
* F1 default agrees with nofastcollapse on b and V
* F2 ... and on the event study
* F3 compatible with fastnose
* F4 an ineligible option runs normally, skips the collapse, and RECORDS the skip in
*    e(wdid_fcskip), naming the option; safety(off) does not change the record; a
*    woolcontrols() run is eligible, collapses with e(wdid_fcskip) empty and agrees with
*    nofastcollapse, and the same request under nofastcollapse runs; a subgroups() run is
*    eligible and collapses with e(wdid_fcskip) empty (subgroups() and contreat() are both
*    eligible, so F4's contreat leg carries contreatpoly(2))
* F5 every ineligible option runs normally and skips the collapse, while a subgroups() run,
*    a woolcontrols() run and a bare contreat() run collapse
* F6 the off-switch reaches rerandomizations and bootstrap replications
* F7 poisson (dydx scale) collapses and agrees; no poisson reporting scale is
*    uncollapsible
* F8 REGRESSION: the subgroups()+fe() command that hard-errored r(503) under the
*    collapse completes collapsed under both safety settings, with the screen's caution
* F9 THE SUBGROUP SCREEN: a healthy subgroup run collapses with an empty e(wdid_fcguard); a
*    numerically singular subgroup VCE is flagged, prints one caution and stays collapsed
*    (e(wdid_fcguard)=caution, rc 0) under both safety settings, and the two settings give
*    identical results
* F10 THE BOUNDARY PINS: (a) a subgroup whose pre window holds only
*    the reference period does not trip the screen;
*    (b) a rank-1 subgroup-contrast VCE with a tiny largest eigenvalue is flagged at the
*    level scale; (c) and (d) a flagged bootstrap or randinf() run prints the caution once and
*    its replications stay collapsed and silent
* F11 THE CONTINUOUS TREATMENT: contreat() is eligible, so the
*    collapse carries the cell's estimand-weighted mean of the dose on the surviving row
*    and puts the user's cohort variable in the key. (a) five eligible reads - plain att; all
*    four estimands with an event study; contreatelasticity; poisson
*    on the default dydx scale; subgroups(); poisson+contreatelasticity - collapse
*    and agree with nofastcollapse, and so do lattice() and makecfxplots, whose dose bin joins
*    the cell key, across all four estimands under aweights on every e() matrix and scalar;
*    (b) each of the two refused reads (contreatpoly(>1), the dose inside controls()) skips
*    and stays bit-identical to it;
*    (c) each of those skips records its own token in e(wdid_fcskip), which
*    safety(off) does not change, while a plain contreat() run collapses with it empty; (d) the
*    float-stored dose proviso (the recast to double)
* F12 THE TWO GUARDS ON TOP OF F11. (a) THE GATE: the contreat-in-controls token
*    tokenises controls() and fe() and looks for the treatment variable among the tokens,
*    each expanded with cap unab. Four legs: the exact name in controls(), a woolcontrols()
*    control beside the dose (not a trigger, so the collapse engages and agrees), an unrelated
*    pair (no false positive), and an abbreviation through the varlist route; the dose inside
*    woolcontrols() is refused before any of this, named in full or abbreviated. (b) THE CELL
*    MEAN IS MISSING-AWARE PER VARIABLE: each averaged variable carries its own weight sum
*    over the rows where THAT variable is non-missing. Both halves are pinned - the caller's
*    guarantee that no missing dose can reach the worker, and wooldid_fcol called DIRECTLY
*    on a constructed fixture, which is the only way to exercise a defensive guard.
* F13 THE ONE-REALIZED-SUBGROUP LEVEL MARGINS TAKE THE SCREEN. The
* dedicated margins call that runs when only one subgroup is realized, and the pre-period
* fallback after a deferred pwcompare, take the same wooldid_fcdeg screen the pwcompare
* pass uses. All three legs assert the guard did NOT fire and the
* numbers match nofastcollapse: a spurious fire on a healthy run is the risk here.
* F18 four eligible reads no other leg covered (aweights + four estimands +
*    histogramcohorteffects; if() + oostreatedcontrols() + controls(); contreat() + impvalues;
*    fastnose + subgroups()) collapse
*    and agree with nofastcollapse at 1e-10 on messy, unbalanced data
* Prints FASTCOLLAPSE_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0

local ADMIN "`REPO'/test/suite/data/dta_s_admin.dta"

* ---- F0: NON-VACUITY. Count rows and cells in the post-treatment treated subpop the
* main margins site averages over. A ratio near 1 would make every check below free.
use "`ADMIN'", clear
qui gen byte __tf = (year >= ttre) & ttre < .
qui count if __tf == 1
local subrows = r(N)
* official egen (no gtools); its internal sort's draw on the sort RNG is put back
local srs `c(sortrngstate)'
qui egen long __cell = group(cohid year) if __tf == 1
set sortrngstate `srs'
qui su __cell, meanonly
local subcells = r(max)
local ratio = `subrows'/`subcells'
di "F0_subpop_rows=" `subrows' " cells=" `subcells' " ratio=" %8.2f `ratio'
if `ratio' < 10 {
  di as error "F0 FAIL: subpop ratio `ratio' - the collapse barely aggregates here, so the equivalence checks would pass vacuously"
  local ++fails
}

* ---- the two arms: default (collapsed) and nofastcollapse (not)
use "`ADMIN'", clear
qui wooldid y cohid year ttre, att esprelength(2) espostlength(2)
matrix bD = e(b)
matrix VD = e(V)
matrix eD = e(b_es_att)
local fcolD = e(wdid_fcol)
local rcD = _rc

use "`ADMIN'", clear
qui wooldid y cohid year ttre, att esprelength(2) espostlength(2) nofastcollapse
matrix bS = e(b)
matrix VS = e(V)
matrix eS = e(b_es_att)
local fcolS = e(wdid_fcol)
local rcS = _rc

* ---- G1: the default really engages. If this ever reads 0 differences, the default has
* silently stopped applying and every equivalence check below is meaningless.
local ddefslow = mreldif(bD, bS)
di "G1_default_fcol=" `fcolD' " slow_fcol=" `fcolS' " default_vs_slow_mreldif=" `ddefslow'
if `fcolD' != 1 | `fcolS' != 0 {
  di as error "G1 FAIL: e(wdid_fcol) should be 1/0 for default/nofastcollapse, got `fcolD'/`fcolS'"
  local ++fails
}
if `ddefslow' == 0 {
  di as error "G1 FAIL: the default produced results identical to nofastcollapse - the collapse is NOT engaging, and every check below passes vacuously"
  local ++fails
}

* ---- G2: THE CLEAN BREAK (option consolidation). fastcollapse and fullprecisionslow are
* not options and have no aliases, so an archived do-file naming either stops with r(198)
* instead of running something its author did not ask for. nofastcollapse must be typed in
* full: it switches the collapse off (e(wdid_fcol) 0), and nofastc, nofastcollaps and nofas are
* refused r(198). nofast is accepted because Stata reads no + fast as the off form of fastnose;
* it changes nothing (the collapse stays on, e(V) is posted, e(b) equals the plain run's). fast
* is still fastnose (e(V) not posted, the collapse on, e(b) equal to a fastnose run's)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att fastcollapse
local gx1 = _rc
cap qui wooldid y cohid year ttre, att fullprecisionslow
local gx2 = _rc
di "G2_retired fastcollapse=" `gx1' " fullprecisionslow=" `gx2' " (want 198 x2)"
if `gx1' != 198 | `gx2' != 198 {
  di as error "G2 FAIL: a retired spelling was accepted (rcs `gx1'/`gx2') - the break must be clean"
  local ++fails
}
local g2bad
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att nofastcollapse
local g2rc = _rc
local g2fc = e(wdid_fcol)
di "G2_nofastcollapse rc=`g2rc' fcol=`g2fc' (want 0/0)"
if `g2rc' != 0 | "`g2fc'" != "0" local g2bad `g2bad' nofastcollapse
* the plain run, for the nofast comparison
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att
local g2plrc = _rc
tempname g2plb
if `g2plrc' == 0 matrix `g2plb' = e(b)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att nofast
local g2rc = _rc
local g2fc = e(wdid_fcol)
cap confirm matrix e(V)
local g2nfv = (_rc == 0)
local g2nfd .
if `g2plrc' == 0 & `g2rc' == 0 local g2nfd = mreldif(`g2plb', e(b))
di "G2_nofast rc=`g2rc' fcol=`g2fc' e(V) posted=`g2nfv' mreldif_b_vs_plain=`g2nfd' (want 0/1/1/0)"
if `g2plrc' != 0 | `g2rc' != 0 | "`g2fc'" != "1" | `g2nfv' != 1 | `g2nfd' != 0 local g2bad `g2bad' nofast
foreach o in nofastc nofastcollaps {
  use "`ADMIN'", clear
  cap qui wooldid y cohid year ttre, att `o'
  local g2rc = _rc
  di "G2_`o' rc=`g2rc' (want 198)"
  if `g2rc' != 198 local g2bad `g2bad' `o'
}
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att nofas
local g2nofas = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att fastnose
local g2fnrc = _rc
tempname g2fnb
if `g2fnrc' == 0 matrix `g2fnb' = e(b)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att fast
local g2farc = _rc
local g2fafc = e(wdid_fcol)
cap confirm matrix e(V)
local g2fav = (_rc == 0)
local g2fad .
if `g2fnrc' == 0 & `g2farc' == 0 local g2fad = mreldif(`g2fnb', e(b))
di "G2_nofas rc=`g2nofas' (want 198) | fast rc=`g2farc' fcol=`g2fafc' e(V) posted=`g2fav' mreldif_b_vs_fastnose=`g2fad' (want 0/1/0/0)"
if "`g2bad'" != "" | `g2nofas' != 198 | `g2fnrc' != 0 | `g2farc' != 0 | "`g2fafc'" != "1" | `g2fav' != 0 | `g2fad' != 0 {
  di as error "G2 FAIL: nofastcollapse must switch the collapse off, nofast must change nothing, nofastc/nofastcollaps/nofas must be refused (failed: `g2bad'), and fast must be fastnose"
  local ++fails
}

* ---- G2b: the other abbreviation rules. bootdf(), bootsave(), iteffects, level(), riabs,
* riprobs(), risave() and riside() take no abbreviation: a shorter spelling is refused r(198),
* while the same command with the full spelling runs (rc 0), so the 198 can come only from
* the spelling. ritstat is accepted from rit: e(ri_stat) is t, as under ritstat and unlike a run
* with neither, and every e(wdidmainresults) cell equals the ritstat run's. A 10-cluster subset of dta_binary spanning all three onset
* blocks (2005: i 1-25, 2008: 26-50, never: 51-80) keeps each run short; riprobs() needs one
* row per in-sample cluster value
use "`REPO'/test/data/dta_binary.dta", clear
qui keep if inlist(i, 1, 2, 3, 26, 27, 28, 51, 52, 53, 54)
tempfile g2bd
qui save `g2bd'
local g2bbs bootstrap(standard) reps(10) rseed(1)
local g2bri randinf(shuffle) reps(10) rseed(1)
local g2bpr (ttre 2005 2008 .) (1 .3 .3 .4) (2 .3 .3 .4) (3 .3 .3 .4) (26 .3 .3 .4) (27 .3 .3 .4) (28 .3 .3 .4) (51 .3 .3 .4) (52 .3 .3 .4) (53 .3 .3 .4) (54 .3 .3 .4)
* each case: short spelling | full spelling | the rest of the command
local g2bc1 `"l(90)|level(90)|"'
local g2bc2 `"ite|iteffects|"'
local g2bc3 `"bootd(normal)|bootdf(normal)|`g2bbs'"'
local g2bc4 `"bootsa(g2b_bs, replace)|bootsave(g2b_bs, replace)|`g2bbs'"'
local g2bc5 `"riab|riabs|`g2bri'"'
local g2bc6 `"ripr(`g2bpr')|riprobs(`g2bpr')|randinf(probabilities) reps(10) rseed(1)"'
local g2bc7 `"risa(g2b_rs, replace)|risave(g2b_rs, replace)|`g2bri'"'
local g2bc8 `"ris(left)|riside(left)|`g2bri'"'
local g2bbad
forval k = 1/8 {
  gettoken g2bs g2brest : g2bc`k', parse("|")
  gettoken bar g2brest : g2brest, parse("|")
  gettoken g2bf g2brest : g2brest, parse("|")
  gettoken bar g2bo : g2brest, parse("|")
  use `g2bd', clear
  cap qui wooldid y i t ttre, att cluster(i) `g2bo' `g2bs'
  local g2brs = _rc
  use `g2bd', clear
  cap qui wooldid y i t ttre, att cluster(i) `g2bo' `g2bf'
  local g2brf = _rc
  di `"G2b_`k' `g2bs' rc=`g2brs' (want 198) | `g2bf' rc=`g2brf' (want 0)"'
  if `g2brs' != 198 | `g2brf' != 0 local g2bbad `g2bbad' `k'
}
cap erase g2b_bs.dta
cap erase g2b_rs.dta
use `g2bd', clear
cap qui wooldid y i t ttre, att cluster(i) `g2bri'
local g2bnrc = _rc
local g2bnst "`e(ri_stat)'"
use `g2bd', clear
cap qui wooldid y i t ttre, att cluster(i) `g2bri' ritstat
local g2btrc = _rc
local g2btst "`e(ri_stat)'"
tempname g2bm
if `g2btrc' == 0 matrix `g2bm' = e(wdidmainresults)
use `g2bd', clear
cap qui wooldid y i t ttre, att cluster(i) `g2bri' rit
local g2brrc = _rc
local g2brst "`e(ri_stat)'"
local g2brd .
if `g2btrc' == 0 & `g2brrc' == 0 local g2brd = mreldif(`g2bm', e(wdidmainresults))
di "G2b_rit rc=`g2brrc' ri_stat=`g2brst' | ritstat rc=`g2btrc' ri_stat=`g2btst' | mreldif_mainresults=`g2brd' | neither rc=`g2bnrc' ri_stat=`g2bnst' (want 0/t/0/t/0/0/not t)"
if "`g2bbad'" != "" | `g2btrc' != 0 | `g2brrc' != 0 | "`g2btst'" != "t" | "`g2brst'" != "t" | `g2brd' != 0 | `g2bnrc' != 0 | "`g2bnst'" == "t" {
  di as error "G2b FAIL: a short spelling was not refused or its full spelling did not run (cases:`g2bbad'), or rit is not ritstat"
  local ++fails
}

* ---- F1/F2: the collapsed default agrees with the uncollapsed reference
local db = mreldif(bD, bS)
local dv = mreldif(VD, VS)
local de = mreldif(eD, eS)
di "F1_rc=" `rcD' "/" `rcS' " mreldif_b=" `db' " mreldif_V=" `dv'
di "F2_mreldif_es=" `de'
if `rcD' != 0 | `rcS' != 0 | `db' > 1e-8 | `dv' > 1e-8 {
  di as error "F1 FAIL: rc `rcD'/`rcS', mreldif b=`db' V=`dv' (want <1e-8)"
  local ++fails
}
if `de' > 1e-8 {
  di as error "F2 FAIL: event study mreldif=`de'"
  local ++fails
}
* structural identity: same dimensions and same names
if colsof(bD) != colsof(bS) | rowsof(VD) != rowsof(VS) {
  di as error "F2 FAIL: structural change - b or V changed dimensions"
  local ++fails
}
local cnD : colnames bD
local cnS : colnames bS
if "`cnD'" != "`cnS'" {
  di as error "F2 FAIL: e(b) column names changed"
  local ++fails
}

* ---- F3: composes with fastnose
use "`ADMIN'", clear
qui wooldid y cohid year ttre, att esprelength(2) espostlength(2) fastnose nofastcollapse
matrix bC = e(b)
local rcC = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att esprelength(2) espostlength(2) fastnose
local rcF = _rc
matrix bF = e(b)
local fcolF = e(wdid_fcol)
local dcf = mreldif(bC, bF)
di "F3_fastnose_rc=" `rcC' "/" `rcF' " fcol=" `fcolF' " mreldif_b=" `dcf'
if `rcC' != 0 | `rcF' != 0 | `fcolF' != 1 | `dcf' > 1e-8 {
  di as error "F3 FAIL: fastnose rc `rcC'/`rcF', fcol `fcolF' (want 1), mreldif=`dcf'"
  local ++fails
}

* ---- F4: THE RECORD OF THE SKIP. Each of these configurations is ineligible for the collapse.
* Such a run prints nothing by default and records the reason in the hidden macro
* e(wdid_fcskip), which is what this leg (and every later leg that checks a skip)
* asserts. Each gate must (a) run to rc 0,
* (b) report e(wdid_fcol) = 0, and (c) name its own reason in e(wdid_fcskip). safety(off) is
* carried where the run needs it for an unrelated screen and must not change the record.
* contreat() itself is eligible (F11), so gate 1 carries contreatpoly(2), one of the two
* contreat reads that ARE gated, so this leg covers the contreat family on dta_cont. The
* acceptance side of the contract is pinned in F11c.
local F4D1 `REPO'/test/data/dta_cont.dta
local F4V1 y i t ttre
local F4O1 att contreat(intensity) contreatcontrols(basic) contreatpoly(2) cluster(i) safety(off)
local F4W1 contreatpoly(>1)
* Gate 4 is the treatment variable inside controls(): like contreatpoly(>1), it is a
* contreat read that is NOT linear in the dose inside a cell. contreatpoly stays at its
* default of 1 here so that contreat-in-controls is the ONLY token in e(wdid_fcskip) and the
* equality test below matches on it. The path is written out because the CCD local is defined at F11.
local F4D4 `REPO'/test/suite/data/continuous_control_dense.dta
local F4V4 y_cont_vary cohort t ttre
local F4O4 att contreat(dose_vary) contreatcontrols(basic) controls(c.dose_vary#c.x1) cluster(person_id) safety(off)
local F4W4 contreat-in-controls
* (the gates are numbered 1 and 4)
foreach g in 1 4 {
  use "`F4D`g''", clear
  cap noi wooldid `F4V`g'' , `F4O`g''
  local g`g' = _rc
  local q`g' = e(wdid_fcol)
  local sk`g' "`e(wdid_fcskip)'"
}
di "F4_rcs contreatpoly=" `g1' " ctl=" `g4' " (want 0 x2)"
di "F4_fcol=" `q1' "/" `q4' " (want 0 x2)  fcskip=[`sk1']/[`sk4'] (want [`F4W1']/[`F4W4'])"
foreach g in 1 4 {
  if `g`g'' != 0 {
    di as error "F4 FAIL: gate `g' (`F4W`g'') returned rc `g`g'' (want 0) - an ineligible request must run, not error"
    local ++fails
  }
  if `q`g'' != 0 {
    di as error "F4 FAIL: gate `g' (`F4W`g'') reports e(wdid_fcol)=`q`g'' (want 0)"
    local ++fails
  }
  if "`sk`g''" != "`F4W`g''" {
    di as error "F4 FAIL: gate `g' skipped the collapse with e(wdid_fcskip) [`sk`g''], want [`F4W`g'']"
    local ++fails
  }
}
* woolcontrols() is eligible: by default its cell slopes are absorbed and enter no read; where
* they are regressors they vary inside a cell with the de-meaned control, and the surviving row
* carries each de-meaned control at its cell's weighted mean, which reproduces every read linear
* in it. The run collapses with e(wdid_fcskip) empty and agrees with nofastcollapse, which is
* the off-switch on the same request (it must complete)
cap matrix drop F4wb F4wV F4wM
use "`ADMIN'", clear
cap noi wooldid y cohid year ttre, att woolcontrols(x1 x2) safety(off)
local g2 = _rc
local q2 = e(wdid_fcol)
local sk2 "`e(wdid_fcskip)'"
cap matrix F4wb = e(b)
cap matrix F4wV = e(V)
cap matrix F4wM = e(wdidmainresults)
use "`ADMIN'", clear
cap noi wooldid y cohid year ttre, att woolcontrols(x1 x2) safety(off) nofastcollapse
local g7 = _rc
local d2 .
if `g2' == 0 & `g7' == 0 local d2 = max(mreldif(F4wb, e(b)), mreldif(F4wV, e(V)), mreldif(F4wM, e(wdidmainresults)))
di "F4_woolcontrols rc=" `g2' " fcol=" `q2' " (want 1) fcskip=[`sk2'] (want empty) | offswitch rc=" `g7' " (want 0) | worst mreldif b/V/table=" `d2' " (want <= 1e-8)"
if `g2' != 0 | `q2' != 1 | "`sk2'" != "" {
  di as error "F4 FAIL: woolcontrols() rc `g2' fcol `q2' fcskip [`sk2'] - woolcontrols() must be eligible, with e(wdid_fcskip) empty"
  local ++fails
}
if `g7' != 0 {
  di as error "F4 FAIL: nofastcollapse on a woolcontrols() request returned rc `g7' (want 0)"
  local ++fails
}
if `d2' > 1e-8 {
  di as error "F4 FAIL: woolcontrols() collapsed differs from nofastcollapse by `d2' (want <= 1e-8)"
  local ++fails
}
* subgroups() is NOT on the ineligible list: the run collapses and e(wdid_fcskip) is empty
use "`ADMIN'", clear
cap noi wooldid y cohid year ttre, att cluster(state) subgroups(region) safety(off)
local g8 = _rc
local f8 = e(wdid_fcol)
local sk8 "`e(wdid_fcskip)'"
di "F4_subgroups rc=" `g8' " (want 0)  fcol=" `f8' " (want 1) fcskip=[`sk8'] (want empty)"
if `g8' != 0 | `f8' != 1 | "`sk8'" != "" {
  di as error "F4 FAIL: subgroups() rc `g8' fcol `f8' fcskip [`sk8'] - subgroups() must be eligible, with e(wdid_fcskip) empty"
  local ++fails
}

* ---- F5: THE DEFAULT-ON CONTRACT. Every one of those options must run NORMALLY and simply
* not collapse - a run wooldid cannot collapse must not start erroring because the collapse
* became the default - and a subgroups() run and a woolcontrols() run must collapse (fcol 1)
* and complete. F4 asserts
* the reason each of these records; this leg asserts they still RUN. (region varies within
* cohid, so the subgroups(region) command carries safety(off): it runs rc 0 under
* nofastcollapse, measured, so a nonzero rc here is the default collapse and nothing else.)
* Option 1 matches gate 1: a bare contreat() run COLLAPSES, so the silent-skip leg carries
* contreatpoly(2) and the bare run has its own leg (s8) below, which protects the ordinary
* contreat() run from erroring.
* The two dta_cont contreat() legs (s1, s8) carry safety(off): cluster(i) contains every
* treated cell there, which refuses the analytic run under default safety, and collapse
* eligibility does not read safety
use "`REPO'/test/data/dta_cont.dta", clear
cap qui wooldid y i t ttre, att contreat(intensity) contreatcontrols(basic) contreatpoly(2) cluster(i) safety(off)
local s1 = _rc
local f1 = e(wdid_fcol)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att woolcontrols(x1 x2)
local s2 = _rc
local f2 = e(wdid_fcol)
* option 4 is F4's gate 4, the treatment variable inside controls()
use "`REPO'/test/suite/data/continuous_control_dense.dta", clear
cap qui wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic) controls(c.dose_vary#c.x1) cluster(person_id)
local s4 = _rc
local f4 = e(wdid_fcol)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) subgroups(region) safety(off)
local s7 = _rc
local f7 = e(wdid_fcol)
di "F5_skip rcs=" `s1' "/" `s2' "/" `s4' "/" `s7' "  fcol=" `f1' "/" `f2' "/" `f4' "/" `f7' " (want 0, 1, 0, 1)"
foreach k in 1 4 {
  if `s`k'' != 0 {
    di as error "F5 FAIL: ineligible option `k' errored (rc `s`k'') - it must run normally and skip the collapse"
    local ++fails
  }
  if `f`k'' != 0 {
    di as error "F5 FAIL: ineligible option `k' reports e(wdid_fcol)=`f`k'' - it must be 0"
    local ++fails
  }
}
if `s7' != 0 | `f7' != 1 {
  di as error "F5 FAIL: subgroups() run rc `s7' fcol `f7' - it must complete and collapse (fcol 1)"
  local ++fails
}
if `s2' != 0 | `f2' != 1 {
  di as error "F5 FAIL: woolcontrols() run rc `s2' fcol `f2' - it must complete and collapse (fcol 1)"
  local ++fails
}
* s8: the bare contreat() run. It must complete, and it must also collapse - the same
* shape as the subgroups() leg above.
use "`REPO'/test/data/dta_cont.dta", clear
cap qui wooldid y i t ttre, att contreat(intensity) contreatcontrols(basic) cluster(i) safety(off)
local sct8 = _rc
local fct8 = e(wdid_fcol)
di "F5_contreat_default rc=" `sct8' " (want 0) fcol=" `fct8' " (want 1)"
if `sct8' != 0 | `fct8' != 1 {
  di as error "F5 FAIL: bare contreat() run rc `sct8' fcol `fct8' - it must complete and collapse (fcol 1)"
  local ++fails
}

* ---- F6: the off-switch reaches the replication engines (and the default runs them).
* dta_binary is used for randinf(): there the cluster variable is i itself (cluster(i)), so
* randinf()'s cohort check does not apply. PLUMBING checks: a rep
* that could not parse the forwarded option would abort the run.
use "`REPO'/test/data/dta_binary.dta", clear
cap qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) nofastcollapse
local p1 = _rc
use "`REPO'/test/data/dta_binary.dta", clear
cap qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20)
local p2 = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) bootstrap(standard) reps(15) rseed(7) nofastcollapse
local b1 = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) bootstrap(standard) reps(15) rseed(7)
local b2 = _rc
di "F6_reps randinf_slow_rc=" `p1' " randinf_default_rc=" `p2' " boot_slow_rc=" `b1' " boot_default_rc=" `b2'
if `p1' != 0 | `p2' != 0 | `b1' != 0 | `b2' != 0 {
  di as error "F6 FAIL: replication rcs `p1'/`p2'/`b1'/`b2'"
  local ++fails
}

* ---- F7: poisson on the dydx (log) scale collapses and agrees. Every poisson reporting
* scale is one the collapse can reproduce: every margins call wooldid makes under poisson
* is a plain dydx or dyex of the linear index. This leg is the agreement check.
use "`ADMIN'", clear
qui wooldid ycount cohid year ttre, att poisson esprelength(2) espostlength(2) nofastcollapse
matrix bP = e(b)
local rp1 = _rc
use "`ADMIN'", clear
cap qui wooldid ycount cohid year ttre, att poisson esprelength(2) espostlength(2)
local rp2 = _rc
matrix bQ = e(b)
local fcolQ = e(wdid_fcol)
local dpq = mreldif(bP, bQ)
di "F7_poisson_rc=" `rp1' "/" `rp2' " fcol=" `fcolQ' " mreldif=" `dpq'
if `rp1' != 0 | `rp2' != 0 | `fcolQ' != 1 | `dpq' > 1e-8 {
  di as error "F7 FAIL: poisson dydx rc `rp1'/`rp2', fcol `fcolQ', mreldif=`dpq'"
  local ++fails
}

* ---- F8: REGRESSION. A subgroups() + fe() command on survey_rcs (att and att_it) whose
* collapsed subgroup VCE is singular. The screen catches the singular VCE; under both
* safety settings the run stays collapsed with the caution (e(wdid_fcguard) = caution) and
* must COMPLETE (rc 0, not an r(503) abort). The off-switch arm is the control: the same
* command with nofastcollapse never reaches the collapse, so it completes with
* e(wdid_fcol) = 0 and an empty guard.
use "`REPO'/test/suite/data/survey_rcs.dta", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
cap qui wooldid y_rcs state_group t ttre [pw=survey_weight], att att_it subgroups(group) ///
    fe(group_time) esprelength(2) espostlength(2) cluster(state) safety(off) nofastcollapse
local r8a = _rc
local f8a = e(wdid_fcol)
local g8a "`e(wdid_fcguard)'"
use "`REPO'/test/suite/data/survey_rcs.dta", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
cap qui wooldid y_rcs state_group t ttre [pw=survey_weight], att att_it subgroups(group) ///
    fe(group_time) esprelength(2) espostlength(2) cluster(state) safety(off)
local r8b = _rc
local f8b = e(wdid_fcol)
local g8b "`e(wdid_fcguard)'"
use "`REPO'/test/suite/data/survey_rcs.dta", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
cap qui wooldid y_rcs state_group t ttre [pw=survey_weight], att att_it subgroups(group) ///
    fe(group_time) esprelength(2) espostlength(2) cluster(state)
local r8c = _rc
local f8c = e(wdid_fcol)
local g8c "`e(wdid_fcguard)'"
di "F8_r503regression offswitch=" `r8a' " (want 0) fcol=`f8a' (want 0) guard=`g8a' (want empty)  safety(off)=" `r8b' " (want 0, was 503) fcol=" `f8b' " (want 1) guard=`g8b' (want caution)  default safety=" `r8c' " (want 0) fcol=" `f8c' " (want 1) guard=`g8c' (want caution)"
if `r8a' != 0 | `f8a' != 0 | "`g8a'" != "" | `r8b' != 0 | `f8b' != 1 | "`g8b'" != "caution" | `r8c' != 0 | `f8c' != 1 | "`g8c'" != "caution" {
  di as error "F8 FAIL: rc `r8a'/`r8b'/`r8c' fcol `f8a'/`f8b'/`f8c' guard `g8a'/`g8b'/`g8c' - the r(503) regression is not pinned"
  local ++fails
}

* ---- F9: THE SUBGROUP SCREEN. Three runs of one degenerate command and two healthy ones.
* The degenerate command is survey_rcs with the cell shock removed and fe(i.group##i.t):
* the clustered VCE is singular in the subgroup-contrast direction, so the collapsed and
* full-data reads at the subgroup sites disagree beyond residue (a measured divergence;
* here the two even report different subgroup horizons, so e(b) differs in
* width). Under both safety settings the screen must flag, print its caution exactly once,
* and leave the run collapsed: the default and safety(off) runs take the same path, so
* their e(b), e(V), e(pwsgs) and subgroup matrices are identical. The nofastcollapse run is
* the off-switch control (guard empty). The healthy command must pass the screen untouched:
* guard empty, collapsed, and within residue of nofastcollapse.
local RCS "`REPO'/test/suite/data/survey_rcs.dta"
local DEG "att subgroups(group) fe(i.group##i.t) esfixedbaseperiod esprelength(1) espostlength(1) cluster(state)"
local F9N "Caution: some subgroup effect estimates seem to have degenerate variance. These estimates, including point estimates, may be numerically unreliable unless you specify nofastcollapse."
use "`RCS'", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
qui log using fcol_f9.txt, text replace name(fc)
cap noi wooldid y_rcs state_group t ttre [pw=survey_weight], `DEG'
local r9a = _rc
qui log close fc
local f9a = e(wdid_fcol)
local g9a "`e(wdid_fcguard)'"
local F9M b V pwsgs wdidsgresults_1 wdidsgresults_2
foreach m of local F9M {
  cap matrix drop F9A_`m'
  cap matrix F9A_`m' = e(`m')
}
local lg = fileread("fcol_f9.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
* messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
local n9a = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "`F9N'", "", .))) / strlen("`F9N'")
use "`RCS'", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
cap qui wooldid y_rcs state_group t ttre [pw=survey_weight], `DEG' nofastcollapse
local r9u = _rc
local g9u "`e(wdid_fcguard)'"
use "`RCS'", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
qui log using fcol_f9.txt, text replace name(fc)
cap noi wooldid y_rcs state_group t ttre [pw=survey_weight], `DEG' safety(off)
local r9c = _rc
qui log close fc
local f9c = e(wdid_fcol)
local g9c "`e(wdid_fcguard)'"
local lg = fileread("fcol_f9.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
* messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
local n9c = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "`F9N'", "", .))) / strlen("`F9N'")
cap erase fcol_f9.txt
* every one of these matrices present in one run must be present, and identical, in the
* other; b and the two subgroup matrices must be present, so the comparison is never empty
local d9 = .
if `r9a' == 0 & `r9c' == 0 {
  local d9 = 0
  foreach m of local F9M {
    cap matrix drop F9C_`m'
    cap matrix F9C_`m' = e(`m')
    cap confirm matrix F9A_`m'
    local ea = _rc == 0
    cap confirm matrix F9C_`m'
    local ec = _rc == 0
    if `ea' != `ec' local d9 = .
    else if `ea' {
      cap local dm = mreldif(F9A_`m', F9C_`m')
      if _rc local d9 = .
      else if `d9' < . local d9 = max(`d9', `dm')
    }
    else if inlist("`m'", "b", "wdidsgresults_1", "wdidsgresults_2") local d9 = .
  }
}
di "F9_screen default: rc=" `r9a' " fcol=" `f9a' " guard=`g9a' (want caution) cautions=" `n9a' " (want 1)  slow: rc=" `r9u' " guard=`g9u' (want empty)"
di "F9_screen safety(off): rc=" `r9c' " fcol=" `f9c' " guard=`g9c' (want caution) cautions=" `n9c' " (want 1)  mreldif default vs safety(off) `F9M'=" `d9' " (want exactly 0)"
if `r9a' != 0 | `f9a' != 1 | "`g9a'" != "caution" | `n9a' != 1 | `r9u' != 0 | "`g9u'" != "" {
  di as error "F9 FAIL: default-safety degenerate run rc `r9a' fcol `f9a' guard `g9a' cautions `n9a' (slow rc `r9u' guard `g9u') - the screen must flag once and stay collapsed"
  local ++fails
}
if `r9c' != 0 | `f9c' != 1 | "`g9c'" != "caution" | `n9c' != 1 {
  di as error "F9 FAIL: safety(off) degenerate run rc `r9c' fcol `f9c' guard `g9c' cautions `n9c' - it must stay collapsed with one caution"
  local ++fails
}
if `d9' != 0 {
  di as error "F9 FAIL: the default and safety(off) degenerate runs differ (mreldif `d9') - a flag must take the same path under both settings"
  local ++fails
}
* Two runs on aggregating data whose collapse guard stays empty. (i) a healthy balanced
* subgroup run on binary_balanced under the default robust variance (its pairwise contrast
* SEs differ from one another): the guard stays empty, the run collapses, and e(pwsgs) and
* the subgroup results agree with nofastcollapse. (ii) the admin data at the
* cohort level with a subgroup that splits cohorts (share weighting under safety(off)): the
* cell collapse's headline case, where the subgroup reads are 3-5x faster collapsed
* (measured: 2.1 s vs 9.7 s) and must agree to residue with an empty guard. Its
* analytic contrast covariance is degenerate on some pairwise rows, which are withheld; both
* arms must withhold the same rows.
local BB "`REPO'/test/suite/data/binary_balanced.dta"
use "`BB'", clear
cap qui wooldid y cohort t ttre, att att_it esprelength(2) espostlength(2) subgroups(sg_three)
local r9h = _rc
local f9h = e(wdid_fcol)
local g9h "`e(wdid_fcguard)'"
cap matrix P9h = e(pwsgs)
cap matrix S9h = e(wdidsgresults_1)
use "`BB'", clear
cap qui wooldid y cohort t ttre, att att_it esprelength(2) espostlength(2) subgroups(sg_three) nofastcollapse
local r9hu = _rc
cap matrix P9hu = e(pwsgs)
cap matrix S9hu = e(wdidsgresults_1)
local d9hp = mreldif(P9h, P9hu)
local d9hs = mreldif(S9h, S9hu)
di "F9_healthy rc=" `r9h' "/" `r9hu' " fcol=" `f9h' " (want 1) guard=`g9h' (want empty)  mreldif pwsgs=" `d9hp' " sgresults=" `d9hs' " (want < 1e-8)"
if `r9h' != 0 | `r9hu' != 0 | `f9h' != 1 | "`g9h'" != "" | `d9hp' >= 1e-8 | `d9hs' >= 1e-8 {
  di as error "F9 FAIL: healthy subgroup run rc `r9h'/`r9hu' fcol `f9h' guard `g9h' mreldif `d9hp'/`d9hs' - it must collapse untouched and agree"
  local ++fails
}
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att att_it subgroups(region) esprelength(2) espostlength(2) safety(off)
local r9k = _rc
local f9k = e(wdid_fcol)
local g9k "`e(wdid_fcguard)'"
local n9k = e(wdid_sgdegen)
cap matrix P9k = e(pwsgs)
cap matrix S9k = e(wdidsgresults_1)
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att att_it subgroups(region) esprelength(2) espostlength(2) safety(off) nofastcollapse
local r9ku = _rc
local n9ku = e(wdid_sgdegen)
cap matrix P9ku = e(pwsgs)
cap matrix S9ku = e(wdidsgresults_1)
local d9kp = mreldif(P9k, P9ku)
local d9ks = mreldif(S9k, S9ku)
di "F9_admin rc=" `r9k' "/" `r9ku' " fcol=" `f9k' " (want 1) guard=`g9k' (want empty)  withheld pairwise rows=" `n9k' "/" `n9ku' " (want equal)  mreldif pwsgs=" `d9kp' " sgresults=" `d9ks' " (want < 1e-8)"
if `r9k' != 0 | `r9ku' != 0 | `f9k' != 1 | "`g9k'" != "" | `n9k' != `n9ku' | `d9kp' >= 1e-8 | `d9ks' >= 1e-8 {
  di as error "F9 FAIL: admin subgroup run rc `r9k'/`r9ku' fcol `f9k' guard `g9k' withheld rows `n9k'/`n9ku' mreldif `d9kp'/`d9ks' - it must collapse untouched and agree"
  local ++fails
}

* ---- F10: THE BOUNDARY PINS, AND A randinf() TWIN OF (c).
* (a) NO FALSE ALARM: an early-treated cohort used as a subgroup has a pre-treatment
*     window holding only the reference period. The screen must not flag that run and cost
*     the speedup at default safety.
*     Pin: guard empty, collapsed, the pairwise table within residue of nofastcollapse.
local DB "`REPO'/test/data/dta_binary.dta"
use "`DB'", clear
qui sum t, meanonly
local t2 = r(min) + 1
qui gen byte sgd2 = 1 + (mod(i, 7) == 0)
qui replace ttre = `t2' if sgd2 == 2
cap qui wooldid y i t ttre, att esprelength(2) espostlength(2) subgroups(sgd2)
local r10a = _rc
local f10a = e(wdid_fcol)
local g10a "`e(wdid_fcguard)'"
cap matrix P10a = e(pwsgs)
cap qui wooldid y i t ttre, att esprelength(2) espostlength(2) subgroups(sgd2) nofastcollapse
local r10au = _rc
cap matrix P10au = e(pwsgs)
local d10a = mreldif(P10a, P10au)
di "F10a rc=" `r10a' "/" `r10au' " fcol=" `f10a' " (want 1) guard=`g10a' (want empty) mreldif pwsgs=" `d10a'
if `r10a' != 0 | `r10au' != 0 | `f10a' != 1 | "`g10a'" != "" | `d10a' >= 1e-8 {
  di as error "F10a FAIL: reference-only subgroup pre window rc `r10a'/`r10au' fcol `f10a' guard `g10a' mreldif `d10a' - the reference-only pre window must not trip the screen"
  local ++fails
}
* (b) LEVEL-SCALE ANCHOR: a rank-1 subgroup-contrast VCE whose largest eigenvalue is itself
*     ~1e-8 of the level variance would pass a purely contrast-relative singular-direction
*     test and keep a collapsed joint test that differs from the full data by an order of
*     magnitude on a known-degenerate dataset, so the test is anchored to the level scale
*     too. Pin: the att read flags (guard=caution) and, the flag being a
*     level-scale one with no structural divergence, the collapsed all-subgroups-equal joint
*     tests still match nofastcollapse.
use "`BB'", clear
qui gen double pw1 = 1
qui replace pw1 = 1 + 1e-3 if person_id == 101
qui replace pw1 = 1 + 2e-3 if person_id == 201
cap qui wooldid y cohort t ttre [pw=pw1], att att_it esprelength(2) espostlength(2) subgroups(sg_three) cluster(cohort)
local r10b = _rc
local g10b "`e(wdid_fcguard)'"
local ja10b = e(joint_att_allsgssame)
local jp10b = e(joint_pre_att_allsgssame)
cap qui wooldid y cohort t ttre [pw=pw1], att att_it esprelength(2) espostlength(2) subgroups(sg_three) cluster(cohort) nofastcollapse
local r10bu = _rc
local ja10bu = e(joint_att_allsgssame)
local jp10bu = e(joint_pre_att_allsgssame)
local da10b = reldif(`ja10b', `ja10bu')
local dp10b = reldif(`jp10b', `jp10bu')
di "F10b rc=" `r10b' "/" `r10bu' " guard=`g10b' (want caution) joint_att reldif=" `da10b' " joint_pre_att reldif=" `dp10b' " (want < 1e-8)"
if `r10b' != 0 | `r10bu' != 0 | "`g10b'" != "caution" | `da10b' >= 1e-8 | `dp10b' >= 1e-8 {
  di as error "F10b FAIL: rank-1 contrast VCE rc `r10b'/`r10bu' guard `g10b' reldif `da10b'/`dp10b' - the att read must flag and the joint tests must match the full data"
  local ++fails
}
* (c) A FLAGGED BOOTSTRAP RUN: the observed run flags, prints the caution once and stays
*     collapsed; its replications run collapsed too and are neither screened nor heard, so
*     the caution appears exactly once in the log of a 5-rep run. The main results, which no
*     subgroup read touches, agree with nofastcollapse under the same seed.
local RCS "`REPO'/test/suite/data/survey_rcs.dta"
use "`RCS'", clear
qui log using fcol_f10c.txt, text replace name(fc)
cap noi wooldid y_rcs state_group t ttre [pw=survey_weight], att subgroups(group) fe(group_time) esfixedbaseperiod esprelength(1) espostlength(1) cluster(state) bootstrap(standard) reps(5) rseed(123)
local r10c = _rc
qui log close fc
local g10c "`e(wdid_fcguard)'"
local f10c = e(wdid_fcol)
cap matrix B10c = e(b)
cap matrix M10c = e(wdidmainresults)
local lg = fileread("fcol_f10c.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local n10c = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "seem to have degenerate variance", "", .))) / strlen("seem to have degenerate variance")
cap erase fcol_f10c.txt
use "`RCS'", clear
cap qui wooldid y_rcs state_group t ttre [pw=survey_weight], att subgroups(group) fe(group_time) esfixedbaseperiod esprelength(1) espostlength(1) cluster(state) bootstrap(standard) reps(5) rseed(123) nofastcollapse
local r10cu = _rc
cap matrix B10cu = e(b)
cap matrix M10cu = e(wdidmainresults)
local db10c = .
local dm10c = .
cap local db10c = mreldif(B10c, B10cu)
cap local dm10c = mreldif(M10c, M10cu)
di "F10c rc=" `r10c' "/" `r10cu' " fcol=" `f10c' " (want 1) guard=`g10c' (want caution) cautions=" `n10c' " (want 1) mreldif b=" `db10c' " mainresults=" `dm10c' " (want < 1e-8)"
if `r10c' != 0 | `r10cu' != 0 | `f10c' != 1 | "`g10c'" != "caution" | `n10c' != 1 | `db10c' >= 1e-8 | `dm10c' >= 1e-8 {
  di as error "F10c FAIL: flagged bootstrap run rc `r10c'/`r10cu' fcol `f10c' guard `g10c' cautions `n10c' mreldif `db10c'/`dm10c' - the run must stay collapsed with one caution and quiet replications"
  local ++fails
}
* (d) THE SAME FOR randinf(): the degenerate F9 command (cluster(state), each level of
*     state_group inside one state) under randinf(shuffle) flags in the observed run, prints
*     the caution once across 20 quiet rerandomizations, and stays collapsed
use "`RCS'", clear
qui replace y_rcs = y_rcs - rcs_cell_shock if y_rcs < .
qui log using fcol_f10d.txt, text replace name(fc)
cap noi wooldid y_rcs state_group t ttre [pw=survey_weight], `DEG' randinf(shuffle) reps(20) rseed(11)
local r10d = _rc
qui log close fc
local g10d "`e(wdid_fcguard)'"
local f10d = e(wdid_fcol)
local lg = fileread("fcol_f10d.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local n10d = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "seem to have degenerate variance", "", .))) / strlen("seem to have degenerate variance")
cap erase fcol_f10d.txt
di "F10d rc=" `r10d' " fcol=" `f10d' " (want 1) guard=`g10d' (want caution) cautions=" `n10d' " (want 1)"
if `r10d' != 0 | `f10d' != 1 | "`g10d'" != "caution" | `n10d' != 1 {
  di as error "F10d FAIL: flagged randinf() run rc `r10d' fcol `f10d' guard `g10d' cautions `n10d' - the run must stay collapsed with one caution and quiet replications"
  local ++fails
}

* (e) THE SCREEN'S CAUTION GIVES WAY TO THE WITHHOLDING CAUTION: on binary_balanced with
*     cluster(cohort) the screen flags (e(wdid_fcguard) = caution) and the pairwise
*     withholding caution prints, so the screen's own caution is left out, on the run and on
*     its replay; e(wdid_fcguard) still records the flag
use "`BB'", clear
qui log using fcol_f10e.txt, text replace name(fc)
cap noi wooldid y cohort t ttre, att att_it esprelength(2) espostlength(2) subgroups(sg_three) cluster(cohort)
local r10e = _rc
cap noi wooldid
local r10er = _rc
qui log close fc
local g10e "`e(wdid_fcguard)'"
local lg = fileread("fcol_f10e.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local n10e = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "seem to have degenerate variance", "", .))) / strlen("seem to have degenerate variance")
local w10e = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "degenerate covariance for subgroup", "", .))) / strlen("degenerate covariance for subgroup")
cap erase fcol_f10e.txt
di "F10e rc=" `r10e' "/" `r10er' " guard=`g10e' (want caution) screen cautions=" `n10e' " (want 0) withholding cautions=" `w10e' " (want 2: run and replay)"
if `r10e' != 0 | `r10er' != 0 | "`g10e'" != "caution" | `n10e' != 0 | `w10e' != 2 {
  di as error "F10e FAIL: rc `r10e'/`r10er' guard `g10e' screen cautions `n10e' withholding cautions `w10e' - the screen's caution must give way to the withholding caution"
  local ++fails
}

* ---- F11: THE CONTINUOUS TREATMENT. The collapse engages for contreat(): the user's
* cohort variable joins the cell
* key (without it the reference-period rows pool across every cohort sharing an onset, and a
* read weighted by w_att_it consumes a mean built under w_att - measured: a pre-trend joint p
* moving .0956 -> .1112), and the surviving row carries the cell's ESTIMAND-WEIGHTED MEAN of
* the dose and of wooldid's internal ringer copy, written onto every row of the cell before
* the first-row pick. What stays refused is the reads that are not linear in the dose. A dose
* bin - the lattice() variable, and the plot bins makecfxplots reads - joins the cell key.
* F11.0 non-vacuity; F11a the eligible reads agree with nofastcollapse; F11b every gated
* contreat token skips and stays bit-identical; F11c the explicit-request refusals and
* the plain-contreat acceptance; F11d the two provisos (a zero-weight pick row, a float dose).
local CCD "`REPO'/test/suite/data/continuous_control_dense.dta"
local DC  "`REPO'/test/data/dta_cont.dta"

* ---- F11.0: NON-VACUITY, twice over. (i) the collapse must actually aggregate under the
* contreat key - rows per (cohort, t) cell far above 1; (ii) the DOSE must vary inside those
* cells, which is what makes the carried mean load-bearing: with a constant-within-cell dose
* the surviving row's own draw already equals the mean, and F11a would pass with that draw
* standing in for the cell mean (a form this fixture moves by 5.6% on the att se).
use "`CCD'", clear
qui count
local ctrows = r(N)
local srs `c(sortrngstate)'
qui egen long __ccell = group(cohort t)
qui su __ccell, meanonly
local ctcells = r(max)
local ctratio = `ctrows'/`ctcells'
qui egen double __dsd = sd(dose_vary), by(cohort t)
set sortrngstate `srs'
qui su __dsd, meanonly
local ctdsd = r(min)
di "F11_0_rows=" `ctrows' " cells=" `ctcells' " rows_per_cell=" %6.2f `ctratio' " min_within_cell_dose_sd=" `ctdsd'
if `ctratio' < 10 {
  di as error "F11.0 FAIL: rows per contreat cell `ctratio' - the collapse barely aggregates here, so F11a would pass vacuously"
  local ++fails
}
if `ctdsd' <= 0 | `ctdsd' >= . {
  di as error "F11.0 FAIL: min within-cell dose sd `ctdsd' - the dose must vary inside a cell or the carried mean is not exercised"
  local ++fails
}
* the float-dose proviso pin (F11d3) is only a pin while dta_cont's intensity is stored float
use "`DC'", clear
local ctftype : type intensity
di "F11_0_dta_cont_intensity_type=`ctftype' (want float)"
if "`ctftype'" != "float" {
  di as error "F11.0 FAIL: dta_cont intensity is `ctftype', not float - F11d3 no longer tests the recast-to-double proviso"
  local ++fails
}

* ---- F11a: THE COLLAPSE ENGAGES WITH contreat() AND AGREES WITH nofastcollapse.
* Five reads, each compared on e(b), e(V) and the reported table e(wdidmainresults):
* (1) a plain att run, (2) all four estimands with an event study,
* (3) contreatelasticity, (4) poisson on the default dydx scale, (5) subgroups(),
* (6) poisson with contreatelasticity (eligible: the analytic
* Jacobian form; the ame rows agree to 6.3e-16, the pretreatment CI bound to 4.5e-12),
* (7)-(9) lattice() and makecfxplots, whose dose bin joins the cell key (compared on every
* e() matrix and scalar at 1e-10, see the block before F11b).
* Residues measured at 0..9.1e-14 sit four orders inside the 1e-8 threshold, and
* the gate-off breakages of F11b's forms run 1e-5 to 0.8 relative - the same headroom F1 has.

* (1) plain att
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic)
local ra1 = _rc
local fa1 = e(wdid_fcol)
matrix b11a1 = e(b)
matrix V11a1 = e(V)
matrix M11a1 = e(wdidmainresults)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic) nofastcollapse
local ra1u = _rc
local fa1u = e(wdid_fcol)
matrix b11a1u = e(b)
matrix V11a1u = e(V)
matrix M11a1u = e(wdidmainresults)
local da1b = mreldif(b11a1, b11a1u)
local da1v = mreldif(V11a1, V11a1u)
local da1m = mreldif(M11a1, M11a1u)
di "F11a1_plain rc=" `ra1' "/" `ra1u' " fcol=" `fa1' "/" `fa1u' " (want 1/0) mreldif b=" `da1b' " V=" `da1v' " table=" `da1m'
if `ra1' != 0 | `ra1u' != 0 | `fa1' != 1 | `fa1u' != 0 | `da1b' > 1e-8 | `da1v' > 1e-8 | `da1m' > 1e-8 {
  di as error "F11a1 FAIL: plain contreat rc `ra1'/`ra1u' fcol `fa1'/`fa1u' mreldif `da1b'/`da1v'/`da1m' - contreat() must collapse and agree"
  local ++fails
}

* (2) all four estimands and an event study
local CT2 att att_it att_i att_itime contreat(dose_vary) contreatcontrols(basic) cluster(person_id) esprelength(2) espostlength(2)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT2'
local ra2 = _rc
local fa2 = e(wdid_fcol)
matrix b11a2 = e(b)
matrix V11a2 = e(V)
matrix M11a2 = e(wdidmainresults)
matrix E11a2 = e(b_es_att)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT2' nofastcollapse
local ra2u = _rc
local fa2u = e(wdid_fcol)
matrix b11a2u = e(b)
matrix V11a2u = e(V)
matrix M11a2u = e(wdidmainresults)
matrix E11a2u = e(b_es_att)
local da2b = mreldif(b11a2, b11a2u)
local da2v = mreldif(V11a2, V11a2u)
local da2m = mreldif(M11a2, M11a2u)
local da2e = mreldif(E11a2, E11a2u)
di "F11a2_all4es rc=" `ra2' "/" `ra2u' " fcol=" `fa2' "/" `fa2u' " (want 1/0) mreldif b=" `da2b' " V=" `da2v' " table=" `da2m' " es=" `da2e'
if `ra2' != 0 | `ra2u' != 0 | `fa2' != 1 | `fa2u' != 0 | `da2b' > 1e-8 | `da2v' > 1e-8 | `da2m' > 1e-8 | `da2e' > 1e-8 {
  di as error "F11a2 FAIL: all-four-estimand contreat rc `ra2'/`ra2u' fcol `fa2'/`fa2u' mreldif `da2b'/`da2v'/`da2m'/`da2e'"
  local ++fails
}
* structural identity, as F2 asserts for the binary path
if colsof(b11a2) != colsof(b11a2u) | rowsof(V11a2) != rowsof(V11a2u) {
  di as error "F11a2 FAIL: structural change - b or V changed dimensions under the collapse"
  local ++fails
}
local cn2 : colnames b11a2
local cn2u : colnames b11a2u
if "`cn2'" != "`cn2u'" {
  di as error "F11a2 FAIL: e(b) column names changed under the collapse"
  local ++fails
}

* (3) contreatelasticity (the dyex read) - linear in the dose, so it stays eligible
local CT3 att att_it contreat(dose_vary) contreatcontrols(basic) contreatelasticity esprelength(2) espostlength(2)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT3'
local ra3 = _rc
local fa3 = e(wdid_fcol)
matrix b11a3 = e(b)
matrix V11a3 = e(V)
matrix M11a3 = e(wdidmainresults)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT3' nofastcollapse
local ra3u = _rc
matrix b11a3u = e(b)
matrix V11a3u = e(V)
matrix M11a3u = e(wdidmainresults)
local da3b = mreldif(b11a3, b11a3u)
local da3v = mreldif(V11a3, V11a3u)
local da3m = mreldif(M11a3, M11a3u)
di "F11a3_dyex rc=" `ra3' "/" `ra3u' " fcol=" `fa3' " (want 1) mreldif b=" `da3b' " V=" `da3v' " table=" `da3m'
if `ra3' != 0 | `ra3u' != 0 | `fa3' != 1 | `da3b' > 1e-8 | `da3v' > 1e-8 | `da3m' > 1e-8 {
  di as error "F11a3 FAIL: dyex rc `ra3'/`ra3u' fcol `fa3' mreldif `da3b'/`da3v'/`da3m' - dyex is linear in the dose and must collapse"
  local ++fails
}

* (6) poisson with contreatelasticity - eligible: the
* analytic-Jacobian form under poisson makes the collapsed ame rows exact, so the run
* collapses with e(wdid_fcskip) empty
local CT6 att poisson contreat(dose_vary) contreatcontrols(basic) contreatelasticity esprelength(2) espostlength(2)
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, `CT6'
local ra6 = _rc
local fa6 = e(wdid_fcol)
cap matrix b11a6 = e(b)
cap matrix V11a6 = e(V)
cap matrix M11a6 = e(wdidmainresults)
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, `CT6' nofastcollapse
local ra6u = _rc
cap matrix b11a6u = e(b)
cap matrix V11a6u = e(V)
cap matrix M11a6u = e(wdidmainresults)
local da6b = mreldif(b11a6, b11a6u)
local da6v = mreldif(V11a6, V11a6u)
local da6m = mreldif(M11a6, M11a6u)
use "`CCD'", clear
cap noi wooldid y_count cohort t ttre, `CT6'
local ra6x = _rc
local sa6 "`e(wdid_fcskip)'"
di "F11a6_poisson_dyex rc=" `ra6' "/" `ra6u' "/" `ra6x' " fcol=" `fa6' " (want 1) fcskip=[`sa6'] (want empty) mreldif b=" `da6b' " V=" `da6v' " table=" `da6m'
if `ra6' != 0 | `ra6u' != 0 | `ra6x' != 0 | "`sa6'" != "" | `fa6' != 1 | `da6b' > 1e-8 | `da6v' > 1e-8 | `da6m' > 1e-8 {
  di as error "F11a6 FAIL: poisson+dyex rc `ra6'/`ra6u'/`ra6x' fcskip [`sa6'] fcol `fa6' mreldif `da6b'/`da6v'/`da6m' - it is eligible, so it must collapse exactly, with e(wdid_fcskip) empty"
  local ++fails
}

* (4) poisson on the default dydx scale (predict(xb), differentiated analytically)
local CT4 att poisson contreat(dose_vary) contreatcontrols(basic) esprelength(2) espostlength(2)
use "`CCD'", clear
qui wooldid y_count cohort t ttre, `CT4'
local ra4 = _rc
local fa4 = e(wdid_fcol)
matrix b11a4 = e(b)
matrix V11a4 = e(V)
matrix M11a4 = e(wdidmainresults)
use "`CCD'", clear
qui wooldid y_count cohort t ttre, `CT4' nofastcollapse
local ra4u = _rc
matrix b11a4u = e(b)
matrix V11a4u = e(V)
matrix M11a4u = e(wdidmainresults)
local da4b = mreldif(b11a4, b11a4u)
local da4v = mreldif(V11a4, V11a4u)
local da4m = mreldif(M11a4, M11a4u)
di "F11a4_poisson rc=" `ra4' "/" `ra4u' " fcol=" `fa4' " (want 1) mreldif b=" `da4b' " V=" `da4v' " table=" `da4m'
if `ra4' != 0 | `ra4u' != 0 | `fa4' != 1 | `da4b' > 1e-8 | `da4v' > 1e-8 | `da4m' > 1e-8 {
  di as error "F11a4 FAIL: poisson+contreat rc `ra4'/`ra4u' fcol `fa4' mreldif `da4b'/`da4v'/`da4m'"
  local ++fails
}

* (5) subgroups(). sg_three is constant within a cohort on this fixture, so it does not split
* a cell; the run must pass the subgroup screen untouched (guard empty), which keeps the
* comparison a test of a healthy collapsed subgroup run.
local CT5 att att_it contreat(dose_vary) contreatcontrols(basic) cluster(person_id) esprelength(2) espostlength(2) subgroups(sg_three)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT5'
local ra5 = _rc
local fa5 = e(wdid_fcol)
local ga5 "`e(wdid_fcguard)'"
matrix b11a5 = e(b)
matrix V11a5 = e(V)
matrix M11a5 = e(wdidmainresults)
matrix P11a5 = e(pwsgs)
matrix S11a5 = e(wdidsgresults_1)
use "`CCD'", clear
qui wooldid y_cont_vary cohort t ttre, `CT5' nofastcollapse
local ra5u = _rc
matrix b11a5u = e(b)
matrix V11a5u = e(V)
matrix M11a5u = e(wdidmainresults)
matrix P11a5u = e(pwsgs)
matrix S11a5u = e(wdidsgresults_1)
local da5b = mreldif(b11a5, b11a5u)
local da5v = mreldif(V11a5, V11a5u)
local da5m = mreldif(M11a5, M11a5u)
local da5p = mreldif(P11a5, P11a5u)
local da5s = mreldif(S11a5, S11a5u)
di "F11a5_subgroups rc=" `ra5' "/" `ra5u' " fcol=" `fa5' " (want 1) guard=[`ga5'] (want empty) mreldif b=" `da5b' " V=" `da5v' " table=" `da5m'
di "F11a5_subgroups mreldif pwsgs=" `da5p' " sgresults_1=" `da5s'
if `ra5' != 0 | `ra5u' != 0 | `fa5' != 1 | "`ga5'" != "" | `da5b' > 1e-8 | `da5v' > 1e-8 | `da5m' > 1e-8 | `da5p' > 1e-8 | `da5s' > 1e-8 {
  di as error "F11a5 FAIL: contreat+subgroups rc `ra5'/`ra5u' fcol `fa5' guard `ga5' mreldif `da5b'/`da5v'/`da5m'/`da5p'/`da5s'"
  local ++fails
}

* (7)-(9) THE DOSE BIN IN THE CELL KEY. lattice() gives every bin its own intercept and dose
* slope, and makecfxplots reads margins over() its plot bins, so both split a cohort-by-period
* cell. The worker puts the bin in the cell key - the lattice variable, and cfxlattice() under
* makecfxplots - so every read stays linear in the dose inside a cell-by-bin group. Each leg
* runs all four estimands under aweights and must (a) collapse (e(wdid_fcol) 1, e(wdid_fcskip)
* empty) and (b) agree with nofastcollapse on EVERY posted e()
* matrix (mreldif, row and column names equal) and e() scalar (reldif) at 1e-10, both runs
* posting the same names. e(wdid_fcncell) is the collapse's own record and is left out.
* (7) an auto lattice built within cohort, with an event study;
* (8) a user-supplied lattice variable read by makecfxplots, safety(off) so that the cfx
*     matrices of all four estimands, not only att's, enter the comparison (custom_lattice_common,
*     whose every cell-by-bin piece carries dose variation; custom_lattice leaves single-dose
*     pieces, which the lattice screen refuses at every safety() setting);
* (9) makecfxplots with cfxlattice() and no lattice(), so the plot bin alone splits the cell;
*     the bin is missing on some treated rows, whose rows must stay in the main reads (their
*     own cells) while the cfx reads omit them, exactly as on the full data.
cap program drop fc_esnap
program define fc_esnap
  * copies every posted e() matrix to <stub>m<k> and e() scalar to <stub>s<k>, k indexing the
  * SORTED name lists, which come back in the caller's locals <stub>_mn and <stub>_sn
  args stub
  local mn : e(matrices)
  local mn : list sort mn
  local sn : e(scalars)
  local fcx wdid_fcncell
  local sn : list sn - fcx
  local sn : list sort sn
  local k 0
  foreach m of local mn {
    local ++k
    matrix `stub'm`k' = e(`m')
  }
  local k 0
  foreach m of local sn {
    local ++k
    scalar `stub's`k' = e(`m')
  }
  c_local `stub'_mn `mn'
  c_local `stub'_sn `sn'
end
cap program drop fc_ecmp
program define fc_ecmp, rclass
  * r(worst): the largest mreldif/reldif over the matched names, missing when the two name
  * sets differ or a pair does not conform or differs in its row/column names; r(where) names
  * the worst item; r(nm)/r(ns) count the matrices and scalars compared
  syntax , a(name) b(name) amn(string) bmn(string) asn(string) bsn(string)
  local worst 0
  local where
  if "`amn'" != "`bmn'" | "`asn'" != "`bsn'" {
    return scalar worst = .
    return local where "e() name sets differ"
    return scalar nm = 0
    return scalar ns = 0
    exit
  }
  local k 0
  foreach m of local amn {
    local ++k
    local rna : rowfullnames `a'm`k'
    local rnb : rowfullnames `b'm`k'
    local cna : colfullnames `a'm`k'
    local cnb : colfullnames `b'm`k'
    local d .
    if `"`rna'"' == `"`rnb'"' & `"`cna'"' == `"`cnb'"' {
      cap local d = mreldif(`a'm`k', `b'm`k')
      if _rc local d .
    }
    if missing(`d') | `d' > `worst' {
      local worst = `d'
      local where `m'
    }
  }
  return scalar nm = `k'
  local k 0
  foreach m of local asn {
    local ++k
    local d = reldif(scalar(`a's`k'), scalar(`b's`k'))
    if missing(`d') | `d' > `worst' {
      local worst = `d'
      local where `m'
    }
  }
  return scalar ns = `k'
  return scalar worst = `worst'
  return local where `where'
end
local CT7 att att_it att_i att_itime contreat(dose_vary) contreatcontrols(basic) lattice(byCohort 3) cluster(person_id) esprelength(2) espostlength(2)
local CT8 att att_it att_i att_itime contreat(dose_vary) contreatcontrols(basic) lattice(custom_lattice_common) makecfxplots cfxplottypes(post pre 1) cluster(person_id) esprelength(2) espostlength(2) safety(off)
local CT9 att att_it att_i att_itime contreat(dose_vary) contreatcontrols(basic) makecfxplots cfxlattice(cfxb) cluster(person_id) esprelength(2) espostlength(2) safety(off)
local CN7 lattice(byCohort 3)
local CN8 lattice(custom_lattice_common)+makecfxplots
local CN9 makecfxplots+cfxlattice()
use "`CCD'", clear
qui gen cfxb = mod(unit_in_cohort, 3)
qui replace cfxb = . if ttre < . & mod(person_id, 11) == 0
tempfile f11bin
qui save `f11bin'
forval k = 7/9 {
  cap matrix drop fcdm* fcum*
  cap scalar drop fcds* fcus*
  local fcd_mn
  local fcu_mn
  local fcd_sn
  local fcu_sn
  local ncfx`k' = 0
  use `f11bin', clear
  cap noi wooldid y_cont_vary cohort t ttre [aw=analytic_weight], `CT`k''
  local rb`k' = _rc
  local fb`k' = e(wdid_fcol)
  local sb`k' "`e(wdid_fcskip)'"
  local nb`k' = e(wdid_fcncell)
  if `rb`k'' == 0 fc_esnap fcd
  use `f11bin', clear
  cap qui wooldid y_cont_vary cohort t ttre [aw=analytic_weight], `CT`k'' nofastcollapse
  local rbu`k' = _rc
  local fbu`k' = e(wdid_fcol)
  if `rbu`k'' == 0 fc_esnap fcu
  local db`k' = .
  local wb`k' "a run failed"
  local mb`k' = 0
  if `rb`k'' == 0 & `rbu`k'' == 0 {
    fc_ecmp , a(fcd) b(fcu) amn(`fcd_mn') bmn(`fcu_mn') asn(`fcd_sn') bsn(`fcu_sn')
    local db`k' = r(worst)
    local wb`k' "`r(where)'"
    local mb`k' = r(nm)
    foreach m of local fcd_mn {
      if substr("`m'", 1, 3) == "cfx" local ++ncfx`k'
    }
  }
  di "F11a`k' `CN`k'' rc=" `rb`k'' "/" `rbu`k'' " fcol=" `fb`k'' "/" `fbu`k'' " (want 1/0) fcskip=[`sb`k''] (want empty) cells=" `nb`k'' " matrices=" `mb`k'' " cfx=" `ncfx`k'' " worst=" `db`k'' " at [`wb`k''] (want <= 1e-10)"
  if `rb`k'' != 0 | `rbu`k'' != 0 | `fb`k'' != 1 | `fbu`k'' != 0 | "`sb`k''" != "" | missing(`db`k'') | `db`k'' > 1e-10 {
    di as error "F11a`k' FAIL: `CN`k'' rc `rb`k''/`rbu`k'' fcol `fb`k''/`fbu`k'' fcskip [`sb`k''] worst `db`k'' at [`wb`k''] - the dose bin is in the cell key, so the run must collapse, with e(wdid_fcskip) empty, and agree with nofastcollapse"
    local ++fails
  }
}
* the cfx legs must actually carry cfx matrices for all four estimands (safety(off)), or (b)
* compared nothing the bin changes
forval k = 8/9 {
  if `ncfx`k'' < 4 {
    di as error "F11a`k' FAIL: only `ncfx`k'' cfx matrices posted - the leg does not exercise the plot bins"
    local ++fails
  }
}

* ---- F11b: EVERY GATED CONTREAT READ SKIPS, WITH THE RECORD F4 ASSERTS. Each of the gated
* reads must run normally, report e(wdid_fcol)=0, and - because it then takes the SAME
* code path as nofastcollapse - reproduce it BIT-IDENTICALLY (mreldif exactly 0, as
* measured). Anything else means the gate leaked. TWO contreat tokens are gated:
* contreatpoly(>1) and the contreat variable inside controls(). lattice() and makecfxplots
* are eligible (the dose bin is in the cell key) and are asserted in F11a (7)-(9).
local BOPT1 att contreat(dose_vary) contreatcontrols(basic) contreatpoly(2) esprelength(2) espostlength(2)
local BOPT2 att att_it contreat(dose_vary) contreatcontrols(basic) controls(c.dose_vary#c.x1) cluster(person_id) esprelength(2) espostlength(2)
local BY1 y_cont_vary
local BY2 y_cont_vary
local BNM1 contreatpoly(2)
local BNM2 contreat-in-controls
forval k = 1/2 {
  * dropped first, so a run that posted nothing is a loud mreldif error rather than a
  * silent comparison of the previous iteration's matrices
  cap matrix drop b11b V11b M11b b11bu V11bu M11bu
  use "`CCD'", clear
  cap qui wooldid `BY`k'' cohort t ttre, `BOPT`k''
  local bq`k' = _rc
  local bf`k' = e(wdid_fcol)
  cap matrix b11b = e(b)
  cap matrix V11b = e(V)
  cap matrix M11b = e(wdidmainresults)
  use "`CCD'", clear
  cap qui wooldid `BY`k'' cohort t ttre, `BOPT`k'' nofastcollapse
  local bqu`k' = _rc
  cap matrix b11bu = e(b)
  cap matrix V11bu = e(V)
  cap matrix M11bu = e(wdidmainresults)
  local bd`k' = max(mreldif(b11b, b11bu), mreldif(V11b, V11bu), mreldif(M11b, M11bu))
  * every surviving leg is a gated read: it must skip the collapse (fcol 0) and therefore
  * take the same code path as nofastcollapse, reproducing it BIT-IDENTICALLY.
  local wantfcol`k' 0
  local wanttol`k' 0
  di "F11b`k' `BNM`k'' rc=" `bq`k'' "/" `bqu`k'' " fcol=" `bf`k'' " (want `wantfcol`k'') worst mreldif b/V/table=" `bd`k'' " (want <= `wanttol`k'')"
  if `bq`k'' != 0 | `bqu`k'' != 0 {
    di as error "F11b FAIL: read `BNM`k'' errored (rc `bq`k''/`bqu`k'')"
    local ++fails
  }
  if `bf`k'' != `wantfcol`k'' {
    di as error "F11b FAIL: read `BNM`k'' reports e(wdid_fcol)=`bf`k'' (want `wantfcol`k'')"
    local ++fails
  }
  if `bd`k'' > `wanttol`k'' {
    di as error "F11b FAIL: read `BNM`k'' differs from nofastcollapse by `bd`k'' (want <= `wanttol`k'')"
    local ++fails
  }
}

* ---- F11c: each of those two gated reads RECORDS its skip in e(wdid_fcskip), naming its own
* token. This is F4's contract on the continuous-treatment gate tokens: contreat() itself is
* not refused, only the reads above are gated, and each gated one runs on the full data and
* records why rather than erroring. safety(off) is carried and must not change the record.
local CW1 contreatpoly(>1)
local CW2 contreat-in-controls
forval k = 1/2 {
  use "`CCD'", clear
  cap noi wooldid `BY`k'' cohort t ttre, `BOPT`k'' safety(off)
  local cx`k' = _rc
  local cf`k' = e(wdid_fcol)
  local cs`k' "`e(wdid_fcskip)'"
}
di "F11c_rcs poly2=" `cx1' " ctl=" `cx2' " (want 0 x2)"
di "F11c_fcskip=[`cs1']/[`cs2'] (want [`CW1']/[`CW2'])"
forval k = 1/2 {
  if `cx`k'' != 0 {
    di as error "F11c FAIL: `BNM`k'' returned rc `cx`k'' (want 0)"
    local ++fails
  }
  if "`cs`k''" != "`CW`k''" {
    di as error "F11c FAIL: `BNM`k'' skipped the collapse with e(wdid_fcskip) [`cs`k''], want its own token [`CW`k'']"
    local ++fails
  }
}
use "`CCD'", clear
cap noi wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic)
local cx7 = _rc
local cf7 = e(wdid_fcol)
local cs7 "`e(wdid_fcskip)'"
di "F11c_plain rc=" `cx7' " (want 0) fcol=" `cf7' " (want 1) fcskip=[`cs7'] (want empty)"
if `cx7' != 0 | `cf7' != 1 | "`cs7'" != "" {
  di as error "F11c FAIL: plain contreat() rc `cx7' fcol `cf7' fcskip [`cs7'] - contreat() is eligible and must collapse with e(wdid_fcskip) empty"
  local ++fails
}

* ---- F11d: THE FLOAT-DOSE PROVISO THE WORKER'S FORM EXISTS FOR.
* (3) pins the recast to double: dta_cont's intensity is stored float, and a float store of
* the cell mean injects ~2.4e-8 relative into every dose-scaled read.
* (3) a float-stored dose
use "`DC'", clear
qui wooldid y i t ttre, att att_it contreat(intensity) contreatcontrols(basic)
local rd3 = _rc
local fd3 = e(wdid_fcol)
matrix b11d3 = e(b)
matrix V11d3 = e(V)
matrix M11d3 = e(wdidmainresults)
use "`DC'", clear
qui wooldid y i t ttre, att att_it contreat(intensity) contreatcontrols(basic) nofastcollapse
local rd3u = _rc
matrix b11d3u = e(b)
matrix V11d3u = e(V)
matrix M11d3u = e(wdidmainresults)
local dd3b = mreldif(b11d3, b11d3u)
local dd3v = mreldif(V11d3, V11d3u)
local dd3m = mreldif(M11d3, M11d3u)
di "F11d3_float_dose rc=" `rd3' "/" `rd3u' " fcol=" `fd3' " (want 1) mreldif b=" `dd3b' " V=" `dd3v' " table=" `dd3m'
if `rd3' != 0 | `rd3u' != 0 | `fd3' != 1 | `dd3b' > 1e-8 | `dd3v' > 1e-8 | `dd3m' > 1e-8 {
  di as error "F11d3 FAIL: float dose rc `rd3'/`rd3u' fcol `fd3' mreldif `dd3b'/`dd3v'/`dd3m' - without the recast to double a float dose injects ~2.4e-8"
  local ++fails
}

* ---- F12: THE TWO GUARDS ON TOP OF THE CONTINUOUS-TREATMENT COLLAPSE.
* F12a THE GATE. The contreat-in-controls token refuses the collapse when the treatment
* variable ALSO appears inside controls() or fe(): the dose derivative then varies inside a
* cell on a variable the collapse does not average. The gate tokenises those option strings,
* runs cap unab on each token and looks for the treatment variable in the expansion, falling
* back to the literal comparison when unab fails. woolcontrols() is not scanned: the dose may
* not be one of its controls (refused with r(198)), and a woolcontrols() run beside the dose
* collapses.
* F12b THE CELL MEAN IS MISSING-AWARE, PER VARIABLE. Each averaged variable carries its own
* weight sum, restricted to the rows where THAT variable is non-missing, rather than ONE shared
* weight sum dividing every averaged variable's sum(w*x). With
* a non-missing dose the two forms are the same number bit for bit, so this is a DEFENSIVE
* guard: it only matters if a missing value ever reaches the worker, where the shared form
* would divide a numerator taken over the non-missing rows by a weight total taken over all of
* them, and would silently rewrite an all-missing cell's dose to 0. A missing dose cannot
* reach the worker through wooldid - the caller zeroes the if-marker on any row with a missing
* contreat() value - so both halves are pinned: that the caller's guarantee holds, and then
* wooldid_fcol called DIRECTLY, which is the only way to exercise the guard itself.
local CCD "`REPO'/test/suite/data/continuous_control_dense.dta"

* ---- F12a.0: NON-VACUITY. F12a4 only tests the unabbreviation while dose_var is an
* ABBREVIATION of dose_vary and not a variable in its own right. If the fixture ever grows a
* literal dose_var, the leg would be testing the plain literal comparison instead.
use "`CCD'", clear
cap confirm variable dose_var, exact
local gaex = _rc
cap unab gaunab : dose_var
local gaunrc = _rc
di "F12a_0_abbrev exact_rc=" `gaex' " (want nonzero) unab_rc=" `gaunrc' " (want 0) expands_to=[`gaunab'] (want dose_vary)"
if `gaex' == 0 | `gaunrc' != 0 | "`gaunab'" != "dose_vary" {
  di as error "F12a.0 FAIL: dose_var is not a bare abbreviation of dose_vary here (exact rc `gaex', unab rc `gaunrc', expansion [`gaunab']) - F12a4 would not be exercising the unabbreviation at all"
  local ++fails
}

* ---- F12a: the four legs. Each is run three ways: the default (does the gate fire?),
* nofastcollapse (the reference), and the default once more, with safety(off) on the
* refusing legs (does e(wdid_fcskip) record the gate's token?).
* Legs 1/4 must refuse, and with the collapse off they take the SAME code path as
* nofastcollapse, so they must be bit-identical to it (measured exactly 0).
* Legs 2 and 3 must NOT fire - woolcontrols(x1) is not scanned and controls(c.x1#c.x2)
* never mentions the dose - so they collapse and agree to residue, and their e(wdid_fcskip)
* is empty. safety(off) rides on the two refusing legs to pin that it opens no escape.
local GA1 att contreat(dose_vary) contreatcontrols(basic) controls(c.dose_vary#c.x1)
local GA2 att contreat(dose_vary) contreatcontrols(basic) woolcontrols(x1)
local GA3 att contreat(dose_vary) contreatcontrols(basic) controls(c.x1#c.x2)
local GA4 att contreat(dose_vary) contreatcontrols(basic) controls(c.dose_var#c.x1)
local GAN1 controls-c.dose_vary#c.x1
local GAN2 woolcontrols-x1-unscanned
local GAN3 controls-c.x1#c.x2-unrelated
local GAN4 controls-c.dose_var#c.x1-ABBREV
local GAF1 0
local GAF2 1
local GAF3 1
local GAF4 0
* GAX: what e(wdid_fcskip) must hold on the third run - the gate's token on the refusing
* legs, and nothing on legs 2 and 3 (their terms do not reach the dose derivative, so the
* collapse engages)
local GAX1 contreat-in-controls
local GAX2
local GAX3
local GAX4 contreat-in-controls
local GAS1 safety(off)
local GAS2
local GAS3
local GAS4 safety(off)
local GAD1 0
local GAD2 1e-8
local GAD3 1e-8
local GAD4 0
local GAR1 the gate is off, so both arms are the same code path and must be bit-identical
local GAR2 the collapse engages here and must agree with the full data to residue
local GAR3 the collapse engages here and must agree with the full data to residue
local GAR4 the gate is off, so both arms are the same code path and must be bit-identical
forval k = 1/4 {
  * dropped first, so a run that posted nothing is a loud mreldif error rather than a
  * silent comparison of the previous iteration's matrices
  cap matrix drop b12a V12a M12a b12au V12au M12au
  use "`CCD'", clear
  cap qui wooldid y_cont_vary cohort t ttre, `GA`k''
  local gr`k' = _rc
  local gf`k' = e(wdid_fcol)
  cap matrix b12a = e(b)
  cap matrix V12a = e(V)
  cap matrix M12a = e(wdidmainresults)
  use "`CCD'", clear
  cap qui wooldid y_cont_vary cohort t ttre, `GA`k'' nofastcollapse
  local gru`k' = _rc
  cap matrix b12au = e(b)
  cap matrix V12au = e(V)
  cap matrix M12au = e(wdidmainresults)
  local gd`k' = max(mreldif(b12a, b12au), mreldif(V12a, V12au), mreldif(M12a, M12au))
  use "`CCD'", clear
  cap noi wooldid y_cont_vary cohort t ttre, `GA`k'' `GAS`k''
  local gy`k' = _rc
  local gx`k' "`e(wdid_fcskip)'"
  di "F12a`k' `GAN`k'' rc=" `gr`k'' "/" `gru`k'' "/" `gy`k'' " fcol=" `gf`k'' " (want `GAF`k'') worst mreldif b/V/table=" `gd`k'' " (want <= `GAD`k'') fcskip=[`gx`k''] (want [`GAX`k''])"
  if `gr`k'' != 0 | `gru`k'' != 0 {
    di as error "F12a FAIL: `GAN`k'' errored (rc `gr`k''/`gru`k'') - a gated read must run normally on the full data, never start erroring"
    local ++fails
  }
  if `gf`k'' != `GAF`k'' {
    di as error "F12a FAIL: `GAN`k'' reports e(wdid_fcol)=`gf`k'', want `GAF`k'' - the contreat-in-controls gate must see through the abbreviation and must not fire on an unrelated term"
    local ++fails
  }
  if `gd`k'' > `GAD`k'' {
    di as error "F12a FAIL: `GAN`k'' differs from nofastcollapse by `gd`k'' (want <= `GAD`k'') - `GAR`k''"
    local ++fails
  }
  if `gy`k'' != 0 | "`gx`k''" != "`GAX`k''" {
    di as error "F12a FAIL: `GAN`k'' rc `gy`k'' e(wdid_fcskip) [`gx`k''], want rc 0 and [`GAX`k''] (safety(off) must not change what the gate records)"
    local ++fails
  }
}

* ---- F12a5: the dose inside woolcontrols() is refused, r(198) with the exact text, named in
* full and through the abbreviation dose_var (pinned by F12a.0), under the default and noabsorb
local GRN "Error: the continuous treatment variable dose_vary cannot also be specified in woolcontrols()."
* a line wide enough that the message is not wrapped in the log
local gls = c(linesize)
set linesize 255
foreach gwc in "dose_vary x1" "x1 dose_var, noabsorb" {
  use "`CCD'", clear
  cap erase fcol_f12a5.txt
  qui log using fcol_f12a5.txt, text replace name(fc)
  cap noi wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic) woolcontrols(`gwc')
  local gr5 = _rc
  qui log close fc
  local lg = fileread("fcol_f12a5.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local n5 = (strlen(`"`lg'"') - strlen(subinstr(`"`lg'"', "`GRN'", "", .))) / strlen("`GRN'")
  cap erase fcol_f12a5.txt
  di "F12a5 woolcontrols(`gwc') rc=`gr5' (want 198) message=`n5' (want 1)"
  if `gr5' != 198 | `n5' != 1 {
    di as error "F12a5 FAIL: woolcontrols(`gwc') beside contreat(dose_vary) must be refused with r(198) and the message"
    local ++fails
  }
}
set linesize `gls'

* ---- F12b1: THE CALLER'S GUARANTEE. wooldid zeroes the if-marker on any row whose contreat()
* value is missing, so no missing dose can reach the worker. Blank the dose on every 7th row
* and check that every one of those rows leaves e(sample) - under the default (collapsed) path
* and under nofastcollapse alike. Measured: 1728 rows, 246 blanked, e(N) falling
* 1728 -> 1482 in both arms with no missing-dose row left in e(sample).
use "`CCD'", clear
qui count
local gbn = r(N)
qui wooldid y_cont_vary cohort t ttre, att contreat(dose_vary) contreatcontrols(basic)
local gbbase = e(N)
di "F12b1_baseline rows=" `gbn' " e(N)=" `gbbase' " (want equal)"
if `gbbase' != `gbn' {
  di as error "F12b1 FAIL: the unblanked run keeps `gbbase' of `gbn' rows - the e(N) delta below no longer isolates the missing-dose drop"
  local ++fails
}
local GBW att contreat(dose_vary) contreatcontrols(basic)
local GBN1 default
local GBN2 nofastcollapse
local GBF1 1
local GBF2 0
local GBO1
local GBO2 nofastcollapse
forval k = 1/2 {
  use "`CCD'", clear
  qui replace dose_vary = . if mod(_n,7) == 0
  qui count if missing(dose_vary)
  local gbm`k' = r(N)
  cap qui wooldid y_cont_vary cohort t ttre, `GBW' `GBO`k''
  local gbr`k' = _rc
  local gbf`k' = e(wdid_fcol)
  local gbN`k' = e(N)
  qui count if e(sample)
  local gbes`k' = r(N)
  qui count if e(sample) & missing(dose_vary)
  local gbbad`k' = r(N)
  local gbwant`k' = `gbn' - `gbm`k''
  di "F12b1_`GBN`k'' rc=" `gbr`k'' " fcol=" `gbf`k'' " (want `GBF`k'') blanked=" `gbm`k'' " e(N)=" `gbN`k'' " esample_rows=" `gbes`k'' " (want `gbwant`k'') esample_and_missing_dose=" `gbbad`k'' " (want 0)"
  if `gbm`k'' <= 0 {
    di as error "F12b1 FAIL: the blanking fixture blanked `gbm`k'' rows - with nothing blanked the caller's guarantee is not exercised"
    local ++fails
  }
  if `gbr`k'' != 0 | `gbf`k'' != `GBF`k'' {
    di as error "F12b1 FAIL: `GBN`k'' arm rc `gbr`k'' fcol `gbf`k'' (want 0 / `GBF`k'') - a blanked dose must not change whether the run completes or collapses"
    local ++fails
  }
  if `gbN`k'' != `gbwant`k'' | `gbes`k'' != `gbwant`k'' | `gbbad`k'' != 0 {
    di as error "F12b1 FAIL: `GBN`k'' arm e(N) `gbN`k'' / e(sample) rows `gbes`k'' (want `gbwant`k'') with `gbbad`k'' missing-dose rows still in e(sample) - the caller must zero the if-marker on every one of them, or a missing dose reaches wooldid_fcol"
    local ++fails
  }
}

* ---- F12b2: THE WORKER, CALLED DIRECTLY. The only way to exercise a guard the caller makes
* unreachable. Thirteen rows, three cells of the key, one out-of-sample row (marker 0, weight
* 1000, dose 9999) that must never enter anything:
*   cell 1  weights 1 2 3 4, doses 10 20 30 40      -> weighted mean 30
*   cell 2  weights 1 2 3 4, doses 10 20 . .        -> weighted mean over the rows that HAVE
*                                                      a value, (10 + 40)/3 = 50/3 = 16.667
*   cell 3  weights 1 2 3 4, doses . . . .          -> stays MISSING
* A shared weight sum in place of the guard would give 50/10 = 5 for cell 2 and rewrite cell
* 3 to 0/10 = 0 (measured without the guard). The doses are read into
* scalars rather than macros so the comparison is at full precision, as F11a2 does for the
* joint p-values. Cell weight sums are 10 each, which also pins that the out-of-sample row's
* weight of 1000 never entered.
clear
set obs 13
gen byte __es = (_n > 1)
gen long __k = cond(_n<=5, 1, cond(_n<=9, 2, 3))
gen double __w = cond(_n==1, 1000, mod(_n-2, 4) + 1)
gen double __d = .
qui replace __d = 9999 in 1
qui replace __d = 10*(_n-1) if inrange(_n,2,5)
qui replace __d = 10 in 6
qui replace __d = 20 in 7
tempfile F12FIX
qui save "`F12FIX'"

* (i) the weighted path
use "`F12FIX'", clear
cap wooldid_fcol __es , key(__k) wvars(__w) contreat(__d)
local ubr = _rc
local ubn = r(ncell)
local ubN = _N
scalar f12wd1 = __d[1]
scalar f12wd2 = __d[2]
scalar f12wd3 = __d[3]
scalar f12ww1 = __w[1]
scalar f12ww2 = __w[2]
scalar f12ww3 = __w[3]
local ubd2 = reldif(f12wd2, 50/3)
di "F12b2_weighted rc=" `ubr' " ncell=" `ubn' " N=" `ubN' " (want 0/3/3)"
di "F12b2_weighted dose nomissing=" %20.15g f12wd1 " (want 30)  partmissing=" %20.15g f12wd2 " (want 50/3, reldif " `ubd2' "; a shared weight sum gives 5)  allmissing=" f12wd3 " (want missing; a shared weight sum gives 0)"
di "F12b2_weighted cell weight sums=" f12ww1 "/" f12ww2 "/" f12ww3 " (want 10 each)"
if `ubr' != 0 | `ubn' != 3 | `ubN' != 3 {
  di as error "F12b2 FAIL: the weighted wooldid_fcol call returned rc `ubr' ncell `ubn' N `ubN' - it must leave exactly one row per cell"
  local ++fails
}
if f12wd1 != 30 {
  di as error "F12b2 FAIL: the no-missing cell's dose came back " f12wd1 ", want the weighted mean 30"
  local ++fails
}
if `ubd2' > 1e-15 {
  di as error "F12b2 FAIL: the part-missing cell's dose came back " f12wd2 " (reldif `ubd2' from 50/3) - it must be the weighted mean over the rows that HAVE a value; a weight sum taken over the whole cell gives 50/10 = 5"
  local ++fails
}
if f12wd3 < . {
  di as error "F12b2 FAIL: the all-missing cell's dose came back " f12wd3 ", want missing - a weight sum taken over the whole cell divides a zero numerator by a positive total and silently rewrites the dose to 0"
  local ++fails
}
if f12ww1 != 10 | f12ww2 != 10 | f12ww3 != 10 {
  di as error "F12b2 FAIL: cell weight sums " f12ww1 "/" f12ww2 "/" f12ww3 ", want 10 each (cell 1's 10 is also what pins that the out-of-sample row's weight of 1000 stayed out)"
  local ++fails
}

* (ii) the no-weight-variable path: with no weight variable each non-missing row counts 1, so
* the same three cells must give the PLAIN mean over the rows that have a value.
use "`F12FIX'", clear
cap wooldid_fcol __es , key(__k) wvars() contreat(__d)
local unr = _rc
local unn = r(ncell)
local unN = _N
scalar f12ud1 = __d[1]
scalar f12ud2 = __d[2]
scalar f12ud3 = __d[3]
di "F12b2_noweight rc=" `unr' " ncell=" `unn' " N=" `unN' " (want 0/3/3) dose nomissing=" f12ud1 " (want 25) partmissing=" f12ud2 " (want 15) allmissing=" f12ud3 " (want missing)"
if `unr' != 0 | `unn' != 3 | `unN' != 3 {
  di as error "F12b2 FAIL: the wvars()-empty wooldid_fcol call returned rc `unr' ncell `unn' N `unN' - it must leave exactly one row per cell"
  local ++fails
}
if f12ud1 != 25 | f12ud2 != 15 | f12ud3 < . {
  di as error "F12b2 FAIL: the wvars()-empty path gave doses " f12ud1 "/" f12ud2 "/" f12ud3 ", want the plain mean over the non-missing rows: 25 / 15 / missing"
  local ++fails
}

* ---- F13: e(wdid_fcncell) is the realised cell count - positive and
* below the row count on aggregating data, MISSING when the collapse did not run (the
* off-switch, or a silent skip) - and e(wdid_fcskip) names the skip reason(s)
use "`ADMIN'", clear
local n13 = _N
qui wooldid y cohid year ttre, att
local nc13 = e(wdid_fcncell)
local fs13 "`e(wdid_fcskip)'"
use "`ADMIN'", clear
qui wooldid y cohid year ttre, att nofastcollapse
local nc13s = e(wdid_fcncell)
di "F13 fcncell default=`nc13' slow=`nc13s' (rows `n13') fcskip default=[`fs13']"
if `nc13' >= . | `nc13' < 1 | `nc13' >= `n13' | `nc13s' < . | "`fs13'" != "" {
  di as error "F13 FAIL: e(wdid_fcncell)/e(wdid_fcskip) do not record the collapse outcome"
  local ++fails
}

* ---- F14: the verbose collapse-decision line names nofastcollapse as
* the reason
use "`ADMIN'", clear
qui log using fcol_f14.txt, text replace name(fc)
cap noi wooldid y cohid year ttre, att nofastcollapse verbose
local rc14a = _rc
qui log close fc
local lg = fileread("fcol_f14.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local ok14a = strpos(`"`lg'"', "on the full data (nofastcollapse).") > 0
cap erase fcol_f14.txt
di "F14 rc=`rc14a' alone=`ok14a'"
if `rc14a' != 0 | !`ok14a' {
  di as error "F14 FAIL: the verbose collapse line does not name nofastcollapse as the reason"
  local ++fails
}

* ---- F15: impvalues collapses. With the cluster variable in the cell
* key the per-cluster reads are exact: (a) a cluster that differs from i and splits cells -
* i coded cohort-by-region on treated rows with every never-treated unit pooled under one
* code, and cluster(region). The treated levels of i nest in the cluster, so the IM screen
* passes, while the never-treated pool spans the four regions, so the key change splits its
* cells (240 cells against 195 (i, year) pairs) - and (b) a cluster NESTING i (cohid itself,
* 60 cells) both agree with nofastcollapse on b, V and the main table at 1e-12; the
* collapse engages (e(wdid_fcol) = 1) and e(wdid_fcskip) is empty.
*
* (c) A cluster CROSSED with i - state x cohid on this panel, 3 treated cohort levels across
* 48 states, whose 48 per-cluster reads are re-weightings of 3 cohorts' coefficients - is
* refused r(459) by the IM screen under every safety() setting, collapsed or not, so the
* crossed geometry is pinned as a refusal with safety(off) given.
use "`ADMIN'", clear
gen cohreg = cond(ttre == ., 1, (ttre - 2000)*10 + region)
qui wooldid y cohreg year ttre, att cluster(region) impvalues
matrix bF15a = e(b)
matrix VF15a = e(V)
matrix MF15a = e(wdidmainresults)
local fc15a = e(wdid_fcol)
local nc15a = e(wdid_fcncell)
local srs `c(sortrngstate)'
qui egen long __f15it = group(cohreg year)
set sortrngstate `srs'
qui sum __f15it
local np15a = r(max)
use "`ADMIN'", clear
gen cohreg = cond(ttre == ., 1, (ttre - 2000)*10 + region)
qui wooldid y cohreg year ttre, att cluster(region) impvalues nofastcollapse
local d15a = max(mreldif(bF15a, e(b)), mreldif(VF15a, e(V)), mreldif(MF15a, e(wdidmainresults)))
use "`ADMIN'", clear
qui wooldid y cohid year ttre, att cluster(cohid) impvalues
matrix bF15b = e(b)
matrix VF15b = e(V)
matrix MF15b = e(wdidmainresults)
local fc15b = e(wdid_fcol)
local nc15b = e(wdid_fcncell)
use "`ADMIN'", clear
qui wooldid y cohid year ttre, att cluster(cohid) impvalues nofastcollapse
local d15b = max(mreldif(bF15b, e(b)), mreldif(VF15b, e(V)), mreldif(MF15b, e(wdidmainresults)))
use "`ADMIN'", clear
gen cohreg = cond(ttre == ., 1, (ttre - 2000)*10 + region)
cap noi wooldid y cohreg year ttre, att cluster(region) impvalues
local rc15c = _rc
local sk15 "`e(wdid_fcskip)'"
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) impvalues safety(off)
local rx15a = _rc
use "`ADMIN'", clear
cap qui wooldid y cohid year ttre, att cluster(state) impvalues nofastcollapse safety(off)
local rx15b = _rc
di "F15 pooled: fcol=`fc15a' cells=`nc15a' (i,year)=`np15a' mreldif=`d15a' | nesting: fcol=`fc15b' cells=`nc15b' mreldif=`d15b' | rc=`rc15c' fcskip=[`sk15'] (want empty) | crossed safety(off) rc=`rx15a'/`rx15b' (want 459)"
if `fc15a' != 1 | `fc15b' != 1 | `d15a' > 1e-12 | `d15b' > 1e-12 | `nc15a' <= `np15a' | `rc15c' != 0 | "`sk15'" != "" {
  di as error "F15 FAIL: impvalues under the collapse is not exact, did not engage, or left e(wdid_fcskip) non-empty"
  local ++fails
}
if `rx15a' != 459 | `rx15b' != 459 {
  di as error "F15c FAIL: impvalues with a cluster crossing i ran under safety(off) (rc `rx15a'/`rx15b', want 459)"
  local ++fails
}


* ---- F16: cfxlattice() without makecfxplots is ignored, as
* announced, and does not decide the collapse, so that run collapses with e(wdid_fcskip)
* empty, on the run and on its repeat. The real bin-readers (makecfxplots with cfxlattice(),
* a user lattice() variable) put their bin in the cell key, so they too collapse with
* e(wdid_fcskip) empty
use "`REPO'/test/data/dta_cont.dta", clear
gen zbin = mod(i, 3)
tempfile f16
save `f16'
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) att esprelength(1) espostlength(1) cfxlattice(zbin)
local f16rc = _rc
local f16col = e(wdid_fcol)
local f16skip `e(wdid_fcskip)'
use `f16', clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) att esprelength(1) espostlength(1) cfxlattice(zbin)
local f16rcb = _rc
local f16skipb "`e(wdid_fcskip)'"
use `f16', clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) att esprelength(1) espostlength(1) makecfxplots cfxlattice(zbin)
local f16rcc = _rc
local f16colc = e(wdid_fcol)
local f16skipc "`e(wdid_fcskip)'"
use `f16', clear
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) att esprelength(1) espostlength(1) lattice(zbin)
local f16rcd = _rc
local f16cold = e(wdid_fcol)
local f16skipd "`e(wdid_fcskip)'"
di "F16 cfxlattice alone: rc=`f16rc' fcol=`f16col' fcskip=[`f16skip'] repeat fcskip=[`f16skipb'] | makecfxplots+cfxlattice rc=`f16rcc' fcol=`f16colc' fcskip=[`f16skipc'] | lattice rc=`f16rcd' fcol=`f16cold' fcskip=[`f16skipd'] (want fcol 1, fcskip empty each)"
if `f16rc' != 0 | `f16col' != 1 | "`f16skip'" != "" | `f16rcb' != 0 | "`f16skipb'" != "" | `f16rcc' != 0 | `f16colc' != 1 | "`f16skipc'" != "" | `f16rcd' != 0 | `f16cold' != 1 | "`f16skipd'" != "" {
  di as error "F16 FAIL: cfxlattice() alone must not decide the collapse, and the real bin-readers must collapse with their bin in the cell key, with e(wdid_fcskip) empty"
  local ++fails
}

* ---- F13: the one-realized-subgroup level margins take the collapse screen ----
* the dominant risk here is a SPURIOUS fire on a healthy run, so all three legs assert
* the guard stayed empty and the numbers did not move against nofastcollapse

* F13a the screen stays inert on the dedicated one-subgroup level margins, no missing subgroup values
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sg1 = 7
qui wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg1)
local rc13a = _rc
local fcol13a = e(wdid_fcol)
local g13a = "`e(wdid_fcguard)'"
matrix F13AD = e(wdidsgresults_7)
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sg1 = 7
qui wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sg1) nofastcollapse
local rc13as = _rc
local g13as = "`e(wdid_fcguard)'"
matrix F13AS = e(wdidsgresults_7)
local d13a = mreldif(F13AD, F13AS)
if `rc13a' != 0 | `rc13as' != 0 | `fcol13a' != 1 | "`g13a'" != "" | "`g13as'" != "" | `d13a' >= 1e-8 {
  di as error "F13a FAIL: rc `rc13a'/`rc13as' fcol `fcol13a' guard [`g13a']/[`g13as'] mreldif `d13a'"
  local ++fails
}

* F13b the same calls on the exposure shape: one realized subgroup, treated rows with a
* missing subgroup value, so the level margin is a strict subset of the main ATT
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sgm1 = 1
qui replace sgm1 = . if mod(i,5) == 0
qui wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sgm1)
local rc13b = _rc
local nsg13b = wordcount("`e(wdid_sglist)'")
local g13b = "`e(wdid_fcguard)'"
matrix F13BD = e(wdidsgresults_1)
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sgm1 = 1
qui replace sgm1 = . if mod(i,5) == 0
qui wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) subgroups(sgm1) nofastcollapse
local rc13bs = _rc
local g13bs = "`e(wdid_fcguard)'"
matrix F13BS = e(wdidsgresults_1)
local d13b = 0
if `rc13b' == 0 & `rc13bs' == 0 {
  forval cc = 1/4 {
    matrix F13BDC = F13BD[1..., `cc']
    matrix F13BSC = F13BS[1..., `cc']
    local dd = mreldif(F13BDC, F13BSC)
    if `dd' > `d13b' local d13b = `dd'
  }
}
if `rc13b' != 0 | `rc13bs' != 0 | `nsg13b' != 1 | "`g13b'" != "" | "`g13bs'" != "" | `d13b' >= 1e-8 {
  di as error "F13b FAIL: rc `rc13b'/`rc13bs' sglist n=`nsg13b' guard [`g13b']/[`g13bs'] max col mreldif `d13b'"
  local ++fails
}

* F13c the pre-period fallback after a deferred multi-subgroup pwcompare
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sg2 = 1
qui replace sg2 = 2 if mod(i,7) == 0
qui drop if sg2 == 2 & t < ttre - 1 & ttre != .
qui wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(2) esfixedbaseperiod esrelativeto(-1) subgroups(sg2)
local rc13c = _rc
local nsg13c = wordcount("`e(wdid_sglist)'")
local g13c = "`e(wdid_fcguard)'"
matrix F13C1 = e(wdidsgresults_1)
matrix F13C2 = e(wdidsgresults_2)
use "`REPO'/test/data/dta_binary.dta", clear
qui gen sg2 = 1
qui replace sg2 = 2 if mod(i,7) == 0
qui drop if sg2 == 2 & t < ttre - 1 & ttre != .
qui wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(2) esfixedbaseperiod esrelativeto(-1) subgroups(sg2) nofastcollapse
local rc13cs = _rc
local g13cs = "`e(wdid_fcguard)'"
matrix F13C1S = e(wdidsgresults_1)
matrix F13C2S = e(wdidsgresults_2)
local d13c1 = mreldif(F13C1, F13C1S)
local d13c2 = mreldif(F13C2, F13C2S)
di "F13: a rc=`rc13a'/`rc13as' fcol=`fcol13a' d=`d13a' | b rc=`rc13b'/`rc13bs' nsg=`nsg13b' d=`d13b' | c rc=`rc13c'/`rc13cs' nsg=`nsg13c' d=`d13c1'/`d13c2' guards [`g13a'][`g13b'][`g13c']"
if `rc13c' != 0 | `rc13cs' != 0 | `nsg13c' != 2 | "`g13c'" != "" | "`g13cs'" != "" | `d13c1' >= 1e-8 | `d13c2' >= 1e-8 {
  di as error "F13c FAIL: rc `rc13c'/`rc13cs' sglist n=`nsg13c' guard [`g13c']/[`g13cs'] mreldif `d13c1'/`d13c2'"
  local ++fails
}

* ---- F18: FOUR ELIGIBLE READS NO OTHER LEG COVERS, on
* purpose-built messy data: 24 cohorts with admin-style
* codes, two of them three units deep, 8 states, 12 periods, 15% of rows dropped at random and
* two periods dropped for two cohorts, a binary subgroup and positive weights (cwm is drawn
* and used by no leg; it keeps the later draws of the fixture as they are).
* (1) aweights + all four estimands + an event study + histogramcohorteffects;
* (2) a user if() + oostreatedcontrols() + controls() under the default (robust) variance;
* (3) contreat() + impvalues (safety(off), clustered at the cohort);
* (4) fastnose + subgroups() under aweights.
* Each must collapse (e(wdid_fcol) 1 against nofastcollapse's 0) and agree with nofastcollapse
* on every posted e() matrix and scalar at 1e-10, both runs posting the same names, as F11a
* does; e(wdid_fcncell) is the collapse's own record and is left out. Measured: every
* difference is at or below 1e-10 bar that record and the command line.
preserve
clear
set seed 20260922
set sortseed 20260922
qui set obs 24
gen double cohort = 100003 + 7*_n
gen state = ceil(_n/3)
gen onset = .
qui replace onset = 2004 if inrange(_n,1,4)
qui replace onset = 2006 if inrange(_n,5,9)
qui replace onset = 2008 if inrange(_n,10,14)
qui replace onset = 2010 if inrange(_n,15,19)
gen nunits = 25
qui replace nunits = 3 if inlist(_n, 4, 14)
qui expand nunits
bys cohort: gen double unit = cohort*100 + _n
gen dose = runiform(0.2, 3)
gen byte sg = runiform() < 0.45
gen ufe = rnormal()
gen w = exp(rnormal(0,0.5))
gen cwm = runiform(0.5,1.5)
qui expand 12
bys unit: gen t = 2000 + _n
gen ttre = onset
gen x1 = rnormal()
gen x2 = runiform()
gen rel = t - ttre
gen byte post = rel >= 0 & ttre < .
gen eff = cond(post==1, 0.8 + 0.1*rel + 0.3*sg + 0.4*dose, 0)
gen y = ufe + 0.05*(t-2000) + eff + 0.5*x1 + rnormal()
gen ycount = rpoisson(exp(0.2 + 0.15*ufe + 0.02*(t-2000) + 0.3*post*(1+0.2*dose) + 0.1*x1))
qui drop if runiform() < 0.15
qui drop if inlist(t, 2003, 2009) & inlist(cohort, 100017, 100080)
gen clus = state
gen double cohsg = cohort*10 + sg
drop nunits onset rel eff ufe post
sort unit t
tempfile F18M
qui save "`F18M'"
restore
local F18V1 y cohort t ttre [aw=w]
local F18C1 att att_it att_i att_itime cluster(clus) esprelength(3) espostlength(3) histogramcohorteffects
local F18N1 aw+four estimands+histogramcohorteffects
local F18V2 y cohort t ttre if x1 > -1.5
local F18C2 att oostreatedcontrols(2) esprelength(2) espostlength(2) controls(x1 x2)
local F18N2 if()+oostreatedcontrols+controls
local F18V3 y cohort t ttre
local F18C3 att contreat(dose) contreatcontrols(basic) impvalues cluster(cohort) safety(off)
local F18N3 contreat+impvalues
local F18V4 y cohsg t ttre [aw=w]
local F18C4 att att_it esprelength(2) espostlength(2) cluster(clus) fastnose subgroups(sg)
local F18N4 fastnose+subgroups
forval k = 1/4 {
  cap matrix drop fcdm* fcum*
  cap scalar drop fcds* fcus*
  local fcd_mn
  local fcu_mn
  local fcd_sn
  local fcu_sn
  use "`F18M'", clear
  cap noi wooldid `F18V`k'', `F18C`k''
  local rd18 = _rc
  local fd18 = e(wdid_fcol)
  local sd18 "`e(wdid_fcskip)'"
  if `rd18' == 0 fc_esnap fcd
  use "`F18M'", clear
  cap qui wooldid `F18V`k'', `F18C`k'' nofastcollapse
  local ru18 = _rc
  local fu18 = e(wdid_fcol)
  if `ru18' == 0 fc_esnap fcu
  local d18 = .
  local w18 "a run failed"
  local m18 = 0
  if `rd18' == 0 & `ru18' == 0 {
    fc_ecmp , a(fcd) b(fcu) amn(`fcd_mn') bmn(`fcu_mn') asn(`fcd_sn') bsn(`fcu_sn')
    local d18 = r(worst)
    local w18 "`r(where)'"
    local m18 = r(nm)
  }
  di "F18_`k' `F18N`k'' rc=`rd18'/`ru18' fcol=`fd18'/`fu18' (want 1/0) fcskip=[`sd18'] matrices=`m18' worst=`d18' at [`w18'] (want <= 1e-10)"
  if `rd18' != 0 | `ru18' != 0 | `fd18' != 1 | `fu18' != 0 | "`sd18'" != "" | `m18' == 0 | missing(`d18') | `d18' > 1e-10 {
    di as error "F18 FAIL: `F18N`k'' must collapse and agree with nofastcollapse on every e() matrix and scalar (worst `d18' at [`w18'])"
    local ++fails
  }
}
cap matrix drop fcdm* fcum*
cap scalar drop fcds* fcus*

if `fails' == 0 di as result "FASTCOLLAPSE_ALL_PASS"
else di as error "FASTCOLLAPSE_FAILS=`fails'"

* test_refmargin.do - the event-study REFERENCE CELL must carry a structurally zero
* margin. Hunts for a non-zero reference-cell margin with EXTERNAL detectors (the suite
* cannot see the margin itself) across binary/continuous treatment, weights, poisson,
* subgroups, esfixedbaseperiod, lattice types, randinf()/bootstrap() and one pathological
* shape.
* Run from test/:  "<stata>" -e do test_refmargin.do   -> expect REFMARGIN_ALL_PASS
*
* THE TWO MECHANISMS the detectors target: (1) lattice() + contreatcontrols(basic) skipping
* the baseline dose control on the default reghdfe path, so that every ame-family row carries
* the baseline dose slope; (2) woolcontrols() giving the pooled reference cell its own
* slope column (i.targetflag instead of 1.targetflag), exactly collinear with i.t#c.x plus
* the treated-cell slopes, so that the reported horizons are solver- and order-dependent and
* the reference-cell margin is non-zero wherever the covariate varies within cohort over
* time, under weights, or on an unbalanced panel.
*
* DETECTORS
* (b) ES-PLOT REFERENCE PIN. After makeplots saveplots(refm_es, replace), the saved
*     <name>_ES.dta row with rownamesvar=="reference" has estimate==0 and lb==ub==0.
*     PIN ONLY: wooldid_esplots plants that 0 unconditionally, so (b) cannot detect either
*     defect; it is NOT counted toward non-vacuity.
* (c) is not run: wooldid has no plain-regress run to compare the default run with. The
*     uncond and twin() arguments of the cases are parsed and ignored, and c_eval stays 0.
* (d) DGP-TRUTH CHECKS on fixtures where the defect produces grossly
*     wrong printed rows, usable on the analytic path and under bootstrap()/randinf():
*     dta_cont's construction rebuilt inline at 40 draws per unit-period (mkcontd: dta_cont
*     itself holds lattice pieces with a single dose, which the lattice screen refuses),
*     lattice(all 3)/(all 2) + basic (true pre ame 0, DGP base slope 2): every ES_ame pre
*     row and pretreatment:ame within [-0.3, 0.3] (the lattice defect prints ~2.0); the
*     trending-covariate binary fixture built inline
*     (true pre-effects 0, true ATT 1.0-1.5): every ES_att pre row and pretreatment:att
*     within [-0.5, 0.5] and 0.5 < main:att < 2.5 (mechanism (2), measured with i at the unit,
*     printed pre -2.96/-2.10/-0.81, att 3.92).
* (f) NOISE-FREE TRUTH on the unit-level woolcontrols(, noabsorb) cases (B1, B3, B4, B6-B8):
*     the case's command is run again with the outcome replaced by the noise-free outcome of
*     the dta_s_covars DGP (refm_mknf: test/suite/mkdata_suite.do's y without its x2 term and
*     its noise term, so unit and period effects, a common x1 slope and the effects 1.5 at onset
*     5 and 1.0 at onset 9); main:att must equal the true effect averaged over the treated rows
*     of e(sample), weighted as the command is, and pretreatment:att and every ES_att pre row
*     must be 0 (1e-8). Some treated units keep a single untreated row with x1 observed, so
*     their x1 slopes are not identified from the data: the noisy att rests on how they are
*     normalized, and the truth on the noise-free outcome, where every unit has the same slope,
*     is the check.
* (e) REPLICATION ENGINES. An inline NO-EFFECT continuous panel (mkperm0: 30 units x 8
*     periods x 30 obs per unit-period, onsets 4/never, dose ~ U(0,1) for every unit,
*     y = 2 dose + unit FE + period FE + N(0, .02), no treatment effect) under lattice(all 2)
*     + basic, cluster(i), randinf(shuffle) reps(20): rc 0 AND e(ri_offcentre) EMPTY.
*     The guard (wooldid_ritail) fires when the central 95% band of the raw randomization
*     draws excludes 0: with the lattice defect every ame draw sits at the baseline dose
*     slope (~2) under any reassignment, so the guard fires; without it the draws are
*     mean-zero. Plus (d) rows on the observed run: ES_ame pre1/pre2, pretreatment:ame
*     AND main:ame within [-0.3, 0.3] (true 0; ~2 with the defect). dta_cont is NOT used
*     here: its DGP carries treated*intensity (a true effect of 1 x dose on top of the base
*     slope 2), so the sharp null is false under reassigned onsets and the ame randomization
*     distribution is legitimately off-centre even without either defect (the guard flags
*     ES_ame_pre1 on it). mkcontd stays under bootstrap(standard) reps(10): rc 0, finite
*     summaries, (d). The same two engines on the gen2 fixture with woolcontrols(x), i the
*     onset cohort: rc 0, finite summaries, (d).
* CASES: B1 (binary woolcontrols(, noabsorb) on dta_s_covars, unit-level i, the default robust
* variance, with the (b) pin), B2-B8 (the same fixture: cohort-level i with fe(i) and
* cluster(i), aweights, pweights, poisson with fe(i), subgroups, esrelativeto(-2), att_it; the
* unit-level cases carry noabsorb: on this fixture the default's absorbed slopes take a treated
* cell's dummy and stop the run r(322) (measured), which noabsorb avoids, as the help says;
* B2-B5 read return codes only; B1, B3, B4 and B6-B8 also run (f)),
* L1 (continuous lattice(baseTreated 2) + basic on continuous_control_dense, with the ame
* (b) pin), L2-L10 (the same fixture: lattice(all 3), byCohort, a custom lattice, aweights,
* pweights, subgroups, esrelativeto(-2), poisson, contreatpoly(2)); B2-B8 and L2-L10 carry
* the rc contract only (rc 0): no detector of either mechanism is evaluated on them, so detection
* rests on (d) and (e). D1-D2 (the truth fixtures), E1-E4
* (randinf/bootstrap), P1 (pathological shape: dta_path_nopre with a constructed
* time-varying covariate under woolcontrols(): rc 0, OR an informative
* error rc in {198, 322, 459, 2001}).
* DESIGN NOTES: randinf() requires cluster() (wooldid_rictl
* refuses a run without it), so E1/E3 use cluster(i); the (e)
* randinf case runs on the inline no-effect fixture instead of dta_cont (see (e)).
* NON-VACUITY: live evaluations of (d) and of (f) are counted and the suite fails if either
* evaluated zero times.
* MEASURED (one processor, other runs alongside): passes in 663 s; 25 cases; live evaluations (d)
* 25 (D1, D2, E1-E4) and (f) 6 (B1, B3, B4, B6-B8; largest gap 4.4e-15); D1 pre
* ame -.0005/-.0005/-.0005; E1 e(ri_offcentre) empty, ame rows -.012/-.006/-.009/-.004.
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 20260905
set sortseed 20260905
do "../wooldidinstall/wooldid.ado"
local fails 0
local nc 0
local nd 0
local ncase 0
global REFM_NF 0

* ============================== Mata kernels ==============================
mata:
// name-matched comparison of two Stata matrices: byrow=1 compares column 1 across rows
// matched by "eq:name"; byrow=0 compares row 1 across columns matched the same way.
// reldif = |x-y|/(|y|+1). results in refm_cn (matched), refm_cbad (> tol), refm_cmax
void refm_cmp(string scalar A, string scalar B, real scalar byrow, real scalar tol)
{
  real matrix MA, MB
  string matrix sa, sb
  string colvector na, nb
  real scalar i, j, n, bad, mx, x, y, d
  MA = st_matrix(A)
  MB = st_matrix(B)
  n = 0
  bad = 0
  mx = 0
  if (rows(MA) == 0 | rows(MB) == 0) {
    st_numscalar("refm_cn", 0)
    st_numscalar("refm_cbad", 0)
    st_numscalar("refm_cmax", .)
    return
  }
  if (byrow) {
    sa = st_matrixrowstripe(A)
    sb = st_matrixrowstripe(B)
  }
  else {
    sa = st_matrixcolstripe(A)
    sb = st_matrixcolstripe(B)
  }
  na = sa[., 1] :+ ":" :+ sa[., 2]
  nb = sb[., 1] :+ ":" :+ sb[., 2]
  for (i = 1; i <= rows(na); i++) {
    for (j = 1; j <= rows(nb); j++) {
      if (na[i] == nb[j]) {
        x = (byrow ? MA[i, 1] : MA[1, i])
        y = (byrow ? MB[j, 1] : MB[1, j])
        if (x < . & y < .) {
          d = abs(x - y) / (abs(y) + 1)
          n++
          if (d > tol) bad++
          if (d > mx) mx = d
        }
        break
      }
    }
  }
  st_numscalar("refm_cn", n)
  st_numscalar("refm_cbad", bad)
  st_numscalar("refm_cmax", mx)
}
// column 1 of the row of matrix M whose "eq:name" equals rname -> refm_v (. if absent)
void refm_getrow(string scalar M, string scalar rname)
{
  real matrix X
  string matrix s
  real scalar i
  st_numscalar("refm_v", .)
  X = st_matrix(M)
  if (rows(X) == 0) return
  s = st_matrixrowstripe(M)
  for (i = 1; i <= rows(s); i++) {
    if (s[i, 1] + ":" + s[i, 2] == rname) {
      st_numscalar("refm_v", X[i, 1])
      return
    }
  }
}
end

* ============================== helpers ==============================
* (d): named rows of e(wdidmainresults) within [lo, hi]; a missing required row fails
cap program drop refm_d
program define refm_d, rclass
  syntax , label(string) rows(string) lo(real) hi(real)
  return scalar bad = 0
  return scalar n = 0
  cap confirm matrix e(wdidmainresults)
  if _rc != 0 {
    di as error "`label' (d) FAIL: no e(wdidmainresults) to read"
    return scalar bad = 1
    exit
  }
  cap matrix drop refm_M1
  matrix refm_M1 = e(wdidmainresults)
  local n 0
  local badl
  foreach rw of local rows {
    mata: refm_getrow("refm_M1", "`rw'")
    if refm_v >= . {
      local badl `badl' `rw'=MISSING
      continue
    }
    local ++n
    di as text "`label' (d) `rw' = " %21.15g refm_v "  bounds [`lo', `hi']"
    if refm_v < `lo' | refm_v > `hi' local badl `badl' `rw'=`=string(refm_v, "%12.6g")'
  }
  return scalar n = `n'
  if "`badl'" != "" {
    di as error "`label' (d) FAIL: rows outside [`lo', `hi'] or missing: `badl'"
    return scalar bad = 1
  }
end

* (b) pin: the saved ES plot data's reference row is 0/0/0
cap program drop refm_b
program define refm_b, rclass
  syntax , label(string) file(string)
  return scalar bad = 0
  cap confirm file "`file'"
  if _rc != 0 {
    di as error "`label' (b) FAIL: `file' was not written"
    return scalar bad = 1
    exit
  }
  cap frame drop refm_fr
  frame create refm_fr
  frame refm_fr: use "`file'", clear
  frame refm_fr: qui count if rownamesvar == "reference"
  local nref = r(N)
  frame refm_fr: qui count if rownamesvar == "reference" & estimate == 0 & lb95 == 0 & ub95 == 0
  local nok = r(N)
  frame refm_fr: qui count
  local nall = r(N)
  frame drop refm_fr
  di as text "`label' (b) `file': `nall' rows, `nref' reference row(s), `nok' pinned at 0/0/0"
  if `nref' == 0 | `nok' != `nref' {
    di as error "`label' (b) FAIL: `nref' reference row(s), `nok' with estimate==lb==ub==0"
    return scalar bad = 1
  }
end

* finite summaries: every row has a non-missing estimate and a non-missing column <col>
cap program drop refm_fin
program define refm_fin, rclass
  syntax , label(string) col(integer)
  return scalar bad = 0
  cap confirm matrix e(wdidmainresults)
  if _rc != 0 {
    di as error "`label' finite FAIL: no e(wdidmainresults)"
    return scalar bad = 1
    exit
  }
  cap matrix drop refm_M1
  matrix refm_M1 = e(wdidmainresults)
  local R = rowsof(refm_M1)
  local nm 0
  forval r = 1/`R' {
    if refm_M1[`r', 1] >= . | refm_M1[`r', `col'] >= . local ++nm
  }
  di as text "`label' finite: `R' rows, `nm' with a missing estimate or column `col'"
  if `R' == 0 | `nm' > 0 {
    di as error "`label' finite FAIL: `nm' of `R' rows carry a missing estimate or column `col'"
    return scalar bad = 1
  }
end

* data loaders / fixtures
cap program drop mkcoh
program define mkcoh
  qui gen coh = cond(ttre == 5, 1, cond(ttre == 9, 2, 3))
end
* the trending-covariate fixture:
* 120 units, onsets 5/8/never (40 each), 10 periods, untreated-state covariate slope 0.3t,
* true ATT = 1.0 + 0.2(x - xb), true pre-effects 0
cap program drop mksim2
program define mksim2
  clear
  set seed 777
  set sortseed 777
  qui set obs 120
  qui gen i = _n
  qui gen ttre = cond(i<=40, 5, cond(i<=80, 8, .))
  qui gen coh = cond(i<=40, 1, cond(i<=80, 2, 3))
  qui gen double ai = rnormal()
  qui gen double xb = rnormal()
  qui expand 10
  bysort i: gen t = _n
  qui gen double x = xb + 0.3*t + 0.5*rnormal()
  qui gen byte post = t >= ttre & ttre < .
  qui gen double y = 1 + ai + 0.2*t + 0.3*t*x + 1.0*post + 0.2*(x - xb)*post + rnormal(0,0.5)
  qui gen double yp = exp(0.1*y)
end
* the (e) randinf fixture: a NO-EFFECT continuous panel with a non-zero baseline dose
* slope. 30 units (15 treated at t = 4, 15 never), 8 periods, 30 obs per unit-period (so
* every lattice(all 2) cohort-period-by-bin piece carries dose variation), dose ~ U(0,1) for
* every unit (never-treated included), y = 2 dose + unit FE + period FE + N(0, .02). The
* true ame is 0 at every horizon; under the lattice+basic defect every ame row
* carries the base slope 2 on the observed run and on every rerandomization
cap program drop mkperm0
program define mkperm0
  clear
  set seed 31415
  set sortseed 31415
  qui set obs 30
  qui gen i = _n
  qui gen ttre = cond(i <= 15, 4, .)
  qui gen double ai = rnormal()
  qui expand 8
  bysort i: gen t = _n
  qui gen double pt = 0.4*t - 0.05*t^2
  qui expand 30
  qui gen double dose = runiform()
  qui gen double y = 2*dose + ai + pt + rnormal(0, 0.02)
end
* mkcontd: dta_cont's construction (test/mkdata.do) at 40 draws per unit-period instead of 10,
* so every lattice(all 3) and lattice(all 2) cohort-period-by-bin piece carries dose variation.
* 10 units (5 treated at t = 5, 5 never), 10 periods, intensity ~ N(10, .5) per row,
* y = 2 intensity + 3 i - 2 t + treated x intensity + N(0, .01): base slope 2, true pre ame 0
cap program drop mkcontd
program define mkcontd
  clear
  set seed 5678
  set sortseed 5678
  qui set obs 10
  qui gen i = _n
  qui expand 10
  bysort i: gen t = _n
  qui gen ttre = 5 if i <= 5
  qui gen treated = t >= ttre
  qui expand 40
  qui gen intensity = rnormal(10,.5)
  qui gen y = rnormal(0,.01) + intensity*2 + 3*i + t*-2 + treated*intensity
end
cap program drop mkxtv
program define mkxtv
  set seed 4444
  set sortseed 4444
  qui gen double xtv = 0.3*t + rnormal()
end
cap program drop refm_load
program define refm_load
  args data prep
  ereturn clear
  if substr("`data'", 1, 3) == "mk:" {
    local p = substr("`data'", 4, .)
    `p'
  }
  else use "`data'", clear
  if "`prep'" != "" {
    `prep'
  }
end

* the noise-free outcome of dta_s_covars (see (f) in the header)
cap program drop refm_mknf
program define refm_mknf
  qui gen byte refm_post = t >= ttre & ttre < .
  qui gen double refm_eff = cond(ttre == 5, 1.5, 1.0)*refm_post
  qui gen double ynf = 2 + 0.05*i + 0.1*t + 0.5*x1 + 0.2*icvar + refm_eff
end
* (f): the case's command on ynf against the true effects
cap program drop refm_nf
program define refm_nf, rclass
  syntax , label(string) data(string) cmd(string asis)
  return scalar bad = 0
  refm_load "`data'" refm_mknf
  gettoken yv rest : cmd
  local wexp
  if regexm(`"`rest'"', "\[(aw|pw) *= *([A-Za-z0-9_]+)\]") {
    local wv = regexs(2)
    local wexp [aw=`wv']
  }
  cap qui wooldid ynf `rest'
  local rc = _rc
  if `rc' != 0 {
    di as error "`label' (f) FAIL: rc=`rc' on the noise-free outcome"
    return scalar bad = 1
    exit
  }
  cap matrix drop refm_M1
  matrix refm_M1 = e(wdidmainresults)
  qui gen byte refm_es = e(sample)
  qui sum refm_eff if refm_post & refm_es `wexp', meanonly
  local tr = r(mean)
  mata: refm_getrow("refm_M1", "main:att")
  local a = refm_v
  local dmax = abs(`a' - `tr')
  local np 0
  local rn : rownames refm_M1
  local rq : roweq refm_M1
  local R = rowsof(refm_M1)
  forval r = 1/`R' {
    local q : word `r' of `rq'
    local n : word `r' of `rn'
    if ("`q'" == "pretreatment" & "`n'" == "att") | ("`q'" == "ES_att" & substr("`n'", 1, 3) == "pre") {
      local dmax = max(`dmax', abs(refm_M1[`r', 1]))
      local ++np
    }
  }
  global REFM_NF = $REFM_NF + 1
  di as text "`label' (f) noise-free: main:att " %18.12f `a' " vs the true " %18.12f `tr' ", " `np' " pre rows; largest gap " %9.2e `dmax'
  if `dmax' >= 1e-8 | `a' >= . {
    di as error "`label' (f) FAIL: the noise-free run is off its true effects by " %9.2e `dmax' " (want < 1e-8)"
    return scalar bad = 1
  }
end

* the case driver: one wooldid call, the rc check, then every detector that applies;
* returns r(bad) (failed checks), r(nc)/r(nd) (live evaluations), r(rc), r(secs)
cap program drop refm_case
program define refm_case, rclass
  syntax , label(string) data(string) cmd(string asis) [prep(string) uncond twin(string asis) drows(string) dlo(real 0) dhi(real 0) drows2(string) dlo2(real 0) dhi2(real 0) fin(integer 0) offcentre pin(string) rcok(numlist) seed(integer 0) nf]
  local bad 0
  local nc 0
  local nd 0
  local otherbad 0
  local cbad 0
  local dbad 0
  foreach mm in refm_M0 refm_M1 refm_E0_att refm_E0_att_it refm_E0_ame refm_E0_ame_it refm_E1 {
    cap matrix drop `mm'
  }
  refm_load "`data'" "`prep'"
  if `seed' > 0 {
    set seed `seed'
    set sortseed `seed'
  }
  local dcmd `cmd'
  if "`pin'" != "" local dcmd `dcmd' makeplots saveplots(`pin', replace)
  di as text _n "==== `label': wooldid `dcmd'"
  timer clear 9
  timer on 9
  cap noi wooldid `dcmd'
  local rc = _rc
  timer off 9
  qui timer list 9
  local secs = r(t9)
  return scalar rc = `rc'
  * --- rc
  local rcpass = (`rc' == 0)
  local rcobs 0
  if "`rcok'" != "" {
    foreach k of numlist `rcok' {
      if `rc' == `k' local rcobs 1
    }
  }
  if `rcpass' di as text "`label' rc=0"
  else if `rcobs' di as text "`label' rc=`rc': an informative refusal on this pathological shape (accepted: rcok `rcok')"
  else {
    local rcalt
    if "`rcok'" != "" local rcalt " or one of `rcok'"
    di as error "`label' FAIL: rc=`rc' (want 0`rcalt')"
    local ++otherbad
  }
  if `rcpass' {
    * --- (d)
    if "`drows'" != "" {
      refm_d , label(`label') rows(`drows') lo(`dlo') hi(`dhi')
      local dbad = `dbad' + r(bad)
      local nd = `nd' + r(n)
    }
    if "`drows2'" != "" {
      refm_d , label(`label') rows(`drows2') lo(`dlo2') hi(`dhi2')
      local dbad = `dbad' + r(bad)
      local nd = `nd' + r(n)
    }
    * --- finite summaries / off-centre guard (replication engines)
    if `fin' > 0 {
      refm_fin , label(`label') col(`fin')
      local otherbad = `otherbad' + r(bad)
    }
    if "`offcentre'" != "" {
      local oc `e(ri_offcentre)'
      di as text "`label' (e) e(ri_offcentre)=[`oc'] (want empty)"
      if "`oc'" != "" {
        di as error "`label' (e) FAIL: the randomization distribution is off-centre for: `oc' - the reference cell carries a non-zero margin under reassigned onsets"
        local ++otherbad
      }
    }
    * --- store the default run's estimates for (c), then the (b) pin
    matrix refm_M0 = e(wdidmainresults)
    foreach k in att att_it ame ame_it {
      cap confirm matrix e(b_es_`k')
      if _rc == 0 matrix refm_E0_`k' = e(b_es_`k')
    }
    if "`pin'" != "" {
      refm_b , label(`label') file(`pin'_ES.dta)
      local otherbad = `otherbad' + r(bad)
    }
    * --- (c) is not run (see the header). The uncond and twin() arguments of
    * the cases below are parsed and ignored.
    * --- (f), last: it reloads the data
    if "`nf'" != "" {
      refm_nf , label(`label') data(`data') cmd(`cmd')
      local otherbad = `otherbad' + r(bad)
    }
  }
  local bad = `otherbad' + `cbad' + `dbad'
  di as text "REFM_CASE `label' rc=`rc' secs=" %6.1f `secs' " c_eval=`nc' c_bad=`cbad' d_eval=`nd' d_bad=`dbad' other_bad=`otherbad'"
  return scalar bad = `bad'
  return scalar nc = `nc'
  return scalar nd = `nd'
  return scalar secs = `secs'
end

* ============================== cases ==============================
local BIN data/dta_binary.dta
local CONT data/dta_cont.dta
local COV suite/data/dta_s_covars.dta
local CCD suite/data/continuous_control_dense.dta

* ---- B1: binary woolcontrols(, noabsorb), unit-level i, the default robust variance (+ the (b) pin)
refm_case , label(B1) data(`COV') cmd(y i t ttre, att woolcontrols(x1, noabsorb) esprelength(2) espostlength(2)) uncond pin(refm_es) nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B2: cohort-level i with unit fixed effects fe(i) and cluster(i) under
* woolcontrols() (the shape of mechanism (2)); rc contract only
refm_case , label(B2) data(`COV') prep(mkcoh) cmd(y coh t ttre, att cluster(i) fe(i) woolcontrols(x1) esprelength(2) espostlength(3)) twin(y coh t ttre, att cluster(i) fe(i.i) woolcontrols(x1) esprelength(2) espostlength(3) unconditionalse)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B3/B4: analytic and probability weights; rc contract and (f)
refm_case , label(B3) data(`COV') cmd(y i t ttre [aw=w], att woolcontrols(x1, noabsorb) esprelength(2) espostlength(2)) uncond nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase
refm_case , label(B4) data(`COV') cmd(y i t ttre [pw=w], att woolcontrols(x1, noabsorb) esprelength(2) espostlength(2)) uncond nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B5: poisson (ppmlhdfe path), cohort-level with fe(i); rc contract only
refm_case , label(B5) data(`COV') prep(mkcoh) cmd(ycount coh t ttre, att poisson fe(i) woolcontrols(x1) esprelength(2) espostlength(1))
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B6: subgroups; cluster(i) at the unit level trips the cluster-at-i screen, hence safety(off);
* rc contract and (f)
refm_case , label(B6) data(`COV') cmd(y i t ttre, att cluster(i) subgroups(sg) woolcontrols(x1, noabsorb) esprelength(2) espostlength(2) safety(off)) nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B7: esfixedbaseperiod esrelativeto(-2), where each treated unit's only untreated row is
* its reference row; rc contract and (f)
refm_case , label(B7) data(`COV') cmd(y i t ttre, att esfixedbaseperiod esrelativeto(-2) woolcontrols(x1, noabsorb) esprelength(2) espostlength(2)) uncond nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- B8: att and att_it together; rc contract and (f)
refm_case , label(B8) data(`COV') cmd(y i t ttre, att att_it woolcontrols(x1, noabsorb) esprelength(2) espostlength(2)) twin(y i t ttre, att att_it woolcontrols(x1, noabsorb) esprelength(2) espostlength(2) unconditionalse safety(off)) nf
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L1: lattice(baseTreated 2) on continuous_control_dense (+ the ame (b) pin)
refm_case , label(L1) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(baseTreated 2) contreat(dose_common) contreatcontrols(basic) esprelength(2) espostlength(2) safety(off)) uncond pin(refm_es2)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L2-L10 on continuous_control_dense: rc contract only
local LOPT contreat(dose_common) contreatcontrols(basic) esprelength(2) espostlength(2) safety(off)
* ---- L2-L4: lattice types
refm_case , label(L2) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(all 3) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase
refm_case , label(L3) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(byCohort 2) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase
refm_case , label(L4) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(custom_lattice_common) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L5/L6: weights
refm_case , label(L5) data(`CCD') cmd(y_cont_common cohort t ttre [aw=analytic_weight], att lattice(baseTreated 2) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase
refm_case , label(L6) data(`CCD') cmd(y_cont_common cohort t ttre [pw=probability_weight], att lattice(baseTreated 2) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L7: subgroups (esprelength(2), espostlength(1))
refm_case , label(L7) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(baseTreated 2) subgroups(sg_three) contreat(dose_common) contreatcontrols(basic) esprelength(2) espostlength(1) safety(off)) uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L8: esfixedbaseperiod
refm_case , label(L8) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(baseTreated 2) esfixedbaseperiod esrelativeto(-2) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L9: poisson lattice
refm_case , label(L9) data(`CCD') cmd(y_count cohort t ttre, att poisson lattice(all 2) contreat(dose_common) contreatcontrols(basic) esprelength(2) espostlength(1) safety(off))
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- L10: contreatpoly(2)
refm_case , label(L10) data(`CCD') cmd(y_cont_common cohort t ttre, att lattice(all 2) contreatpoly(2) `LOPT') uncond
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- D1: DGP truth on the dta_cont construction (true pre ame 0, base slope 2): the
* lattice defect prints ~2.0
refm_case , label(D1) data(mk:mkcontd) cmd(y i t ttre, att contreat(intensity) contreatcontrols(basic) lattice(all 3) esprelength(2) espostlength(2)) uncond drows(ES_ame:pre1 ES_ame:pre2 pretreatment:ame) dlo(-0.3) dhi(0.3)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- D2: DGP truth on the trending-covariate fixture, i the onset cohort (with i at the unit
* the default stops r(322), measured): mechanism (2), measured with i at the unit, printed
* pre -2.96/-2.10/-0.81, att 3.92
refm_case , label(D2) data(mk:mksim2) cmd(y coh t ttre, att esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(2) woolcontrols(x)) uncond drows(ES_att:pre4 ES_att:pre3 ES_att:pre2 pretreatment:att) dlo(-0.5) dhi(0.5) drows2(main:att) dlo2(0.5) dhi2(2.5)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- E1: randinf on the no-effect fixture, lattice(all 2)+basic: the off-centre guard
* must NOT fire and every ame row (pre AND main) is within 0.3 of the true 0 (with the
* lattice defect the guard fires and the rows sit at the base slope ~2). randinf() requires
* cluster(); i is the unit and ttre is unit-constant. The seed is set right before the call.
refm_case , label(E1) data(mk:mkperm0) seed(20260905) cmd(y i t ttre, att contreat(dose) contreatcontrols(basic) lattice(all 2) cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20)) fin(4) offcentre drows(ES_ame:pre1 ES_ame:pre2 pretreatment:ame main:ame) dlo(-0.3) dhi(0.3)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- E2: bootstrap(standard) on the same model (att/ame only, so observation resampling
* without cluster() is permitted)
refm_case , label(E2) data(mk:mkcontd) cmd(y i t ttre, att contreat(intensity) contreatcontrols(basic) lattice(all 2) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(20260905)) fin(2) drows(ES_ame:pre1 ES_ame:pre2 pretreatment:ame) dlo(-0.3) dhi(0.3)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- E3/E4: the binary woolcontrols() fixture of D2 under randinf and bootstrap, clustered on
* the unit
refm_case , label(E3) data(mk:mksim2) seed(20260905) cmd(y coh t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(2) woolcontrols(x) randinf(shuffle) reps(20)) fin(4) drows(ES_att:pre4 ES_att:pre3 ES_att:pre2 pretreatment:att) dlo(-0.5) dhi(0.5) drows2(main:att) dlo2(0.5) dhi2(2.5)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase
refm_case , label(E4) data(mk:mksim2) cmd(y coh t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(2) woolcontrols(x) bootstrap(standard) reps(10) rseed(20260905)) fin(2) drows(ES_att:pre4 ES_att:pre3 ES_att:pre2 pretreatment:att) dlo(-0.5) dhi(0.5) drows2(main:att) dlo2(0.5) dhi2(2.5)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ---- P1: pathological shape (dta_path_nopre: one cohort treated in the first period, so
* no baseline exists for it) with a constructed time-varying covariate under
* woolcontrols() on pathological data: a correct result or a visible failure
refm_case , label(P1) data(data/dta_path_nopre.dta) prep(mkxtv) cmd(y i t ttre, att woolcontrols(xtv) esprelength(2) espostlength(1)) rcok(198 322 459 2001)
local fails = `fails' + r(bad)
local nc = `nc' + r(nc)
local nd = `nd' + r(nd)
local ++ncase

* ============================== non-vacuity, cleanup, sentinel ==============================
di as text _n "REFM_TOTALS cases=`ncase' c_eval=`nc' d_eval=`nd' f_eval=$REFM_NF failed_checks=`fails'"
if `nd' == 0 {
  di as error "NONVACUITY FAIL: detector (d) evaluated zero times"
  local ++fails
}
if $REFM_NF == 0 {
  di as error "NONVACUITY FAIL: detector (f) evaluated zero times"
  local ++fails
}
* erase everything this suite wrote (saveplots outputs)
local fl : dir "." files "refm_*"
foreach f of local fl {
  cap erase "`f'"
}
cap frame drop refm_fr
if `fails' == 0 di as result "REFMARGIN_ALL_PASS"
else di as error "REFMARGIN_FAILS=`fails'"

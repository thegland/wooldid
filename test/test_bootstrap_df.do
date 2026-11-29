* test_bootstrap_df.do - bootdf(): the reference distribution for bootstrap inference.
* Run from test/: stata-mp -e do test_bootstrap_df.do
* T1 the default is CONDITIONAL: clustered -> t(G-1), unclustered -> normal, each
*    bit-identical to the matching explicit bootdf(), and an explicit value overrides;
* T2 bootdf(clusters) gives t(G-1): SE and the statistic itself unchanged, p and CI
* strictly wider, hand-reconstructed exactly, column relabelled t, and e(df_r) aligned
* so a hand-run lincom reproduces the table p; T4 an explicit integer df;
* T5 the gates (bad token, stray without bootstrap(), zero df); T6 standard mode with
* subgroups - pwsgs contrasts t-based; T7 replay. Prints BOOTDF_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0
cap prog drop mkp
prog def mkp
  clear
  set obs 12
  gen unit = _n
  gen sg = mod(unit, 2)
  gen ttre = cond(unit<=4, 4, cond(unit<=8, 6, .))
  expand 8
  bysort unit: gen t = _n
  set seed 11
  gen y = 2*(t>=ttre & ttre<.) + 0.3*(t>=ttre & ttre<.)*sg + 0.1*unit + 0.05*t + rnormal()
end

* T1: the default is CONDITIONAL on clustering. Clustered -> t(G-1), bit-identical to an
* explicit bootdf(clusters); unclustered -> normal, bit-identical to an explicit
* bootdf(normal). An explicit bootdf() always wins over the default.
mkp
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9)
matrix D1 = e(wdidmainresults)
local st1 `e(boot_stat)'
local df1 = e(boot_df)
mkp
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9) bootdf(clusters)
di "T1a_clustered_default_vs_clusters=" mreldif(D1, e(wdidmainresults)) " stat=[`st1'] boot_df=`df1'"
* the default percentile display labels the Wald statistic t
if mreldif(D1, e(wdidmainresults)) > 0 | "`st1'" != "t" | `df1' != 11 {
  di as error "T1a FAIL: clustered default must be t(G-1)"
  local ++fails
}
* and the explicit normal still overrides it
mkp
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9) bootdf(normal) bootcitype(wald)
matrix D1n = e(wdidmainresults)
local st1b `e(boot_stat)'
local df1b = e(boot_df)
di "T1b_clustered_explicit_normal stat=[`st1b'] boot_df=`df1b'"
if "`st1b'" != "z" | `df1b' < . {
  di as error "T1b FAIL: an explicit bootdf(normal) must override the clustered default"
  local ++fails
}
* unclustered: the default is normal, bit-identical to an explicit bootdf(normal)
mkp
qui wooldid y unit t ttre, att esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9)
matrix D1c = e(wdidmainresults)
local st1c `e(boot_stat)'
mkp
qui wooldid y unit t ttre, att esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9) bootdf(normal)
di "T1c_unclustered_default_vs_normal=" mreldif(D1c, e(wdidmainresults)) " stat=[`st1c']"
if mreldif(D1c, e(wdidmainresults)) > 0 | "`st1c'" != "z" {
  di as error "T1c FAIL: unclustered default must be normal"
  local ++fails
}

* T2: bootdf(clusters) -> t with G-1=11; SE unchanged, only the reference distribution moves
mkp
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9) bootdf(clusters) bootcitype(wald)
matrix D2 = e(wdidmainresults)
di "T2_stat=[`e(boot_stat)'] boot_df=" e(boot_df) " df_r=" e(df_r)
* the z baseline is the EXPLICIT bootdf(normal) run (D1n): the plain default on a
* clustered run is itself t(G-1), so D1 would be the same object
* SE column identical to the normal run
di "T2_se_same=" reldif(D1n[1,2], D2[1,2])
* the t stat itself is b/se either way
di "T2_tstat_same=" reldif(D1n[1,3], D2[1,3])
* p and CI must be WIDER / larger under t
local pz = D1n[1,4]
local pt = D2[1,4]
local wz = D1n[1,6] - D1n[1,5]
local wt = D2[1,6] - D2[1,5]
di "T2_p_z=" `pz' " p_t=" `pt' " ci_width_z=" `wz' " ci_width_t=" `wt'
if reldif(D1n[1,2], D2[1,2]) > 0 | `pt' <= `pz' | `wt' <= `wz' | e(boot_df) != 11 {
  di as error "T2 FAIL"
  local ++fails
}
* hand-check the t p-value and critical value
local hp = 2*ttail(11, abs(D2[1,3]))
local hlb = D2[1,1] - invt(11, .975)*D2[1,2]
di "T2_hand_p_reldif=" reldif(`pt', `hp') " hand_lb_reldif=" reldif(D2[1,5], `hlb')
if reldif(`pt', `hp') > 1e-12 | reldif(D2[1,5], `hlb') > 1e-12 {
  di as error "T2b FAIL: hand reconstruction"
  local ++fails
}
* column label is t
local cn : colnames D2
di "T2_cols=[`cn']"
if strpos("`cn'", " t ") == 0 {
  di as error "T2c FAIL: column not labelled t"
  local ++fails
}
* e(df_r) aligned -> hand test/lincom agrees with the table
qui lincom main_att
di "T2_lincom_p=" r(p) " table_p=" `pt' " reldif=" reldif(r(p), `pt')
if reldif(r(p), `pt') > 1e-10 {
  di as error "T2d FAIL: lincom does not match the table"
  local ++fails
}

* T4: explicit integer df
mkp
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(bayes) reps(20) rseed(9) bootdf(5)
di "T4_boot_df=" e(boot_df) " stat=[`e(boot_stat)']"
if e(boot_df) != 5 {
  di as error "T4 FAIL"
  local ++fails
}

* T5: gates - bad token, stray without bootstrap()
mkp
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(20) bootdf(garbage)
di "T5a_rc=" _rc
if _rc != 198 {
  di as error "T5a FAIL"
  local ++fails
}
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootdf(clusters)
di "T5b_stray_rc=" _rc
if _rc != 198 {
  di as error "T5b FAIL"
  local ++fails
}
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(20) bootdf(0)
di "T5c_rc=" _rc
if _rc != 198 {
  di as error "T5c FAIL"
  local ++fails
}

* T6: standard mode + subgroups + pwsgs under bootdf. The
* assertion below is that the contrast p is the t-based Wald tail of the contrast
* statistic, which is a property of the STANDARD-DEVIATION family. Under the percentile
* display default the contrast row carries a rank p dual to the percentile interval
* instead, so this test must ask for the family it is testing.
* T6c below pins the default's contrast row separately.
mkp
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(25) rseed(6) bootdf(clusters) bootcitype(wald)
di "T6_rc=" _rc " stat=[`e(boot_stat)']"
if _rc != 0 {
  di as error "T6 FAIL"
  local ++fails
}
else {
  matrix P = e(pwsgs)
  local pc : colnames P
  di "T6_pwcols=[`pc'] p=" P[1,4]
  local hpw = 2*ttail(e(boot_df), abs(P[1,3]))
  if reldif(P[1,4], `hpw') > 1e-12 {
    di as error "T6b FAIL: pwsgs p not t-based"
    local ++fails
  }
}

* T6c: the DEFAULT contrast row is the percentile package - its interval is the percentile
* interval of the contrast draws, its p is that interval's dual rank p, and its standard
* error is the interval inverted. Also pins the duality on a contrast row.
mkp
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(25) rseed(6) bootdf(clusters)
if _rc != 0 {
  di as error "T6c FAIL: default-display run errored"
  local ++fails
}
else {
  matrix PD = e(pwsgs)
  matrix PP = e(boot_pctl_pwsgs)
  matrix PS = e(boot_wald_pwsgs)
  * the rule: wooldid never reports a standard error implied by inverting the reported
  * interval. The invariants: the
  * displayed contrast row IS the percentile family; its standard error is the bootstrap
  * STANDARD DEVIATION, identical to the one the wald display reports; and the p is dual
  * to the displayed interval.
  local bad6 0
  local live6 0
  forvalues r = 1/`=rowsof(PD)' {
    forvalues c = 1/6 {
      if (PD[`r',`c'] < . | PP[`r',`c'] < .) & reldif(PD[`r',`c'], PP[`r',`c']) > 0 local ++bad6
    }
    if PD[`r',2] < . {
      local ++live6
      * the standard error must be the SD family's, NOT anything derived from the interval
      if reldif(PD[`r',2], PS[`r',2]) > 0 local ++bad6
      * and it must NOT coincide with the interval-inverted quantity the rule forbids
      local zc6 = invt(e(boot_df), 1 - (100 - e(boot_level))/200)
      local se6 = (PD[`r',6] - PD[`r',5])/(2*`zc6')
      if reldif(PD[`r',2], `se6') <= 1e-12 {
        di as error "T6c NOTE: se coincides with the inverted interval on row `r' - check this is arithmetic accident, not a regression"
      }
      * duality: p at or below alpha exactly when the interval excludes zero
      local exc6 = (PD[`r',5] > 0 | PD[`r',6] < 0)
      local sig6 = (PD[`r',4] <= (100 - e(boot_level))/100)
      if `exc6' != `sig6' local ++bad6
    }
  }
  di "T6c_default_is_percentile bad=`bad6' live_rows=`live6' (want bad 0, live > 0); sd twin present=" (rowsof(PS) > 0)
  * a test that passes because every contrast row is blank has checked nothing, so vacuity
  * is itself a failure
  if `live6' == 0 {
    di as error "T6c FAIL: no non-blank contrast rows, so the assertions were vacuous"
    local ++fails
  }
  if `bad6' > 0 {
    di as error "T6c FAIL: the default contrast row is not the percentile package"
    local ++fails
  }
}

* T6d: the BCa pairwise-contrast twin e(boot_bca_pwsgs). This leg is its only reader under
* test/, so without it the matrix could stop being posted and no test would
* notice.
* wooldid posts it only when the jackknife accumulator is non-empty, which means
* bootcitype(bca) with subgroups, the only route to it. The assertions are the family relations that make it the BCa twin
* rather than a copy of a neighbour: the shape and row stripe of e(pwsgs); estimate, SD
* and statistic shared with the wald twin (every family reads the same point and
* standard-deviation columns); p and interval IDENTICAL to the displayed row, because bca
* IS the selected family here; and at least one of those cells differing from BOTH the bc
* and the percentile twins, which is what proves the acceleration reaches the contrast
* rows instead of the table quietly falling back to another family.
mkp
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(25) rseed(6) bootcitype(bca)
local t6drc = _rc
di "T6d_rc=`t6drc' jk_completed=" e(boot_jk_completed)
if `t6drc' != 0 {
  di as error "T6d FAIL: the bootcitype(bca) + subgroups run errored"
  local ++fails
}
else {
  cap confirm matrix e(boot_bca_pwsgs)
  if _rc != 0 {
    di as error "T6d FAIL: e(boot_bca_pwsgs) is not posted under bootcitype(bca) with subgroups"
    local ++fails
  }
  else {
    matrix BCA6 = e(boot_bca_pwsgs)
    matrix PDD6 = e(pwsgs)
    matrix PWW6 = e(boot_wald_pwsgs)
    matrix PCC6 = e(boot_pctl_pwsgs)
    matrix PBC6 = e(boot_bc_pwsgs)
    local rn6 : rowfullnames BCA6
    local rd6 : rowfullnames PDD6
    local bad6d 0
    local live6d 0
    local movd6 0
    if rowsof(BCA6) != rowsof(PDD6) | colsof(BCA6) != 6 | "`rn6'" != "`rd6'" local ++bad6d
    forvalues r = 1/`=rowsof(BCA6)' {
      * shared across every display family: the point estimate, the bootstrap SD, the statistic
      forvalues c = 1/3 {
        if (BCA6[`r',`c'] < . | PWW6[`r',`c'] < .) & reldif(BCA6[`r',`c'], PWW6[`r',`c']) > 0 local ++bad6d
      }
      * the SELECTED family: p and interval must be the displayed contrast row, bit for bit
      forvalues c = 4/6 {
        if (BCA6[`r',`c'] < . | PDD6[`r',`c'] < .) & reldif(BCA6[`r',`c'], PDD6[`r',`c']) > 0 local ++bad6d
        if BCA6[`r',`c'] < . {
          local ++live6d
          if PBC6[`r',`c'] < . & reldif(BCA6[`r',`c'], PBC6[`r',`c']) > 0 local ++movd6
          if PCC6[`r',`c'] < . & reldif(BCA6[`r',`c'], PCC6[`r',`c']) > 0 local ++movd6
        }
      }
    }
    di "T6d_bca_twin rows=" rowsof(BCA6) " cols=" colsof(BCA6) " bad=`bad6d' live_cells=`live6d' differing_from_bc_or_pctl=`movd6'"
    if `live6d' == 0 {
      di as error "T6d FAIL: every BCa contrast cell is blank, so the comparisons were vacuous"
      local ++fails
    }
    if `bad6d' > 0 {
      di as error "T6d FAIL: e(boot_bca_pwsgs) is not the BCa twin of the displayed contrast table"
      local ++fails
    }
    if `movd6' == 0 {
      di as error "T6d FAIL: the BCa contrast family is bit-identical to the bc AND the percentile families - the acceleration is not reaching the contrast rows"
      local ++fails
    }
  }
}

* T6e: and the twin is ABSENT when no jackknife ran, which is what makes T6d's presence
* check informative rather than a tautology about a matrix wooldid always posts.
mkp
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sg) bootstrap(standard) reps(25) rseed(6)
local t6erun = _rc
cap confirm matrix e(boot_bca_pwsgs)
local t6erc = _rc
di "T6e_absent_without_bca run_rc=`t6erun' confirm_rc=`t6erc' (want 0 and nonzero)"
if `t6erun' != 0 {
  di as error "T6e FAIL (VACUOUS): the no-bca run errored, so the absence proves nothing"
  local ++fails
}
else if `t6erc' == 0 {
  di as error "T6e FAIL: e(boot_bca_pwsgs) is posted without bootcitype(bca), so no jackknife backs it"
  local ++fails
}

* T7: replay reprints under bootdf
cap qui wooldid
di "T7_replay_rc=" _rc
if _rc != 0 {
  di as error "T7 FAIL"
  local ++fails
}

* ---- T9: event-study PLOT bands must equal the TABLE bands, in whichever family
* bootcitype() selected. wooldid_esplots run inside the worker with no bootstrap gate
* would read e(wdidmainresults) BEFORE the rewiring, and the figure would show ANALYTIC
* bands while the table showed bootstrap ones - measured to disagree about whether a
* pre-trend excluded zero. The call is deferred to the shell, after wooldid_bootwire.
*
* ANTI-VACUITY: this test fails unless it actually compared bands (compared > 0) AND the
* three flavours produce genuinely different intervals - otherwise it would pass on a build
* that ignored bootcitype() entirely, or on one that plotted nothing.
cap prog drop bandchk
prog def bandchk, rclass
  args dta mt
  local bad 0
  local n 0
  local rn : rowfullnames `mt'
  local k 0
  foreach r of local rn {
    local ++k
    if strpos("`r'", "ES_att:") {
      local ry = `mt'[`k',7]
      local key = cond(`ry'<0, "m"+string(-`ry'), string(`ry'))
      scalar B_lb_`key' = `mt'[`k',5]
      scalar B_ub_`key' = `mt'[`k',6]
    }
  }
  preserve
  use "`dta'", clear
  forvalues i = 1/`=_N' {
    if rownamesvar[`i'] == "ES_att" {
      local ry = relyr[`i']
      local key = cond(`ry'<0, "m"+string(-`ry'), string(`ry'))
      cap confirm scalar B_lb_`key'
      if _rc == 0 {
        local ++n
        if reldif(lb95[`i'], B_lb_`key') > 1e-10 | reldif(ub95[`i'], B_ub_`key') > 1e-10 local ++bad
      }
    }
  }
  restore
  return scalar n = `n'
  return scalar bad = `bad'
end
local t9ok 1
foreach d in percentile bc wald {
  mkp
  cap qui wooldid y unit t ttre, att cluster(unit) esprelength(2) espostlength(2) bootstrap(standard) reps(40) rseed(7) makeplots saveplots(__t9`d', replace) bootcitype(`d')
  if _rc != 0 {
    di as error "T9 FAIL: bootcitype(`d') plot run errored rc=" _rc
    local ++fails
    local t9ok 0
  }
  else {
    matrix T9_`d' = e(wdidmainresults)
    bandchk "__t9`d'_ES.dta" T9_`d'
    di "T9_`d' compared=" r(n) " mismatches=" r(bad)
    if r(n) == 0 {
      di as error "T9 FAIL (VACUOUS): no plot bands were compared for bootcitype(`d')"
      local ++fails
      local t9ok 0
    }
    else if r(bad) > 0 {
      di as error "T9 FAIL: plot bands differ from the table under bootcitype(`d')"
      local ++fails
      local t9ok 0
    }
  }
  cap erase "__t9`d'_ES.dta"
  cap erase "__t9`d'_ES_att.gph"
}
if `t9ok' {
  local t9differ = (reldif(T9_percentile[1,5], T9_wald[1,5]) > 1e-10)
  di "T9_differ=`t9differ' (pctl lb=" T9_percentile[1,5] " wald lb=" T9_wald[1,5] ")"
  if `t9differ' == 0 {
    di as error "T9 FAIL (VACUOUS): the display flavours produced identical bands, so this test cannot detect a wrong flavour"
    local ++fails
  }
}

* ---------------------------------------------------------------- T10: e(iteffects) cells carry bootstrap inference:
* live cells have se > 0 and lb < ub (a level() default of 0 would collapse every cell interval onto its
* median, lb == ub), the three family twins are posted, and the bounds move with the seed
mkp
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) iteffects bootstrap(standard) reps(30) rseed(7)
local rc10 = _rc
di "T10_run rc=`rc10' family=[`e(boot_iteffects_family)']"
cap confirm matrix e(boot_pctl_iteffects)
local tw1 = _rc
cap confirm matrix e(boot_bc_iteffects)
local tw2 = _rc
cap confirm matrix e(boot_wald_iteffects)
local tw3 = _rc
if `rc10' != 0 | `tw1' != 0 | `tw2' != 0 | `tw3' != 0 | "`e(boot_iteffects_family)'" != "percentile" {
  di as error "T10 FAIL: iteffects run rc=`rc10', twins pctl/bc/wald rc=`tw1'/`tw2'/`tw3', family=[`e(boot_iteffects_family)']"
  local ++fails
}
else {
  matrix T10_G7 = e(iteffects)
  mkp
  qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) iteffects bootstrap(standard) reps(30) rseed(8)
  matrix T10_G8 = e(iteffects)
  mata:
    G7=st_matrix("T10_G7"); G8=st_matrix("T10_G8")
    live=0; degen=0; badse=0; moved=0
    for (i=1;i<=rows(G7);i++) {
      if (G7[i,5] >= . | G7[i,7] >= .) continue
      live++
      if (!(G7[i,8] < G7[i,9])) degen++
      if (!(G7[i,6] > 0)) badse++
      if (G7[i,8] != G8[i,8]) moved++
    }
    st_numscalar("t10live", live); st_numscalar("t10degen", degen); st_numscalar("t10badse", badse); st_numscalar("t10moved", moved)
  end
  di "T10_cells live=" t10live " degenerate(lb>=ub)=" t10degen " se<=0:" t10badse " lb-moved-with-seed=" t10moved
  if t10live == 0 {
    di as error "T10 FAIL (VACUOUS): no live iteffects cell to check"
    local ++fails
  }
  else if t10degen > 0 | t10badse > 0 | t10moved < t10live {
    di as error "T10 FAIL: iteffects cell inference is degenerate or not bootstrap-derived"
    local ++fails
  }
}

* ---------------------------------------------------------------- T11: the e(cfx*) matrices behind the continuous-treatment
* plots carry bootstrap inference: family twins posted, live rows have se > 0 and ll < ul, and the se
* moves with the seed while b does not. The shipped dta_cont has an exact dose slope (p = 0 under every seed), so noise is
* added; p itself is not asserted to move, since a p of exactly 0 under both seeds is legitimate
set graphics off
cap prog drop mkcfx11
prog def mkcfx11
  use "data/dta_cont", clear
  qui gen byte clat = mod(i, 3)
  set seed 4242
  qui replace y = y + 4*rnormal()
end
mkcfx11
cap qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) bootstrap(standard) reps(20) rseed(7)
local rc11 = _rc
local mats11 `e(wdid_cfxmats)'
di "T11_run rc=`rc11' cfx mats=[`mats11']"
if `rc11' != 0 | "`mats11'" == "" {
  di as error "T11 FAIL: the cfx bootstrap run did not post its matrices (rc=`rc11')"
  local ++fails
}
else {
  local t11live 0
  local t11bad 0
  local t11twins 0
  foreach nm of local mats11 {
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    matrix T11_`nm'_7 = e(`nm')
    cap confirm matrix e(boot_pctl_`nm')
    if _rc != 0 local ++t11twins
    cap confirm matrix e(boot_bc_`nm')
    if _rc != 0 local ++t11twins
    cap confirm matrix e(boot_wald_`nm')
    if _rc != 0 local ++t11twins
  }
  mkcfx11
  qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) bootstrap(standard) reps(20) rseed(8)
  foreach nm of local mats11 {
    cap confirm matrix e(`nm')
    if _rc != 0 continue
    matrix T11_C8 = e(`nm')
    matrix T11_C7 = T11_`nm'_7
    mata: st_numscalar("t11r", rows(st_matrix("T11_C7")))
    forval i = 1/`=t11r' {
      if T11_C7[`i',1] >= . | T11_C7[`i',4] >= . continue
      local ++t11live
      if !(T11_C7[`i',2] > 0) | !(T11_C7[`i',5] < T11_C7[`i',6]) local ++t11bad
      if T11_C7[`i',2] == T11_C8[`i',2] local ++t11bad
      if T11_C7[`i',1] != T11_C8[`i',1] local ++t11bad
    }
  }
  di "T11_cells live=`t11live' bad=`t11bad' missing-twins=`t11twins'"
  if `t11live' == 0 {
    di as error "T11 FAIL (VACUOUS): no live cfx row to check"
    local ++fails
  }
  else if `t11bad' > 0 | `t11twins' > 0 {
    di as error "T11 FAIL: cfx cell inference is degenerate, static across seeds, or a family twin is missing"
    local ++fails
  }
}

* ---------------------------------------------------------------- T12: the continuous-treatment plots are drawn AFTER the
* rewiring from the bootstrapped cfx matrices: under bootstrap() the worker draws and saves nothing, the
* shell's wooldid_cfxplots draws every e(cfx*) matrix under the analytic run's graph name, saveplots() writes the same .gph names plus
* one <name>_cfx.dta whose bands equal the posted matrices' columns 5/6, and the percentile and wald bands differ.
* cluster(i) contains every treated cell of dta_cont, so the analytic graph-set run alone carries safety(off); the
* bootstrap runs are never refused for it
cap prog drop mkcfx12
prog def mkcfx12
  use "data/dta_cont", clear
  qui gen byte clat = mod(i, 3)
  set seed 4242
  qui replace y = y + 4*rnormal()
end
local S12 contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat)
mkcfx12
graph drop _all
qui wooldid y i t ttre, `S12' safety(off)
qui graph dir, memory
local g12an `r(list)'
local t12bad 0
local t12live 0
foreach fam in percentile wald {
  mkcfx12
  graph drop _all
  cap qui wooldid y i t ttre, `S12' bootstrap(standard) reps(20) rseed(7) bootcitype(`fam') saveplots(t12_`fam', replace)
  local rc12 = _rc
  qui graph dir, memory
  local g12 `r(list)'
  local mats12 `e(wdid_cfxmats)'
  di "T12_`fam' rc=`rc12' graphs=[`g12'] analytic=[`g12an'] mats=[`mats12']"
  if `rc12' != 0 | "`: list g12 === g12an'" != "1" | "`mats12'" == "" {
    di as error "T12 FAIL: the bootstrap run did not redraw the same set of cfx graphs (rc=`rc12')"
    local ++fails
    continue
  }
  cap confirm file "t12_`fam'_cfx.dta"
  if _rc != 0 {
    di as error "T12 FAIL: saveplots() wrote no t12_`fam'_cfx.dta"
    local ++fails
    continue
  }
  foreach nm of local mats12 {
    matrix T12_`fam'_`nm' = e(`nm')
    cap confirm file "t12_`fam'_`nm'.gph"
    if _rc != 0 local ++t12bad
  }
  preserve
  use "t12_`fam'_cfx.dta", clear
  foreach nm of local mats12 {
    local rn12 : rownames T12_`fam'_`nm'
    forval r = 1/`=rowsof(T12_`fam'_`nm')' {
      local rt : word `r' of `rn12'
      if !regexm("`rt'", "^lattice_([0-9]+)$") {
        local ++t12bad
        continue
      }
      local lv = regexs(1)
      qui count if matname == "`nm'" & lattice == `lv'
      if r(N) != 1 {
        local ++t12bad
        continue
      }
      if T12_`fam'_`nm'[`r',5] < . {
        local ++t12live
        qui su ll if matname == "`nm'" & lattice == `lv', meanonly
        if reldif(r(mean), T12_`fam'_`nm'[`r',5]) > 1e-12 local ++t12bad
        qui su ul if matname == "`nm'" & lattice == `lv', meanonly
        if reldif(r(mean), T12_`fam'_`nm'[`r',6]) > 1e-12 local ++t12bad
      }
    }
  }
  restore
  foreach nm of local mats12 {
    cap erase "t12_`fam'_`nm'.gph"
  }
  cap erase "t12_`fam'_cfx.dta"
  cap erase "t12_`fam'_ES.dta"
  foreach g in `: dir . files "t12_`fam'_*.gph"' {
    cap erase "`g'"
  }
}
di "T12_bands live=`t12live' bad=`t12bad'"
if `t12live' == 0 {
  di as error "T12 FAIL (VACUOUS): no live cfx band was compared"
  local ++fails
}
else if `t12bad' > 0 {
  di as error "T12 FAIL: a saved cfx band or file does not match the posted matrix"
  local ++fails
}
cap confirm matrix T12_percentile_cfxatt_cfxpost
if _rc == 0 {
  cap confirm matrix T12_wald_cfxatt_cfxpost
  if _rc == 0 {
    local t12differ = (reldif(T12_percentile_cfxatt_cfxpost[1,5], T12_wald_cfxatt_cfxpost[1,5]) > 1e-10)
    di "T12_differ=`t12differ'"
    if `t12differ' == 0 {
      di as error "T12 FAIL (VACUOUS): the percentile and wald cfx bands are identical, so a wrong family could not be detected"
      local ++fails
    }
  }
}

* ---- T13: under bootstrap() e(V_es_att) is REPLACED by the listwise
* covariance of the event-study draws (the analytic one survives as hidden
* e(V_es_analytic_att)); no other leg pins that. A failed swap leaves e(V_es_att) analytic and
* never creates the hidden matrix, so that case is a FAIL here, not a Mata abort.
mkp
cap noi wooldid y unit t ttre, att cluster(unit) esprelength(2) espostlength(2) bootstrap(standard) reps(40) rseed(7)
local t13rc = _rc
cap confirm matrix e(V_es_analytic_att)
if `t13rc' != 0 | _rc != 0 | "`e(boot_ves_failed)'" != "" {
  di as error "T13 FAIL: rc=`t13rc', or the bootstrap event-study covariance swap did not happen (boot_ves_failed=[`e(boot_ves_failed)'])"
  local ++fails
}
else {
  * columns matched by NAME: e(V_es_att) horizon h <-> e(bootdist) column ES_att_h
  mata:
    BD = st_matrix("e(bootdist)"); nm = st_matrixcolstripe("e(bootdist)")[., 2]
    vn = st_matrixcolstripe("e(V_es_att)")[., 2]
    idx = J(rows(vn), 1, .)
    for (j = 1; j <= rows(vn); j++) idx[j] = selectindex(nm :== ("ES_att_" + vn[j]))
    A = select(BD[., idx], rowmissing(BD[., idx]) :== 0)
    st_numscalar("t13d", mreldif(variance(A), st_matrix("e(V_es_att)")))
    st_numscalar("t13n", rows(A))
    st_numscalar("t13an", mreldif(st_matrix("e(V_es_analytic_att)"), st_matrix("e(V_es_att)")))
  end
  di "T13 V_es_att vs cov(ES draws) mreldif=" t13d " n=" t13n " analytic-vs-boot mreldif=" t13an
  if t13n < 2 | t13d > 1e-10 | t13an < 1e-6 {
    di as error "T13 FAIL: bootstrap e(V_es_att) is not the listwise covariance of the ES draws (or equals the analytic one)"
    local ++fails
  }
  else di as result "T13 PASS: bootstrap e(V_es_att) is the covariance of the " t13n " complete ES draws (mreldif " t13d "), and differs from the analytic one (" t13an ")"
}

* ---- T14: under bootstrap() cfxplotnose keeps the six-column cfx shape, so the
* plot cells get bootstrap inference: with the same seed every cell equals the run without cfxplotnose
* (the replications run in fast mode either way, so the draws are the same)
mkcfx11
cap qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) bootstrap(standard) reps(20) rseed(7)
local rc14a = _rc
local mats14 `e(wdid_cfxmats)'
foreach nm of local mats14 {
  cap matrix T14A_`nm' = e(`nm')
}
mkcfx11
cap qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) cfxplotnose bootstrap(standard) reps(20) rseed(7)
local rc14b = _rc
local t14n 0
local t14live 0
local t14max 0
local t14shape 0
foreach nm of local mats14 {
  cap confirm matrix e(`nm')
  if _rc != 0 continue
  local ++t14n
  if colsof(e(`nm')) != 6 local ++t14shape
  else {
    matrix T14B = e(`nm')
    mata: A = st_matrix("T14A_`nm'"); B = st_matrix("T14B"); st_numscalar("t14d", mreldif(editmissing(A, -9), editmissing(B, -9))); st_numscalar("t14l", sum(rownonmissing(B[., (2, 4, 5, 6)]) :== 4))
    if t14d > `t14max' local t14max = t14d
    local t14live = `t14live' + t14l
  }
}
di "T14 cfxplotnose under bootstrap: rc=`rc14a'/`rc14b' mats=`t14n' not-6-wide=`t14shape' live rows=`t14live' max reldif vs no-cfxplotnose=`t14max'"
if `rc14a' != 0 | `rc14b' != 0 | `t14n' == 0 | `t14shape' > 0 | `t14live' == 0 | `t14max' > 1e-10 {
  di as error "T14 FAIL: cfxplotnose under bootstrap() must keep six columns with the same inference as the run without it"
  local ++fails
}

if `fails' == 0 di as result "BOOTDF_ALL_PASS"
else di as error "BOOTDF_FAILS=`fails'"

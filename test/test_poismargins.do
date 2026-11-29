* test_poismargins.do - the poisson margins reference-scale gate.
* Run from test/: stata-mp -e do test_poismargins.do
*
* The gate is UNCONDITIONAL: every margins call wooldid
* makes under poisson is a plain dydx or dyex of the linear index, so both injectors name
* predict(xb) whenever poisson is on and are empty off it. predict() reaches margins'
* ANALYTIC Jacobian, which is exact for a contrast that is linear in b, where
* expression(predict(xb)) would force a NUMERICAL one. The dose effect is dydx, or dyex under
* contreatelasticity, and no operator logs the sign-unconstrained linear index, so nothing
* reaches margins on a non-xb scale.
*
* P1 the xb reporting scale is unchanged (the documented purpose of the gate)
* P2 plain dydx poisson event study runs and produces finite inference
* P3 the contreat operators dydx (the default) and dyex (contreatelasticity) both run under
*    poisson on the xb scale
* P4 non-poisson runs are untouched by the gate entirely
* P5 one cluster stops under poisson (rc 459) as it does under reghdfe: the too-few-clusters
*    guard reads e(N_clust) as well as e(df_r), because ppmlhdfe never posts e(df_r)
* P6 under poisson dyex is titled "Elasticities (dyex)" (the elasticity on the linear index);
*    dydx, the default, is titled as on a linear run, "Effects", in the cfx, plot and
*    histogram titles, and "Semi-elasticities (dydx)" is printed and stored nowhere
* P6b under poisson the main results title ends "Effects in Log Points", the subgroup and
*    pairwise titles do not carry it, and no table title says "(dydx)"
* P8 poisson runs whose absorbed terms carry two or more slopes complete instead of stopping
*    r(3201): the dose polynomial enters explicitly, woolcontrols()'s absorbed slopes are split
*    one slope per term
* P10 plain basic poisson fits first time with the explicit pooled dose control: no r(3200)
*    caution, and the results pinned from the fallback re-fit; a one-level fe() slope of the
*    user's still cautions and stops r(3200)
*
* The refused option NAMES are pinned in test_preflight.do (T1).
* Prints POISMARGINS_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0

use "`REPO'/test/data/dta_binary.dta", clear
tempfile b
save `b'

* ---- P1: the xb scale. The att on the log scale must stay the log-scale value:
* exp() of it is the count-scale ratio, so a scale regression would move it hugely.
qui wooldid ycount i t ttre, att cluster(i) poisson
scalar p1b = _b[main_att]
di "P1_xb_scale_att=" p1b
if abs(p1b) > 5 {
  di as error "P1 FAIL: att is implausible for a log-scale report (scale regression?)"
  local ++fails
}

* ---- P2: plain dydx with an event study - the gated path - runs with finite inference
use `b', clear
cap qui wooldid ycount i t ttre, att cluster(i) poisson esprelength(2) espostlength(2)
local p2rc = _rc
matrix P2 = e(wdidmainresults)
di "P2_dydx_es_rc=" `p2rc' " se=" P2[1,2]
if `p2rc' != 0 | P2[1,2] >= . | P2[1,2] <= 0 {
  di as error "P2 FAIL: gated dydx path rc " `p2rc' " or non-finite SE"
  local ++fails
}

* ---- P3: both surviving contreat operators run under poisson. dyex logs the REGRESSOR,
* not the prediction, so it takes the predict(xb) form too
* and is not one of the refused ey* operators. This leg is what stops a future narrowing of the
* gate from quietly taking dyex with it.
foreach v in dydx dyex {
  local p3el = cond("`v'" == "dyex", "contreatelasticity", "")
  use "`REPO'/test/data/dta_cont.dta", clear
  cap qui wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) ///
      poisson `p3el' safety(off)
  local p3rc = _rc
  di "P3_contreat_`v'_rc=" `p3rc'
  if `p3rc' != 0 {
    di as error "P3 FAIL: the `v' operator under poisson aborted (rc `p3rc')"
    local ++fails
  }
}

* ---- P4: non-poisson is untouched - the gate never fires
use `b', clear
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
scalar p4 = _b[main_att]
di "P4_nonpois_att=" p4
if p4 >= . {
  di as error "P4 FAIL: non-poisson run broken"
  local ++fails
}

* ---- P5: ppmlhdfe never posts e(df_r) (missing, and `. < 1' is
* false), so a too-few-clusters guard keyed on e(df_r) alone would stop the reghdfe path with
* rc 459 and let the same one-cluster input complete under poisson with every SE missing. the
* worker's guard also reads e(N_clust), which ppmlhdfe does post. P5a is the discriminating
* leg (poisson, rc 459 expected); P5b is the reghdfe parity anchor; P5c is an unclustered
* poisson run, where e(N_clust) is unposted and the cluster-count clause must stay false.
use `b', clear
gen byte one = 1
cap qui wooldid ycount i t ttre, att cluster(one) poisson esprelength(1) espostlength(1)
local p5arc = _rc
di "P5a_pois_onecluster_rc=" `p5arc'
if `p5arc' != 459 {
  di as error "P5a FAIL: poisson + cluster(one) rc " `p5arc' " (expected 459, as on the reghdfe path)"
  local ++fails
}
use `b', clear
gen byte one = 1
cap qui wooldid y i t ttre, att cluster(one) esprelength(1) espostlength(1)
local p5brc = _rc
di "P5b_reghdfe_onecluster_rc=" `p5brc'
if `p5brc' != 459 {
  di as error "P5b FAIL: reghdfe + cluster(one) rc " `p5brc' " (expected 459)"
  local ++fails
}
use `b', clear
cap qui wooldid ycount i t ttre, att poisson esprelength(1) espostlength(1)
local p5crc = _rc
local p5cse .
cap matrix P5 = e(wdidmainresults)
if _rc == 0 local p5cse = P5[1,2]
di "P5c_pois_robust_rc=" `p5crc' " se=" `p5cse'
if `p5crc' != 0 | `p5cse' >= . | `p5cse' <= 0 {
  di as error "P5c FAIL: unclustered poisson rc " `p5crc' " or non-finite SE (the cluster-count clause must not fire when e(N_clust) is unposted)"
  local ++fails
}

* ---- P6: labels keyed on the operator alone
* would title a poisson dyex figure "Semi-elasticities (dyex)", the reverse of the help: on the
* linear index dyex is the elasticity of E[y]. Under poisson with contreat() dyex is
* "Elasticities (dyex)" in the cfx titles (e(wdid_cfxttl1)), the ES plot's AME title and
* the ame histogram's axis title, and in the table header "Presented as Elasticities (dyex)".
* dydx, the default, is named as on a linear run: "Post-treatment Effects Across the <contreat>
* distribution", "Cohort-Specific Average Marginal Treatment Effects" on the histogram axis,
* "AME Effects (log points) on <y> by Horizon" on the full-sample ES plot and "AME Effects on <y>
* by Horizon" on the subgroup ones (the dydx case runs with subgroups() for these), and it is
* not presented as anything in the header (its main title is the plain poisson one, "...:
* Effects in Log Points"). In the dydx case "Semi-elasticities (dydx)" must be in no stored
* title (every e() macro, and the hidden per-plot titles e(wdid_cfxttl<k>) and
* e(wdid_cfxytx<k>)), no saved .gph file and no printed line. Linear runs and binary poisson
* runs keep their labels. The plots are read from the saved .gph files, the header from a log
* (none of the needles is in the echoed command). Each check is taken as the file is read, so
* no file's contents ever pass through a macro
local p6ls = c(linesize)
set linesize 255
local p6n 0
* case: poisson flag, operator (dyex is contreatelasticity, dydx the default), then the
* needles that must be present in the cfx title, the header log, the ES ame plot and the ame_i
* histogram ("-" = no check), then a needle that must be ABSENT from the header log, then extra
* options ("-" = none), the needle for the ame ES plot of each of the two subgroups, and a
* needle that must be absent from every stored title, saved .gph file and the log
local p6c1 pdyex poisson dyex "Post-treatment Elasticities (dyex) Across" "Presented as Elasticities (dyex)" "AME Elasticities (dyex)" "Treatment Elasticities (dyex)" "Semi-elasticities" "-" "-" "-"
local p6c2 pdydx poisson dydx "Post-treatment Effects Across the intensity distribution" "Main Poisson Regression Results (Full Estimation Sample): Effects in Log Points" "AME Effects (log points) on y by Horizon" "Cohort-Specific Average Marginal Treatment Effects" "Presented as" "subgroups(sg)" "AME Effects on y by Horizon" "Semi-elasticities (dydx)"
local p6c3 ldyex "" dyex "Post-treatment Semi-elasticities (dyex) Across" "Presented as Semi-elasticities (dyex)" "AME Semi-elasticities (dyex)" "Treatment Semi-elasticities (dyex)" "Presented as Elasticities" "-" "-" "-"
local p6c4 ldydx "" dydx "Post-treatment Effects Across" "-" "AME Effects" "Treatment Effects" "Presented as" "-" "-" "-"
local p6c5 pbin poisson "" "-" "-" "-" "-" "Presented as" "-" "-" "-"
forval k = 1/5 {
  local c : word 1 of `p6c`k''
  local p6opt : word 2 of `p6c`k''
  local p6cet : word 3 of `p6c`k''
  local nt : word 4 of `p6c`k''
  local nh : word 5 of `p6c`k''
  local ne : word 6 of `p6c`k''
  local ni : word 7 of `p6c`k''
  local nx : word 8 of `p6c`k''
  local p6xo : word 9 of `p6c`k''
  if "`p6xo'" == "-" local p6xo
  local nsg : word 10 of `p6c`k''
  local nz : word 11 of `p6c`k''
  use "`REPO'/test/data/dta_cont.dta", clear
  qui xtile p6bin = intensity, nq(3)
  qui gen byte sg = mod(i, 2)
  local p6el = cond("`p6cet'" == "dyex", "contreatelasticity", "")
  local p6ct contreat(intensity) contreatcontrols(basic) `p6el' makecfxplots cfxlattice(p6bin)
  if "`p6cet'" == "" local p6ct
  cap erase p6_`c'.txt
  qui log using p6_`c'.txt, text replace name(p6log)
  cap noi wooldid y i t ttre, att att_i `p6ct' cluster(i) `p6opt' safety(off) esprelength(1) espostlength(1) makeplots histogramcohorteffects saveplots(p6`c', replace) `p6xo'
  local p6rc = _rc
  qui log close p6log
  local p6t `"`e(wdid_cfxttl1)'"'
  local miss
  if `p6rc' != 0 local miss `miss' rc`p6rc'
  if "`nt'" != "-" & strpos(`"`p6t'"', "`nt'") == 0 local miss `miss' cfxtitle
  if "`nh'" != "-" & strpos(fileread("p6_`c'.txt"), "`nh'") == 0 local miss `miss' header
  if strpos(fileread("p6_`c'.txt"), "`nx'") > 0 local miss `miss' header-absent
  if "`ne'" != "-" {
    cap confirm file p6`c'_ES_ame.gph
    if _rc != 0 local miss `miss' esfile
    else if strpos(fileread("p6`c'_ES_ame.gph"), "`ne'") == 0 local miss `miss' esplot
  }
  if "`ni'" != "-" {
    cap confirm file p6`c'_hist_ame_i.gph
    if _rc != 0 local miss `miss' histfile
    else if strpos(fileread("p6`c'_hist_ame_i.gph"), "`ni'") == 0 local miss `miss' hist
  }
  if "`nsg'" != "-" {
    foreach s in 0 1 {
      cap confirm file p6`c'_ES_ame_sg`s'.gph
      if _rc != 0 local miss `miss' sgesfile`s'
      else if strpos(fileread("p6`c'_ES_ame_sg`s'.gph"), "`nsg'") == 0 local miss `miss' sgesplot`s'
    }
  }
  * the absent-everywhere needle: every posted e() macro, the hidden per-plot titles (at least
  * one of which must be non-empty, so the check reads something), every saved .gph file (at
  * least one) and the log
  local p6zg 0
  if "`nz'" != "-" {
    foreach m in `: e(macros)' {
      if strpos(`"`e(`m')'"', "`nz'") > 0 local miss `miss' stored-`m'
    }
    local p6zk = wordcount("`e(wdid_cfxmats)'")
    if `p6zk' == 0 local miss `miss' nostoredtitles
    forval j = 1/`p6zk' {
      if `"`e(wdid_cfxttl`j')'"' == "" local miss `miss' emptyttl`j'
      if strpos(`"`e(wdid_cfxttl`j')'"', "`nz'") > 0 local miss `miss' storedttl`j'
      if strpos(`"`e(wdid_cfxytx`j')'"', "`nz'") > 0 local miss `miss' storedytx`j'
    }
    local p6g : dir . files "p6`c'*.gph"
    foreach f of local p6g {
      local ++p6zg
      if strpos(fileread("`f'"), "`nz'") > 0 local miss `miss' gph-`f'
    }
    if `p6zg' == 0 local miss `miss' nogph
    if strpos(fileread("p6_`c'.txt"), "`nz'") > 0 local miss `miss' log-absent
  }
  di `"P6_`c' rc=`p6rc' cfxttl1=[`p6t'] gph files read for the absent needle=`p6zg' misses=[`miss']"'
  if "`miss'" != "" local ++p6n
  local p6f : dir . files "p6`c'*"
  foreach f of local p6f {
    cap erase "`f'"
  }
  cap erase p6_`c'.txt
}
set linesize `p6ls'
if `p6n' > 0 {
  di as error "P6 FAIL: `p6n' of 5 poisson/linear dose-effect label cases missed a title check"
  local ++fails
}

* ---- P6b: poisson table titles. "Effects in Log Points" is on the main results title only: the
* main title line ends with it, the subgroup titles and the pairwise title do not carry it. No
* printed line holds "dydx)", so no table title says "(dydx)". Two poisson runs with subgroups():
* a binary one and a contreat() dydx one. The log is read line by line at linesize 255, so
* each title is one line; none of the needles is in the echoed command
local p6bls = c(linesize)
set linesize 255
local p6bn 0
foreach c in bin cdydx {
  if "`c'" == "bin" {
    use `b', clear
    local p6bcmd ycount i t ttre, att cluster(i) poisson esprelength(1) espostlength(1) subgroups(sg)
  }
  else {
    use "`REPO'/test/data/dta_cont.dta", clear
    qui gen byte sg = mod(i, 2)
    local p6bcmd y i t ttre, att contreat(intensity) contreatcontrols(basic) cluster(i) poisson safety(off) esprelength(1) espostlength(1) subgroups(sg)
  }
  cap erase p6b_`c'.txt
  qui log using p6b_`c'.txt, text replace name(p6blog)
  cap noi wooldid `p6bcmd'
  local p6brc = _rc
  qui log close p6blog
  local nmain 0
  local mainok 0
  local nsg 0
  local sglp 0
  local npw 0
  local pwlp 0
  local ndydx 0
  tempname fh
  file open `fh' using p6b_`c'.txt, read text
  file read `fh' ln
  while r(eof) == 0 {
    local lt = strtrim(`"`macval(ln)'"')
    if strpos(`"`lt'"', "Main Poisson Regression Results (Full Estimation Sample):") == 1 {
      local ++nmain
      if substr(`"`lt'"', -21, .) == "Effects in Log Points" local ++mainok
    }
    if strpos(`"`lt'"', "Poisson Regression Results for Subgroup ") == 1 {
      local ++nsg
      if strpos(`"`lt'"', "Log Points") > 0 local ++sglp
    }
    if strpos(`"`lt'"', "Pairwise Comparisons of Different Subgroups' Estimates:") == 1 {
      local ++npw
      if strpos(`"`lt'"', "Log Points") > 0 local ++pwlp
    }
    if strpos(`"`macval(ln)'"', "dydx)") > 0 local ++ndydx
    file read `fh' ln
  }
  file close `fh'
  cap erase p6b_`c'.txt
  di "P6b_`c' rc=`p6brc' main titles=`nmain' ending in Effects in Log Points=`mainok' subgroup titles=`nsg' with Log Points=`sglp' pairwise titles=`npw' with Log Points=`pwlp' lines with dydx)=`ndydx'"
  if `p6brc' != 0 | `nmain' != 1 | `mainok' != 1 | `nsg' != 2 | `sglp' != 0 | `npw' != 1 | `pwlp' != 0 | `ndydx' != 0 local ++p6bn
}
set linesize `p6bls'
if `p6bn' > 0 {
  di as error "P6b FAIL: `p6bn' of 2 poisson subgroup runs missed a table-title check"
  local ++fails
}

* ---- P8: ppmlhdfe 2.3.0's slope
* preconditioner stops r(3201) on any absorbed factor carrying two or more slopes, and wooldid
* would build two such terms itself: the dose polynomial under contreatpoly(2+) with a lattice
* or a byX control, and woolcontrols() of two or more variables (i.i##c.(x1 x2), i.t##c.(z1 z2)
* and the cell slopes on the de-meaned x1 and x2 in absorb()). Absorbed as one term each, both
* runs stop r(3201) and post nothing. The dose polynomial enters the regression explicitly with the ccnoabsorb spelling
* (splitting it across copies of its factor converged far too slowly), so P8a must equal its
* ccnoabsorb twin bit for bit. woolcontrols()'s absorbed terms are split into one absorbed term
* per variable, so P8b's point estimates must equal its noabsorb twin, where every slope is a
* regressor, to 1e-8, and its standard error the twin's to 1e-6 relative (ppmlhdfe's
* convergence)
local CCD "`REPO'/test/suite/data/continuous_control_dense.dta"
local p8n 0
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, contreat(dose) contreatcontrols(byTreated) contreatpoly(2) poisson
local p8arc = _rc
tempname p8ab p8bb p8bv p8cb p8ob p8ov
if `p8arc' == 0 matrix `p8ab' = e(b)
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, contreat(dose) contreatcontrols(byTreated) contreatpoly(2) poisson ccnoabsorb
local p8anrc = _rc
local p8ad .
if `p8arc' == 0 & `p8anrc' == 0 local p8ad = mreldif(`p8ab', e(b))
di "P8a_poly_bytreated rc=`p8arc' twin_rc=`p8anrc' mreldif_b_vs_ccnoabsorb=`p8ad'"
if `p8arc' != 0 | `p8ad' != 0 {
  di as error "P8a FAIL: poisson + byTreated + contreatpoly(2) must run and equal its ccnoabsorb twin bit for bit"
  local ++p8n
}
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, poisson woolcontrols(x1 x2)
local p8brc = _rc
local p8bse .
if `p8brc' == 0 {
  matrix `p8bb' = e(b)
  cap matrix `p8bv' = e(V)
  if _rc == 0 local p8bse = sqrt(`p8bv'[1,1])
}
use "`CCD'", clear
cap qui wooldid y_count cohort t ttre, poisson woolcontrols(x1 x2, noabsorb)
local p8crc = _rc
local p8bd .
local p8sd .
if `p8brc' == 0 & `p8crc' == 0 {
  local p8bd = mreldif(`p8bb', e(b))
  cap local p8sd = abs(`p8bse'/sqrt(e(V)[1,1]) - 1)
}
di "P8b_woolcontrols_two rc=`p8brc' twin_rc=`p8crc' se=`p8bse' mreldif_b_vs_noabsorb=`p8bd' se_reldif=`p8sd'"
if `p8brc' != 0 | `p8crc' != 0 | `p8bd' > 1e-8 | `p8bse' >= . | `p8sd' > 1e-6 {
  di as error "P8b FAIL: poisson + woolcontrols(x1 x2) must run with a standard error and match its noabsorb twin to 1e-8 (se to 1e-6)"
  local ++p8n
}
if `p8n' > 0 local ++fails

* ---- P10: on plain basic
* poisson the pooled dose control i.null##c.(ringer) is a slope on a one-level factor, which
* ppmlhdfe 2.3.0's slope preconditioner cannot absorb: absorbed, every such run would fail its
* first fit r(3200), print the four-line fallback caution and report the re-fit with the
* control as an explicit regressor. That spelling is built up front. P10a: no caution prints
* and the results are the fallback re-fit's, e(b) and the diagonal of e(V) pinned at %21x from
* a fallback-path run in its own Stata session. P10b: a one-level slope of the
* user's own in fe() still prints the caution and stops r(3200). The needle is read from logs closed
* before it is used, and appears in no command echoed while they are open
local p10ls = c(linesize)
set linesize 255
local p10needle "initial estimation of ppmlhdfe failed"
local p10pin main_att +1.6029ba44662f0X-003 +1.c1b42ebbbbe6aX-013 pretreatment_att -1.85401f6bde400X-009 +1.349c47b0b6b2aX-013 ///
  main_ame +1.3df4d64decd86X-005 +1.65ba10d9a9715X-00e pretreatment_ame -1.48c44fcd7c90eX-005 +1.06bcda5ae0e79X-00e ///
  ES_att_pre1 -1.85401f6bde400X-009 +1.349c47b0b6b2aX-013 ES_att_post0 +1.c1c9585e38ae0X-004 +1.1412fc44a2574X-012 ///
  ES_ame_pre1 -1.48c44fcd7c90eX-005 +1.06bcda5ae0e79X-00e ES_ame_post0 +1.095c60902dbb9X-004 +1.44e79eef59917X-00d
use "`CCD'", clear
cap erase p10a.txt
qui log using p10a.txt, text replace name(p10log)
cap noi wooldid y_count cohort t ttre, contreat(dose) contreatcontrols(basic) poisson esprelength(1) espostlength(1)
local p10arc = _rc
qui log close p10log
local p10acau = strpos(fileread("p10a.txt"), "`p10needle'") > 0
cap erase p10a.txt
local p10miss
tempname p10b p10v
if `p10arc' == 0 {
  matrix `p10b' = e(b)
  cap matrix `p10v' = e(V)
  if _rc != 0 local p10miss noV
  else {
    tokenize `p10pin'
    local j 1
    while "``j''" != "" {
      local jb = `j' + 1
      local jv = `j' + 2
      local c = colnumb(`p10b', "``j''")
      local hb .
      local hv .
      * a 1e-10 relative comparison, not a bitwise one: the last bits of a ppmlhdfe fit move
      * with the number of Stata-MP processors (measured)
      local okb 0
      if `c' < . {
        local hb : di %21x `p10b'[1, `c']
        local hv : di %21x `p10v'[`c', `c']
        local okb = reldif(`p10b'[1, `c'], real("``jb''")) < 1e-10 & reldif(`p10v'[`c', `c'], real("``jv''")) < 1e-10
      }
      if !`okb' local p10miss `p10miss' ``j''
      local j = `j' + 3
    }
  }
}
use "`CCD'", clear
gen byte one = 1
cap erase p10u.txt
qui log using p10u.txt, text replace name(p10log)
cap noi wooldid y_count cohort t ttre, contreat(dose) contreatcontrols(basic) poisson fe(i.one#c.x1)
local p10urc = _rc
qui log close p10log
local p10ucau = strpos(fileread("p10u.txt"), "`p10needle'") > 0
* P10c: the fallback's second line names only the
* continuous treatment controls; time-trend controls never enter absorb()
local p10unew = strpos(fileread("p10u.txt"), "Falling back to estimation with ppmlhdfe, with any continuous treatment controls moved out of the absorb() statement and into the main regression.") > 0
local p10uold = strpos(fileread("p10u.txt"), "time-trend controls") > 0
cap erase p10u.txt
set linesize `p10ls'
di "P10a_plainbasic rc=`p10arc' caution=`p10acau' pin_misses=[`p10miss'] | P10b_user_onelevel rc=`p10urc' caution=`p10ucau'"
di "P10c fallback second line: new=`p10unew' old=`p10uold'"
if !`p10unew' | `p10uold' {
  di as error "P10c FAIL: the r(3200) fallback's second line must name only the continuous treatment controls"
  local ++fails
}
if `p10arc' != 0 | `p10acau' | "`p10miss'" != "" | `p10urc' != 3200 | !`p10ucau' {
  di as error "P10 FAIL: plain basic poisson must fit first time with the old re-fit's results, and a one-level fe() slope must still caution and stop r(3200)"
  local ++fails
}

if `fails' == 0 di as result "POISMARGINS_ALL_PASS"
else di as error "POISMARGINS_FAILS=`fails'"

* fastnose_grid.do — fastnose parity grid
*
* For each of 22 grid configs, wooldid runs FULL and with `fastnose` added, and every
* shared e(b) entry is compared MATCHED BY COLUMN NAME (never position) — plus
* e(iteffects) cell-by-cell when the config includes iteffects. PASS iff for every
* entry |diff| <= 1e-12 OR reldif <= 1e-10. Any missing-vs-nonmissing flip or
* column-name-set mismatch = FAIL naming the config, column, and both values.
* Worst |diff| / reldif per config is displayed even on pass (FGRID info lines).
*
* reldif here is the MAGNITUDE-relative difference |a-b|/max(|a|,|b|) (0 when a==b):
* Stata's own reldif(), |a-b|/(|b|+1), is always <= |a-b|, which would make the
* rule's "|diff| <= 1e-12 OR" arm redundant; the two-arm rule is only coherent with
* the magnitude-relative form, which also matches the sthlp's characterization of the
* documented fast-path divergence (~1e-15 abs, rel up to ~1e-13 on subgroup pairwise
* contrasts; wooldid.sthlp fastnose entry). Note: an entry that is ~0 in one leg and
* exactly 0 in the other can post worst_rel near 1 while PASSING via the abs arm —
* the FGRID worst_rel figure is informational, not itself a gate.
*
* Design notes:
*  - e(iteffects) keeps POPULATED se/p/lb/ub columns under fastnose: those SEs come
*    from the stage-1 regression's coefficient-level VCE, not from margins (which is
*    what fastnose skips), so all 15 columns are compared cell-by-cell.
*  - iteffects x contreat() is refused by design ("iteffects is not available with
*    contreat(): the cohort-by-period interaction coefficients are dose-zero
*    intercepts under a continuous treatment, not treatment effects."), so the
*    continuous-side iteffects config (c_it) is dta_cont WITHOUT contreat.
*  - poisson x [aw=w] is refused (rc 198), and the poisson + ES-window full leg runs
*    ~5.3 minutes on dta_binary (the very margins cost fastnose exists to skip) —
*    far over this suite's runtime budget — so the second poisson config is
*    poisson + iteffects (~19s full leg) instead.
*
* Refusal contract: fastnose x pretrendtest(80) must be refused loudly, rc 198 (pinned
* empirically on this build and asserted exactly below). The base call is valid without
* fastnose, so the fastnose gate is the screen that fires: "Error: fastnose is not
* compatible with pretrendtest().". pretrendtest() itself requires esfixedbaseperiod
* (wooldid_ptpcheck screen), so the call carries esfixedbaseperiod - without it the ptpcheck
* screen fires first (also rc 198, but a different, non-fastnose message).
* Ignored, not refused: fastnose with impvalues, and with randinf() under ritstat.
* fastnose is cleared there with a caution, and those legs assert that the run completes,
* prints the caution once and posts what the same call without fastnose posts.
* Honoured: under randinf() without ritstat, fastnose is the fast mode. That leg asserts the
* run completes with no caution and no e(V), and matches the same call without fastnose
* (e(b) and the randomization inference p-values bitwise).
* The randinf() calls carry randinf(shuffle) reps(20) + cluster() for the combination to
* be reachable (ritstat without randinf() trips the earlier "require(s) the
* randinf() option" screen instead).
*
* Args: 1 = path to wooldid.ado (file or dir); 2 = suite data dir (contains dta_binary.dta).
* Run:  "<stata>" -e do fastnose_grid.do <adopath> <datadir>
*    -> expect FASTNOSE_GRID_ALL_PASS

clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 97531
set sortseed 97531

local ADO `1'
if `"`ADO'"' == "" local ADO ../../../../../wooldidinstall/wooldid.ado
if substr(`"`ADO'"', -4, .) != ".ado" local ADO `ADO'/wooldid.ado
do `"`ADO'"'
local DATA `2'
if `"`DATA'"' == "" local DATA ../../../../data

global pf 0

**************************** comparison machinery ****************************
* fgcmp: name-matched cell-by-cell comparison of two result matrices.
* Accumulates worst diffs in scalars __fgwabs/__fgwrel (reset per config by fgreset)
* and posts the violation count in __fgviol. At most 10 violating cells are printed
* per comparison (with a suppression note); the wrapper fgchk turns any violation
* into one $pf increment.
mata:
void fgcmp(string scalar cfg, string scalar what, string scalar mfull, string scalar mfast)
{
    real matrix A, B
    string matrix sf, sn
    string colvector fn, gn
    real colvector map, idx
    real scalar k, nr, r, j, a, b, ad, rd, viol, shown, wa, wr, nmiss

    A  = st_matrix(mfull)
    B  = st_matrix(mfast)
    sf = st_matrixcolstripe(mfull)
    sn = st_matrixcolstripe(mfast)
    fn = strtrim(sf[., 1]) :+ ":" :+ strtrim(sf[., 2])
    gn = strtrim(sn[., 1]) :+ ":" :+ strtrim(sn[., 2])
    viol = 0

    if (rows(A) != rows(B)) {
        printf("{err}FGRID %s FAIL: %s row count differs: full=%g fastnose=%g\n",
               cfg, what, rows(A), rows(B))
        st_numscalar("__fgviol", 1)
        return
    }
    if (cols(A) != cols(B)) {
        printf("{err}FGRID %s FAIL: %s column-name sets differ: full has %g cols, fastnose has %g\n",
               cfg, what, cols(A), cols(B))
        nmiss = 0
        for (j = 1; j <= cols(A); j++) {
            if (sum(gn :== fn[j]) == 0) {
                if (nmiss++ < 5) printf("{err}FGRID %s FAIL: %s column %s present in full leg only\n", cfg, what, fn[j])
            }
        }
        nmiss = 0
        for (j = 1; j <= cols(B); j++) {
            if (sum(fn :== gn[j]) == 0) {
                if (nmiss++ < 5) printf("{err}FGRID %s FAIL: %s column %s present in fastnose leg only\n", cfg, what, gn[j])
            }
        }
        st_numscalar("__fgviol", 1)
        return
    }
    k = cols(A)
    if (fn == gn) map = (1::k)      // ordered-identical names: 1:1 name alignment
    else {
        // orders differ: match by name, which needs unique names on both sides
        if (rows(uniqrows(fn)) != k | rows(uniqrows(gn)) != k) {
            printf("{err}FGRID %s FAIL: %s column names not unique and column orders differ; cannot match by name\n",
                   cfg, what)
            st_numscalar("__fgviol", 1)
            return
        }
        map = J(k, 1, 0)
        for (j = 1; j <= k; j++) {
            idx = selectindex(gn :== fn[j])
            if (rows(idx) != 1) {
                printf("{err}FGRID %s FAIL: %s column %s present in full leg but not fastnose leg\n",
                       cfg, what, fn[j])
                viol++
            }
            else map[j] = idx[1]
        }
        if (viol > 0) {
            st_numscalar("__fgviol", viol)
            return
        }
    }

    wa = st_numscalar("__fgwabs")
    wr = st_numscalar("__fgwrel")
    nr = rows(A)
    shown = 0
    for (j = 1; j <= k; j++) {
        for (r = 1; r <= nr; r++) {
            a = A[r, j]
            b = B[r, map[j]]
            if (a >= . & b >= .) continue                      // missing in both: equal
            if ((a >= .) != (b >= .)) {                        // missing-vs-nonmissing flip
                viol++
                if (shown++ < 10) {
                    printf("{err}FGRID %s FAIL: %s col %s row %g: missing flip: full=%21.15g fastnose=%21.15g\n",
                           cfg, what, fn[j], r, a, b)
                }
                continue
            }
            ad = abs(a - b)
            rd = (ad == 0 ? 0 : ad / max((abs(a), abs(b))))
            if (ad > wa) wa = ad
            if (rd > wr) wr = rd
            if (!(ad <= 1e-12 | rd <= 1e-10)) {
                viol++
                if (shown++ < 10) {
                    printf("{err}FGRID %s FAIL: %s col %s row %g: full=%21.15g fastnose=%21.15g absdiff=%10.3e reldiff=%10.3e\n",
                           cfg, what, fn[j], r, a, b, ad, rd)
                }
            }
        }
    }
    if (viol > 10) printf("{err}FGRID %s FAIL: %s: %g further violating cells suppressed\n", cfg, what, viol - 10)
    st_numscalar("__fgwabs", wa)
    st_numscalar("__fgwrel", wr)
    st_numscalar("__fgviol", viol)
}
end

cap prog drop fgreset
prog def fgreset
  scalar __fgwabs = 0
  scalar __fgwrel = 0
end

cap prog drop fgchk
prog def fgchk
  * fgchk <cfg> <eb|iteff> <fullmat> <fastmat>
  args cfg what mfull mfast
  local disp "e(b)"
  if "`what'" == "iteff" local disp "e(iteffects)"
  scalar __fgviol = 0
  mata: fgcmp("`cfg'", "`disp'", "`mfull'", "`mfast'")
  if scalar(__fgviol) > 0 {
    dis as error "FGRID `cfg' FAIL: `disp' comparison: " scalar(__fgviol) " violating entries (see lines above)"
    global pf = $pf + 1
  }
end

cap prog drop fgline
prog def fgline
  args cfg
  dis "FGRID `cfg' worst_abs=" %10.3e scalar(__fgwabs) " worst_rel=" %10.3e scalar(__fgwrel)
end

**************************** grid configs ****************************
* nm = config name; ds = dataset; gt = 1 if e(iteffects) is compared; cm = the wooldid
* call after "wooldid " (the fastnose leg appends " fastnose" at the end of the options).
* dta_cont gets sg = mod(i,2)+1 generated on load (runbattery.do precedent).
local nm1  b_att
local ds1  dta_binary
local gt1  0
local cm1  `"y i t ttre, att cluster(i)"'
local nm2  b_espool
local ds2  dta_binary
local gt2  0
local cm2  `"y i t ttre, att cluster(i) esprelength(3) espostlength(3)"'
local nm3  b_esf
local ds3  dta_binary
local gt3  0
local cm3  `"y i t ttre, att cluster(i) esprelength(3) espostlength(3) esfixedbaseperiod esrelativeto(-2)"'
local nm4  b_aw
local ds4  dta_binary
local gt4  0
local cm4  `"y i t ttre [aw=w], att cluster(i) esprelength(2) espostlength(2)"'
local nm5  b_pw
local ds5  dta_binary
local gt5  0
local cm5  `"y i t ttre [pw=w], att cluster(i) esprelength(2) espostlength(2)"'
local nm6  b_att_attit
local ds6  dta_binary
local gt6  0
local cm6  `"y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2)"'
local nm7  b_atti
local ds7  dta_binary
local gt7  0
local cm7  `"y i t ttre, att_i cluster(i)"'
local nm8  b_sg_noes
local ds8  dta_binary
local gt8  0
local cm8  `"y i t ttre, att cluster(i) subgroups(sg)"'
local nm9  b_sg_es
local ds9  dta_binary
local gt9  0
local cm9  `"y i t ttre, att cluster(i) subgroups(sg) esprelength(2) espostlength(2)"'
local nm10 b_sg_attit
local ds10 dta_binary
local gt10 0
local cm10 `"y i t ttre, att_it cluster(i) subgroups(sg) esprelength(2) espostlength(2)"'
local nm11 b_pois
local ds11 dta_binary
local gt11 0
local cm11 `"ycount i t ttre, att cluster(i) poisson"'
local nm12 b_pois_it
local ds12 dta_binary
local gt12 1
local cm12 `"ycount i t ttre, att cluster(i) poisson iteffects"'
local nm13 b_attitime
local ds13 dta_binary
local gt13 0
local cm13 `"y i t ttre, att_itime cluster(i) esprelength(2) espostlength(2)"'
local nm14 b_sink
local ds14 dta_binary
local gt14 1
local cm14 `"y i t ttre [aw=w], att att_it cluster(i) subgroups(sg) esprelength(2) espostlength(2) esfixedbaseperiod esrelativeto(-2) iteffects"'
* the analytic continuous configs clustered at i or at cohort (c_basic, c_lattice, c_esf, c_sg)
* carry safety(off) on both legs: every treated cell there lies inside one cluster, which
* refuses the full leg under default safety, and safety(off) leaves e(b) unchanged
local nm15 c_basic
local ds15 dta_cont
local gt15 0
local cm15 `"y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) safety(off)"'
local nm16 c_uz
local ds16 dta_cont
local gt16 0
local cm16 `"y i t ttre, contreat(intensity_uz) contreatcontrols(untreatedZero) safety(off) cluster(i) esprelength(2) espostlength(2)"'
* the two lattice configs run on the suite's dense continuous fixture, where every treated
* cohort-period-by-bin piece of lattice(all 3) holds dose variation (on dta_cont the lattice
* has single-dose pieces and the run is refused)
local nm17 c_lattice
local ds17 ../suite/data/continuous_control_dense
local gt17 0
local cm17 `"y_cont_common cohort t ttre [aw=analytic_weight], contreat(dose_common) contreatcontrols(basic) lattice(all 3) cluster(cohort) esprelength(2) espostlength(2) safety(off)"'
local nm18 c_it
local ds18 dta_cont
local gt18 1
local cm18 `"y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects"'
local nm19 c_esf
local ds19 dta_cont
local gt19 0
local cm19 `"y i t ttre, contreat(intensity) contreatcontrols(basic) esfixedbaseperiod esprelength(3) espostlength(3) cluster(i) safety(off)"'
local nm20 c_sg
local ds20 dta_cont
local gt20 0
local cm20 `"y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)"'
local nm21 b_it_aw
local ds21 dta_binary
local gt21 1
local cm21 `"y i t ttre [aw=w], att att_it cluster(i) esprelength(2) espostlength(2) iteffects"'
* c_lattice_robust: the c_lattice call with no cluster() (the default robust variance) in
* place of cluster(cohort), so no containment screen and no all-zero-VCE refit can
* fire - lattice + contreat + aweight + fastnose end to end at the unrelaxed tolerance
local nm22 c_lattice_robust
local ds22 ../suite/data/continuous_control_dense
local gt22 0
local cm22 `"y_cont_common cohort t ttre [aw=analytic_weight], contreat(dose_common) contreatcontrols(basic) lattice(all 3) esprelength(2) espostlength(2)"'
local NC 22

**************************** parity grid ****************************
forvalues k = 1/`NC' {
  local cfg `nm`k''

  * ---- full leg ----
  use `"`DATA'/`ds`k''.dta"', clear
  if "`ds`k''" == "dta_cont" qui gen sg = mod(i,2)+1
  cap noi wooldid `cm`k''
  if _rc != 0 {
    dis as error "FGRID `cfg' FAIL: full leg rc=" _rc " [wooldid `cm`k'']"
    global pf = $pf + 1
    continue
  }
  tempname BF GF BN GN
  matrix `BF' = e(b)
  if `gt`k'' == 1 matrix `GF' = e(iteffects)

  * ---- fastnose leg (fresh data load) ----
  use `"`DATA'/`ds`k''.dta"', clear
  if "`ds`k''" == "dta_cont" qui gen sg = mod(i,2)+1
  cap noi wooldid `cm`k'' fastnose
  if _rc != 0 {
    dis as error "FGRID `cfg' FAIL: fastnose leg rc=" _rc " [wooldid `cm`k'' fastnose]"
    global pf = $pf + 1
    cap matrix drop `BF'
    cap matrix drop `GF'
    continue
  }
  matrix `BN' = e(b)
  if `gt`k'' == 1 matrix `GN' = e(iteffects)

  * ---- compare ----
  fgreset
  fgchk `cfg' eb `BF' `BN'
  if `gt`k'' == 1 fgchk `cfg' iteff `GF' `GN'
  fgline `cfg'

  cap matrix drop `BF'
  cap matrix drop `BN'
  cap matrix drop `GF'
  cap matrix drop `GN'
}

**************************** refusal contract ****************************
* The base call below runs rc 0 without fastnose (probed); with fastnose the pinned
* refusal is exactly rc 198. rc 0 = not-refused FAIL; any other rc = wrong-screen FAIL.

cap prog drop fgref
prog def fgref
  * fgref <label> <observed rc>
  args lbl rc
  if `rc' == 0 {
    dis as error "FGRID refuse_`lbl' FAIL: fastnose + `lbl' was NOT refused (rc 0)"
    global pf = $pf + 1
  }
  else if `rc' != 198 {
    dis as error "FGRID refuse_`lbl' FAIL: expected rc 198, observed rc=" `rc'
    global pf = $pf + 1
  }
  else dis "FGRID refuse_`lbl' ok: rc=198"
end

* esfixedbaseperiod is required by pretrendtest() itself; without it the ptpcheck
* screen fires first (also rc 198 but not the fastnose gate), so it is on the call
use `"`DATA'/dta_binary.dta"', clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(3) esfixedbaseperiod pretrendtest(80) fastnose
fgref pretrendtest `=_rc'

* impvalues: not a refusal. fastnose with impvalues prints a caution and is cleared, so
* the run must complete and post exactly what the same call without fastnose posts
* (impvalues already skips the margins variance fastnose would)
use `"`DATA'/dta_binary.dta"', clear
qui log using fgrid_imp.txt, text replace name(fgimp)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) impvalues fastnose
local fgirc = _rc
qui log close fgimp
local fgicau = strpos(fileread("fgrid_imp.txt"), "Caution: fastnose ignored with impvalues.") > 0
cap erase fgrid_imp.txt
tempname FGIB FGIR
if `fgirc' == 0 {
  matrix `FGIB' = e(b)
  matrix `FGIR' = e(wdidmainresults)
}
use `"`DATA'/dta_binary.dta"', clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) impvalues
local fgirc0 = _rc
local fgibad 1
if `fgirc' == 0 & `fgirc0' == 0 {
  local fgibad = (mreldif(`FGIB', e(b)) != 0) | (mreldif(`FGIR', e(wdidmainresults)) != 0)
}
if `fgirc' != 0 | `fgicau' != 1 | `fgibad' {
  dis as error "FGRID caution_impvalues FAIL: rc=`fgirc' caution=`fgicau' differs_from_plain_impvalues=`fgibad' (want 0 1 0)"
  global pf = $pf + 1
}
else dis "FGRID caution_impvalues ok: rc=0, caution printed, e() identical to plain impvalues"

* ritstat: fastnose is ignored with a caution, so the run must complete and post the same
* estimates and randomization inference p-values as the same call (same seed) without
* fastnose, and the rerandomizations' standard errors are posted
local fgcaut "Caution: fastnose ignored with randinf()."
foreach o in ritstat {
  use `"`DATA'/dta_binary.dta"', clear
  qui log using fgrid_ri.txt, text replace name(fgri)
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(20) `o' fastnose
  local fgprc = _rc
  qui log close fgri
  local fgplg = fileread("fgrid_ri.txt")
  local fgpcau = (strlen(`"`fgplg'"') - strlen(subinstr(`"`fgplg'"', "`fgcaut'", "", .))) / strlen("`fgcaut'")
  cap erase fgrid_ri.txt
  cap confirm matrix e(ridist_se)
  local fgpse = _rc == 0
  tempname FGPB FGPP
  if `fgprc' == 0 {
    matrix `FGPB' = e(b)
    matrix `FGPP' = e(ri_p)
  }
  use `"`DATA'/dta_binary.dta"', clear
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(20) `o'
  local fgprc0 = _rc
  local fgpbad 1
  if `fgprc' == 0 & `fgprc0' == 0 {
    local fgpbad = (mreldif(`FGPB', e(b)) != 0) | (mreldif(`FGPP', e(ri_p)) != 0)
  }
  if `fgprc' != 0 | `fgpcau' != 1 | !`fgpse' | `fgpbad' {
    dis as error "FGRID caution_`o' FAIL: rc=`fgprc' cautions=`fgpcau' replication se posted=`fgpse' differs_from_plain_`o'=`fgpbad' (want 0 1 1 0)"
    global pf = $pf + 1
  }
  else dis "FGRID caution_`o' ok: rc=0, caution printed once, e() identical to plain `o'"
}

* randinf() without ritstat: a typed fastnose is the fast mode, honoured without a caution.
* The run must complete, post no e(V) (the same call without fastnose posts one), and match
* that call at the same seed bitwise: e(b) and the randomization inference p-values e(ri_p)
use `"`DATA'/dta_binary.dta"', clear
qui log using fgrid_ri.txt, text replace name(fgri)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(20) fastnose
local fgfrc = _rc
qui log close fgri
local fgflg = fileread("fgrid_ri.txt")
local fgfcau = (strlen(`"`fgflg'"') - strlen(subinstr(`"`fgflg'"', "`fgcaut'", "", .))) / strlen("`fgcaut'")
cap erase fgrid_ri.txt
cap confirm matrix e(V)
local fgfv = _rc == 0
tempname FGFB FGFP
if `fgfrc' == 0 {
  matrix `FGFB' = e(b)
  matrix `FGFP' = e(ri_p)
}
use `"`DATA'/dta_binary.dta"', clear
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(20)
local fgfrc0 = _rc
cap confirm matrix e(V)
local fgfv0 = _rc == 0
local fgfbad 1
if `fgfrc' == 0 & `fgfrc0' == 0 {
  local fgfbad = (mreldif(`FGFB', e(b)) != 0) | (mreldif(`FGFP', e(ri_p)) != 0)
}
if `fgfrc' != 0 | `fgfrc0' != 0 | `fgfcau' != 0 | `fgfv' != 0 | `fgfv0' != 1 | `fgfbad' {
  dis as error "FGRID fastmode_randinf FAIL: rc=`fgfrc' rc_plain=`fgfrc0' cautions=`fgfcau' e(V)_fastnose=`fgfv' e(V)_plain=`fgfv0' differs_from_plain=`fgfbad' (want 0 0 0 0 1 0)"
  global pf = $pf + 1
}
else dis "FGRID fastmode_randinf ok: rc=0, no caution, no e(V) under fastnose, e(b) and e(ri_p) identical to plain randinf()"

**************************** verdict ****************************
cap scalar drop __fgwabs __fgwrel __fgviol
if $pf == 0 dis "FASTNOSE_GRID_ALL_PASS"
else dis as error "FASTNOSE_GRID_FAILS=$pf"
exit, clear

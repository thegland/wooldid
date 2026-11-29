* oracle_contreat.do - continuous-treatment rows against a hand-built oracle.
*
* What it checks: on ordinary designs (240 units, 8 periods, two onset waves plus never-treated,
* dose slopes varying by cohort and exposure, 10% of rows missing), the main, pretreatment and
* event-study rows of att / att_it / att_i / att_itime and of ame / ame_it / ame_i / ame_itime - point
* estimate AND standard error - equal an oracle with no wooldid code in it: a plain reghdfe with one
* intercept and one dose slope (two under contreatpoly(2)) per treated cohort-by-period cell plus the
* control function g(), and linear combinations written from the help's definitions (qc_lin).
* Covered: contreatcontrols(basic | byTime | untreatedZero) with aweights and an event-study window;
* contreatelasticity; contreatpoly(2). Geometry: i = onset cohort, fe(unit), cluster(unit).
* Measured agreement: 1e-13 on points and 1e-9 on SEs.
*
* Run from test/oracle/:  "<stata>" -e do oracle_contreat.do    -> expect ORACLE_CONTREAT_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
do "../../wooldidinstall/wooldid.ado"

cap program drop qc_panel
program define qc_panel
    * dosetype: tz = dose zero outside treated cells; always = dose defined (and time-varying) everywhere
    syntax [, units(integer 240) periods(integer 8) dosetype(string) a(real 1) b(real .5) bhet(real 0) ///
              base(real 0) baset(real 0) quad(real 0) rho(real .5) attrit(real 0) skew wts tinv ]
    if "`dosetype'" == "" local dosetype tz
    drop _all
    qui set obs `units'
    gen long id = _n
    gen double u_ = runiform()
    gen double ttre = cond(u_ < .40, ., cond(u_ < .75, 4, 6))
    gen double coh = cond(ttre < ., ttre, 99)
    gen double ai_ = rnormal()
    gen double d0_ = .5 + 2*runiform()
    if "`skew'" != "" qui replace d0_ = exp(.5*rnormal())
    gen double w = 1
    if "`wts'" != "" qui replace w = .5 + 1.5*runiform()
    qui expand `periods'
    bys id: gen int t = _n
    gen double e_ = rnormal()
    qui bys id (t): replace e_ = `rho'*e_[_n-1] + sqrt(1-`rho'^2)*e_ if _n > 1
    gen byte treated = t >= ttre & ttre < .
    gen byte ever = ttre < .
    gen double dose = d0_*(.6 + .8*runiform())
    if "`tinv'" != "" qui replace dose = d0_
    if "`dosetype'" == "tz" qui replace dose = 0 if !treated
    gen double bslope = cond(treated, `b' + `bhet'*((ttre==6) + .25*(t-ttre)), 0)
    gen double basesl = cond("`dosetype'" == "tz", 0, `base' + `baset'*(t-4.5)/3.5)
    gen double dtrue = cond(treated, bslope + 2*`quad'*dose, 0)   // true derivative wrt dose of the treatment effect
    gen double tau = cond(treated, `a' + bslope*dose + `quad'*dose^2, 0)
    gen double y = ai_ + .3*t + e_ + basesl*dose + tau
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ e_ u_ d0_
    sort id t
end


* qc_fit: Z = cells of treated cohorts with rel >= -pre; piece = cell (x lattice bin). Leaves b_ V_, vars piece rel inZ, global PIECES POLY
cap program drop qc_fit
program define qc_fit
    syntax , ctype(string) [ wv(string) pre(integer 0) poly(integer 1) lat(string) esf yvar(string) pois ]
    cap drop piece
    cap drop rel
    cap drop inZ
    cap drop D_* 
    cap drop X?_*
    gen rel = t - ttre
    gen byte inZ = ttre < . & rel >= -`pre'
    if "`esf'" != "" qui replace inZ = ttre < . & rel != -1
    if "`yvar'" == "" local yvar y
    local cmd reghdfe
    if "`pois'" != "" local cmd ppmlhdfe
    qui egen long piece = group(coh t `lat') if inZ
    qui levelsof piece, local(pieces)
    global PIECES `pieces'
    global POLY `poly'
    foreach p of local pieces {
        gen byte D_`p' = piece == `p'
        forvalues k = 1/`poly' {
            gen double X`k'_`p' = D_`p'*dose^`k'
        }
    }
    local f c.dose
    if `poly' == 2 local f c.dose c.dose#c.dose
    if "`lat'" != "" {
        local f ibn.`lat' ibn.`lat'#c.dose
        if `poly' == 2 local f `f' ibn.`lat'#c.dose#c.dose
    }
    local g
    if "`ctype'" == "basic"     local g `f'
    if "`ctype'" == "byTime"    local g ibn.t#(`f')
    if "`ctype'" == "byTreated" local g ibn.ever#(`f')
    if "`ctype'" == "byCohort"  local g ibn.coh#(`f')
    local wexp
    if "`wv'" != "" local wexp [aw=`wv']
    qui `cmd' `yvar' D_* X?_* `g' `wexp', absorb(coh t id) cluster(id)
    matrix b_ = e(b)
    matrix V_ = e(V)
end
* qc_lin kind wvar : kind = att | ame | dyex ; wvar = row weights (sum to 1 over the rows of interest, 0/missing elsewhere)
cap program drop qc_lin
program define qc_lin, rclass
    args kind wvar
    tempvar w0 w1 w2 w3
    qui gen double `w0' = cond(`wvar' < ., `wvar', 0)
    qui gen double `w1' = `w0'*dose
    qui gen double `w2' = `w0'*dose^2
    matrix c_ = J(1, colsof(b_), 0)
    foreach p of global PIECES {
        forvalues k = 0/2 {
            local kk = `k' + 1
            qui sum `w`k'' if piece == `p'
            local s`k' = r(sum)
        }
        if "`kind'" == "att" {
            matrix c_[1, colnumb(b_, "D_`p'")] = `s0'
            matrix c_[1, colnumb(b_, "X1_`p'")] = `s1'
            if $POLY == 2 matrix c_[1, colnumb(b_, "X2_`p'")] = `s2'
        }
        if "`kind'" == "ame" {
            matrix c_[1, colnumb(b_, "X1_`p'")] = `s0'
            if $POLY == 2 matrix c_[1, colnumb(b_, "X2_`p'")] = 2*`s1'
        }
        if "`kind'" == "dyex" {
            matrix c_[1, colnumb(b_, "X1_`p'")] = `s1'
            if $POLY == 2 matrix c_[1, colnumb(b_, "X2_`p'")] = 2*`s2'
        }
    }
    matrix e_ = c_*b_'
    matrix v_ = c_*V_*c_'
    return scalar est = e_[1,1]
    return scalar se = sqrt(v_[1,1])
end
* qc_rw name wv if : four row-weight variables rw_att rw_att_it rw_att_i rw_att_itime over the rows satisfying `if'
cap program drop qc_rw
program define qc_rw
    syntax [if] [, wv(string) ]
    marksample touse
    cap drop rw_*
    tempvar one sw swc tagc nc swi tagi ni nci cc
    gen double `one' = 1
    if "`wv'" == "" local wv `one'
    qui egen long `cc' = group(coh t) if `touse'
    qui egen double `sw' = total(`wv') if `touse'
    gen double rw_att = `wv'/`sw' if `touse'
    qui egen double `swc' = total(`wv') if `touse', by(`cc')
    qui egen `tagc' = tag(`cc') if `touse'
    qui egen `nc' = total(`tagc') if `touse'
    gen double rw_att_it = `wv'/(`swc'*`nc') if `touse'
    qui egen double `swi' = total(`wv') if `touse', by(coh)
    qui egen `tagi' = tag(coh) if `touse'
    qui egen `ni' = total(`tagi') if `touse'
    gen double rw_att_i = `wv'/(`swi'*`ni') if `touse'
    qui egen double `nci' = total(`tagc') if `touse', by(coh)
    gen double rw_att_itime = `wv'/(`swc'*`nci'*`ni') if `touse'
end

* qc_chk kind wvar row: compare one wooldid row with the oracle; adds to the globals QC_N, QC_MAXB, QC_MAXS.
* A row wooldid reports as a structural zero without a standard error (pre-treatment ame rows when the
* dose is zero before treatment) is skipped and counted in QC_SKIP.
cap program drop qc_chk
program define qc_chk
    args kind wvar row
    qc_lin `kind' `wvar'
    matrix r_ = e(wdidmainresults)
    local i = rownumb(r_, "`row'")
    if `i' == . {
        dis as error "  row `row' not found"
        global QC_MISS = $QC_MISS + 1
        exit
    }
    if r_[`i',2] >= . & r_[`i',1] == 0 {
        global QC_SKIP = $QC_SKIP + 1
        exit
    }
    global QC_N = $QC_N + 1
    global QC_MAXB = max($QC_MAXB, abs(r_[`i',1] - r(est)))
    global QC_MAXS = max($QC_MAXS, abs(r_[`i',2] - r(se)))
end
cap program drop qc_open
program define qc_open
    foreach g in QC_N QC_MAXB QC_MAXS QC_SKIP QC_MISS {
        global `g' 0
    }
end
cap program drop qc_close
program define qc_close, rclass
    args tag minrows
    local ok = $QC_MAXB < 1e-9 & $QC_MAXS < 1e-8 & $QC_MISS == 0 & $QC_N >= `minrows'
    dis as txt "  `tag': rows $QC_N (skipped $QC_SKIP)  max|db| " %8.1e $QC_MAXB "  max|dse| " %8.1e $QC_MAXS
    if !`ok' dis as error "FAIL `tag'"
    return scalar fail = !`ok'
end
cap program drop qc_four
program define qc_four
    args kindame
    qc_rw if treated
    foreach e in att att_it att_i att_itime {
        qc_chk att rw_`e' "main:`e'"
        local a = subinstr("`e'", "att", "ame", 1)
        qc_chk `kindame' rw_`e' "main:`a'"
    }
end

local fails 0
timer clear
timer on 1
set seed 20261110
* ---- A. aweights + event study: basic, byTime, untreatedZero
foreach ct in basic byTime untreatedZero {
    local dt = cond("`ct'" == "untreatedZero", "tz", "always")
    qc_panel, dosetype(`dt') bhet(.4) base(.3) baset(.3) attrit(.1) wts
    qui wooldid y coh t ttre [aw=w], fe(id) cluster(id) contreat(dose) contreatcontrols(`ct') att att_it att_i att_itime espre(2) espost(3)
    est store W
    qc_fit, ctype(`ct') wv(w) pre(2)
    qui est restore W
    qc_open
    qc_rw if treated, wv(w)
    foreach e in att att_it att_i att_itime {
        qc_chk att rw_`e' "main:`e'"
        local a = subinstr("`e'", "att", "ame", 1)
        qc_chk ame rw_`e' "main:`a'"
    }
    qc_rw if inZ & !treated, wv(w)
    foreach e in att att_it att_i att_itime {
        qc_chk att rw_`e' "pretreatment:`e'"
        local a = subinstr("`e'", "att", "ame", 1)
        qc_chk ame rw_`e' "pretreatment:`a'"
    }
    foreach h in -2 -1 0 1 2 {
        local hn = cond(`h' < 0, "pre" + string(-`h'), "post" + string(`h'))
        qc_rw if inZ & rel == `h', wv(w)
        qc_chk att rw_att "ES_att:`hn'"
        qc_chk att rw_att_it "ES_att_it:`hn'"
        qc_chk ame rw_att "ES_ame:`hn'"
        qc_chk ame rw_att_it "ES_ame_it:`hn'"
    }
    qc_close "A `ct' [aw] espre(2) espost(3)" 24
    local fails = `fails' + r(fail)
}
* ---- B. dyex, and contreatpoly(2)
set seed 20261111
qc_panel, dosetype(always) bhet(.4) base(.3) baset(.3) attrit(.1)
qui wooldid y coh t ttre, fe(id) cluster(id) contreat(dose) contreatcontrols(basic) att att_it att_i att_itime contreatelasticity
est store W
qc_fit, ctype(basic)
qui est restore W
qc_open
qc_four dyex
qc_close "B1 basic dyex" 8
local fails = `fails' + r(fail)
foreach ct in basic byTime {
    qui wooldid y coh t ttre, fe(id) cluster(id) contreat(dose) contreatcontrols(`ct') att att_it att_i att_itime contreatpoly(2)
    est store W
    qc_fit, ctype(`ct') poly(2)
    qui est restore W
    qc_open
    qc_four ame
    qc_close "B2 `ct' contreatpoly(2)" 8
    local fails = `fails' + r(fail)
}
timer off 1
qui timer list
dis "ORACLE_CONTREAT seconds=" %5.0f r(t1)
if `fails' == 0 dis "ORACLE_CONTREAT_ALL_PASS"
else dis as error "ORACLE_CONTREAT_FAILS=`fails'"
exit, clear

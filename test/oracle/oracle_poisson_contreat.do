* oracle_poisson_contreat.do - continuous treatment under -poisson- against a hand-built oracle, plus two
* linear continuous-treatment gaps that oracle_contreat.do leaves open. No wooldid code in the reference.
*
* What it checks, each row on the point estimate AND the standard error: the main, pretreatment and
* event-study rows of att / att_it / att_i / att_itime and of ame / ame_it / ame_i / ame_itime
* (event-study rows exist for att, att_it, ame and ame_it), with fe(unit) and cluster(unit):
*   L1  poisson, contreat() with contreatcontrols(basic): dydx, and contreatelasticity.
*   L2  poisson, the other control types: byTime; untreatedZero (dose zero outside treated cells);
*       byTreated, byTtre, byCohort and byCohort with byTime. The last four run with i = onset cohort
*       by subgroup, since with i = onset cohort byTtre and byCohort are the same g() and the legs could
*       not tell them apart. L6 (subgroups) and the byTtre leg of L7 use that i too; every other leg
*       has i = onset cohort.
*   L3  poisson, contreatpoly(2); lattice(all 2) (the oracle cuts its own bins: xtile of the dose over
*       all rows); both together.
*   L4  poisson, exact fit: on noise-free data with effect .3 + .05*(t - onset) + .2*dose in the index,
*       att = the mean true effect of the rows, ame = .2 (dyex: .2 x the rows' mean dose), pre rows = 0.
*       Estimates only: the SEs of an exact fit are zero up to rounding.
*   L5  poisson, invariances (wooldid against wooldid, a minority of the script): dose x 10 leaves att
*       alone and divides the dydx ame and its SE by 10; under dyex nothing moves; dose + 5 moves neither
*       att nor the dydx ame.
*   L6  poisson, subgroups() with contreat(): the full-sample table, both per-subgroup tables, and every
*       row of e(pwsgs) (subgroup 2 minus subgroup 1, SE from the cross-subgroup covariance).
*   L7  LINEAR: contreatcontrols(byTtre) with i = onset cohort by subgroup; and contreatwithin on a
*       design where every unit is treated at 4 or 6, so that no untreated row exists from period 6 on.
*   L8  LINEAR: contreatpoly(3), dydx and dyex.
*
* The oracle (pct_fit, pct_cvec, pct_rw): ONE plain ppmlhdfe (reghdfe in L7-L8) of the outcome on a dummy
* D_p and D_p x dose^k (k = 1..contreatpoly) for every piece p = treated-cohort cell (by lattice bin)
* inside the event window, plus the control function g() as explicit regressors, absorbing i, period and
* unit. Each reported row is then its own linear combination c*b with SE sqrt(c*V*c'), where with row
* weights rw that sum to one over the row's observations (written from the help's definitions: att all
* rows equal; _it cells equal; _i cohorts equal, rows equal within cohort; _itime cohorts equal, cells
* equal within cohort):
*     att  = sum rw * (alpha_p + sum_k beta_pk dose^k)
*     ame  = sum rw * (sum_k k beta_pk dose^(k-1))              (dydx)
*     ame  = sum rw * (sum_k k beta_pk dose^k)                  (dyex)
* An oracle coefficient the regression omitted, or row weights that do not sum to one, make the
* reference missing, and a missing value on either side fails the comparison.
*
* Two things to know when a leg fails:
*   - wooldid absorbs the interacted g() terms where the oracle carries them as regressors, so the two
*     fits share numbers only to convergence. Every oracle leg but L1 therefore runs both sides at a
*     tolerance of 1e-12 (regtol(12) / tol(1e-12)); L1, L4 and L5 run wooldid at its default.
*   - L7b, att rows: without an untreated row in a period the cell levels are not identified, and the
*     help says only that wooldid "sets the level effect of one cell in that period to zero". The oracle
*     zeroes the cells of the LAST cohort (onset 6) from period 6 on, which is what wooldid does today.
*     A change of that normalisation would fail the att rows of L7b and nothing else; the ame rows do
*     not depend on it.
*
* Designs: 300 or 400 units, 8 periods, onset at 4 or 6 plus never-treated (none in L7b), 5% of rows
* missing, a time-varying dose dv = max(.1, d + noise) with d uniform on [.5, 2.5] (dz: d on treated rows,
* zero elsewhere), effects varying with exposure, wave, subgroup and dose.
*
* Run from test/oracle/:  "<stata>" -e do oracle_poisson_contreat.do  -> expect ORACLE_PCT_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
set linesize 200
cap set processors 1
do "../../wooldidinstall/wooldid.ado"

* Tolerances (absolute differences), from the MEASURED agreement:
* about 100 times the worst figure, with a floor where only rounding separates the two sides (1e-10 when
* both fits are converged to 1e-12; 1e-9, wooldid's default convergence tolerance, when wooldid runs at
* its default).
*   poisson oracle legs, both sides at 1e-12 (L2, L3, L6)
*     TE   estimates                                    measured worst 2.9e-14 (L2 byTime dyex)  -> 1e-10
*     TS   SEs, same parameterisation on both sides     measured worst 5.2e-15 (L3 poly(2) dyex) -> 1e-10
*          (untreatedZero; contreatpoly(2) with basic)
*     TSA  SEs where wooldid absorbs g() or builds the  measured worst 5.9e-10 (L2 byTtre dyex)  -> 1e-7
*          lattice terms its own way
*   wooldid at its default tolerance
*     TE1 TS1  L1 estimates, SEs                        measured worst 7.4e-16, 2.2e-16          -> 1e-9
*     TX   L4 estimate against the known answer         measured worst 1.2e-15                   -> 1e-9
*     TI   L5 dose x10 (dydx, dyex), est and SE         measured worst 6.1e-16                   -> 1e-9
*     TI5  L5 dose +5, est and SE                       measured worst 2.9e-15 est, 2.9e-11 SE   -> 1e-8
*   linear legs, both sides at 1e-12 (L7, L8)
*     TEL  estimates                                    measured worst 8.9e-14 (L8 dyex)         -> 1e-10
*     TSL  SEs                                          measured worst 1.5e-12 (L8 dyex)         -> 1e-9
local TE 1e-10
local TS 1e-10
local TSA 1e-7
local TE1 1e-9
local TS1 1e-9
local TX 1e-9
local TI 1e-9
local TI5 1e-8
local TEL 1e-10
local TSL 1e-9
* the number of comparisons a complete run makes (the run fails below it); every leg also has its own count
local MINCMP 1776

* ---------------------------------------------------------------------------------------------
* pct_panel: a staggered-adoption panel with a linear and a count outcome from one index, a subgroup
* and a dose (the draws for variables this script does not use are kept, so that each seed gives the
* dataset the tolerances were measured on).
*   units(#)  share(#) of units ever treated, split evenly over onsets 4 and 6  attrit(#) rows dropped
*   effect on the index of a treated row:
*   tau = .3 + .05*(t - onset) + .1*(onset == 6) + tausg*(sg == 2) + taud*(d - 1.5)
* Leaves: id t ttre (missing = never treated) coh (onset; 99 = never) sg (1/2) cohsg = group(coh sg)
*   d (unit-level dose in [.5,2.5]) dv (time-varying dose) dz (= d on treated rows, else 0) treated tau
*   ylin = a_i + .1 t + tau + AR(1) noise      ycnt = poisson(exp(1.5 + .4 a_i + .05 t + tau + frailty))
*   yexp = exp(1.5 + .4 a_i + .05 t + tau), noise-free
* ---------------------------------------------------------------------------------------------
cap program drop pct_panel
program define pct_panel
    syntax [, units(integer 300) share(real .5) tausg(real .2) taud(real 0) attrit(real 0) ]
    drop _all
    qui set obs `units'
    gen long id = _n
    gen double u_ = runiform()
    sort u_
    gen int wave_ = 0
    local ntr = round(`share' * `units')
    forvalues k = 1/2 {
        qui replace wave_ = `k' if _n > (`k'-1)*`ntr'/2 & _n <= `k'*`ntr'/2
    }
    drop u_
    sort id
    gen double ttre = cond(wave_ == 1, 4, cond(wave_ == 2, 6, .))
    gen double coh = cond(ttre < ., ttre, 99)
    gen byte sg = 1 + (runiform() < .45)
    egen long cohsg = group(coh sg), missing
    gen double d = .5 + 2*runiform()
    gen double x_ = rnormal()
    gen double w_ = .5 + 1.5*runiform()
    gen double ai_ = rnormal()
    qui expand 8
    bys id: gen int t = _n
    gen double dv = max(.1, d + .3*rnormal())
    gen double xt_ = .5*x_ + rnormal()
    gen double e_ = rnormal()
    qui bys id (t): replace e_ = .5*e_[_n-1] + sqrt(.75)*e_ if _n > 1
    gen byte treated = t >= ttre & ttre < .
    gen double dz = cond(treated, d, 0)
    gen double tau = 0
    qui replace tau = .3 + .05*(t - ttre) + .1*(wave_ - 1) + `tausg'*(sg == 2) + `taud'*(d - 1.5) if treated
    gen double ylin = ai_ + .1*t + tau + e_
    gen double yexp = exp(1.5 + .4*ai_ + .05*t + tau)
    gen double ycnt = rpoisson(yexp * exp(.3*rnormal() - .045))
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ e_ wave_ x_ w_ xt_
    sort id t
end

* ---------------------------------------------------------------------------------------------
* The comparison helpers. Every comparison goes through pct_ck, which counts it and fails it when
* either side is missing or the difference exceeds the tolerance.
* ---------------------------------------------------------------------------------------------
foreach s in pct_n pct_f pct_ln pct_lf pct_me pct_ms {
    scalar `s' = 0
}
cap program drop pct_fail
program define pct_fail
    args msg
    scalar pct_f = scalar(pct_f) + 1
    scalar pct_lf = scalar(pct_lf) + 1
    dis as error "  FAIL `msg'"
end
* pct_ck "label" E|S|O a b tol : ONE comparison of wooldid's number a (an expression) with the reference b
cap program drop pct_ck
program define pct_ck
    args lab cls a b tol
    scalar pct_n = scalar(pct_n) + 1
    scalar pct_ln = scalar(pct_ln) + 1
    scalar pct_dd = abs((`a') - (`b'))
    if ((`a') < .) & ((`b') < .) & (scalar(pct_dd) <= `tol') {
        if "`cls'" == "E" scalar pct_me = max(scalar(pct_me), scalar(pct_dd))
        if "`cls'" == "S" scalar pct_ms = max(scalar(pct_ms), scalar(pct_dd))
    }
    else {
        scalar pct_f = scalar(pct_f) + 1
        scalar pct_lf = scalar(pct_lf) + 1
        dis as error "  MISMATCH `lab': wooldid " %15.11f (`a') "  reference " %15.11f (`b') "  |d| " %8.1e scalar(pct_dd) "  tolerance " %8.1e `tol'
    }
end
* pct_leg "name" n : close a leg - print its tally; the leg fails when it made fewer than n comparisons
cap program drop pct_leg
program define pct_leg
    args name minn
    if scalar(pct_ln) < `minn' pct_fail "`name': `=scalar(pct_ln)' comparisons made, `minn' expected"
    dis as txt "  `name': comparisons " scalar(pct_ln) " (at least `minn')  max|d est| " %8.1e scalar(pct_me) ///
        "  max|d se| " %8.1e scalar(pct_ms) "   " cond(scalar(pct_lf) == 0, "ok", "FAILED")
    foreach s in pct_ln pct_lf pct_me pct_ms {
        scalar `s' = 0
    }
end
* pct_wd <matrix> : <wooldid arguments> - run wooldid; keep e(wdidmainresults) under the name given, e(N)
* in pct_wN, and the subgroup tables and contrasts (when posted) in S1_ S2_ PW_. An error is a failure.
cap program drop pct_wd
program define pct_wd
    gettoken m 0 : 0, parse(":")
    gettoken colon 0 : 0, parse(":")
    local m = strtrim("`m'")
    foreach x in `m' S1_ S2_ PW_ {
        cap matrix drop `x'
    }
    scalar pct_wN = .
    cap qui wooldid `0'
    if _rc {
        pct_fail "wooldid ended with r(`=_rc'): `0'"
        exit
    }
    matrix `m' = e(wdidmainresults)
    scalar pct_wN = e(N)
    cap matrix S1_ = e(wdidsgresults_1)
    cap matrix S2_ = e(wdidsgresults_2)
    cap matrix PW_ = e(pwsgs)
end

* ---------------------------------------------------------------------------------------------
* The oracle.
* pct_fit: the regression. Z = the cells of treated cohorts with t - onset >= -pre(); piece = cell (by
*   lattice bin). ctype() = the control types, each adding f(dose) interacted with its indicator;
*   f = dose^1..dose^poly, by lattice bin (with bin intercepts) under lat(). nod(): pieces whose dummy
*   is left out, that is, whose level is normalised to zero; their dose terms stay.
*   Leaves b_ V_ pct_oN, the variables piece rel inZ dose_, the globals PCT_NP PCT_POLY PCT_NODP.
* ---------------------------------------------------------------------------------------------
cap program drop pct_fit
program define pct_fit
    syntax , y(varname) dose(varname) ctype(string) [ ivar(varname) pre(integer 0) poly(integer 1) lat(varname) pois nod(string) ]
    if "`ivar'" == "" local ivar coh
    foreach v in piece rel inZ ever dose_ P1_ P2_ P3_ {
        cap drop `v'
    }
    cap drop D_*
    cap drop X?_*
    cap matrix drop b_
    cap matrix drop V_
    scalar pct_oN = .
    gen double dose_ = `dose'
    qui gen rel = t - ttre
    gen byte ever = ttre < .
    gen byte inZ = ttre < . & rel >= -`pre'
    qui egen long piece = group(`ivar' t `lat') if inZ
    qui sum piece
    global PCT_NP = r(max)
    global PCT_POLY `poly'
    global PCT_NODP
    forvalues p = 1/$PCT_NP {
        gen byte D_`p' = piece == `p'
        forvalues k = 1/`poly' {
            gen double X`k'_`p' = D_`p'*dose_^`k'
        }
        if "`nod'" != "" {
            qui count if piece == `p' & (`nod')
            if r(N) > 0 {
                drop D_`p'
                global PCT_NODP $PCT_NODP `p'
            }
        }
    }
    local f
    forvalues k = 1/`poly' {
        gen double P`k'_ = dose_^`k'
        if "`lat'" == "" local f `f' c.P`k'_
        else local f `f' ibn.`lat'#c.P`k'_
    }
    if "`lat'" != "" local f ibn.`lat' `f'
    local g
    foreach ct of local ctype {
        if "`ct'" == "untreatedZero" continue
        local pfx
        if "`ct'" == "byTime"    local pfx ibn.t#
        if "`ct'" == "byTreated" local pfx ibn.ever#
        if "`ct'" == "byTtre"    local pfx ibn.coh#
        if "`ct'" == "byCohort"  local pfx ibn.`ivar'#
        if "`ct'" != "basic" & "`pfx'" == "" {
            dis as err "pct_fit: unknown control type `ct'"
            exit 198
        }
        foreach tm of local f {
            local g `g' `pfx'`tm'
        }
    }
    local cmd = cond("`pois'" != "", "ppmlhdfe", "reghdfe")
    cap qui `cmd' `y' D_* X?_* `g', absorb(`ivar' t id) vce(cluster id) tol(1e-12)
    if _rc {
        pct_fail "the oracle's `cmd' ended with r(`=_rc')"
        exit
    }
    scalar pct_oN = e(N)
    matrix b_ = e(b)
    matrix V_ = e(V)
end
* pct_prep: the variables the known-truth comparisons need (no regression)
cap program drop pct_prep
program define pct_prep
    syntax , dose(varname) [ pre(integer 0) ]
    foreach v in rel inZ dose_ {
        cap drop `v'
    }
    cap matrix drop b_
    cap matrix drop V_
    gen double dose_ = `dose'
    qui gen rel = t - ttre
    gen byte inZ = ttre < . & rel >= -`pre'
end

mata:
// pct_cvec(kind, wvar): the linear combination of one reported row. S[p, k+1] = sum over the rows of
// piece p of rw x dose^k. Leaves c_ (the weights on b_), pct_est = c b', pct_se = sqrt(c V c').
// Both are missing when a needed coefficient is not in b_ (omitted by the regression, or never
// entered) or when the row weights do not sum to one over the pieces.
void pct_cvec(string scalar kind, string scalar wvar)
{
    string colvector cs
    real matrix X, S, hasX
    real rowvector c, hasD, nodp
    real scalar P, poly, i, j, p, k, miss

    P = strtoreal(st_global("PCT_NP"))
    poly = strtoreal(st_global("PCT_POLY"))
    nodp = strtoreal(tokens(st_global("PCT_NODP")))
    X = st_data(., ("piece", wvar, "dose_"))
    S = J(P, 4, 0)
    miss = !(kind == "att" | kind == "ame" | kind == "dyex")
    for (i = 1; i <= rows(X); i++) {
        if (X[i,2] < . & X[i,2] != 0) {
            if (X[i,1] >= .) miss = 1
            else for (k = 0; k <= 3; k++) S[X[i,1], k+1] = S[X[i,1], k+1] + X[i,2]*X[i,3]^k
        }
    }
    if (!(abs(sum(S[,1]) - 1) < 1e-10)) miss = 1
    cs = st_matrixcolstripe("b_")[,2]
    c = J(1, rows(cs), 0)
    hasD = J(1, P, 0)
    hasX = J(3, P, 0)
    for (j = 1; j <= rows(cs); j++) {
        if (regexm(cs[j], "^D_([0-9]+)$")) {
            p = strtoreal(regexs(1))
            hasD[p] = 1
            if (kind == "att") c[j] = S[p,1]
        }
        else if (regexm(cs[j], "^X([1-3])_([0-9]+)$")) {
            k = strtoreal(regexs(1))
            p = strtoreal(regexs(2))
            hasX[k,p] = 1
            if (kind == "att") c[j] = S[p,k+1]
            if (kind == "ame") c[j] = k*S[p,k]
            if (kind == "dyex") c[j] = k*S[p,k+1]
        }
    }
    for (p = 1; p <= P; p++) {
        if (S[p,1] != 0) {
            if (kind == "att" & !hasD[p] & !anyof(nodp, p)) miss = 1
            for (k = 1; k <= poly; k++) if (!hasX[k,p]) miss = 1
        }
    }
    st_matrix("c_", c)
    st_numscalar("pct_est", miss ? . : c*st_matrix("b_")')
    st_numscalar("pct_se", miss ? . : sqrt(c*st_matrix("V_")*c'))
}
end

* pct_rw if, ivar(): the row weights rw_att rw_att_it rw_att_i rw_att_itime over the rows satisfying `if'
cap program drop pct_rw
program define pct_rw
    syntax [if] [, ivar(string) ]
    marksample touse
    if "`ivar'" == "" local ivar coh
    cap drop rw_*
    tempvar n nc tagc ncell ni tagi nlev nci cc
    qui egen long `cc' = group(`ivar' t) if `touse'
    qui egen double `n' = total(`touse') if `touse'
    qui gen double rw_att = 1/`n' if `touse'
    qui egen double `nc' = total(`touse') if `touse', by(`cc')
    qui egen `tagc' = tag(`cc') if `touse'
    qui egen `ncell' = total(`tagc') if `touse'
    qui gen double rw_att_it = 1/(`nc'*`ncell') if `touse'
    qui egen double `ni' = total(`touse') if `touse', by(`ivar')
    qui egen `tagi' = tag(`ivar') if `touse'
    qui egen `nlev' = total(`tagi') if `touse'
    qui gen double rw_att_i = 1/(`ni'*`nlev') if `touse'
    qui egen double `nci' = total(`tagc') if `touse', by(`ivar')
    qui gen double rw_att_itime = 1/(`nc'*`nci'*`nlev') if `touse'
end

* pct_all: every row of a wooldid results matrix (main / pretreatment / ES_<est>) against the oracle left
* by pct_fit, estimate and SE; or, with truth(), the estimate against the known answer on noise-free data
* (att: the rows' mean of tau; ame: the rows' mean of truth() x treated, times the own dose under dyex).
*   mat() the matrix   kind() ame (dydx) | dyex   ivar() the i variable   sgif() restrict to a subgroup
* A row the oracle cannot place is a failure, never a skip. Also compares e(N) with the oracle's N.
cap program drop pct_all
program define pct_all
    syntax , mat(string) tole(real) lab(string) [ tols(real 0) kind(string) ivar(string) sgif(string) truth(string) ]
    if "`kind'" == "" local kind ame
    if "`sgif'" == "" local sgif 1
    local ests att att_it att_i att_itime ame ame_it ame_i ame_itime
    cap confirm matrix `mat'
    if _rc {
        pct_fail "`lab': wooldid left no table `mat'"
        exit
    }
    if "`truth'" == "" {
        cap confirm matrix b_
        if _rc {
            pct_fail "`lab': there is no oracle fit"
            exit
        }
        pct_ck "`lab' e(N)" O "scalar(pct_wN)" "scalar(pct_oN)" 0
    }
    * the rows each set of observations serves
    local rn : rowfullnames `mat'
    local nr = rowsof(`mat')
    local keys
    forvalues r = 1/`nr' {
        local full : word `r' of `rn'
        local pos = strpos("`full'", ":")
        local eq = substr("`full'", 1, `pos' - 1)
        local nm = substr("`full'", `pos' + 1, .)
        local key
        local est
        if "`eq'" == "main" {
            local key M
            local cond treated
            local est `nm'
        }
        else if "`eq'" == "pretreatment" {
            local key P
            local cond inZ & !treated
            local est `nm'
        }
        else if substr("`eq'", 1, 3) == "ES_" & regexm("`nm'", "^(pre|post)([0-9]+)$") {
            local h = cond(regexs(1) == "pre", -1, 1)*real(regexs(2))
            local key = cond(`h' < 0, "Hm" + string(-`h'), "H" + string(`h'))
            local cond inZ & rel == `h'
            local est = substr("`eq'", 4, .)
        }
        if "`key'" == "" | !`: list est in ests' {
            pct_fail "`lab': row `full' of `mat' is not one the oracle knows"
            continue
        }
        if !`: list key in keys' {
            local keys `keys' `key'
            local c_`key' `cond'
        }
        local r_`key' `r_`key'' `r'
        local e_`r' `est'
    }
    foreach key of local keys {
        pct_rw if (`c_`key'') & (`sgif'), ivar(`ivar')
        foreach r of local r_`key' {
            local full : word `r' of `rn'
            local fam = substr("`e_`r''", 1, 3)
            local wt = "att" + substr("`e_`r''", 4, .)
            if "`truth'" == "" {
                local k = cond("`fam'" == "att", "att", "`kind'")
                mata: pct_cvec("`k'", "rw_`wt'")
                pct_ck "`lab' `full'" E "`mat'[`r',1]" "scalar(pct_est)" `tole'
                pct_ck "`lab' `full' (se)" S "`mat'[`r',2]" "scalar(pct_se)" `tols'
            }
            else {
                tempvar z
                if "`fam'" == "att" qui gen double `z' = rw_`wt'*tau
                else if "`kind'" == "dyex" qui gen double `z' = rw_`wt'*dose_*(`truth')*treated
                else qui gen double `z' = rw_`wt'*(`truth')*treated
                qui sum `z'
                scalar pct_est = cond(r(N) > 0, r(sum), .)
                pct_ck "`lab' `full'" E "`mat'[`r',1]" "scalar(pct_est)" `tole'
                drop `z'
            }
        }
    }
end

* pct_pw: every row of e(pwsgs) (kept in PW_; subgroup a minus subgroup b, rows "<est>:<a>vs<b>.<sgvar>"
* and "pre_<est>:...") against (c_a - c_b) on the oracle's b and V
cap program drop pct_pw
program define pct_pw
    syntax , sgvar(varname) tole(real) tols(real) lab(string) [ ivar(string) kind(string) ]
    if "`kind'" == "" local kind ame
    local ests att att_it att_i att_itime ame ame_it ame_i ame_itime
    cap confirm matrix PW_
    local rc1 = _rc
    cap confirm matrix b_
    if `rc1' | _rc {
        pct_fail "`lab': no e(pwsgs), or no oracle fit"
        exit
    }
    local rn : rowfullnames PW_
    local nr = rowsof(PW_)
    forvalues r = 1/`nr' {
        local full : word `r' of `rn'
        local pos = strpos("`full'", ":")
        local eq = substr("`full'", 1, `pos' - 1)
        local nm = substr("`full'", `pos' + 1, .)
        local cond treated
        local est `eq'
        if substr("`eq'", 1, 4) == "pre_" {
            local cond inZ & !treated
            local est = substr("`eq'", 5, .)
        }
        if !regexm("`nm'", "^([0-9]+)vs([0-9]+)\.`sgvar'$") | !`: list est in ests' {
            pct_fail "`lab': row `full' of e(pwsgs) is not one the oracle knows"
            continue
        }
        local a = regexs(1)
        local b = regexs(2)
        local fam = substr("`est'", 1, 3)
        local wt = "att" + substr("`est'", 4, .)
        local k = cond("`fam'" == "att", "att", "`kind'")
        pct_rw if (`cond') & `sgvar' == `a', ivar(`ivar')
        mata: pct_cvec("`k'", "rw_`wt'")
        matrix ca_ = c_
        scalar pct_ea = scalar(pct_est)
        pct_rw if (`cond') & `sgvar' == `b', ivar(`ivar')
        mata: pct_cvec("`k'", "rw_`wt'")
        matrix cd_ = ca_ - c_
        matrix e_ = cd_*b_'
        matrix v_ = cd_*V_*cd_'
        scalar pct_d = cond(scalar(pct_ea) < . & scalar(pct_est) < ., e_[1,1], .)
        scalar pct_dse = cond(scalar(pct_ea) < . & scalar(pct_est) < ., sqrt(v_[1,1]), .)
        pct_ck "`lab' `full'" E "PW_[`r',1]" "scalar(pct_d)" `tole'
        pct_ck "`lab' `full' (se)" S "PW_[`r',2]" "scalar(pct_dse)" `tols'
    }
end

* pct_inv "label" A B scale tol: invariance - estimate and SE of every row of the base run A against the
* transformed run B, the ame rows of B multiplied by scale. Different row names are a failure.
cap program drop pct_inv
program define pct_inv
    args lab A B sc tol
    cap confirm matrix `A'
    local rc1 = _rc
    cap confirm matrix `B'
    if `rc1' | _rc {
        pct_fail "`lab': a run is missing"
        exit
    }
    local rn : rowfullnames `A'
    local rnb : rowfullnames `B'
    if "`rn'" != "`rnb'" | rowsof(`A') == 0 {
        pct_fail "`lab': the two runs do not report the same rows"
        exit
    }
    forvalues r = 1/`=rowsof(`A')' {
        local full : word `r' of `rn'
        local s = cond(strpos("`full'", "ame") > 0, `sc', 1)
        pct_ck "`lab' `full'" E "`A'[`r',1]" "`s'*`B'[`r',1]" `tol'
        pct_ck "`lab' `full' (se)" S "`A'[`r',2]" "`s'*`B'[`r',2]" `tol'
    }
end

local all att att_it att_i att_itime
timer clear
timer on 1

* ---- L1. poisson, contreatcontrols(basic), dydx and dyex; wooldid at its default tolerance
timer on 11
set seed 9101
pct_panel, units(300) taud(.2) attrit(.05)
pct_wd R1_ : ycnt coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv) contreatcontrols(basic) espre(2) espost(2)
pct_fit, y(ycnt) dose(dv) ctype(basic) pre(2) pois
pct_all, mat(R1_) kind(ame) tole(`TE1') tols(`TS1') lab(L1 basic dydx)
pct_leg "L1 poisson basic dydx" 65
pct_wd R1x_ : ycnt coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv) contreatcontrols(basic) espre(2) espost(2) contreatelasticity
pct_all, mat(R1x_) kind(dyex) tole(`TE1') tols(`TS1') lab(L1 basic dyex)
pct_leg "L1 poisson basic dyex" 65
timer off 11

* ---- L5. poisson invariances on the L1 panel and its two runs (wooldid at its default tolerance)
timer on 15
gen double dv10 = 10*dv
gen double dv5 = dv + 5
pct_wd R_ : ycnt coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv10) contreatcontrols(basic) espre(2) espost(2)
pct_inv "L5 dose x10" R1_ R_ 10 `TI'
pct_leg "L5 dose x10: att unchanged, dydx ame and its SE divided by 10" 64
pct_wd R_ : ycnt coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv10) contreatcontrols(basic) espre(2) espost(2) contreatelasticity
pct_inv "L5 dose x10 dyex" R1x_ R_ 1 `TI'
pct_leg "L5 dose x10 under dyex: nothing moves" 64
pct_wd R_ : ycnt coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv5) contreatcontrols(basic) espre(2) espost(2)
pct_inv "L5 dose +5" R1_ R_ 1 `TI5'
pct_leg "L5 dose +5: att and dydx ame unchanged" 64
timer off 15

* ---- L2. poisson, the other control types (both sides at 1e-12)
timer on 12
set seed 9202
pct_panel, units(400) taud(.2) attrit(.05)
local P fe(id) cluster(id) `all' poisson regtol(12)
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ycnt coh t ttre, `P' contreat(dv) contreatcontrols(byTime) espre(2) espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ycnt) dose(dv) ctype(byTime) pre(2) pois
    pct_all, mat(R_) kind(`kd') tole(`TE') tols(`TSA') lab(L2 byTime `el')
    pct_leg "L2 poisson byTime `el'" 73
}
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ycnt coh t ttre, `P' contreat(dz) contreatcontrols(untreatedZero) espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ycnt) dose(dz) ctype(untreatedZero) pois
    pct_all, mat(R_) kind(`kd') tole(`TE') tols(`TS') lab(L2 untreatedZero `el')
    pct_leg "L2 poisson untreatedZero `el'" 41
}
foreach ct in byTreated byTtre byCohort "byCohort byTime" {
    pct_wd R_ : ycnt cohsg t ttre, `P' contreat(dv) contreatcontrols(`ct') espre(2) espost(3)
    pct_fit, y(ycnt) dose(dv) ctype(`ct') pre(2) pois ivar(cohsg)
    pct_all, mat(R_) kind(ame) ivar(cohsg) tole(`TE') tols(`TSA') lab(L2 `ct' dydx)
    pct_leg "L2 poisson i=cohsg `ct' dydx" 73
    if "`ct'" == "byTtre" {
        pct_wd R_ : ycnt cohsg t ttre, `P' contreat(dv) contreatcontrols(`ct') espre(2) espost(3) contreatelasticity
        pct_all, mat(R_) kind(dyex) ivar(cohsg) tole(`TE') tols(`TSA') lab(L2 `ct' dyex)
        pct_leg "L2 poisson i=cohsg `ct' dyex" 73
    }
}
timer off 12

* ---- L3. poisson, contreatpoly(2); lattice(all 2); both (same panel; both sides at 1e-12)
timer on 13
xtile lat2 = dv, nq(2)
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ycnt coh t ttre, `P' contreat(dv) contreatcontrols(basic) contreatpoly(2) espre(2) espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ycnt) dose(dv) ctype(basic) pre(2) pois poly(2)
    pct_all, mat(R_) kind(`kd') tole(`TE') tols(`TS') lab(L3 contreatpoly(2) `el')
    pct_leg "L3 poisson contreatpoly(2) `el'" 73
}
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ycnt coh t ttre, `P' contreat(dv) contreatcontrols(basic) lattice(all 2) espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ycnt) dose(dv) ctype(basic) pois lat(lat2)
    pct_all, mat(R_) kind(`kd') tole(`TE') tols(`TSA') lab(L3 lattice(all 2) `el')
    pct_leg "L3 poisson lattice(all 2) `el'" 41
}
pct_wd R_ : ycnt coh t ttre, `P' contreat(dv) contreatcontrols(basic) lattice(all 2) contreatpoly(2) espost(3)
pct_fit, y(ycnt) dose(dv) ctype(basic) pois lat(lat2) poly(2)
pct_all, mat(R_) kind(ame) tole(`TE') tols(`TSA') lab(L3 contreatpoly(2) lattice(all 2))
pct_leg "L3 poisson contreatpoly(2) with lattice(all 2) dydx" 41
timer off 13

* ---- L4. poisson, exact fit on noise-free data (wooldid at its default tolerance)
timer on 14
set seed 9303
pct_panel, units(300) attrit(.05) tausg(0)
gen double idx0 = ln(yexp) - tau
qui replace tau = cond(treated, .3 + .05*(t - ttre) + .2*dv, 0)
gen double yA = exp(idx0 + .15*dv + tau)
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : yA coh t ttre, fe(id) cluster(id) `all' poisson contreat(dv) contreatcontrols(basic) espre(2) espost(2) `eo'
    pct_prep, dose(dv) pre(2)
    pct_all, mat(R_) kind(`kd') truth(.2) tole(`TX') lab(L4 exact `el')
    pct_leg "L4 poisson exact fit `el': att = mean true effect, ame from the true slope .2" 32
}
timer off 14

* ---- L6. poisson, subgroups() with contreat() (both sides at 1e-12)
timer on 16
set seed 9808
pct_panel, units(400) taud(.2) attrit(.05)
pct_wd R_ : ycnt cohsg t ttre, `P' contreat(dv) contreatcontrols(byTime) subgroups(sg) espre(2) espost(2) contreatelasticity
pct_fit, y(ycnt) dose(dv) ctype(byTime) pre(2) pois ivar(cohsg)
pct_all, mat(R_) kind(dyex) ivar(cohsg) tole(`TE') tols(`TSA') lab(L6 full sample)
pct_leg "L6 poisson subgroups(sg) byTime dyex: full-sample rows" 65
pct_all, mat(S1_) kind(dyex) ivar(cohsg) sgif(sg == 1) tole(`TE') tols(`TSA') lab(L6 subgroup 1)
pct_leg "L6 poisson subgroups(sg): rows of subgroup 1" 65
pct_all, mat(S2_) kind(dyex) ivar(cohsg) sgif(sg == 2) tole(`TE') tols(`TSA') lab(L6 subgroup 2)
pct_leg "L6 poisson subgroups(sg): rows of subgroup 2" 65
pct_pw, sgvar(sg) ivar(cohsg) kind(dyex) tole(`TE') tols(`TSA') lab(L6 e(pwsgs))
pct_leg "L6 poisson subgroups(sg): e(pwsgs), subgroup 2 minus subgroup 1" 32
timer off 16

* ---- L7. LINEAR: contreatcontrols(byTtre); contreatwithin with no never-treated group (both sides at 1e-12)
timer on 17
local L fe(id) cluster(id) `all' regtol(12)
set seed 9505
pct_panel, units(400) taud(.2) attrit(.05)
pct_wd R_ : ylin cohsg t ttre, `L' contreat(dv) contreatcontrols(byTtre) espre(2) espost(3)
pct_fit, y(ylin) dose(dv) ctype(byTtre) pre(2) ivar(cohsg)
pct_all, mat(R_) kind(ame) ivar(cohsg) tole(`TEL') tols(`TSL') lab(L7a byTtre)
pct_leg "L7a linear i=cohsg byTtre dydx" 73
timer off 17

* ---- L8. LINEAR: contreatpoly(3) (same panel)
timer on 18
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ylin coh t ttre, `L' contreat(dv) contreatcontrols(basic) contreatpoly(3) espre(2) espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ylin) dose(dv) ctype(basic) pre(2) poly(3)
    pct_all, mat(R_) kind(`kd') tole(`TEL') tols(`TSL') lab(L8 contreatpoly(3) `el')
    pct_leg "L8 linear contreatpoly(3) `el'" 73
}
timer off 18

* ---- L7b. every unit treated at 4 or 6: from period 6 on there is no untreated row
timer on 17
set seed 9708
pct_panel, units(300) taud(.2) attrit(.05) share(1)
foreach el in dydx dyex {
    local kd = cond("`el'" == "dydx", "ame", "dyex")
    local eo = cond("`el'" == "dyex", "contreatelasticity", "")
    pct_wd R_ : ylin coh t ttre, `L' contreat(dv) contreatcontrols(basic) contreatwithin espost(3) `eo'
    if "`el'" == "dydx" pct_fit, y(ylin) dose(dv) ctype(basic) nod(coh == 6 & t >= 6)
    pct_all, mat(R_) kind(`kd') tole(`TEL') tols(`TSL') lab(L7b contreatwithin `el')
    pct_leg "L7b linear contreatwithin, no never-treated group, `el'" 41
}
timer off 17

timer off 1
qui timer list
dis "ORACLE_PCT seconds=" %5.0f r(t1) "  by leg L1-L8: " %4.0f r(t11) %4.0f r(t12) %4.0f r(t13) %4.0f r(t14) %4.0f r(t15) %4.0f r(t16) %4.0f r(t17) %4.0f r(t18)
local fails = scalar(pct_f)
local ncmp = scalar(pct_n)
dis "ORACLE_PCT comparisons=`ncmp'"
if `ncmp' < `MINCMP' {
    dis as error "ORACLE_PCT made `ncmp' comparisons, fewer than the `MINCMP' expected"
    local fails = `fails' + 1
}
if `fails' == 0 dis "ORACLE_PCT_ALL_PASS"
else dis as error "ORACLE_PCT_FAILS=`fails'"
exit, clear

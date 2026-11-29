* oracle_lib.do - shared code of the oracle tier (test/oracle/).
*
* Nothing in this file calls wooldid. It holds (1) qr_panel, a staggered-adoption panel generator with
* known cell-level truth, (2) mk, the standard ordinary design of the binary oracle, and (3) orc, a
* hand-built oracle for the binary-treatment estimands: its own sample-formation rule, one dummy per
* treated cohort-by-period cell in a plain reghdfe, its own aggregation weights written from the help's
* definitions of att, att_it, att_i and att_itime, and SE = sqrt(a'Va). Measured agreement with
* wooldid: 4e-14 on points and 7e-16 on standard errors over 98 configurations.

* ---------------------------------------------------------------------------------------------
* qr_panel: a staggered-adoption panel with known cell-level truth.
*
*   units(#)      number of units                         default 120
*   periods(#)    number of periods (t = 1..T)            default 8
*   onsets(nums)  onset periods of the treated waves      default "4 6"
*   share(#)      share of units ever treated             default .5 (split evenly over waves)
*   states(#)     units are nested in this many states; treatment is assigned by STATE when
*                 stassign is given, by unit otherwise    default 0 (no state structure)
*   stassign      assign onset at the state level
*   rho(#)        AR(1) coefficient of the unit error     default .5
*   sdst(#)       sd of a state-by-period common shock    default 0
*   tau0(#)       effect at onset                         default 1
*   taugrow(#)    effect growth per period since onset    default 0
*   tauwave(#)    extra effect per later wave             default 0   (cohort heterogeneity)
*   sdtau(#)      sd of a unit-level random effect size   default 0
*   null          no treatment effect at all
*   attrit(#)     share of unit-period rows dropped MCAR  default 0
*   wts           add a unit-level weight w in [.5,2]
*
* Leaves: id t ttre (missing = never treated) st coh (onset cohort id; 99 = never) y
*         tau (true effect on each row, 0 if untreated) treated w
* ---------------------------------------------------------------------------------------------
cap program drop qr_panel
program define qr_panel
    syntax [, units(integer 120) periods(integer 8) onsets(numlist) share(real .5) ///
              states(integer 0) stassign rho(real .5) sdst(real 0) tau0(real 1)    ///
              taugrow(real 0) tauwave(real 0) sdtau(real 0) null attrit(real 0) wts ]
    if "`onsets'" == "" local onsets "4 6"
    local nw : word count `onsets'
    drop _all
    if `states' > 0 & "`stassign'" != "" {
        qui set obs `states'
        gen long st = _n
        gen double u_ = runiform()
        sort u_
        gen int wave_ = 0
        local ntr = round(`share' * `states')
        forvalues k = 1/`nw' {
            qui replace wave_ = `k' if _n > (`k'-1)*`ntr'/`nw' & _n <= `k'*`ntr'/`nw'
        }
        local per = ceil(`units' / `states')
        qui expand `per'
        gen long id = _n
        drop u_
    }
    else {
        qui set obs `units'
        gen long id = _n
        gen double u_ = runiform()
        sort u_
        gen int wave_ = 0
        local ntr = round(`share' * `units')
        forvalues k = 1/`nw' {
            qui replace wave_ = `k' if _n > (`k'-1)*`ntr'/`nw' & _n <= `k'*`ntr'/`nw'
        }
        drop u_
        if `states' > 0 gen long st = 1 + mod(id, `states')
        else gen long st = id
    }
    gen double ttre = .
    forvalues k = 1/`nw' {
        local o : word `k' of `onsets'
        qui replace ttre = `o' if wave_ == `k'
    }
    gen double coh = cond(ttre < ., ttre, 99)
    gen double ai_ = rnormal()
    gen double ti_ = rnormal(0, `sdtau')
    gen double w = 1
    if "`wts'" != "" qui replace w = .5 + 1.5*runiform()
    qui expand `periods'
    bys id: gen int t = _n
    * AR(1) unit error with unit stationary variance
    gen double e_ = rnormal()
    qui bys id (t): replace e_ = `rho'*e_[_n-1] + sqrt(1-`rho'^2)*e_ if _n > 1
    * state-by-period common shock
    gen double s_ = 0
    if `sdst' > 0 {
        tempvar tag sh
        egen `tag' = tag(st t)
        gen double `sh' = rnormal(0, `sdst') if `tag'
        qui bys st t (`sh'): replace `sh' = `sh'[1]
        qui replace s_ = `sh'
    }
    gen byte treated = t >= ttre & ttre < .
    gen double tau = 0
    if "`null'" == "" {
        qui replace tau = `tau0' + `taugrow'*(t - ttre) + `tauwave'*(wave_ - 1) + ti_ if treated
    }
    gen double y = ai_ + .3*t + s_ + e_ + tau
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ ti_ e_ s_ wave_
    sort id t
end

cap program drop mk
program mk
    syntax [, attrit(real 0) seed(integer 1) units(integer 150) onsets(string) share(real .6) periods(integer 8) pretrend(real 0)]
    if "`onsets'"=="" local onsets 3 5 7
    set seed `seed'
    qr_panel, units(`units') periods(`periods') onsets(`onsets') share(`share') tauwave(.5) taugrow(.3) wts
    gen double u = runiform()
    qui bys id (t): replace u = u[1]
    qui drop if ttre==5 & u<.4
    gen double wr = w*(.5+runiform())
    gen byte sel = runiform()<.6
    gen double x = rnormal()
    if `pretrend'!=0 qui replace y = y + `pretrend'*t if ttre<.
    if `attrit'>0 qui drop if runiform()<`attrit'
    drop u
    sort id t
end
mata:
real matrix orc_agg(real rowvector b, real matrix V, real matrix C, real colvector sel)
{
    real colvector idx, i, W, Wr, lev, j
    real matrix a
    real scalar l
    idx = selectindex(sel)
    if (rows(idx)==0) return(J(4,2,.))
    i = C[idx,1]; W = C[idx,3]; Wr = C[idx,7]
    a = J(4, cols(b), 0)
    a[1, idx] = W'
    a[2, idx] = (W:/Wr)'
    lev = uniqrows(i)
    for (l=1; l<=rows(lev); l++) {
        j = selectindex(i:==lev[l])
        a[3, idx[j]] = (W[j]/sum(Wr[j]))'/rows(lev)
        a[4, idx[j]] = (W[j]:/Wr[j])'/rows(j)/rows(lev)
    }
    a = a :/ rowsum(a)
    return((a*b', sqrt(diagonal(a*V*a'))))
}
void orc_run(string scalar cellvars, real scalar K)
{
    real rowvector b
    real matrix V, C, R, ES, r
    real colvector rels
    real scalar k
    b = st_matrix("e(b)")[1, 2..K+1]
    V = st_matrix("e(V)")[2..K+1, 2..K+1]
    st_numscalar("orc_nomit", sum(diagonal(V):==0))
    C = st_data(., cellvars)
    R = orc_agg(b,V,C, C[,2]:>=0) \ orc_agg(b,V,C, C[,2]:<0)
    st_matrix("orc_main", R)
    rels = uniqrows(C[,2])
    ES = J(0,5,.)
    for (k=1;k<=rows(rels);k++) {
        r = orc_agg(b,V,C, C[,2]:==rels[k])
        ES = ES \ (rels[k], r[1,1], r[1,2], r[2,1], r[2,2])
    }
    st_matrix("orc_es", ES)
    st_matrix("orc_cells", (C, b', sqrt(diagonal(V))))
}
end
cap program drop orc
program orc
    * orc ivar [w], fe() esf rel() pre() mult() extra(absorb terms) ctr(controls)
    syntax varname [aw pw] [if] [, fe(string) esf rel(integer -1) pre(integer 0) mult(varname) trends cl(string) vce(string) oos(integer 0)]
    marksample touse
    local ivar `varlist'
    if "`cl'"=="" local cl id
    if "`vce'"=="" local vce cluster `cl'
    preserve
    qui keep if `touse'
    tempvar wv mv
    if "`weight'"!="" gen double `wv' `exp'
    else gen double `wv' = 1
    if "`mult'"!="" gen double `mv' = `wv'*`mult'
    else gen double `mv' = `wv'
    qui drop if missing(y, `ivar', t, `wv', `mv') | `wv'==0
    * --- own sample-formation rule
    qui sum t
    local tmax = r(max)
    gen double g_ = cond(ttre<=`tmax'+`oos', ttre, .)
    tempvar first hasref nun
    qui bys `ivar' (t): gen double `first' = t[1]
    qui drop if g_<. & `first'>=g_
    if "`esf'"!="" {
        qui bys `ivar': egen byte `hasref' = max(t==g_+`rel')
        qui drop if g_<. & !`hasref'
    }
    gen byte unt_ = g_>=. | t<g_
    if "`esf'"!="" qui replace unt_ = g_>=.
    qui bys t: egen `nun' = total(unt_)
    qui drop if `nun'==0
    * --- cells
    qui bys `ivar' (t): replace `first' = t[1]
    gen double rel_ = t - g_
    if "`esf'"!="" gen byte incell_ = g_<. & rel_!=`rel'
    else gen byte incell_ = g_<. & t>=max(g_-`pre', `first'+1)
    if "`trends'"!="" & "`esf'"!="" qui replace incell_ = 0 if rel_==`rel'-1
    qui egen long cell_ = group(`ivar' t) if incell_
    qui replace cell_ = 0 if !incell_
    qui sum cell_
    local K = r(max)
    local ab `ivar' t `fe'
    if "`trends'"!="" local ab `ab' i.`ivar'#c.t
    qui reghdfe y ib0.cell_ [`weight' `exp'], absorb(`ab') vce(`vce') tol(1e-12) keepsingletons
    scalar orc_N = e(N)
    scalar orc_df = e(df_r)
    qui keep if incell_
    collapse (sum) W_=`mv' Wr_=`wv' (count) n_=y (first) rel_ g_, by(cell_ `ivar' t)
    sort cell_
    mata: orc_run("`ivar' rel_ W_ n_ t g_ Wr_", `K')
    restore
end

* oracle_cmp: compare wooldid's e(wdidmainresults) with orc_main / orc_es. Returns r(maxb), r(maxse)
* (largest absolute differences over main, pretreatment and event-study rows), r(nes), r(dN).
cap program drop oracle_cmp
program oracle_cmp, rclass
    syntax , tag(string)
    tempname R
    mat `R' = e(wdidmainresults)
    local maxb = 0
    local maxs = 0
    local nrow = 0
    local k = 0
    foreach e in att att_it att_i att_itime {
        local ++k
        foreach blk in main pretreatment {
            local r = rownumb(`R', "`blk':`e'")
            local ro = `k' + 4*("`blk'"=="pretreatment")
            if `r'<. & orc_main[`ro',1]<. {
                local ++nrow
                local maxb = max(`maxb', abs(`R'[`r',1]-orc_main[`ro',1]))
                local maxs = max(`maxs', abs(`R'[`r',2]-orc_main[`ro',2]))
            }
        }
    }
    local nes = 0
    forvalues j = 1/`=rowsof(orc_es)' {
        local rl = orc_es[`j',1]
        local nm = cond(`rl'<0, "pre"+string(-`rl'), "post"+string(`rl'))
        local r1 = rownumb(`R', "ES_att:`nm'")
        local r2 = rownumb(`R', "ES_att_it:`nm'")
        if `r1'<. {
            local ++nes
            local maxb = max(`maxb', abs(`R'[`r1',1]-orc_es[`j',2]))
            local maxs = max(`maxs', abs(`R'[`r1',2]-orc_es[`j',3]))
        }
        if `r2'<. {
            local maxb = max(`maxb', abs(`R'[`r2',1]-orc_es[`j',4]))
            local maxs = max(`maxs', abs(`R'[`r2',2]-orc_es[`j',5]))
        }
    }
    return scalar maxb = `maxb'
    return scalar maxse = `maxs'
    return scalar nrow = `nrow'
    return scalar nes = `nes'
    return scalar dN = e(N) - orc_N
    dis as txt "  `tag': N " e(N) " (oracle " orc_N ")  rows " `nrow' "+" `nes' " ES  max|db| " %8.1e `maxb' "  max|dse| " %8.1e `maxs'
end

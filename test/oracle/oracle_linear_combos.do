* oracle_linear_combos.do - linear model: option combinations against a hand-built oracle (plain
* reghdfe with one dummy per treated cell, then the oracle's own weights and matrix algebra; no wooldid
* code), plus known-truth checks on noise-free data.
*
* What it checks, each leg on estimate AND standard error, and where it applies on N, e(df_r), p-values,
* intervals and tests:
*   1  multi-way clustering, cluster(id st) and cluster(id t): main, pretreatment and event-study rows,
*      e(b_es_*) / e(V_es_*), and e(df_r) = one less than the SMALLEST dimension's cluster count
*      (reghdfe's rule, and a direct count)
*   2  no variance option, so the robust default, with a fixed and with a pooled reference; pweights
*      without a variance option (robust)
*   3  subgroups() with i = cohort-by-subgroup, pweights, level(90): each subgroup's table, the pairwise
*      contrasts, the equality tests, each subgroup's e(b_es_*) / e(V_es_*), the iteffects cells and
*      their four weight columns
*   4  subgroups() with timetrends, controls() and woolcontrols() (4b); subgroups() with
*      timetrends alone (4c)
*   5  timetrends with controls(), with woolcontrols(x, noabsorb), with woolcontrols(x)
*   6  oostreatedcontrols(3) with esfixedbaseperiod and esrelativeto(-3): a cohort first treated three
*      periods past the panel end is a treated cohort with pre-treatment cells only, and the event study
*      has pre-treatment horizons on both sides of the reference period; main and event-study rows,
*      e(b_es_*) / e(V_es_*), the iteffects cells, and the cells counted from the design itself
*   7  level(): every interval of legs 1-8 is rebuilt as estimate -/+ invttail(df, (1-level)/2) x
*      se from the ORACLE's estimate, se and df, at level 90 (leg 3), 99 (leg 7) and 95 (the rest), for
*      main rows, subgroup rows, pairwise rows and iteffects cells; leg 7 itself is subgroups() under
*      cluster(st) at level(99)
*   8  an unbalanced panel (10% of rows missing) with pweights and subgroups(): all four estimands, with
*      the att_i and att_itime weights read off e(iteffects)
*   9  known truth on noise-free data for the option families of legs 5, 6 and 8 (leg 5's with
*      controls(xt) and woolcontrols(x), and with woolcontrols(x, noabsorb))
*
* The oracle (lc_orc + the orc_* Mata functions): its own sample-formation rule; one dummy per treated
* (level of i)-by-period cell in a plain reghdfe; aggregation weights written from the help's definitions
* of att, att_it, att_i and att_itime; SE = sqrt(a'Va); tests = Wald statistics on the cell coefficients
* referred to F(q, reghdfe's e(df_r)); p-values and intervals from t(reghdfe's e(df_r)).
*
* Designs: 330 or 360 units in 30 states, 9 or 10 periods, two or three onset waves plus never-treated,
* 5-10% of rows missing, unit-level weights, a unit-level and a time-varying covariate.
* Geometry: i = onset cohort or cohort-by-subgroup, fe(unit).
*
* Agreement measured on this script and the tolerances set from it are listed at "Tolerances" below.
*
* Run from test/oracle/:  "<stata>" -e do oracle_linear_combos.do  -> expect ORACLE_LC_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
do "../../wooldidinstall/wooldid.ado"
set linesize 200

* ---------------------------------------------------------------------------------------------------
* Tolerances. Each is about 100 times the worst agreement measured on the working tree at one processor
* (the script prints the worst difference of every class at the end, "ORACLE_LC worst ..."), with a floor
* of 1e-11: below that a change of summation order inside reghdfe or Stata would trip the check.
* b = estimates and weights, s = standard errors and variances, p = p-values and interval ends.
*
*   class                                            measured (b / s / p)          tolerance (b / s / p)
*   A  legs 1-3, 6-8: cell dummies and absorbed     1.2e-14 / 7.2e-16 / 3.3e-14   1e-11 / 1e-11 / 1e-11
*      effects only
*   T  legs 4c and 5: timetrends (the cohort trends  2.1e-13 / 2.3e-12 / 4.6e-12   5e-11 / 5e-10 / 5e-10
*      are regressors, so the two fits agree only
*      to the regression tolerance)
*   C  leg 4b: subgroups() with timetrends,          2.0e-13 / 2.9e-9 / 5.8e-9     1e-11 / 5e-7 / 5e-7
*      controls() and woolcontrols()
*   X  known truth on noise-free data                2.6e-15                       1e-11
*
* Class C is loose on standard errors for a known reason, not an untraced one. With sampling weights,
* controls and an event-study window the program's default (collapsed) path reads its standard errors
* through margins' finite-difference Jacobian, which carries a rounding residue that depends on the row
* the collapse retains - "up to about 1e-6 relative on standard errors", in the words of the program's
* own comment above wooldid_fcol. On this leg the standard errors differ from the oracle by up to
* 2.9e-9 at one processor and the estimates by 2.0e-13; the same residue has measured 3.1e-12 to 6e-8
* on other runs of this kind. 5e-7 sits above
* the documented residue for standard errors of this size and far below anything a wrong weight or a
* wrong variance would produce. Leg 4c is the same design with timetrends alone, held to class T. Legs
* 5a and 5b share weights + controls + an event-study window with 4b but measured clean (class T) at
* one processor and at eight.
* Counts (N, df, rows, relative periods, nobs) must agree exactly.
* ---------------------------------------------------------------------------------------------------
scalar LC_n = 0
scalar LC_v = 0
scalar LC_f = 0
cap program drop lc_tol
program define lc_tol
    args cls tb ts tp
    global LC_cls `cls'
    scalar lc_tb = `tb'
    scalar lc_ts = `ts'
    scalar lc_tp = `tp'
end
local TX 1e-11

* ---------------------------------------------------------------------------------------------------
* lc_panel: a staggered-adoption generator, linear part. The random draws for variables this script
* does not use are kept, in their order, so that each seed gives the dataset the tolerances were
* measured on.
*   id t ttre (missing = never treated)  st  coh (onset cohort; 99 = never)
*   sg (1 or 2, fixed within unit)  cohsg (= group(coh sg))  d (a unit-level draw in [.5, 2.5])
*   x (unit-level covariate)  xt (time-varying covariate)  w (unit-level weight in [.5, 2])
*   treated  tau (true effect; 0 if untreated)  ylin (outcome)  ylin0 (the same without noise)
* ---------------------------------------------------------------------------------------------------
cap program drop lc_panel
program define lc_panel
    syntax [, units(integer 300) periods(integer 8) onsets(numlist) share(real .5) states(integer 30)  ///
              tau0(real .3) taugrow(real .05) tauwave(real .1) tausg(real .2) bx(real 0) attrit(real 0)]
    if "`onsets'" == "" local onsets "4 6"
    local nw : word count `onsets'
    drop _all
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
    sort id
    gen long st = 1 + mod(id, `states')
    gen double ttre = .
    forvalues k = 1/`nw' {
        local o : word `k' of `onsets'
        qui replace ttre = `o' if wave_ == `k'
    }
    gen double coh = cond(ttre < ., ttre, 99)
    gen byte sg = 1 + (runiform() < .45)
    egen long cohsg = group(coh sg), missing
    gen double d = .5 + 2*runiform()
    gen double x = rnormal()
    gen double w = .5 + 1.5*runiform()
    gen double ai_ = rnormal()
    qui expand `periods'
    bys id: gen int t = _n
    gen double dv_ = rnormal()
    gen double xt = .5*x + rnormal()
    gen double e_ = rnormal()
    qui bys id (t): replace e_ = .5*e_[_n-1] + sqrt(.75)*e_ if _n > 1
    gen byte treated = t >= ttre & ttre < .
    gen double tau = 0
    qui replace tau = `tau0' + `taugrow'*(t - ttre) + `tauwave'*(wave_ - 1) + `tausg'*(sg == 2) if treated
    gen double ylin0 = ai_ + .1*t + `bx'*x + tau
    gen double ylin  = ylin0 + e_
    * the original's count outcome: drawn (and dropped) only to keep the random stream in step
    gen double yc_ = rpoisson(exp(1.5 + .4*ai_ + .05*t + `bx'*x + tau) * exp(.3*rnormal() - .045))
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ e_ wave_ dv_ yc_
    sort id t
end

* ---------------------------------------------------------------------------------------------------
* The comparison helpers. Every comparison goes through lc_chk, which counts it and FAILS when either
* side is empty, of the wrong shape or holds a missing value, or when the largest absolute difference
* is not below the tolerance.
* ---------------------------------------------------------------------------------------------------
mata:
real scalar lc_e(string scalar nm)
{
    real matrix v
    v = st_numscalar(nm)
    if (rows(v)==0 | cols(v)==0) return(.)
    return(v[1,1])
}
void lc_chk(string scalar tag, real matrix got, real matrix want, real scalar tol, string scalar key)
{
    real scalar ok, d
    string scalar wn
    ok = 1
    d = .
    st_numscalar("LC_n", st_numscalar("LC_n") + 1)
    if (rows(got)==0 | cols(got)==0 | rows(got)!=rows(want) | cols(got)!=cols(want)) ok = 0
    else if (hasmissing(got) | hasmissing(want)) ok = 0
    else {
        d = max(abs(got - want))
        ok = (d < tol)
        st_numscalar("LC_v", st_numscalar("LC_v") + rows(got)*cols(got))
        wn = "LC_w" + key
        if (lc_e(wn) >= .) st_numscalar(wn, d)
        else if (d > lc_e(wn)) st_numscalar(wn, d)
    }
    if (ok) printf("  ok   %-66s %4.0f values  maxdiff %8.1e  tol %7.0e\n", tag, rows(got)*cols(got), d, tol)
    else {
        st_numscalar("LC_f", st_numscalar("LC_f") + 1)
        errprintf("FAIL %s: got %g x %g (missing %g), want %g x %g (missing %g), maxdiff %8.1e, tol %7.0e\n", tag, rows(got), cols(got), missing(got), rows(want), cols(want), missing(want), d, tol)
    }
}
void lc_fail(string scalar tag)
{
    st_numscalar("LC_n", st_numscalar("LC_n") + 1)
    st_numscalar("LC_f", st_numscalar("LC_f") + 1)
    errprintf("FAIL %s\n", tag)
}
void lc_b(string scalar tag, real matrix got, real matrix want)
{
    lc_chk(tag, got, want, st_numscalar("lc_tb"), st_global("LC_cls") + "b")
}
void lc_s(string scalar tag, real matrix got, real matrix want)
{
    lc_chk(tag, got, want, st_numscalar("lc_ts"), st_global("LC_cls") + "s")
}
void lc_p(string scalar tag, real matrix got, real matrix want)
{
    lc_chk(tag, got, want, st_numscalar("lc_tp"), st_global("LC_cls") + "p")
}
void lc_n(string scalar tag, real matrix got, real matrix want)
{
    lc_chk(tag, got, want, .5, "N")
}

// ---- the oracle's algebra. ORC_b (K x 1) and ORC_V (K x K) are the cell effects and their variance;
// ORC_C is the cell table: 1 i, 2 relative period, 3 W (sum of the averaging weight), 4 Wr (sum of
// the regression weight), 5 n, 6 t, 7 onset, 8 subgroup, 9 cell id
real scalar orc_type(string scalar s)
{
    if (s=="att") return(1)
    if (s=="att_it") return(2)
    if (s=="att_i") return(3)
    if (s=="att_itime") return(4)
    return(.)
}
real rowvector orc_a(real matrix C, real scalar type, real colvector sel)
{
    // the estimand's weights over the selected cells
    real colvector idx, i, W, Wr, lev, j
    real rowvector a
    real scalar l
    idx = selectindex(sel)
    a = J(1, rows(C), 0)
    if (rows(idx)==0) return(a)
    i = C[idx,1]; W = C[idx,3]; Wr = C[idx,4]
    if (type==1) a[idx] = W'
    else if (type==2) a[idx] = (W:/Wr)'
    else {
        lev = uniqrows(i)
        for (l=1; l<=rows(lev); l++) {
            j = selectindex(i:==lev[l])
            if (type==3) a[idx[j]] = (W[j]/sum(Wr[j]))'/rows(lev)
            else         a[idx[j]] = (W[j]:/Wr[j])'/rows(j)/rows(lev)
        }
    }
    return(a/sum(a))
}
void orc_load(string scalar cellvars, real scalar K, string scalar xname, string scalar xbarvar)
{
    // picks the cell-dummy coefficients BY NAME out of e(b); with xname also k.cell_#c.xname, and turns
    // them into cell effects b_k + g_k * xbar_k
    external real colvector ORC_b
    external real matrix ORC_V, ORC_C
    real rowvector b
    real matrix V, A, C
    string matrix cs
    real scalar k, j, nomit, p
    real colvector xbar
    b = st_matrix("e(b)"); V = st_matrix("e(V)"); cs = st_matrixcolstripe("e(b)")
    C = st_data(., cellvars)
    if (xbarvar!="") xbar = st_data(., xbarvar)
    A = J(K, cols(b), 0)
    nomit = 0
    for (k=1; k<=K; k++) {
        p = 0
        for (j=1; j<=cols(b); j++) {
            if (cs[j,2]==strofreal(k)+".cell_") {
                A[k,j] = 1
                p = 1
            }
            if (xname!="") {
                if (cs[j,2]==strofreal(k)+".cell_#c."+xname) A[k,j] = xbar[k]
            }
        }
        if (p==0) nomit++
        else if (V[selectindex(A[k,]:==1), selectindex(A[k,]:==1)]==0) nomit++
    }
    ORC_b = A*b'
    ORC_V = A*V*A'
    ORC_C = C
    st_numscalar("orc_nomit", nomit + (rows(C)!=K))
    st_numscalar("orc_K", K)
}
real colvector orc_sel(string scalar eq, real scalar k, real scalar sg)
{
    // eq: "main" (rel>=0), "pre" (rel<0), "es" (rel==k); sg missing = all
    external real matrix ORC_C
    real colvector sel
    sel = J(rows(ORC_C),1,1)
    if (sg<.) sel = sel :& (ORC_C[,8]:==sg)
    if (eq=="main") sel = sel :& (ORC_C[,2]:>=0)
    else if (eq=="pre") sel = sel :& (ORC_C[,2]:<0)
    else sel = sel :& (ORC_C[,2]:==k)
    return(sel)
}
real rowvector orc_row(real rowvector a)
{
    external real colvector ORC_b
    external real matrix ORC_V
    return((a*ORC_b, sqrt(a*ORC_V*a')))
}
real rowvector orc_wald(real matrix A)
{
    // (Wald chi2, q, F = chi2/q)
    external real colvector ORC_b
    external real matrix ORC_V
    real colvector d
    real scalar w
    d = A*ORC_b
    w = d'*invsym(A*ORC_V*A')*d
    return((w, rows(A), w/rows(A)))
}
real matrix orc_es(real scalar type, real rowvector rels, real scalar sg)
{
    // weight matrix of the event-study rows at the listed relative periods
    external real matrix ORC_C
    real matrix A
    real scalar j
    A = J(0, rows(ORC_C), 0)
    for (j=1; j<=cols(rels); j++) A = A \ orc_a(ORC_C, type, orc_sel("es", rels[j], sg))
    return(A)
}

// ---- comparisons of wooldid's stored results with the oracle
void lc_tab(string scalar mname, real scalar sg, string scalar tag, real scalar nexp, real scalar level)
{
    // a results table (e(wdidmainresults), e(wdidsgresults_#)): every row's estimate, se, p and interval;
    // p and interval are rebuilt from the ORACLE's estimate, se and df at the stated level
    external real matrix ORC_C
    real matrix R, G, W
    string matrix rs, cs
    real scalar r, type, k, df, tcrit, bad
    real colvector sel
    real rowvector o
    string scalar eq, nm, lv
    R = st_matrix(mname)
    if (rows(R)==0 | cols(R)<7) {
        lc_fail(tag + ": " + mname + " absent")
        return
    }
    rs = st_matrixrowstripe(mname); cs = st_matrixcolstripe(mname)
    df = st_numscalar("orc_df")
    tcrit = invttail(df, (1-level/100)/2)
    lv = strofreal(level)
    G = J(rows(R), 6, .); W = J(rows(R), 6, .)
    bad = 0
    for (r=1; r<=rows(R); r++) {
        eq = rs[r,1]; nm = rs[r,2]
        k = .
        type = .
        if (eq=="main" | eq=="pretreatment") {
            type = orc_type(nm)
            sel = orc_sel(eq=="main" ? "main" : "pre", ., sg)
        }
        else if (eq=="ES_att" | eq=="ES_att_it") {
            k = strtoreal(subinstr(subinstr(nm,"post",""),"pre","-"))
            sel = orc_sel("es", k, sg)
            type = (eq=="ES_att" ? 1 : 2)
        }
        if (type>=.) {
            bad++
            continue
        }
        if (sum(sel)==0) {
            bad++
            continue
        }
        o = orc_row(orc_a(ORC_C, type, sel))
        G[r,] = (R[r,1], R[r,2], R[r,4], R[r,5], R[r,6], (k<. ? R[r,7] : 0))
        W[r,] = (o[1], o[2], 2*ttail(df, abs(o[1]/o[2])), o[1]-tcrit*o[2], o[1]+tcrit*o[2], (k<. ? k : 0))
    }
    lc_n(tag + " rows, rows without an oracle twin, interval columns named for the level", (rows(R), bad, cs[5,2]=="lb"+lv, cs[6,2]=="ub"+lv), (nexp, 0, 1, 1))
    lc_n(tag + " relative-period column", G[,6], W[,6])
    lc_b(tag + " estimates", G[,1], W[,1])
    lc_s(tag + " standard errors", G[,2], W[,2])
    lc_p(tag + " p-values, t(df)", G[,3], W[,3])
    lc_p(tag + " intervals at level " + lv, G[,(4,5)], W[,(4,5)])
}
void lc_pw(string scalar tag, real scalar nexp, real scalar level)
{
    // e(pwsgs): each pairwise contrast "<type>:<s2>vs<s1>" = subgroup s2 minus subgroup s1
    external real matrix ORC_C
    real matrix R, G, W
    string matrix rs, cs
    real scalar r, type, s1, s2, df, tcrit, bad
    string scalar eq, part, lv
    real rowvector o
    R = st_matrix("e(pwsgs)")
    if (rows(R)==0 | cols(R)<6) {
        lc_fail(tag + ": e(pwsgs) absent")
        return
    }
    rs = st_matrixrowstripe("e(pwsgs)"); cs = st_matrixcolstripe("e(pwsgs)")
    df = st_numscalar("orc_df")
    tcrit = invttail(df, (1-level/100)/2)
    lv = strofreal(level)
    G = J(rows(R), 5, .); W = J(rows(R), 5, .)
    bad = 0
    for (r=1; r<=rows(R); r++) {
        eq = rs[r,1]
        part = "main"
        if (substr(eq,1,4)=="pre_") {
            part = "pre"
            eq = substr(eq,5,.)
        }
        type = orc_type(eq)
        s1 = .
        s2 = .
        if (regexm(rs[r,2], "^([0-9]+)vs([0-9]+)")) {
            s2 = strtoreal(regexs(1))
            s1 = strtoreal(regexs(2))
        }
        if (type>=. | s1>=. | s2>=.) {
            bad++
            continue
        }
        if (sum(orc_sel(part,.,s1))==0 | sum(orc_sel(part,.,s2))==0) {
            bad++
            continue
        }
        o = orc_row(orc_a(ORC_C,type,orc_sel(part,.,s2)) - orc_a(ORC_C,type,orc_sel(part,.,s1)))
        G[r,] = (R[r,1], R[r,2], R[r,4], R[r,5], R[r,6])
        W[r,] = (o[1], o[2], 2*ttail(df, abs(o[1]/o[2])), o[1]-tcrit*o[2], o[1]+tcrit*o[2])
    }
    lc_n(tag + " pairwise rows, rows without an oracle twin, interval columns named for the level", (rows(R), bad, cs[5,2]=="lb"+lv, cs[6,2]=="ub"+lv), (nexp, 0, 1, 1))
    lc_b(tag + " pairwise estimates", G[,1], W[,1])
    lc_s(tag + " pairwise standard errors", G[,2], W[,2])
    lc_p(tag + " pairwise p-values, t(df)", G[,3], W[,3])
    lc_p(tag + " pairwise intervals at level " + lv, G[,(4,5)], W[,(4,5)])
}
void lc_eq(string scalar tag, string rowvector types, real rowvector sgs)
{
    // e(joint_[pre_]<type>_allsgssame): Wald test that every subgroup's row equals the first subgroup's
    external real matrix ORC_C
    real matrix A
    real rowvector w
    real colvector got, want
    real scalar i, j, p, type, df
    string scalar part
    df = st_numscalar("orc_df")
    got = J(2*cols(types), 1, .)
    want = got
    for (i=1; i<=cols(types); i++) {
        type = orc_type(types[i])
        for (p=1; p<=2; p++) {
            part = (p==1 ? "main" : "pre")
            A = J(0, rows(ORC_C), 0)
            for (j=2; j<=cols(sgs); j++) A = A \ (orc_a(ORC_C,type,orc_sel(part,.,sgs[j])) - orc_a(ORC_C,type,orc_sel(part,.,sgs[1])))
            w = orc_wald(A)
            want[2*(i-1)+p] = Ftail(w[2], df, w[3])
            got[2*(i-1)+p] = lc_e("e(joint_" + (p==1 ? "" : "pre_") + types[i] + "_allsgssame)")
        }
    }
    lc_p(tag + " equality of the subgroups, F(" + strofreal(cols(sgs)-1) + ",df)", got, want)
}
void lc_es(string scalar tag, real scalar type, real scalar sg, real rowvector rels)
{
    // e(b_es_*), e(V_es_*) at the relative periods listed (the list is the EXPECTED layout, so it also
    // says which period is the reference)
    external real colvector ORC_b
    external real matrix ORC_V
    real matrix A, B, V
    string matrix cs
    string scalar ty, suf, nm
    real rowvector got
    real scalar j
    ty = (type==1 ? "att" : "att_it")
    suf = (sg<. ? "_s" + strofreal(sg) : "")
    nm = tag + " ES " + ty + suf
    B = st_matrix("e(b_es_" + ty + suf + ")")
    V = st_matrix("e(V_es_" + ty + suf + ")")
    if (rows(B)==0 | rows(V)==0) {
        lc_fail(nm + ": e(b_es) or e(V_es) absent")
        return
    }
    cs = st_matrixcolstripe("e(b_es_" + ty + suf + ")")
    got = J(1, rows(cs), .)
    for (j=1; j<=rows(cs); j++) got[j] = strtoreal(subinstr(subinstr(cs[j,2],"post",""),"pre","-"))
    lc_n(nm + " relative periods reported", got, rels)
    if (cols(got)!=cols(rels)) return
    A = orc_es(type, rels, sg)
    lc_b(nm + " e(b_es)", B', A*ORC_b)
    lc_s(nm + " e(V_es)", V, A*ORC_V*A')
}
void lc_ite(string scalar tag, real scalar nexp, real scalar level)
{
    // e(iteffects): one row per cell, matched to the oracle's cell by (i, period); estimate, se, p,
    // interval, onset, relative period, nobs, the cell's weight sum, and the four weight columns
    // (normalised over the post rows and over the pre rows) against the oracle's estimand weights
    external real colvector ORC_b
    external real matrix ORC_V, ORC_C
    real matrix G
    string matrix cs
    real scalar r, df, tcrit, c, type, k
    real colvector idx, kk, se, w, b
    real rowvector a
    string scalar lv, nm
    nm = tag + " iteffects"
    G = st_matrix("e(iteffects)")
    if (rows(G)==0 | cols(G)<15) {
        lc_fail(nm + ": e(iteffects) absent")
        return
    }
    cs = st_matrixcolstripe("e(iteffects)")
    df = st_numscalar("orc_df")
    tcrit = invttail(df, (1-level/100)/2)
    lv = strofreal(level)
    kk = J(rows(G), 1, .)
    for (r=1; r<=rows(G); r++) {
        idx = selectindex((ORC_C[,1]:==G[r,1]) :& (ORC_C[,6]:==G[r,3]))
        if (rows(idx)==1) kk[r] = idx[1]
    }
    lc_n(nm + " rows, oracle cells, rows matched to a cell, interval columns named for the level", (rows(G), rows(ORC_C), sum(kk:<.), cs[8,2]=="lb"+lv, cs[9,2]=="ub"+lv), (nexp, nexp, nexp, 1, 1))
    if (hasmissing(kk)) return
    if (rows(uniqrows(kk))!=rows(kk)) {
        lc_fail(nm + ": two rows matched one oracle cell")
        return
    }
    b = ORC_b[kk]
    se = sqrt(diagonal(ORC_V))[kk]
    lc_n(nm + " onset, relative period, nobs", G[,(2,4,11)], ORC_C[kk,(7,2,5)])
    lc_b(nm + " estimates", G[,5], b)
    lc_s(nm + " standard errors", G[,6], se)
    lc_p(nm + " p-values, t(df)", G[,7], 2*ttail(df, abs(b:/se)))
    lc_p(nm + " intervals at level " + lv, G[,(8,9)], (b-tcrit*se, b+tcrit*se))
    lc_b(nm + " w_att = the cell's weight sum (ratio)", G[,12]:/ORC_C[kk,3], J(rows(G),1,1))
    for (c=12; c<=15; c++) {
        type = orc_type(substr(cs[c,2],3,.))
        if (type>=.) {
            lc_fail(nm + ": column " + strofreal(c) + " is not a weight column")
            continue
        }
        for (k=1; k<=2; k++) {
            if (k==1) w = G[,c] :* (G[,4]:>=0)
            else      w = G[,c] :* (G[,4]:<0)
            a = orc_a(ORC_C, type, orc_sel(k==1 ? "main" : "pre", ., .))
            lc_b(nm + " " + cs[c,2] + (k==1 ? " over post rows" : " over pre rows") + " = the oracle's estimand weights", w/sum(w), a[kk]')
        }
    }
}
void lc_cells(string scalar tag, real scalar npost, real scalar npre, real scalar ref)
{
    // e(iteffects) against the design itself (i = onset): the number of treated and of pre-treatment
    // cells, none at the reference period, relative period = t - onset
    real matrix G
    G = st_matrix("e(iteffects)")
    if (rows(G)==0 | cols(G)<4) {
        lc_fail(tag + ": e(iteffects) absent")
        return
    }
    lc_n(tag + " iteffects: treated cells, pre-treatment cells, cells at the reference period", (sum(G[,4]:>=0), sum(G[,4]:<0), sum(G[,4]:==ref)), (npost, npre, 0))
    lc_n(tag + " iteffects: relative period = t - onset", G[,4], G[,3] - G[,1])
}
end

* chk "tag" got want tol key: one scalar comparison through lc_chk
cap program drop chk
program define chk
    args tag got want tol key
    tempname g w
    scalar `g' = `got'
    scalar `w' = `want'
    mata: lc_chk("`tag'", st_numscalar("`g'"), st_numscalar("`w'"), `tol', "`key'")
end
* lc_rc "tag" rc: a call that failed is a failed comparison
cap program drop lc_rc
program define lc_rc
    args tag rc
    mata: lc_chk("`tag' return code", `rc', 0, .5, "N")
end
cap program drop lc_eclear
program define lc_eclear, eclass
    ereturn clear
end
* lc_base "tag": N, e(df_r) = reghdfe's, no cell dummy omitted by the oracle regression
cap program drop lc_base
program define lc_base
    args tag
    dis as txt "  `tag': N " e(N) " (oracle " orc_N "), e(df_r) " e(df_r) " (reghdfe " orc_df "), oracle cells " orc_K
    chk "`tag' N" e(N) orc_N .5 N
    chk "`tag' e(df_r) = reghdfe's" e(df_r) orc_df .5 N
    chk "`tag' cell dummies omitted in the oracle regression" orc_nomit 0 .5 N
end

* lc_truth "tag" matname "equation:row" want tol: a table row's estimate against a known truth
cap program drop lc_truth
program define lc_truth
    args tag m row want tol
    tempname g
    cap scalar `g' = `m'[rownumb(`m', "`row'"), 1]
    if _rc scalar `g' = .
    chk "`tag': `row'" `g' `want' `tol' X
end

* ---------------------------------------------------------------------------------------------------
* lc_orc y [w], i(ivar) [g(onset var) fe() vce() esf rel(-1) pre(0) trends ctr() wcc() sg() oos(0)]
* The oracle fit. Forms the sample by its own rule, builds one dummy per treated cell, runs reghdfe, and
* leaves the cell effects in Mata (ORC_b, ORC_V, ORC_C) and scalars orc_N orc_df orc_mincl orc_nomit.
*   esf rel(#)  fixed reference period at relative period #; otherwise the pooled reference with pre(#)
*               pre-treatment periods in the window
*   trends      cohort-specific linear trends as regressors (one more reference period)
*   ctr()       controls passed through;  wcc(x) x by i, x by period and x by treated cell (woolcontrols()),
*               every slope a regressor, each cell's effect read at the cell's weighted mean of x
*   sg()        subgroup of each cell;  oos(#) cohorts first treated up to # periods past the panel end
*               keep their cells
* wooldid's e() results are held and restored around the regression.
* ---------------------------------------------------------------------------------------------------
cap program drop lc_orc
program define lc_orc
    syntax varname [aw pw] , i(varname) [g(varname) fe(string) vce(string) esf rel(integer -1) pre(integer 0) ///
        trends ctr(string) wcc(varname) sg(varname) oos(integer 0)]
    local y `varlist'
    if "`g'"=="" local g ttre
    if "`vce'"=="" local vce cluster id
    tempname hold
    _estimates hold `hold', nullok restore
    preserve
    tempvar wv mv sgv first hasref nun es
    if "`sg'"=="" gen byte `sgv' = 0
    else gen double `sgv' = `sg'
    if "`weight'"!="" gen double `wv' `exp'
    else gen double `wv' = 1
    gen double `mv' = `wv'
    qui drop if missing(`y', `i', t, `wv', `mv') | `wv'==0
    if "`wcc'"!="" qui drop if missing(`wcc')
    * --- own sample-formation rule
    qui sum t
    local tmax = r(max)
    gen double g_ = cond(`g'<=`tmax'+`oos', `g', .)
    qui bys `i' (t): gen double `first' = t[1]
    qui drop if g_<. & `first'>=g_
    if "`esf'"!="" {
        qui bys `i': egen byte `hasref' = max(t==g_+`rel')
        qui drop if g_<. & !`hasref'
    }
    gen byte unt_ = g_>=. | t<g_
    if "`esf'"!="" qui replace unt_ = g_>=.
    qui bys t: egen `nun' = total(unt_)
    qui drop if `nun'==0
    * --- cells
    qui bys `i' (t): replace `first' = t[1]
    gen double rel_ = t - g_
    if "`esf'"!="" gen byte incell_ = g_<. & rel_!=`rel'
    else gen byte incell_ = g_<. & t>=max(g_-`pre', `first'+1+("`trends'"!=""))
    if "`trends'"!="" & "`esf'"!="" qui replace incell_ = 0 if rel_==`rel'-1
    qui egen long cell_ = group(`i' t) if incell_
    qui replace cell_ = 0 if !incell_
    qui sum cell_
    local K = r(max)
    local rhs ib0.cell_
    if "`trends'"!="" local rhs `rhs' i.`i'#c.t
    if "`ctr'"!="" local rhs `rhs' `ctr'
    local ccc
    if "`wcc'"!="" {
        * the slope variable is zeroed outside the cells: "ib0.cell_#c.x" alone would keep a base-level
        * slope (Stata keeps it when c.x is not a main effect)
        gen double xz_ = `wcc'*(cell_>0)
        local rhs `rhs' ib0.cell_#c.xz_ i.`i'#c.`wcc' i.t#c.`wcc'
        local ccc `wcc'
        local xcoef xz_
    }
    qui reghdfe `y' `rhs' [`weight' `exp'], absorb(`i' t `fe') vce(`vce') tol(1e-11)
    scalar orc_N = e(N)
    scalar orc_df = e(df_r)
    * the smallest cluster count over the cluster variables, counted directly
    scalar orc_mincl = .
    if word("`vce'", 1)=="cluster" {
        gen byte `es' = e(sample)
        local clv : subinstr local vce "cluster" ""
        foreach v of local clv {
            mata: st_numscalar("orc_c_", rows(uniqrows(st_data(., "`v'", "`es'"))))
            scalar orc_mincl = min(orc_mincl, orc_c_)
        }
    }
    qui keep if incell_ & e(sample)
    gen double xw_ = 0
    if "`ccc'"!="" qui replace xw_ = `mv'*`ccc'
    collapse (sum) W_=`mv' Wr_=`wv' xw_ (count) n_=`y' (first) rel_ g_ sg_=`sgv', by(cell_ `i' t)
    gen double xbar_ = xw_/W_
    sort cell_
    local xbv = cond("`ccc'"!="", "xbar_", "")
    mata: orc_load("`i' rel_ W_ Wr_ n_ t g_ sg_ cell_", `K', "`xcoef'", "`xbv'")
    restore
    _estimates unhold `hold'
end

* lc_sgall: every subgroup check after one wooldid + lc_orc pair
cap program drop lc_sgall
program define lc_sgall
    syntax , tag(string) sgs(numlist) rows(integer) pwrows(integer) [level(real 95) rels(string) ///
        ite(integer 0)]
    mata: lc_tab("e(wdidmainresults)", ., "`tag' main", `rows', `level')
    foreach s of local sgs {
        mata: lc_tab("e(wdidsgresults_`s')", `s', "`tag' subgroup `s'", `rows', `level')
    }
    mata: lc_pw("`tag'", `pwrows', `level')
    mata: lc_eq("`tag'", tokens("att att_it att_i att_itime"), strtoreal(tokens("`sgs'")))
    if "`rels'"!="" {
        foreach s in . `sgs' {
            mata: lc_es("`tag'", 1, `s', strtoreal(tokens("`rels'")))
            mata: lc_es("`tag'", 2, `s', strtoreal(tokens("`rels'")))
        }
    }
    if `ite' mata: lc_ite("`tag'", `ite', `level')
end
cap program drop lc_lap
program define lc_lap
    args tag
    timer off 1
    qui timer list 1
    dis as txt "  [`tag' done at " %4.0f r(t1) " s; comparisons so far " LC_n ", fails " LC_f "]"
    timer on 1
end

timer clear
timer on 1
local E att att_it att_i att_itime

* =====================================================================================================
* Legs 1-2. 330 units x 9 periods, onsets 4 and 6, a third of the later wave removed, 6% of rows missing
* =====================================================================================================
set seed 20261
lc_panel, units(330) periods(9) onsets(4 6) states(30)
qui drop if coh==6 & mod(id,3)==0
qui drop if runiform()<.06
gen double wt = w*(.5+runiform())
lc_tol A 1e-11 1e-11 1e-11

* ---- 1. multi-way clustering (fixed reference)
foreach cl in "id st" "id t" {
    local tag 1 cluster(`cl')
    lc_eclear
    cap qui wooldid ylin coh t ttre, `E' fe(id) cluster(`cl') espre(2) espost(3) esfixedbaseperiod
    lc_rc "`tag' wooldid" `=_rc'
    cap noi lc_orc ylin, i(coh) fe(id) esf vce(cluster `cl')
    lc_rc "`tag' oracle" `=_rc'
    lc_base "`tag'"
    chk "`tag' e(df_r) = smallest cluster count - 1 (direct count)" e(df_r) orc_mincl-1 .5 N
    mata: lc_tab("e(wdidmainresults)", ., "`tag' main", 18, 95)
    mata: lc_es("`tag'", 1, ., (-3,-2,0,1,2))
    mata: lc_es("`tag'", 2, ., (-3,-2,0,1,2))
}
* pweights under cluster(id st), pooled reference
lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) cluster(id st) espre(2) espost(3)
lc_rc "1 pw cluster(id st) pooled wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) pre(2) vce(cluster id st)
lc_rc "1 pw cluster(id st) pooled oracle" `=_rc'
lc_base "1 pw cluster(id st) pooled"
chk "1 pw cluster(id st) pooled e(df_r) = smallest cluster count - 1 (direct count)" e(df_r) orc_mincl-1 .5 N
mata: lc_tab("e(wdidmainresults)", ., "1 pw cluster(id st) pooled main", 18, 95)
lc_lap "leg 1"

* ---- 2. no variance option (the robust default), fixed and pooled reference; pweights without a variance
* option (robust)
lc_eclear
cap qui wooldid ylin coh t ttre, `E' fe(id) espre(2) espost(3) esfixedbaseperiod
lc_rc "2 robust wooldid" `=_rc'
cap noi lc_orc ylin, i(coh) fe(id) esf vce(robust)
lc_rc "2 robust oracle" `=_rc'
lc_base "2 robust"
mata: lc_tab("e(wdidmainresults)", ., "2 robust main", 18, 95)
mata: lc_es("2 robust", 1, ., (-3,-2,0,1,2))
mata: lc_es("2 robust", 2, ., (-3,-2,0,1,2))

lc_eclear
cap qui wooldid ylin coh t ttre, `E' fe(id) espre(2) espost(3)
lc_rc "2 no variance option wooldid" `=_rc'
cap noi lc_orc ylin, i(coh) fe(id) pre(2) vce(robust)
lc_rc "2 no variance option oracle" `=_rc'
lc_base "2 no variance option"
mata: lc_tab("e(wdidmainresults)", ., "2 no variance option main", 18, 95)

lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) espre(2) espost(3)
lc_rc "2 pw, no variance option wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) pre(2) vce(robust)
lc_rc "2 pw, no variance option oracle" `=_rc'
lc_base "2 pw, no variance option"
mata: lc_tab("e(wdidmainresults)", ., "2 pw, no variance option main", 18, 95)
lc_lap "leg 2"

* =====================================================================================================
* Legs 3, 4, 7. 360 units x 9 periods, 6% of rows missing, three subgroups, i = cohort-by-subgroup
* =====================================================================================================
set seed 20263
lc_panel, units(360) periods(9) onsets(4 6) states(30)
qui drop if runiform()<.06
gen double wt = w*(.5+runiform())
gen byte sg3 = 1 + mod(id,3)
egen long cohsg3 = group(coh sg3)

* ---- 3. subgroups, pweights, level(90), fixed reference, iteffects
lc_eclear
cap qui wooldid ylin cohsg3 t ttre [pw=wt], `E' fe(id) cluster(id) espre(2) espost(3) esfixedbaseperiod subgroups(sg3) iteffects level(90)
lc_rc "3 subgroups L90 wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(cohsg3) fe(id) esf sg(sg3)
lc_rc "3 subgroups L90 oracle" `=_rc'
lc_base "3 subgroups L90"
chk "3 subgroups L90 e(level)" e(level) 90 .5 N
lc_sgall, tag(3 subgroups L90) sgs(1 2 3) rows(18) pwrows(24) level(90) rels(-3 -2 0 1 2) ite(48)
lc_lap "leg 3"

* ---- 7. level(99) under cluster(st) (30 clusters crossing the cohorts), same design
lc_eclear
cap qui wooldid ylin cohsg3 t ttre [pw=wt], `E' fe(id) cluster(st) espre(2) espost(3) esfixedbaseperiod subgroups(sg3) iteffects level(99)
lc_rc "7 subgroups cluster(st) L99 wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(cohsg3) fe(id) esf sg(sg3) vce(cluster st)
lc_rc "7 subgroups cluster(st) L99 oracle" `=_rc'
lc_base "7 subgroups cluster(st) L99"
chk "7 subgroups cluster(st) L99 e(level)" e(level) 99 .5 N
chk "7 subgroups cluster(st) L99 e(df_r) = cluster count - 1 (direct count)" e(df_r) orc_mincl-1 .5 N
lc_sgall, tag(7 subgroups cluster(st) L99) sgs(1 2 3) rows(18) pwrows(24) level(99) rels(-3 -2 0 1 2) ite(48)
lc_lap "leg 7"

* ---- 4b. subgroups with timetrends, controls(xt) and woolcontrols(x), pweights, pooled reference
* (class C: see "Tolerances" for why the standard errors of this leg are held to 5e-7 only)
lc_tol C 1e-11 5e-7 5e-7
lc_eclear
cap qui wooldid ylin cohsg3 t ttre [pw=wt], `E' fe(id) cluster(id) espre(1) espost(3) subgroups(sg3) iteffects timetrends controls(xt) woolcontrols(x)
lc_rc "4b subgroups trends+controls+wcc wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(cohsg3) fe(id) pre(1) sg(sg3) trends ctr(xt) wcc(x)
lc_rc "4b subgroups trends+controls+wcc oracle" `=_rc'
lc_base "4b subgroups trends+controls+wcc"
lc_sgall, tag(4b subgroups trends+controls+wcc) sgs(1 2 3) rows(16) pwrows(24) ite(36)
lc_lap "leg 4b"

* ---- 4c. subgroups with timetrends alone, fixed reference (reference periods -1 and -2): the tight
* twin of 4b.
lc_tol T 5e-11 5e-10 5e-10
lc_eclear
cap qui wooldid ylin cohsg3 t ttre [pw=wt], `E' fe(id) cluster(id) espre(2) espost(3) esfixedbaseperiod subgroups(sg3) iteffects timetrends
lc_rc "4c subgroups trends wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(cohsg3) fe(id) esf sg(sg3) trends
lc_rc "4c subgroups trends oracle" `=_rc'
lc_base "4c subgroups trends"
lc_sgall, tag(4c subgroups trends) sgs(1 2 3) rows(18) pwrows(24) rels(-4 -3 0 1 2) ite(42)
lc_lap "leg 4c"

* =====================================================================================================
* Leg 5. 360 units x 9 periods, the unit-level covariate enters the outcome, 6% of rows missing
* =====================================================================================================
set seed 20266
lc_panel, units(360) periods(9) onsets(4 6) states(30) bx(.4)
qui drop if runiform()<.06
gen double wt = w*(.5+runiform())
lc_tol T 5e-11 5e-10 5e-10

* ---- 5a. timetrends + controls(xt), pooled reference
lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) cluster(id) espre(1) espost(3) timetrends controls(xt)
lc_rc "5a trends+controls wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) pre(1) trends ctr(xt)
lc_rc "5a trends+controls oracle" `=_rc'
lc_base "5a trends+controls"
mata: lc_tab("e(wdidmainresults)", ., "5a trends+controls main", 16, 95)

* ---- 5b. timetrends + woolcontrols(x, noabsorb), fixed reference (two reference periods)
lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) cluster(id) espre(2) espost(3) esfixedbaseperiod timetrends woolcontrols(x, noabsorb)
lc_rc "5b trends+wcc noabsorb wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) esf trends wcc(x)
lc_rc "5b trends+wcc noabsorb oracle" `=_rc'
lc_base "5b trends+wcc noabsorb"
mata: lc_tab("e(wdidmainresults)", ., "5b trends+wcc noabsorb main", 18, 95)
mata: lc_es("5b trends+wcc noabsorb", 1, ., (-4,-3,0,1,2))
mata: lc_es("5b trends+wcc noabsorb", 2, ., (-4,-3,0,1,2))

* ---- 5c. timetrends + woolcontrols(x), fixed reference
lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) cluster(id) espre(2) espost(3) esfixedbaseperiod timetrends woolcontrols(x)
lc_rc "5c trends+wcc wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) esf trends wcc(x)
lc_rc "5c trends+wcc oracle" `=_rc'
lc_base "5c trends+wcc"
mata: lc_tab("e(wdidmainresults)", ., "5c trends+wcc main", 18, 95)
mata: lc_es("5c trends+wcc", 1, ., (-4,-3,0,1,2))
mata: lc_es("5c trends+wcc", 2, ., (-4,-3,0,1,2))
lc_lap "leg 5"

* =====================================================================================================
* Leg 9a. Known truth for the timetrends calls: noise-free outcome with cohort-specific linear trends,
* effects homogeneous inside a cell, 6% of rows missing, pweights
* =====================================================================================================
set seed 20268
lc_panel, units(360) periods(9) onsets(4 6) states(30) tausg(0)
qui drop if runiform()<.06
gen double wt = w*(.5+runiform())
gen double y0tr = ylin0 + .05*(coh==4)*t - .03*(coh==6)*t
egen byte ctag = tag(coh t) if treated
foreach spec in "controls(xt) woolcontrols(x)" "woolcontrols(x, noabsorb)" {
    local tag 9a truth, timetrends `spec'
    lc_eclear
    cap mat drop R_
    cap qui wooldid y0tr coh t ttre [pw=wt], att att_it fe(id) cluster(id) espre(1) espost(3) timetrends `spec'
    lc_rc "`tag' wooldid" `=_rc'
    cap mat R_ = e(wdidmainresults)
    qui sum tau [aw=wt] if treated
    scalar tr_ = r(mean)
    lc_truth "`tag'" R_ "main:att" tr_ `TX'
    qui sum tau if ctag==1
    scalar tr_ = r(mean)
    lc_truth "`tag'" R_ "main:att_it" tr_ `TX'
    forvalues k = 0/2 {
        qui sum tau [aw=wt] if treated & t-ttre==`k'
        scalar tr_ = r(mean)
        lc_truth "`tag'" R_ "ES_att:post`k'" tr_ `TX'
    }
    lc_truth "`tag'" R_ "ES_att:pre1" 0 `TX'
    lc_truth "`tag'" R_ "pretreatment:att" 0 `TX'
}
lc_lap "leg 9a"

* =====================================================================================================
* Legs 6 and 9b. 360 units x 10 periods, onsets 6, 8 and 13, 5% of rows missing. oostreatedcontrols(3)
* keeps the cohort with onset 13 (three periods past the end) as a treated cohort with pre-treatment
* cells only; with esrelativeto(-3) the reference periods are t = 3, 5 and 10.
* =====================================================================================================
set seed 20264
lc_panel, units(360) periods(10) onsets(6 8 13) states(30) tausg(0)
qui drop if runiform()<.05
gen double wt = w*(.5+runiform())
lc_tol A 1e-11 1e-11 1e-11

lc_eclear
cap qui wooldid ylin coh t ttre [pw=wt], `E' fe(id) cluster(id) oostreatedcontrols(3) esfixedbaseperiod esrelativeto(-3) espre(3) espost(4) iteffects
lc_rc "6 oostreatedcontrols wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(coh) fe(id) esf rel(-3) oos(3)
lc_rc "6 oostreatedcontrols oracle" `=_rc'
lc_base "6 oostreatedcontrols"
mata: lc_tab("e(wdidmainresults)", ., "6 oostreatedcontrols main", 22, 95)
mata: lc_es("6 oostreatedcontrols", 1, ., (-4,-2,-1,0,1,2,3))
mata: lc_es("6 oostreatedcontrols", 2, ., (-4,-2,-1,0,1,2,3))
mata: lc_ite("6 oostreatedcontrols", 27, 95)
* the cells, counted from the design itself: 8 treated cells (t >= 6 for the cohort with onset 6, t >= 8
* for the one with onset 8), 19 pre-treatment cells (4 + 6 + 9), none at the reference periods
mata: lc_cells("6 oostreatedcontrols", 8, 19, -3)
lc_lap "leg 6"

* ---- 9b. known truth for the same design on the noise-free outcome
lc_eclear
cap mat drop R_
cap qui wooldid ylin0 coh t ttre [pw=wt], att att_it fe(id) cluster(id) oostreatedcontrols(3) esfixedbaseperiod esrelativeto(-3) espre(3) espost(5)
lc_rc "9b truth, oostreatedcontrols wooldid" `=_rc'
cap mat R_ = e(wdidmainresults)
qui sum tau [aw=wt] if treated
scalar tr_ = r(mean)
lc_truth "9b truth, oostreatedcontrols" R_ "main:att" tr_ `TX'
forvalues k = 0/4 {
    qui sum tau [aw=wt] if treated & t-ttre==`k'
    scalar tr_ = r(mean)
    lc_truth "9b truth, oostreatedcontrols" R_ "ES_att:post`k'" tr_ `TX'
}
foreach nm in pre4 pre2 pre1 {
    lc_truth "9b truth, oostreatedcontrols" R_ "ES_att:`nm'" 0 `TX'
}
lc_truth "9b truth, oostreatedcontrols" R_ "pretreatment:att" 0 `TX'
lc_lap "leg 9b"

* =====================================================================================================
* Legs 8 and 9c. 360 units x 9 periods, 10% of rows missing, pweights, two subgroups, i = cohort-by-subgroup
* =====================================================================================================
set seed 20270
lc_panel, units(360) periods(9) onsets(4 6) states(30) attrit(.1)
gen double wt = w*(.5+runiform())
lc_tol A 1e-11 1e-11 1e-11

lc_eclear
cap qui wooldid ylin cohsg t ttre [pw=wt], `E' fe(id) cluster(id) espre(2) espost(3) subgroups(sg) iteffects
lc_rc "8 unbalanced subgroups wooldid" `=_rc'
cap noi lc_orc ylin [pw=wt], i(cohsg) fe(id) pre(2) sg(sg)
lc_rc "8 unbalanced subgroups oracle" `=_rc'
lc_base "8 unbalanced subgroups"
lc_sgall, tag(8 unbalanced subgroups) sgs(1 2) rows(18) pwrows(8) ite(28)
lc_lap "leg 8"

* ---- 9c. known truth for the same call on the noise-free outcome (subgroup 2's effect is larger by .2)
lc_eclear
foreach m in R_ P_ S1_ S2_ {
    cap mat drop `m'
}
cap qui wooldid ylin0 cohsg t ttre [pw=wt], att att_it fe(id) cluster(id) espre(2) espost(3) subgroups(sg)
lc_rc "9c truth, unbalanced subgroups wooldid" `=_rc'
cap mat R_ = e(wdidmainresults)
cap mat P_ = e(pwsgs)
qui sum tau [aw=wt] if treated
scalar tr_ = r(mean)
lc_truth "9c truth, unbalanced subgroups" R_ "main:att" tr_ `TX'
lc_truth "9c truth, unbalanced subgroups" R_ "pretreatment:att" 0 `TX'
forvalues s = 1/2 {
    cap mat S`s'_ = e(wdidsgresults_`s')
    qui sum tau [aw=wt] if treated & sg==`s'
    scalar tr`s'_ = r(mean)
    lc_truth "9c truth, unbalanced subgroups, subgroup `s'" S`s'_ "main:att" tr`s'_ `TX'
}
local pwrow
cap local pwrows : rowfullnames P_
foreach rn of local pwrows {
    if substr("`rn'", 1, 4)=="att:" local pwrow `rn'
}
lc_truth "9c truth, unbalanced subgroups, contrast 2 minus 1" P_ "`pwrow'" tr2_-tr1_ `TX'
lc_lap "leg 9c"

* ---------------------------------------------------------------------------------------------------
timer off 1
qui timer list 1
local secs = r(t1)
dis as txt "ORACLE_LC worst differences by class (A plain, T timetrends, C leg 4b, X truth; b estimates, s standard errors, p p-values and intervals):"
foreach k in Ab As Ap Tb Ts Tp Cb Cs Cp X {
    cap noi dis as txt "    `k'  " %8.1e LC_w`k'
}
local NMIN 518
local n = LC_n
local f = LC_f
dis "ORACLE_LC comparisons=`n' values=" LC_v " seconds=" %5.0f `secs'
if `n' < `NMIN' {
    dis as error "ORACLE_LC: `n' comparisons made, at least `NMIN' expected"
    local ++f
}
if `f' == 0 dis "ORACLE_LC_ALL_PASS"
else dis as error "ORACLE_LC_FAILS=`f'"
exit, clear

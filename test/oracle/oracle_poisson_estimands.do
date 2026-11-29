* oracle_poisson_estimands.do - the poisson estimands against a hand-built oracle (no wooldid code in it).
*
* What it checks, each leg on the point estimate AND the standard error under -poisson-, in the
* recommended geometry (i = onset cohort, or onset cohort by subgroup / by state; fe(unit); cluster(unit)):
*   L1  pooled rows: att, att_it, att_i, att_itime, their pretreatment rows and the event-study rows of
*       ES_att / ES_att_it, with a pooled reference and with esfixedbaseperiod, on a count outcome; the
*       same two calls on noise-free data against the known effect.
*   L2  subgroups(): the three per-subgroup tables; every pairwise contrast in e(pwsgs) with its SE
*       (which needs the cross-subgroup covariance); e(joint_<est>_allsgssame) and
*       e(joint_pre_<est>_allsgssame) as chi-squared p-values.
*   L3  iteffects: every cell's estimate, SE, nobs and the four weight columns, and the identity that
*       weight-column-weighted means of the cells give att / att_it / att_i / att_itime and the ES rows.
*   L4  rows ppmlhdfe drops (a low-mean count, all-zero units): e(N), e(N_dropped), e(sample), and the
*       table rows with the weights of the RETAINED rows.
*   L5  pweights (time-varying).
*   L6  esfixedbaseperiod with esrelativeto(-2); oostreatedcontrols(2).
*   L7  timetrends against the oracle with explicit cohort-specific linear trend regressors, and on
*       noise-free trending data against the known effect.
*   L8  impvalues rebuilt by hand, i = group(onset cohort, state), cluster(state): one fit, per-cluster
*       weighted mean of the cluster's cell effects, then mean, sd/sqrt(C), t, p and interval on C-1 df.
*
* The oracle (pe_orc): its own sample-formation rule, ONE ppmlhdfe with a dummy per treated
* cohort-by-period cell, the cell coefficients picked by name, aggregation weights written from the help's
* definitions (att: the cell's weight sum; att_it: equal cells; att_i: equal cohorts, cells by weight
* within cohort; att_itime: equal cohorts, equal cells within cohort), SE = sqrt(a'Va), Wald tests by
* matrix algebra. Both sides run at a tight convergence tolerance (regtol(12) / tol(1e-12)).
*
* Designs: 300 to 400 units, 8 or 10 periods, two onset waves plus never-treated (three waves in L6c), 5-6%
* of rows missing.
*
* Run from test/oracle/:  "<stata>" -e do oracle_poisson_estimands.do  -> expect ORACLE_PE_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
set linesize 200
cap set processors 1
do "../../wooldidinstall/wooldid.ado"

* Tolerances (absolute unless said), from the agreement measured with
* both fits converged to 1e-12. Where only rounding separates the two sides the measured figure is near
* 1e-14; 100 times that is still inside what two PPML fits converged to 1e-12 are guaranteed to share, so
* estimates and SEs get a floor of 1e-10 (the tier's linear legs use 1e-9 on 4e-14 measured).
*   TB   estimates                 measured worst 7.6e-15 (L3)                    tolerance 1e-10
*   TS   standard errors           measured worst 3.7e-15 (L5)                    tolerance 1e-10
*   TO   z or t, p, interval       measured worst 1.9e-13 (L8, t), 6.0e-14 (L2)   tolerance 1e-9
*        (the chi-squared p-values of L2 use it too; the F p of the same statistic is >= 1.4e-6 away)
*   TW   weight columns, relative  measured worst 3.2e-16                         tolerance 1e-12
*   timetrends (L7a), where the trend regressors make both fits less well conditioned:
*   TBT  estimates 3.2e-14 -> 1e-10;  TST  SEs 6.2e-11 -> 1e-8;  TOT  z, p, interval 4.0e-10 -> 1e-7
*   TX   noise-free data against the known effect: measured worst 9.4e-16 (L1), 1.3e-15 (L7b) -> 1e-10
local TB 1e-10
local TS 1e-10
local TO 1e-9
local TW 1e-12
local TBT 1e-10
local TST 1e-8
local TOT 1e-7
local TX 1e-10
* the number of comparisons a complete run makes (the run fails below it)
local MINCMP 3487

* ---------------------------------------------------------------------------------------------
* pe_panel: a staggered-adoption panel with a count outcome, a noise-free twin, a subgroup, a dose
* and a weight (the draws for variables this script does not use are kept, so that each seed gives
* the dataset the tolerances were measured on).
*   units() periods() onsets() share() states() attrit() base() as named; effect on the index:
*   tau = tau0 + taugrow*(t - onset) + tauwave*(wave - 1) + tausg*(sg == 2) on treated rows.
* Leaves: id t ttre (missing = never treated) st coh (onset; 99 = never) sg (1/2) cohsg = group(coh sg)
*   d (unit-level, in [.5,2.5]) x w (unit-level, in [.5,2]) treated tau
*   ycnt = poisson(exp(base + .4 a_i + .05 t + tau + frailty))    yexp = exp(base + .4 a_i + .05 t + tau)
* ---------------------------------------------------------------------------------------------
cap program drop pe_panel
program define pe_panel
    syntax [, units(integer 300) periods(integer 8) onsets(numlist) share(real .5) states(integer 30) ///
              tau0(real .3) taugrow(real .05) tauwave(real .1) tausg(real .2) attrit(real 0) base(real 1.5) ]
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
    gen double xt_ = rnormal()
    gen double e_ = rnormal()
    gen byte treated = t >= ttre & ttre < .
    gen double tau = 0
    qui replace tau = `tau0' + `taugrow'*(t - ttre) + `tauwave'*(wave_ - 1) + `tausg'*(sg == 2) if treated
    gen double yexp = exp(`base' + .4*ai_ + .05*t + tau)
    gen double ycnt = rpoisson(yexp * exp(.3*rnormal() - .045))
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ e_ wave_ dv_ xt_
    sort id t
end

mata:
// ---------------------------------------------------------------- comparison helpers
// Every comparison is counted (PE_N). One FAILS (PE_F) when either side is missing or the difference is
// not within the tolerance; no comparison is judged through max(), which ignores missing values.
// cls: 1 estimate, 2 standard error, 3 anything else (absolute difference), 4 a weight (relative, |x-y|/(|y|+1))
void pe_ck(string scalar tag, real scalar got, real scalar want, real scalar tol, real scalar cls)
{
    external real scalar PE_N, PE_F
    external real rowvector PE_MX
    real scalar d
    PE_N = PE_N + 1
    d = (cls==4 ? abs(got - want)/(abs(want) + 1) : abs(got - want))
    if (d < . & d > PE_MX[cls]) PE_MX[cls] = d
    if (got >= . | want >= . | !(d <= tol)) {
        PE_F = PE_F + 1
        printf("FAIL %s: got %21.15g, want %21.15g, |d| %9.2e, tol %9.2e\n", tag, got, want, d, tol)
    }
}
// n comparisons that could not be made at all (a row, a cell or a matrix is not there)
void pe_bad(string scalar msg, real scalar n)
{
    external real scalar PE_N, PE_F
    PE_N = PE_N + n
    PE_F = PE_F + n
    printf("FAIL %s\n", msg)
}
// a "must differ" check: passes only when got is further than mingap from alt (the wrong alternative)
void pe_far(string scalar tag, real scalar got, real scalar alt, real scalar mingap)
{
    external real scalar PE_N, PE_F
    real scalar d
    PE_N = PE_N + 1
    d = abs(got - alt)
    if (got >= . | alt >= . | !(d > mingap)) {
        PE_F = PE_F + 1
        printf("FAIL %s: got %21.15g is within %9.2e of the alternative %21.15g\n", tag, got, mingap, alt)
    }
    else printf("  %s: %9.2e away from the alternative (required > %9.2e)\n", tag, d, mingap)
}
// one line per leg: comparisons, fails and the worst differences seen; then reset the leg's counters
void pe_leg(string scalar name)
{
    external real scalar PE_N, PE_F, PE_N0, PE_F0
    external real rowvector PE_MX
    printf("ORACLE_PE leg %s: comparisons %g, fails %g, max|d| estimate %8.1e, se %8.1e, other %8.1e, weights (relative) %8.1e\n",
        name, PE_N - PE_N0, PE_F - PE_F0, PE_MX[1], PE_MX[2], PE_MX[3], PE_MX[4])
    PE_N0 = PE_N; PE_F0 = PE_F; PE_MX = J(1,4,0)
}
// row number of "equation:name" in a Stata matrix; 0 when the matrix or the row is absent or the row is not unique
real scalar pe_row(string scalar mat, string scalar row)
{
    string matrix rs
    real colvector r
    if (rows(st_matrix(mat))==0) return(0)
    rs = st_matrixrowstripe(mat)
    r = selectindex(subinstr(rs[,1]:+":":+rs[,2], "bn.", "."):==row)
    return(rows(r)==1 ? r[1] : 0)
}
real scalar pe_val(string scalar mat, string scalar row)
{
    real scalar k
    k = pe_row(mat, row)
    return(k==0 ? . : st_matrix(mat)[k,1])
}
// one wooldid row (estimate, se, z, p, lb, ub) against the oracle's (b, se); z, p and the interval are the
// normal-based values of the oracle's b and se. tol = (estimate, se, other); other missing = skip columns 3-6
void pe_rowck(string scalar tag, string scalar mat, string scalar row, real rowvector o, real rowvector tol)
{
    real matrix R
    real scalar k, z, zc
    string scalar lab
    lab = tag + " " + row
    k = pe_row(mat, row)
    if (k==0) {
        pe_bad(lab + ": row not found in " + mat, (tol[3] < . ? 6 : 2))
        return
    }
    R = st_matrix(mat)
    if (cols(R) < 6) {
        pe_bad(lab + ": " + mat + " has fewer than 6 columns", (tol[3] < . ? 6 : 2))
        return
    }
    pe_ck(lab + " estimate", R[k,1], o[1], tol[1], 1)
    pe_ck(lab + " se", R[k,2], o[2], tol[2], 2)
    if (tol[3] < .) {
        z = o[1]/o[2]
        zc = invnormal(.975)
        pe_ck(lab + " z", R[k,3], z, tol[3], 3)
        pe_ck(lab + " p", R[k,4], 2*normal(-abs(z)), tol[3], 3)
        pe_ck(lab + " lb", R[k,5], o[1] - zc*o[2], tol[3], 3)
        pe_ck(lab + " ub", R[k,6], o[1] + zc*o[2], tol[3], 3)
    }
}
real scalar pe_rel(string scalar nm)
{
    if (substr(nm,1,3)=="pre") return(-strtoreal(substr(nm,4,.)))
    return(strtoreal(substr(nm,5,.)))
}

// ---------------------------------------------------------------- the oracle's algebra
// PE_B, PE_V: coefficients and covariance of the K cell dummies of the oracle fit, picked by name
void pe_grab(real scalar K)
{
    external real rowvector PE_B
    external real matrix PE_V
    real rowvector b
    real matrix V
    string matrix cs
    real colvector idx, h
    real scalar k, nom
    b = st_matrix("e(b)"); V = st_matrix("e(V)")
    cs = st_matrixcolstripe("e(b)")
    idx = J(K,1,.)
    nom = 0
    for (k=1;k<=K;k++) {
        h = selectindex(cs[,2]:==(strofreal(k)+".cell_"))
        if (rows(h)==0) {
            h = selectindex(cs[,2]:==(strofreal(k)+"o.cell_"))
            nom++
        }
        idx[k] = h[1]
    }
    PE_B = b[idx']; PE_V = V[idx,idx]
    st_numscalar("orc_nomit", nom)
}
// cell table C, one row per treated cohort-by-period cell:
//   1 cell number, 2 i, 3 relative period, 4 W (sum of the averaging weight), 5 rows, 6 t, 7 onset,
//   8 Wr (sum of the regression weight), 9 subgroup or cluster (when asked for)
// pe_w: the four aggregation weight vectors (rows: att, att_it, att_i, att_itime) over the cells in sel
real matrix pe_w(real matrix C, real colvector sel)
{
    external real rowvector PE_B
    real colvector idx, i, W, Wr, lev, j, c
    real matrix a
    real scalar l
    a = J(4, cols(PE_B), 0)
    idx = selectindex(sel)
    if (rows(idx)==0) return(J(4, cols(PE_B), .))
    c = C[idx,1]; i = C[idx,2]; W = C[idx,4]; Wr = C[idx,8]
    a[1,c] = W'
    a[2,c] = (W:/Wr)'
    lev = uniqrows(i)
    for (l=1;l<=rows(lev);l++) {
        j = selectindex(i:==lev[l])
        a[3,c[j]] = (W[j]/sum(Wr[j]))'/rows(lev)
        a[4,c[j]] = (W[j]:/Wr[j])'/rows(j)/rows(lev)
    }
    a = a:/rowsum(a)
    return(a)
}
// estimate and SE of each row of a
real matrix pe_e(real matrix a)
{
    external real rowvector PE_B
    external real matrix PE_V
    return((a*PE_B', sqrt(diagonal(a*PE_V*a'))))
}
// Wald test of A*beta = 0 on the oracle fit: (W, rank, chi-squared p)
real rowvector pe_wald(real matrix A)
{
    external real rowvector PE_B
    external real matrix PE_V
    real colvector d
    real matrix S
    real scalar W, q
    d = A*PE_B'
    S = A*PE_V*A'
    q = rank(S)
    W = d'*invsym(S)*d
    return((W, q, chi2tail(q, W)))
}

// ---------------------------------------------------------------- table, cells, contrasts, tests
// a results table (main and pretreatment rows of the four estimands, ES_att / ES_att_it rows named in
// esnames) over the cells in sel. The table must have exactly these rows.
void pe_tab(string scalar tag, string scalar mat, real colvector sel, string scalar esnames, real rowvector tol)
{
    external real matrix PE_C
    string rowvector nm, es
    real matrix E
    real scalar k, j
    nm = ("att","att_it","att_i","att_itime")
    es = tokens(esnames)
    pe_ck(tag + " number of rows of " + mat, rows(st_matrix(mat)), 8 + 2*cols(es), 0, 3)
    E = pe_e(pe_w(PE_C, sel :& PE_C[,3]:>=0))
    for (k=1;k<=4;k++) pe_rowck(tag, mat, "main:"+nm[k], E[k,], tol)
    E = pe_e(pe_w(PE_C, sel :& PE_C[,3]:<0))
    for (k=1;k<=4;k++) pe_rowck(tag, mat, "pretreatment:"+nm[k], E[k,], tol)
    for (j=1;j<=cols(es);j++) {
        E = pe_e(pe_w(PE_C, sel :& PE_C[,3]:==pe_rel(es[j])))
        pe_rowck(tag, mat, "ES_att:"+es[j], E[1,], tol)
        pe_rowck(tag, mat, "ES_att_it:"+es[j], E[2,], tol)
    }
}
// e(iteffects) against the oracle's cells. Columns: 1 i, 2 onset, 3 caltime, 4 relyr, 5 estimate, 6 se, 7 p,
// 8 lb, 9 ub, 10 inwindow, 11 nobs, 12 w_att, 13 w_att_it, 14 w_att_i, 15 w_att_itime. Every oracle cell must be
// there exactly once and there must be no other row. tol = (estimate, se, weight (relative))
void pe_ite(string scalar tag, string scalar gname, real rowvector tol)
{
    external real matrix PE_C, PE_V
    external real rowvector PE_B
    real matrix G
    real scalar k, r, c
    real colvector h, j
    string scalar lab
    G = st_matrix(gname)
    pe_ck(tag + " rows of " + gname, rows(G), rows(PE_C), 0, 3)
    pe_ck(tag + " columns of " + gname, cols(G), 15, 0, 3)
    if (rows(G)==0 | cols(G)!=15) return
    for (k=1;k<=rows(PE_C);k++) {
        lab = tag + " cell i=" + strofreal(PE_C[k,2]) + " t=" + strofreal(PE_C[k,6])
        h = selectindex(G[,1]:==PE_C[k,2] :& G[,3]:==PE_C[k,6])
        if (rows(h)!=1) {
            pe_bad(lab + ": not exactly once in " + gname, 9)
            continue
        }
        r = h[1]
        c = PE_C[k,1]
        j = selectindex(PE_C[,2]:==PE_C[k,2] :& (PE_C[,3]:>=0):==(PE_C[k,3]>=0))
        pe_ck(lab + " estimate", G[r,5], PE_B[c], tol[1], 1)
        pe_ck(lab + " se", G[r,6], sqrt(PE_V[c,c]), tol[2], 2)
        pe_ck(lab + " nobs", G[r,11], PE_C[k,5], 0, 3)
        pe_ck(lab + " relyr", G[r,4], PE_C[k,3], 0, 3)
        pe_ck(lab + " onset", G[r,2], PE_C[k,7], 0, 3)
        pe_ck(lab + " w_att", G[r,12], PE_C[k,4], tol[3], 4)
        pe_ck(lab + " w_att_it", G[r,13], PE_C[k,4]/PE_C[k,8], tol[3], 4)
        pe_ck(lab + " w_att_i", G[r,14], PE_C[k,4]/sum(PE_C[j,8]), tol[3], 4)
        pe_ck(lab + " w_att_itime", G[r,15], PE_C[k,4]/PE_C[k,8]/rows(j), tol[3], 4)
    }
}
// the identity: the mean of e(iteffects)' estimates weighted by a weight column, over relyr >= 0 (< 0), is the
// main (pretreatment) row of that estimand; at one relative period, w_att gives ES_att and w_att_it ES_att_it
void pe_iteagg(string scalar tag, string scalar gname, string scalar mat, string scalar esnames, real scalar tol)
{
    real matrix G
    string rowvector nm, es
    real scalar k, j
    real colvector s
    G = st_matrix(gname)
    if (rows(G)==0 | cols(G)!=15) {
        pe_bad(tag + " identity: " + gname + " absent or not 15 columns", 8)
        return
    }
    nm = ("att","att_it","att_i","att_itime")
    es = tokens(esnames)
    for (k=1;k<=4;k++) {
        s = selectindex(G[,4]:>=0)
        pe_ck(tag + " identity main:" + nm[k], sum(G[s,11+k]:*G[s,5])/sum(G[s,11+k]), pe_val(mat, "main:"+nm[k]), tol, 3)
        s = selectindex(G[,4]:<0)
        pe_ck(tag + " identity pretreatment:" + nm[k], sum(G[s,11+k]:*G[s,5])/sum(G[s,11+k]), pe_val(mat, "pretreatment:"+nm[k]), tol, 3)
    }
    for (j=1;j<=cols(es);j++) {
        s = selectindex(G[,4]:==pe_rel(es[j]))
        pe_ck(tag + " identity ES_att:" + es[j], sum(G[s,12]:*G[s,5])/sum(G[s,12]), pe_val(mat, "ES_att:"+es[j]), tol, 3)
        pe_ck(tag + " identity ES_att_it:" + es[j], sum(G[s,13]:*G[s,5])/sum(G[s,13]), pe_val(mat, "ES_att_it:"+es[j]), tol, 3)
    }
}
// e(pwsgs): the row "<est>:<a>vs<b>.<sgvar>" (and "pre_<est>:...") is subgroup a minus subgroup b; its SE comes
// from the ONE fit, so it carries the covariance between the two subgroups' cells. For the att contrast the SE
// without that covariance is shown to be a different number (mingap).
void pe_pw(string scalar tag, string scalar mat, string scalar sgvar, real matrix pairs, real rowvector tol, real scalar mingap)
{
    external real matrix PE_C, PE_V
    string rowvector nm
    real scalar k, j, s, se0, r
    real colvector side
    real matrix a1, a2
    string scalar lab, pfx
    nm = ("att","att_it","att_i","att_itime")
    pe_ck(tag + " number of rows of " + mat, rows(st_matrix(mat)), 8*rows(pairs), 0, 3)
    for (j=1;j<=rows(pairs);j++) {
        lab = strofreal(pairs[j,1]) + "vs" + strofreal(pairs[j,2]) + "." + sgvar
        for (s=1;s<=2;s++) {
            side = (s==1 ? PE_C[,3]:>=0 : PE_C[,3]:<0)
            pfx = (s==1 ? "" : "pre_")
            a1 = pe_w(PE_C, side :& PE_C[,9]:==pairs[j,1])
            a2 = pe_w(PE_C, side :& PE_C[,9]:==pairs[j,2])
            for (k=1;k<=4;k++) pe_rowck(tag, mat, pfx+nm[k]+":"+lab, pe_e(a1[k,] - a2[k,]), tol)
            if (s==1) {
                se0 = sqrt(a1[1,]*PE_V*a1[1,]' + a2[1,]*PE_V*a2[1,]')
                r = pe_row(mat, "att:"+lab)
                pe_far(tag + " att:" + lab + " se against the se without the cross-subgroup covariance", (r==0 ? . : st_matrix(mat)[r,2]), se0, mingap)
            }
        }
    }
}
// equality of an estimand across the subgroups in lev: Wald chi-squared(L-1) of {level l - level 1}. The stored
// p-values are read from the Stata scalars j_<est> (post) and jp_<est> (pre).
void pe_eq(string scalar tag, real rowvector lev, real scalar tol)
{
    external real matrix PE_C
    external real rowvector PE_B
    string rowvector nm
    real scalar k, l, s
    real colvector side
    real matrix A
    real rowvector w
    string scalar pfx
    nm = ("att","att_it","att_i","att_itime")
    for (k=1;k<=4;k++) {
        for (s=1;s<=2;s++) {
            side = (s==1 ? PE_C[,3]:>=0 : PE_C[,3]:<0)
            pfx = (s==1 ? "j_" : "jp_")
            A = J(0, cols(PE_B), 0)
            for (l=2;l<=cols(lev);l++) A = A \ (pe_w(PE_C, side :& PE_C[,9]:==lev[l])[k,] - pe_w(PE_C, side :& PE_C[,9]:==lev[1])[k,])
            w = pe_wald(A)
            pe_ck(tag + " " + pfx + nm[k] + " rank", w[2], cols(lev)-1, 0, 3)
            pe_ck(tag + " " + pfx + nm[k] + " chi2 p", st_numscalar(pfx+nm[k]), w[3], tol, 3)
        }
    }
}
// Ibragimov-Mueller by hand from the ONE oracle fit (cluster id in column 9 of the cell table): the estimand's
// weighted mean of each cluster's own cell coefficients, then mean, sd/sqrt(C), t, p and interval on C-1 df
real rowvector pe_im(real colvector sel, real scalar k)
{
    external real matrix PE_C
    external real rowvector PE_B
    real colvector cl, est
    real scalar c, C, m, se, t
    if (sum(sel)==0) return(J(1,7,.))
    cl = uniqrows(select(PE_C[,9], sel))
    C = rows(cl)
    est = J(C,1,.)
    for (c=1;c<=C;c++) est[c] = pe_w(PE_C, sel :& PE_C[,9]:==cl[c])[k,]*PE_B'
    m = mean(est); se = sqrt(variance(est)/C); t = m/se
    return((m, se, t, 2*ttail(C-1, abs(t)), m - invttail(C-1,.025)*se, m + invttail(C-1,.025)*se, C))
}
void pe_imrow(string scalar tag, string scalar mat, string scalar row, real rowvector o, real rowvector tol)
{
    external real scalar PE_DFMIN, PE_DFMAX
    real matrix R
    real scalar k
    string scalar lab
    lab = tag + " " + row
    k = pe_row(mat, row)
    if (k==0) {
        pe_bad(lab + ": row not found in " + mat, 6)
        return
    }
    R = st_matrix(mat)
    if (cols(R) < 6) {
        pe_bad(lab + ": " + mat + " has fewer than 6 columns", 6)
        return
    }
    pe_ck(lab + " estimate", R[k,1], o[1], tol[1], 1)
    pe_ck(lab + " se", R[k,2], o[2], tol[2], 2)
    pe_ck(lab + " t", R[k,3], o[3], tol[3], 3)
    pe_ck(lab + " p (t on C-1 df)", R[k,4], o[4], tol[3], 3)
    pe_ck(lab + " lb", R[k,5], o[5], tol[3], 3)
    pe_ck(lab + " ub", R[k,6], o[6], tol[3], 3)
    if (o[7] < .) {
        PE_DFMIN = min((PE_DFMIN, o[7]-1))
        PE_DFMAX = (PE_DFMAX >= . ? o[7]-1 : max((PE_DFMAX, o[7]-1)))
    }
}
void pe_imtab(string scalar tag, string scalar mat, string scalar esnames, real rowvector tol)
{
    external real matrix PE_C
    external real scalar PE_DFMIN, PE_DFMAX
    string rowvector nm, es
    real scalar k, j
    nm = ("att","att_it","att_i","att_itime")
    es = tokens(esnames)
    PE_DFMIN = .; PE_DFMAX = .
    pe_ck(tag + " number of rows of " + mat, rows(st_matrix(mat)), 8 + 2*cols(es), 0, 3)
    for (k=1;k<=4;k++) {
        pe_imrow(tag, mat, "main:"+nm[k], pe_im(PE_C[,3]:>=0, k), tol)
        pe_imrow(tag, mat, "pretreatment:"+nm[k], pe_im(PE_C[,3]:<0, k), tol)
    }
    for (j=1;j<=cols(es);j++) {
        pe_imrow(tag, mat, "ES_att:"+es[j], pe_im(PE_C[,3]:==pe_rel(es[j]), 1), tol)
        pe_imrow(tag, mat, "ES_att_it:"+es[j], pe_im(PE_C[,3]:==pe_rel(es[j]), 2), tol)
    }
    st_numscalar("pe_dfmin", PE_DFMIN)
    st_numscalar("pe_dfmax", PE_DFMAX)
}
// a results table on noise-free data against the known effect: main rows = the four means of tau left in the
// Stata scalars tr_att tr_it tr_i tr_itime, pretreatment and pre-period rows = 0, ES_att / ES_att_it post rows =
// tr_es<k> / tr_esit<k>
void pe_truthtab(string scalar tag, string scalar mat, string scalar esnames, real scalar tol)
{
    string rowvector nm, sc, es
    real scalar k, j, r
    nm = ("att","att_it","att_i","att_itime")
    sc = ("tr_att","tr_it","tr_i","tr_itime")
    es = tokens(esnames)
    pe_ck(tag + " number of rows of " + mat, rows(st_matrix(mat)), 8 + 2*cols(es), 0, 3)
    for (k=1;k<=4;k++) {
        pe_ck(tag + " main:" + nm[k] + " against the truth", pe_val(mat, "main:"+nm[k]), st_numscalar(sc[k]), tol, 1)
        pe_ck(tag + " pretreatment:" + nm[k] + " against 0", pe_val(mat, "pretreatment:"+nm[k]), 0, tol, 1)
    }
    for (j=1;j<=cols(es);j++) {
        r = pe_rel(es[j])
        pe_ck(tag + " ES_att:" + es[j] + " against the truth", pe_val(mat, "ES_att:"+es[j]), (r<0 ? 0 : st_numscalar("tr_es"+strofreal(r))), tol, 1)
        pe_ck(tag + " ES_att_it:" + es[j] + " against the truth", pe_val(mat, "ES_att_it:"+es[j]), (r<0 ? 0 : st_numscalar("tr_esit"+strofreal(r))), tol, 1)
    }
}
end
mata: PE_N = 0
mata: PE_F = 0
mata: PE_N0 = 0
mata: PE_F0 = 0
mata: PE_MX = J(1,4,0)
mata: PE_DFMIN = .
mata: PE_DFMAX = .

* ---------------------------------------------------------------------------------------------
* pe_orc y ivar [pw] [if], fe() pre() | esf rel() ; xtrends minref() cl() oos() sg() ws()
*   Sample rule: onset g = ttre, treated only if g <= last period + oos(); a cohort
*   observed only from its onset on is dropped; under esf a cohort without its reference period is
*   dropped; periods without an untreated row are dropped.
*   Cells: pooled reference - periods from g - pre() on, except the cohort's first minref() observed
*   pre-periods, which stay in the reference; esf - every period except g + rel() (and g + rel() - 1
*   under xtrends, where two reference periods are needed).
*   Fit: ppmlhdfe y ib0.cell [i.ivar#c.t under xtrends] [pw], absorb(ivar t fe()) vce(cluster cl()).
*   Leaves Mata PE_B PE_V (cell coefficients), PE_C (cell table on the rows ppmlhdfe RETAINED), PE_CA
*   (the same on all rows), and scalars orc_N0 orc_N orc_Nclus orc_trdrop orc_nomit; with ws(flag)
*   orc_smis = rows where flag differs from "retained by the oracle fit".
* ---------------------------------------------------------------------------------------------
cap program drop pe_orc
program define pe_orc
    syntax varlist(min=2 max=2) [pw] [if] [, fe(string) esf rel(integer -1) pre(integer 0) XTrends ///
        cl(varname) oos(integer 0) sg(varname) minref(integer 1) ws(varname)]
    gettoken y ivar : varlist
    local ivar = trim("`ivar'")
    marksample touse, novarlist
    if "`cl'"=="" local cl id
    preserve
    qui keep if `touse'
    if "`ws'"!="" {
        qui count if `ws'
        local nws = r(N)
    }
    tempvar wv mv first hasref nun tper nper rk
    if "`weight'"!="" gen double `wv' `exp'
    else gen double `wv' = 1
    gen double `mv' = `wv'
    qui drop if missing(`y', `ivar', t, `wv', `mv') | `wv'==0
    scalar orc_N0 = _N
    qui sum t
    local tmax = r(max)
    gen double g_ = cond(ttre <= `tmax'+`oos', ttre, .)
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
    gen double rel_ = t - g_
    if "`esf'"!="" gen byte incell_ = g_<. & rel_!=`rel'
    else {
        qui bys `ivar' t: gen byte `tper' = _n==1 & g_<. & t<g_
        qui bys `ivar' (t): gen long `nper' = sum(`tper')
        qui bys `ivar' t: egen long `rk' = max(`nper')
        gen byte incell_ = g_<. & t>=g_-`pre' & (t>=g_ | `rk'>`minref')
    }
    if "`xtrends'"!="" & "`esf'"!="" qui replace incell_ = 0 if rel_==`rel'-1
    qui egen long cell_ = group(`ivar' t) if incell_
    qui replace cell_ = 0 if !incell_
    qui sum cell_
    local K = r(max)
    local xt
    if "`xtrends'"!="" local xt i.`ivar'#c.t
    qui ppmlhdfe `y' ib0.cell_ `xt' [`weight' `exp'], absorb(`ivar' t `fe') vce(cluster `cl') tol(1e-12)
    scalar orc_N = e(N)
    scalar orc_Nclus = e(N_clust)
    gen byte ret_ = e(sample)
    qui count if incell_ & !ret_
    scalar orc_trdrop = r(N)
    if "`ws'"!="" {
        qui count if ret_
        local nr = r(N)
        qui count if ret_ & `ws'
        scalar orc_smis = (`nws' - r(N)) + (`nr' - r(N))
    }
    mata: pe_grab(`K')
    qui keep if incell_
    gen byte one_ = 1
    gen double Wm_ = `mv'*ret_
    gen double Wrr_ = `wv'*ret_
    collapse (sum) W_=Wm_ Wr_=Wrr_ n_=ret_ WA_=`mv' WrA_=`wv' nA_=one_ (first) rel_ g_ `sg', by(cell_ `ivar' t)
    sort cell_
    mata: PE_CA = st_data(., "cell_ `ivar' rel_ WA_ nA_ t g_ WrA_ `sg'")
    qui drop if n_==0
    mata: PE_C = st_data(., "cell_ `ivar' rel_ W_ n_ t g_ Wr_ `sg'")
    restore
    dis as txt "  oracle: rows " orc_N0 ", N " orc_N ", clusters " orc_Nclus ", cells `K', treated rows not retained " orc_trdrop
    * an omitted cell dummy would enter the aggregation as a zero: never acceptable
    mata: pe_ck("oracle fit: omitted cell dummies", st_numscalar("orc_nomit"), 0, 0, 3)
    mata: pe_ck("oracle fit: cells in the table", rows(PE_C), `K', 0, 3)
end

* pe_clr: nothing of the previous call may survive into the next comparison
cap program drop pe_clr
program define pe_clr
    foreach m in R R1 R2 R3 PW G {
        cap mat drop `m'
    }
    foreach s in wN wNd wNc wdf wdfmin wdfmax j_att j_att_it j_att_i j_att_itime jp_att jp_att_it jp_att_i jp_att_itime {
        cap scalar drop `s'
    }
    mata: PE_B = J(1,0,.)
    mata: PE_V = J(0,0,.)
    mata: PE_C = J(0,9,.)
    mata: PE_CA = J(0,9,.)
end

* pe_truth ivar: the known effect on noise-free data, from tau on the treated rows. Leaves scalars
*   tr_att (mean over rows), tr_it (mean over i-by-t cells), tr_i (mean over i of the i's row mean),
*   tr_itime (mean over i of the mean over its cells), tr_es<k> / tr_esit<k> (rows / cells at exposure k = 0..2)
cap program drop pe_truth
program define pe_truth
    args ivar
    preserve
    qui keep if treated
    qui sum tau
    scalar tr_att = r(mean)
    forvalues k = 0/2 {
        qui sum tau if t-ttre==`k'
        scalar tr_es`k' = r(mean)
    }
    collapse (mean) tau (count) n=tau (first) ttre, by(`ivar' t)
    qui sum tau
    scalar tr_it = r(mean)
    forvalues k = 0/2 {
        qui sum tau if t-ttre==`k'
        scalar tr_esit`k' = r(mean)
    }
    gen double tn = tau*n
    collapse (sum) tn n (mean) tim=tau, by(`ivar')
    gen double tiw = tn/n
    qui sum tiw
    scalar tr_i = r(mean)
    qui sum tim
    scalar tr_itime = r(mean)
    restore
end

timer clear
timer on 1
local opts att att_it att_i att_itime fe(id) cluster(id) poisson regtol(12)
local es5 pre2 pre1 post0 post1 post2

* ---- L1. pooled rows, i = onset cohort: pooled reference and esfixedbaseperiod; then noise-free
timer on 11
set seed 9101
pe_panel, units(300) periods(8) attrit(.05)
local N0 = _N
pe_clr
qui wooldid ycnt coh t ttre, `opts' esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
pe_orc ycnt coh, fe(id) pre(2)
mata: pe_ck("L1a N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L1a pooled reference", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
pe_clr
qui wooldid ycnt coh t ttre, `opts' esfixedbaseperiod esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
pe_orc ycnt coh, fe(id) esf
mata: pe_ck("L1b N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L1b esfixedbaseperiod", "R", J(rows(PE_C),1,1), "pre3 pre2 post0 post1 post2", (`TB', `TS', `TO'))
mata: pe_leg("L1ab pooled rows, count outcome")
* noise-free: i = cohort by subgroup (the effect is constant within its cells); PPML fits yexp exactly
pe_truth cohsg
pe_clr
qui wooldid yexp cohsg t ttre, `opts' esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
mata: pe_ck("L1c N (no row dropped)", st_numscalar("wN"), `N0', 0, 3)
mata: pe_truthtab("L1c noise-free, pooled reference", "R", "`es5'", `TX')
pe_clr
qui wooldid yexp cohsg t ttre, `opts' esfixedbaseperiod esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
mata: pe_ck("L1d N (no row dropped)", st_numscalar("wN"), `N0', 0, 3)
mata: pe_truthtab("L1d noise-free, esfixedbaseperiod", "R", "pre3 pre2 post0 post1 post2", `TX')
timer off 11
mata: pe_leg("L1cd pooled rows, noise-free")

* ---- L2. subgroups(): three subgroups, i = group(cohort, subgroup)
timer on 12
set seed 9102
pe_panel, units(360) periods(8) attrit(.05)
gen byte sg3 = 1 + mod(id,3)
egen long cohsg3 = group(coh sg3), missing
pe_clr
qui wooldid ycnt cohsg3 t ttre, `opts' esprelength(2) espostlength(3) subgroups(sg3)
mat R = e(wdidmainresults)
mat PW = e(pwsgs)
scalar wN = e(N)
forvalues s = 1/3 {
    mat R`s' = e(wdidsgresults_`s')
}
foreach k in att att_it att_i att_itime {
    scalar j_`k' = e(joint_`k'_allsgssame)
    scalar jp_`k' = e(joint_pre_`k'_allsgssame)
}
pe_orc ycnt cohsg3, fe(id) pre(2) sg(sg3)
mata: pe_ck("L2 N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L2 full sample", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
forvalues s = 1/3 {
    mata: pe_tab("L2 subgroup `s'", "R`s'", PE_C[,9]:==`s', "`es5'", (`TB', `TS', `TO'))
}
mata: pe_pw("L2 pwsgs", "PW", "sg3", (2,1\3,1\3,2), (`TB', `TS', `TO'), 1e-6)
* chi-squared p-values (the F(2, clusters-1) p of the same Wald statistic is 1e-6 to 8e-4 away)
mata: pe_eq("L2 allsgssame", (1,2,3), `TO')
timer off 12
mata: pe_leg("L2 subgroups")

* ---- L3. iteffects, i = group(cohort, state): 16 treated cohorts
timer on 13
set seed 9103
pe_panel, units(400) periods(8) attrit(.06) states(8)
egen long cst = group(coh st), missing
pe_clr
qui wooldid ycnt cst t ttre, `opts' esprelength(2) espostlength(3) iteffects
mat R = e(wdidmainresults)
mat G = e(iteffects)
scalar wN = e(N)
pe_orc ycnt cst, fe(id) pre(2)
mata: pe_ck("L3 N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L3", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
mata: pe_ite("L3", "G", (`TB', `TS', `TW'))
mata: pe_iteagg("L3", "G", "R", "`es5'", `TB')
timer off 13
mata: pe_leg("L3 iteffects")

* ---- L4. rows ppmlhdfe drops: a low-mean count, units that are zero throughout
timer on 14
set seed 9201
pe_panel, units(400) periods(8) attrit(.05) base(-1.4)
bys id: egen double toty_ = total(ycnt)
qui count if toty_==0
local nzero = r(N)
sort id t
pe_clr
qui wooldid ycnt coh t ttre, `opts' esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
scalar wNd = e(N_dropped)
scalar wNc = e(Nclus)
gen byte ws = e(sample)
pe_orc ycnt coh, fe(id) pre(2) ws(ws)
mata: pe_far("L4 the design has all-zero units", `nzero', 0, 100)
mata: pe_far("L4 treated rows are among the rows dropped", st_numscalar("orc_trdrop"), 0, 10)
mata: pe_ck("L4 e(N) = ppmlhdfe's N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_ck("L4 e(N_dropped) = rows - ppmlhdfe's N", st_numscalar("wNd"), st_numscalar("orc_N0") - st_numscalar("orc_N"), 0, 3)
mata: pe_ck("L4 e(N_dropped) = rows of the all-zero units", st_numscalar("wNd"), `nzero', 0, 3)
mata: pe_ck("L4 e(Nclus) = ppmlhdfe's clusters", st_numscalar("wNc"), st_numscalar("orc_Nclus"), 0, 3)
mata: pe_ck("L4 rows where e(sample) differs from ppmlhdfe's", st_numscalar("orc_smis"), 0, 0, 3)
mata: pe_tab("L4 retained-row weights", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
* the estimands weight the retained rows: with the weights of all rows the att would be another number
mata: pe_far("L4 main:att against the oracle with all-row weights", pe_val("R", "main:att"), (pe_w(PE_CA, PE_CA[,3]:>=0)[1,]*PE_B'), 1e-4)
timer off 14
mata: pe_leg("L4 dropped rows")

* ---- L5. time-varying pweights, i = group(cohort, state)
timer on 15
set seed 9301
pe_panel, units(400) periods(8) attrit(.06) states(8)
egen long cst = group(coh st), missing
gen double wt = w*(1 + .08*t)
* a: time-varying pweights (the regression and the averages are weighted)
pe_clr
qui wooldid ycnt cst t ttre [pw=wt], `opts' esprelength(2) espostlength(3) iteffects
mat R = e(wdidmainresults)
mat G = e(iteffects)
scalar wN = e(N)
pe_orc ycnt cst [pw=wt], fe(id) pre(2)
mata: pe_ck("L5a N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L5a pweights", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
mata: pe_ite("L5a pweights", "G", (`TB', `TS', `TW'))
mata: pe_iteagg("L5a pweights", "G", "R", "`es5'", `TB')
timer off 15
mata: pe_leg("L5 weights")

* ---- L6. esrelativeto(-2), oostreatedcontrols(2); i = group(cohort, subgroup)
timer on 16
set seed 9401
pe_panel, units(400) periods(10) onsets(5 7) attrit(.05)
* b: esfixedbaseperiod esrelativeto(-2): the reference is two periods before onset; pre1 is a row
pe_clr
qui wooldid ycnt cohsg t ttre, `opts' esfixedbaseperiod esrelativeto(-2) esprelength(3) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
pe_orc ycnt cohsg, fe(id) esf rel(-2)
mata: pe_ck("L6b N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L6b esrelativeto(-2)", "R", J(rows(PE_C),1,1), "pre4 pre3 pre1 post0 post1 post2", (`TB', `TS', `TO'))
* c: oostreatedcontrols(2): a wave whose onset (10) lies beyond the last period (8) gets pre-period cells
set seed 9402
pe_panel, units(400) periods(8) onsets(4 6 10) share(.6) attrit(.05)
pe_clr
qui wooldid ycnt cohsg t ttre, `opts' oostreatedcontrols(2) esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
pe_orc ycnt cohsg, fe(id) oos(2) pre(2)
mata: pe_ck("L6c N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_ck("L6c cells of the out-of-sample wave (2 subgroups x 1 period)", sum(PE_C[,7]:==10), 2, 0, 3)
mata: pe_tab("L6c oostreatedcontrols(2)", "R", J(rows(PE_C),1,1), "`es5'", (`TB', `TS', `TO'))
timer off 16
mata: pe_leg("L6 esrelativeto, oostreatedcontrols")

* ---- L7. timetrends: explicit cohort-specific linear trends in the oracle; then noise-free trending data
timer on 17
set seed 9501
pe_panel, units(400) periods(10) onsets(5 7) attrit(.05)
local N0 = _N
pe_clr
qui wooldid ycnt cohsg t ttre, `opts' timetrends esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
pe_orc ycnt cohsg, fe(id) xtrends pre(2) minref(2)
mata: pe_ck("L7a N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_tab("L7a timetrends", "R", J(rows(PE_C),1,1), "`es5'", (`TBT', `TST', `TOT'))
mata: pe_leg("L7a timetrends, count outcome")
* noise-free outcome with a different exponential trend in every cohort: timetrends must return the effect
gen double ytr = yexp*exp(.02*cohsg*t)
pe_truth cohsg
pe_clr
qui wooldid ytr cohsg t ttre, `opts' timetrends esprelength(2) espostlength(3)
mat R = e(wdidmainresults)
scalar wN = e(N)
mata: pe_ck("L7b N (no row dropped)", st_numscalar("wN"), `N0', 0, 3)
mata: pe_truthtab("L7b noise-free, timetrends", "R", "`es5'", `TX')
timer off 17
mata: pe_leg("L7b timetrends, noise-free")

* ---- L8. impvalues by hand: i = group(cohort, state), cluster(state); the clusters behind a row differ
* (states 1-3 have the later wave only, state 4 is never treated)
timer on 18
set seed 9603
pe_panel, units(300) periods(8) states(12) attrit(.05) base(3)
qui replace ttre = 6 if ttre < . & st <= 3
qui replace ttre = . if st == 4
qui replace coh = cond(ttre < ., ttre, 99)
qui replace treated = t >= ttre & ttre < .
egen long cst = group(coh st), missing
pe_clr
qui wooldid ycnt cst t ttre, att att_it att_i att_itime fe(id) cluster(st) impvalues poisson regtol(12) esprelength(2) espostlength(5)
mat R = e(wdidmainresults)
scalar wN = e(N)
scalar wdf = e(df_r)
scalar wdfmin = e(imdf_min)
scalar wdfmax = e(imdf_max)
pe_orc ycnt cst, fe(id) pre(2) sg(st) cl(st)
mata: pe_ck("L8 N", st_numscalar("wN"), st_numscalar("orc_N"), 0, 3)
mata: pe_imtab("L8 impvalues", "R", "pre2 pre1 post0 post1 post2 post3 post4", (`TB', `TS', `TO'))
mata: pe_ck("L8 e(df_r) = smallest C-1 over the rows", st_numscalar("wdf"), st_numscalar("pe_dfmin"), 0, 3)
mata: pe_ck("L8 e(imdf_min)", st_numscalar("wdfmin"), st_numscalar("pe_dfmin"), 0, 3)
mata: pe_ck("L8 e(imdf_max)", st_numscalar("wdfmax"), st_numscalar("pe_dfmax"), 0, 3)
mata: pe_far("L8 the rows do not all have the same number of clusters", st_numscalar("pe_dfmax"), st_numscalar("pe_dfmin"), .5)
timer off 18
mata: pe_leg("L8 impvalues")

timer off 1
qui timer list
dis "ORACLE_PE seconds=" %5.0f r(t1) "  by leg: " %4.0f r(t11) %4.0f r(t12) %4.0f r(t13) %4.0f r(t14) %4.0f r(t15) %4.0f r(t16) %4.0f r(t17) %4.0f r(t18)
mata: st_local("fails", strofreal(PE_F))
mata: st_local("ncmp", strofreal(PE_N))
dis "ORACLE_PE comparisons=`ncmp'"
if `ncmp' < `MINCMP' {
    dis as error "ORACLE_PE made `ncmp' comparisons, fewer than the `MINCMP' expected"
    local fails = `fails' + 1
}
if `fails' == 0 dis "ORACLE_PE_ALL_PASS"
else dis as error "ORACLE_PE_FAILS=`fails'"
exit, clear

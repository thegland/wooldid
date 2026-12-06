* oracle_poisson_tests.do - the ANALYTIC event-study tests and diagnostics under -poisson- against a
* hand-built oracle (no wooldid code in it).
*
* What it checks, in the recommended geometry (i = onset cohort, or onset cohort by subgroup; fe(unit);
* cluster(unit)), every number recomputed from ONE independent ppmlhdfe fit with a dummy per treated
* cohort-by-period cell (its coefficient vector and its cluster covariance):
*   A1  esfixedbaseperiod espre(4) espost(3): e(b_es_att), the full e(V_es_att), e(numpre_att), the
*       horizon layout; the main:att, pretreatment:att and ES_att rows with z, normal p-value and
*       invnormal interval; e(df_r) missing; e(N), e(N_clust).
*       simultaneousbands: the table's nine columns (lb<L>_sb ub<L>_sb before relyr); the critical value implied by e(esband_att) at each horizon equals
*       e(esband_crit_att), the band is symmetric about the coefficient, and e(esband_crit_att) lies
*       within its simulation tolerance of the script's own sup-|z| simulation on the oracle correlation.
*       pretrendtest(50 80): GLS slope, its se and normal interval, the Wald statistic and its p-value,
*       mdt_joint (noncentral chi-squared), the unconditional bias e(roth_ubias_att) = mdt_joint x
*       (hbar - reference), bias_joint given the joint pre-test passes (closed form), e(roth_hbar_att).
*   A3  level(90) and level(99): every interval of the table, the band and the slope interval rebuilt at
*       the level; the minimum detectable trends stay at the 5% level.
*   B   pooled reference (no esfixedbaseperiod), espre(3) espost(3): vector, covariance, rows, band.
*   C   esfixedbaseperiod esrelativeto(-3) espre(5) espost(3): vector (reference omitted in the middle),
*       covariance, rows; the pretrendtest block on x = relative period + 3, where (hbar - reference)
*       and (hbar + 1) differ.
*   D   subgroups(): full-sample and per-subgroup event-study vectors, covariances and tables;
*       e(joint_att_allsgssame), e(joint_pre_att_allsgssame) and the e(pwsgs) rows as chi-squared(1) /
*       normal tests on the difference of the pooled rows.
*
* The oracle (pt_orc): ppmlhdfe y ib0.cell, absorb(i period unit) vce(cluster unit), a cell = one treated
* cohort-by-period combination (every relative period but the reference under esfixedbaseperiod; relative
* period >= -espre and not the first period under the pooled reference). A row of the table is the mean of
* the cell coefficients weighted by the cells' row counts, with variance a'Va; every test is matrix algebra
* on those, written from the help's description. The expected horizon layout of each call is hard-coded,
* not read from wooldid. Both sides run at a tight convergence tolerance (regtol(12) / tol(1e-12)).
*
* Designs: 300 units (400 in D), 10 periods, onset waves at 5 and 7 plus never-treated, 8% (5% in D) of
* rows missing, a count outcome.
*
* Not here: mdt_indiv / bias_indiv (wooldid's own integrator; no exact hand value), bootstrap and randomization
* inference (other scripts), the honestdid and pretrends package comparisons, the null-size simulation.
*
* Run from test/oracle/:  "<stata>" -e do oracle_poisson_tests.do  -> expect ORACLE_PT_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
set linesize 200
set level 95
cap set processors 1
do "../../wooldidinstall/wooldid.ado"

* Tolerances, from the measured agreement (1114 comparisons):
*   TB  estimates (absolute)                                        measured worst 4.4e-16  tolerance 1e-10
*   TV  covariances, se, Wald statistics (relative)                 measured worst 5.7e-15  tolerance 1e-10
*   TZ  z, interval endpoints, pretrendtest (absolute)              measured worst 7.1e-15  tolerance 1e-9
*   TP  p-values (RELATIVE: several are 1e-9 and smaller)           measured worst 5.3e-14  tolerance 1e-8
* The floors follow the tier (1e-9 on 4e-14 measured in the linear legs, 1e-10 in oracle_poisson_estimands).
* TZ and TP are TV carried through: a relative error e in a variance moves z by |z| e/2 (|z| <= 10.1 here)
* and a normal tail p-value by about z^2 e/2 in relative terms. At TP the nearest wrong reference
* distribution is far away: chi-squared against F(k, clusters - 1) differs by 1e-4 or more in every p here.
* The simulated critical value of simultaneousbands has its own tolerance, derived in pt_band().
*
* A numerical note for whoever sees this script fail. The oracle lists its absorbed effects in the order
* wooldid itself uses (i, period, unit); with that order the two regressions agree to rounding. ppmlhdfe's
* cluster covariance depends on the ORDER of the same absorbed effects, at any tol() (measured
* on design 1, A1: max abs difference in e(V_es_att) 2.8e-12 for absorb(unit period), 4.7e-11 for
* absorb(period unit), 9.8e-11 for absorb(unit period i), on variances of about 5e-3; the coefficients stay
* within 2e-15, and tol(1e-9) to tol(1e-14) give the same covariance to 2e-17). So if a change to wooldid
* reorders its absorb list, every covariance-based comparison here fails at about 1e-9 to 1e-8 while every
* estimate still passes: that signature is ppmlhdfe's arithmetic, not an error in a test or an interval.
local TB 1e-10
local TV 1e-10
local TZ 1e-9
local TP 1e-8
* the number of comparisons a complete run makes (the run fails below it)
local MINCMP 1114

* ---------------------------------------------------------------------------------------------
* pt_panel: a staggered-adoption panel with a count outcome and a subgroup (the random draws for
* variables this script does not use are kept, so that each seed gives the dataset the tolerances
* were measured on).
*   effect on the index: tau = .3 + .05*(t - onset) + .1*(wave - 1) + .2*(sg == 2) on treated rows
* Leaves: id t ttre (missing = never treated) coh (onset; 99 = never) sg (1/2) cohsg = group(coh sg)
*   ycnt = poisson(exp(1.5 + .4 a_i + .05 t + tau + frailty))
* ---------------------------------------------------------------------------------------------
cap program drop pt_panel
program define pt_panel
    syntax [, units(integer 300) periods(integer 8) onsets(numlist) attrit(real 0)]
    if "`onsets'" == "" local onsets "4 6"
    local nw : word count `onsets'
    drop _all
    qui set obs `units'
    gen long id = _n
    gen double u_ = runiform()
    sort u_
    gen int wave_ = 0
    local ntr = round(.5 * `units')
    forvalues k = 1/`nw' {
        qui replace wave_ = `k' if _n > (`k'-1)*`ntr'/`nw' & _n <= `k'*`ntr'/`nw'
    }
    drop u_
    sort id
    gen double ttre = .
    forvalues k = 1/`nw' {
        local o : word `k' of `onsets'
        qui replace ttre = `o' if wave_ == `k'
    }
    gen double coh = cond(ttre < ., ttre, 99)
    gen byte sg = 1 + (runiform() < .45)
    egen long cohsg = group(coh sg), missing
    gen double d_ = runiform()
    gen double x_ = rnormal()
    gen double w_ = runiform()
    gen double ai_ = rnormal()
    qui expand `periods'
    bys id: gen int t = _n
    gen double dv_ = rnormal()
    gen double xt_ = rnormal()
    gen double e_ = rnormal()
    gen byte treated = t >= ttre & ttre < .
    gen double tau = 0
    qui replace tau = .3 + .05*(t - ttre) + .1*(wave_ - 1) + .2*(sg == 2) if treated
    gen double yexp_ = exp(1.5 + .4*ai_ + .05*t + tau)
    gen double ycnt = rpoisson(yexp_ * exp(.3*rnormal() - .045))
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop wave_ d_ x_ w_ ai_ dv_ xt_ e_ yexp_
    sort id t
end

* ---------------------------------------------------------------------------------------------
* pt_orc y [, ivar(var) esf ref(#) pre(#) xvar(var)]: the cell-dummy oracle. No wooldid code.
*   esf ref(#)  a dummy for every treated cohort-by-period cell except relative period # (the reference)
*   pre(#)      pooled reference: dummies for relative period >= -# only, never for the first period
*   xvar()      a cell-level attribute (the subgroup), returned as column 5 of PT_C
* Leaves in Mata: PT_b (1 x K cell coefficients), PT_V (K x K), PT_C (K x 5: cell, relative period, rows
* the estimator kept, all rows, xvar); scalars pt_N, pt_G, pt_nomit (cell dummies the estimator omitted).
* ---------------------------------------------------------------------------------------------
cap program drop pt_orc
program define pt_orc
    syntax varname [, ivar(varname) esf ref(integer -1) pre(integer 0) xvar(varname)]
    if "`ivar'" == "" local ivar coh
    preserve
    gen double rel_ = t - ttre
    if "`esf'" != "" gen byte incell_ = ttre < . & rel_ != `ref'
    else {
        qui sum t
        gen byte incell_ = ttre < . & rel_ >= -`pre' & t > r(min)
    }
    qui egen long cell_ = group(`ivar' t) if incell_
    qui replace cell_ = 0 if !incell_
    qui sum cell_
    local K = r(max)
    qui ppmlhdfe `varlist' ib0.cell_, absorb(`ivar' t id) vce(cluster id) tol(1e-12)
    scalar pt_N = e(N)
    scalar pt_G = e(N_clust)
    gen double W_ = e(sample)
    matrix pt_bfull = e(b)
    matrix pt_Vfull = e(V)
    qui keep if incell_
    gen double Wall_ = 1
    if "`xvar'" == "" gen double x_ = 0
    else gen double x_ = `xvar'
    collapse (sum) W_ Wall_ (first) rel_ x_, by(cell_)
    sort cell_
    mata: pt_grab(`K')
    restore
end

* pt_run <wooldid arguments>: one quiet wooldid call. If it errors, e() is cleared, so that every
* comparison that follows fails instead of reading the oracle regression's leftovers.
cap program drop pt_run
program define pt_run, eclass
    cap qui wooldid `0'
    if _rc {
        dis as error "FAIL wooldid returned r(" _rc "): wooldid `0'"
        ereturn clear
        mata: pt_bad("wooldid call", 1)
    }
end

mata:
// ---------------------------------------------------------------- comparison helpers
// Every comparison is counted (PT_N). One FAILS (PT_F) when either side is missing, when a matrix has
// the wrong shape or no rows, or when the difference is not within the tolerance.
// cls: 1 estimate (absolute)             2 covariance, se, Wald statistic (relative)
//      3 z, interval endpoint, pretrendtest quantity (absolute)
//      4 p-value (relative)              5 exact (counts, df, labels)      6 simulated critical value
void pt_init(real scalar tb, real scalar tv, real scalar tz, real scalar tp)
{
    external real scalar PT_N, PT_F, PT_TB, PT_TV, PT_TZ, PT_TP
    external real rowvector PT_MX, PT_LX
    PT_N = 0; PT_F = 0; PT_MX = J(1, 6, 0); PT_LX = J(1, 6, 0)
    PT_TB = tb; PT_TV = tv; PT_TZ = tz; PT_TP = tp
}
void pt_rec(string scalar tag, real scalar got, real scalar want, real scalar d, real scalar tol, real scalar cls)
{
    external real scalar PT_N, PT_F
    external real rowvector PT_MX, PT_LX
    PT_N = PT_N + 1
    if (d < . & d > PT_MX[cls]) PT_MX[cls] = d
    if (d < . & d > PT_LX[cls]) PT_LX[cls] = d
    if (got >= . | want >= . | !(d <= tol)) {
        PT_F = PT_F + 1
        printf("FAIL %s: got %21.15g, want %21.15g, d %9.2e, tol %9.2e\n", tag, got, want, d, tol)
    }
}
void pt_ck(string scalar tag, real scalar got, real scalar want, real scalar tol, real scalar cls)
{
    real scalar d
    d = abs(got - want)
    if (cls == 2 | cls == 4) d = d/abs(want)
    pt_rec(tag, got, want, d, tol, cls)
}
// n comparisons that could not be made at all (a row or a matrix is not there, a call failed)
void pt_bad(string scalar msg, real scalar n)
{
    external real scalar PT_N, PT_F
    PT_N = PT_N + n; PT_F = PT_F + n
    printf("FAIL %s (%g comparison(s) could not be made)\n", msg, n)
}
void pt_true(string scalar tag, real scalar cond)
{
    external real scalar PT_N, PT_F
    PT_N = PT_N + 1
    if (cond != 1) {
        PT_F = PT_F + 1
        printf("FAIL %s\n", tag)
    }
}
void pt_cks(string scalar tag, string scalar got, string scalar want)
{
    external real scalar PT_N, PT_F
    PT_N = PT_N + 1
    if (got != want) {
        PT_F = PT_F + 1
        printf("FAIL %s: got [%s], want [%s]\n", tag, got, want)
    }
}
void pt_ckm(string scalar tag, real matrix got, real matrix want, real scalar tol, real scalar cls)
{
    real scalar i, j
    if (rows(want) == 0 | cols(want) == 0 | rows(got) != rows(want) | cols(got) != cols(want)) {
        pt_bad(sprintf("%s: shape %g x %g, expected %g x %g", tag, rows(got), cols(got), rows(want), cols(want)), max((1, rows(want)*cols(want))))
        return
    }
    for (i=1; i<=rows(want); i++) {
        for (j=1; j<=cols(want); j++) pt_ck(sprintf("%s[%g,%g]", tag, i, j), got[i,j], want[i,j], tol, cls)
    }
}
// a covariance matrix, every element, on the scale of the oracle's standard errors: |g_ij - w_ij| / (s_i s_j)
void pt_ckV(string scalar tag, real matrix got, real matrix want, real scalar tol)
{
    real scalar i, j
    real colvector s
    if (rows(want) == 0 | rows(want) != cols(want) | rows(got) != rows(want) | cols(got) != cols(want)) {
        pt_bad(sprintf("%s: shape %g x %g, expected %g x %g", tag, rows(got), cols(got), rows(want), cols(want)), max((1, rows(want)*cols(want))))
        return
    }
    s = sqrt(diagonal(want))
    for (i=1; i<=rows(want); i++) {
        for (j=1; j<=cols(want); j++) pt_rec(sprintf("%s[%g,%g]", tag, i, j), got[i,j], want[i,j], abs(got[i,j] - want[i,j])/(s[i]*s[j]), tol, 2)
    }
}
// e() readers that never abort: an absent scalar is missing, an absent matrix is 0 x 0, absent names are ""
real scalar pt_e(string scalar nm)
{
    real matrix x
    x = st_numscalar("e(" + nm + ")")
    return(rows(x) == 1 & cols(x) == 1 ? x[1,1] : .)
}
real matrix pt_em(string scalar nm)
{
    return(st_matrix("e(" + nm + ")"))
}
string scalar pt_cn(string scalar nm)
{
    string matrix s
    s = st_matrixcolstripe("e(" + nm + ")")
    return(rows(s) ? invtokens(s[,2]') : "")
}

// ---------------------------------------------------------------- the oracle's algebra
// pick the K cell coefficients and their covariance out of the ppmlhdfe results, by name
void pt_grab(real scalar K)
{
    external real rowvector PT_b
    external real matrix PT_V, PT_C
    string colvector cs
    real rowvector idx
    real colvector j
    real scalar k, nomit
    cs = st_matrixcolstripe("pt_bfull")[,2]
    idx = J(1, K, .); nomit = 0
    for (k=1; k<=K; k++) {
        j = selectindex(cs :== (strofreal(k) + ".cell_"))
        if (rows(j) == 1) idx[k] = j[1]
        else nomit++
    }
    st_numscalar("pt_nomit", nomit)
    PT_C = st_data(., "cell_ rel_ W_ Wall_ x_")
    if (nomit | K == 0 | rows(PT_C) != K) {
        PT_b = J(1, rows(PT_C), .); PT_V = J(rows(PT_C), rows(PT_C), .)
    }
    else {
        PT_b = st_matrix("pt_bfull")[1, idx]
        PT_V = st_matrix("pt_Vfull")[idx, idx]
    }
}
// the oracle regression kept every cell dummy and every row of every cell
void pt_orcok(string scalar tag)
{
    external real matrix PT_C
    pt_true(tag + ": the oracle regression kept every cell dummy", st_numscalar("pt_nomit") == 0 & rows(PT_C) > 0)
    pt_true(tag + ": the oracle regression kept every row of every cell", rows(PT_C) > 0 & all(PT_C[,3] :== PT_C[,4]) & all(PT_C[,3] :> 0))
}
// relative period of a horizon name: "pre3" -> -3, "post2" -> 2
real scalar pt_rel(string scalar nm)
{
    if (substr(nm,1,4) == "post") return(strtoreal(substr(nm,5,.)))
    if (substr(nm,1,3) == "pre")  return(-strtoreal(substr(nm,4,.)))
    return(.)
}
// aggregation matrix, one row per name: "att" = every cell at relative period >= 0, "pretreatment" =
// every cell at relative period < 0, "preK" / "postK" = the cells at that relative period; weights w
// (a subgroup's row sets the other subgroup's cells to weight zero). A row with no weight is missing.
real matrix pt_A(string rowvector names, real matrix C, real colvector w)
{
    real matrix A
    real colvector sel
    real scalar r
    A = J(cols(names), rows(C), 0)
    for (r=1; r<=cols(names); r++) {
        if (names[r] == "att") sel = C[,2] :>= 0
        else if (names[r] == "pretreatment") sel = C[,2] :< 0
        else sel = C[,2] :== pt_rel(names[r])
        A[r,] = (sel :* w)'
        A[r,] = A[r,] :/ sum(A[r,])
    }
    return(A)
}
// the script's own sup-|z| draws for the horizons in names: n draws of max_h |z_h|, z ~ N(0, R), R the
// oracle correlation matrix; fixed seed; kept sorted in PT_M with the covariance they were drawn for
void pt_sim(string rowvector names, real colvector w, real scalar n)
{
    external real rowvector PT_b
    external real matrix PT_V, PT_C, PT_MV
    external real colvector PT_M
    real matrix A, oV, D, L
    real scalar k, c, nb
    A = pt_A(names, PT_C, w)
    oV = A*PT_V*A'
    k = cols(names)
    D = diag(1 :/ sqrt(diagonal(oV)))
    L = cholesky(D*oV*D)
    rseed(4711)
    nb = 50000
    PT_M = J(n, 1, .)
    for (c=1; c<=n/nb; c++) PT_M[|(c-1)*nb+1 \ c*nb|] = rowmax(abs(rnormal(nb, k, 0, 1)*L'))
    PT_M = sort(PT_M, 1)
    PT_MV = oV
}

// ---------------------------------------------------------------- the checks
// one table row (estimate se z p lb ub [lb_sb ub_sb] [relyr]) against an estimate and se computed by
// hand. Columns 1 to 6 are read by position; relyr, when the table has it, by its name in cs (the
// table's column names): it is column 7, or column 9 when simultaneousbands adds the two band columns
void pt_row(string scalar tag, real matrix T, string matrix rs, string colvector cs, string scalar eq, string scalar nm, real scalar b, real scalar se, real scalar level, real scalar relyr)
{
    external real scalar PT_TB, PT_TV, PT_TZ, PT_TP
    real colvector j, cr
    real scalar zc, r
    j = (rows(rs) == rows(T) & rows(T) > 0 ? selectindex((rs[,1] :== eq) :& (rs[,2] :== nm)) : J(0,1,.))
    if (rows(j) != 1 | cols(T) < 6) {
        pt_bad(tag + ": row " + eq + ":" + nm + " not found", 7)
        return
    }
    r = j[1]
    zc = invnormal(1 - (1 - level/100)/2)
    pt_ck(tag + " estimate", T[r,1], b, PT_TB, 1)
    pt_ck(tag + " se", T[r,2], se, PT_TV, 2)
    pt_ck(tag + " z", T[r,3], b/se, PT_TZ, 3)
    pt_ck(tag + " p", T[r,4], 2*normal(-abs(b/se)), PT_TP, 4)
    pt_ck(tag + " lb", T[r,5], b - zc*se, PT_TZ, 3)
    pt_ck(tag + " ub", T[r,6], b + zc*se, PT_TZ, 3)
    cr = (rows(cs) == cols(T) ? selectindex(cs :== "relyr") : J(0,1,.))
    if (rows(cr) == 1) {
        if (relyr < .) pt_ck(tag + " relyr", T[r,cr[1]], relyr, 0, 5)
        else pt_true(tag + " relyr is missing", T[r,cr[1]] >= .)
    }
}
// simultaneousbands. (1) at every horizon (ub - b)/se, on the ORACLE's b and se, equals e(esband_crit_att),
// and lb, ub = b -/+ crit x se (constant critical value, symmetric band). (2) e(esband_crit_att) against
// the level-quantile q of the script's own n sup-|z| draws. Both are simulated quantiles: the standard
// error of a p-quantile from m draws is sqrt(p(1-p)/m)/f(q), f the density of sup|z| at q, estimated here
// from the spacing of the script's own order statistics around q. wooldid draws 100,000 (the help: "a
// simulation error of about 0.2%"), the script n. Tolerance = 4 combined standard errors.
// (3) the tolerance has teeth: it is below half the distance from q to the critical value under
// independent horizons at level 90 and 95 (at 99 the two are closer than the simulation error, and
// the tolerance is only required to exclude the pointwise value by a wide margin).
void pt_band(string scalar tag, string rowvector names, real rowvector ob, real matrix oV, real rowvector rel, real scalar level)
{
    external real scalar PT_TZ
    external real colvector PT_M
    external real matrix PT_MV
    real matrix B
    real rowvector se
    real scalar k, j, crit, n, p, q, h, f, tol, qind
    k = cols(ob)
    se = sqrt(diagonal(oV))'
    B = pt_em("esband_att")
    crit = pt_e("esband_crit_att")
    pt_cks(tag + " e(esband_att) horizons", pt_cn("esband_att"), invtokens(names))
    if (rows(B) != 3 | cols(B) != k) pt_bad(sprintf("%s e(esband_att): shape %g x %g, expected 3 x %g", tag, rows(B), cols(B), k), 4*k)
    else {
        for (j=1; j<=k; j++) {
            pt_ck(tag + " band: implied critical value at " + names[j], (B[2,j] - ob[j])/se[j], crit, PT_TZ, 3)
            pt_ck(tag + " band: lb at " + names[j], B[1,j], ob[j] - crit*se[j], PT_TZ, 3)
            pt_ck(tag + " band: ub at " + names[j], B[2,j], ob[j] + crit*se[j], PT_TZ, 3)
            pt_ck(tag + " band: relyr at " + names[j], B[3,j], rel[j], 0, 5)
        }
    }
    pt_ck(tag + " e(esband_level)", pt_e("esband_level"), level, 0, 5)
    pt_ck(tag + " e(esband_ndraw)", pt_e("esband_ndraw"), 100000, 0, 5)
    n = rows(PT_M)
    p = level/100
    if (n < 100000 | rows(PT_MV) != k | mreldif(PT_MV, oV) != 0) {
        pt_bad(tag + " band: the script's own draws are not for this covariance", 2)
        return
    }
    q = PT_M[round(n*p)]
    h = (1 - p)/5
    f = 2*h/(PT_M[round(n*(p + h))] - PT_M[round(n*(p - h))])
    tol = 4*sqrt(p*(1 - p)*(1/100000 + 1/n))/f
    qind = invnormal((1 + p^(1/k))/2)
    printf("  %s band: e(esband_crit_att) %10.7f | own sup-|z| quantile %10.7f | rel diff %9.2e | tolerance %9.2e (rel %8.2e) | independent horizons %8.5f, pointwise %8.5f\n", tag, crit, q, crit/q - 1, tol, tol/q, qind, invnormal((1 + p)/2))
    pt_ck(tag + " e(esband_crit_att) against the script's own sup-|z| simulation", crit, q, tol, 6)
    if (level <= 95) pt_true(tag + " band: the simulation tolerance is below half the distance to the independent-horizons value", tol < (qind - q)/2)
    else pt_true(tag + " band: the simulation tolerance is below a tenth of the distance to the pointwise value", tol < (q - invnormal((1 + p)/2))/10)
}
// pretrendtest(50 80): GLS slope of the pre coefficients on x = relative period - reference (no
// intercept, weight inv(V_pre)), se = sqrt(1/q), q = x' inv(V_pre) x, normal interval at level();
// W = b_pre' inv(V_pre) b_pre and its chi-squared p; mdt_joint = sqrt(ncp/q), ncp the noncentrality at
// which the 5% chi-squared(np) pre-test has the stated power; the unconditional bias (e(roth_ubias_att))
// = mdt_joint x (hbar - reference), hbar = the weighted mean post-treatment relative period (the att
// weights); bias_joint in e(roth_power_att) is the bias given the joint pre-test passes.
void pt_roth(string scalar tag, real rowvector ob, real matrix oV, real rowvector rel, real scalar ref, real scalar hbar, real scalar level)
{
    external real scalar PT_TV, PT_TZ, PT_TP
    real rowvector pre, pw, v
    real colvector xp
    real matrix Vpi, R, U
    real scalar np, q, sl, se, zc, W, j, mdt, c, Rr
    pre = selectindex(rel :< 0); np = cols(pre)
    xp = (rel[pre] :- ref)'
    Vpi = invsym(oV[pre,pre])
    q = xp'*Vpi*xp
    sl = (xp'*Vpi*ob[pre]')/q
    se = sqrt(1/q)
    zc = invnormal(1 - (1 - level/100)/2)
    W = ob[pre]*Vpi*ob[pre]'
    pt_ck(tag + " e(roth_slope_att)", pt_e("roth_slope_att"), sl, PT_TZ, 3)
    pt_ck(tag + " e(roth_slope_se_att)", pt_e("roth_slope_se_att"), se, PT_TV, 2)
    pt_ck(tag + " e(roth_slope_ll_att)", pt_e("roth_slope_ll_att"), sl - zc*se, PT_TZ, 3)
    pt_ck(tag + " e(roth_slope_ul_att)", pt_e("roth_slope_ul_att"), sl + zc*se, PT_TZ, 3)
    pt_ck(tag + " e(roth_W_att)", pt_e("roth_W_att"), W, PT_TV, 2)
    pt_ck(tag + " e(roth_prep_att)", pt_e("roth_prep_att"), chi2tail(np, W), PT_TP, 4)
    pt_ck(tag + " e(roth_hbar_att)", pt_e("roth_hbar_att"), hbar, PT_TZ, 3)
    pt_ck(tag + " e(roth_npre_att)", pt_e("roth_npre_att"), np, 0, 5)
    pt_cks(tag + " e(roth_power_att) columns", pt_cn("roth_power_att"), "power mdt_joint mdt_indiv bias_joint bias_indiv")
    R = pt_em("roth_power_att")
    if (rows(R) != 2 | cols(R) != 5) {
        pt_bad(sprintf("%s e(roth_power_att): shape %g x %g, expected 2 x 5", tag, rows(R), cols(R)), 6)
        return
    }
    U = pt_em("roth_ubias_att")
    v = st_matrix("e(wdid_ptpcov_att)")
    if (rows(U) != 2 | cols(U) != 2 | cols(v) != np) {
        pt_bad(sprintf("%s e(roth_ubias_att) %g x %g (expected 2 x 2) or e(wdid_ptpcov_att) with %g columns (expected %g)", tag, rows(U), cols(U), cols(v), np), 6)
        return
    }
    pw = (50, 80)
    c = invchi2tail(np, .05)
    for (j=1; j<=2; j++) {
        mdt = sqrt(npnchi2(np, c, 1 - pw[j]/100)/q)
        pt_ck(sprintf("%s e(roth_power_att) power, row %g", tag, j), R[j,1], pw[j], 0, 5)
        pt_ck(sprintf("%s mdt_joint at %g", tag, pw[j]), R[j,2], mdt, PT_TZ, 3)
        // the unconditional bias: mdt_joint x (hbar - reference)
        pt_ck(sprintf("%s unconditional bias_joint at %g", tag, pw[j]), U[j,1], mdt*(hbar - ref), PT_TZ, 3)
        // the bias given the joint pre-test passes: E[b_pre | W <= c] = mdt x m x Rr with
        // Rr = nchi2(np+2, lambda, c)/nchi2(np, lambda, c), lambda = mdt^2 q, m = the pre relative
        // periods less the reference; the pooled estimate moves by v' inv(V_pre) (E[b_pre | pass] - mdt m),
        // v = the posted covariance of the pre coefficients with the pooled att
        Rr = nchi2(np + 2, mdt^2*q, c)/nchi2(np, mdt^2*q, c)
        pt_ck(sprintf("%s bias_joint (given the pre-test passes) at %g", tag, pw[j]), R[j,4], mdt*(hbar - ref) + mdt*(Rr - 1)*(v*Vpi*xp), PT_TZ, 3)
    }
}
// pt_es(): the event-study block of the wooldid call in e() against the oracle in PT_b / PT_V / PT_C.
//   names  the expected horizons, in order (hard-coded by the caller)     ref   the reference period
//   sfx    "" (full sample) or "_s<k>" (subgroup k)                        w     the cell weights
//   what   which optional blocks to check: band roth
void pt_es(string scalar tag, string rowvector names, real scalar ref, string scalar sfx, real colvector w, real scalar level, string scalar what)
{
    external real rowvector PT_b
    external real matrix PT_V, PT_C
    external real scalar PT_TB, PT_TV, PT_TP
    real rowvector rel, ob, se, pre
    real matrix A, oV, Am, T
    real colvector mb, mse
    string matrix rs
    string colvector cs
    string scalar tn
    real scalar k, j, np, n0, f0, hbar
    external real scalar PT_N, PT_F
    external real rowvector PT_LX
    n0 = PT_N; f0 = PT_F; PT_LX = J(1, 6, 0)
    k = cols(names)
    rel = J(1, k, .)
    for (j=1; j<=k; j++) rel[j] = pt_rel(names[j])
    pre = selectindex(rel :< 0); np = cols(pre)
    A = pt_A(names, PT_C, w)
    ob = (A*PT_b')'
    oV = A*PT_V*A'
    se = sqrt(diagonal(oV))'
    Am = pt_A(("att", "pretreatment"), PT_C, w)
    mb = Am*PT_b'
    mse = sqrt(diagonal(Am*PT_V*Am'))
    // the event-study vector, its covariance, the layout
    pt_cks(tag + " e(b_es_att" + sfx + ") horizons", pt_cn("b_es_att" + sfx), invtokens(names))
    pt_cks(tag + " e(V_es_att" + sfx + ") horizons", pt_cn("V_es_att" + sfx), invtokens(names))
    pt_ckm(tag + " e(b_es_att" + sfx + ")", pt_em("b_es_att" + sfx), ob, PT_TB, 1)
    pt_ckV(tag + " e(V_es_att" + sfx + ")", pt_em("V_es_att" + sfx), oV, PT_TV)
    pt_ck(tag + " e(numpre_att" + sfx + ")", pt_e("numpre_att" + sfx), np, 0, 5)
    // the table: main, pretreatment and event-study rows, normal reference
    tn = (sfx == "" ? "wdidmainresults" : "wdidsgresults_" + substr(sfx, 3, .))
    T = pt_em(tn)
    rs = st_matrixrowstripe("e(" + tn + ")")
    // a simultaneousbands run adds lb<L>_sb ub<L>_sb before relyr
    cs = st_matrixcolstripe("e(" + tn + ")")[,2]
    pt_cks(tag + " e(" + tn + ") columns", pt_cn(tn), "estimate se z p lb" + strofreal(level) + " ub" + strofreal(level) + (strpos(what, "band") ? " lb" + strofreal(level) + "_sb ub" + strofreal(level) + "_sb" : "") + " relyr")
    pt_ck(tag + " e(" + tn + ") rows", rows(T), 2 + k, 0, 5)
    pt_row(tag + " main:att", T, rs, cs, "main", "att", mb[1], mse[1], level, .)
    pt_row(tag + " pretreatment:att", T, rs, cs, "pretreatment", "att", mb[2], mse[2], level, .)
    for (j=1; j<=k; j++) pt_row(tag + " ES_att:" + names[j], T, rs, cs, "ES_att", names[j], ob[j], se[j], level, rel[j])
    pt_true(tag + " e(df_r) is missing", pt_e("df_r") >= .)
    pt_ck(tag + " e(level)", pt_e("level"), level, 0, 5)
    if (sfx == "") {
        pt_ck(tag + " e(N)", pt_e("N"), st_numscalar("pt_N"), 0, 5)
        pt_ck(tag + " e(N_clust)", pt_e("N_clust"), st_numscalar("pt_G"), 0, 5)
    }
    if (strpos(what, "band")) pt_band(tag, names, ob, oV, rel, level)
    if (strpos(what, "roth")) {
        hbar = pt_A(("att"), PT_C, w)*PT_C[,2]
        pt_roth(tag, ob, oV, rel, ref, hbar, level)
    }
    printf("  %s: oracle main:att %14.10f (se %14.10f), N %g; %g comparisons, %g failed; worst: estimates %8.1e, covariance/se/Wald (rel) %8.1e, z/intervals/pretrendtest %8.1e, p (rel) %8.1e\n", tag, mb[1], mse[1], st_numscalar("pt_N"), PT_N - n0, PT_F - f0, PT_LX[1], PT_LX[2], PT_LX[3], PT_LX[4])
}
// subgroups(): the equality tests and the pairwise table are tests on the difference of the two
// subgroups' POOLED rows (att, and pretreatment att): chi-squared(1) / z with the covariance across subgroups
void pt_sgeq(string scalar tag, real scalar level)
{
    external real rowvector PT_b
    external real matrix PT_V, PT_C
    external real scalar PT_TP
    external real rowvector PT_LX
    real matrix D, T
    real colvector d, sd
    string matrix rs
    PT_LX = J(1, 6, 0)
    D = pt_A(("att", "pretreatment"), PT_C, PT_C[,3] :* (PT_C[,5] :== 2)) - pt_A(("att", "pretreatment"), PT_C, PT_C[,3] :* (PT_C[,5] :== 1))
    d = D*PT_b'
    sd = sqrt(diagonal(D*PT_V*D'))
    pt_ck(tag + " e(joint_att_allsgssame)", pt_e("joint_att_allsgssame"), chi2tail(1, (d[1]/sd[1])^2), PT_TP, 4)
    pt_ck(tag + " e(joint_pre_att_allsgssame)", pt_e("joint_pre_att_allsgssame"), chi2tail(1, (d[2]/sd[2])^2), PT_TP, 4)
    T = pt_em("pwsgs")
    rs = st_matrixrowstripe("e(pwsgs)")
    pt_cks(tag + " e(pwsgs) columns", pt_cn("pwsgs"), "estimate se z p lb" + strofreal(level) + " ub" + strofreal(level))
    pt_ck(tag + " e(pwsgs) rows", rows(T), 2, 0, 5)
    pt_row(tag + " e(pwsgs) att:2vs1.sg", T, rs, st_matrixcolstripe("e(pwsgs)")[,2], "att", "2vs1.sg", d[1], sd[1], level, .)
    pt_row(tag + " e(pwsgs) pre_att:2vs1.sg", T, rs, st_matrixcolstripe("e(pwsgs)")[,2], "pre_att", "2vs1.sg", d[2], sd[2], level, .)
    printf("  %s equality: oracle att 2 vs 1 %14.10f (se %14.10f), pretreatment %14.10f (se %14.10f); worst: estimates %8.1e, se (rel) %8.1e, z/intervals %8.1e, p (rel) %8.1e\n", tag, d[1], sd[1], d[2], sd[2], PT_LX[1], PT_LX[2], PT_LX[3], PT_LX[4])
}
void pt_done(real scalar mincmp)
{
    external real scalar PT_N, PT_F
    external real rowvector PT_MX
    printf("ORACLE_PT worst measured: estimates %8.1e | covariances, se, Wald statistics (relative) %8.1e | z, intervals, pretrendtest %8.1e | p-values (relative) %8.1e | simulated critical value %8.1e\n", PT_MX[1], PT_MX[2], PT_MX[3], PT_MX[4], PT_MX[6])
    printf("ORACLE_PT comparisons=%g\n", PT_N)
    if (PT_N < mincmp) {
        PT_F = PT_F + 1
        printf("FAIL %g comparisons made, at least %g expected\n", PT_N, mincmp)
    }
    st_local("fails", strofreal(PT_F))
}
end

mata: pt_init(`TB', `TV', `TZ', `TP')
timer clear
timer on 1

* ================= design 1: 300 units, 10 periods, onsets 5 and 7, 8% of rows missing
set seed 20261111
pt_panel, units(300) periods(10) onsets(5 7) attrit(.08)
local base ycnt coh t ttre, att fe(id) cluster(id) poisson regtol(12)

* ---- A. fixed reference at -1: espre(4) gives the four horizons beyond the reference
pt_orc ycnt, esf ref(-1)
mata: pt_orcok("A oracle")
mata: PT_NM = ("pre5", "pre4", "pre3", "pre2", "post0", "post1", "post2")
mata: pt_sim(PT_NM, PT_C[,3], 1000000)
* A1 vector, covariance, rows, band, pretrendtest
pt_run `base' esfixedbaseperiod espre(4) espost(3) simultaneousbands pretrendtest(50 80)
mata: pt_es("A1", PT_NM, -1, "", PT_C[,3], 95, "band roth")
* A3 level(90), level(99)
foreach lv in 90 99 {
    pt_run `base' esfixedbaseperiod espre(4) espost(3) simultaneousbands pretrendtest(50 80) level(`lv')
    mata: pt_es("A3 level(`lv')", PT_NM, -1, "", PT_C[,3], `lv', "band roth")
}

* ---- B. pooled reference: cells at relative period >= -3 only, earlier periods are the reference
pt_orc ycnt, pre(3)
mata: pt_orcok("B oracle")
mata: PT_NM = ("pre3", "pre2", "pre1", "post0", "post1", "post2")
mata: pt_sim(PT_NM, PT_C[,3], 1000000)
pt_run `base' espre(3) espost(3) simultaneousbands
mata: pt_es("B", PT_NM, ., "", PT_C[,3], 95, "band")

* ---- C. fixed reference at -3: pre horizons on both sides of the reference
pt_orc ycnt, esf ref(-3)
mata: pt_orcok("C oracle")
mata: PT_NM = ("pre6", "pre5", "pre4", "pre2", "pre1", "post0", "post1", "post2")
pt_run `base' esfixedbaseperiod esrelativeto(-3) espre(5) espost(3) pretrendtest(50 80)
mata: pt_es("C", PT_NM, -3, "", PT_C[,3], 95, "roth")

* ================= design 2: 400 units, 5% of rows missing; i = onset cohort by subgroup
set seed 1212
pt_panel, units(400) periods(10) onsets(5 7) attrit(.05)
* ---- D. subgroups(): one fit; a subgroup's rows average that subgroup's cells only
pt_orc ycnt, ivar(cohsg) esf ref(-1) xvar(sg)
mata: pt_orcok("D oracle")
mata: PT_NM = ("pre4", "pre3", "pre2", "post0", "post1")
pt_run ycnt cohsg t ttre, att fe(id) cluster(id) poisson regtol(12) subgroups(sg) esfixedbaseperiod espre(3) espost(2)
mata: pt_es("D full sample", PT_NM, -1, "", PT_C[,3], 95, "")
mata: pt_es("D subgroup 1", PT_NM, -1, "_s1", PT_C[,3] :* (PT_C[,5] :== 1), 95, "")
mata: pt_es("D subgroup 2", PT_NM, -1, "_s2", PT_C[,3] :* (PT_C[,5] :== 2), 95, "")
mata: pt_sgeq("D", 95)

timer off 1
qui timer list
local secs = r(t1)
mata: pt_done(`MINCMP')
dis "ORACLE_PT seconds=" %5.0f `secs'
if `fails' == 0 dis "ORACLE_PT_ALL_PASS"
else dis as error "ORACLE_PT_FAILS=`fails'"
exit, clear

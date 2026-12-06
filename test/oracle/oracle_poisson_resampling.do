* oracle_poisson_resampling.do - the resampling engines under -poisson- (bootstrap(standard), bootstrap(bayes),
* randinf(shuffle), ritstat), each checked by REPLAY against a hand-built oracle (no wooldid code in it).
*
* What a replay is. wooldid saves, with bootsave() / risave(), every replication's estimates AND the draw
* that produced them (a multiplier per cluster, or an onset per unit). For a few replications the script
* rebuilds the estimates from the draw alone: ONE ppmlhdfe on the original rows with a dummy per treated
* cohort-by-period cell, weighted by the saved multipliers (or with the cells rebuilt from the saved
* onsets), the cell coefficients picked by name, then the help's weighted means of the cells; the result is
* compared with the saved row and with the same row of e(bootdist) / e(ridist_b). Then every reported
* quantity (standard error, p-value, interval) is rebuilt from the saved draws by plain arithmetic.
* wooldid is used only on the side under test: the command, its e() results and its saved file.
*
* Legs (geometry: i = onset cohort, fe(unit); clusters = units unless said):
*   L1  bootstrap(standard): replications rebuilt with pweights = the cluster's saved multiplicity; the
*       multiplicities are whole numbers that sum to the number of clusters; SE = sd of the draws,
*       percentile p-value, percentile interval, e(V) = variance of the draws.
*   L2  bootstrap(bayes): replications rebuilt with pweights = the saved Dirichlet multipliers (positive, sum
*       to 1); the same reported quantities.
*   L3  cluster(state), clusters coarser than the unit, bootcitype(bca): replications rebuilt from the state
*       multiplicities; the acceleration from a delete-one-state jackknife done by hand against
*       e(boot_accel); the bias correction z0, the BCa interval and its p-value from the draws.
*   L4  user pweights inside the pairs bootstrap: a replication rebuilt with pweights = w x multiplicity
*       (and shown to differ from the multiplicity alone).
*   L5  a low-mean count, where ppmlhdfe drops the units that are zero throughout: e(N), e(N_dropped) and
*       e(N_clust) of the bootstrap run; e(b) = the cell means weighted by the rows ppmlhdfe KEPT (and not by
*       all rows of the cell); only the retained clusters are resampled; a replication rebuilt.
*   L6  randinf(shuffle): every saved assignment keeps the number of units at each onset;
*       reassignments rebuilt from the saved onsets (cohort = the drawn onset); p-values = the equal-tailed
*       add-one shares, the shift interval and e(ri_sd) from the draws.
*   L7  ritstat: for the observed data and two reassignments, the coefficients AND their analytic cluster
*       standard errors rebuilt by hand; the p-value and the interval on the t-ratio draws (and the p-values
*       shown to differ from the ones the coefficient draws would give).
*
* Conventions the reference writes out (taken from the help and the guide):
*   quantile of n sorted draws at probability p: n*p whole -> the mean of order statistics n*p and n*p + 1,
*     otherwise order statistic ceil(n*p);
*   percentile p = min(1, 2 min(#draws <= 0, #draws >= 0) / n);  percentile interval = quantiles a/2, 1 - a/2;
*   BCa: z0 = invnormal(share of draws below the estimate), acceleration a = sum(d^3) / (6 sum(d^2)^1.5) with
*     d = jackknife mean - delete-one estimate; interval = quantiles at normal(z0 + (z0 + z)/(1 - a(z0 + z)));
*   randomization inference p = min(1, 2 min(P_lo, P_hi)), P = (1 + #draws on that side, ties included) / (n + 1);
*   shift interval (sampled draws) = estimate - v(n + 1 - k), estimate - v(k) of the n sorted draws, with
*     k = floor(a/2 (n + 1)), missing endpoints at k = 0, and an endpoint whose draw ties the observed statistic
*     (within 1e-12 of it, relative) exactly 0, so the interval excludes 0 exactly when the add-one p is at or
*     below a; under ritstat the draws are t-ratios and the order statistics are scaled by the observed
*     analytic standard error.
*
* Designs: 200 units (240 in L5), 8 periods, onsets at 4 and 6 for half of the units, 8% of rows missing
* in L1, L2, L4, L6, L7; 20 states in L3; a low-mean count in L5 (19 of the 240 units are zero throughout).
* 30 to 50 bootstrap replications, 49 reassignments. The same replays agreed to 1e-15 on larger designs
* (300 units, 100 to 200 replications).
*
* bootsave() and risave() take a plain file name and write to the working directory: each file is moved to
* a tempfile at once, and nothing is left behind but this script's log.
*
* Run from test/oracle/:  "<stata>" -e do oracle_poisson_resampling.do  -> expect ORACLE_PR_ALL_PASS
clear all
set more off
set varabbrev off
set maxvar 20000
set linesize 200
cap set processors 1
do "../../wooldidinstall/wooldid.ado"

* Tolerances, from the measured agreement (both sides converged to 1e-12:
* regtol(12) / tol(1e-12)). MEASURED = the worst difference over the whole run.
*   TB  replayed estimates, absolute                       measured 6.1e-16   tolerance 1e-10
*       (100 x measured is below what two PPML fits converged to 1e-12 must share: floor 1e-10)
*   TS  replayed analytic standard errors, relative        measured 1.0e-14   tolerance 1e-6
*       (1.0e-14 holds because the oracle absorbs the same effects as wooldid, cohort, period and unit; with
*       the redundant cohort effect left out of the oracle the same standard errors sit 4.0e-9 away at any
*       convergence tolerance. That is the accuracy of ppmlhdfe's covariance, and the tolerance is 250 x it.)
*   TD  quantities rebuilt from the saved draws, absolute  measured 1.6e-15   tolerance 1e-12
*   TA  BCa acceleration, absolute                         measured 5.8e-16   tolerance 1e-10
*   counts, file layout, shares of draws: exact (tolerance 0)
local TB 1e-10
local TS 1e-6
local TD 1e-12
local TA 1e-10
* the number of comparisons a complete run makes (the run fails below it); the per-leg numbers are at each leg
local MINCMP 1757

* ---------------------------------------------------------------------------------------------
* pr_panel: a staggered-adoption panel with a count outcome and a unit-level weight (the draws for
* variables this script does not use are kept, so that each seed gives the dataset the tolerances
* were measured on).
*   Effect on the index: .3 + .05 (t - onset) + .1 (second wave) + .2 (subgroup 2) on treated rows.
*   Leaves: id t ttre (missing = never treated) st coh (onset; 99 = never) w (in [.5, 2]) treated
*           ycnt = poisson(exp(base + .4 a_i + .05 t + effect + frailty))
* ---------------------------------------------------------------------------------------------
cap program drop pr_panel
program define pr_panel
    syntax [, units(integer 200) periods(integer 8) onsets(numlist) states(integer 30) attrit(real 0) base(real 1.5) ]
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
    gen long st = 1 + mod(id, `states')
    gen double ttre = .
    forvalues k = 1/`nw' {
        local o : word `k' of `onsets'
        qui replace ttre = `o' if wave_ == `k'
    }
    gen double coh = cond(ttre < ., ttre, 99)
    gen byte sg = 1 + (runiform() < .45)
    gen double d_ = .5 + 2*runiform()
    gen double x_ = rnormal()
    gen double w = .5 + 1.5*runiform()
    gen double ai_ = rnormal()
    qui expand `periods'
    bys id: gen int t = _n
    gen double dv_ = rnormal()
    gen double xt_ = rnormal()
    gen double e_ = rnormal()
    gen byte treated = t >= ttre & ttre < .
    gen double tau_ = 0
    qui replace tau_ = .3 + .05*(t - ttre) + .1*(wave_ - 1) + .2*(sg == 2) if treated
    gen double ycnt = rpoisson(exp(`base' + .4*ai_ + .05*t + tau_) * exp(.3*rnormal() - .045))
    if `attrit' > 0 qui drop if runiform() < `attrit'
    drop ai_ e_ wave_ d_ x_ dv_ xt_ tau_ sg
    sort id t
end

mata:
// ---------------------------------------------------------------- comparison helpers
// Every comparison is counted (PR_N). One FAILS (PR_F) when either side is missing, when the two matrices
// do not have the same shape, when there is nothing to compare, or when the difference exceeds the tolerance.
// got = wooldid's value, want = the reference's; the count is the size of want.
// cls: 1 replayed estimate (absolute), 2 replayed standard error (relative), 3 rebuilt from the draws
//      (absolute), 4 exact count or layout (absolute), 5 BCa acceleration (absolute)
PR_N = 0
PR_F = 0
PR_N0 = 0
PR_F0 = 0
PR_MX = J(1, 5, 0)
PR_MXALL = J(1, 5, 0)
void pr_ck(string scalar tag, real matrix got, real matrix want, real scalar tol, real scalar cls)
{
    external real scalar PR_N, PR_F
    external real rowvector PR_MX
    real scalar n, i, j, d, nf, mx
    n = rows(want)*cols(want)
    if (n == 0 | rows(got) != rows(want) | cols(got) != cols(want)) {
        n = max((n, 1))
        PR_N = PR_N + n
        PR_F = PR_F + n
        printf("FAIL %s: got a %g x %g matrix, the reference is %g x %g (%g comparisons failed)\n",
            tag, rows(got), cols(got), rows(want), cols(want), n)
        return
    }
    nf = 0
    mx = 0
    for (i=1; i<=rows(want); i++) {
        for (j=1; j<=cols(want); j++) {
            d = abs(got[i,j] - want[i,j])
            if (cls == 2) d = d/abs(want[i,j])
            if (got[i,j] >= . | want[i,j] >= . | !(d <= tol)) {
                nf++
                if (nf <= 3) printf("FAIL %s [%g,%g]: got %21.15g, want %21.15g, d %9.2e, tol %9.2e\n",
                    tag, i, j, got[i,j], want[i,j], d, tol)
            }
            else if (d > mx) mx = d
        }
    }
    PR_N = PR_N + n
    PR_F = PR_F + nf
    if (mx > PR_MX[cls]) PR_MX[cls] = mx
    if (nf == 0) printf("  ok   %s: %g compared, max d %8.1e (tol %8.1e)\n", tag, n, mx, tol)
    else printf("FAIL %s: %g of %g comparisons failed\n", tag, nf, n)
}
// a "must differ" check (one comparison): passes only when some element of got is further than mingap from
// the wrong alternative alt
void pr_far(string scalar tag, real matrix got, real matrix alt, real scalar mingap)
{
    external real scalar PR_N, PR_F
    real scalar d
    PR_N = PR_N + 1
    d = .
    if (rows(got)*cols(got) > 0 & rows(got) == rows(alt) & cols(got) == cols(alt)) {
        if (!hasmissing(got) & !hasmissing(alt)) d = max(abs(got - alt))
    }
    if (!(d < . & d > mingap)) {
        PR_F = PR_F + 1
        printf("FAIL %s: not further than %9.2e from the alternative (distance %9.2e)\n", tag, mingap, d)
    }
    else printf("  ok   %s: %8.1e away from the alternative (required > %8.1e)\n", tag, d, mingap)
}
// close a leg: it must have run to its end (rc 0) and made exactly the expected number of comparisons;
// comparisons a leg did not reach are counted and failed
void pr_close(string scalar name, real scalar rc, real scalar expected)
{
    external real scalar PR_N, PR_F, PR_N0, PR_F0
    external real rowvector PR_MX, PR_MXALL
    real scalar made, j
    made = PR_N - PR_N0
    if (rc != 0 | made != expected) {
        printf("FAIL leg %s: return code %g, %g comparisons made, %g expected\n", name, rc, made, expected)
        PR_F = PR_F + max((expected - made, 1))
        if (made < expected) PR_N = PR_N + (expected - made)
    }
    printf("ORACLE_PR leg %s: comparisons %g, fails %g; max d: estimates %8.1e, se (relative) %8.1e, from the draws %8.1e, acceleration %8.1e\n",
        name, PR_N - PR_N0, PR_F - PR_F0, PR_MX[1], PR_MX[2], PR_MX[3], PR_MX[5])
    for (j=1; j<=5; j++) if (PR_MX[j] > PR_MXALL[j]) PR_MXALL[j] = PR_MX[j]
    PR_N0 = PR_N
    PR_F0 = PR_F
    PR_MX = J(1, 5, 0)
}

// ---------------------------------------------------------------- names
// the names of e(b) as copied to W_b (also the estimate columns of the saved file)
string rowvector pr_bn()
{
    if (rows(st_matrix("W_b")) == 0) return(J(1, 0, ""))
    return(st_matrixcolstripe("W_b")[,2]')
}
// e(b) name -> the reference's row name: main_att -> att, pretreatment_att -> pretreatment, ES_att_pre3 -> pre3
string rowvector pr_onames(string rowvector bn)
{
    string rowvector o
    real scalar j
    o = J(1, cols(bn), "?")
    for (j=1; j<=cols(bn); j++) {
        if (bn[j] == "main_att") o[j] = "att"
        else if (bn[j] == "pretreatment_att") o[j] = "pretreatment"
        else if (substr(bn[j], 1, 7) == "ES_att_") o[j] = substr(bn[j], 8, .)
    }
    return(o)
}
// columns of a Stata matrix picked BY NAME in the order of bn; 0 x 0 when the matrix or a name is absent
real matrix pr_cols(string scalar mat, string rowvector bn)
{
    real matrix M
    string colvector cs
    real rowvector idx
    real colvector k
    real scalar j
    M = st_matrix(mat)
    if (rows(M) == 0 | cols(bn) == 0) return(J(0, 0, .))
    cs = st_matrixcolstripe(mat)[,2]
    idx = J(1, cols(bn), .)
    for (j=1; j<=cols(bn); j++) {
        k = selectindex(cs :== bn[j])
        if (rows(k) != 1) return(J(0, 0, .))
        idx[j] = k[1]
    }
    return(M[, idx])
}
// a square Stata matrix, rows and columns picked by name
real matrix pr_sub(string scalar mat, string rowvector bn)
{
    real matrix M
    string colvector cs, rs
    real rowvector idx
    real colvector k
    real scalar j
    M = st_matrix(mat)
    if (rows(M) == 0 | rows(M) != cols(M) | cols(bn) == 0) return(J(0, 0, .))
    cs = st_matrixcolstripe(mat)[,2]
    rs = st_matrixrowstripe(mat)[,2]
    idx = J(1, cols(bn), .)
    for (j=1; j<=cols(bn); j++) {
        k = selectindex(cs :== bn[j])
        if (rows(k) != 1) return(J(0, 0, .))
        if (rs[k[1]] != bn[j]) return(J(0, 0, .))
        idx[j] = k[1]
    }
    return(M[idx, idx])
}
// rows of the results table (W_wdidmainresults) picked by "equation:name", columns c
// (1 estimate, 2 se, 3 statistic, 4 p, 5 lower bound, 6 upper bound)
real matrix pr_tab(string rowvector bn, real rowvector c)
{
    real matrix M
    string matrix rs
    string colvector full
    string scalar nm
    real colvector idx, k
    real scalar j
    M = st_matrix("W_wdidmainresults")
    if (rows(M) == 0 | cols(M) < 6 | cols(bn) == 0) return(J(0, 0, .))
    rs = st_matrixrowstripe("W_wdidmainresults")
    full = rs[,1] :+ ":" :+ rs[,2]
    idx = J(cols(bn), 1, .)
    for (j=1; j<=cols(bn); j++) {
        nm = "?"
        if (bn[j] == "main_att") nm = "main:att"
        else if (bn[j] == "pretreatment_att") nm = "pretreatment:att"
        else if (substr(bn[j], 1, 7) == "ES_att_") nm = "ES_att:" + substr(bn[j], 8, .)
        k = selectindex(full :== nm)
        if (rows(k) != 1) return(J(0, 0, .))
        idx[j] = k[1]
    }
    return(M[idx, c])
}

// ---------------------------------------------------------------- the oracle's algebra
// PR_B, PR_V: coefficients and covariance of the K cell dummies of the oracle fit, picked by name
void pr_grab(real scalar K)
{
    external real rowvector PR_B
    external real matrix PR_V
    string colvector cs
    real rowvector idx
    real colvector j
    real scalar k, nomit
    cs = st_matrixcolstripe("orc_bfull")[,2]
    idx = J(1, K, .)
    nomit = 0
    for (k=1; k<=K; k++) {
        j = selectindex(cs :== (strofreal(k) + ".cell_"))
        if (rows(j) == 0) {
            // ppmlhdfe omitted this cell dummy (separation): a regime this script does not enter
            j = selectindex(cs :== (strofreal(k) + "o.cell_"))
            nomit++
        }
        if (rows(j) != 1) {
            PR_B = J(1, K, .)
            PR_V = J(K, K, .)
            st_numscalar("orc_nomit", .)
            return
        }
        idx[k] = j[1]
    }
    st_numscalar("orc_nomit", nomit)
    PR_B = st_matrix("orc_bfull")[1, idx]
    PR_V = st_matrix("orc_Vfull")[idx, idx]
}
// relative period of a row name: "pre3" -> -3, "post2" -> 2
real scalar pr_rel(string scalar nm)
{
    if (substr(nm, 1, 3) == "pre" & strtoreal(substr(nm, 4, .)) < .) return(-strtoreal(substr(nm, 4, .)))
    if (substr(nm, 1, 4) == "post" & strtoreal(substr(nm, 5, .)) < .) return(strtoreal(substr(nm, 5, .)))
    return(.)
}
// aggregation matrix, one row per name: "att" = every post cell, "pretreatment" = every pre cell,
// "preK" / "postK" = the cells at that relative period; each cell weighted by column wcol of the cell table
// C = (cell, relative period, weight on the rows ppmlhdfe kept, weight on all rows)
real matrix pr_A(string rowvector names, real matrix C, real scalar wcol)
{
    real matrix A
    real colvector sel
    real scalar r
    A = J(cols(names), rows(C), 0)
    for (r=1; r<=cols(names); r++) {
        if (names[r] == "att") sel = C[,2] :>= 0
        else if (names[r] == "pretreatment") sel = C[,2] :< 0
        else sel = C[,2] :== pr_rel(names[r])
        A[r,] = (sel :* C[,wcol])'
        A[r,] = A[r,] :/ sum(A[r,])
    }
    return(A)
}
// PR_EST, PR_SE: the reference's estimates and delta-method standard errors, in the order of e(b)
void pr_agg(real scalar wcol)
{
    external real rowvector PR_B, PR_EST, PR_SE
    external real matrix PR_V, PR_C
    real matrix A
    A = pr_A(pr_onames(pr_bn()), PR_C, wcol)
    PR_EST = (A*PR_B')'
    PR_SE = sqrt(diagonal(A*PR_V*A'))'
}

// ---------------------------------------------------------------- the saved file
// from the file in memory: PR_REP (_rep), PR_D (the estimate columns, by the names of e(b)), PR_S (the se_
// columns, when asked), PR_X (the draw columns named <pref><cluster value>) and PR_XID (those cluster
// values), rows in ascending _rep. Anything absent is left 0 x 0, which fails every comparison that needs it.
void pr_getfile(string scalar pref, real scalar hasse)
{
    external real colvector PR_REP, PR_XID
    external real matrix PR_D, PR_S, PR_X
    string rowvector bn, vn, xn
    real colvector o
    real scalar j
    PR_REP = J(0, 1, .)
    PR_XID = J(0, 1, .)
    PR_D = J(0, 0, .)
    PR_S = J(0, 0, .)
    PR_X = J(0, 0, .)
    bn = pr_bn()
    vn = st_varname(1..st_nvar())
    if (!anyof(vn, "_rep") | cols(bn) == 0) return
    for (j=1; j<=cols(bn); j++) {
        if (!anyof(vn, bn[j])) return
        if (hasse & !anyof(vn, "se_" + bn[j])) return
    }
    PR_REP = st_data(., "_rep")
    o = order(PR_REP, 1)
    PR_REP = PR_REP[o]
    PR_D = st_data(., bn)[o,]
    if (hasse) PR_S = st_data(., "se_" :+ bn)[o,]
    xn = select(vn, substr(vn, 1, strlen(pref)) :== pref)
    if (cols(xn) == 0) return
    PR_X = st_data(., xn)[o,]
    PR_XID = strtoreal(substr(xn, strlen(pref) + 1, .))'
}
// the file's row of replication r (0 = observed) from M; 0 x 0 unless there is exactly one
real matrix pr_row(real matrix M, real scalar r)
{
    external real colvector PR_REP
    real colvector k
    k = selectindex(PR_REP :== r)
    if (rows(k) != 1 | rows(M) != rows(PR_REP)) return(J(0, 0, .))
    return(M[k, ])
}
// rows of M for the completed replications (_rep > 0, no missing estimate)
real matrix pr_done(real matrix M)
{
    external real colvector PR_REP
    external real matrix PR_D
    if (rows(M) != rows(PR_REP) | rows(PR_D) != rows(PR_REP)) return(J(0, 0, .))
    return(M[selectindex((PR_REP :> 0) :& (rowmissing(PR_D) :== 0)), ])
}
// write replication r's draw to a new variable: each row takes the value saved for its cluster. Rows whose
// cluster has no column stay missing and are counted in scalar pr_nomatch.
void pr_putw(real scalar r, string scalar clvar, string scalar newvar)
{
    external real colvector PR_XID
    external real matrix PR_X
    real colvector cl, w
    real rowvector x
    real scalar i, k, nomatch
    transmorphic A
    cl = st_data(., clvar)
    w = J(rows(cl), 1, .)
    x = pr_row(PR_X, r)
    nomatch = rows(cl)
    if (cols(x) > 0 & cols(x) == rows(PR_XID)) {
        A = asarray_create("real", 1)
        asarray_notfound(A, 0)
        for (k=1; k<=rows(PR_XID); k++) asarray(A, PR_XID[k], k)
        nomatch = 0
        for (i=1; i<=rows(cl); i++) {
            k = asarray(A, cl[i])
            if (k > 0) w[i] = x[k]
            else nomatch++
        }
    }
    (void) st_addvar("double", newvar)
    st_store(., newvar, w)
    st_numscalar("pr_nomatch", nomatch)
}

// ---------------------------------------------------------------- arithmetic on the draws
// quantile of the sorted column v at probability p: n*p whole -> the mean of order statistics n*p and
// n*p + 1; otherwise order statistic ceil(n*p)   ((1 - 95/100)/2 * 40 is not exactly 1 in floating point)
real scalar pr_q(real colvector v, real scalar p)
{
    real scalar n, x
    if (p >= . | rows(v) == 0) return(.)
    n = rows(v)
    x = n*p
    if (abs(x - round(x)) < 1e-9) x = round(x)
    if (x == floor(x) & x >= 1) return((v[x] + v[min((x + 1, n))])/2)
    return(v[max((min((ceil(x), n)), 1))])
}
// bootstrap: D = n x L completed draws, b = the estimates. Returns L x 5:
// sd, percentile p, percentile lower bound, upper bound, bias-correction z0
real matrix pr_bsum(real matrix D, real rowvector b, real scalar level)
{
    real scalar n, l, al, tol
    real colvector v, d
    real matrix O
    n = rows(D)
    al = (1 - level/100)/2
    O = J(cols(D), 5, .)
    if (n < 2 | cols(b) != cols(D)) return(O)
    for (l=1; l<=cols(D); l++) {
        v = sort(D[, l], 1)
        O[l,1] = sqrt(variance(v))
        O[l,2] = min((1, 2*min((sum(v :<= 0), sum(v :>= 0)))/n))
        O[l,3] = pr_q(v, al)
        O[l,4] = pr_q(v, 1 - al)
        tol = 1e-12*abs(b[l])
        d = v :- b[l]
        O[l,5] = invnormal((sum(d :< -tol) + 0.5*sum(abs(d) :<= tol))/n)
    }
    return(O)
}
// randomization inference: the equal-tailed add-one p-value, a draw within 1e-12 |estimate| of the estimate counting in
// both tails. Returns 3 x L: two-sided \ lower-tail share \ upper-tail share
real matrix pr_pp(real matrix dist, real rowvector obs)
{
    real scalar R, j, lo, hi, tol
    real matrix o
    R = rows(dist)
    o = J(3, cols(dist), .)
    if (R < 1 | cols(obs) != cols(dist)) return(o)
    for (j=1; j<=cols(dist); j++) {
        tol = 1e-12*abs(obs[j])
        lo = (1 + sum(dist[,j] :<= obs[j] + tol))/(R + 1)
        hi = (1 + sum(dist[,j] :>= obs[j] - tol))/(R + 1)
        o[1,j] = min((1, 2*min((lo, hi))))
        o[2,j] = lo
        o[3,j] = hi
    }
    return(o)
}
// shift interval, 2 x L, sampled draws: obs - scale x v(n + 1 - k) \ obs - scale x v(k) of the n sorted
// draws, k = floor(al (n + 1)) (al (n + 1) within 1e-9 of a whole number counts as it), both missing at
// k = 0; an endpoint whose draw ties the observed statistic obs/scale (within 1e-12 of it, relative) is 0
real matrix pr_shift(real matrix dist, real rowvector obs, real scalar level, real rowvector scale)
{
    real scalar j, al, n, k, x, so, tl
    real colvector s
    real matrix ci
    al = (1 - level/100)/2
    ci = J(2, cols(dist), .)
    if (rows(dist) < 1 | cols(obs) != cols(dist) | cols(scale) != cols(dist)) return(ci)
    n = rows(dist)
    x = al*(n + 1)
    k = (abs(x - round(x)) < 1e-9 ? round(x) : floor(x))
    if (k < 1) return(ci)
    for (j=1; j<=cols(dist); j++) {
        s = sort(dist[,j], 1)
        so = obs[j]/scale[j]
        tl = 1e-12*abs(so)
        ci[1,j] = (abs(s[n + 1 - k] - so) <= tl ? 0 : obs[j] - s[n + 1 - k]*scale[j])
        ci[2,j] = (abs(s[k] - so) <= tl ? 0 : obs[j] - s[k]*scale[j])
    }
    return(ci)
}

// ---------------------------------------------------------------- the checks of a leg
// replication r rebuilt by hand (PR_EST, from pr_orc + pr_agg) against the saved row and against row r of
// the e() matrix of draws named in dist (every replication completed, so row r is replication r);
// replication 0 is the observed data and is compared with e(b)
void pr_rep(string scalar tag, real scalar r, real scalar tb, string scalar dist)
{
    external real rowvector PR_EST
    external real matrix PR_D
    real matrix M
    pr_ck(tag + ": the oracle omitted no cell dummy", st_numscalar("orc_nomit"), 0, 0, 4)
    if (r == 0) {
        pr_ck(tag + ": e(b) = the estimates rebuilt by hand on the observed data", pr_cols("W_b", pr_bn()), PR_EST, tb, 1)
        pr_ck(tag + ": the file's row 0 = the same", pr_row(PR_D, 0), PR_EST, tb, 1)
    }
    else {
        pr_ck(tag + ": saved draw = the estimates rebuilt by hand from the saved draw", pr_row(PR_D, r), PR_EST, tb, 1)
        M = pr_cols(dist, pr_bn())
        pr_ck(tag + ": the same row of e(" + substr(dist, 3, .) + ") = the same", (rows(M) >= r ? M[r, ] : J(0, 0, .)), PR_EST, tb, 1)
        pr_far(tag + ": a resample, not the observed estimates", pr_row(PR_D, r), pr_row(PR_D, 0), 1e-6)
    }
}
// the saved multipliers obey the resampling law. standard: whole numbers >= 0 that sum to the number of
// clusters, the observed row all ones. bayes: positive, each row sums to 1, the observed row all 1/G.
void pr_wlaw(string scalar tag, real scalar bayes, real scalar G, real scalar reps, real scalar td)
{
    external real colvector PR_REP
    external real matrix PR_X
    real matrix X0, X1
    pr_ck(tag + ": file rows = replications + the observed row", rows(PR_X), reps + 1, 0, 4)
    pr_ck(tag + ": one multiplier column per cluster", cols(PR_X), G, 0, 4)
    X0 = pr_row(PR_X, 0)
    X1 = (rows(PR_X) == rows(PR_REP) ? PR_X[selectindex(PR_REP :> 0), ] : J(0, 0, .))
    if (!bayes) {
        pr_ck(tag + ": observed row, every cluster once", X0, J(1, G, 1), 0, 4)
        pr_ck(tag + ": each replication draws as many clusters as there are", rowsum(X1), J(reps, 1, G), 0, 4)
        pr_ck(tag + ": multiplicities that are not whole numbers >= 0", (rows(X1) ? sum((X1 :!= floor(X1)) :| (X1 :< 0)) : .), 0, 0, 4)
    }
    else {
        pr_ck(tag + ": observed row, every cluster 1/G", X0, J(1, G, 1/G), td, 3)
        pr_ck(tag + ": each replication's multipliers sum to 1", rowsum(X1), J(reps, 1, 1), td, 3)
        pr_ck(tag + ": multipliers that are not positive", (rows(X1) ? sum(!(X1 :> 0)) : .), 0, 0, 4)
    }
}
// every reported bootstrap quantity rebuilt from the saved draws (percentile family)
void pr_boot(string scalar tag, real scalar reps, real scalar td)
{
    external real matrix PR_D
    string rowvector bn
    real matrix D, S
    real rowvector b
    bn = pr_bn()
    D = pr_done(PR_D)
    b = pr_row(PR_D, 0)
    pr_ck(tag + ": completed draws in the file", rows(D), reps, 0, 4)
    pr_ck(tag + ": e(boot_completed)", st_numscalar("W_boot_completed"), reps, 0, 4)
    pr_ck(tag + ": e(boot_failed)", st_numscalar("W_boot_failed"), 0, 0, 4)
    S = pr_bsum(D, b, 95)
    pr_ck(tag + ": table se = sd of the draws", pr_tab(bn, 2), S[,1], td, 3)
    pr_ck(tag + ": table p = percentile p", pr_tab(bn, 4), S[,2], td, 3)
    pr_ck(tag + ": e(boot_p_percentile)", pr_cols("W_boot_p_percentile", bn), S[,2]', td, 3)
    pr_ck(tag + ": table interval = percentile interval", pr_tab(bn, (5,6)), S[,(3,4)], td, 3)
    pr_ck(tag + ": e(boot_ci_percentile)", pr_cols("W_boot_ci_percentile", bn), S[,(3,4)]', td, 3)
    pr_ck(tag + ": e(V) = variance of the draws", pr_sub("W_V", bn), (rows(D) > 1 ? variance(D) : J(0, 0, .)), td, 3)
}
// BCa from a hand jackknife (PR_JK: one row of delete-one-cluster estimates per cluster) and the saved draws
void pr_bca(string scalar tag, real scalar reps, real scalar G, real scalar td, real scalar ta)
{
    external real matrix PR_D, PR_JK
    string rowvector bn
    real matrix D, S, CB
    real rowvector b, acc, mj
    real colvector v, PB
    real scalar l, n, z0, a, zl, zu, r0, w, q
    bn = pr_bn()
    D = pr_done(PR_D)
    b = pr_row(PR_D, 0)
    n = rows(D)
    pr_ck(tag + ": completed draws in the file", n, reps, 0, 4)
    pr_ck(tag + ": e(boot_completed)", st_numscalar("W_boot_completed"), reps, 0, 4)
    pr_ck(tag + ": e(boot_failed)", st_numscalar("W_boot_failed"), 0, 0, 4)
    pr_ck(tag + ": hand jackknife, one fit per cluster", rows(PR_JK), G, 0, 4)
    pr_ck(tag + ": e(boot_jk_completed)", st_numscalar("W_boot_jk_completed"), G, 0, 4)
    acc = J(1, cols(bn), .)
    if (rows(PR_JK) > 1 & cols(PR_JK) == cols(bn)) {
        mj = mean(PR_JK)
        acc = colsum((mj :- PR_JK):^3) :/ (6*colsum((mj :- PR_JK):^2):^1.5)
    }
    pr_ck(tag + ": e(boot_accel) = the hand jackknife's acceleration", pr_cols("W_boot_accel", bn), acc, ta, 5)
    S = pr_bsum(D, b, 95)
    pr_ck(tag + ": e(boot_z0) = invnormal(share of draws below the estimate)", pr_cols("W_boot_z0", bn), S[,5]', td, 3)
    CB = J(cols(bn), 2, .)
    PB = J(cols(bn), 1, .)
    for (l=1; l<=cols(bn) & n>1; l++) {
        v = sort(D[,l], 1)
        z0 = S[l,5]
        a = acc[l]
        zl = z0 + invnormal(.025)
        zu = z0 + invnormal(.975)
        CB[l,1] = pr_q(v, normal(z0 + zl/(1 - a*zl)))
        CB[l,2] = pr_q(v, normal(z0 + zu/(1 - a*zu)))
        r0 = sum(v :<= 0)/n
        if (r0 == 0 | r0 == 1) PB[l] = 0
        else {
            w = invnormal(r0) - z0
            q = normal(w/(1 + a*w) - z0)
            PB[l] = min((1, 2*min((q, 1 - q))))
        }
    }
    pr_ck(tag + ": e(boot_ci_bca) = the BCa interval by hand", pr_cols("W_boot_ci_bca", bn), CB', td, 3)
    pr_ck(tag + ": table interval (bootcitype(bca)) = the same", pr_tab(bn, (5,6)), CB, td, 3)
    pr_ck(tag + ": e(boot_p_bca) = the BCa p-value by hand", pr_cols("W_boot_p_bca", bn), PB', td, 3)
    pr_ck(tag + ": table p = the same", pr_tab(bn, 4), PB, td, 3)
    pr_ck(tag + ": table se = sd of the draws", pr_tab(bn, 2), S[,1], td, 3)
}
// the saved assignments of randinf(shuffle): one onset column per unit, and every reassignment keeps the
// observed number of units at each onset (never treated = missing)
void pr_olaw(string scalar tag, real scalar G, real scalar reps)
{
    external real colvector PR_REP
    external real matrix PR_X
    real rowvector x0
    real colvector lev
    real matrix cnt, c0, c1
    real scalar l
    pr_ck(tag + ": file rows = reassignments + the observed row", rows(PR_X), reps + 1, 0, 4)
    pr_ck(tag + ": one onset column per unit", cols(PR_X), G, 0, 4)
    x0 = pr_row(PR_X, 0)
    cnt = J(0, 0, .)
    lev = J(0, 1, .)
    if (cols(x0) > 0) {
        lev = uniqrows(x0')
        cnt = J(rows(PR_X), rows(lev), .)
        for (l=1; l<=rows(lev); l++) cnt[, l] = rowsum(PR_X :== lev[l])
    }
    pr_ck(tag + ": onset levels in the observed row (4, 6, never)", rows(lev), 3, 0, 4)
    c0 = pr_row(cnt, 0)
    c1 = (rows(cnt) > 0 & rows(cnt) == rows(PR_REP) ? cnt[selectindex(PR_REP :> 0), ] : J(0, 0, .))
    pr_ck(tag + ": every reassignment keeps the observed count at each onset", c1, (cols(c0) ? J(reps, 1, c0) : J(reps, 3, .)), 0, 4)
}
// randinf(shuffle), coefficient draws: p-values, shift interval, sd
void pr_ri(string scalar tag, real scalar reps, real scalar td)
{
    external real matrix PR_D
    string rowvector bn
    real matrix D, P, CI
    real rowvector b
    bn = pr_bn()
    D = pr_done(PR_D)
    b = pr_row(PR_D, 0)
    pr_ck(tag + ": completed draws in the file", rows(D), reps, 0, 4)
    pr_ck(tag + ": e(ri_completed)", st_numscalar("W_ri_completed"), reps, 0, 4)
    pr_ck(tag + ": e(ri_failed)", st_numscalar("W_ri_failed"), 0, 0, 4)
    P = pr_pp(D, b)
    pr_ck(tag + ": e(ri_p) = equal-tailed add-one p", pr_cols("W_ri_p", bn), P[1,], td, 3)
    pr_ck(tag + ": table p = the same", pr_tab(bn, 4), P[1,]', td, 3)
    pr_ck(tag + ": e(ri_p_lo) = add-one lower-tail share", pr_cols("W_ri_p_lo", bn), P[2,], td, 3)
    pr_ck(tag + ": e(ri_p_hi) = add-one upper-tail share", pr_cols("W_ri_p_hi", bn), P[3,], td, 3)
    CI = pr_shift(D, b, 95, J(1, cols(bn), 1))
    pr_ck(tag + ": e(ri_ci) = shift interval", pr_cols("W_ri_ci", bn), CI, td, 3)
    pr_ck(tag + ": table interval = the same", pr_tab(bn, (5,6)), CI', td, 3)
    pr_ck(tag + ": e(ri_sd) = sd of the draws", pr_cols("W_ri_sd", bn), (rows(D) > 1 ? sqrt(diagonal(variance(D)))' : J(1, cols(bn), .)), td, 3)
}
// ritstat: p-values and interval on the t-ratio draws (coefficient draw / its own analytic se)
void pr_rit(string scalar tag, real scalar reps, real scalar td)
{
    external real matrix PR_D, PR_S
    string rowvector bn
    real matrix D, SD, T, P, CI
    real rowvector b, se
    bn = pr_bn()
    D = pr_done(PR_D)
    SD = pr_done(PR_S)
    b = pr_row(PR_D, 0)
    se = pr_row(PR_S, 0)
    pr_ck(tag + ": completed draws in the file", rows(D), reps, 0, 4)
    pr_ck(tag + ": e(ri_completed)", st_numscalar("W_ri_completed"), reps, 0, 4)
    pr_ck(tag + ": e(ri_failed)", st_numscalar("W_ri_failed"), 0, 0, 4)
    T = J(0, 0, .)
    if (rows(D) > 0 & rows(SD) == rows(D) & cols(SD) == cols(D) & cols(se) == cols(b)) T = D :/ SD
    P = pr_pp(T, (cols(se) == cols(b) ? b :/ se : J(1, 0, .)))
    pr_ck(tag + ": e(ri_p) = equal-tailed add-one p on the t-ratio draws", pr_cols("W_ri_p", bn), P[1,], td, 3)
    pr_ck(tag + ": table p = the same", pr_tab(bn, 4), P[1,]', td, 3)
    pr_far(tag + ": that p is not the p of the coefficient draws", P[1,], pr_pp(D, b)[1,], .5/(reps + 1))
    CI = pr_shift(T, (cols(se) == cols(b) ? b : J(1, 0, .)), 95, se)
    pr_ck(tag + ": e(ri_ci) = estimate - t quantiles x the observed analytic se", pr_cols("W_ri_ci", bn), CI, td, 3)
    pr_ck(tag + ": table interval = the same", pr_tab(bn, (5,6)), CI', td, 3)
}
end

* ---------------------------------------------------------------------------------------------
* pr_orc: the oracle fit (no wooldid code). Data in memory: ycnt id t, the cohort ivar() (default coh),
* the onset gvar() (default ttre), the cluster cl() (default id).
*   Cells: with esf (a fixed reference period ref()), every treated cohort-by-period cell except the
*   reference; otherwise (pooled reference) the cells from pre() periods before onset on, the first
*   period excepted. Fit: ppmlhdfe ycnt ib0.cell_ [pw], absorb(ivar t id) vce(cluster cl) tol(1e-12).
*   Leaves Mata PR_B PR_V (cell coefficients by name) and PR_C (cell, relative period, weight sum over
*   the rows ppmlhdfe KEPT, weight sum over all rows), and scalars orc_N orc_G (ppmlhdfe's N and clusters),
*   orc_celldrop (rows of treated cells that ppmlhdfe dropped), orc_nomit (cell dummies it omitted).
*   Rows with a missing or zero weight are not in the fit (a cluster a replication did not draw).
* ---------------------------------------------------------------------------------------------
cap program drop pr_orc
program define pr_orc
    syntax varname [pw] [if] [, ivar(varname) gvar(varname) cl(varname) esf ref(integer -1) pre(integer 0)]
    marksample touse
    if "`ivar'" == "" local ivar coh
    if "`gvar'" == "" local gvar ttre
    if "`cl'" == "" local cl id
    preserve
    qui keep if `touse'
    tempvar wv
    if "`weight'" != "" gen double `wv' `exp'
    else gen double `wv' = 1
    qui drop if `wv' == 0 | missing(`wv')
    gen double rel_ = t - `gvar'
    if "`esf'" != "" gen byte incell_ = `gvar' < . & rel_ != `ref'
    else {
        qui sum t
        gen byte incell_ = `gvar' < . & rel_ >= -`pre' & t > r(min)
    }
    qui egen long cell_ = group(`ivar' t) if incell_
    qui replace cell_ = 0 if !incell_
    qui sum cell_
    local K = r(max)
    qui ppmlhdfe `varlist' ib0.cell_ [`weight' `exp'], absorb(`ivar' t id) vce(cluster `cl') tol(1e-12)
    scalar orc_N = e(N)
    scalar orc_G = e(N_clust)
    gen byte es_ = e(sample)
    matrix orc_bfull = e(b)
    matrix orc_Vfull = e(V)
    qui count if incell_ & !es_
    scalar orc_celldrop = r(N)
    qui keep if incell_
    gen double Wes_ = `wv' * es_
    collapse (sum) W_ = Wes_ Wall_ = `wv' (first) rel_, by(cell_)
    sort cell_
    mata: PR_C = st_data(., "cell_ rel_ W_ Wall_")
    mata: pr_grab(`K')
    restore
end
* pr_ecopy: copy the e() results of the wooldid run just made, before any oracle fit overwrites e().
* A result the run did not post is left absent (matrix) or missing (scalar), which fails its comparisons.
cap program drop pr_ecopy
program define pr_ecopy
    foreach m in b V wdidmainresults bootdist boot_p_percentile boot_ci_percentile boot_accel boot_z0 boot_ci_bca boot_p_bca ridist_b ri_p ri_p_lo ri_p_hi ri_ci ri_sd {
        cap matrix drop W_`m'
        cap matrix W_`m' = e(`m')
    }
    foreach s in N N_dropped N_clust boot_completed boot_failed boot_jk_completed ri_completed ri_failed {
        scalar W_`s' = e(`s')
    }
end
* pr_take: move the file wooldid just saved in the working directory to a tempfile and read it into Mata
* (pref = the prefix of its draw columns: w_ or onset_; hasse = 1 when it carries se_ columns)
cap program drop pr_take
program define pr_take
    args fn pref hasse
    tempfile tf
    copy "`fn'.dta" `tf'
    erase "`fn'.dta"
    preserve
    qui use `tf', clear
    mata: pr_getfile("`pref'", `hasse')
    restore
end
* pr_breplay r cl "oracle options" [w]: bootstrap replication r by hand, pweights = [w x] the saved
* multiplier of the row's cluster; leaves PR_EST, PR_SE
cap program drop pr_breplay
program define pr_breplay
    args r cl oopts uw
    cap drop wrep_
    mata: pr_putw(`r', "`cl'", "wrep_")
    if "`uw'" != "" qui replace wrep_ = wrep_ * `uw'
    pr_orc ycnt [pw = wrep_], `oopts' cl(`cl')
    mata: pr_agg(3)
end
* pr_preplay r "oracle options": reassignment r by hand, each unit takes its saved onset and the onset
* cohort is rebuilt from it; leaves PR_EST, PR_SE
cap program drop pr_preplay
program define pr_preplay
    args r oopts
    cap drop ttre_r
    cap drop coh_r
    mata: pr_putw(`r', "id", "ttre_r")
    gen double coh_r = cond(ttre_r < ., ttre_r, 99)
    pr_orc ycnt, `oopts' gvar(ttre_r) ivar(coh_r)
    mata: pr_agg(3)
end
* pr_nlev v: r(n) = number of distinct values of v
cap program drop pr_nlev
program define pr_nlev, rclass
    args v
    tempvar tg
    qui egen byte `tg' = tag(`v')
    qui count if `tg'
    return scalar n = r(N)
end

timer clear
timer on 1
local specA "att fe(id) cluster(id) poisson esfixedbaseperiod espre(3) espost(2) regtol(12)"

* ---- L1. bootstrap(standard): 40 replications (n*p whole: the interval averages two order statistics)
timer on 2
cap noi {
    set seed 20261111
    pr_panel, attrit(.08)
    pr_nlev id
    local G = r(n)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, `specA' bootstrap(standard) reps(40) rseed(4242) bootsave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws w_ 0
    mata: pr_wlaw("L1", 0, `G', 40, `TD')
    foreach r in 0 1 20 40 {
        pr_breplay `r' id "esf"
        mata: pr_ck("L1 rep `r': every row has a multiplier", st_numscalar("pr_nomatch"), 0, 0, 4)
        mata: pr_rep("L1 rep `r'", `r', `TB', "W_bootdist")
    }
    mata: pr_boot("L1", 40, `TD')
}
mata: pr_close("L1 bootstrap(standard)", `=_rc', 411)
timer off 2

* ---- L2. bootstrap(bayes): 50 replications (n*p not whole: the interval takes one order statistic)
timer on 3
cap noi {
    set seed 20261111
    pr_panel, attrit(.08)
    pr_nlev id
    local G = r(n)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, `specA' bootstrap(bayes) reps(50) rseed(4243) bootsave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws w_ 0
    mata: pr_wlaw("L2", 1, `G', 50, `TD')
    foreach r in 0 1 25 50 {
        pr_breplay `r' id "esf"
        mata: pr_ck("L2 rep `r': every row has a multiplier", st_numscalar("pr_nomatch"), 0, 0, 4)
        mata: pr_rep("L2 rep `r'", `r', `TB', "W_bootdist")
    }
    mata: pr_boot("L2", 50, `TD')
}
mata: pr_close("L2 bootstrap(bayes)", `=_rc', 421)
timer off 3

* ---- L3. cluster(state), bootcitype(bca): 20 states of 10 units, pooled reference
timer on 4
cap noi {
    set seed 606
    pr_panel, states(20)
    pr_nlev st
    local G = r(n)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, att fe(id) cluster(st) poisson espre(2) espost(2) regtol(12) bootstrap(standard) reps(40) rseed(31) bootcitype(bca) bootsave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws w_ 0
    mata: pr_ck("L3 e(N_clust) = the number of states", st_numscalar("W_N_clust"), `G', 0, 4)
    mata: pr_wlaw("L3", 0, `G', 40, `TD')
    foreach r in 0 1 20 40 {
        pr_breplay `r' st "pre(2)"
        mata: pr_ck("L3 rep `r': every row has a multiplier", st_numscalar("pr_nomatch"), 0, 0, 4)
        mata: pr_rep("L3 rep `r'", `r', `TB', "W_bootdist")
    }
    * the delete-one-state jackknife by hand
    mata: PR_JK = J(0, 0, .)
    scalar jk_nomit = 0
    qui levelsof st, local(sts)
    foreach g of local sts {
        pr_orc ycnt if st != `g', pre(2) cl(st)
        mata: pr_agg(3); PR_JK = (rows(PR_JK) ? PR_JK \ PR_EST : PR_EST)
        scalar jk_nomit = max(jk_nomit, orc_nomit)
    }
    mata: pr_ck("L3 jackknife: the oracle omitted no cell dummy", st_numscalar("jk_nomit"), 0, 0, 4)
    mata: pr_bca("L3", 40, `G', `TD', `TA')
}
mata: pr_close("L3 cluster(st) bca", `=_rc', 183)
timer off 4

* ---- L4. user pweights inside the pairs bootstrap
timer on 5
cap noi {
    set seed 20261111
    pr_panel, attrit(.08)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre [pw = w], `specA' bootstrap(standard) reps(30) rseed(99) bootsave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws w_ 0
    mata: pr_ck("L4 e(boot_completed)", st_numscalar("W_boot_completed"), 30, 0, 4)
    mata: pr_ck("L4 e(boot_failed)", st_numscalar("W_boot_failed"), 0, 0, 4)
    foreach r in 0 17 {
        pr_breplay `r' id "esf" w
        mata: pr_ck("L4 rep `r': every row has a multiplier", st_numscalar("pr_nomatch"), 0, 0, 4)
        mata: pr_rep("L4 rep `r' (pw = w x multiplicity)", `r', `TB', "W_bootdist")
    }
    * the wrong alternative: the multiplicity alone
    pr_breplay 17 id "esf"
    mata: pr_far("L4 rep 17: the user weight matters (multiplicity alone is elsewhere)", pr_row(PR_D, 17), PR_EST, 1e-4)
}
mata: pr_close("L4 pweights in the bootstrap", `=_rc', 36)
timer off 5

* ---- L5. a low-mean count: ppmlhdfe drops the units that are zero throughout
timer on 6
cap noi {
    set seed 5150
    pr_panel, units(240) base(-1.5)
    bys id: egen double ysum_ = total(ycnt)
    sort id t
    qui count if ysum_ == 0
    local nzero = r(N)
    qui count
    local nall = r(N)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, `specA' bootstrap(standard) reps(30) rseed(11) bootsave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws w_ 0
    * the oracle on the observed data
    pr_orc ycnt, esf
    mata: pr_ck("L5 the oracle omitted no cell dummy", st_numscalar("orc_nomit"), 0, 0, 4)
    mata: pr_ck("L5 design: ppmlhdfe drops rows inside treated cells", st_numscalar("orc_celldrop") > 0, 1, 0, 4)
    mata: pr_ck("L5 ppmlhdfe drops exactly the rows of the all-zero units", `nall' - st_numscalar("orc_N"), `nzero', 0, 4)
    mata: pr_ck("L5 e(N) = ppmlhdfe's N", st_numscalar("W_N"), st_numscalar("orc_N"), 0, 4)
    mata: pr_ck("L5 e(N_dropped) = rows of the all-zero units", st_numscalar("W_N_dropped"), `nzero', 0, 4)
    mata: pr_ck("L5 e(N_clust) = ppmlhdfe's clusters", st_numscalar("W_N_clust"), st_numscalar("orc_G"), 0, 4)
    mata: pr_agg(3)
    mata: pr_ck("L5 e(b) = cell means weighted by the rows ppmlhdfe kept", pr_cols("W_b", pr_bn()), PR_EST, `TB', 1)
    mata: pr_agg(4)
    mata: pr_far("L5 e(b) is not the cell means weighted by all rows", pr_cols("W_b", pr_bn()), PR_EST, 1e-4)
    * only the retained clusters are resampled
    mata: pr_wlaw("L5", 0, st_numscalar("orc_G"), 30, `TD')
    mata: pr_ck("L5 e(boot_completed)", st_numscalar("W_boot_completed"), 30, 0, 4)
    mata: pr_ck("L5 e(boot_failed)", st_numscalar("W_boot_failed"), 0, 0, 4)
    pr_breplay 9 id "esf"
    mata: pr_ck("L5 rep 9: the rows without a multiplier are the rows of the all-zero units", st_numscalar("pr_nomatch"), `nzero', 0, 4)
    qui count if missing(wrep_) != (ysum_ == 0)
    mata: pr_ck("L5 rep 9: rows where a multiplier and an all-zero unit disagree", `=r(N)', 0, 0, 4)
    mata: pr_rep("L5 rep 9", 9, `TB', "W_bootdist")
}
mata: pr_close("L5 low-mean count", `=_rc', 288)
timer off 6

* ---- L6. randinf(shuffle), coefficient draws
timer on 7
cap noi {
    set seed 20261111
    pr_panel, attrit(.08)
    pr_nlev id
    local G = r(n)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, `specA' randinf(shuffle) reps(49) rseed(77) risave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws onset_ 0
    mata: pr_olaw("L6", `G', 49)
    foreach r in 0 1 25 49 {
        pr_preplay `r' "esf"
        mata: pr_ck("L6 rep `r': every unit has an onset column", st_numscalar("pr_nomatch"), 0, 0, 4)
        if `r' == 0 {
            qui count if ttre_r != ttre
            mata: pr_ck("L6 rep 0: rows whose saved onset is not the observed one", `=r(N)', 0, 0, 4)
        }
        else {
            qui count if ttre_r != ttre
            mata: pr_ck("L6 rep `r': the assignment moved (some row's onset changed)", `=r(N)' > 0, 1, 0, 4)
        }
        mata: pr_rep("L6 rep `r'", `r', `TB', "W_ridist_b")
    }
    mata: pr_ri("L6", 49, `TD')
}
mata: pr_close("L6 randinf(shuffle)", `=_rc', 287)
timer off 7

* ---- L7. ritstat: coefficient and analytic cluster se of each reassignment, p and interval on t-ratios
timer on 8
cap noi {
    set seed 20261111
    pr_panel, attrit(.08)
    cap erase orcpr_draws.dta
    wooldid ycnt coh t ttre, `specA' randinf(shuffle) reps(49) rseed(79) ritstat risave(orcpr_draws, replace)
    pr_ecopy
    pr_take orcpr_draws onset_ 1
    foreach r in 0 1 30 {
        pr_preplay `r' "esf"
        mata: pr_ck("L7 rep `r': every unit has an onset column", st_numscalar("pr_nomatch"), 0, 0, 4)
        mata: pr_rep("L7 rep `r'", `r', `TB', "W_ridist_b")
        mata: pr_ck("L7 rep `r': saved se = the analytic cluster se rebuilt by hand", pr_row(PR_S, `r'), PR_SE, `TS', 2)
        if `r' == 0 {
            mata: pr_ck("L7 table se = the analytic cluster se rebuilt by hand", pr_tab(pr_bn(), 2), PR_SE', `TS', 2)
            mata: pr_ck("L7 table t = estimate / se, both by hand", pr_tab(pr_bn(), 3), (PR_EST :/ PR_SE)', `TS', 2)
        }
    }
    mata: pr_rit("L7", 49, `TD')
}
mata: pr_close("L7 ritstat", `=_rc', 131)
timer off 8

cap erase orcpr_draws.dta
timer off 1
timer list
local secs = r(t1)
mata: printf("ORACLE_PR worst differences: estimates %8.1e, se (relative) %8.1e, from the draws %8.1e, acceleration %8.1e\n", PR_MXALL[1], PR_MXALL[2], PR_MXALL[3], PR_MXALL[5])
mata: st_local("ncmp", strofreal(PR_N)); st_local("fails", strofreal(PR_F))
if `ncmp' < `MINCMP' {
    dis as error "FAIL: `ncmp' comparisons made, at least `MINCMP' expected"
    local ++fails
}
dis "ORACLE_PR comparisons=`ncmp' seconds=" %5.0f `secs'
if `fails' == 0 dis "ORACLE_PR_ALL_PASS"
else dis as error "ORACLE_PR_FAILS=`fails'"
exit, clear

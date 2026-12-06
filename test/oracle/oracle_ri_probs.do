* oracle_ri_probs.do - self-checking oracle for wooldid's  randinf(probabilities) riprobs()
* ====================================================================================================
* WHAT IT CHECKS.  The help documents an assignment law: each cluster's onset is drawn from the
* probabilities riprobs() gives that cluster over the onset levels the first group lists (levels in
* the order the user lists them, "." = never-treated, one (clustervalue p p ...) group per cluster,
* each row summing to 1).  This file checks that wooldid draws from exactly that law and that the
* reported p-values and intervals are the documented functions of the draws:
*   - the draws stored by risave() equal a HAND REPLAY from the seed (exact, cluster by cluster);
*   - e(ri_seed) / e(ri_rngstate) are the seed and the state right after -set seed-;
*   - no draw lands on a zero-probability level; e(ri_npossible) = product of the support sizes;
*   - the onset frequencies match the stated probabilities (chi-squared, per cluster and pooled by
*     probability type), and the same statistic REJECTS two deliberately wrong keyings (rows paired
*     with clusters by list position; columns paired with the levels in sorted order), so the
*     frequency check is not vacuous;
*   - draws are independent across clusters (variance of the number treated) and across replications;
*   - every replication completed (a dropped replication would condition the law);
*   - the estimates of every replication equal a closed-form estimator at that assignment, and the
*     closed form equals a plain dummy-variable regression (areg);
*   - e(ri_p) and the printed p column equal the two-sided equal-tailed add-one p-value computed
*     from the reference's own estimates at the hand-replayed assignments;
*   - e(ri_ci) is "estimate minus the k-th largest and k-th smallest draw", k = floor(a/2 (R + 1)),
*     an endpoint whose draw ties the estimate exactly 0, left blank exactly for the rows whose
*     central band of draws (the equal-tailed quantiles) excludes 0 (the run-time caution states
*     that rule);
*   - a row not summing to 1, a missing cluster group and a missing onset level are refused;
*   - with clusters coarser than i (i = the unit, each unit inside one cluster) the same law, replay,
*     estimates, p-values and intervals hold, nothing is rebuilt (e(ri_irebuilt) = 0), and the
*     reference equals a dummy regression with one dummy per treated unit and period.
*
* THE REFERENCE CONTAINS NO WOOLDID CODE.  Everything on the reference side is the Mata and Stata
* code in this file (op_*): the replay, the estimator, the p-value, the quantile, the chi-squared.
* wooldid is called only through its public interface; its risave() file and e() results are the
* objects compared.  Two conventions of the replay are read from the code, not from the help, because
* the help documents the law and not the algorithm: draws are taken replication by replication,
* clusters in ascending numeric order, one runiform() per cluster, inverse CDF over the levels in the
* order the user listed them.  A replay FAIL with the frequency checks passing would therefore be a
* finding about the algorithm; a frequency FAIL is a finding about the law.
*
* DESIGNS (built here from fixed seeds; ordinary data).
*   A: 60 states (ids 7, 14, ..., 420; 2-4 units each), 7 periods, onsets 4 / 6 / never, a real
*      effect.  Five probability types, interleaved at random over the states: (.3 .3 .4),
*      (.1 .2 .7), (.25 .15 .6), ineligible (0 0 1), phase-in (.5 .5 0).  The observed assignment is
*      itself a draw from the design.  riprobs() lists the levels as (6 . 4) and the clusters in
*      scrambled order.  299 replications.
*   B: 40 states (ids 1-40, 3 units each), 6 periods, onsets 3 / 5 / never, no effect.  Two types:
*      (.25 .25 .5) and (.3333333 .3333333 .3333334).  Canonical spec order.  149 replications.
*   D: 40 states (ids 1003, 1006, ..., 1120; 3 units each), 7 periods, onsets 4 / 6 / never, a real
*      effect.  Polarised lottery: odd states (.45 .45 .1), even states (.05 .05 .9); levels listed
*      as (. 4 6).  99 replications.  Here the draws of the post-treatment rows sit far from zero,
*      so this run exercises the blank-interval rule on both sides.
*   C: three specs the help rules out, on the data of B.
*   E: 40 states (ids 2, 4, ..., 80; 3 units each), 7 periods, onsets 4 / 6 / never, a real effect,
*      i = the unit and cluster(st), so each level of i lies inside one cluster.  Two types:
*      (.3 .3 .4) and (.15 .15 .7); levels listed as (4 . 6).  99 replications.
*   Command shape:  wooldid y coh t ttre, att cluster(st) fe(id) esprelength() espostlength()
*                   randinf(probabilities) riprobs() reps() rseed() risave()
*                   (run E: wooldid y id t ttre, att cluster(st) ..., with no fe())
*
* WHAT IT DOES NOT CHECK.  (1) The code compares each uniform with the cumulative probability plus
* 1e-12, so every level's probability is off by at most 1e-12 and a first-listed level of probability
* zero can be drawn with probability 1e-12 per draw; the replay here uses no such cushion, and a
* difference of that size cannot be seen in a run.  (2) Rows within 1e-6 of summing to 1 are accepted
* and rescaled; the replay rescales too.  (3) Coverage of the interval (see the note below).
*
* TOLERANCES.  replay, seed, support, file layout: exact.  estimates and intervals: 1e-9 (absolute).
* p-values: 1e-12.  e(ri_npossible): 1e-10 (relative).  frequency chi-squared: pass when p >= .001;
* the two wrong keyings must be rejected at p < 1e-6.  variance of the number treated: inside the
* central 99.9% range of chi2(R-1)/(R-1).  serial independence: |z| < 3.2905 (two-sided .001).
* The statistical thresholds were fixed before any result was seen.  Each run's seeds were set once
* and never changed; run D was added after A and B had run, to exercise the blank-interval rule.
*
* NOT A CHECK, BUT PRINTED.  Each run prints the centre of the draws of the att row.  With unequal
* probabilities and a real effect it is not zero (runs A and D), which displaces the shift interval
* toward zero.  The checks here are of the documented functions only, and they pass regardless.
*
* RUN.  stata-mp -e do oracle_ri_probs.do   (about two minutes on one processor).  The build is the
* file named by the global ORACLE_ADO when set, else the repo's wooldidinstall/wooldid.ado (run from test/oracle/).  Prints one line per
* check (starting "ok" or "FAIL" at column 1) and ends with one sentinel line at column 1: the
* prefix ORACLE_RI_PROBS_ followed by ALL_PASS, or by FAILS=<n>.  The sentinel is assembled at run
* time and is not spelled out anywhere in this file, so the log holds it only where it is printed.
* Leaves no file behind except its log (the four risave() files are erased).
* ====================================================================================================
clear all
set more off
cap set processors 1
version 16
set linesize 200
timer clear 99
timer on 99
scalar OP_NFAIL = 0
scalar OP_NCHK = 0
if `"$ORACLE_ADO"' == "" global ORACLE_ADO "../../wooldidinstall/wooldid.ado"

* ---------------------------------------------------------------------------------------------------
* the reference (no wooldid code)
* ---------------------------------------------------------------------------------------------------
mata:
// one line per check
void op_chk(string scalar name, real scalar pass, string scalar detail)
{
    st_numscalar("OP_NCHK", st_numscalar("OP_NCHK") + 1)
    if (pass == 1) printf("ok   %s | %s\n", name, detail)
    else {
        st_numscalar("OP_NFAIL", st_numscalar("OP_NFAIL") + 1)
        printf("FAIL %s | %s\n", name, detail)
    }
}
// largest absolute difference; missing when the shapes differ or either side has a missing
real scalar op_maxd(real matrix a, real matrix b)
{
    if (rows(a) != rows(b) | cols(a) != cols(b)) return(.)
    if (hasmissing(a) | hasmissing(b)) return(.)
    return(max(abs(a - b)))
}
// hand replay of the design draws from the current RNG state: replication by replication, clusters
// in the row order of P (ascending cluster value), one uniform per cluster, inverse CDF over the
// levels in the order of lvl.  P[c,k] = Pr(cluster c draws level lvl[k]); rows are scaled to sum to 1
real matrix op_replay(real matrix P, real rowvector lvl, real scalar R)
{
    real scalar C, K, r, c, u
    real rowvector cum
    real matrix A
    C = rows(P); K = cols(P); A = J(R, C, .)
    for (r = 1; r <= R; r++) {
        for (c = 1; c <= C; c++) {
            u = runiform(1, 1)
            cum = runningsum(P[c, .] :/ sum(P[c, .]))
            A[r, c] = lvl[1 + sum(u :> cum[|1 \ K - 1|])]
        }
    }
    return(A)
}
// counts of each level per cluster (C x K), last column = draws that are none of the levels
real matrix op_counts(real matrix A, real rowvector lvl)
{
    real scalar C, K, c, k
    real matrix O
    C = cols(A); K = cols(lvl); O = J(C, K + 1, 0)
    for (c = 1; c <= C; c++) {
        for (k = 1; k <= K; k++) O[c, k] = (lvl[k] >= . ? sum(A[., c] :>= .) : sum(A[., c] :== lvl[k]))
        O[c, K + 1] = rows(A) - sum(O[c, (1..K)])
    }
    return(O)
}
// Pearson goodness of fit of counts O (G x K) to probabilities P (G x K) with nd draws per row:
// returns (chi2, df, number of draws on cells with probability 0)
real rowvector op_gof(real matrix O, real matrix P, real colvector nd)
{
    real matrix E, D, pos
    pos = P :> 0
    E = P :* nd
    D = editmissing(((O - E):^2) :/ E, 0) :* pos
    return((sum(D), sum(rowsum(pos) :- 1), sum(O :* (1 :- pos))))
}
// closed-form estimator on cluster sums of a balanced panel (Ys: C x T sums of y, n: units per
// cluster, g: onset per cluster, missing = never).  Model: y on unit effects, period effects and one
// dummy per (onset cohort, period) for every period t >= max(onset - P, 2).  Period effects come
// from the rows without a dummy; a cell's coefficient is its cohort mean net of the period effect
// and of the cohort's average over its dummy-free periods.  Returns (att, pooled pre-treatment,
// horizons -P..-1, horizons 0..K-1), each a unit-count-weighted mean of cell coefficients
real rowvector op_est(real matrix Ys, real colvector n, real colvector g, real scalar P, real scalar K)
{
    real scalar T, G, j, t, h
    real colvector lev, sel, d, rhs, lam, Ng, cutg
    real rowvector num, den, dev
    real matrix A, M, Yb
    T = cols(Ys)
    lev = uniqrows(select(g, g :< .)) \ .
    G = rows(lev)
    A = J(T, T, 0); rhs = J(T, 1, 0); Yb = J(G, T, 0); Ng = J(G, 1, 0); cutg = J(G, 1, T + 1)
    for (j = 1; j <= G; j++) {
        sel = (lev[j] >= . ? (g :>= .) : (g :== lev[j]))
        if (!any(sel)) continue
        Ng[j] = sum(select(n, sel))
        Yb[j, .] = colsum(select(Ys, sel)) :/ Ng[j]
        if (lev[j] < .) cutg[j] = max((lev[j] - P, 2))
        d = ((1::T) :< cutg[j])
        M = diag(d) - (d*d') :/ sum(d)
        A = A + Ng[j] :* M
        rhs = rhs + Ng[j] :* (M*Yb[j, .]')
    }
    lam = pinv(A)*rhs
    num = J(1, 2 + P + K, 0); den = num
    for (j = 1; j <= G; j++) {
        if (lev[j] >= . | Ng[j] == 0) continue
        dev = Yb[j, .] - lam'
        dev = dev :- mean(dev[|1 \ cutg[j] - 1|]')
        for (t = cutg[j]; t <= T; t++) {
            h = t - lev[j]
            if (h >= 0) {
                num[1] = num[1] + Ng[j]*dev[t]; den[1] = den[1] + Ng[j]
            }
            else {
                num[2] = num[2] + Ng[j]*dev[t]; den[2] = den[2] + Ng[j]
            }
            if (h >= -P & h < K) {
                num[3 + P + h] = num[3 + P + h] + Ng[j]*dev[t]; den[3 + P + h] = den[3 + P + h] + Ng[j]
            }
        }
    }
    return(num :/ den)
}
// two-sided equal-tailed p-value with the observed statistic counted once:
// p = min(1, 2*min(L, U)), L = (1 + #{b_r <= b})/(R + 1), U = (1 + #{b_r >= b})/(R + 1)
real rowvector op_p(real matrix D, real rowvector b)
{
    real scalar R
    real rowvector lo, hi, p
    R = rows(D)
    lo = (1 :+ colsum(D :<= b)) :/ (R + 1)
    hi = (1 :+ colsum(D :>= b)) :/ (R + 1)
    p = 2 :* colmin(lo \ hi)
    return(p :* (p :< 1) + (p :>= 1))
}
// order-statistic quantile of a sorted vector: x = n*pr; integer x: mean of order statistics x and
// x + 1; otherwise order statistic ceil(x)
real scalar op_q(real colvector s, real scalar pr)
{
    real scalar n, x
    n = rows(s); x = n*pr
    if (x == floor(x) & x >= 1) return((s[x] + s[min((x + 1, n))])/2)
    return(s[max((min((ceil(x), n)), 1))])
}
// shift interval: rows = estimate - the k-th largest draw, estimate - the k-th smallest draw (k =
// floor(al (R + 1)), al (R + 1) within 1e-9 of a whole number counting as it; missing at k = 0; an
// endpoint whose draw ties the estimate within 1e-12 of it, relative, is 0), then the equal-tailed lower
// and upper quantiles, which decide whether the central band excludes 0
real matrix op_ci(real matrix D, real rowvector b, real scalar level)
{
    real scalar j, al, n, k, x, tl
    real colvector s
    real matrix out
    al = (100 - level)/200; out = J(4, cols(D), .)
    n = rows(D); x = al*(n + 1)
    k = (abs(x - round(x)) < 1e-9 ? round(x) : floor(x))
    for (j = 1; j <= cols(D); j++) {
        s = sort(D[., j], 1)
        out[3, j] = op_q(s, al); out[4, j] = op_q(s, 1 - al)
        if (k >= 1) {
            tl = 1e-12*abs(b[j])
            out[1, j] = (abs(s[n + 1 - k] - b[j]) <= tl ? 0 : b[j] - s[n + 1 - k])
            out[2, j] = (abs(s[k] - b[j]) <= tl ? 0 : b[j] - s[k])
        }
    }
    return(out)
}
// write a cluster-level onset vector to a variable of the data in memory
void op_putons(string scalar vn, string scalar cv, real colvector cl, real colvector a)
{
    real colvector s, v
    real scalar c
    s = st_data(., cv); v = J(rows(s), 1, .)
    for (c = 1; c <= rows(cl); c++) v[selectindex(s :== cl[c])] = J(sum(s :== cl[c]), 1, a[c])
    st_store(., vn, v)
}
// all the comparisons of one run.  tg = label; cl = cluster values ascending; P = design (C x K, in
// the order of lvl); g = observed onsets; Ys, n = cluster sums; A = hand replay (R x C); rep, Asave,
// Bsave = the risave() file (_rep, onset columns in the order of cl, coefficient columns);
// Pp, Kk = esprelength, espostlength.  wooldid's e() results are read from the Stata matrices
// OPb OPdist OPp OPci OPtab and the scalars OPnposs OPcompl OPfailed
void op_checks(string scalar tg, real colvector cl, real matrix P, real rowvector lvl, real colvector g,
               real matrix Ys, real colvector n, real matrix A, real colvector rep, real matrix Asave,
               real matrix Bsave, real scalar R, real scalar Pp, real scalar Kk)
{
    real scalar C, K, ok, nm, noff, np, npw, s, kn, vr, lo, hi, np2, z, d1, d2, d3, d4, m, tol
    real rowvector x, ob, po, pw, pt, q, blo, blw
    real colvector sel, nd, tr, ptr, ag, keep
    real matrix Pn, S, O, U, Op, Ds, Dr, ci, cw
    C = rows(cl); K = cols(lvl); tol = 1e-9
    Pn = P :/ rowsum(P)
    // --- file layout and the observed row
    ok = (rows(rep) == R + 1 & cols(Asave) == C)
    if (ok) ok = all(rep :== (0::R))
    op_chk(tg + " risave() file: one row per replication plus row 0, one onset column per cluster", ok, sprintf("%g rows, %g onset columns; expected %g and %g", rows(rep), cols(Asave), R + 1, C))
    if (!ok) return
    op_chk(tg + " risave() row 0 holds the observed onsets", all(Asave[1, .]' :== g), sprintf("%g of %g clusters differ", sum(Asave[1, .]' :!= g), C))
    S = Asave[|2, 1 \ R + 1, C|]
    op_chk(tg + " every replication completed, so no assignment was dropped from the law", st_numscalar("OPcompl") == R & st_numscalar("OPfailed") == 0, sprintf("completed %g of %g, failed %g", st_numscalar("OPcompl"), R, st_numscalar("OPfailed")))
    // --- exact replay
    nm = sum(S :!= A)
    op_chk(tg + " stored draws = hand replay from the seed (exact)", nm == 0, sprintf("%g of %g cluster-draws differ", nm, R*C))
    // --- support
    O = op_counts(S, lvl)
    noff = sum(O[|1, 1 \ C, K|] :* (Pn :<= 0)) + sum(O[., K + 1])
    op_chk(tg + " no draw on a zero-probability or unlisted level", noff == 0, sprintf("%g such draws; %g design cells have probability 0", noff, sum(Pn :<= 0)))
    np = 1
    for (s = 1; s <= C; s++) np = np*sum(Pn[s, .] :> 0)
    npw = st_numscalar("OPnposs")
    op_chk(tg + " e(ri_npossible) = product of the clusters' support sizes", abs(npw/np - 1) < 1e-10, sprintf("wooldid %21.15e, hand %21.15e", npw, np))
    // --- frequencies against the stated probabilities
    x = op_gof(O[|1, 1 \ C, K|], Pn, J(C, 1, R))
    op_chk(tg + " frequencies per cluster match its own probabilities (chi2, p >= .001)", chi2tail(x[2], x[1]) >= .001 & x[3] == 0, sprintf("chi2(%g) = %7.2f, p = %6.4f, %g draws", x[2], x[1], chi2tail(x[2], x[1]), R*C))
    U = uniqrows(Pn); Op = J(rows(U), K, 0); nd = J(rows(U), 1, 0)
    for (s = 1; s <= rows(U); s++) {
        sel = (rowsum(Pn :== U[s, .]) :== K)
        Op[s, .] = colsum(select(O[|1, 1 \ C, K|], sel)); nd[s] = R*sum(sel)
    }
    x = op_gof(Op, U, nd)
    op_chk(tg + " frequencies pooled by probability type match (chi2, p >= .001)", chi2tail(x[2], x[1]) >= .001 & x[3] == 0, sprintf("chi2(%g) = %7.2f, p = %6.4f, %g types", x[2], x[1], chi2tail(x[2], x[1]), rows(U)))
    printf("     %s realised shares by type (rows: type; columns: design then realised, levels in the listed order)\n", tg)
    (U, Op :/ nd)
    // --- independence across clusters: the number treated per replication
    kn = selectindex(lvl :>= .)
    ptr = 1 :- Pn[., kn]
    tr = rowsum(S :< .)
    vr = variance(tr)/sum(ptr :* (1 :- ptr))
    lo = invchi2(R - 1, .0005)/(R - 1); hi = invchi2(R - 1, .9995)/(R - 1)
    op_chk(tg + " number treated per replication varies as independent draws imply", vr > lo & vr < hi, sprintf("variance ratio %6.4f (accept %5.3f to %5.3f); treated %g to %g, mean %6.3f, design mean %6.3f", vr, lo, hi, min(tr), max(tr), mean(tr), sum(ptr)))
    // --- independence across replications: agreement of non-overlapping consecutive pairs
    np2 = floor(R/2)
    ag = colsum(S[(1::np2)*2 :- 1, .] :== S[(1::np2)*2, .])'
    q = rowsum(Pn:^2)'
    keep = (q' :< 1)
    z = (sum(select(ag, keep)) - np2*sum(select(q', keep)))/sqrt(np2*sum(select((q :* (1 :- q))', keep)))
    op_chk(tg + " consecutive replications are independent (agreement rate, |z| < 3.2905)", abs(z) < 3.2905, sprintf("z = %6.3f over %g cluster-pairs", z, np2*sum(keep)))
    // --- estimates
    ob = op_est(Ys, n, g, Pp, Kk)
    m = cols(ob)
    Ds = J(R, m, .); Dr = Ds
    for (s = 1; s <= R; s++) {
        Ds[s, .] = op_est(Ys, n, S[s, .]', Pp, Kk)
        Dr[s, .] = op_est(Ys, n, A[s, .]', Pp, Kk)
    }
    d1 = op_maxd(st_matrix("OPb"), ob); d2 = op_maxd(Bsave[1, .], ob)
    op_chk(tg + " observed estimates = reference estimator (1e-9)", d1 < tol & d2 < tol, sprintf("max abs diff: e(b) %9.2e, file row 0 %9.2e, %g rows", d1, d2, m))
    d3 = op_maxd(Bsave[|2, 1 \ R + 1, m|], Ds); d4 = op_maxd(st_matrix("OPdist"), Ds)
    op_chk(tg + " every replication's estimates = reference estimator at its stored assignment (1e-9)", d3 < tol & d4 < tol, sprintf("max abs diff: file %9.2e, e(ridist_b) %9.2e, %g x %g", d3, d4, R, m))
    printf("     %s note (not a check): centre of the att draws %7.4f, sd %6.4f, z = %6.2f; observed att %7.4f\n", tg, mean(Ds[., 1]), sqrt(variance(Ds[., 1])), mean(Ds[., 1])/sqrt(variance(Ds[., 1])/R), ob[1])
    // --- p-values: the reference's own estimates at the hand-replayed assignments
    po = op_p(Dr, ob); pw = st_matrix("OPp"); pt = st_matrix("OPtab")[., 4]'
    d1 = op_maxd(pw, po); d2 = op_maxd(pt, po)
    op_chk(tg + " e(ri_p) and the printed p column = equal-tailed add-one p of the replayed draws (1e-12)", d1 < 1e-12 & d2 < 1e-12, sprintf("max abs diff %9.2e and %9.2e; p from %6.4f to %6.4f; floor 2/(R+1) = %6.4f", d1, d2, min(po), max(po), 2/(R + 1)))
    // --- shift intervals
    ci = op_ci(Dr, ob, 95); cw = st_matrix("OPci")
    blo = (ci[3, .] :> 0) :| (ci[4, .] :< 0)
    blw = (cw[1, .] :>= .) :| (cw[2, .] :>= .)
    op_chk(tg + " shift intervals are blank exactly where the central 95% band of the draws excludes 0", all(blo :== blw), sprintf("blank in wooldid: %g rows; band excludes 0: %g rows", sum(blw), sum(blo)))
    if (sum(!blo :& !blw) > 0) d1 = op_maxd(select(cw, !blo :& !blw), select(ci[|1, 1 \ 2, m|], !blo :& !blw))
    else d1 = .
    op_chk(tg + " e(ri_ci) = estimate minus the k-th most extreme replayed draws (1e-9)", d1 < tol, sprintf("max abs diff %9.2e over %g non-blank rows", d1, sum(!blo :& !blw)))
}
// the frequency statistic must reject wrong keyings (run A).  Pmis: rows paired with clusters by the
// position of the group in the spec; Pcol: columns paired with the levels in sorted order
void op_power(string scalar tg, real matrix S, real matrix Pmis, real matrix Pcol, real rowvector lvl)
{
    real scalar C, K, R, lp
    real rowvector x
    real matrix O
    C = cols(S); K = cols(lvl); R = rows(S)
    O = op_counts(S, lvl)
    O = O[|1, 1 \ C, K|]
    x = op_gof(O, Pmis :/ rowsum(Pmis), J(C, 1, R))
    lp = chi2tail(x[2], x[1])
    op_chk(tg + " the frequency test rejects probabilities paired with clusters by list position (p < 1e-6)", lp < 1e-6 | x[3] > 0, sprintf("chi2(%g) = %9.1f, p = %9.2e, %g draws on its zero cells", x[2], x[1], lp, x[3]))
    x = op_gof(O, Pcol :/ rowsum(Pcol), J(C, 1, R))
    lp = chi2tail(x[2], x[1])
    op_chk(tg + " the frequency test rejects probabilities paired with the levels in sorted order (p < 1e-6)", lp < 1e-6 | x[3] > 0, sprintf("chi2(%g) = %9.1f, p = %9.2e, %g draws on its zero cells", x[2], x[1], lp, x[3]))
}
end

* plain dummy-variable regression at the assignment held in variable `1' (missing = never), with
* P = `2' pre-treatment and K = `3' post-treatment horizons: leaves the row vector OP_RO
cap program drop op_dumreg
program define op_dumreg
    args onv P K
    tempvar cell
    tempname num den
    qui gen long `cell' = cond(`onv' < . & t >= max(`onv' - `P', 2), `onv'*100 + t, 0)
    qui areg y ib0.`cell' i.t, absorb(id)
    qui levelsof `cell' if `cell' > 0, local(cs)
    matrix `num' = J(1, 2 + `P' + `K', 0)
    matrix `den' = J(1, 2 + `P' + `K', 0)
    foreach c of local cs {
        qui count if `cell' == `c'
        local w = r(N)
        local h = mod(`c', 100) - floor(`c'/100)
        local j = cond(`h' >= 0, 1, 2)
        matrix `num'[1, `j'] = `num'[1, `j'] + `w'*_b[`c'.`cell']
        matrix `den'[1, `j'] = `den'[1, `j'] + `w'
        if `h' >= -`P' & `h' < `K' {
            local j = 3 + `P' + `h'
            matrix `num'[1, `j'] = `num'[1, `j'] + `w'*_b[`c'.`cell']
            matrix `den'[1, `j'] = `den'[1, `j'] + `w'
        }
    }
    mata: st_matrix("OP_RO", st_matrix("`num'") :/ st_matrix("`den'"))
end

* collect wooldid's results, read its risave() file, replay the draws by hand, compare.
* args: label, risave() file, seed, P, K.  Needs in Mata: OP_cl OP_P OP_lvl OP_g
cap program drop op_compare
program define op_compare
    args tg fn seed P K
    local R = e(ri_reps)
    matrix OPb = e(b)
    matrix OPdist = e(ridist_b)
    matrix OPp = e(ri_p)
    matrix OPci = e(ri_ci)
    matrix OPtab = e(wdidmainresults)
    scalar OPnposs = e(ri_npossible)
    scalar OPcompl = e(ri_completed)
    scalar OPfailed = e(ri_failed)
    local eseed "`e(ri_seed)'"
    local estate "`e(ri_rngstate)'"
    local emeth "`e(ri_method)'"
    * cluster sums for the reference estimator
    preserve
    collapse (sum) y (count) n_ = y, by(st t)
    qui reshape wide y n_, i(st) j(t)
    sort st
    unab ylist : y*
    mata: OP_Ys = st_data(., tokens("`ylist'")); OP_n = st_data(., "n_1")
    * the risave() file
    qui use `fn', clear
    sort _rep
    local fstate : char _dta[wooldid_rngstate]
    qui ds _rep onset_*, not
    local cvars `r(varlist)'
    mata: OP_rep = st_data(., "_rep"); OP_Asave = st_data(., "onset_" :+ strofreal(OP_cl')); OP_Bsave = st_data(., tokens("`cvars'"))
    restore
    * the hand replay: the same seed, then the reference's own draws
    set seed `seed'
    local mystate "`c(rngstate)'"
    mata: OP_A = op_replay(OP_P, OP_lvl, `R')
    local seq1 = (`"`estate'"' == `"`mystate'"') & (strlen(`"`mystate'"') > 1000)
    local seq2 = (`"`fstate'"' == `"`mystate'"')
    mata: op_chk("`tg' e(ri_method), e(ri_seed); e(ri_rngstate) and the file's state = the state after -set seed-", "`emeth'" == "probabilities" & "`eseed'" == "`seed'" & `seq1' == 1 & `seq2' == 1, "method `emeth', seed `eseed', e() state equal: `seq1', file state equal: `seq2'")
    mata: op_checks("`tg'", OP_cl, OP_P, OP_lvl, OP_g, OP_Ys, OP_n, OP_A, OP_rep, OP_Asave, OP_Bsave, `R', `P', `K')
end

* ---------------------------------------------------------------------------------------------------
* run A: heterogeneous design, levels listed as (6 . 4), clusters listed in scrambled order
* ---------------------------------------------------------------------------------------------------
cap program drop op_runA
program define op_runA
    drop _all
    set seed 20261110
    qui set obs 60
    gen long st = 7*_n
    gen double u_ = runiform()
    sort u_
    gen byte typ = cond(_n <= 20, 1, cond(_n <= 40, 2, cond(_n <= 50, 3, cond(_n <= 56, 4, 5))))
    sort st
    gen double p4 = cond(typ == 1, .3, cond(typ == 2, .1, cond(typ == 3, .25, cond(typ == 4, 0, .5))))
    gen double p6 = cond(typ == 1, .3, cond(typ == 2, .2, cond(typ == 3, .15, cond(typ == 4, 0, .5))))
    gen double p0 = cond(typ == 1, .4, cond(typ == 2, .7, cond(typ == 3, .6, cond(typ == 4, 1, 0))))
    * the observed assignment is a draw from the design
    gen double u0 = runiform()
    gen double ttre = cond(u0 <= p4, 4, cond(u0 <= p4 + p6, 6, .))
    qui count if ttre == 4
    local n4 = r(N)
    qui count if ttre == 6
    local n6 = r(N)
    qui count if ttre >= .
    local n0 = r(N)
    mata: op_chk("A: design is ordinary (each onset wave and the never-treated hold several clusters)", `n4' >= 5 & `n6' >= 5 & `n0' >= 10, "onset 4: `n4', onset 6: `n6', never: `n0' of 60 clusters")
    * the spec: levels in the order 6 . 4, cluster groups in scrambled order
    gen double sc_ = runiform()
    sort sc_
    gen long lpos = _n
    local pp "(ttre 6 . 4)"
    forvalues j = 1/60 {
        local pp "`pp' (`=st[`j']' `=string(p6[`j'], "%9.0g")' `=string(p0[`j'], "%9.0g")' `=string(p4[`j'], "%9.0g")')"
    }
    sort st
    mata: OP_cl = st_data(., "st"); OP_P = st_data(., ("p6", "p0", "p4")); OP_lvl = (6, ., 4); OP_g = st_data(., "ttre"); OP_lpos = st_data(., "lpos")
    * units and periods
    gen int nun = 2 + mod(_n, 3)
    qui expand nun
    sort st
    gen long id = _n
    gen double ai = rnormal()
    qui expand 7
    bys id: gen int t = _n
    sort id t
    gen double e = rnormal()
    qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
    egen long stt = group(st t)
    sort id t
    gen double sh0 = rnormal(0, .5)
    bys stt (id): gen double sh = sh0[1]
    gen double y = ai + .3*t + sh + e + cond(t >= ttre & ttre < ., 1 + .2*(t - ttre), 0)
    gen double coh = cond(ttre < ., ttre, 99)
    sort id t
    cap erase opprobs_psA.dta
    wooldid y coh t ttre, att cluster(st) fe(id) esprelength(2) espostlength(2) randinf(probabilities) riprobs(`pp') reps(299) rseed(4711) risave(opprobs_psA, replace)
    op_compare "A:" opprobs_psA 4711 2 2
    mata: op_power("A:", OP_Asave[|2, 1 \ ., .|], OP_P[order(OP_lpos, 1), .], OP_P[., (2, 3, 1)], OP_lvl)
    * the reference estimator against a plain dummy-variable regression: observed + two replayed assignments
    scalar OP_W = 0
    forvalues r = 0/2 {
        cap drop on_
        qui gen double on_ = .
        if `r' == 0 mata: op_putons("on_", "st", OP_cl, OP_g)
        else mata: op_putons("on_", "st", OP_cl, OP_A[`r', .]')
        op_dumreg on_ 2 2
        if `r' == 0 mata: st_numscalar("OP_W", max((st_numscalar("OP_W"), editmissing(op_maxd(st_matrix("OP_RO"), op_est(OP_Ys, OP_n, OP_g, 2, 2)), 9e99))))
        else mata: st_numscalar("OP_W", max((st_numscalar("OP_W"), editmissing(op_maxd(st_matrix("OP_RO"), op_est(OP_Ys, OP_n, OP_A[`r', .]', 2, 2)), 9e99))))
    }
    mata: op_chk("A: reference estimator = plain dummy-variable regression (areg), observed + 2 replayed assignments (1e-9)", st_numscalar("OP_W") < 1e-9, sprintf("max abs diff %9.2e", st_numscalar("OP_W")))
end

* ---------------------------------------------------------------------------------------------------
* run B: plain design, canonical spec order, no effect; then three specs that must be refused
* ---------------------------------------------------------------------------------------------------
cap program drop op_runB
program define op_runB
    drop _all
    set seed 20261111
    qui set obs 40
    gen long st = _n
    gen byte typ = 1 + mod(_n + 1, 2)
    gen double p3 = cond(typ == 1, .25, .3333333)
    gen double p5 = cond(typ == 1, .25, .3333333)
    gen double p0 = cond(typ == 1, .5, .3333334)
    gen double u0 = runiform()
    gen double ttre = cond(u0 <= p3, 3, cond(u0 <= p3 + p5, 5, .))
    qui count if ttre == 3
    local n3 = r(N)
    qui count if ttre == 5
    local n5 = r(N)
    qui count if ttre >= .
    local n0 = r(N)
    mata: op_chk("B: design is ordinary (each onset wave and the never-treated hold several clusters)", `n3' >= 5 & `n5' >= 5 & `n0' >= 10, "onset 3: `n3', onset 5: `n5', never: `n0' of 40 clusters")
    local pp "(ttre 3 5 .)"
    forvalues j = 1/40 {
        local pp "`pp' (`=st[`j']' `=string(p3[`j'], "%9.0g")' `=string(p5[`j'], "%9.0g")' `=string(p0[`j'], "%9.0g")')"
    }
    mata: OP_cl = st_data(., "st"); OP_P = st_data(., ("p3", "p5", "p0")); OP_lvl = (3, 5, .); OP_g = st_data(., "ttre")
    qui expand 3
    sort st
    gen long id = _n
    gen double ai = rnormal()
    qui expand 6
    bys id: gen int t = _n
    sort id t
    gen double e = rnormal()
    qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
    egen long stt = group(st t)
    sort id t
    gen double sh0 = rnormal(0, .5)
    bys stt (id): gen double sh = sh0[1]
    gen double y = ai + .2*t + sh + e
    gen double coh = cond(ttre < ., ttre, 99)
    sort id t
    cap erase opprobs_psB.dta
    wooldid y coh t ttre, att cluster(st) fe(id) esprelength(1) espostlength(2) randinf(probabilities) riprobs(`pp') reps(149) rseed(1789) risave(opprobs_psB, replace)
    op_compare "B:" opprobs_psB 1789 1 2
    * ---- specs the help rules out
    local c1 "(1 .25 .25 .5)"
    local c40 "(40 .3333333 .3333333 .3333334)"
    mata: st_local("has", strofreal(strpos(st_local("pp"), st_local("c1")) > 0 & strpos(st_local("pp"), st_local("c40")) > 0))
    local bad : subinstr local pp "`c1'" "(1 .25 .25 .4)"
    cap wooldid y coh t ttre, att cluster(st) fe(id) randinf(probabilities) riprobs(`bad') reps(5) rseed(1)
    local rc = _rc
    mata: op_chk("C: a cluster whose probabilities sum to .9 is refused", `rc' != 0 & `has' == 1, "rc `rc'")
    local bad : subinstr local pp "`c40'" ""
    cap wooldid y coh t ttre, att cluster(st) fe(id) randinf(probabilities) riprobs(`bad') reps(5) rseed(1)
    local rc = _rc
    mata: op_chk("C: a spec with no group for one cluster is refused", `rc' != 0 & `has' == 1, "rc `rc'")
    local bad "(ttre 3 .)"
    forvalues j = 1/40 {
        local bad "`bad' (`j' .5 .5)"
    }
    cap wooldid y coh t ttre, att cluster(st) fe(id) randinf(probabilities) riprobs(`bad') reps(5) rseed(1)
    local rc = _rc
    mata: op_chk("C: a first group that omits an in-sample onset level is refused", `rc' != 0, "rc `rc'")
end

* ---------------------------------------------------------------------------------------------------
* run D: polarised lottery with a real effect, levels listed as (. 4 6)
* ---------------------------------------------------------------------------------------------------
cap program drop op_runD
program define op_runD
    drop _all
    set seed 20261112
    qui set obs 40
    gen long st = 1000 + 3*_n
    gen byte typ = 1 + mod(_n + 1, 2)
    gen double p4 = cond(typ == 1, .45, .05)
    gen double p6 = cond(typ == 1, .45, .05)
    gen double p0 = cond(typ == 1, .1, .9)
    gen double u0 = runiform()
    gen double ttre = cond(u0 <= p4, 4, cond(u0 <= p4 + p6, 6, .))
    qui count if ttre == 4
    local n4 = r(N)
    qui count if ttre == 6
    local n6 = r(N)
    qui count if ttre >= .
    local n0 = r(N)
    mata: op_chk("D: design is ordinary (each onset wave and the never-treated hold several clusters)", `n4' >= 5 & `n6' >= 5 & `n0' >= 10, "onset 4: `n4', onset 6: `n6', never: `n0' of 40 clusters")
    local pp "(ttre . 4 6)"
    forvalues j = 1/40 {
        local pp "`pp' (`=st[`j']' `=string(p0[`j'], "%9.0g")' `=string(p4[`j'], "%9.0g")' `=string(p6[`j'], "%9.0g")')"
    }
    mata: OP_cl = st_data(., "st"); OP_P = st_data(., ("p0", "p4", "p6")); OP_lvl = (., 4, 6); OP_g = st_data(., "ttre")
    qui expand 3
    sort st
    gen long id = _n
    gen double ai = rnormal()
    qui expand 7
    bys id: gen int t = _n
    sort id t
    gen double e = rnormal()
    qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
    egen long stt = group(st t)
    sort id t
    gen double sh0 = rnormal(0, .5)
    bys stt (id): gen double sh = sh0[1]
    gen double y = ai + .3*t + sh + e + cond(t >= ttre & ttre < ., 1 + .2*(t - ttre), 0)
    gen double coh = cond(ttre < ., ttre, 99)
    sort id t
    cap erase opprobs_psD.dta
    wooldid y coh t ttre, att cluster(st) fe(id) esprelength(2) espostlength(2) randinf(probabilities) riprobs(`pp') reps(99) rseed(31415) risave(opprobs_psD, replace)
    op_compare "D:" opprobs_psD 31415 2 2
    mata: op_chk("D: this run has blank and non-blank interval rows, so the blank rule was exercised both ways", sum(st_matrix("OPci")[1, .] :>= .) > 0 & sum(st_matrix("OPci")[1, .] :< .) > 0, sprintf("%g blank, %g not", sum(st_matrix("OPci")[1, .] :>= .), sum(st_matrix("OPci")[1, .] :< .)))
end

* plain dummy-variable regression with one dummy per treated unit and period (i = the unit), at the
* assignment held in variable `1' (missing = never), P = `2', K = `3': leaves the row vector OP_RO.
* Each cell holds one row, so every cell coefficient has weight 1 in the means
cap program drop op_dumregu
program define op_dumregu
    args onv P K
    tempvar dum cell hh
    tempname num den
    qui gen byte `dum' = (`onv' < . & t >= max(`onv' - `P', 2))
    qui egen long `cell' = group(id t) if `dum'
    qui replace `cell' = 0 if !`dum'
    qui gen double `hh' = t - `onv' if `dum'
    qui areg y ib0.`cell' i.t, absorb(id)
    qui levelsof `cell' if `cell' > 0, local(cs)
    matrix `num' = J(1, 2 + `P' + `K', 0)
    matrix `den' = J(1, 2 + `P' + `K', 0)
    foreach c of local cs {
        qui su `hh' if `cell' == `c', meanonly
        local h = r(mean)
        local j = cond(`h' >= 0, 1, 2)
        matrix `num'[1, `j'] = `num'[1, `j'] + _b[`c'.`cell']
        matrix `den'[1, `j'] = `den'[1, `j'] + 1
        if `h' >= -`P' & `h' < `K' {
            local j = 3 + `P' + `h'
            matrix `num'[1, `j'] = `num'[1, `j'] + _b[`c'.`cell']
            matrix `den'[1, `j'] = `den'[1, `j'] + 1
        }
    }
    mata: st_matrix("OP_RO", st_matrix("`num'") :/ st_matrix("`den'"))
end

* ---------------------------------------------------------------------------------------------------
* run E: clusters coarser than i.  i = the unit, cluster(st): every level of i lies inside one cluster,
* so nothing is rebuilt and each unit takes the onset its cluster draws.  On this balanced panel the
* reference estimator on cluster sums is the same as the one with a dummy per treated unit and period;
* that is checked here with areg, independently of wooldid
* ---------------------------------------------------------------------------------------------------
cap program drop op_runE
program define op_runE
    drop _all
    set seed 20261123
    qui set obs 40
    gen long st = 2*_n
    gen byte typ = 1 + mod(_n, 2)
    gen double p4 = cond(typ == 1, .3, .15)
    gen double p6 = cond(typ == 1, .3, .15)
    gen double p0 = cond(typ == 1, .4, .7)
    gen double u0 = runiform()
    gen double ttre = cond(u0 <= p4, 4, cond(u0 <= p4 + p6, 6, .))
    qui count if ttre == 4
    local n4 = r(N)
    qui count if ttre == 6
    local n6 = r(N)
    qui count if ttre >= .
    local n0 = r(N)
    mata: op_chk("E: design is ordinary (each onset wave and the never-treated hold several clusters)", `n4' >= 5 & `n6' >= 5 & `n0' >= 10, "onset 4: `n4', onset 6: `n6', never: `n0' of 40 clusters")
    local pp "(ttre 4 . 6)"
    forvalues j = 1/40 {
        local pp "`pp' (`=st[`j']' `=string(p4[`j'], "%9.0g")' `=string(p0[`j'], "%9.0g")' `=string(p6[`j'], "%9.0g")')"
    }
    mata: OP_cl = st_data(., "st"); OP_P = st_data(., ("p4", "p0", "p6")); OP_lvl = (4, ., 6); OP_g = st_data(., "ttre")
    qui expand 3
    sort st
    gen long id = _n
    gen double ai = rnormal()
    qui expand 7
    bys id: gen int t = _n
    sort id t
    gen double e = rnormal()
    qui bys id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
    egen long stt = group(st t)
    sort id t
    gen double sh0 = rnormal(0, .5)
    bys stt (id): gen double sh = sh0[1]
    gen double y = ai + .3*t + sh + e + cond(t >= ttre & ttre < ., 1 + .2*(t - ttre), 0)
    sort id t
    cap erase opprobs_psE.dta
    wooldid y id t ttre, att cluster(st) esprelength(2) espostlength(2) randinf(probabilities) riprobs(`pp') reps(99) rseed(2718) risave(opprobs_psE, replace)
    local irb = e(ri_irebuilt)
    op_compare "E:" opprobs_psE 2718 2 2
    mata: op_chk("E: each level of i inside one cluster, so i is not rebuilt: e(ri_irebuilt) = 0", `irb' == 0, "e(ri_irebuilt) = `irb'")
    * the reference estimator against the unit-level dummy regression: observed + two replayed assignments
    scalar OP_W = 0
    forvalues r = 0/2 {
        cap drop on_
        qui gen double on_ = .
        if `r' == 0 mata: op_putons("on_", "st", OP_cl, OP_g)
        else mata: op_putons("on_", "st", OP_cl, OP_A[`r', .]')
        op_dumregu on_ 2 2
        if `r' == 0 mata: st_numscalar("OP_W", max((st_numscalar("OP_W"), editmissing(op_maxd(st_matrix("OP_RO"), op_est(OP_Ys, OP_n, OP_g, 2, 2)), 9e99))))
        else mata: st_numscalar("OP_W", max((st_numscalar("OP_W"), editmissing(op_maxd(st_matrix("OP_RO"), op_est(OP_Ys, OP_n, OP_A[`r', .]', 2, 2)), 9e99))))
    }
    mata: op_chk("E: reference estimator = dummy regression with one dummy per treated unit and period (areg), observed + 2 replayed assignments (1e-9)", st_numscalar("OP_W") < 1e-9, sprintf("max abs diff %9.2e", st_numscalar("OP_W")))
end

* ---------------------------------------------------------------------------------------------------
* run everything; a block that stops early is itself a failure, and the sentinel is always reached
* ---------------------------------------------------------------------------------------------------
cap noi qui do "$ORACLE_ADO"
local rc = _rc
mata: op_chk("0: the build loads", `rc' == 0, "rc `rc'; " + st_global("ORACLE_ADO"))
cap noi op_runA
local rc = _rc
if `rc' != 0 mata: op_chk("A: block ran to completion", 0, "stopped with rc `rc'")
cap noi op_runB
local rc = _rc
if `rc' != 0 mata: op_chk("B/C: block ran to completion", 0, "stopped with rc `rc'")
cap noi op_runD
local rc = _rc
if `rc' != 0 mata: op_chk("D: block ran to completion", 0, "stopped with rc `rc'")
cap noi op_runE
local rc = _rc
if `rc' != 0 mata: op_chk("E: block ran to completion", 0, "stopped with rc `rc'")
cap erase opprobs_psA.dta
cap erase opprobs_psB.dta
cap erase opprobs_psD.dta
cap erase opprobs_psE.dta
* the number of checks is fixed: a check that silently did not run is a failure too
mata: op_chk("0: all 79 checks ran", st_numscalar("OP_NCHK") == 78, "ran " + strofreal(st_numscalar("OP_NCHK")) + " before this one; expected 78")
timer off 99
qui timer list 99
display "runtime (seconds): " %6.1f r(t99)
mata: printf("%s\n", "ORACLE_RI_" + "PROBS_" + (st_numscalar("OP_NFAIL") == 0 ? "ALL_" + "PASS" : "FAILS=" + strofreal(st_numscalar("OP_NFAIL"))))

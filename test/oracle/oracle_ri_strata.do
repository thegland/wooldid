* oracle_ri_strata.do - self-checking oracle for wooldid's ristrata() (stratified randinf(shuffle)).
*
* WHAT IT CHECKS. What ristrata() adds to randinf(): the ASSIGNMENT LAW.
*   A  (60 clusters, 8 periods, onsets 5 / 7 / never, three strata INTERLEAVED in cluster order, sampled draws)
*      - the hand estimator reproduces the observed estimates (validates this file's own cluster mapping first)
*      - e(ri_npossible) and its printed string = the product of within-stratum multinomial counts
*      - every stored draw keeps each stratum's own multiset of onset labels
*      - the stored draws equal a hand replay of within-stratum shuffles from the same seed, exactly
*      - the hand estimator applied to the hand replay equals e(ridist_b) row by row (so the fits used the
*        within-stratum assignments on the right clusters, not only the saved file)
*      - the p-values equal the hand p-values from that replay
*      - each cluster receives each label of its own stratum with the uniform-shuffle frequency (chi-square)
*   A2 the same data with i = the cluster (no cohort check, i not rebuilt): the same draws, estimates and p-values
*   A3 the same with subgroups(sg) ristrata(sg), sg = the stratum: no draw moves a treated cluster across
*      subgroups; the pooled and subgroup estimates and p-values equal the hand ones on the replay
*   B  (14 clusters; strata: two mixed, one single-cluster, one all-never-treated, one all-treated; riexact)
*      - the count is the within-stratum count (72, against 72072 unstratified)
*      - the enumeration is exactly the set of within-stratum assignments (reference: brute-force filter of all
*        global assignments), every assignment once, the observed one among them
*      - the single-cluster stratum and the one-label strata never move
*      - exact p-values = plain shares over that set
*   B2 the same design, 360 sampled draws: replay, counts, estimates, p-values (draws that repeat the observed
*      assignment count as ties in both tails), and uniformity over the 6, 12 and 72 possible arrangements;
*      the replay rule itself is then run 36000 times to show its law is uniform over the 72 (reference only)
*   A14, A15 are controls: what the checks would have seen under an unstratified shuffle, or under draws
*      attached to the wrong clusters
*   C  refusals: a cluster in two strata; a missing stratum value; ristrata() with randinf(probabilities);
*      strata that leave only one possible assignment
*
* THE REFERENCE CONTAINS NO WOOLDID CODE. It is Mata and built-in Stata only: a closed-form two-way
* fixed-effects estimator on cluster sums (cross-checked below against a brute-force areg dummy regression),
* jumble() replays from the seed, comb() counts, a cvpermute() enumeration, and hand p-value arithmetic.
* wooldid is used only on the side under test: the command, its e() results and its risave() file.
*
* THE REPLAY pins the draw convention: one jumble() per stratum per draw, strata in ascending order of the
* stratum value, each stratum's labels taken in ascending cluster order, the stream seeded by rseed().
* A replay FAIL with the count / multiset / uniformity checks passing means that convention moved, not the law.
*
* TOLERANCES. Draws and assignment sets: exact equality. Estimates: 1e-9 absolute (observed about 1e-13).
* P-values: 1e-12. Counts: exact below 2^53 (0.5), relative 1e-10 above; printed 4-decimal string 1e-4 relative.
* Frequency tests: 0.001 < p < 0.999, seeds and thresholds fixed before the first run.
* Refusals: the return codes of the frozen build (459, 459, 198, 459).
*
* The build under test is the ado named by  global ORACLE_ADO  if set, else the repo's wooldidinstall/wooldid.ado (run from test/oracle/).
* Run in batch from any working directory (it must be writable: risave() writes there); the do-file erases
* its scratch files and leaves nothing behind but its log. 47 checks, about 75 s on one processor.
* Last line of output, at column 1:  ORACLE_RI_STRATA_ALL_PASS   or   ORACLE_RI_STRATA_FAILS=<n>

clear all
set more off
cap set processors 1
set linesize 255
timer clear 99
timer on 99
local ado `"$ORACLE_ADO"'
if `"`ado'"' == "" local ado "../../wooldidinstall/wooldid.ado"
dis as text `"build under test: `ado'"'
cap qui do `"`ado'"'
local rcload = _rc
global ORC_NCHK 0
global ORC_NFAIL 0

* ================================================================================================
* the reference (Mata; no wooldid code)
* ================================================================================================
mata:

// one line per check
void orc_chk(real scalar ok, string scalar msg)
{
    st_global("ORC_NCHK", strofreal(strtoreal(st_global("ORC_NCHK")) + 1))
    if (ok == 1) {
        displayas("txt")
        printf("ok %s\n", msg)
    }
    else {
        st_global("ORC_NFAIL", strofreal(strtoreal(st_global("ORC_NFAIL")) + 1))
        displayas("err")
        printf("FAIL %s\n", msg)
    }
}

// max abs difference; missing if the shapes differ or anything is missing (so a missing never passes)
real scalar orc_mad(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) return(.)
    if (rows(A) == 0 | cols(A) == 0) return(.)
    if (hasmissing(A) | hasmissing(B)) return(.)
    return(max(abs(A - B)))
}

// THE ESTIMATOR. Balanced panel, no covariates: y on unit effects, period
// effects and one dummy per (onset cohort, period) for every period t >= max(onset - P, 2). Unit and period
// effects are therefore fitted on the remaining (reference) rows alone and each cell coefficient is the
// cohort's mean residual. Ys: G x T cluster sums of y; n: units per cluster; g: onset per cluster (. = never).
// Returns (att, pretreatment, ES at h = -P .. K-1), each a cell-count-weighted mean of cell coefficients.
real rowvector orc_est(real matrix Ys, real colvector n, real colvector g, real scalar P, real scalar K)
{
    real scalar T, nk, k, t, h, base, dl, c
    real colvector lev, sel, Nc, cut, d, r, tf
    real matrix A, Yb, M
    real rowvector num, den
    T = cols(Ys); lev = uniqrows(g); nk = rows(lev)
    A = J(T, T, 0); r = J(T, 1, 0); Yb = J(nk, T, 0); Nc = J(nk, 1, 0); cut = J(nk, 1, 0)
    for (k = 1; k <= nk; k++) {
        sel = (lev[k] >= . ? (g :>= .) : (g :== lev[k]))
        Nc[k] = sum(select(n, sel)); Yb[k, ] = colsum(select(Ys, sel)) :/ Nc[k]
        cut[k] = (lev[k] >= . ? T + 1 : max((lev[k] - P, 2)))
        d = ((1..T) :< cut[k])'; M = diag(d) - d*d' :/ sum(d)
        A = A + Nc[k] :* M; r = r + Nc[k] :* (M*Yb[k, ]')
    }
    tf = pinv(A)*r
    num = J(1, 2 + P + K, 0); den = J(1, 2 + P + K, 0)
    for (k = 1; k <= nk; k++) {
        if (lev[k] >= .) continue
        base = mean(Yb[k, 1..cut[k]-1]' - tf[1..cut[k]-1])
        for (t = cut[k]; t <= T; t++) {
            dl = Yb[k, t] - tf[t] - base; h = t - lev[k]
            c = (h >= 0 ? 1 : 2)
            num[c] = num[c] + Nc[k]*dl; den[c] = den[c] + Nc[k]
            if (h >= -P & h < K) {
                c = 2 + h + P + 1
                num[c] = num[c] + Nc[k]*dl; den[c] = den[c] + Nc[k]
            }
        }
    }
    return(num :/ den)
}
real matrix orc_ri(real matrix Ys, real colvector n, real matrix GM, real scalar P, real scalar K)
{
    real scalar i
    real matrix out
    out = J(rows(GM), 2 + P + K, .)
    for (i = 1; i <= rows(GM); i++) out[i, ] = orc_est(Ys, n, GM[i, ]', P, K)
    return(out)
}

// SUBGROUP ROWS (block A3; i = the cluster, att only): the same period effects, cell coefficients per cluster
// and period t >= onset, and the att of the clusters flagged in sel as their cell-count-weighted mean.
// orc_sg returns (att of all clusters, att of the clusters of each stratum value in ascending order)
real scalar orc_att_sub(real matrix Ys, real colvector n, real colvector g, real colvector sel)
{
    real scalar T, k, t, c, num, den, cutc, base
    real colvector lev, s1, d, r, tf
    real matrix A, M
    T = cols(Ys); lev = uniqrows(g); A = J(T, T, 0); r = J(T, 1, 0)
    for (k = 1; k <= rows(lev); k++) {
        s1 = (lev[k] >= . ? (g :>= .) : (g :== lev[k]))
        cutc = (lev[k] >= . ? T + 1 : lev[k])
        d = ((1..T) :< cutc)'; M = diag(d) - d*d' :/ sum(d)
        A = A + sum(select(n, s1)) :* M; r = r + M*colsum(select(Ys, s1))'
    }
    tf = pinv(A)*r; num = 0; den = 0
    for (c = 1; c <= rows(g); c++) {
        if (g[c] >= . | !sel[c]) continue
        base = mean(Ys[c, 1..g[c]-1]' :/ n[c] - tf[1..g[c]-1])
        for (t = g[c]; t <= T; t++) {
            num = num + n[c]*(Ys[c, t]/n[c] - tf[t] - base); den = den + n[c]
        }
    }
    return(num/den)
}
real rowvector orc_sg(real matrix Ys, real colvector n, real colvector g, real colvector s)
{
    real scalar k
    real colvector us
    real rowvector out
    us = uniqrows(s); out = orc_att_sub(Ys, n, g, J(rows(g), 1, 1))
    for (k = 1; k <= rows(us); k++) out = out, orc_att_sub(Ys, n, g, s :== us[k])
    return(out)
}

// THE REPLAY: R within-stratum shuffles (g, s in ascending cluster order; the caller has just set the seed)
real matrix orc_replay(real colvector g, real colvector s, real scalar R)
{
    real scalar r, k
    real colvector us, v, idx
    real matrix GM
    us = uniqrows(s); GM = J(R, rows(g), .)
    for (r = 1; r <= R; r++) {
        v = g
        for (k = 1; k <= rows(us); k++) {
            idx = selectindex(s :== us[k])
            v[idx] = jumble(g[idx])
        }
        GM[r, ] = v'
    }
    return(GM)
}

// THE COUNT: product over strata of the multinomial number of arrangements of the stratum's labels
real scalar orc_count(real colvector g, real colvector s)
{
    real scalar k, j, M, rem, m
    real colvector us, v, lv
    us = uniqrows(s); M = 1
    for (k = 1; k <= rows(us); k++) {
        v = select(g, s :== us[k]); lv = uniqrows(v); rem = rows(v)
        for (j = 1; j <= rows(lv); j++) {
            m = sum(v :== lv[j])
            M = M*comb(rem, m); rem = rem - m
        }
    }
    return(M)
}

// 1 if every row of GM gives every stratum the number of clusters at each label that g gives it
real scalar orc_keeps(real matrix GM, real colvector g, real colvector s)
{
    real scalar k, j
    real colvector us, lv, idx
    us = uniqrows(s); lv = uniqrows(g)
    for (k = 1; k <= rows(us); k++) {
        idx = selectindex(s :== us[k])
        for (j = 1; j <= rows(lv); j++) {
            if (any(rowsum(GM[, idx] :== lv[j]) :!= sum(g[idx] :== lv[j]))) return(0)
        }
    }
    return(1)
}

// clusters that cannot move: those in a stratum with one cluster or one label
real colvector orc_fixed(real colvector g, real colvector s)
{
    real scalar k
    real colvector us, idx, fx
    us = uniqrows(s); fx = J(rows(g), 1, 0)
    for (k = 1; k <= rows(us); k++) {
        idx = selectindex(s :== us[k])
        if (rows(idx) == 1 | rows(uniqrows(g[idx])) == 1) fx[idx] = J(rows(idx), 1, 1)
    }
    return(fx)
}

// number of strata with two or more labels in which no row of GM differs from g
real scalar orc_stuck(real matrix GM, real colvector g, real colvector s)
{
    real scalar k, ns
    real colvector us, idx
    us = uniqrows(s); ns = 0
    for (k = 1; k <= rows(us); k++) {
        idx = selectindex(s :== us[k])
        if (rows(uniqrows(g[idx])) < 2) continue
        if (all(rowsum(GM[, idx] :== g[idx]') :== rows(idx))) ns = ns + 1
    }
    return(ns)
}

// THE ENUMERATION, by brute force: every distinct arrangement of the labels over ALL clusters (cvpermute),
// kept when it leaves every stratum its own label counts
real matrix orc_enum(real colvector g, real colvector s)
{
    real scalar k, j, ok, ns, nl
    real colvector info, p, us, lv, v
    real matrix E, tgt
    pointer(real colvector) colvector ix
    us = uniqrows(s); lv = uniqrows(g); ns = rows(us); nl = rows(lv)
    ix = J(ns, 1, NULL); tgt = J(ns, nl, 0)
    for (k = 1; k <= ns; k++) {
        ix[k] = &selectindex(s :== us[k])
        for (j = 1; j <= nl; j++) tgt[k, j] = sum(g[*ix[k]] :== lv[j])
    }
    info = cvpermutesetup(sort(g, 1)); E = J(0, rows(g), .)
    while ((p = cvpermute(info)) != J(0, 1, .)) {
        ok = 1
        for (k = 1; k <= ns & ok; k++) {
            v = p[*ix[k]]
            for (j = 1; j <= nl & ok; j++) ok = (sum(v :== lv[j]) == tgt[k, j])
        }
        if (ok) E = E \ p'
    }
    return(E)
}

// rows in lexicographic order (for set comparisons); one integer code per row (base = number of labels)
real matrix orc_srt(real matrix M)
{
    return(sort(M, (1..cols(M))))
}
real colvector orc_code(real matrix M, real colvector lv)
{
    real scalar j
    real matrix D
    D = J(rows(M), cols(M), 0)
    for (j = 1; j <= rows(lv); j++) D = D + (j - 1) :* (M :== lv[j])
    return(D*(rows(lv) :^ (0..cols(M)-1))')
}

// p-values. Sampled draws: add-one, equal-tailed. Enumeration: plain shares, equal-tailed
real rowvector orc_padd(real matrix d, real rowvector ob)
{
    real rowvector lo, hi
    lo = (1 :+ colsum(d :<= ob)) :/ (rows(d) + 1); hi = (1 :+ colsum(d :>= ob)) :/ (rows(d) + 1)
    return(colmin(J(1, cols(d), 1) \ 2 :* colmin(lo \ hi)))
}
real rowvector orc_pex(real matrix d, real rowvector ob)
{
    real rowvector lo, hi
    lo = colsum(d :<= ob) :/ rows(d); hi = colsum(d :>= ob) :/ rows(d)
    return(colmin(J(1, cols(d), 1) \ 2 :* colmin(lo \ hi)))
}

// frequency tests. orc_marg: over the draws, cluster c of stratum s holds label l in a share m_sl/n_s of them;
// the Pearson statistic, times (n_s-1)/n_s for the fixed label counts, is chi2((n_s-1)(L_s-1)) per stratum.
// orc_gof: the k possible arrangements are equally likely. Both return (statistic, df, p)
real rowvector orc_marg(real matrix GM, real colvector g, real colvector s)
{
    real scalar k, j, Q, q, df, ns, E
    real colvector us, idx, lv
    us = uniqrows(s); Q = 0; df = 0
    for (k = 1; k <= rows(us); k++) {
        idx = selectindex(s :== us[k]); ns = rows(idx); lv = uniqrows(g[idx])
        if (ns < 2 | rows(lv) < 2) continue
        q = 0
        for (j = 1; j <= rows(lv); j++) {
            E = rows(GM)*sum(g[idx] :== lv[j])/ns
            q = q + sum((colsum(GM[, idx] :== lv[j]) :- E):^2)/E
        }
        Q = Q + q*(ns - 1)/ns; df = df + (ns - 1)*(rows(lv) - 1)
    }
    return((Q, df, chi2tail(df, Q)))
}
real rowvector orc_gof(real colvector code, real scalar k)
{
    real scalar E, Q
    real matrix u
    u = uniqrows(code, 1); E = rows(code)/k
    if (rows(u) > k) return((., k - 1, .))
    Q = sum((u[, 2] :- E):^2)/E + (k - rows(u))*E
    return((Q, k - 1, chi2tail(k - 1, Q)))
}

// the assignment block of a risave() file, read BY NAME: (_rep, onset_<cluster> for each cluster of cl)
real matrix orc_getasg(real colvector cl)
{
    real scalar j
    string rowvector nm
    nm = "onset_" :+ strofreal(cl', "%20.0g")
    if (_st_varindex("_rep") >= .) return(J(0, 0, .))
    for (j = 1; j <= cols(nm); j++) if (_st_varindex(nm[j]) >= .) return(J(0, 0, .))
    return((st_data(., "_rep"), st_data(., nm)))
}

// write one assignment into the data as a variable, by cluster value
void orc_put(real colvector gv, real colvector cl, string scalar cvar, string scalar ovar)
{
    real scalar j
    real colvector c, o, ix
    c = st_data(., cvar); o = J(rows(c), 1, .)
    for (j = 1; j <= rows(cl); j++) {
        ix = selectindex(c :== cl[j])
        o[ix] = J(rows(ix), 1, gv[j])
    }
    if (_st_varindex(ovar) >= .) (void) st_addvar("double", ovar)
    st_store(., ovar, o)
}

// ---- block A: sampled draws, interleaved strata. sc = (npossible, reps, completed, failed, exact)
void orc_blockA(real matrix Ys, real colvector n, real colvector g, real colvector s, real matrix F,
                real matrix GR, real matrix GU, real rowvector eb, real matrix ed, real rowvector ep,
                real rowvector sc, string scalar nps, real scalar aregdiff)
{
    real scalar R, G, hand, unstr, d, k, nk
    real matrix FD, od
    real rowvector ob, q
    R = rows(GR); G = rows(g)
    orc_chk(sc[2] == R & sc[3] == R & sc[4] == 0 & sc[5] == 0, sprintf("A02 %g replications requested, %g completed, %g failed, e(ri_exact) = %g", sc[2], sc[3], sc[4], sc[5]))
    ob = orc_est(Ys, n, g, 2, 2); d = orc_mad(ob, eb)
    orc_chk(d < 1e-9, sprintf("A03 observed estimates, hand estimator vs e(b), 6 rows: max abs diff %9.2e (tol 1e-9)", d))
    orc_chk(aregdiff < 1e-9, sprintf("A04 hand estimator vs brute-force areg dummy regression, observed assignment and replayed draws 1-2: max abs diff %9.2e (tol 1e-9)", aregdiff))
    hand = orc_count(g, s); unstr = orc_count(g, J(G, 1, 1))
    orc_chk(reldif(sc[1], hand) < 1e-10 & hand != unstr, sprintf("A05 e(ri_npossible) %18.12e = product of within-stratum multinomials %18.12e (reldif %8.1e, tol 1e-10); unstratified would be %10.4e", sc[1], hand, reldif(sc[1], hand), unstr))
    orc_chk(abs(strtoreal(nps)/hand - 1) < 1e-4, sprintf("A06 printed count e(ri_npossible_str) %s = hand count to its 4 decimals (rel diff %9.2e, tol 1e-4)", nps, abs(strtoreal(nps)/hand - 1)))
    if (rows(F) != R + 1 | cols(F) != G + 1) {
        orc_chk(0, sprintf("A07 risave() file: expected %g rows and an onset_<cluster> column for each of %g clusters, found %g x %g; A08-A13 not run", R + 1, G, rows(F), cols(F) - 1))
        return
    }
    orc_chk(F[, 1] == (0::R) & F[1, 2..G+1] == g', sprintf("A07 risave() file: _rep 0..%g, one onset column per cluster (read by name), row 0 = the observed onsets", R))
    FD = F[|2, 2 \ ., .|]
    orc_chk(orc_keeps(FD, g, s), sprintf("A08 all %g stored draws keep every stratum's own count of clusters at each onset label (3 strata x 3 labels)", R))
    orc_chk(rows(uniqrows(FD)) == R & sum(rowsum(FD :== g') :== G) == 0 & orc_stuck(FD, g, s) == 0, sprintf("A09 the draws move: %g distinct assignments in %g draws, %g equal to the observed one, labels move in every stratum", rows(uniqrows(FD)), R, sum(rowsum(FD :== g') :== G)))
    orc_chk(FD == GR, sprintf("A10 stored draws = hand replay of within-stratum jumble() from the seed: %g of %g entries differ (exact)", sum(FD :!= GR), R*G))
    od = orc_ri(Ys, n, GR, 2, 2); d = orc_mad(od, ed)
    orc_chk(d < 1e-9, sprintf("A11 hand estimator on the hand replay vs e(ridist_b), %g x 6: max abs diff %9.2e (tol 1e-9)", R, d))
    d = orc_mad(orc_padd(od, ob), ep)
    orc_chk(d < 1e-12, sprintf("A12 p-values, hand (add-one, equal-tailed) from the replay vs e(ri_p), 6 rows: max abs diff %9.2e (tol 1e-12)", d))
    q = orc_marg(FD, g, s)
    orc_chk(q[3] > .001 & q[3] < .999, sprintf("A13 within-stratum label frequencies per cluster vs a uniform shuffle: chi2(%g) = %7.2f, p = %6.4f (pass: .001 < p < .999)", q[2], q[1], q[3]))
    // two controls: what the checks above would have seen under the two ways this can go wrong
    nk = 0
    for (k = 1; k <= R; k++) nk = nk + orc_keeps(GU[k, ], g, s)
    orc_chk(nk < R/10 & GU != FD, sprintf("A14 control: a hand UNSTRATIFIED shuffle from the same seed keeps the stratum counts in only %g of %g draws, so A08 and A10 tell the two laws apart", nk, R))
    d = max(abs(orc_ri(Ys, n, GR[, order((s, (1::G)), (1, 2))], 2, 2) - ed))
    orc_chk(d > 1e-3, sprintf("A15 control: attaching each draw to the clusters in plain cluster order instead of (stratum, cluster) order would move the estimates by up to %6.3f, so A11 sees a misattached draw", d))
}

// ---- block A2: the same data and seed with i = the cluster (no rebuild of i). GR = the block-A replay
void orc_blockA2(real matrix Ys, real colvector n, real colvector g, real colvector s, real matrix F,
                 real matrix GR, real rowvector eb, real matrix ed, real rowvector ep, real rowvector sc,
                 real scalar R)
{
    real scalar G, d, d2
    real matrix FD, od
    real rowvector ob
    G = rows(g)
    if (rows(F) != R + 1 | cols(F) != G + 1) {
        orc_chk(0, "A22 risave() file not as expected; A23-A24 not run")
        return
    }
    FD = F[|2, 2 \ ., .|]
    orc_chk(sc[3] == R & reldif(sc[1], orc_count(g, s)) < 1e-10 & FD == GR[|1, 1 \ R, .|], sprintf("A22 i = cluster, same seed: %g completed, same count (reldif %8.1e, tol 1e-10), and the %g stored draws = the first %g draws of the hand replay: %g entries differ (exact)", sc[3], reldif(sc[1], orc_count(g, s)), R, R, sum(FD :!= GR[|1, 1 \ R, .|])))
    ob = orc_est(Ys, n, g, 2, 2); od = orc_ri(Ys, n, GR[|1, 1 \ R, .|], 2, 2)
    d = orc_mad(ob, eb); d2 = orc_mad(od, ed)
    orc_chk(d < 1e-9 & d2 < 1e-9, sprintf("A23 i = cluster: hand estimator vs e(b) %9.2e, on the hand replay vs e(ridist_b) %9.2e (tol 1e-9)", d, d2))
    d = orc_mad(orc_padd(od, ob), ep)
    orc_chk(d < 1e-12, sprintf("A24 i = cluster: hand p-values vs e(ri_p): max abs diff %9.2e (tol 1e-12)", d))
}

// ---- block A3: subgroups(sg) with ristrata(sg), sg = the stratum; i = the cluster; same seed
void orc_blockA3(real matrix Ys, real colvector n, real colvector g, real colvector s, real matrix F,
                 real matrix GR, real rowvector eb, real matrix ed, real rowvector ep, real rowvector sc,
                 real scalar R)
{
    real scalar G, d, d2, r
    real matrix FD, od
    real rowvector ob
    G = rows(g)
    if (rows(F) != R + 1 | cols(F) != G + 1) {
        orc_chk(0, "A32 risave() file not as expected; A33-A34 not run")
        return
    }
    FD = F[|2, 2 \ ., .|]
    orc_chk(sc[3] == R & reldif(sc[1], orc_count(g, s)) < 1e-10 & FD == GR[|1, 1 \ R, .|] & orc_keeps(FD, g, s), sprintf("A32 subgroups(sg) ristrata(sg): within-stratum count (reldif %8.1e), the %g stored draws = the hand replay (%g entries differ), no draw moves a treated cluster across subgroups", reldif(sc[1], orc_count(g, s)), R, sum(FD :!= GR[|1, 1 \ R, .|])))
    ob = orc_sg(Ys, n, g, s); od = J(R, cols(ob), .)
    for (r = 1; r <= R; r++) od[r, ] = orc_sg(Ys, n, GR[r, ]', s)
    d = orc_mad(ob, eb); d2 = orc_mad(od, ed)
    orc_chk(d < 1e-9 & d2 < 1e-9, sprintf("A33 pooled and subgroup att (4 rows): hand estimator vs e(b) %9.2e, on the hand replay vs e(ridist_b) %9.2e (tol 1e-9)", d, d2))
    d = orc_mad(orc_padd(od, ob), ep)
    orc_chk(d < 1e-12, sprintf("A34 pooled and subgroup p-values, hand vs e(ri_p): max abs diff %9.2e (tol 1e-12)", d))
}

// ---- block B: riexact with a single-cluster stratum and two one-label strata
void orc_blockB(real matrix Ys, real colvector n, real colvector g, real colvector s, real matrix F,
                real matrix E, real rowvector eb, real matrix ed, real rowvector ep, real rowvector sc,
                string scalar nps)
{
    real scalar G, hand, unstr, d
    real matrix FD
    real rowvector ob
    real colvector fx
    G = rows(g); hand = orc_count(g, s); unstr = orc_count(g, J(G, 1, 1))
    orc_chk(sc[1] == hand & hand == 72 & strtrim(nps) == "72", sprintf("B02 e(ri_npossible) %g and its string [%s] = the within-stratum count %g = 6 x 12 x 1 x 1 x 1 (exact); unstratified would be %g", sc[1], strtrim(nps), hand, unstr))
    orc_chk(sc[5] == 1 & sc[2] == hand & sc[3] == hand & sc[4] == 0, sprintf("B03 e(ri_exact) = %g, e(ri_reps) = %g, completed %g, failed %g", sc[5], sc[2], sc[3], sc[4]))
    ob = orc_est(Ys, n, g, 2, 2); d = orc_mad(ob, eb)
    orc_chk(d < 1e-9, sprintf("B04 observed estimates, hand estimator vs e(b): max abs diff %9.2e (tol 1e-9)", d))
    orc_chk(rows(E) == hand, sprintf("B05 reference: brute-force filter of the %g global arrangements keeps %g = the multinomial product %g", unstr, rows(E), hand))
    if (rows(F) != hand + 1 | cols(F) != G + 1) {
        orc_chk(0, sprintf("B06 risave() file: expected %g rows and %g onset columns, found %g x %g; B07-B10 not run", hand + 1, G, rows(F), cols(F) - 1))
        return
    }
    FD = F[|2, 2 \ ., .|]
    orc_chk(F[1, 2..G+1] == g' & orc_srt(FD) == orc_srt(E), sprintf("B06 riexact enumerates exactly the within-stratum assignments: the %g stored rows and the %g brute-force rows are the same set", rows(FD), rows(E)))
    orc_chk(rows(uniqrows(FD)) == hand & sum(rowsum(FD :== g') :== G) == 1, sprintf("B07 every assignment once: %g distinct rows of %g; the observed assignment appears %g time(s)", rows(uniqrows(FD)), rows(FD), sum(rowsum(FD :== g') :== G)))
    fx = orc_fixed(g, s)
    orc_chk(sum(fx) == 6 & all(select(FD, fx') :== select(g, fx)'), sprintf("B08 the single-cluster stratum and the two one-label strata (%g clusters) keep their own onset in every assignment", sum(fx)))
    d = orc_mad(orc_ri(Ys, n, FD, 2, 2), ed)
    orc_chk(d < 1e-9, sprintf("B09 hand estimator on the stored assignments vs e(ridist_b), %g x 6, row by row: max abs diff %9.2e (tol 1e-9)", rows(FD), d))
    d = orc_mad(orc_pex(orc_ri(Ys, n, E, 2, 2), ob), ep)
    orc_chk(d < 1e-12, sprintf("B10 exact p-values, plain shares over the brute-force enumeration vs e(ri_p): max abs diff %9.2e (tol 1e-12)", d))
}

// ---- block B2: the same design, sampled. E = the brute-force enumeration
void orc_blockB2(real matrix Ys, real colvector n, real colvector g, real colvector s, real matrix F,
                 real matrix E, real matrix GR, real rowvector eb, real matrix ed, real rowvector ep,
                 real rowvector sc)
{
    real scalar R, G, d, nt, k
    real matrix FD, od
    real rowvector ob, q
    real colvector fx, lv, us, idx, ec
    R = rows(GR); G = rows(g); lv = uniqrows(g)
    if (sc[3] != R | rows(F) != R + 1 | cols(F) != G + 1) {
        orc_chk(0, sprintf("B22 expected %g completed draws and a conforming risave() file (completed %g, file %g x %g); B23-B29 not run", R, sc[3], rows(F), cols(F) - 1))
        return
    }
    FD = F[|2, 2 \ ., .|]
    orc_chk(FD == GR, sprintf("B22 stored draws = hand replay (one jumble() per stratum, the single-cluster and one-label strata included): %g of %g entries differ (exact)", sum(FD :!= GR), R*G))
    fx = orc_fixed(g, s); ec = orc_code(E, lv)
    orc_chk(orc_keeps(FD, g, s) & all(select(FD, fx') :== select(g, fx)'), sprintf("B23 all %g draws keep every stratum's label counts; the %g clusters of the single-cluster and one-label strata never move", R, sum(fx)))
    nt = 0
    for (k = 1; k <= R; k++) nt = nt + !anyof(ec, orc_code(FD[k, ], lv))
    orc_chk(nt == 0, sprintf("B24 every draw is one of the %g within-stratum assignments (%g draws outside the set; %g distinct among %g draws)", rows(E), nt, rows(uniqrows(FD)), R))
    ob = orc_est(Ys, n, g, 2, 2); od = orc_ri(Ys, n, GR, 2, 2); d = orc_mad(od, ed)
    orc_chk(orc_mad(ob, eb) < 1e-9 & d < 1e-9, sprintf("B25 hand estimator on the hand replay vs e(ridist_b), %g x 6: max abs diff %9.2e (tol 1e-9)", R, d))
    nt = sum(rowsum(GR :== g') :== G); d = orc_mad(orc_padd(od, ob), ep)
    orc_chk(d < 1e-12, sprintf("B26 hand p-values vs e(ri_p): max abs diff %9.2e (tol 1e-12); %g draws repeat the observed assignment and count as ties in both tails", d, nt))
    us = uniqrows(s)
    for (k = 1; k <= rows(us); k++) {
        idx = selectindex(s :== us[k])
        if (rows(uniqrows(g[idx])) < 2) continue
        d = orc_count(g[idx], J(rows(idx), 1, 1)); q = orc_gof(orc_code(FD[, idx], lv), d)
        orc_chk(q[3] > .001 & q[3] < .999, sprintf("B27 (stratum %g) its %g arrangements equally frequent over %g draws: chi2(%g) = %6.2f, p = %6.4f (pass: .001 < p < .999)", us[k], d, R, q[2], q[1], q[3]))
    }
    q = orc_gof(orc_code(FD, lv), rows(E))
    orc_chk(q[3] > .001 & q[3] < .999, sprintf("B28 the %g joint assignments equally frequent over %g draws: chi2(%g) = %6.2f, p = %6.4f (pass: .001 < p < .999)", rows(E), R, q[2], q[1], q[3]))
    // the replay rule that B22 shows wooldid follows, at a sample large enough to see its law (reference only)
    rseed(60221)
    q = orc_gof(orc_code(orc_replay(g, s, 36000), lv), rows(E))
    orc_chk(q[3] > .001 & q[3] < .999, sprintf("B29 the replay rule itself, 36000 hand draws: the %g assignments equally frequent: chi2(%g) = %6.2f, p = %6.4f (pass: .001 < p < .999)", rows(E), q[2], q[1], q[3]))
}
end

* ================================================================================================
* data (fixed seeds) and Stata-side helpers
* ================================================================================================
* outcome: unit effect + cluster effect + period trend (slope by mod(cluster, 3)) + cluster-by-period shock
* + AR(1) unit error + effect (1 at onset, growing .2 a period). Units: id = 10*cluster + 1..nu_
cap program drop orc_y
program define orc_y
    * every sort below is on a unique key, so the data do not depend on how Stata breaks sort ties
    sort st
    gen double as_ = rnormal(0, .5)
    qui expand 8
    bys st: gen int t = _n
    sort st t
    gen double s_ = rnormal(0, .4)
    qui expand nu_
    bys st t: gen int u_ = _n
    gen long id = st*10 + u_
    sort id t
    gen double ai_ = rnormal()
    qui by id: replace ai_ = ai_[1]
    gen double e_ = rnormal()
    qui by id: replace e_ = .5*e_[_n-1] + sqrt(.75)*e_ if _n > 1
    gen double coh = cond(ttre < ., ttre, 99)
    gen double y = ai_ + as_ + .3*t + .05*mod(st, 3)*t + s_ + e_ + cond(ttre < . & t >= ttre, 1 + .2*(t - ttre), 0)
    drop nu_ as_ ai_ e_ s_ u_
    sort id t
end
* design A: 60 clusters of 2-5 units, 8 periods; strata reg = 1 + mod(st, 3) (interleaved in cluster order);
* clusters at onset 5 / onset 7 / never: stratum 1: 4 / 3 / 13, stratum 2: 2 / 5 / 13, stratum 3: 3 / 2 / 15
cap program drop orc_dgpA
program define orc_dgpA
    drop _all
    set seed 9001
    qui set obs 60
    gen long st = _n
    gen int reg = 1 + mod(st, 3)
    gen double u_ = runiform()
    bys reg (u_): gen int k_ = _n
    qui gen double ttre = .
    qui replace ttre = 5 if (reg == 1 & k_ <= 4) | (reg == 2 & k_ <= 2) | (reg == 3 & k_ <= 3)
    qui replace ttre = 7 if (reg == 1 & inrange(k_, 5, 7)) | (reg == 2 & inrange(k_, 3, 7)) | (reg == 3 & inrange(k_, 4, 5))
    gen int nu_ = 2 + mod(st*7, 4)
    drop u_ k_
    orc_y
end
* design B: 14 clusters of 2-4 units, 8 periods. Strata (value: clusters -> onsets); the values are neither
* consecutive nor all positive integers, and the strata interleave in cluster order:
*   -3: 1 6 8 13 -> . 5 5 .   (6 arrangements)      2.5: 2 5 9 12 -> 5 . 7 .  (12 arrangements)
*   30: 3 10 14 -> all never  (one label)           40: 4 -> 7  (single cluster)      50: 7 11 -> both 5 (one label)
cap program drop orc_dgpB
program define orc_dgpB
    drop _all
    set seed 9002
    qui set obs 14
    gen long st = _n
    gen double reg = -3*inlist(st, 1, 6, 8, 13) + 2.5*inlist(st, 2, 5, 9, 12) + 30*inlist(st, 3, 10, 14) + 40*(st == 4) + 50*inlist(st, 7, 11)
    qui gen double ttre = .
    qui replace ttre = 5 if inlist(st, 6, 8, 2, 7, 11)
    qui replace ttre = 7 if inlist(st, 9, 4)
    gen int nu_ = 2 + mod(st, 3)
    orc_y
end
* cluster sums, wide, into Mata: ORC_Ys (G x T), ORC_n, ORC_g, ORC_s, ORC_cl, all in ascending cluster order
cap program drop orc_load
program define orc_load
    preserve
    collapse (sum) y (count) n_ = y (first) ttre reg, by(st t)
    qui reshape wide y n_, i(st) j(t)
    sort st
    forvalues j = 2/8 {
        assert n_`j' == n_1
    }
    mata: ORC_Ys = st_data(., "y1 y2 y3 y4 y5 y6 y7 y8"); ORC_n = st_data(., "n_1"); ORC_g = st_data(., "ttre"); ORC_s = st_data(., "reg"); ORC_cl = st_data(., "st")
    restore
end
* the six rows by a brute-force dummy regression (built-in areg) for the onset held in variable `1': matrix ORC_RO
cap program drop orc_areg
program define orc_areg
    args onv
    tempvar cell
    qui gen long `cell' = cond(`onv' < . & t >= max(`onv' - 2, 2), `onv'*100 + t, 0)
    qui areg y ib0.`cell' i.t, absorb(id)
    qui levelsof `cell' if `cell' > 0, local(cs)
    tempname N D
    matrix `N' = J(1, 6, 0)
    matrix `D' = J(1, 6, 0)
    foreach c of local cs {
        qui count if `cell' == `c'
        local w = r(N)
        local h = mod(`c', 100) - floor(`c'/100)
        local j = cond(`h' >= 0, 1, 2)
        matrix `N'[1, `j'] = `N'[1, `j'] + `w'*_b[`c'.`cell']
        matrix `D'[1, `j'] = `D'[1, `j'] + `w'
        if inrange(`h', -2, 1) {
            local j = 5 + `h'
            matrix `N'[1, `j'] = `N'[1, `j'] + `w'*_b[`c'.`cell']
            matrix `D'[1, `j'] = `D'[1, `j'] + `w'
        }
    }
    mata: st_matrix("ORC_RO", st_matrix("`N'") :/ st_matrix("`D'"))
end
* e() of the run just made, into Mata; then the assignment block of its risave() file (and erase the file)
cap program drop orc_grab
program define orc_grab
    args fn
    mata: ORC_eb = st_matrix("e(b)"); ORC_ed = st_matrix("e(ridist_b)"); ORC_ep = st_matrix("e(ri_p)"); ORC_nps = st_global("e(ri_npossible_str)")
    mata: ORC_sc = (st_numscalar("e(ri_npossible)"), st_numscalar("e(ri_reps)"), st_numscalar("e(ri_completed)"), st_numscalar("e(ri_failed)"), st_numscalar("e(ri_exact)"))
    mata: ORC_F = J(0, 0, .)
    cap confirm file "`fn'.dta"
    if _rc == 0 {
        tempname fr
        frame create `fr'
        frame `fr' {
            qui use "`fn'.dta", clear
            sort _rep
            mata: ORC_F = orc_getasg(ORC_cl)
        }
        frame drop `fr'
        cap erase "`fn'.dta"
    }
end

* ================================================================================================
* the checks
* ================================================================================================
cap program drop orc_main
program define orc_main
    local es "att espostlength(2) esprelength(2)"

    * ---------------- A: sampled draws, three interleaved strata -------------------------------------------
    orc_dgpA
    orc_load
    cap erase orcstrata_A.dta
    cap qui wooldid y coh t ttre, `es' cluster(st) fe(id) randinf(shuffle) ristrata(reg) reps(199) rseed(4711) risave(orcstrata_A, replace)
    local rc = _rc
    mata: orc_chk(`rc' == 0, "A01 wooldid y coh t ttre, att cluster(st) fe(id) randinf(shuffle) ristrata(reg) reps(199) rseed(4711) runs (rc `rc')" + (`rc' == 0 ? "" : "; A02-A13 not run"))
    if `rc' == 0 {
        orc_grab orcstrata_A
        * the hand replay, from the same seed
        set seed 4711
        mata: ORC_GRA = orc_replay(ORC_g, ORC_s, 199)
        * control for A14: the same number of UNstratified shuffles from the same seed
        set seed 4711
        mata: ORC_GUA = orc_replay(ORC_g, J(rows(ORC_g), 1, 1), 199)
        * the hand estimator against a brute-force dummy regression: observed assignment and replayed draws 1, 2
        mata: ORC_ad = 0
        forvalues r = 0/2 {
            mata: ORC_gv = (`r' == 0 ? ORC_g : ORC_GRA[max((`r', 1)), ]')
            mata: orc_put(ORC_gv, ORC_cl, "st", "orc_on")
            orc_areg orc_on
            mata: ORC_ad = max((ORC_ad, orc_mad(st_matrix("ORC_RO"), orc_est(ORC_Ys, ORC_n, ORC_gv, 2, 2))))
        }
        mata: orc_blockA(ORC_Ys, ORC_n, ORC_g, ORC_s, ORC_F, ORC_GRA, ORC_GUA, ORC_eb, ORC_ed, ORC_ep, ORC_sc, ORC_nps, ORC_ad)

        * ------------ A2: i = the cluster (no cohort check), same seed ------------------------------------
        cap erase orcstrata_A2.dta
        cap qui wooldid y st t ttre, `es' cluster(st) randinf(shuffle) ristrata(reg) reps(29) rseed(4711) risave(orcstrata_A2, replace)
        local rc = _rc
        mata: orc_chk(`rc' == 0, "A21 wooldid y st t ttre, att cluster(st) randinf(shuffle) ristrata(reg) reps(29) rseed(4711) runs (rc `rc')" + (`rc' == 0 ? "" : "; A22-A24 not run"))
        if `rc' == 0 {
            orc_grab orcstrata_A2
            mata: orc_blockA2(ORC_Ys, ORC_n, ORC_g, ORC_s, ORC_F, ORC_GRA, ORC_eb, ORC_ed, ORC_ep, ORC_sc, 29)
        }

        * ------------ A3: subgroups(sg) with ristrata(sg), the use wooldid's own caution recommends ------
        gen byte sg = reg
        cap erase orcstrata_A3.dta
        cap qui wooldid y st t ttre, att cluster(st) subgroups(sg) randinf(shuffle) ristrata(sg) reps(29) rseed(4711) risave(orcstrata_A3, replace)
        local rc = _rc
        mata: orc_chk(`rc' == 0, "A31 wooldid y st t ttre, att cluster(st) subgroups(sg) randinf(shuffle) ristrata(sg) reps(29) rseed(4711) runs (rc `rc')" + (`rc' == 0 ? "" : "; A32-A34 not run"))
        if `rc' == 0 {
            orc_grab orcstrata_A3
            mata: orc_blockA3(ORC_Ys, ORC_n, ORC_g, ORC_s, ORC_F, ORC_GRA, ORC_eb, ORC_ed, ORC_ep, ORC_sc, 29)
        }
    }

    * ---------------- B: riexact; single-cluster and one-label strata ------------------------------------
    orc_dgpB
    orc_load
    mata: ORC_E = orc_enum(ORC_g, ORC_s)
    cap erase orcstrata_B.dta
    cap qui wooldid y coh t ttre, `es' cluster(st) fe(id) randinf(shuffle) ristrata(reg) riexact risave(orcstrata_B, replace)
    local rc = _rc
    mata: orc_chk(`rc' == 0, "B01 wooldid y coh t ttre, att cluster(st) fe(id) randinf(shuffle) ristrata(reg) riexact runs (rc `rc')" + (`rc' == 0 ? "" : "; B02-B10 not run"))
    if `rc' == 0 {
        orc_grab orcstrata_B
        mata: orc_blockB(ORC_Ys, ORC_n, ORC_g, ORC_s, ORC_F, ORC_E, ORC_eb, ORC_ed, ORC_ep, ORC_sc, ORC_nps)
    }

    * ---------------- B2: the same design, 360 sampled draws ------------------------------------------------
    cap erase orcstrata_B2.dta
    cap qui wooldid y coh t ttre, `es' cluster(st) fe(id) randinf(shuffle) ristrata(reg) reps(360) rseed(5309) risave(orcstrata_B2, replace)
    local rc = _rc
    mata: orc_chk(`rc' == 0, "B21 the same with reps(360) rseed(5309) in place of riexact runs (rc `rc')" + (`rc' == 0 ? "" : "; B22-B28 not run"))
    if `rc' == 0 {
        orc_grab orcstrata_B2
        set seed 5309
        mata: ORC_GRB = orc_replay(ORC_g, ORC_s, 360)
        mata: orc_blockB2(ORC_Ys, ORC_n, ORC_g, ORC_s, ORC_F, ORC_E, ORC_GRB, ORC_eb, ORC_ed, ORC_ep, ORC_sc)
    }

    * ---------------- C: refusals (design B data) -----------------------------------------------------------
    local cmd "wooldid y coh t ttre, `es' cluster(st) fe(id)"
    * C01 one unit of cluster 5 (which has 4 units) sits in another stratum
    qui su id if st == 5, meanonly
    gen double reg_two = cond(id == r(min), -3, reg)
    cap qui `cmd' randinf(shuffle) ristrata(reg_two) reps(5) rseed(1)
    local rc = _rc
    mata: orc_chk(`rc' == 459, "C01 a cluster with units in two strata is refused (rc `rc'; frozen build: 459). Help: each cluster must belong to a single stratum")
    * C02 the stratum is missing for one whole cluster
    qui gen double reg_mis = cond(st == 3, ., reg)
    cap qui `cmd' randinf(shuffle) ristrata(reg_mis) reps(5) rseed(1)
    local rc = _rc
    mata: orc_chk(`rc' == 459, "C02 a cluster with a missing stratum value is refused (rc `rc'; frozen build: 459)")
    * C03 ristrata() with randinf(probabilities); the same command without ristrata() is the control arm
    local pp "(ttre 5 7 .)"
    forvalues c = 1/14 {
        local pp "`pp' (`c' .3 .2 .5)"
    }
    cap qui `cmd' randinf(probabilities) riprobs(`pp') ristrata(reg) reps(3) rseed(1)
    local rc = _rc
    cap qui `cmd' randinf(probabilities) riprobs(`pp') reps(3) rseed(1)
    local rc0 = _rc
    mata: orc_chk(`rc' == 198 & `rc0' == 0, "C03 ristrata() with randinf(probabilities) is refused (rc `rc'; frozen build: 198); without ristrata() the same command runs (rc `rc0'). Help: only with randinf(shuffle)")
    * C04 strata that each hold one label (the onset cohort itself as the stratum): one possible assignment
    cap qui `cmd' randinf(shuffle) ristrata(coh) reps(5) rseed(1)
    local rc = _rc
    mata: orc_chk(`rc' == 459, "C04 strata that leave one possible assignment (ristrata(coh)) are refused (rc `rc'; frozen build: 459). The help does not mention this case")
end

local rcmain = `rcload'
if `rcload' == 0 {
    cap noi orc_main
    local rcmain = _rc
}
if `rcload' != 0 dis as error "FAIL the ado could not be loaded (rc `rcload'); no check was run"
else if `rcmain' != 0 dis as error "FAIL the oracle stopped with rc `rcmain' before finishing; the checks after the last line above were not run"
if `rcmain' != 0 global ORC_NFAIL = $ORC_NFAIL + 1
foreach f in orcstrata_A orcstrata_A2 orcstrata_A3 orcstrata_B orcstrata_B2 {
    cap erase `f'.dta
}
timer off 99
qui timer list 99
dis as text "checks: $ORC_NCHK   failed: $ORC_NFAIL   seconds: " %5.1f r(t99)
if $ORC_NFAIL == 0 dis as text "ORACLE_RI_STRATA_ALL_PASS"
else dis as text "ORACLE_RI_STRATA_FAILS=$ORC_NFAIL"

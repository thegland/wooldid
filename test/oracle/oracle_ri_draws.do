* oracle_ri_draws.do - self-checking oracle for the draws randinf(shuffle) saves and the p-values
* the results table builds from them
* ---------------------------------------------------------------------------------------------
* WHAT IT CHECKS
*   The object is the risave() file: one row per reassignment plus row 0 with the observed
*   estimates, and one onset_<cluster> column per cluster holding the onset that cluster carried
*   in that reassignment. Reference: plain Stata data commands and a hand OLS in Mata; NO wooldid
*   code on the reference side.
*
*   Cases (all built here from fixed seeds):
*     A  recommended geometry (i = onset cohort, fe(id), cluster(st)), 48 clusters x 9 periods,
*        onsets 5 and 7 + never treated, att and att_it, 3 pre- and 4 post-treatment horizons,
*        reps(149), default (equal-tailed) table p-values.
*          A1, A2  the file: 149 completed reassignments = e(ridist_b), row 0 = e(ri_comparator_b)
*                  = e(b)
*          A4      the file's event-study columns against the relyr column of e(wdidmainresults)
*          A10     e(ri_p) of every horizon = the equal-tailed add-one share of the saved draws
*          A12     END TO END: every saved row re-estimated by a hand OLS (Mata, double demeaning
*                  + cell dummies) from its saved assignment alone, so the only wooldid numbers on
*                  that chain are the assignments
*     B  subgroups(sg) with i = cluster, ristrata(sg), riabs, 40 clusters x 7 periods.
*          B1      the file, as in A1-A2
*          B9      e(ri_p) = the absolute-value add-one share of the saved draws in all 15 horizon
*                  cells (full sample and both subgroups)
*     D  esfixedbaseperiod with one post-treatment horizon.
*          D1      espostlength(1) gives exactly one post-treatment ES_att row
*          D2      the file's pre-treatment columns = every ES row with relyr < 0
*     E  riexact (8 clusters, 2 + 1 treated, 168 assignments; an enumeration needs few clusters,
*        so this is the one deliberately small design).
*          E1      168 = 8!/(2!1!5!) distinct assignments, each with 2 + 1 treated clusters, the
*                  observed one among them exactly once
*          E2      the file = e(ridist_b); row 0 = e(ri_comparator_b) = the observed assignment's
*                  own enumerated row
*   Not covered: replications with missing horizons, continuous-treatment (ame) horizons,
*   randinf(probabilities).
*
* TOLERANCES
*   Draw-file integrity (file = e(ridist_b), row 0 = e(ri_comparator_b)): exact.
*   Table p-values against the hand shares: 1e-12 absolute.
*   End-to-end leg: hand-estimated draws against the saved draws 1e-9.
*
* OUTPUT
*   One line per check, starting "ok" or with the four capital letters F-A-I-L. The last line is
*   the sentinel (..._ALL_PASS, or ..._FAILS=<n>), at column 1.
*   Build under test: global ORACLE_ADO if set, else the repo's wooldidinstall/wooldid.ado (run from test/oracle/).
*   Leaves no files behind (the risave() files are erased as soon as they are read).
* ---------------------------------------------------------------------------------------------
clear all
set more off
cap set processors 1
set linesize 255
timer clear
timer on 99

local adofile "../../wooldidinstall/wooldid.ado"
if `"$ORACLE_ADO"' != "" local adofile `"$ORACLE_ADO"'
quietly do `"`adofile'"'
di as txt `"build under test: `adofile'"'

global RD_NFAIL 0
global RD_NCHK 0

* ------------------------------------------------------------------ bookkeeping
cap program drop rd_chk
program define rd_chk
    args pass label
    global RD_NCHK = $RD_NCHK + 1
    if "`pass'" == "1" {
        di as txt "ok   `label'"
    }
    else {
        di as err "FA" "IL `label'"
        global RD_NFAIL = $RD_NFAIL + 1
    }
end

* ------------------------------------------------------------------ data
* Staggered adoption, assignment at the cluster (st) level, units nested in clusters, AR(1) unit
* errors plus a cluster-by-period shock. sg is a fixed cluster characteristic.
cap program drop mk_panel
program define mk_panel
    syntax , states(integer) units(integer) periods(integer) n1(integer) n2(integer) ///
             o1(integer) o2(integer) seed(integer) b0(real) b1(real) [pv(real 0) sgx(real 0) bysg]
    drop _all
    set seed `seed'
    qui set obs `states'
    gen long st = _n
    gen byte sg = 1 + mod(st, 2)
    gen double u = runiform()
    if "`bysg'" == "" {
        sort u
        gen double ttre = cond(_n <= `n1', `o1', cond(_n <= `n1' + `n2', `o2', .))
    }
    else {
        sort sg u
        by sg: gen double ttre = cond(_n <= `n1', `o1', cond(_n <= `n1' + `n2', `o2', .))
    }
    drop u
    sort st
    qui expand `units'
    sort st
    by st: gen int k = _n
    gen long id = (st - 1)*`units' + k
    sort id
    gen double ai = rnormal()
    qui expand `periods'
    sort id
    by id: gen int t = _n
    sort id t
    gen double e = rnormal()
    qui by id (t): replace e = .5*e[_n-1] + sqrt(.75)*e if _n > 1
    gen double v0 = rnormal()
    sort st t id
    qui by st t: gen double v = .4*v0[1]
    gen double coh = cond(ttre < ., ttre, 99)
    gen double h = t - ttre
    gen double tau = 0
    qui replace tau = `b0' + `b1'*h + `sgx'*(sg == 2) if h >= 0 & h < .
    qui replace tau = `pv' if h == -1
    gen double y = ai + .3*t + v + e + tau
    drop k ai e v0 v h tau
    sort id t
end

* ------------------------------------------------------------------ the reference
* hand table p-values of one column of the risave() file in memory: equal-tailed add-one (the
* default table convention) and absolute-value add-one (riabs)
cap program drop tp_hand
program define tp_hand, rclass
    syntax varname
    tempname ob
    qui summarize `varlist' if _rep == 0, meanonly
    scalar `ob' = r(min)
    qui count if _rep > 0 & `varlist' < .
    local n = r(N)
    qui count if _rep > 0 & `varlist' <= `ob'
    local m0 = r(N)
    qui count if _rep > 0 & `varlist' >= `ob' & `varlist' < .
    local m1 = r(N)
    qui count if _rep > 0 & abs(`varlist') >= abs(`ob') & `varlist' < .
    local ma = r(N)
    return scalar p_eq = min(1, 2*min((1 + `m0')/(`n' + 1), (1 + `m1')/(`n' + 1)))
    return scalar p_abs = (1 + `ma')/(`n' + 1)
end

mata:
// double demeaning of an N x T matrix (unit and period means), balanced panel
real matrix hd_dm(real matrix M)
{
    return(M :- rowsum(M):/cols(M) :- colsum(M):/rows(M) :+ sum(M)/(rows(M)*cols(M)))
}
// hand event study, no wooldid code: OLS of y on unit dummies, period dummies and one dummy
// per (onset cohort g, period t) with t >= max(g - P, 2). Returns the horizons -P..K-1 as the
// cell-size-weighted mean of the cell coefficients (att) and then as their simple mean (att_it)
real rowvector hd_es(real matrix Y, real colvector g, real scalar P, real scalar K)
{
    real scalar N, T, k, t, j, h
    real colvector lev, b, sel
    real matrix cells, X, D
    real rowvector out
    N = rows(Y); T = cols(Y)
    lev = uniqrows(select(g, g :< .))
    cells = J(0, 3, .)
    for (k = 1; k <= rows(lev); k++) {
        for (t = max((lev[k] - P, 2)); t <= T; t++) cells = cells \ (lev[k], t, sum(g :== lev[k]))
    }
    X = J(N*T, rows(cells), 0)
    for (j = 1; j <= rows(cells); j++) {
        D = J(N, T, 0)
        D[., cells[j, 2]] = (g :== cells[j, 1])
        X[., j] = vec(hd_dm(D))
    }
    b = invsym(cross(X, X))*cross(X, vec(hd_dm(Y)))
    out = J(1, 2*(P + K), .)
    for (h = -P; h < K; h++) {
        sel = (cells[., 2] :- cells[., 1]) :== h
        out[h + P + 1] = sum(select(b :* cells[., 3], sel))/sum(select(cells[., 3], sel))
        out[P + K + h + P + 1] = mean(select(b, sel))
    }
    return(out)
}
end

* =============================================================================================
* CASE A - recommended geometry, att + att_it, 3 pre and 4 post horizons, default table p-values
* =============================================================================================
cap noi {
    mk_panel, states(48) units(3) periods(9) n1(10) n2(8) o1(5) o2(7) seed(20261201) b0(.3) b1(.1)
    tempfile panelA
    qui save "`panelA'"
    cap erase orc_rd_A.dta
    wooldid y coh t ttre, att att_it cluster(st) fe(id) randinf(shuffle) reps(149) rseed(101) risave(orc_rd_A, replace) espostlength(4) esprelength(3)
    matrix PD = e(ridist_b)
    matrix PC = e(ri_comparator_b)
    matrix EB = e(b)
    matrix PP = e(ri_p)
    matrix WM = e(wdidmainresults)
    * unit-level outcomes for the end-to-end leg
    sort id t
    mata: YA = colshape(st_data(., "y"), 9); STA = colshape(st_data(., "st"), 9)[., 1]
    use orc_rd_A, clear
    erase orc_rd_A.dta
    sort _rep

    * --- A1, A2 the draw file is what the kernel ranked
    qui count if _rep == 0
    local n0 = r(N)
    qui count if _rep > 0
    rd_chk `=(`n0' == 1 & r(N) == 149 & e(ri_completed) == 149 & e(ri_exact) == 0)' "A1 risave() file: one observed row (_rep 0) and 149 reassignments, all completed, sampled"
    local evars : colnames PD
    mata: st_numscalar("rd_d1", max(abs(st_data(selectindex(st_data(., "_rep") :> 0), tokens(st_local("evars"))) :- st_matrix("PD"))))
    mata: st_numscalar("rd_d2", max(abs(st_data(selectindex(st_data(., "_rep") :== 0), tokens(st_local("evars"))) :- st_matrix("PC"))))
    mata: st_numscalar("rd_d3", max(abs(st_matrix("PC") :- st_matrix("EB"))))
    rd_chk `=(rd_d1 == 0 & rd_d2 == 0 & rd_d3 == 0)' "A2 risave() draws = e(ridist_b), row 0 = e(ri_comparator_b) = e(b): exact"

    * --- A4 the file's event-study columns are the event-study rows of the results table, split by relyr
    local rn : rowfullnames WM
    local fpost
    local fpre
    local fposti
    local fprei
    local r 0
    foreach nm of local rn {
        local ++r
        gettoken eq hz : nm, parse(":")
        local hz = subinstr("`hz'", ":", "", 1)
        if "`eq'" == "ES_att" & WM[`r', 7] >= 0 & WM[`r', 7] < . local fpost `fpost' ES_att_`hz'
        if "`eq'" == "ES_att" & WM[`r', 7] < 0 local fpre `fpre' ES_att_`hz'
        if "`eq'" == "ES_att_it" & WM[`r', 7] >= 0 & WM[`r', 7] < . local fposti `fposti' ES_att_it_`hz'
        if "`eq'" == "ES_att_it" & WM[`r', 7] < 0 local fprei `fprei' ES_att_it_`hz'
    }
    unab vpost : ES_att_post*
    unab vpre : ES_att_pre*
    unab vposti : ES_att_it_post*
    unab vprei : ES_att_it_pre*
    rd_chk `=("`fpost'" == "`vpost'" & "`fpre'" == "`vpre'" & "`fposti'" == "`vposti'" & "`fprei'" == "`vprei'" & `: word count `vpost'' == 4 & `: word count `vpre'' == 3)' "A4 the risave() file's event-study columns match relyr in e(wdidmainresults): post = relyr >= 0 (4 horizons), pre = relyr < 0 (3 horizons), per estimand"

    * --- A10 the table p-values: hand equal-tailed add-one share of the saved draws
    local dmax 0
    local ncell 0
    foreach v in `vpost' `vpre' `vposti' `vprei' {
        local ++ncell
        tp_hand `v'
        local d = abs(PP[1, colnumb(PP, "`v'")] - r(p_eq))
        if `d' > `dmax' local dmax = `d'
    }
    rd_chk `=(`dmax' <= 1e-12 & `ncell' == 14)' "A10 e(ri_p) of the 14 horizon columns = hand equal-tailed add-one p of the saved draws (tol 1e-12)"

    * --- A12 end to end: re-estimate every saved row by hand from its saved assignment
    unab ons : onset_*
    local nons : word count `ons'
    mata: GA = st_data(., "onset_" :+ strofreal(1..48))
    mata: HD = J(rows(GA), 14, .)
    mata: for (i = 1; i <= rows(GA); i++) HD[i, .] = hd_es(YA, GA[i, STA']', 3, 4)
    mata: st_numscalar("rd_e1", max(abs(HD :- st_data(., tokens(st_local("vpre") + " " + st_local("vpost") + " " + st_local("vprei") + " " + st_local("vposti"))))))
    rd_chk `=(`nons' == 48 & rd_e1 <= 1e-9)' "A12 end-to-end: hand OLS on the saved assignments reproduces all 150 x 14 saved horizon estimates, max|diff| `: di %8.1e rd_e1' (tol 1e-9)"
}
if _rc rd_chk 0 "A  case A ran to the end (rc = `=_rc')"
cap erase orc_rd_A.dta

* =============================================================================================
* CASE B - subgroups (i = cluster), ristrata(sg), riabs
* =============================================================================================
cap noi {
    mk_panel, states(40) units(2) periods(7) n1(5) n2(4) o1(4) o2(5) seed(20261111) b0(.25) b1(.1) sgx(.3) bysg
    cap erase orc_rd_B.dta
    wooldid y st t ttre, att cluster(st) fe(id) subgroups(sg) randinf(shuffle) ristrata(sg) reps(29) rseed(202) risave(orc_rd_B, replace) espostlength(3) esprelength(2) riabs
    matrix PD = e(ridist_b)
    matrix PC = e(ri_comparator_b)
    matrix PP = e(ri_p)
    use orc_rd_B, clear
    erase orc_rd_B.dta
    sort _rep
    local evars : colnames PD
    mata: st_numscalar("rd_d1", max(abs(st_data(selectindex(st_data(., "_rep") :> 0), tokens(st_local("evars"))) :- st_matrix("PD"))))
    mata: st_numscalar("rd_d2", max(abs(st_data(selectindex(st_data(., "_rep") :== 0), tokens(st_local("evars"))) :- st_matrix("PC"))))
    qui count if _rep > 0
    rd_chk `=(r(N) == 29 & rd_d1 == 0 & rd_d2 == 0 & e(ri_abs) == 1)' "B1 risave() file: 29 reassignments = e(ridist_b), row 0 = e(ri_comparator_b): exact; riabs run"
    unab v1 : ES_att_post*
    unab v2 : ES_att_pre*
    unab v3 : ES_att_SG1_post*
    unab v4 : ES_att_SG1_pre*
    unab v5 : ES_att_SG2_post*
    unab v6 : ES_att_SG2_pre*
    * under riabs the table's p is the absolute-value add-one share
    local dmax 0
    local ncell 0
    foreach v in `v1' `v2' `v3' `v4' `v5' `v6' {
        local ++ncell
        tp_hand `v'
        local d = abs(PP[1, colnumb(PP, "`v'")] - r(p_abs))
        if `d' > `dmax' local dmax = `d'
    }
    rd_chk `=(`dmax' <= 1e-12 & `ncell' == 15)' "B9 under riabs: e(ri_p) = hand absolute-value add-one p in all 15 horizon cells (tol 1e-12)"
}
if _rc rd_chk 0 "B  case B ran to the end (rc = `=_rc')"
cap erase orc_rd_B.dta

* =============================================================================================
* CASE D - esfixedbaseperiod, one post-treatment horizon: the pre-treatment columns of the file
* =============================================================================================
cap noi {
    use "`panelA'", clear
    cap erase orc_rd_D.dta
    wooldid y coh t ttre, att cluster(st) fe(id) randinf(shuffle) reps(19) rseed(404) risave(orc_rd_D, replace) espostlength(1) esprelength(3) esfixedbaseperiod
    matrix WM = e(wdidmainresults)
    local rn : rowfullnames WM
    local fpre
    local npost 0
    local r 0
    foreach nm of local rn {
        local ++r
        gettoken eq hz : nm, parse(":")
        local hz = subinstr("`hz'", ":", "", 1)
        if "`eq'" == "ES_att" & WM[`r', 7] >= 0 & WM[`r', 7] < . local ++npost
        if "`eq'" == "ES_att" & WM[`r', 7] < 0 local fpre `fpre' ES_att_`hz'
    }
    rd_chk `=(`npost' == 1)' "D1 espostlength(1): exactly one post-treatment ES_att row in e(wdidmainresults) (found `npost')"
    use orc_rd_D, clear
    erase orc_rd_D.dta
    sort _rep
    unab v2 : ES_att_pre*
    rd_chk `=("`fpre'" == "`v2'" & `: word count `v2'' >= 2)' "D2 the risave() file's pre-treatment columns = every ES row with relyr < 0 under esfixedbaseperiod: `v2'"
}
if _rc rd_chk 0 "D  case D ran to the end (rc = `=_rc')"
cap erase orc_rd_D.dta

* =============================================================================================
* CASE E - riexact: every assignment enumerated
* =============================================================================================
cap noi {
    mk_panel, states(8) units(4) periods(8) n1(2) n2(1) o1(4) o2(6) seed(20261112) b0(.6) b1(.1)
    cap erase orc_rd_E.dta
    wooldid y coh t ttre, att cluster(st) fe(id) randinf(shuffle) riexact risave(orc_rd_E, replace) espostlength(3) esprelength(2)
    matrix PD = e(ridist_b)
    matrix PC = e(ri_comparator_b)
    local M = e(ri_npossible)
    local ex = e(ri_exact)
    use orc_rd_E, clear
    erase orc_rd_E.dta
    sort _rep
    * the enumeration by hand: 8!/(2! 1! 5!) = 168 distinct assignments, the observed one among them once
    unab ons : onset_*
    gen byte obsasg = _rep > 0
    foreach o of local ons {
        qui replace obsasg = 0 if `o' != `o'[1]
    }
    qui count if obsasg == 1
    local nobs = r(N)
    preserve
    qui keep if _rep > 0
    qui duplicates drop `ons', force
    local ndist = _N
    restore
    egen int n4 = anycount(`ons'), values(4)
    egen int n6 = anycount(`ons'), values(6)
    qui count if _rep > 0 & (n4 != 2 | n6 != 1)
    local nbad = r(N)
    rd_chk `=(`ex' == 1 & `M' == 168 & `M' == comb(8, 2)*comb(6, 1) & `ndist' == 168 & `nobs' == 1 & `nbad' == 0)' "E1 riexact: 168 = 8!/(2!1!5!) distinct assignments, each with 2 + 1 treated clusters, the observed one among them exactly once"
    local evars : colnames PD
    mata: st_numscalar("rd_d1", max(abs(st_data(selectindex(st_data(., "_rep") :> 0), tokens(st_local("evars"))) :- st_matrix("PD"))))
    mata: st_numscalar("rd_d2", max(abs(st_data(selectindex(st_data(., "_rep") :== 0), tokens(st_local("evars"))) :- st_matrix("PC"))))
    mata: st_numscalar("rd_d3", max(abs(st_data(selectindex(st_data(., "obsasg") :== 1), tokens(st_local("evars"))) :- st_matrix("PC"))))
    rd_chk `=(rd_d1 == 0 & rd_d2 == 0 & rd_d3 == 0)' "E2 risave() draws = e(ridist_b); row 0 = e(ri_comparator_b) = the observed assignment's own enumerated row: exact"
}
if _rc rd_chk 0 "E  case E ran to the end (rc = `=_rc')"
cap erase orc_rd_E.dta

* =============================================================================================
* the sentinel
* =============================================================================================
foreach f in A B D E {
    cap erase orc_rd_`f'.dta
}
timer off 99
qui timer list 99
di as txt "checks run: $RD_NCHK    runtime: " %5.1f r(t99) " s"
* the sentinel is assembled from pieces so that the echoed commands never contain it
local sent = "ORACLE_RI_" + "DRAWS"
local tail = cond($RD_NFAIL == 0, "_ALL" + "_PASS", "_FAI" + "LS=$RD_NFAIL")
di "`sent'`tail'"

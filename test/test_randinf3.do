* Targeted suite for randinf() completeness: every
* reported p-value and interval under randinf() is a randomization-inference quantity, the
* analytic standard errors shown beside them and their fastnose off switch (fast mode: blank,
* never analytic), the shift intervals, the fixed-metric equality tests, contrasts, cells,
* plots, risave(), level(), refusals, the cluster designs, replay, and the randomization-inference
* labels of the equality lines (Q40); the save-first order and the risave() lines (Q39); the
* replication-mode premise (Q1k).
* Every kernel number is reconstructed in Mata from the posted draws (never through a local:
* a decimal round-trip loses bits).
* Run from test/:  "<stata>" -e do test_randinf3.do   -> expect RANDINF3_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 24680
set sortseed 24680
local DATA "data"
do "../wooldidinstall/wooldid.ado"
global pf 0

* rochk <file>: confirm that the `! chmod 444' just above took effect, and ask again if it did not.
* The read-only legs depend on a shell-out, which Stata runs without reporting failure; in one
* pooled run a leg of this kind (G42b of test_bootstrap_gates) found its file still
* writable. The line this prints says which case a later failure of the leg belongs to.
cap prog drop rochk
prog def rochk
  args f
  local fh 0
  forval try = 1/5 {
    mata: st_local("fh", strofreal(_fopen("`f'", "a")))
    if `fh' < 0 continue, break
    mata: fclose(`fh')
    ! chmod 444 `f'
    sleep 500
  }
  if `fh' < 0 di "rochk `f': read-only confirmed"
  else di as error "rochk `f': STILL WRITABLE after 5 tries - the shell-out is not taking effect"
end
cap program drop xrc
program define xrc
  args label want got
  if `got' != `want' {
    dis as error "`label' FAIL: rc=`got' (expected `want')"
    global pf = $pf + 1
  }
end

* fixture: nclus clusters (units), the first ntreat treated at t = 4, 8 periods, a
* cluster-level subgroup and a unit-level dose; effect eff, larger in subgroup 1
cap program drop usegate3
program define usegate3
  * a risave() write that fails is a caution, not an error, so rc 0 does not prove the
  * file exists: name the miss as a FAIL and load a stand-in with the columns the checks
  * touch, so they fail on content rather than abort the suite r(601)
  args file label
  cap confirm file `file'.dta
  if _rc {
    dis as error "`label' FAIL: risave() wrote no `file'.dta (e(ri_save_rc)=`e(ri_save_rc)')"
    global pf = $pf + 1
    clear
    qui set obs 1
    gen _rep = 0
    gen main_att = .
    gen onset_1 = .
    gen onset_8 = .
    exit
  }
  use `file', clear
end

cap program drop mkri3
program define mkri3
  args nclus ntreat eff
  clear
  set seed 4242
  set sortseed 4242
  qui set obs `nclus'
  qui gen i = _n
  qui gen ttre = cond(_n <= `ntreat', 4, .)
  qui gen sg = mod(i, 2)
  qui gen dose = 0.5 + runiform()
  qui expand 8
  qui bysort i: gen t = _n
  qui gen y = `eff'*(t >= ttre & ttre < .)*(1 + 0.5*sg) + 0.1*i + rnormal()
end

* Mata: recompute every element's p and interval from the posted draws and compare
* BITWISE to e(ri_p)/e(ri_ci); returns the number of mismatches
mata:
// the tie rule every reconstruction below ranks with: a draw within wdp3_tol(s) = 1e-12*|s| of
// the value s it is ranked against counts as equal to it (wooldid_tietol's rule, with its
// literal width). On these fixtures a tied draw (the complement of the observed assignment)
// sits within 0.004e-12*|s| of s and every other draw far outside the band, so the legs here
// fail when the ado drops the rule, not when it changes the width: test_rities and
// test_bootstrap_std DO9 pin the width
real scalar wdp3_tol(real scalar s) return(1e-12*abs(s))
real scalar wdp3_q(real colvector v, real scalar pr)
{
  real scalar n, x
  n = rows(v)
  x = n*pr
  if (x == floor(x) & x >= 1) return((v[x] + v[min((x+1, n))])/2)
  return(v[max((min((ceil(x), n)), 1))])
}
// the order-statistic count of a sampled shift interval: k = floor(a*(n + 1)), the number of
// draws in a tail at which the add-one share still reaches a (a*(n + 1) within 1e-12 of a whole
// number counts as it)
real scalar wdp3_k(real scalar a, real scalar n)
{
  real scalar x, xr
  x = a*(n + 1)
  xr = round(x)
  if (abs(x - xr) <= 1e-12*abs(xr)) return(xr)
  return(floor(x))
}
// sampled draws, sorted v: the k-th smallest and k-th largest draw (missing at k = 0), a draw
// within the tie band of sobs taken as sobs; the interval is (b - upper, b - lower) times the
// scale, and an endpoint built from a draw equal to sobs is exactly 0
real rowvector wdp3_dq(real colvector v, real scalar sobs, real scalar al)
{
  real scalar n, k, ql, qh
  n = rows(v)
  k = wdp3_k(al, n)
  ql = .
  qh = .
  if (k >= 1) {
    ql = v[k]
    qh = v[n + 1 - k]
  }
  if (ql < . & abs(ql - sobs) <= wdp3_tol(sobs)) ql = sobs
  if (qh < . & abs(qh - sobs) <= wdp3_tol(sobs)) qh = sobs
  return((ql, qh))
}
real scalar wdp3_recon(real scalar exact, real scalar lvl) return(wdp3_reconx(exact, lvl, 0))
// absp = 1: the riabs convention - p from |s|, the symmetric dual interval; the null
// band e(ri_nullband) must hold the SIGNED level quantiles in both conventions. Sampled draws
// (exact 0): the interval's endpoints are the k-th most extreme draws (wdp3_dq; under riabs the
// k-th largest |s|, k = floor(2a(n + 1))); an enumeration keeps the level quantiles
real scalar wdp3_reconx(real scalar exact, real scalar lvl, real scalar absp)
{
  real matrix A, S, CI, NB, K
  real rowvector cm, cs, P, bb, N
  real colvector v, s, va
  real rowvector dq
  real scalar k, r, n, plo, phi, p, qlo, qhi, qa, bad, so, sobs, ts, M, al, kd, lo, hi
  A = st_matrix("e(ridist_b)")
  cm = st_matrix("e(ri_comparator_b)")
  P = st_matrix("e(ri_p)")
  CI = st_matrix("e(ri_ci)")
  NB = st_matrix("e(ri_nullband)")
  bb = st_matrix("e(b)")
  N = st_matrix("e(ri_n)")
  M = st_numscalar("e(ri_reps)")
  al = (100 - lvl)/200
  ts = (st_global("e(ri_stat)") == "t")
  if (ts) {
    S = st_matrix("e(ridist_se)")
    cs = st_matrix("e(ri_comparator_se)")
  }
  K = st_matrix("e(ri_kernel)")
  bad = 0
  for (k = 1; k <= cols(A); k++) {
    // a column the observed run excluded from the kernel (live = 0, row 13 of e(ri_kernel):
    // a voided ame element) has no p to reconstruct
    if (cols(K) >= k) {
      if (K[13, k] == 0) continue
    }
    if (!ts) {
      s = A[., k]
      sobs = cm[k]
      so = 1
    }
    else {
      s = J(rows(A), 1, .)
      for (r = 1; r <= rows(A); r++) {
        if (A[r, k] < . & S[r, k] < . & S[r, k] > 0) s[r] = A[r, k]/S[r, k]
      }
      so = cs[k]
      sobs = (so < . & so > 0 ? cm[k]/so : .)
    }
    v = select(s, s :< .)
    n = rows(v)
    if (n != N[k]) {
      bad++
      continue
    }
    if (n < 2 | sobs >= .) {
      if (P[k] < .) bad++
      continue
    }
    v = sort(v, 1)
    if (absp) {
      if (exact & n == M) p = sum(abs(v) :>= abs(sobs) - wdp3_tol(sobs))/n
      else p = (1 + sum(abs(v) :>= abs(sobs) - wdp3_tol(sobs)))/(n + 1)
    }
    else {
      if (exact & n == M) {
        plo = sum(v :<= sobs + wdp3_tol(sobs))/n
        phi = sum(v :>= sobs - wdp3_tol(sobs))/n
      }
      else {
        plo = (1 + sum(v :<= sobs + wdp3_tol(sobs)))/(n + 1)
        phi = (1 + sum(v :>= sobs - wdp3_tol(sobs)))/(n + 1)
      }
      p = min((1, 2*min((plo, phi))))
    }
    if (p != P[k]) bad++
    qlo = wdp3_q(v, al)
    qhi = wdp3_q(v, 1 - al)
    if (NB[1, k] != qlo | NB[2, k] != qhi) bad++
    if (qlo > 0 | qhi < 0) {
      if (CI[1, k] < . | CI[2, k] < .) bad++
      continue
    }
    if (absp) {
      if (exact) qa = wdp3_q(sort(abs(v), 1), 1 - 2*al)
      else {
        va = sort(abs(v), 1)
        kd = wdp3_k(2*al, n)
        qa = .
        if (kd >= 1) qa = va[n + 1 - kd]
        if (qa < . & abs(qa - abs(sobs)) <= wdp3_tol(sobs)) qa = abs(sobs)
      }
      lo = bb[k] - qa*so
      hi = bb[k] + qa*so
      if (!exact & qa < . & qa == sobs) lo = 0
      if (!exact & qa < . & -qa == sobs) hi = 0
      if (lo != CI[1, k] | hi != CI[2, k]) bad++
    }
    else {
      if (exact) {
        lo = bb[k] - qhi*so
        hi = bb[k] - qlo*so
      }
      else {
        dq = wdp3_dq(v, sobs, al)
        lo = bb[k] - dq[2]*so
        hi = bb[k] - dq[1]*so
        if (dq[2] < . & dq[2] == sobs) lo = 0
        if (dq[1] < . & dq[1] == sobs) hi = 0
      }
      if (lo != CI[1, k] | hi != CI[2, k]) bad++
    }
  }
  return(bad)
}
// upper-tail p of an observed statistic among replication statistics (add-one)
real scalar wdp3_ut(real colvector W, real scalar Wobs, real scalar exact, real scalar M)
{
  real colvector v
  real scalar n
  v = select(W, W :< .)
  n = rows(v)
  if (exact & n == M) return(sum(v :>= Wobs - wdp3_tol(Wobs))/n)
  return((1 + sum(v :>= Wobs - wdp3_tol(Wobs)))/(n + 1))
}
end

* the table rows <-> e(ri_p) columns are positional (main rows first, then the
* subgroup tables in e(wdid_sglist) order): check that every displayed p/interval
* cell equals the posted vectors bitwise and that the se/t columns are as expected: under
* fn (a fastnose run) the se and t columns are blank; under ts (ritstat) t is filled wherever p
* is; with neither, the run computed the analytic standard errors, and the se and t columns are
* the analytic ones, cell for cell those of the hidden pre-rewiring snapshot
* e(ri_analytic_mainresults), with at least one se filled
cap program drop chk3tab
program define chk3tab, rclass
  syntax , label(string) [fn ts]
  local bad 0
  tempname W A
  matrix `W' = e(wdidmainresults)
  * column names: the displayed tables (main, each subgroup, pairwise) carry se_ana, t_ana (t_ri
  * under ritstat), p_ri and lb<L>_ri/ub<L>_ri at the run's level (92.5 -> 92p5); the hidden
  * analytic twins e(ri_analytic_*) keep the plain names se t p lb<L> ub<L>
  local L = subinstr("`=e(ri_level)'", ".", "p", .)
  local cwant "estimate se_ana `=cond("`ts'" != "", "t_ri", "t_ana")' p_ri lb`L'_ri ub`L'_ri"
  local cplain "estimate se t p lb`L' ub`L'"
  local nmbad
  local cn : colnames `W'
  if "`cn'" != "`cwant' relyr" local nmbad `nmbad' [wdidmainresults: `cn']
  foreach sg in `e(wdid_sglist)' {
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc == 0 {
      local cn : colnames e(wdidsgresults_`sg')
      if "`cn'" != "`cwant' relyr" local nmbad `nmbad' [wdidsgresults_`sg': `cn']
    }
    cap confirm matrix e(ri_analytic_sgresults_`sg')
    if _rc == 0 {
      local cn : colnames e(ri_analytic_sgresults_`sg')
      if "`cn'" != "`cplain' relyr" local nmbad `nmbad' [ri_analytic_sgresults_`sg': `cn']
    }
  }
  cap confirm matrix e(pwsgs)
  if _rc == 0 {
    local cn : colnames e(pwsgs)
    if "`cn'" != "`cwant'" local nmbad `nmbad' [pwsgs: `cn']
  }
  cap confirm matrix e(ri_analytic_pwsgs)
  if _rc == 0 {
    local cn : colnames e(ri_analytic_pwsgs)
    if "`cn'" != "`cplain'" local nmbad `nmbad' [ri_analytic_pwsgs: `cn']
  }
  cap confirm matrix e(ri_analytic_mainresults)
  if _rc == 0 {
    local cn : colnames e(ri_analytic_mainresults)
    if "`cn'" != "`cplain' relyr" local nmbad `nmbad' [ri_analytic_mainresults: `cn']
  }
  if `"`nmbad'"' != "" {
    local ++bad
    dis as error "`label': column names not as expected (want `cwant' / twins `cplain'): `nmbad'"
  }
  if "`fn'`ts'" == "" {
    cap matrix `A' = e(ri_analytic_mainresults)
    if _rc != 0 local ++bad
    else if rowsof(`A') != rowsof(`W') local ++bad
    local nse 0
  }
  local kk 0
  forval r = 1/`=rowsof(`W')' {
    local ++kk
    if "`fn'" != "" & (`W'[`r', 2] < . | `W'[`r', 3] < .) local ++bad
    if "`fn'`ts'" == "" {
      cap confirm matrix `A'
      if _rc == 0 {
        if rowsof(`A') == rowsof(`W') {
          if `W'[`r', 2] != `A'[`r', 2] | `W'[`r', 3] != `A'[`r', 3] local ++bad
        }
      }
      if `W'[`r', 2] < . local ++nse
    }
    if "`ts'" != "" & `W'[`r', 4] < . & `W'[`r', 3] >= . local ++bad
    if `W'[`r', 4] != e(ri_p)[1, `kk'] local ++bad
    if `W'[`r', 5] != e(ri_ci)[1, `kk'] | `W'[`r', 6] != e(ri_ci)[2, `kk'] local ++bad
    if `W'[`r', 1] < . & `W'[`r', 4] >= . local ++bad
    * a sampled interval has endpoints only when k = floor(a(n + 1)) >= 1 (a the level's tail
    * share, doubled under riabs, n the element's completed draws); below that count both are
    * missing. An enumeration always has them
    local kn 1
    if "`e(ri_exact)'" != "1" {
      local an = (100 - e(ri_level))/200*cond("`e(ri_pconv)'" == "absolute", 2, 1)*(e(ri_n)[1, `kk'] + 1)
      local kn = cond(abs(`an' - round(`an')) <= 1e-12*abs(round(`an')), round(`an'), floor(`an'))
    }
    if `W'[`r', 4] < . & e(ri_kernel)[10, `kk'] != 1 & `kn' >= 1 & (`W'[`r', 5] >= . | `W'[`r', 6] >= .) local ++bad
    if `kn' < 1 & (`W'[`r', 5] < . | `W'[`r', 6] < .) local ++bad
  }
  foreach sg in `e(wdid_sglist)' {
    cap confirm matrix e(wdidsgresults_`sg')
    if _rc != 0 continue
    tempname Ws
    matrix `Ws' = e(wdidsgresults_`sg')
    forval r = 1/`=rowsof(`Ws')' {
      local ++kk
      if `Ws'[`r', 4] != e(ri_p)[1, `kk'] local ++bad
      if `Ws'[`r', 5] != e(ri_ci)[1, `kk'] | `Ws'[`r', 6] != e(ri_ci)[2, `kk'] local ++bad
    }
  }
  if `kk' != colsof(e(ri_p)) local ++bad
  if "`fn'`ts'" == "" {
    if `nse' == 0 local ++bad
  }
  if `bad' != 0 {
    dis as error "`label' FAIL: `bad' table-vs-kernel check(s)"
    global pf = $pf + 1
  }
  return scalar bad = `bad'
end

* ri3out, log(<file>) label(<leg>) [fast]: reads the log of ONE randinf() run, live or replayed,
* while e() still holds that run, and checks
*  (a) the run prints exactly one estimation header and it ends "; Standard Errors: analytic,
*      cluster(<e(clustvar)>), with randomization inference" (with fast: "not computed (fast
*      mode), with randomization inference", fastnose typed without ritstat), and
*      e(wdid_vcespec) is "Analytic with Randomization Inference" (with fast: "Not Computed
*      (Fast Mode) with Randomization Inference");
*  (b) the non-blank lines after the last table line, up to the next command echo, are only:
*      the across-subgroup equality lines, the risave() lines, and the two footer lines -
*      "Randomization inference conducted with all X possible alternative assignments." (X =
*      e(ri_reps)) exactly when e(ri_exact) is 1, and "Caution: X/N rerandomizations failed to
*      estimate; randomization inference is based only on the successful rerandomizations."
*      (X = e(ri_failed), N = e(ri_reps)) exactly when e(ri_failed) > 0. Any other line there
*      (a removed footer line) fails the leg and is printed. The removed run-time cautions printed
*      above the tables, so the whole log is also scanned: a line holding "rerandomizations
*      failed" prints once if e(ri_failed) > 0, never otherwise
mata:
void ri3o_scan(string scalar f)
{
  string colvector L
  string scalar want, exl, cal, oth
  real scalar i, lb, nh, hb, p, nex, nca, no, nrf
  L = cat(f)
  L = subinstr(L, char(13), "")
  want = st_local("wantp"); exl = st_local("exl"); cal = st_local("cal")
  lb = 0; nh = 0; hb = 0; nrf = 0
  for (i = 1; i <= rows(L); i++) {
    if (strpos(L[i], "|") > 0) lb = i
    if (strpos(L[i], "rerandomizations failed") > 0) nrf++
    if (strpos(L[i], "Wooldid Estimation for Outcome: ") == 1) {
      nh++
      p = strpos(L[i], "; Standard Errors: ")
      if (p == 0) hb++
      else if (substr(L[i], p + 19, .) != want) hb++
    }
  }
  nex = 0; nca = 0; no = 0; oth = ""
  if (lb > 0) {
    for (i = lb + 1; i <= rows(L); i++) {
      if (substr(L[i], 1, 2) == ". ") break
      if (strtrim(L[i]) == "") continue
      if (strpos(L[i], "Randomization inference p-value for joint test that all SGs have the same ") == 1) continue
      if (strpos(L[i], "risave(") == 1 | strpos(L[i], "Caution: risave(") == 1) continue
      if (L[i] == exl) nex++
      else if (L[i] == cal) nca++
      else {
        no++
        oth = oth + " [" + L[i] + "]"
      }
    }
  }
  st_local("q3o_lb", strofreal(lb)); st_local("q3o_nh", strofreal(nh)); st_local("q3o_hb", strofreal(hb))
  st_local("q3o_nex", strofreal(nex)); st_local("q3o_nca", strofreal(nca)); st_local("q3o_no", strofreal(no))
  st_local("q3o_nrf", strofreal(nrf)); st_local("q3o_oth", oth)
}
end
cap program drop ri3out
program define ri3out, rclass
  syntax , log(string) label(string) [fast]
  local want = cond("`fast'" != "", "Not Computed (Fast Mode) with Randomization Inference", "Analytic with Randomization Inference")
  * the printed field: the display spells the stored text as the other headers do, naming the cluster
  local wantp = cond("`fast'" != "", "not computed (fast mode), with randomization inference", "analytic, cluster(`e(clustvar)'), with randomization inference")
  local X = strtrim(string(e(ri_reps), "%20.0f"))
  local F = strtrim(string(e(ri_failed), "%20.0f"))
  local exl "Randomization inference conducted with all `X' possible alternative assignments."
  local cal "Caution: `F'/`X' rerandomizations failed to estimate; randomization inference is based only on the successful rerandomizations."
  mata: ri3o_scan(st_local("log"))
  local wex = ("`e(ri_exact)'" == "1")
  local wca = (e(ri_failed) > 0 & e(ri_failed) < .)
  local bad 0
  if `q3o_nh' != 1 | `q3o_hb' != 0 local ++bad
  if "`e(wdid_vcespec)'" != "`want'" local ++bad
  if `q3o_lb' == 0 local ++bad
  if `q3o_nex' != `wex' local ++bad
  if `q3o_nca' != `wca' | `q3o_nrf' != `wca' local ++bad
  if `q3o_no' != 0 local ++bad
  dis "`label' output: headers=`q3o_nh' (off-text `q3o_hb') vcespec=[`e(wdid_vcespec)'] exact line=`q3o_nex' (want `wex') caution line=`q3o_nca' (want `wca'; X=`F' N=`X') lines naming failed rerandomizations=`q3o_nrf' other tail lines=`q3o_no'"
  if `bad' {
    dis as error `"`label' FAIL: `bad' header/footer check(s) - other tail lines:`q3o_oth'"'
    global pf = $pf + 1
  }
  return scalar nex = `q3o_nex'
  return scalar nca = `q3o_nca'
  return scalar bad = `bad'
end

* ================= Q1: sampled shuffle in fast mode (fastnose): provenance, blanks, header,
* footer wording, plots, risave ====================================================
mkri3 8 4 3
set seed 101
qui log using ri3_q1.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) fastnose makeplots saveplots(ri3_q1, replace) risave(ri3_q1, replace)
local rc = _rc
qui log close p3
xrc Q1a 0 `rc'
if `rc' == 0 {
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 {
    dis as error "Q1b FAIL: " __bad " draw-reconstruction mismatch(es)"
    global pf = $pf + 1
  }
  chk3tab , label(Q1c) fn
  local bad 0
  cap confirm matrix e(V)
  if _rc == 0 local ++bad
  if "`e(wdid_fastnose)'" != "" local ++bad
  if "`e(wdid_vcespec)'" != "Not Computed (Fast Mode) with Randomization Inference" local ++bad
  if e(ri_completed) != 30 | e(ri_reps) != 30 | e(ri_level) != 95 | e(ri_exact) != 0 local ++bad
  if "`e(ri_stat)'" != "b" local ++bad
  * the legacy scalars are the SAME numbers the tables carry
  if e(ri_p_att) != e(wdidmainresults)[1, 4] local ++bad
  if e(ri_bandlo_att) != e(ri_nullband)[1, 1] | e(ri_bandhi_att) != e(ri_nullband)[2, 1] local ++bad
  * the aliases e(ri_lb_*)/e(ri_ub_*) are not posted
  if e(ri_lb_att) < . | e(ri_ub_att) < . local ++bad
  if e(ri_sd_att) != e(ri_sd)[1, 1] local ++bad
  if `bad' {
    dis as error "Q1d FAIL: `bad' e()/header check(s)"
    global pf = $pf + 1
  }
  * log scan: the one header is the fast-mode randomization-inference header (no analytic
  * header), and the lines after the tables are only the allowed ones (none on this run: 30 of
  * 30 completed, sampled)
  local lg = fileread("ri3_q1.txt")
  ri3out , log(ri3_q1.txt) label(Q1e) fast
  * a typed fastnose outside ritstat is honoured silently
  if strpos(`"`lg'"', "Caution: fastnose ignored with randinf().") {
    dis as error "Q1e2 FAIL: the fastnose run printed the fastnose-ignored caution"
    global pf = $pf + 1
  }
  if strpos(`"`lg'"', "Rerandomizations (30)") == 0 {
    dis as error "Q1f FAIL: progress line missing"
    global pf = $pf + 1
  }
  * the ES plot data carries the table's shift intervals bitwise
  tempname W
  matrix `W' = e(wdidmainresults)
  preserve
  use ri3_q1_ES.dta, clear
  qui drop if rownamesvar == "reference"
  local nb 0
  local nl 0
  forval r = 1/`=_N' {
    local rl = relyr[`r']
    forval j = 1/`=rowsof(`W')' {
      if `W'[`j', 7] == `rl' {
        local ++nl
        if lb95_ri[`r'] != `W'[`j', 5] | ub95_ri[`r'] != `W'[`j', 6] | estimate[`r'] != `W'[`j', 1] local ++nb
      }
    }
  }
  restore
  if `nl' != 4 | `nb' != 0 {
    dis as error "Q1g FAIL: ES plot data vs table: `nl' rows matched, `nb' bad"
    global pf = $pf + 1
  }
  cap confirm file ri3_q1_ES_att.gph
  if _rc != 0 {
    dis as error "Q1h FAIL: ES plot file not written"
    global pf = $pf + 1
  }
  * risave(): rows, the observed row, the onset block, and a p recomputed from the file
  tempname PB CB PV
  matrix `PB' = e(b)
  matrix `CB' = e(ri_comparator_b)
  matrix `PV' = e(ri_p)
  local nrep = e(ri_reps)
  preserve
  usegate3 ri3_q1 Q1s
  local bad 0
  if _N != `nrep' + 1 local ++bad
  if _rep[1] != 0 local ++bad
  if main_att[1] != `PB'[1, 1] local ++bad
  cap confirm variable onset_1 onset_8
  if _rc != 0 local ++bad
  qui count if _rep == 0 & onset_1 == 4 & onset_8 >= .
  if r(N) != 1 local ++bad
  mata: v = st_data(., "main_att"); v = select(v[2::rows(v)], v[2::rows(v)] :< .); n = rows(v); c0 = st_matrix(st_local("CB"))[1, 1]; p = min((1, 2*min(((1 + sum(v :<= c0 + wdp3_tol(c0)))/(n + 1), (1 + sum(v :>= c0 - wdp3_tol(c0)))/(n + 1))))); st_numscalar("__pf", p)
  if __pf != `PV'[1, 1] local ++bad
  restore
  if `bad' {
    dis as error "Q1i FAIL: `bad' risave check(s)"
    global pf = $pf + 1
  }
  * replay prints the header, the rewired table, and the same allowed lines after it
  qui log using ri3_q1r.txt, text replace name(p3)
  cap noi wooldid
  local rcr = _rc
  qui log close p3
  if `rcr' != 0 | strpos(fileread("ri3_q1r.txt"), "p_ri") == 0 {
    dis as error "Q1j FAIL: replay rc=`rcr' or table missing"
    global pf = $pf + 1
  }
  ri3out , log(ri3_q1r.txt) label(Q1j2) fast
}

* ---- Q1k: the premise the engine rests on. The comparator is the observed run's own estimate
* and the replications are fitted in replication mode (WOOLDID_REPMODE; fastnose unless
* ritstat), so a replication-mode fit of the observed assignment must agree with the observed
* run - to a relative tolerance, not bitwise: e(b), under ritstat the e(V) diagonal, and the
* cfx cells by row name; each design in fast mode (fastnose), with the analytic standard
* errors (the plain run) and under ritstat ----
mata:
void q1kcfx(string scalar on, string scalar rn, real scalar ts)
{
  real matrix O, R
  string matrix ro, rr
  real scalar j, md, nm
  real colvector h
  O = st_matrix(on); R = st_matrix(rn)
  ro = st_matrixrowstripe(on); rr = st_matrixrowstripe(rn)
  md = 0; nm = 0
  for (j = 1; j <= rows(ro); j++) {
    h = selectindex((rr[., 1] :== ro[j, 1]) :& (rr[., 2] :== ro[j, 2]))
    if (rows(h) != 1) {
      nm++
      continue
    }
    md = max((md, reldif(O[j, 1], R[h[1], 1])))
    if (ts) md = max((md, reldif(O[j, 2], R[h[1], 2])))
  }
  st_local("cmd", strofreal(md))
  st_local("cnm", strofreal(nm))
}
end
local q1kbad 0
foreach leg in "fastnose" "" "ritstat" "SG fastnose" "SG" "CFX fastnose" "CFX ritstat" {
  mkri3 8 4 3
  local ro att cluster(i) esprelength(2) espostlength(2) esrelativeto(-1)
  local lg `leg'
  if strpos("`leg'", "SG") {
    local ro `ro' subgroups(sg)
    local lg : subinstr local lg "SG" ""
  }
  if strpos("`leg'", "CFX") {
    local ro att cluster(i) esprelength(1) espostlength(1) esrelativeto(-1) contreat(dose) contreatcontrols(basic) lattice(all 2) makecfxplots
    local lg : subinstr local lg "CFX" ""
  }
  local lg = strtrim("`lg'")
  cap noi qui wooldid y i t ttre, `ro' randinf(shuffle) reps(40) rseed(9) `lg'
  if _rc {
    dis as error "Q1k [`leg'] observed randinf() run rc=" _rc
    local ++q1kbad
    continue
  }
  tempname Bo Vo Bm Vm
  matrix `Bo' = e(b)
  if "`lg'" == "ritstat" matrix `Vo' = vecdiag(e(V))
  local cfxn `e(wdid_cfxmats)'
  foreach nm of local cfxn {
    tempname C_`nm'
    cap matrix `C_`nm'' = e(`nm')
  }
  global WOOLDID_REPMODE 1
  cap noi qui wooldid y i t ttre, `ro' `=cond("`lg'" == "ritstat", "", "fastnose")'
  local rcm = _rc
  global WOOLDID_REPMODE
  if `rcm' {
    dis as error "Q1k [`leg'] replication-mode fit rc=`rcm'"
    local ++q1kbad
    continue
  }
  matrix `Bm' = e(b)
  if "`: colfullnames `Bo''" != "`: colfullnames `Bm''" local ++q1kbad
  else if mreldif(`Bo', `Bm') > 1e-12 local ++q1kbad
  if "`lg'" == "ritstat" {
    matrix `Vm' = vecdiag(e(V))
    if mreldif(`Vo', `Vm') > 1e-12 local ++q1kbad
  }
  foreach nm of local cfxn {
    cap confirm matrix e(`nm')
    if _rc {
      local ++q1kbad
      continue
    }
    mata: q1kcfx("`C_`nm''", "e(`nm')", ("`lg'" == "ritstat"))
    if `cmd' > 1e-12 | `cnm' > 0 local ++q1kbad
  }
}
if `q1kbad' {
  dis as error "Q1k FAIL: `q1kbad' check(s) where a replication-mode fit of the observed assignment departs from the observed run"
  global pf = $pf + 1
}

* ================= Q2: leak check against the analytic twin, in fast mode (fastnose) and
* on the plain run, which shows the analytic standard errors and t beside the
* randomization-inference p ============================================================
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
tempname AN
matrix `AN' = e(wdidmainresults)
mkri3 8 4 3
set seed 102
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) fastnose
xrc Q2a 0 _rc
if _rc == 0 {
  local bad 0
  forval r = 1/`=rowsof(`AN')' {
    * a randomization-inference p equal to the analytic p is a leak; a blank se is required
    if e(wdidmainresults)[`r', 4] == `AN'[`r', 4] local ++bad
    if e(wdidmainresults)[`r', 2] < . local ++bad
    if e(wdidmainresults)[`r', 5] == `AN'[`r', 5] | e(wdidmainresults)[`r', 6] == `AN'[`r', 6] local ++bad
  }
  if `bad' {
    dis as error "Q2b FAIL: `bad' analytic cell(s) leaked into the randinf() table"
    global pf = $pf + 1
  }
}
mkri3 8 4 3
set seed 102
qui log using ri3_q2.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30)
local rc = _rc
qui log close p3
xrc Q2c 0 `rc'
if `rc' == 0 {
  * the plain run's header: analytic standard errors with randomization inference
  ri3out , log(ri3_q2.txt) label(Q2f)
  local bad 0
  forval r = 1/`=rowsof(`AN')' {
    if e(wdidmainresults)[`r', 2] != `AN'[`r', 2] local ++bad
    if e(wdidmainresults)[`r', 3] != `AN'[`r', 3] local ++bad
    if e(wdidmainresults)[`r', 4] == `AN'[`r', 4] local ++bad
  }
  cap confirm matrix e(V)
  if _rc != 0 local ++bad
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 local ++bad
  chk3tab , label(Q2d)
  if `bad' {
    dis as error "Q2e FAIL: `bad' analytic-standard-error check(s)"
    global pf = $pf + 1
  }
}

* ================= Q3: two seeds move every non-saturated p and bound (reps(40): a sampled
* interval needs at least 39 completed draws at level 95, and its endpoints are then the most
* extreme draws; with more draws from this design's 70 assignments the k-th most extreme draw can
* be the same assignment under both seeds, as at reps(80) on ES_att_pre2) ================
mkri3 8 4 3
set seed 103
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(40)
tempname S1
matrix `S1' = e(wdidmainresults)
mkri3 8 4 3
set seed 104
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(40)
local moved 0
local same 0
forval r = 1/`=rowsof(`S1')' {
  if e(wdidmainresults)[`r', 5] != `S1'[`r', 5] | e(wdidmainresults)[`r', 6] != `S1'[`r', 6] local ++moved
  else local ++same
}
* every interval bound must move with the seed (p can saturate at the add-one floor)
if `same' != 0 {
  dis as error "Q3 FAIL: `same' row(s) had identical intervals under two seeds"
  global pf = $pf + 1
}

* ================= Q4: exact enumeration, mirror symmetry: p = 2/20 and the shift lower
* bound is exactly 0 (the comparator IS the maximum draw) ==============================
mkri3 6 3 3
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
xrc Q4a 0 _rc
if _rc == 0 {
  local bad 0
  if abs(e(ri_p_att) - 0.10) > 1e-12 local ++bad
  if e(wdidmainresults)[1, 4] != e(ri_p_att) local ++bad
  if e(ri_exact) != 1 | e(ri_completed) != 20 local ++bad
  if e(wdidmainresults)[1, 5] != 0 local ++bad
  if e(wdidmainresults)[1, 6] <= _b[main_att] local ++bad
  mata: st_numscalar("__bad", wdp3_recon(1, 95))
  if __bad != 0 local ++bad
  if `bad' {
    dis as error "Q4b FAIL: `bad' exact-mode check(s): p=" e(ri_p_att) " lb=" e(wdidmainresults)[1, 5]
    global pf = $pf + 1
  }
}

* ================= Q5: subgroups: the fixed-metric equality test is reconstructable
* from e(ri_sgW)/e(ri_sgWobs); contrasts from the draws ===============================
mkri3 8 4 3
set seed 105
qui log using ri3_q5.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) subgroups(sg) esfixedbaseperiod esrelativeto(-1)
local rc = _rc
qui log close p3
xrc Q5a 0 `rc'
if `rc' == 0 {
  local bad 0
  chk3tab , label(Q5b)
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 local ++bad
  * across-subgroup equality
  cap local sc = colnumb(e(ri_sgW), "joint_att_allsgssame")
  if _rc != 0 | `sc' >= . local ++bad
  else {
    mata: st_numscalar("__ps", wdp3_ut(st_matrix("e(ri_sgW)")[., `sc'], st_matrix("e(ri_sgWobs)")[1, `sc'], 0, .))
    if e(joint_att_allsgssame) != __ps local ++bad
  }
  * the randomization-inference label of the equality line in the log (line breaks collapsed,
  * as in Q40)
  local lg = fileread("ri3_q5.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  local lg = subinstr(`"`lg'"', char(10), " ", .)
  if strpos(`"`lg'"', "Randomization inference p-value for joint test that all SGs have the same att: ") == 0 local ++bad
  * pairwise contrast row att:1vs0.sg from the draws
  cap confirm matrix e(pwsgs)
  if _rc != 0 local ++bad
  else {
    local prn : rowfullnames e(pwsgs)
    local rr : list posof "att:1vs0.sg" in prn
    if `rr' == 0 local ++bad
    else {
      local ka = colnumb(e(ridist_b), "main_SG1_att")
      local kb = colnumb(e(ridist_b), "main_SG0_att")
      mata: A = st_matrix("e(ridist_b)")[., (`ka', `kb')]; ok = rowmissing(A) :== 0; d = select(A[., 1] :- A[., 2], ok); n = rows(d); cd = st_matrix("e(ri_comparator_b)"); c0 = cd[`ka'] - cd[`kb']; p = min((1, 2*min(((1 + sum(d :<= c0 + wdp3_tol(c0)))/(n + 1), (1 + sum(d :>= c0 - wdp3_tol(c0)))/(n + 1))))); st_numscalar("__pc", p); v = sort(d, 1); dq = wdp3_dq(v, c0, 0.025); st_numscalar("__lo", (dq[2] < . & dq[2] == c0 ? 0 : st_matrix("e(pwsgs)")[`rr', 1] - dq[2])); st_numscalar("__hi", (dq[1] < . & dq[1] == c0 ? 0 : st_matrix("e(pwsgs)")[`rr', 1] - dq[1]))
      mata: st_numscalar("__off", (wdp3_q(v, 0.025) > 0 | wdp3_q(v, 0.975) < 0))
      if e(pwsgs)[`rr', 4] != __pc local ++bad
      if __off == 0 & (e(pwsgs)[`rr', 5] != __lo | e(pwsgs)[`rr', 6] != __hi) local ++bad
      if __off == 1 & (e(pwsgs)[`rr', 5] < . | e(pwsgs)[`rr', 6] < .) local ++bad
      * the contrast keeps its analytic se and t: cell for cell those of the same row of the
      * hidden pre-rewiring snapshot e(ri_analytic_pwsgs). On this fixture the observed fit's
      * degeneracy screen flags the row, so both are blank, and then the flag must be posted
      cap confirm matrix e(ri_analytic_pwsgs)
      if _rc != 0 local ++bad
      else {
        local arn : rowfullnames e(ri_analytic_pwsgs)
        local ra : list posof "att:1vs0.sg" in arn
        if `ra' == 0 local ++bad
        else {
          if e(pwsgs)[`rr', 2] != e(ri_analytic_pwsgs)[`ra', 2] | e(pwsgs)[`rr', 3] != e(ri_analytic_pwsgs)[`ra', 3] local ++bad
          if e(pwsgs)[`rr', 2] >= . & ("`e(wdid_sgdegenact)'" != "ri" | !(e(wdid_sgdegen) >= 1 & e(wdid_sgdegen) < .)) local ++bad
        }
      }
      local pwc : colnames e(pwsgs)
      if "`: word 4 of `pwc''" != "p_ri" local ++bad
    }
  }
  if "`e(ri_precaveat)'" != "1" local ++bad
  if `bad' {
    dis as error "Q5c FAIL: `bad' equality/contrast check(s)"
    global pf = $pf + 1
  }
}

* ================= Q6: ritstat: se_ana is the analytic se, t_ri = b/se, the
* t-kernel reconstructs from e(ridist_b)/e(ridist_se). NOTE: on
* this fixture every column's signed tail counts are identical under the t and the b
* ranking, so the reconstruction here has NO power against a b-ranked engine; Q12i
* (ritstat + riabs, seed 1213) is the sampled-mode leg that discriminates, and it
* carries the guard. ================================================================
mkri3 8 4 3
set seed 106
qui log using ri3_q6.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) ritstat
local rc = _rc
qui log close p3
xrc Q6a 0 `rc'
if `rc' == 0 {
  ri3out , log(ri3_q6.txt) label(Q6d)
  local bad 0
  if "`e(ri_stat)'" != "t" local ++bad
  forval r = 1/`=rowsof(`AN')' {
    if e(wdidmainresults)[`r', 2] != `AN'[`r', 2] local ++bad
    if e(wdidmainresults)[`r', 4] == `AN'[`r', 4] local ++bad
    if e(wdidmainresults)[`r', 3] < . & e(wdidmainresults)[`r', 3] != e(ri_comparator_b)[1, `r']/e(ri_comparator_se)[1, `r'] local ++bad
  }
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 local ++bad
  chk3tab , label(Q6b) ts
  cap confirm matrix e(ridist_se)
  if _rc != 0 local ++bad
  if `bad' {
    dis as error "Q6c FAIL: `bad' ritstat check(s)"
    global pf = $pf + 1
  }
}

* ================= Q7: refusals and screens ==========================================
mkri3 8 4 3
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) esfixedbaseperiod pretrendtest(80)
xrc Q7a 198 _rc
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) level(5)
xrc Q7c 198 _rc
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) risave(x)
xrc Q7d 198 _rc
* a negative subgroup code on a NEVER-TREATED unit passes the observed run's screen and
* would kill the replications that treat it: refused before the loop
qui replace sg = -1 if i == 8
qui log using ri3_q7.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) subgroups(sg)
local rc = _rc
qui log close p3
xrc Q7f 411 `rc'
if strpos(fileread("ri3_q7.txt"), "Rerandomizations") != 0 {
  dis as error "Q7g FAIL: the subgroup screen fired after the replication loop started"
  global pf = $pf + 1
}
mkri3 8 4 3
* risave() without replace onto an existing file: refused at parse (before the loop)
qui log using ri3_q7b.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) risave(ri3_q1)
local rc = _rc
qui log close p3
xrc Q7h 602 `rc'
if strpos(fileread("ri3_q7b.txt"), "Rerandomizations") != 0 {
  dis as error "Q7i FAIL: risave existence check fired after the replication loop started"
  global pf = $pf + 1
}
* a user-typed fastnose with ritstat is ignored: the run is not refused
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) ritstat fastnose
xrc Q7j 0 _rc
* and it is ignored with the caution: the run carries the analytic standard errors ritstat
* studentizes with
mkri3 8 4 3
qui log using ri3_q7k.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) ritstat fastnose
local rc = _rc
qui log close p3
xrc Q7k 0 `rc'
mata: st_local("q7kse", strofreal(sum((st_matrix("e(ri_ase_obs)") :> 0) :& (st_matrix("e(ri_ase_obs)") :< .))))
if strpos(fileread("ri3_q7k.txt"), "Caution: fastnose ignored with randinf().") == 0 | `q7kse' == 0 {
  dis as error "Q7k2 FAIL: the ritstat fastnose run did not caution or carries no analytic standard errors (`q7kse' usable)"
  global pf = $pf + 1
}
* fastnose typed with ritstat: the header is the analytic one, not the fast-mode one
if `rc' == 0 ri3out , log(ri3_q7k.txt) label(Q7k3)
cap erase ri3_q7k.txt
* risave() takes a file name and, optionally, replace: any other suboption is refused before
* the loop, rather than writing a file literally called "name, replce.dta"
cap erase "ri3_q7l, replce.dta"
cap erase ri3_q7l.dta
qui log using ri3_q7l.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) risave(ri3_q7l, replce)
local rc = _rc
qui log close p3
xrc Q7l 198 `rc'
if strpos(fileread("ri3_q7l.txt"), "Error: risave() should only contain a file name and, optionally, replace.") == 0 | strpos(fileread("ri3_q7l.txt"), "Rerandomizations") != 0 {
  dis as error "Q7l2 FAIL: the risave() content refusal did not name itself before the replication loop"
  global pf = $pf + 1
}
cap confirm file "ri3_q7l, replce.dta"
if _rc == 0 {
  dis as error "Q7l3 FAIL: risave(ri3_q7l, replce) wrote a file named with the comma"
  global pf = $pf + 1
}
cap erase "ri3_q7l, replce.dta"
cap erase ri3_q7l.dta
cap erase ri3_q7l.txt

* ================= Q8: iteffects blanked; level(90) column names, plots at level 90 ====
mkri3 8 4 3
set seed 108
qui log using ri3_q8.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) iteffects level(90) makeplots saveplots(ri3_q8, replace)
local rc = _rc
qui log close p3
xrc Q8a 0 `rc'
if `rc' == 0 {
  * the iteffects table (and its note) print before the header, so the lines after the last
  * table hold only the allowed ones
  ri3out , log(ri3_q8.txt) label(Q8d)
  local bad 0
  if "`e(ri_it_blank)'" != "1" local ++bad
  tempname G
  matrix `G' = e(iteffects)
  * e(iteffects) keeps the plain names on a randinf() run, at the run's level
  local cn : colnames `G'
  local cn9
  forval cc = 1/9 {
    local cn9 `cn9' `: word `cc' of `cn''
  }
  if "`cn9'" != "i onset caltime relyr estimate se p lb90 ub90" {
    local ++bad
    dis as error "Q8b: e(iteffects) column names [`cn']"
  }
  forval r = 1/`=rowsof(`G')' {
    forval cc = 6/9 {
      if `G'[`r', `cc'] < . local ++bad
    }
  }
  local cn : colnames e(wdidmainresults)
  if "`: word 5 of `cn''" != "lb90_ri" | "`: word 6 of `cn''" != "ub90_ri" local ++bad
  if e(ri_level) != 90 local ++bad
  mata: st_numscalar("__bad", wdp3_recon(0, 90))
  if __bad != 0 local ++bad
  cap confirm file ri3_q8_ES_att.gph
  if _rc != 0 local ++bad
  tempname W
  matrix `W' = e(wdidmainresults)
  preserve
  use ri3_q8_ES.dta, clear
  qui drop if rownamesvar == "reference"
  local nb 0
  forval r = 1/`=_N' {
    local rl = relyr[`r']
    forval j = 1/`=rowsof(`W')' {
      if `W'[`j', 7] == `rl' {
        * the saved data carry the table's own names (lb90_ri, not lb95_ri)
        cap local nbx = (lb90_ri[`r'] != `W'[`j', 5] | ub90_ri[`r'] != `W'[`j', 6])
        if _rc local nbx 1
        if `nbx' local ++nb
      }
    }
  }
  cap confirm variable lb95_ri
  if _rc == 0 local ++nb
  restore
  if `nb' != 0 local ++bad
  if `bad' {
    dis as error "Q8b FAIL: `bad' iteffects/level(90) check(s)"
    global pf = $pf + 1
  }
}
* Q8c the subgroup event-study files at level(90): Q8b
* reads the pooled <stem>_ES.dta only. The subgroup branch of wooldid_esplots renames its own
* interval columns back, so each <stem>_ES_<sgvar>_<case>.dta must carry lb90_ri/ub90_ri equal
* to e(wdidsgresults_<case>) at every horizon, and no lb95_ri/ub95_ri
mkri3 8 4 3
local q8cf : dir . files "ri3_q8c_*"
foreach f of local q8cf {
  cap erase "`f'"
}
set seed 108
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(30) level(90) makeplots saveplots(ri3_q8c, replace)
local q8crc = _rc
xrc Q8c 0 `q8crc'
if `q8crc' == 0 {
  local bad 0
  local nhit 0
  foreach s in 0 1 {
    tempname W
    cap matrix `W' = e(wdidsgresults_`s')
    if _rc != 0 {
      local ++bad
      continue
    }
    local cn : colnames `W'
    if "`: word 5 of `cn''" != "lb90_ri" | "`: word 6 of `cn''" != "ub90_ri" | "`: word 7 of `cn''" != "relyr" local ++bad
    cap confirm file ri3_q8c_ES_sg_`s'.dta
    if _rc != 0 {
      local ++bad
      continue
    }
    preserve
    qui use ri3_q8c_ES_sg_`s'.dta, clear
    qui drop if rownamesvar == "reference"
    cap confirm variable lb90_ri ub90_ri
    if _rc != 0 | _N == 0 local ++bad
    else {
      local nm 0
      forval r = 1/`=_N' {
        local rl = relyr[`r']
        forval j = 1/`=rowsof(`W')' {
          if `W'[`j', 7] == `rl' {
            local ++nm
            if lb90_ri[`r'] != `W'[`j', 5] | ub90_ri[`r'] != `W'[`j', 6] local ++bad
          }
        }
      }
      if `nm' != _N local ++bad
      local nhit = `nhit' + `nm'
    }
    foreach v in lb95_ri ub95_ri {
      cap confirm variable `v'
      if _rc == 0 local ++bad
    }
    restore
  }
  if `bad' | `nhit' == 0 {
    dis as error "Q8c FAIL: `bad' subgroup level(90) plot-data check(s), `nhit' horizon row(s) matched"
    global pf = $pf + 1
  }
  else dis as result "Q8c PASS: both subgroup plot-data files carry lb90_ri/ub90_ri equal to e(wdidsgresults_*) (`nhit' horizon rows) and no 95 columns"
}
local q8cf : dir . files "ri3_q8c_*"
foreach f of local q8cf {
  cap erase "`f'"
}

* ================= Q9: continuous treatment: cfx cells permuted for latticetype all,
* refused before estimation for baseTreated; plots redrawn from the rewired matrices. On this
* fixture every treated dose-slope term drops, so the ame matrix is voided (all cells missing)
* and the permuted cells are read from the att matrix ====
mkri3 8 4 3
set seed 109
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) contreat(dose) contreatcontrols(basic) lattice(all 2) makecfxplots randinf(shuffle) reps(30) saveplots(ri3_q9, replace)
xrc Q9a 0 _rc
if _rc == 0 {
  local bad 0
  * the att matrix by name: on this fixture every treated dose-slope term drops, so the ame
  * matrix is voided and its cells are all missing; the permuted cells live in the att matrix
  local nm cfxatt_cfxpost
  cap confirm matrix e(`nm')
  if _rc != 0 local ++bad
  else {
    mata: st_numscalar("__bad", wdp3_recon(0, 95))
    if __bad != 0 local ++bad
    chk3tab , label(Q9b)
    tempname CF CA
    matrix `CF' = e(`nm')
    * the cells' analytic se, from the hidden pre-rewiring snapshot; the cells carry no statistic
    cap matrix `CA' = e(ri_analytic_`nm')
    if _rc != 0 matrix `CA' = J(rowsof(`CF'), 6, .)
    cap confirm matrix e(ridist_`nm')
    if _rc != 0 local ++bad
    else {
      forval r = 1/`=rowsof(`CF')' {
        mata: v = st_matrix("e(ridist_`nm')")[., `r']; v = select(v, v :< .); n = rows(v); c0 = st_matrix("e(ricmp_`nm')")[1, `r']; p = (n >= 2 & c0 < . ? min((1, 2*min(((1 + sum(v :<= c0 + wdp3_tol(c0)))/(n + 1), (1 + sum(v :>= c0 - wdp3_tol(c0)))/(n + 1))))) : .); st_numscalar("__pc", p); v = sort(v, 1); dq = (n >= 2 ? wdp3_dq(v, c0, 0.025) : (., .)); st_numscalar("__lo", (n >= 2 ? (dq[2] < . & dq[2] == c0 ? 0 : st_matrix("`CF'")[`r', 1] - dq[2]) : .)); st_numscalar("__hi", (n >= 2 ? (dq[1] < . & dq[1] == c0 ? 0 : st_matrix("`CF'")[`r', 1] - dq[1]) : .))
        mata: st_numscalar("__off", (n >= 2 ? (wdp3_q(v, 0.025) > 0 | wdp3_q(v, 0.975) < 0) : 0))
        if `CF'[`r', 4] != __pc local ++bad
        if __pc < . & __off == 0 & (`CF'[`r', 5] != __lo | `CF'[`r', 6] != __hi) local ++bad
        if __off == 1 & (`CF'[`r', 5] < . | `CF'[`r', 6] < .) local ++bad
        if `CF'[`r', 2] >= . | `CF'[`r', 2] != `CA'[`r', 2] | `CF'[`r', 3] < . local ++bad
      }
    }
    * the redrawn plot data equals the rewired matrix
    preserve
    cap use ri3_q9_cfx.dta, clear
    if _rc != 0 local ++bad
    else {
      qui keep if matname == "`nm'"
      local nb 0
      forval r = 1/`=_N' {
        if b[`r'] != `CF'[`r', 1] | p[`r'] != `CF'[`r', 4] local ++nb
        if ll[`r'] != `CF'[`r', 5] | ul[`r'] != `CF'[`r', 6] local ++nb
      }
      if `nb' != 0 | _N != rowsof(`CF') local ++bad
    }
    restore
  }
  if `bad' {
    dis as error "Q9c FAIL: `bad' cfx cell check(s)"
    global pf = $pf + 1
  }
}
* Q9d-e: a lattice type whose bins are formed on treated units' rows re-bins the dose in every
* replication, so randinf() refuses makecfxplots with it before any estimation (rc 198), under
* cfxplotnose, ritstat and safety(off) as well. The refusal is pre-estimation: the
* rerandomization loop never starts (no progress line) and no randomization-inference result is posted. The refusal names the lattice type: @LT in the template is replaced by it
local q9err "Error: randinf() and makecfxplots are not compatible with some of the lattice types (here, @LT) that involve specifying a number of bins for wooldid to form automatically. Either change the lattice type or drop makecfxplots."
local q9base att cluster(i) esprelength(1) espostlength(1) contreat(dose) contreatcontrols(basic) makecfxplots randinf(shuffle) reps(30)
local q9legs `""baseTreated 2" "baseTreatedPost 2" "baseTreatedPre 2" "baseTreatedRef 2" "byTreated 2" "byTreatedByTime 2" "byTtre 2" "byTtreByTime 2" "baseTreated 2|cfxplotnose" "byTtre 2|ritstat" "baseTreated 2|safety(off)""'
local q9n 0
local q9bad 0
foreach leg of local q9legs {
  local ++q9n
  gettoken q9lat q9ext : leg, parse("|")
  local q9ext = subinstr(`"`q9ext'"', "|", "", 1)
  mkri3 8 4 3
  set seed 110
  ereturn clear
  qui log using ri3_q9d.txt, text replace name(p3)
  cap noi wooldid y i t ttre, `q9base' lattice(`q9lat') `q9ext'
  local rc = _rc
  qui log close p3
  local lg = fileread("ri3_q9d.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  local lg = subinstr(`"`lg'"', char(10), " ", .)
  local q9miss = 0
  local q9need = subinstr("`q9err'", "@LT", word("`q9lat'", 1), 1)
  if `rc' != 198 local ++q9miss
  if strpos(`"`lg'"', "`q9need'") == 0 local ++q9miss
  if strpos(`"`lg'"', "Rerandomizations (") > 0 | "`e(ri_reps)'" != "" local ++q9miss
  if `q9miss' {
    local ++q9bad
    dis as error "Q9d leg `q9n' (lattice(`q9lat') `q9ext'): rc=`rc', refusal text found=" (strpos(`"`lg'"', "`q9need'") > 0)
  }
}
cap erase ri3_q9d.txt
if `q9bad' {
  dis as error "Q9d FAIL: `q9bad' of `q9n' assignment-dependent lattice legs did not refuse before estimation with the refusal text"
  global pf = $pf + 1
}
else dis as result "Q9d PASS: all `q9n' assignment-dependent lattice legs refuse at rc 198 before estimation"

* ================= Q10: randinf(probabilities) and ristrata(): the draws reconstruct the p and intervals
mkri3 8 4 3
set seed 111
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(30) ristrata(sg) subgroups(sg)
xrc Q10a 0 _rc
if _rc == 0 {
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 {
    dis as error "Q10b FAIL: " __bad " reconstruction mismatch(es) under ristrata"
    global pf = $pf + 1
  }
}
mkri3 8 4 3
set seed 112
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(probabilities) reps(30) riprobs((ttre 4 .) (1 .5 .5) (2 .5 .5) (3 .5 .5) (4 .5 .5) (5 .5 .5) (6 .5 .5) (7 .5 .5) (8 .5 .5))
xrc Q10c 0 _rc
if _rc == 0 {
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 {
    dis as error "Q10d FAIL: " __bad " reconstruction mismatch(es) under randinf(probabilities)"
    global pf = $pf + 1
  }
}

* ================= Q12: riabs - the absolute-value p convention with its symmetric dual
* interval, reconstructed bitwise; it must DIFFER from the equal-tailed p on the same draws
* (non-vacuity), coincide on the mirror-symmetric exact fixture (2/20), reconstruct under
* ritstat (the |t| ranking) at level 95 and 90, and be refused without randinf() ==========
mkri3 8 4 3
set seed 1212
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(30)
xrc Q12a 0 _rc
tempname ETP ETD ETB
if _rc == 0 {
  matrix `ETP' = e(ri_p)
  matrix `ETD' = e(ridist_b)
  matrix `ETB' = e(ri_nullband)
  if "`e(ri_pconv)'" != "equaltailed" | e(ri_abs) != 0 {
    dis as error "Q12b FAIL: e(ri_pconv)/e(ri_abs) wrong on the equal-tailed run"
    global pf = $pf + 1
  }
}
mkri3 8 4 3
set seed 1212
qui log using ri3_q12.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(30) riabs
local rc12 = _rc
qui log close p3
xrc Q12c 0 `rc12'
if `rc12' == 0 {
  local bad 0
  if "`e(ri_pconv)'" != "absolute" | e(ri_abs) != 1 local ++bad
  * same seed, same draws; the band (signed level quantiles) is convention-free
  if mreldif(e(ridist_b), `ETD') != 0 local ++bad
  if mreldif(e(ri_nullband), `ETB') != 0 local ++bad
  * the kernel's own quantile rows are the symmetric +/- q under riabs
  tempname K12
  matrix `K12' = e(ri_kernel)
  forval k = 1/`=colsof(`K12')' {
    if `K12'[13, `k'] == 1 & (`K12'[4, `k'] != -`K12'[5, `k'] | `K12'[5, `k'] < 0) local ++bad
  }
  mata: st_numscalar("__bad", wdp3_reconx(0, 95, 1))
  if __bad != 0 local ++bad
  chk3tab , label(Q12d)
  * non-vacuity: at least one live p differs between the two conventions on these draws
  local ndiff 0
  local nlive 0
  forval k = 1/`=colsof(`ETP')' {
    if `ETP'[1, `k'] < . & e(ri_p)[1, `k'] < . {
      local ++nlive
      if `ETP'[1, `k'] != e(ri_p)[1, `k'] local ++ndiff
    }
  }
  if `nlive' < 3 | `ndiff' == 0 local ++bad
  * the legacy scalar carries the absolute-value p too, e() names the convention, and no
  * footer line restates it
  if e(ri_p_att) != e(wdidmainresults)[1, 4] local ++bad
  * main_att: of the 28 completed draws one is the complement of the observed assignment (4 of
  * 8 clusters treated), whose |s| ties |s_obs| under the tie rule: p = (1 + 1)/(28 + 1)
  if reldif(e(ri_p_att), 2/29) > 1e-12 local ++bad
  if "`e(ri_pconv)'" != "absolute" local ++bad
  * no footer line restates the convention: the lines after the tables are only the allowed ones
  ri3out , log(ri3_q12.txt) label(Q12m)
  if `bad' {
    dis as error "Q12e FAIL: `bad' riabs check(s) (live=`nlive' differing=`ndiff')"
    global pf = $pf + 1
  }
}
* exact enumeration on the Q4 fixture, an exact mirror (the 0.1*i unit trend is absorbed by
* the i fixed effect): the complement of the observed assignment is itself an assignment and
* its statistic is -s_obs in exact arithmetic, so under the tie rule |s| ties and the
* absolute-value p is 2/20, the same as the equal-tailed p
mkri3 6 3 3
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact riabs
xrc Q12f 0 _rc
if _rc == 0 {
  local bad 0
  if abs(e(ri_p_att) - 0.10) > 1e-12 local ++bad
  if e(ri_exact) != 1 | e(ri_completed) != 20 local ++bad
  mata: st_numscalar("__bad", wdp3_reconx(1, 95, 1))
  if __bad != 0 local ++bad
  * symmetric about the estimate
  if reldif(_b[main_att] - e(wdidmainresults)[1, 5], e(wdidmainresults)[1, 6] - _b[main_att]) > 1e-12 local ++bad
  if `bad' {
    dis as error "Q12g FAIL: `bad' exact riabs check(s): p=" e(ri_p_att)
    global pf = $pf + 1
  }
}
* ritstat + riabs: the |t|-ranked p and the symmetric dual interval reconstruct from the draws
mkri3 8 4 3
set seed 1213
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(30) ritstat riabs
xrc Q12h 0 _rc
if _rc == 0 {
  local bad 0
  if "`e(ri_stat)'" != "t" | "`e(ri_pconv)'" != "absolute" local ++bad
  mata: st_numscalar("__bad", wdp3_reconx(0, 95, 1))
  if __bad != 0 local ++bad
  * the displayed p and interval are the posted ones, cell for cell
  chk3tab , label(Q12i2) ts
  * non-vacuity: this is the sampled-mode leg with power against a b-ranked
  * engine - on at least one column the |t| tail count must differ from the |b| tail count
  * (measured: pretreatment_att and ES_att_pre1 give 8 vs 10); a re-seed that loses it fails here
  mata:
    A_ = st_matrix("e(ridist_b)"); S_ = st_matrix("e(ridist_se)")
    cb_ = st_matrix("e(ri_comparator_b)"); cs_ = st_matrix("e(ri_comparator_se)")
    nd_ = 0
    for (k_ = 1; k_ <= cols(A_); k_++) {
      if (cs_[k_] >= . | cs_[k_] <= 0 | cb_[k_] >= .) continue
      ok_ = (A_[., k_] :< .) :& (S_[., k_] :< .) :& (S_[., k_] :> 0)
      tt_ = select(A_[., k_] :/ S_[., k_], ok_)
      bb_ = select(A_[., k_], ok_)
      if (sum(abs(tt_) :>= abs(cb_[k_]/cs_[k_]) - wdp3_tol(cb_[k_]/cs_[k_])) != sum(abs(bb_) :>= abs(cb_[k_]) - wdp3_tol(cb_[k_]))) nd_++
    }
    st_numscalar("__q12idisc", nd_)
  end
  if __q12idisc == 0 {
    dis as error "Q12i FAIL (VACUOUS): the |t| and |b| tail counts agree on every column, so this leg could not tell a b-ranked engine from the t-ranked one; re-seed"
    local ++bad
  }
  if `bad' {
    dis as error "Q12i FAIL: `bad' ritstat+riabs check(s)"
    global pf = $pf + 1
  }
}
* level(90) under ritstat + riabs: the reconstruction follows level()
mkri3 8 4 3
set seed 1213
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(30) ritstat riabs level(90)
xrc Q12j 0 _rc
if _rc == 0 {
  local bad 0
  mata: st_numscalar("__bad", wdp3_reconx(0, 90, 1))
  if __bad != 0 local ++bad
  chk3tab , label(Q12k2) ts
  if `bad' {
    dis as error "Q12k FAIL: `bad' level(90) ritstat+riabs check(s)"
    global pf = $pf + 1
  }
}
* stray
mkri3 8 4 3
cap noi wooldid y i t ttre, att cluster(i) riabs
xrc Q12l 198 _rc

* ================= Q13: sharp-null caveat direction. In a staggered
* design the reassigned onsets move actual post-treatment outcomes into the draws'
* pre-treatment horizons, so the pre-period null distribution WIDENS with the true
* effect while the observed pre-period statistic (no pre-trend in the DGP) does not:
* the pre-period p rises and the null SD grows. Same seed, same draws, effect 0 vs 30.
* The footer caveat that stated the direction is no longer printed; e(ri_precaveat) still
* marks the run as one with pre-treatment rows, and the lines after the tables are checked =========
cap program drop mkri3s
program define mkri3s
  args eff
  clear
  set seed 4242
  set sortseed 4242
  qui set obs 12
  qui gen i = _n
  qui gen ttre = cond(_n <= 4, 4, cond(_n <= 8, 6, .))
  qui expand 9
  qui bysort i: gen t = _n
  qui gen y = `eff'*(t >= ttre & ttre < .) + 0.1*i + rnormal()
end
foreach eff in 0 30 {
  mkri3s `eff'
  set seed 113
  qui log using ri3_q13.txt, text replace name(p3)
  cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(80)
  local rc = _rc
  qui log close p3
  xrc Q13a_`eff' 0 `rc'
  if `rc' == 0 {
    ri3out , log(ri3_q13.txt) label(Q13d_`eff')
    if "`e(ri_precaveat)'" != "1" {
      dis as error "Q13e_`eff' FAIL: e(ri_precaveat) = [`e(ri_precaveat)'] on a run with pre-treatment rows"
      global pf = $pf + 1
    }
    local rn : roweq e(wdidmainresults)
    local k 0
    local q13k 0
    foreach r of local rn {
      local ++k
      if "`r'" == "ES_att" & e(wdidmainresults)[`k', 7] == -2 local q13k `k'
    }
    if `q13k' == 0 {
      dis as error "Q13b_`eff' FAIL: no ES_att row at relyr -2"
      global pf = $pf + 1
    }
    else {
      local q13p`eff' = e(ri_p)[1, `q13k']
      local q13sd`eff' = e(ri_sd)[1, `q13k']
    }
  }
}
if "`q13sd0'" != "" & "`q13sd30'" != "" {
  if !(`q13sd30' > 3*`q13sd0' & `q13p30' >= `q13p0') {
    dis as error "Q13c FAIL: pre-period null SD `q13sd0' -> `q13sd30', p `q13p0' -> `q13p30' (expected the null band to widen and the p-values to rise with the true effect)"
    global pf = $pf + 1
  }
}

* ================= Q14: rseed() under randinf() is accepted: the same
* seed reproduces the draws bitwise whatever the session's RNG state, e(ri_seed) records
* it, and the integer validation runs under randinf() too =============================
mkri3 8 4 3
set seed 1
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(25) rseed(77)
xrc Q14a 0 _rc
if _rc == 0 {
  tempname q14a
  matrix `q14a' = e(ridist_b)
  if "`e(ri_seed)'" != "77" {
    dis as error "Q14b FAIL: e(ri_seed) = `e(ri_seed)'"
    global pf = $pf + 1
  }
  set seed 999
  qui gen double q14junk = runiform()
  drop q14junk
  cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(25) rseed(77)
  xrc Q14c 0 _rc
  if _rc == 0 {
    if mreldif(e(ridist_b), `q14a') != 0 {
      dis as error "Q14d FAIL: rseed(77) did not reproduce the rerandomization draws"
      global pf = $pf + 1
    }
  }
}
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(25) rseed(1.5)
xrc Q14e 198 _rc
cap noi wooldid y i t ttre, att cluster(i) rseed(77)
xrc Q14f 198 _rc

* ================= Q15: the cluster designs randinf() accepts. A cluster finer than the
* unit is refused up front (459) with the reason: i is the unit and four units share onset 4,
* so i is not the treatment-onset grouping and cannot be rebuilt; cluster == i and a coarser
* cluster (every unit inside one cluster, onset constant within it, nothing rebuilt) still
* run =====================================================================================
mkri3 8 4 3
qui gen c2 = 2*i - (t <= 4)
qui log using ri3_q15.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(c2) randinf(shuffle) reps(20)
local rc = _rc
qui log close p3
xrc Q15a 459 `rc'
local lg = fileread("ri3_q15.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
* the refusal is an SMCL paragraph longer than the line: its continuation is indented 4
local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
local lg = subinstr(`"`lg'"', char(10), " ", .)
if strpos(`"`lg'"', "Error: for randomization inference, one of the following must hold: (1) the cluster variable is the cohort variable i, (2) all cohorts i are contained within clusters, or (3) clusters are contained within cohorts i and cohorts represent treatment onset groupings.") == 0 {
  dis as error "Q15b FAIL: the cluster-design refusal does not name the cause"
  global pf = $pf + 1
}
qui gen s = ceil(i/2)
cap noi wooldid y i t ttre, att cluster(s) randinf(shuffle) reps(20)
xrc Q15c 0 _rc
if _rc == 0 & e(ri_irebuilt) != 0 {
  dis as error "Q15c FAIL: the coarser cluster rebuilt i (e(ri_irebuilt) = `=e(ri_irebuilt)')"
  global pf = $pf + 1
}
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20)
xrc Q15d 0 _rc

* ================= Q16: exact enumeration and the fixed metric of the subgroup equality
* test: when the observed assignment is one of the enumerated draws, the randomization
* covariance is formed from the draws alone (appending the comparator would count it twice),
* and the p is the plain share of W_r >= W_obs over the assignments that completed.
* Reconstructed for joint_att_allsgssame (the chain contrast of main_SG0_att and main_SG1_att)
* from e(ridist_b) and e(ri_comparator_b), against e(ri_sgW)/e(ri_sgWobs). On the Q4 fixture:
* Q16a-b with ristrata(sg), where all 9 assignments complete (n = M); Q16c-d unstratified, where
* the 2 of 20 assignments that put every treated cluster in one subgroup fail whole, so the
* reference set is the 18 that completed and the share stays plain because the observed
* assignment is a member of it (the reduced set of Q29, here for the equality test) ======
mata:
// returns the number of mismatches; n (listwise-complete rows on the two columns), membership
// of the observed assignment and the recomputed share come back through locals. e(ridist_b)
// holds the completed assignments only, e(ri_sgW) one row per assignment (a failed one
// missing): the non-missing W_r are matched, in order, to the rows of the draws
real scalar wdp3_q16(real scalar ka, real scalar kb, real scalar jc)
{
  real matrix A, D, dev
  real rowvector cm, C
  real colvector ok, Wp, Wv
  real scalar n, r, S, Wo, Wpo, bad, nex
  A = st_matrix("e(ridist_b)")[., (ka, kb)]
  cm = st_matrix("e(ri_comparator_b)")[1, (ka, kb)]
  Wp = st_matrix("e(ri_sgW)")[., jc]
  Wpo = st_matrix("e(ri_sgWobs)")[1, jc]
  ok = rowmissing(A) :== 0
  n = sum(ok)
  st_local("q16n", strofreal(n))
  st_local("q16m", strofreal(sum(rowsum(A :== cm) :== 2) >= 1))
  Wv = select(Wp, Wp :< .)
  if (n < 2 | rows(Wv) != n | hasmissing(cm)) return(1)
  bad = 0
  D = select(A, ok)
  dev = D :- mean(D)
  C = (1, -1)
  S = C * ((dev' * dev) / (n - 1)) * C'
  Wo = (C * cm')^2 / S
  if (reldif(Wo, Wpo) > 1e-8) bad++
  for (r = 1; r <= n; r++) {
    if (reldif((C * D[r, .]')^2 / S, Wv[r]) > 1e-8) bad++
  }
  // read W_obs from the matrix, never through a local: the observed assignment's own row
  // carries W == W_obs exactly, and a rounded value would move it across the >= boundary
  nex = sum(Wv :>= Wpo - wdp3_tol(Wpo))
  st_local("q16p", strofreal(nex/n, "%12.0g"))
  if (abs(nex/n - st_numscalar("e(joint_att_allsgssame)")) > 1e-12) bad++
  return(bad)
}
end
cap program drop q16chk
program define q16chk
  args label full
  local bad 0
  local q16n .
  local q16m .
  local q16p .
  if e(ri_exact) != 1 local ++bad
  if `full' & e(ri_completed) != e(ri_npossible) local ++bad
  if !`full' & e(ri_completed) >= e(ri_npossible) local ++bad
  local ka = colnumb(e(ridist_b), "main_SG0_att")
  local kb = colnumb(e(ridist_b), "main_SG1_att")
  cap local jc = colnumb(e(ri_sgW), "joint_att_allsgssame")
  if _rc != 0 | "`jc'" == "" local jc .
  if `ka' >= . | `kb' >= . | `jc' >= . local ++bad
  else {
    mata: st_numscalar("__bad", wdp3_q16(`ka', `kb', `jc'))
    if __bad != 0 local ++bad
    if `q16m' != 1 | `q16n' != e(ri_completed) local ++bad
  }
  dis "`label': n=`q16n' completed=" e(ri_completed) " npossible=" e(ri_npossible) " member=`q16m' share=`q16p' posted p=" e(joint_att_allsgssame)
  if `bad' {
    dis as error "`label' FAIL: `bad' check(s) - the exact-mode equality test is not the draws-only metric and plain share over the completed assignments"
    global pf = $pf + 1
  }
end
mkri3 6 3 3
cap noi wooldid y i t ttre, att cluster(i) subgroups(sg) randinf(shuffle) riexact ristrata(sg)
xrc Q16a 0 _rc
if _rc == 0 q16chk Q16b 1
mkri3 6 3 3
cap noi wooldid y i t ttre, att cluster(i) subgroups(sg) randinf(shuffle) riexact
xrc Q16c 0 _rc
if _rc == 0 q16chk Q16d 0

* ================= Q17: a 10-digit subgroup value: the run completes, e(wdidsgresults_<sg>)
* (24 characters) is posted, and so is the hidden analytic twin ri_analytic_sgresults_<sg>, whose
* name is exactly Stata's 32-character limit (the twin is skipped only past 32 characters, which
* subgroups() cannot reach: an 11-digit value is refused by Stata's factor-variable syntax) ==
mkri3 8 4 3
* (double: a 10-digit value is not representable as the fixture's float sg)
qui gen double sg2 = 1000000000 + sg
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) subgroups(sg2)
xrc Q17a 0 _rc
if _rc == 0 {
  cap confirm matrix e(wdidsgresults_1000000001)
  local bad = _rc != 0
  cap confirm matrix e(ri_analytic_sgresults_1000000001)
  if _rc != 0 local ++bad
  if `bad' {
    dis as error "Q17b FAIL: long subgroup value - visible table or its 32-character analytic twin absent"
    global pf = $pf + 1
  }
}

* ================= Q11: a plain run after all of this is untouched by the engine ======
mkri3 8 4 3
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
xrc Q11a 0 _rc
if _rc == 0 {
  if mreldif(e(wdidmainresults), `AN') != 0 {
    dis as error "Q11b FAIL: the analytic table moved after the randinf() runs"
    global pf = $pf + 1
  }
}

cap erase ri3_q1.dta
foreach f in ri3_q1.txt ri3_q1r.txt ri3_q5.txt ri3_q7.txt ri3_q7b.txt ri3_q12.txt ri3_q13.txt ri3_q14.txt ri3_q15.txt ri3_q17.txt {
  cap erase `f'
}
cap erase ri3_q1_ES.dta
cap erase ri3_q8_ES.dta
cap erase ri3_q9_cfx.dta
local gl : dir . files "ri3_q*.gph"
foreach f of local gl {
  cap erase `f'
}

* ================= Q21: the randomization-inference reproducibility record:
* e(ri_rngstate) is posted, replays the draws exactly, and risave() carries the
* engine/seed/rngstate characteristics; the projection line prints ===================
mkri3 8 4 3
set seed 2121
qui log using ri3_q21.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) risave(ri3_q21, replace)
local rc = _rc
qui log close p3
xrc Q21a 0 `rc'
local q21st `e(ri_rngstate)'
matrix Q21D1 = e(ridist_b)
local lg = fileread("ri3_q21.txt")
if strlen("`q21st'") < 100 | strpos(`"`lg'"', "projected for 20 rerandomizations)") == 0 {
  dis as error "Q21b FAIL: e(ri_rngstate) not posted or no runtime projection"
  global pf = $pf + 1
}
preserve
usegate3 ri3_q21 Q21s
local q21eng `_dta[wooldid_engine]'
local q21rl = strlen("`_dta[wooldid_rngstate]'")
restore
if "`q21eng'" != "randinf" | `q21rl' < 100 {
  dis as error "Q21c FAIL: risave() characteristics missing (engine=`q21eng' rnglen=`q21rl')"
  global pf = $pf + 1
}
mkri3 8 4 3
set rngstate `q21st'
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20)
xrc Q21d 0 _rc
if mreldif(Q21D1, e(ridist_b)) != 0 {
  dis as error "Q21e FAIL: set rngstate e(ri_rngstate) does not replay the rerandomization draws"
  global pf = $pf + 1
}
cap erase ri3_q21.txt
cap erase ri3_q21.dta

* ================= Q22: the p-value conventions and the
* Monte-Carlo precision record. From the same draws: riabs = (1 + c)/(n + 1) |s| share,
* from which the plain c/n share (ritest's number) is recovered exactly as ((n+1)p - 1)/n with
* n from e(ri_n); rirawp is not an option and is refused with r(198);
* riside(left|right) = the one-sided add-one shares, which e(ri_p_lo) /
* e(ri_p_hi) carry under every convention and whose 2*min is the default p; e(ri_p_se)
* and e(ri_p_ci) follow the documented formulas; the conventions are mutually exclusive
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(22)
local q22n = e(ri_completed)
matrix Q22D = e(ridist_b)
matrix Q22C = e(ri_comparator_b)
local q22p0 = e(ri_p)[1, 1]
local q22lo = e(ri_p_lo)[1, 1]
local q22hi = e(ri_p_hi)[1, 1]
local q22se = e(ri_p_se)[1, 1]
local q22cl = e(ri_p_ci)[1, 1]
local q22ch = e(ri_p_ci)[2, 1]
mata: D = st_matrix("Q22D")[., 1]; c = st_matrix("Q22C")[1, 1]; D = select(D, D :< .); n = rows(D); m0 = sum(D :<= c + wdp3_tol(c)); m1 = sum(D :>= c - wdp3_tol(c)); ma = sum(abs(D) :>= abs(c) - wdp3_tol(c)); st_numscalar("q22_n", n); st_numscalar("q22_plo", (1 + m0)/(n + 1)); st_numscalar("q22_phi", (1 + m1)/(n + 1)); st_numscalar("q22_raw", ma/n); st_numscalar("q22_abs", (1 + ma)/(n + 1)); cc = min((m0, m1)); q = cc/n; st_numscalar("q22_se", 2*sqrt(q*(1 - q)/n)); st_numscalar("q22_cl", min((1, 2*(cc <= 0 ? 0 : invibeta(cc, n - cc + 1, .025))))); st_numscalar("q22_ch", min((1, 2*(cc >= n ? 1 : invibeta(cc + 1, n - cc, .975)))))
di "Q22 n=`q22n'/" q22_n " p=" %10.8f `q22p0' " 2min=" %10.8f min(1, 2*min(q22_plo, q22_phi)) " lo=" %10.8f `q22lo' "/" %10.8f q22_plo " hi=" %10.8f `q22hi' "/" %10.8f q22_phi " se=" %10.8f `q22se' "/" %10.8f q22_se " ci=[" %8.6f `q22cl' "," %8.6f `q22ch' "] hand=[" %8.6f q22_cl "," %8.6f q22_ch "] pconv=`e(ri_pconv)'"
if reldif(`q22p0', min(1, 2*min(q22_plo, q22_phi))) > 1e-12 | reldif(`q22lo', q22_plo) > 1e-12 | reldif(`q22hi', q22_phi) > 1e-12 ///
   | reldif(`q22se', q22_se) > 1e-10 | reldif(`q22cl', q22_cl) > 1e-8 | reldif(`q22ch', q22_ch) > 1e-8 | "`e(ri_pconv)'" != "equaltailed" {
  dis as error "Q22a FAIL: the tail-share / precision record does not reconstruct from the draws"
  global pf = $pf + 1
}
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(22) riabs
local q22a = e(ri_p)[1, 1]
local q22an = e(ri_n)[1, 1]
local q22r = ((`q22an' + 1)*`q22a' - 1)/`q22an'
di "Q22 riabs p=" %10.8f `q22a' " hand (1+c)/(n+1)=" %10.8f q22_abs " n=`q22an'/" q22_n " recovered c/n=" %10.8f `q22r' " hand c/n=" %10.8f q22_raw " pconv=`e(ri_pconv)' absp=" e(ri_abs)
* the 40 draws include one redraw of the observed assignment and one complement of it (4 of 8
* clusters treated), whose |s| ties |s_obs| under the tie rule: (1 + 2)/(40 + 1)
if reldif(`q22a', q22_abs) > 1e-12 | reldif(`q22a', 3/41) > 1e-12 | `q22an' != q22_n | reldif(`q22r', q22_raw) > 1e-12 | "`e(ri_pconv)'" != "absolute" | e(ri_abs) != 1 {
  dis as error "Q22b FAIL: riabs is not the add-one absolute share, or the plain c/n share does not recover from it"
  global pf = $pf + 1
}
mkri3 8 4 3
cap qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rirawp
xrc Q22h 198 _rc
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(22) riside(left)
local q22l = e(ri_p)[1, 1]
local q22lconv `e(ri_pconv)'
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(22) riside(right)
local q22rt = e(ri_p)[1, 1]
di "Q22 left p=" %10.8f `q22l' " (" %10.8f q22_plo ") right p=" %10.8f `q22rt' " (" %10.8f q22_phi ") convs=`q22lconv'/`e(ri_pconv)'"
if reldif(`q22l', q22_plo) > 1e-12 | reldif(`q22rt', q22_phi) > 1e-12 | "`q22lconv'" != "left" | "`e(ri_pconv)'" != "right" {
  dis as error "Q22c FAIL: riside() does not report the one-sided add-one share"
  global pf = $pf + 1
}
mkri3 8 4 3
cap qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) riside(up)
xrc Q22d 198 _rc
mkri3 8 4 3
cap qui wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) riside(left) riabs
xrc Q22e 198 _rc
mkri3 8 4 3
cap qui wooldid y i t ttre, att cluster(i) riside(left)
xrc Q22f 198 _rc
* the bootstrap analogue: hidden e(boot_ptails) reconstructs from e(bootdist)
mkri3 8 4 3
qui wooldid y i t ttre, att cluster(i) bootstrap(standard) reps(40) rseed(22)
matrix Q22B = e(bootdist)
matrix Q22T = e(boot_ptails)
* the shares rank raw draws against 0, where the tie rule admits exact ties only (wdp3_tol(0)
* = 0), so the plain comparisons below are the rule
mata: D = st_matrix("Q22B")[., 1]; D = select(D, D :< .); n = rows(D); m0 = sum(D :<= 0); m1 = sum(D :>= 0); cc = min((m0, m1)); q = cc/n; st_numscalar("q22b_lo", m0/n); st_numscalar("q22b_hi", m1/n); st_numscalar("q22b_se", 2*sqrt(q*(1 - q)/n)); st_numscalar("q22b_cl", min((1, 2*(cc <= 0 ? 0 : invibeta(cc, n - cc + 1, .025))))); st_numscalar("q22b_ch", min((1, 2*(cc >= n ? 1 : invibeta(cc + 1, n - cc, .975)))))
di "Q22 boot_ptails: lo=" Q22T[1,1] "/" q22b_lo " hi=" Q22T[2,1] "/" q22b_hi " se=" Q22T[3,1] "/" q22b_se " ci=[" Q22T[4,1] "," Q22T[5,1] "] hand=[" q22b_cl "," q22b_ch "]"
if reldif(Q22T[1,1], q22b_lo) > 1e-12 | reldif(Q22T[2,1], q22b_hi) > 1e-12 | reldif(Q22T[3,1], q22b_se) > 1e-10 | reldif(Q22T[4,1], q22b_cl) > 1e-8 | reldif(Q22T[5,1], q22b_ch) > 1e-8 {
  dis as error "Q22g FAIL: e(boot_ptails) does not reconstruct from e(bootdist)"
  global pf = $pf + 1
}

* ================= Q24: makeplots with no event-study window under
* randinf() does not die r(2000) in the deferred plot call =============================
mkri3 8 4 3
set graphics off
cap qui wooldid y i t ttre, att cluster(i) makeplots randinf(shuffle) reps(20) rseed(24)
xrc Q24a 0 _rc
cap confirm matrix e(wdidmainresults)
xrc Q24b 0 _rc


* ================= Q25-Q28: one-sided floors, exact-mode shares and p-values of 0
cap program drop scan3
program define scan3, rclass
  args lf needle
  tempname fh
  local found 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`needle'"') != 0 local ++found
    file read `fh' line
  }
  file close `fh'
  return scalar found = `found'
end
* Q25 at reps(20) the one-sided floor is 1/21, so a riside(right) p can fall
* below .05 where the equal-tailed floor 2/21 cannot
mkri3 8 4 3
tempfile q25
save `q25'
foreach conv in "" "riabs" "riside(right)" {
  use `q25', clear
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) rseed(25) `conv'
  local rc = _rc
  xrc "Q25 `conv'" 0 `rc'
  local q25p_`=cond("`conv'" == "", "eq", cond("`conv'" == "riabs", "abs", "right"))' = e(ri_p)[1,1]
}
dis "Q25 p: eq=`q25p_eq' abs=`q25p_abs' right=`q25p_right'"
if `q25p_right' >= .05 {
  dis as error "Q25 FAIL: the riside(right) p does not reach below .05 at reps(20) (right p `q25p_right')"
  global pf = $pf + 1
}
* Q26: under riexact the shares are exact - e(ri_p_se) and e(ri_p_ci) are
* missing and the footer says the run used all the assignments; a sampled companion reports
* both (the SE is 0 when no draw reaches the observed statistic, as Stata's permute reports),
* and the interval brackets the p, with no enumeration line
use `q25', clear
qui log using ri3_q26.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact
local rc = _rc
qui log close p3
xrc Q26a 0 `rc'
matrix Q26S = e(ri_p_se)
matrix Q26C = e(ri_p_ci)
matrix Q26P = e(ri_p)
mata: st_local("q26miss", strofreal(allof(st_matrix("Q26S"), .) & allof(st_matrix("Q26C"), .)))
* the footer line "Randomization inference conducted with all X possible alternative
* assignments." with X = e(ri_reps), and nothing else after the tables; the same on replay
ri3out , log(ri3_q26.txt) label(Q26c)
local q26f = r(nex)
qui log using ri3_q26.txt, text replace name(p3)
cap noi wooldid
local rcr = _rc
qui log close p3
xrc Q26d 0 `rcr'
ri3out , log(ri3_q26.txt) label(Q26e)
local q26fr = r(nex)
cap erase ri3_q26.txt
use `q25', clear
qui log using ri3_q26.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(40) rseed(26)
local rc = _rc
qui log close p3
xrc Q26b 0 `rc'
matrix Q26S2 = e(ri_p_se)
matrix Q26C2 = e(ri_p_ci)
matrix Q26P2 = e(ri_p)
ri3out , log(ri3_q26.txt) label(Q26f)
local q26h = (r(nex) == 0)
cap erase ri3_q26.txt
dis "Q26 exact: p=" Q26P[1,1] " se/ci all missing=`q26miss' footer exact=`q26f' replay=`q26fr' | sampled: p=" Q26P2[1,1] " se=" Q26S2[1,1] " ci=[" Q26C2[1,1] "," Q26C2[2,1] "] no enumeration line=`q26h'"
if `q26miss' != 1 | `q26f' != 1 | `q26fr' != 1 | Q26P[1,1] >= . | Q26S2[1,1] >= . | Q26S2[1,1] < 0 | Q26C2[1,1] > Q26P2[1,1] | Q26C2[2,1] < Q26P2[1,1] | `q26h' != 1 {
  dis as error "Q26 FAIL: Monte-Carlo precision under riexact / sampled draws"
  global pf = $pf + 1
}
* Q28: on sampled draws with a strong effect on a
* large assignment space no draw reaches the observed statistic, so the plain c/n share
* recovered from riabs is exactly 0 and riabs itself sits at its floor 1/(n+1). No
* randinf() convention prints a p of 0: not under the default or riabs on sampled draws,
* nor under an exact enumeration (an exact share is never below 1/M since the observed
* assignment is a member). The p = 0 resolution note these legs scanned for is no longer
* printed by any path; each log is held to the allowed lines after the tables instead
mkri3 20 8 3
tempfile q28
save `q28'
qui log using ri3_q28.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(99) rseed(28) riabs
local rc = _rc
qui log close p3
xrc Q28a 0 `rc'
local q28a = e(ri_p)[1,1]
local q28an = e(ri_n)[1,1]
local q28p = ((`q28an' + 1)*`q28a' - 1)/`q28an'
if `rc' == 0 ri3out , log(ri3_q28.txt) label(Q28b)
foreach conv in "" "riabs" {
  use `q28', clear
  qui log using ri3_q28.txt, text replace name(p3)
  cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(99) rseed(28) `conv'
  local rc = _rc
  qui log close p3
  xrc "Q28 `conv'" 0 `rc'
  if `rc' == 0 ri3out , log(ri3_q28.txt) label("Q28c `conv'")
}
use `q25', clear
qui log using ri3_q28.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) riexact riabs
local rc = _rc
qui log close p3
xrc Q28d 0 `rc'
mata: st_local("q28min", strofreal(min(st_matrix("e(ri_p)"))))
local q28M = e(ri_completed)
if `rc' == 0 ri3out , log(ri3_q28.txt) label(Q28e)
cap erase ri3_q28.txt
dis "Q28 riabs sampled: p=`q28a' (floor " 1/(`q28an' + 1) ") recovered c/n=`q28p' | exact riabs: min p=`q28min' completed=`q28M'"
if abs(`q28p') > 1e-12 | reldif(`q28a', 1/(`q28an' + 1)) > 1e-12 | `q28min' < 1/`q28M' - 1e-6 {
  dis as error "Q28 FAIL: a randinf() p below its floor, or the zero plain share recovered from riabs"
  global pf = $pf + 1
}

* ---- Q29: an INCOMPLETE riexact enumeration keeps the exact share ----
* Units 7-8 are observed only from t = 4, and one of the 28 assignments fails to estimate; a
* failed assignment fails whole, so every element's reference set is the 27 that completed
* (e(ri_n) equal to e(ri_completed) on every column) and the end-of-run count says so. The
* observed assignment is one of the enumerated columns whether or not others failed, so the
* share stays exact over the assignments that completed (it does not fall back to the add-one
* form (1 + m)/(n + 1)). What incompleteness costs is resolution, not the convention.
mkri3 8 2 3
qui drop if inlist(i, 7, 8) & t < 4
tempfile q29d
qui save `q29d'
use `q29d', clear
qui log using ri3_q29.txt, text replace name(q29l)
cap noi wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(2) randinf(shuffle) riexact
local q29rc = _rc
qui log close q29l
* the end-of-run count: "Caution: X/N rerandomizations failed ..." with X = e(ri_failed) and
* N = e(ri_reps), after the enumeration line; the same on replay. e(ri_failed) must be the
* assignments that did not complete
if e(ri_failed) >= . | e(ri_failed) == 0 {
  dis as error "Q29 FAIL (VACUOUS): no rerandomization failed on this fixture (e(ri_failed) = " e(ri_failed) "), so the caution line was not checked - change the fixture"
  global pf = $pf + 1
}
ri3out , log(ri3_q29.txt) label(Q29d)
local q29cau = (r(nca) == 1 & r(nex) == 1 & e(ri_failed) == e(ri_reps) - e(ri_completed))
qui log using ri3_q29.txt, text replace name(q29l)
cap noi wooldid
local q29rcr = _rc
qui log close q29l
xrc Q29e 0 `q29rcr'
ri3out , log(ri3_q29.txt) label(Q29f)
local q29cau = `q29cau' & r(nca) == 1 & r(nex) == 1
cap erase ri3_q29.txt
mata: st_local("q29nu", strofreal(sum(st_matrix("e(ri_n)") :!= st_numscalar("e(ri_completed)"))))
matrix Q29D = e(ridist_b)
matrix Q29C = e(ri_comparator_b)
matrix Q29P = e(ri_p)
matrix Q29LO = e(ri_p_lo)
matrix Q29HI = e(ri_p_hi)
matrix Q29N = e(ri_n)
matrix Q29SE = e(ri_p_se)
matrix Q29CI = e(ri_p_ci)
local q29np = e(ri_npossible)
* T1 membership: the observed assignment's row of the posted draws carries the comparator
mata: st_local("q29t1", strofreal(sum(rowsum(st_matrix("Q29D") :== st_matrix("Q29C")) :== cols(st_matrix("Q29D"))) >= 1))
* T2 the convention, recomputed from the posted draws
mata {
  D = st_matrix("Q29D"); C = st_matrix("Q29C")
  bad = 0; minn = .; anyshort = 0
  for (k = 1; k <= cols(D); k++) {
    v = select(D[., k], D[., k] :< .)
    nk = rows(v)
    if (nk < 2 | C[1, k] >= .) continue
    m1 = sum(v :>= C[1, k] - wdp3_tol(C[1, k])); m0 = sum(v :<= C[1, k] + wdp3_tol(C[1, k]))
    if (abs(st_matrix("Q29HI")[1, k] - m1/nk) > 1e-12) bad = bad + 1
    if (abs(st_matrix("Q29LO")[1, k] - m0/nk) > 1e-12) bad = bad + 1
    if (abs(st_matrix("Q29P")[1, k] - min((1, 2*min((m0, m1))/nk))) > 1e-12) bad = bad + 1
    if (st_matrix("Q29N")[1, k] != nk) bad = bad + 1
    if (nk < strtoreal(st_local("q29np"))) anyshort = anyshort + 1
    if (m1 == 1 & abs(st_matrix("Q29HI")[1, k] - 1/nk) > 1e-12) bad = bad + 1
    if (nk < minn) minn = nk
  }
  st_local("q29bad", strofreal(bad))
  st_local("q29short", strofreal(anyshort))
  st_local("q29minn", strofreal(minn))
}
* T5 the enumeration carries no Monte-Carlo error, incomplete columns included
mata: st_local("q29t5", strofreal(allof(st_matrix("Q29SE"), .) & allof(st_matrix("Q29CI"), .)))
* T8 no leakage into sampled mode: M is missing there, so the add-one form must stand
use `q29d', clear
cap qui wooldid y i t ttre, att cluster(i) esprelength(3) espostlength(2) randinf(shuffle) reps(200) rseed(29)
local q29rc8 = _rc
matrix Q29D8 = e(ridist_b)
matrix Q29C8 = e(ri_comparator_b)
matrix Q29P8 = e(ri_p)
matrix Q29SE8 = e(ri_p_se)
mata {
  D = st_matrix("Q29D8"); C = st_matrix("Q29C8")
  bad8 = 0
  for (k = 1; k <= cols(D); k++) {
    v = select(D[., k], D[., k] :< .)
    nk = rows(v)
    if (nk < 2 | C[1, k] >= .) continue
    m1 = sum(v :>= C[1, k] - wdp3_tol(C[1, k])); m0 = sum(v :<= C[1, k] + wdp3_tol(C[1, k]))
    if (abs(st_matrix("Q29P8")[1, k] - min((1, 2*(min((m0, m1)) + 1)/(nk + 1)))) > 1e-12) bad8 = bad8 + 1
  }
  st_local("q29bad8", strofreal(bad8))
  st_local("q29se8", strofreal(allof(st_matrix("Q29SE8"), .)))
}
dis "Q29: rc=`q29rc' npossible=`q29np' shortest n=`q29minn' short cols=`q29short' recompute mismatches=`q29bad' | end count printed=`q29cau' columns with n != completed=`q29nu' member=`q29t1' no-MC-error=`q29t5' | sampled rc=`q29rc8' add-one mismatches=`q29bad8' se all missing=`q29se8'"
if `q29rc' != 0 | `q29t1' != 1 | `q29bad' != 0 | `q29short' == 0 | !`q29cau' | `q29nu' != 0 | `q29t5' != 1 {
  dis as error "Q29 FAIL: an incomplete riexact enumeration did not keep the exact share"
  global pf = $pf + 1
}
if `q29rc8' != 0 | `q29bad8' != 0 | `q29se8' != 0 {
  dis as error "Q29c FAIL: membership leaked into sampled mode (mismatches=`q29bad8', se all missing=`q29se8')"
  global pf = $pf + 1
}

* ---- Q32: every randinf() run posts its
* randomization inference under the derivable names estout reads AHEAD of any covariance, so a
* coefficient table built with the standard tools carries this run's real randomization-inference
* p-values and intervals - in fast mode (fastnose), and on the plain run and under ritstat, where
* the analytic e(V) is posted beside them and estout would otherwise derive analytic p-values,
* intervals and stars from it. The contract: on all three runs e(p) and e(ci_l)/e(ci_u) are
* posted and EQUAL the ri_ matrices, name for name, and no e(se) is posted; in fast mode nothing
* is invented - no e(V), so test still refuses; and where estout is installed, the p it tables
* on the plain run is the randomization-inference p. ----
cap program drop q32chk
program define q32chk
  * hands back in `q32b' the number of failed checks on the derivable names
  local bad 0
  foreach nm in p ci_l ci_u ri_p ri_ci {
    cap confirm matrix e(`nm')
    if _rc != 0 local ++bad
  }
  cap confirm matrix e(se)
  if _rc == 0 local ++bad
  if `bad' == 0 {
    tempname P L U PP CI
    matrix `P' = e(p)
    matrix `L' = e(ci_l)
    matrix `U' = e(ci_u)
    matrix `PP' = e(ri_p)
    matrix `CI' = e(ri_ci)
    if "`: colfullnames `P''" != "`: colfullnames `PP''" local ++bad
    if colsof(`P') != colsof(`PP') | colsof(`L') != colsof(`PP') | colsof(`U') != colsof(`PP') local ++bad
    else {
      forval c = 1/`=colsof(`P')' {
        if `P'[1,`c'] != `PP'[1,`c'] local ++bad
        if `L'[1,`c'] != `CI'[1,`c'] local ++bad
        if `U'[1,`c'] != `CI'[2,`c'] local ++bad
      }
    }
  }
  c_local q32b `bad'
end
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(32) fastnose
q32chk
local q32bad = `q32b'
cap confirm matrix e(V)
if _rc == 0 local ++q32bad
cap test main_att = 0
local q32trc = _rc
if `q32trc' == 0 local ++q32bad
local q32rep fast=`q32bad'
foreach q32m in plain ritstat {
  qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(20) rseed(32) `=cond("`q32m'" == "ritstat", "ritstat", "")'
  q32chk
  cap confirm matrix e(V)
  if _rc != 0 local ++q32b
  local q32rep `q32rep' `q32m'=`q32b'
  local q32bad = `q32bad' + `q32b'
  if "`q32m'" == "plain" {
    * estout's own reading: the p it tables for main_att must be the randomization-inference p, where e(V)
    * alone would give the analytic one
    local q32est skipped (estout not installed)
    cap which estout
    if _rc == 0 {
      tempname Q32E Q32PP
      matrix `Q32PP' = e(ri_p)
      qui estout ., cells(p)
      matrix `Q32E' = r(coefs)
      local q32r = rownumb(`Q32E', "main_att")
      local q32k = colnumb(`Q32PP', "main_att")
      if `q32r' >= . | `q32k' >= . local ++q32bad
      else {
        local q32est = `Q32E'[`q32r', 1]
        if `Q32E'[`q32r', 1] != `Q32PP'[1, `q32k'] local ++q32bad
      }
    }
  }
}
if `q32bad' != 0 {
  dis as error "Q32 FAIL: derivable-name posting bad=`q32bad' (`q32rep'; fast-mode test rc=`q32trc'; estout p on the plain run=`q32est')"
  global pf = $pf + 1
}
else dis as result "Q32 PASS: fast mode, the plain run and ritstat all post e(p)/e(ci_l)/e(ci_u) equal to the ri_ matrices and no e(se); fast mode posts no e(V) and test refuses (rc=`q32trc'); estout's p on the plain run=`q32est'"

* ------------------------------------------- Q33: cfxplotnose under randinf()
* under randinf() cfxplotnose keeps the six-column cfx shape (missing-padded), as fastnose
* does, so wooldid_ricellsx rewires every cfx matrix and the cells carry randomization
* inference. A one-column matrix would be skipped on its six-column test, leaving analytic
* plot cells under a randomization-inference header with nothing said.
clear
set obs 20
gen i = _n
gen ttre = cond(i <= 8, 5, cond(i <= 15, 7, .))
expand 10
bysort i: gen t = _n
set seed 4411
gen dose = runiform() + 0.5
gen y = 1.1*(t >= ttre & ttre < .)*dose + 0.08*i + 0.04*t + rnormal()
qui wooldid y i t ttre, att cluster(i) contreat(dose) contreatcontrols(basic) ///
  makecfxplots lattice(all 3) cfxplotnose randinf(shuffle) reps(20) rseed(77) ///
  esprelength(1) espostlength(1)
* the att matrix by name: the ame matrix is voided on this fixture (every treated dose-slope term drops)
local q33nm cfxatt_cfxpost
local q33c = .
cap local q33c = colsof(e(`q33nm'))
cap confirm matrix e(ridist_`q33nm')
local q33pd = (_rc == 0)
* the rewiring must have filled the inference columns from the replications
local q33p = .
cap local q33p = e(`q33nm')[1, 4]
if "`q33nm'" == "" | `q33c' != 6 | `q33pd' != 1 | `q33p' >= . {
  dis as error "Q33 FAIL: randinf() + cfxplotnose must keep the 6-column cfx shape and permute it - matrix=[`q33nm'], colsof=`q33c', ridist posted=`q33pd', first cell p=`q33p'"
  global pf = $pf + 1
}
else dis as result "Q33 PASS: cfxplotnose no longer truncates under randinf() - `q33nm' has `q33c' columns, a randomization-inference p (`q33p') and its own ridist_"

* ================= Q33b-e: cfxplotnose under randinf() + ritstat.
* Under ritstat each plot cell is studentized by its own standard error, in the observed run
* and in every replication, so cfxplotnose would leave every cfx cell with its estimate alone
* (se, t, p and interval all missing) with nothing said. With randinf(), ritstat
* and makecfxplots, wooldid_validate drops cfxplotnose with a caution, and the
* cells are then computed and permuted exactly as under ritstat alone. The Q33 fixture cannot
* carry this: every treated dose-slope term drops on it, so its ame cells are blank (Q33f). This
* fixture has i = onset cohort and cluster(unit) (i rebuilt in every rerandomization), so the cell
* standard errors are live; one ritstat replication fails on it, at reps(40) ====
cap program drop mkcfxc
program define mkcfxc
  clear
  set type double
  set seed 20260914
  set sortseed 20260914
  qui set obs 4
  qui gen coh = _n
  qui gen ttre = cond(coh == 1, 5, cond(coh == 2, 7, cond(coh == 3, 9, .)))
  qui expand 30
  qui bysort coh: gen u = _n
  qui gen unit = coh*1000 + u
  sort unit
  qui gen alpha = rnormal()
  qui gen sig = 0.5*exp(0.4*rnormal())
  qui gen ud = 0.3*rnormal()
  qui expand 12
  qui bysort unit: gen t = _n
  qui bysort unit (t): gen e = sig*rnormal()/sqrt(1 - .36) if _n == 1
  qui bysort unit (t): replace e = .6*e[_n-1] + sig*rnormal() if _n > 1
  qui gen dose_it = exp(ud + 0.55*rnormal())
  qui gen post = (ttre < . & t >= ttre)
  qui gen y = 3 + alpha + 0.04*t + 0.45*dose_it*post + 0.15*dose_it + e
  drop u alpha sig ud e post
  sort unit t
  set type float
end
local q33opt att contreat(dose_it) contreatcontrols(basic) cluster(unit) lattice(all 3) esprelength(1) espostlength(1) makecfxplots randinf(shuffle) reps(40) ritstat rseed(77)
local q33caut "Caution: cfxplotnose was dropped; ritstat needs the plot cells' standard errors."
mkcfxc
qui log using ri3_q33b.txt, text replace name(p3)
cap noi wooldid y coh t ttre, `q33opt' cfxplotnose
local rc = _rc
qui log close p3
xrc Q33b 0 `rc'
local q33bn 0
if `rc' == 0 {
  local lg = fileread("ri3_q33b.txt")
  local bad 0
  local q33hascaut = strpos(`"`lg'"', "`q33caut'") > 0
  if !`q33hascaut' local ++bad
  local q33mats `e(wdid_cfxmats)'
  foreach nm of local q33mats {
    local ++q33bn
    tempname Q33B`q33bn'
    matrix `Q33B`q33bn'' = e(`nm')
    cap confirm matrix e(ridistse_`nm')
    if _rc != 0 local ++bad
    if colsof(`Q33B`q33bn'') != 6 local ++bad
    else {
      forval r = 1/`=rowsof(`Q33B`q33bn'')' {
        * the analytic cell se is there, and so is the randomization-inference p it studentized
        if `Q33B`q33bn''[`r', 2] >= . | `Q33B`q33bn''[`r', 2] <= 0 | `Q33B`q33bn''[`r', 4] >= . local ++bad
      }
    }
  }
  if `q33bn' == 0 local ++bad
  if `bad' {
    dis as error "Q33b FAIL: ritstat + cfxplotnose - caution printed=`q33hascaut', matrices=[`q33mats'], bad=`bad' (se, p or ridistse_ missing)"
    global pf = $pf + 1
  }
  else dis as result "Q33b PASS: ritstat + cfxplotnose drops cfxplotnose with the caution, and every cell of [`q33mats'] carries its se and a randomization-inference p"
}
* Q33c: the same run without cfxplotnose - no caution, and the cells bit-identical to Q33b's
mkcfxc
qui log using ri3_q33c.txt, text replace name(p3)
cap noi wooldid y coh t ttre, `q33opt'
local rc = _rc
qui log close p3
xrc Q33c 0 `rc'
if `rc' == 0 & `q33bn' > 0 {
  local lg = fileread("ri3_q33c.txt")
  local bad 0
  if strpos(`"`lg'"', "cfxplotnose was dropped") > 0 local ++bad
  local k 0
  tempname Q33C
  foreach nm in `e(wdid_cfxmats)' {
    local ++k
    if `k' > `q33bn' continue
    matrix `Q33C' = e(`nm')
    if mreldif(`Q33C', `Q33B`k'') != 0 local ++bad
  }
  if `k' != `q33bn' local ++bad
  if `bad' {
    dis as error "Q33c FAIL: ritstat alone does not reproduce the ritstat + cfxplotnose cells bit for bit, or printed the caution (bad=`bad')"
    global pf = $pf + 1
  }
  else dis as result "Q33c PASS: ritstat + cfxplotnose gives the ritstat-alone cells bit for bit"
}
* Q33d-e: the gate, on the option validator alone (no estimation): ritstat with makecfxplots
* drops cfxplotnose; without makecfxplots, or without ritstat, cfxplotnose is
* kept and nothing is said. The wrapper keeps the validator's returned locals out of this
* do-file's scope
cap program drop q33val
program define q33val
  wooldid_validate `0'
  c_local q33vnose `cfxplotnose'
end
local q33vopt att contreat(dose_it) contreatcontrols(basic) cluster(unit) lattice(all 3) esprelength(1) espostlength(1) randinf(shuffle) reps(40) cfxplotnose
local bad 0
local q33vrep
foreach q33v in "ritstat makecfxplots" "ritstat" "makecfxplots" {
  mkcfxc
  qui log using ri3_q33v.txt, text replace name(p3)
  cap noi q33val y coh t ttre, `q33vopt' `q33v'
  local rc = _rc
  qui log close p3
  local lg = fileread("ri3_q33v.txt")
  local cau = strpos(`"`lg'"', "`q33caut'") > 0
  local want = ("`q33v'" == "ritstat makecfxplots")
  if `rc' != 0 | `cau' != `want' | ("`q33vnose'" == "") != `want' local ++bad
  local q33vrep `q33vrep' [`q33v': rc=`rc' caution=`cau' cfxplotnose=`q33vnose']
}
if `bad' {
  dis as error "Q33d FAIL: the cfxplotnose drop is not gated on randinf() + ritstat + makecfxplots: `q33vrep'"
  global pf = $pf + 1
}
else dis as result "Q33d PASS: ritstat + makecfxplots drops cfxplotnose with the caution; without makecfxplots or without ritstat it is kept silently"
cap erase ri3_q33b.txt
cap erase ri3_q33c.txt
cap erase ri3_q33v.txt
* ---- Q33f: randinf() + ritstat + makecfxplots + cfxplotnose on the
* Q33 fixture. cfxplotnose is dropped, so the observed run and every replication compute the plot
* cells' standard errors, and margins then marks each ame lattice level omitted (every treated
* dose-slope term drops here: i = unit, one observation per cell). The run completes: the ame
* cells are blank under lattice_1-3, and the att cells carry their analytic se and a
* randomization-inference p with the se draws posted ----
clear
set obs 20
gen i = _n
gen ttre = cond(i <= 8, 5, cond(i <= 15, 7, .))
expand 10
bysort i: gen t = _n
set seed 4411
gen dose = runiform() + 0.5
gen y = 1.1*(t >= ttre & ttre < .)*dose + 0.08*i + 0.04*t + rnormal()
qui log using ri3_q33f.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) contreat(dose) contreatcontrols(basic) ///
  makecfxplots lattice(all 3) cfxplotnose randinf(shuffle) reps(20) ritstat rseed(77) ///
  esprelength(1) espostlength(1)
local rc = _rc
qui log close p3
xrc Q33f 0 `rc'
if `rc' == 0 {
  local bad 0
  local lg = fileread("ri3_q33f.txt")
  local q33fcaut = strpos(`"`lg'"', "`q33caut'") > 0
  if !`q33fcaut' local ++bad
  local q33fdone = e(ri_completed)
  if `q33fdone' != 20 local ++bad
  if "`e(wdid_cfxmats)'" != "cfxame_cfxpost cfxatt_cfxpost" local ++bad
  cap confirm matrix e(ridistse_cfxatt_cfxpost)
  if _rc != 0 local ++bad
  foreach nm in cfxame_cfxpost cfxatt_cfxpost {
    tempname Q33F
    cap matrix `Q33F' = e(`nm')
    if _rc != 0 {
      local ++bad
      continue
    }
    if rowsof(`Q33F') != 3 | colsof(`Q33F') != 6 | "`: rowfullnames `Q33F''" != "lattice_1 lattice_2 lattice_3" local ++bad
    else {
      forval r = 1/3 {
        if "`nm'" == "cfxame_cfxpost" {
          forval c = 1/6 {
            if `Q33F'[`r', `c'] < . local ++bad
          }
        }
        else if `Q33F'[`r', 1] >= . | `Q33F'[`r', 2] >= . | `Q33F'[`r', 2] <= 0 | `Q33F'[`r', 4] >= . local ++bad
      }
    }
  }
  if `bad' {
    dis as error "Q33f FAIL: ritstat + cfxplotnose on the all-slopes-dropped fixture - caution=`q33fcaut', completed=`q33fdone', matrices=[`e(wdid_cfxmats)'], bad=`bad' (ame rows must be blank, att rows carry se and a randomization-inference p)"
    global pf = $pf + 1
  }
  else dis as result "Q33f PASS: the all-slopes-dropped fixture completes under ritstat - blank ame cells, permuted att cells, `q33fdone' replications"
}
cap erase ri3_q33f.txt

* ================= Q34: aweights under randinf() - the recon identity on a weighted
* replication fit (no routine suite runs this pair).
* Placebo fixture + rseed(1342) so the observed statistic sits INSIDE the sampled
* distribution (measured: tails 26/5, p .387); with a planted effect it is the extreme
* draw and the p check only sees the floor ====
mkri3 8 4 0
qui gen double w = 0.5 + runiform()
set seed 134
cap noi wooldid y i t ttre [aw=w], att cluster(i) esprelength(2) espostlength(2) randinf(shuffle) reps(30) rseed(1342)
local rc = _rc
xrc Q34a 0 `rc'
if `rc' == 0 {
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 {
    dis as error "Q34b FAIL: " __bad " element(s) whose p/interval is not the convention applied to the posted draws under [aw=w]"
    global pf = $pf + 1
  }
  else dis as result "Q34b PASS: weighted randomization-inference p/intervals reconstruct bitwise"
  local q34m = e(ri_completed)
  if `q34m' != 30 {
    dis as error "Q34c FAIL: ri_completed=`q34m' (weighted replications failed)"
    global pf = $pf + 1
  }
  * the observed att is interior: its smaller tail among the 30 draws holds at least two
  mata: A_ = st_matrix("e(ridist_b)"); k_ = selectindex(st_matrixcolstripe("e(ridist_b)")[., 2] :== "main_att"); v_ = select(A_[., k_], A_[., k_] :< .); c_ = st_matrix("e(ri_comparator_b)")[1, k_]; st_numscalar("__q34tail", min((sum(v_ :<= c_ + wdp3_tol(c_)), sum(v_ :>= c_ - wdp3_tol(c_)))))
  if __q34tail < 2 {
    dis as error "Q34d FAIL: smaller tail = " __q34tail " of 30 - the observed statistic is the extreme draw, so the p identity only saw the floor; change the fixture or rseed"
    global pf = $pf + 1
  }
  else dis "Q34d info: smaller tail " __q34tail " of 30 (p=" e(ri_p_att) ")"
}

* ================= Q35: poisson under randinf() - the same identity on ppmlhdfe replications
* (att only; the fixture is interior as it stands: measured tails 24/8, p .581) ====
mkri3 8 4 3
qui gen ycount = round(exp(0.3*(t >= ttre & ttre < .) + 0.05*i))
set seed 135
cap noi wooldid ycount i t ttre, att cluster(i) poisson randinf(shuffle) reps(30) rseed(1350)
local rc = _rc
xrc Q35a 0 `rc'
if `rc' == 0 {
  mata: st_numscalar("__bad", wdp3_recon(0, 95))
  if __bad != 0 {
    dis as error "Q35b FAIL: " __bad " element(s) whose p/interval is not the convention applied to the posted draws under poisson"
    global pf = $pf + 1
  }
  else dis as result "Q35b PASS: poisson randomization-inference p/intervals reconstruct bitwise"
  if e(ri_completed) != 30 {
    dis as error "Q35c FAIL: ri_completed=" e(ri_completed) " (ppmlhdfe replications failed)"
    global pf = $pf + 1
  }
  mata: A_ = st_matrix("e(ridist_b)"); k_ = selectindex(st_matrixcolstripe("e(ridist_b)")[., 2] :== "main_att"); v_ = select(A_[., k_], A_[., k_] :< .); c_ = st_matrix("e(ri_comparator_b)")[1, k_]; st_numscalar("__q35tail", min((sum(v_ :<= c_ + wdp3_tol(c_)), sum(v_ :>= c_ - wdp3_tol(c_)))))
  if __q35tail < 2 {
    dis as error "Q35d FAIL: smaller tail = " __q35tail " of 30 - the observed statistic is the extreme draw, so the p identity only saw the floor; change the fixture or rseed"
    global pf = $pf + 1
  }
  else dis "Q35d info: smaller tail " __q35tail " of 30 (p=" e(ri_p_att) ")"
}

* ================= Q36: the hidden analytic twin e(ri_analytic_pwsgs) ===============
* The pairwise block snapshots e(pwsgs) BEFORE randomization inference rewrites its inference
* columns and posts the snapshot as the hidden matrix e(ri_analytic_pwsgs). The plain randinf()
* run computes the analytic standard errors (under fastnose none is computed and the twin is all
* missing by construction). With subgroups(), randinf() needs every level of i inside one
* cluster (cluster() is i or coarser) with one onset per cluster, and on every such
* subgroup fixture probed the analytic contrast covariance is degenerate, so the observed
* fit's degeneracy screen blanks columns 2-6 (the analytic SE, shown as se_ana, and the
* analytic t, p and interval computed from it) of each flagged row in e(pwsgs) before the
* snapshot is taken. That is what is asserted here, on dta_binary under cluster(i), where
* both rows are flagged: the twin carries the ANALYTIC column names while the displayed table
* carries the randomization-inference ones; the estimate is shared bit for bit; column 2 is
* missing in both; columns 3-6 are missing in the twin; column 3 (t_ana) is BLANK in the
* displayed table beside the blank SE; the displayed p is the live randomization-inference p;
* the equality test stands; and no caution prints.
use "`DATA'/dta_binary", clear
qui log using ri3_q36.txt, text replace name(q36)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20) rseed(4242)
local rc36 = _rc
qui log close q36
xrc Q36a 0 `rc36'
if `rc36' == 0 {
  local bad 0
  cap confirm matrix e(ri_analytic_pwsgs)
  if _rc != 0 {
    dis as error "Q36b FAIL: e(ri_analytic_pwsgs) is not posted under randinf() + subgroups()"
    global pf = $pf + 1
  }
  else {
    local lg36 = fileread("ri3_q36.txt")
    local cau36 = strpos(`"`lg36'"', "degenerate covariance for subgroup") > 0
    tempname PA36 PW36
    matrix `PA36' = e(ri_analytic_pwsgs)
    matrix `PW36' = e(pwsgs)
    local ca36 : colnames `PA36'
    local cw36 : colnames `PW36'
    local ra36 : rowfullnames `PA36'
    local rw36 : rowfullnames `PW36'
    dis "Q36 twin cols=[`ca36'] display cols=[`cw36'] rows=" rowsof(`PA36') " act=[`e(wdid_sgdegenact)'] flagged=" e(wdid_sgdegen) " caution=`cau36' allsgssame=" e(joint_att_allsgssame)
    if rowsof(`PA36') != rowsof(`PW36') | colsof(`PA36') != 6 | "`ra36'" != "`rw36'" local ++bad
    if "`e(wdid_sgdegenact)'" != "ri" | e(wdid_sgdegen) != rowsof(`PW36') | `cau36' local ++bad
    if e(joint_att_allsgssame) >= . local ++bad
    * the twin keeps the ANALYTIC header, the display carries the randomization-inference header
    if "`ca36'" != "estimate se t p lb95 ub95" local ++bad
    if "`cw36'" != "estimate se_ana t_ana p_ri lb95_ri ub95_ri" local ++bad
    forval r = 1/`=rowsof(`PA36')' {
      if `PA36'[`r',1] >= . | reldif(`PA36'[`r',1], `PW36'[`r',1]) > 0 local ++bad
      * the flagged row's analytic SE is blank in both tables
      if `PA36'[`r',2] < . | `PW36'[`r',2] < . local ++bad
      * the twin's analytic statistic, p-value and interval are blank beside the blank SE
      forval c = 3/6 {
        if `PA36'[`r',`c'] < . local ++bad
      }
      * no analytic t beside the blank SE, a live randomization-inference p
      if `PW36'[`r',3] < . | `PW36'[`r',4] >= . local ++bad
    }
    dis "Q36 rows=" rowsof(`PA36') " bad=`bad'"
    if `bad' {
      dis as error "Q36c FAIL: `bad' check(s) on the analytic pairwise twin under a flagged contrast"
      global pf = $pf + 1
    }
    else dis as result "Q36 PASS: the twin is the observed e(pwsgs) snapshot, the degenerate analytic SE and the t, p and interval beside it are blank in the twin, se_ana is blank in the display, silently, and the randomization inference stands"
  }
}
cap erase ri3_q36.txt

* ================= Q37: a risave()
* write that fails after the loop is a caution, not a refusal. Forced with a read-only target:
* rc 0, results intact, the caution names the file, e(ri_save_rc) carries the code, the
* previous file is untouched, and a bare wooldid replays ===============================
mkri3 8 4 3
cap erase ri3_q37.dta
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) risave(ri3_q37) rseed(37)
xrc Q37a 0 _rc
cap confirm file ri3_q37.dta
xrc Q37b 0 _rc
! chmod 444 ri3_q37.dta
rochk ri3_q37.dta
mkri3 8 4 3
qui log using ri3_q37.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) randinf(shuffle) reps(20) risave(ri3_q37, replace) rseed(38)
local rc = _rc
qui log close p3
xrc Q37c 0 `rc'
local q37src `e(ri_save_rc)'
local lg = fileread("ri3_q37.txt")
if strpos(`"`lg'"', "Caution: risave(ri3_q37) could not save the file") == 0 | "`q37src'" == "" | "`q37src'" == "0" {
  dis as error "Q37d FAIL: the failed write did not caution, or did not post e(ri_save_rc) (got `q37src')"
  global pf = $pf + 1
}
* Q37h the caution prints below the result tables (after the last table line), with the
* run's other end-of-run lines rather than above the deferred display
local q37pf = strrpos(`"`lg'"', "|")
local q37pc = strpos(`"`lg'"', "Caution: risave(ri3_q37) could not save the file")
if `q37pf' == 0 | `q37pc' < `q37pf' {
  dis as error "Q37h FAIL: the failed-write caution (at `q37pc') does not print below the result tables (last table line at `q37pf')"
  global pf = $pf + 1
}
if e(ri_completed) != 20 {
  dis as error "Q37e FAIL: the results are not intact after the failed write"
  global pf = $pf + 1
}
cap noi wooldid
xrc Q37f 0 _rc
preserve
usegate3 ri3_q37 Q37s
local q37seed `_dta[wooldid_seed]'
qui count if _rep > 0
local q37n = r(N)
restore
if `q37n' != 20 | "`q37seed'" != "37" {
  dis as error "Q37g FAIL: the read-only file was altered (rows=`q37n' seed=`q37seed'; want 20 and 37)"
  global pf = $pf + 1
}
! chmod 644 ri3_q37.dta
cap erase ri3_q37.dta
cap erase ri3_q37.txt

* ================= Q38: a pairwise subgroup contrast whose null
* draws are not centred at zero has its shift interval blanked by the kernel (row 10 of
* e(ri_pwsgs_kernel) = 1). Its e(pwsgs) row name must be appended to e(ri_offcentre),
* which wooldid_riwire posts for the e(b) columns alone (no footer line prints that macro any
* longer: the lines after the tables are held to the allowed ones). Fixture: subgroups at the cluster (state) level, a common effect of 1.5 and
* no ristrata(), so the shuffle re-randomizes which subgroups the treated states fall in and
* the contrast's null draws centre near the effect. Asserted both ways: every flagged row is
* listed (with a blank interval), and no unflagged row is listed ====
cap program drop mkstate3
program define mkstate3
  args eff nsg1
  clear
  set seed 4321
  set sortseed 4321
  qui set obs 10
  qui gen st = _n
  qui gen ttre = cond(_n <= 3, 5, cond(_n <= 5, 7, .))
  qui gen sg = (st <= `nsg1')
  qui gen sshock = rnormal()
  qui expand 4
  qui bysort st: gen cty = _n
  qui gen i = st*100 + cty
  qui gen a = rnormal()
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = a + 0.5*sshock + 0.1*t + rnormal() + `eff'*(t >= ttre & ttre < .)
  drop a sshock
  sort i t
end
mkstate3 1.5 4
qui log using ri3_q38.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(st) esprelength(1) espostlength(1) subgroups(sg) randinf(shuffle) reps(50) rseed(11)
local rc = _rc
qui log close p3
xrc Q38a 0 `rc'
if `rc' == 0 {
  tempname K38 PW38
  matrix `K38' = e(ri_pwsgs_kernel)
  matrix `PW38' = e(pwsgs)
  local cn38 : colfullnames `K38'
  local off38 `e(ri_offcentre)'
  ri3out , log(ri3_q38.txt) label(Q38c)
  local nflag 0
  local bad 0
  forval c = 1/`=colsof(`K38')' {
    local nm : word `c' of `cn38'
    local listed : list nm in off38
    if `K38'[10, `c'] == 1 {
      local ++nflag
      if !`listed' local ++bad
      if `PW38'[`c', 5] < . | `PW38'[`c', 6] < . local ++bad
    }
    else if `listed' local ++bad
  }
  dis "Q38 flagged contrast rows=`nflag' of " colsof(`K38') "; e(ri_offcentre)=[`off38']"
  if `nflag' == 0 {
    dis as error "Q38b FAIL (VACUOUS): no pairwise contrast is flagged off-centre on this fixture, so nothing was asserted - change the fixture"
    global pf = $pf + 1
  }
  else if `bad' {
    dis as error "Q38b FAIL: `bad' check(s) - a flagged contrast row is missing from e(ri_offcentre), keeps an interval, or an unflagged row is listed"
    global pf = $pf + 1
  }
  else dis as result "Q38b PASS: every off-centre pairwise contrast row is listed in e(ri_offcentre)"
}
cap erase ri3_q38.txt

* ================= Q39 (save first and caution last): risave() writes
* its file before the deferred display and plots, so a plot that fails after the replication loop
* does not lose it, while the saver's lines still print below the result tables. A first run
* writes the draws file and the event-study .gph (Q39a: rc 0, and the success line prints below
* the result tables). The draws file is then erased and the .gph made read-only, so the rerun
* under replace fails r(608) at the plot save (Q39b). The draws file must exist regardless,
* holding the rerun's replications and seed (Q39c) ====
foreach f in ri3_q39.dta ri3_q39p_ES_att.gph ri3_q39p_ES.dta ri3_q39.txt {
  cap erase "`f'"
}
mkri3 8 4 3
qui log using ri3_q39.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(39) risave(ri3_q39) makeplots saveplots(ri3_q39p)
local rc = _rc
qui log close p3
local lg = fileread("ri3_q39.txt")
local q39pf = strrpos(`"`lg'"', "|")
local q39ps = strpos(`"`lg'"', "risave(): the randomization-inference draws were written to ri3_q39.dta")
if `rc' != 0 | `q39pf' == 0 | `q39ps' < `q39pf' {
  dis as error "Q39a FAIL: the seed run (rc `rc') did not print the risave() success line (at `q39ps') below the result tables (last table line at `q39pf')"
  global pf = $pf + 1
}
cap erase ri3_q39.dta
! chmod 444 ri3_q39p_ES_att.gph
rochk ri3_q39p_ES_att.gph
mkri3 8 4 3
cap qui wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(40) risave(ri3_q39, replace) makeplots saveplots(ri3_q39p, replace)
xrc Q39b 608 _rc
cap confirm file ri3_q39.dta
if _rc {
  dis as error "Q39c FAIL: the plot failure lost the risave() file"
  global pf = $pf + 1
}
else {
  preserve
  use ri3_q39, clear
  qui count if _rep > 0
  local q39n = r(N)
  local q39seed `_dta[wooldid_seed]'
  restore
  if `q39n' != 20 | "`q39seed'" != "40" {
    dis as error "Q39c FAIL: the risave() file is not the rerun's (rows=`q39n' seed=`q39seed'; want 20 and 40)"
    global pf = $pf + 1
  }
}
! chmod 644 ri3_q39p_ES_att.gph
foreach f in ri3_q39.dta ri3_q39p_ES_att.gph ri3_q39p_ES.dta ri3_q39.txt {
  cap erase "`f'"
}

* Q39d: risave() with replace onto a file that does not exist: wooldid's own line
* "risave(): the randomization-inference draws were written to <file>.dta." prints exactly
* once, and no output line holds "saved" or "not found" (Stata's own "(file ... not found)"
* and "file ... saved" from the save inside wooldid no longer print). Command echoes (". "
* lines and their "> " continuations) are not output and are skipped
cap mata: mata drop ri3_svscan()
mata:
void ri3_svscan(string scalar f, string scalar own)
{
  string colvector L
  real scalar i, j, n1, ns
  L = cat(f)
  L = subinstr(L, char(13), "")
  n1 = 0; ns = 0
  for (i = 1; i <= rows(L); i++) {
    if (regexm(L[i], "^ *([0-9]+)?\. ")) {
      for (j = i + 1; j <= rows(L); j++) {
        if (substr(L[j], 1, 2) != "> ") break
      }
      i = j - 1
      continue
    }
    if (strtrim(L[i]) == own) n1++
    if (strpos(L[i], "saved") > 0 | strpos(L[i], "not found") > 0) ns++
  }
  st_local("q39d_n1", strofreal(n1)); st_local("q39d_ns", strofreal(ns))
}
end
cap erase ri3_q39d.dta
mkri3 8 4 3
qui log using ri3_q39d.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(39) risave(ri3_q39d, replace)
local rc = _rc
qui log close p3
xrc Q39d 0 `rc'
cap confirm file ri3_q39d.dta
local q39dex = (_rc == 0)
mata: ri3_svscan("ri3_q39d.txt", "risave(): the randomization-inference draws were written to ri3_q39d.dta.")
if `q39d_n1' != 1 | `q39d_ns' != 0 | !`q39dex' {
  dis as error "Q39d FAIL: risave() success line printed `q39d_n1' time(s) (want 1), `q39d_ns' output line(s) hold saved/not found (want 0), file written `q39dex'"
  global pf = $pf + 1
}
else dis as result "Q39d PASS: the risave() line prints once and Stata's save lines do not"
foreach f in ri3_q39d.dta ri3_q39d.txt {
  cap erase "`f'"
}

* ================= Q40: under randinf() the across-subgroup
* equality lines carry the randomization-inference label, in the
* exact text, on the run and on its replay, and the analytic label does not print, and the lines after the tables are only the
* allowed ones (here the failed-rerandomization caution); the ame
* twins carry the same label; an analytic run keeps its own label. Q38's fixture, the shape
* where the equality p-value and the pairwise p-value of the same two subgroups disagree. Each
* log is read with its line breaks collapsed, since a footer line can wrap at linesize. A draw
* that puts every treated state in one subgroup fails whole; the run takes 30 replications ====
local q40eq "Randomization inference p-value for joint test that all SGs have the same"
mkstate3 1.5 4
qui log using ri3_q40.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(st) esprelength(1) espostlength(1) subgroups(sg) randinf(shuffle) reps(30) rseed(39)
local rc = _rc
qui log close p3
xrc Q40a 0 `rc'
if `rc' == 0 {
  local q40pre = (e(joint_pre_att_allsgssame) < .)
  local q40post = (e(joint_att_allsgssame) < .)
  if e(ri_failed) >= . | e(ri_failed) == 0 {
    dis as error "Q40e FAIL (VACUOUS): no rerandomization failed on this fixture (e(ri_failed) = " e(ri_failed) "), so the caution line was not checked - change the fixture"
    global pf = $pf + 1
  }
  ri3out , log(ri3_q40.txt) label(Q40e)
  qui log using ri3_q40r.txt, text replace name(p3)
  cap noi wooldid
  local rcr = _rc
  qui log close p3
  xrc Q40a2 0 `rcr'
  ri3out , log(ri3_q40r.txt) label(Q40f)
  if !`q40pre' | !`q40post' {
    dis as error "Q40b FAIL (VACUOUS): an equality test is not posted on this fixture (post `q40post', pre `q40pre'), so its label was not checked - change the fixture"
    global pf = $pf + 1
  }
  foreach f in q40 q40r {
    local lg = fileread("ri3_`f'.txt")
    local lg = subinstr(`"`lg'"', char(13), "", .)
    local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
    local lg = subinstr(`"`lg'"', char(10), " ", .)
    local bad 0
    if strpos(`"`lg'"', "`q40eq' att: ") == 0 local ++bad
    if strpos(`"`lg'"', "`q40eq' pre-treatment att: ") == 0 local ++bad
    * the analytic label is the RI label without its first words: strip the RI label first
    local lgx = subinstr(`"`lg'"', "Randomization inference p-value for joint test", "", .)
    if strpos(`"`lgx'"', "p-value for joint test that all SGs have the same") > 0 local ++bad
    if `bad' {
      dis as error "Q40b FAIL (`f'): `bad' check(s) - an equality line does not carry the randomization-inference label, or the analytic label prints"
      global pf = $pf + 1
    }
    else dis as result "Q40b PASS (`f'): the equality lines carry the randomization-inference label"
  }
}
cap erase ri3_q40.txt
cap erase ri3_q40r.txt

* Q40c: the analytic run on the same data keeps the plain label
mkstate3 1.5 4
qui log using ri3_q40a.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(st) esprelength(1) espostlength(1) subgroups(sg)
local rc = _rc
qui log close p3
xrc Q40c 0 `rc'
if `rc' == 0 {
  local lg = fileread("ri3_q40a.txt")
  if e(joint_att_allsgssame) >= . {
    dis as error "Q40c FAIL (VACUOUS): the analytic equality test is not posted on this fixture"
    global pf = $pf + 1
  }
  else if strpos(`"`lg'"', "p-value for joint test that all SGs have the same att: ") == 0 | strpos(`"`lg'"', "Randomization inference p-value for joint test") > 0 {
    dis as error "Q40c FAIL: the analytic run does not keep its own equality label"
    global pf = $pf + 1
  }
}
cap erase ri3_q40a.txt

* Q40d: the ame twins under a continuous treatment. The dose varies across the five units of
* each i-by-period cell, so the ame is estimable within the cell and its equality tests are
* posted
clear
qui set obs 12
qui gen i = _n
qui gen ttre = cond(i <= 4, 5, cond(i <= 8, 7, .))
qui gen sg = mod(i, 2)
qui expand 5
qui bysort i: gen u = _n
qui expand 10
qui bysort i u: gen t = _n
set seed 4411
set sortseed 4411
qui gen dose = runiform() + 0.5
qui gen y = 1.1*(t >= ttre & ttre < .)*dose + 0.08*i + 0.04*t + rnormal()
qui log using ri3_q40c.txt, text replace name(p3)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1) contreat(dose) contreatcontrols(basic) subgroups(sg) randinf(shuffle) reps(20) rseed(39)
local rc = _rc
qui log close p3
xrc Q40d 0 `rc'
if `rc' == 0 {
  local lg = fileread("ri3_q40c.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  local lg = subinstr(`"`lg'"', char(10), " ", .)
  local bad 0
  if e(joint_ame_allsgssame) >= . | e(joint_pre_ame_allsgssame) >= . local ++bad
  if strpos(`"`lg'"', "`q40eq' ame: ") == 0 local ++bad
  if strpos(`"`lg'"', "`q40eq' pre-treatment ame: ") == 0 local ++bad
  local lgx = subinstr(`"`lg'"', "Randomization inference p-value for joint test", "", .)
  if strpos(`"`lgx'"', "p-value for joint test that all SGs have the same") > 0 local ++bad
  dis "Q40d ame posted: post=" e(joint_ame_allsgssame) " pre=" e(joint_pre_ame_allsgssame)
  if `bad' {
    dis as error "Q40d FAIL: `bad' check(s) - an ame equality test is not posted, or its line does not carry the randomization-inference label, or the analytic label prints"
    global pf = $pf + 1
  }
  else dis as result "Q40d PASS: the ame equality lines carry the randomization-inference label"
}
cap erase ri3_q40c.txt

* ================= Q41: the lattice refusal's reach on the onset-cohort fixture (mkcfxc: i =
* onset cohort, cluster(unit), a dose that varies by unit and period). With a cluster() finer
* than i every rerandomization rebuilds i, so byCohort and byCohortByTime
* re-bin with the assignment and are refused (Q41a). At cluster(i) nothing is rebuilt and
* byCohort runs with its plot cells permuted (Q41b). A cfxlattice() variable sets the plot bins
* and is data, so it exempts even a baseTreated lattice (Q41c). The refusal is about the plots:
* the same baseTreated lattice without makecfxplots runs (Q41d). byTime and all bin on what the
* replications leave fixed, so they run and are permuted under the rebuilt i (Q41e)
cap program drop q41cells
program define q41cells
  * counts the cfx matrices that came back permuted: draws posted and some cell p filled
  local n 0
  foreach nm in `e(wdid_cfxmats)' {
    cap confirm matrix e(ridist_`nm')
    if _rc continue
    tempname C
    matrix `C' = e(`nm')
    local hit 0
    forval r = 1/`=rowsof(`C')' {
      if `C'[`r', 4] < . local hit 1
    }
    local n = `n' + `hit'
  }
  c_local q41perm `n'
end
local q41base y coh t ttre, att contreat(dose_it) contreatcontrols(basic) esprelength(1) espostlength(1) makecfxplots randinf(shuffle) reps(20) rseed(41)
local q41bad 0
foreach q41lat in "byCohort 2" "byCohortByTime 2" {
  mkcfxc
  ereturn clear
  qui log using ri3_q41.txt, text replace name(p3)
  cap noi wooldid `q41base' cluster(unit) lattice(`q41lat')
  local rc = _rc
  qui log close p3
  local lg = fileread("ri3_q41.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  local lg = subinstr(`"`lg'"', char(10), " ", .)
  local q9need = subinstr("`q9err'", "@LT", word("`q41lat'", 1), 1)
  if `rc' != 198 | strpos(`"`lg'"', "`q9need'") == 0 | "`e(ri_reps)'" != "" {
    local ++q41bad
    dis as error "Q41a lattice(`q41lat') under cluster(unit): rc=`rc' (expected 198 with the refusal text)"
  }
}
cap erase ri3_q41.txt
if `q41bad' {
  dis as error "Q41a FAIL: `q41bad' byCohort-type leg(s) under a rebuilt i were not refused"
  global pf = $pf + 1
}
else dis as result "Q41a PASS: byCohort and byCohortByTime refuse with a cluster() finer than i"
mkcfxc
cap noi wooldid `q41base' cluster(coh) lattice(byCohort 2)
local rc = _rc
xrc Q41b 0 `rc'
if `rc' == 0 {
  q41cells
  if `q41perm' == 0 | "`e(wdid_cfxmats)'" == "" {
    dis as error "Q41b FAIL: lattice(byCohort 2) at cluster(i) ran but no cfx matrix was permuted (`q41perm')"
    global pf = $pf + 1
  }
  else dis as result "Q41b PASS: lattice(byCohort 2) at cluster(i) runs and permutes `q41perm' cfx matrix(es)"
}
mkcfxc
qui gen byte cfxb = dose_it > 1
cap noi wooldid `q41base' cluster(unit) lattice(baseTreated 2) cfxlattice(cfxb)
local rc = _rc
xrc Q41c 0 `rc'
if `rc' == 0 {
  q41cells
  if `q41perm' == 0 | "`e(wdid_cfxmats)'" == "" {
    dis as error "Q41c FAIL: baseTreated with cfxlattice() ran but no cfx matrix was permuted (`q41perm')"
    global pf = $pf + 1
  }
  else dis as result "Q41c PASS: cfxlattice() exempts lattice(baseTreated 2); `q41perm' cfx matrix(es) permuted"
}
mkcfxc
local q41nomcfx = subinstr(`"`q41base'"', " makecfxplots", "", 1)
qui log using ri3_q41.txt, text replace name(p3)
cap noi wooldid `q41nomcfx' cluster(unit) lattice(baseTreated 2)
local rc = _rc
qui log close p3
local lg = fileread("ri3_q41.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local lg = subinstr(`"`lg'"', char(10), " ", .)
if `rc' != 0 | strpos(`"`lg'"', "makecfxplots are not compatible with some of the lattice types") > 0 | "`e(ri_reps)'" == "" {
  dis as error "Q41d FAIL: lattice(baseTreated 2) under randinf() without makecfxplots: rc=`rc' (expected 0, no refusal text, a randomization-inference run)"
  global pf = $pf + 1
}
else dis as result "Q41d PASS: lattice(baseTreated 2) under randinf() without makecfxplots runs"
cap erase ri3_q41.txt
local q41bad 0
foreach q41lat in "byTime 2" "all 2" {
  mkcfxc
  cap noi wooldid `q41base' cluster(unit) lattice(`q41lat')
  local rc = _rc
  local q41perm 0
  if `rc' == 0 q41cells
  if `rc' != 0 | `q41perm' == 0 {
    local ++q41bad
    dis as error "Q41e lattice(`q41lat') under cluster(unit): rc=`rc', permuted cfx matrices=`q41perm'"
  }
}
if `q41bad' {
  dis as error "Q41e FAIL: `q41bad' assignment-invariant lattice leg(s) under a rebuilt i did not run with permuted plot cells"
  global pf = $pf + 1
}
else dis as result "Q41e PASS: byTime and all run with a cluster() finer than i and their plot cells are permuted"

* ================= Q42: a pairwise contrast row whose level the observed run withheld is not
* counted as a bug. Every treated dose-slope term drops (i = unit, one row per cohort-period
* cell), so the ame block is voided; on the plain run and under ritstat each subgroup table
* also withholds its pre-treatment ame row (e(wdid_sgnoprerow) "ame"), so the pre_ame contrast
* row has no column to map. The void caution prints, the bug caution does not, and both ame
* contrast rows of e(pwsgs) stay blank while the att rows carry randomization-inference p-values ====
cap program drop mkvoid3
program define mkvoid3
  clear
  set seed 4242
  qui set obs 60
  qui gen unit = _n
  qui gen cl = ceil(unit/6)
  qui gen sg = mod(cl, 2) + 1
  qui gen ttre = cond(cl <= 2, 4, cond(cl <= 5, 6, .))
  qui gen double ue = rnormal()
  qui expand 7
  qui bysort unit: gen t = _n
  qui gen double dose = 1 + runiform()
  qui gen double y = ue + 0.2*t + cond(t >= ttre & ttre < ., 0.8*dose, 0) + rnormal()
  qui gen ii = unit
end
local q42void "Caution: every treated cohort-period dose-slope term for the continuous treatment variable dose was dropped."
local q42bug "pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in wooldid"
foreach q42m in plain ritstat {
  local q42l = cond("`q42m'" == "plain", "Q42a", "Q42b")
  mkvoid3
  qui log using ri3_q42.txt, text replace name(p3)
  cap noi wooldid y ii t ttre, att cluster(cl) esprelength(2) espostlength(1) contreat(dose) contreatcontrols(basic) subgroups(sg) randinf(shuffle) reps(15) rseed(11) `=cond("`q42m'" == "ritstat", "ritstat", "")'
  local rc = _rc
  qui log close p3
  local lg = fileread("ri3_q42.txt")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  cap erase ri3_q42.txt
  xrc `q42l' 0 `rc'
  if `rc' == 0 {
    local bad 0
    local q42v = strpos(`"`lg'"', "`q42void'") > 0
    local q42b = strpos(`"`lg'"', "`q42bug'") > 0
    if !`q42v' | `q42b' local ++bad
    local q42row `e(wdid_sgnoprerow)'
    if !`: list posof "ame" in q42row' {
      dis as error "`q42l' FAIL (VACUOUS): no subgroup table withheld its pre-treatment ame row (e(wdid_sgnoprerow)=[`q42row']), so no contrast level was missing - change the fixture"
      global pf = $pf + 1
    }
    tempname P42
    matrix `P42' = e(pwsgs)
    local q42rn : rowfullnames `P42'
    local q42seen 0
    forval r = 1/`=rowsof(`P42')' {
      local rn : word `r' of `q42rn'
      gettoken eq : rn, parse(":")
      if inlist("`eq'", "ame", "pre_ame") {
        local ++q42seen
        forval c = 1/6 {
          if `P42'[`r', `c'] < . local ++bad
        }
      }
      else if `P42'[`r', 4] >= . local ++bad
    }
    if `q42seen' != 2 local ++bad
    dis "`q42l' void caution=`q42v' bug caution=`q42b' ame rows=`q42seen' sgnoprerow=[`q42row']"
    if `bad' {
      dis as error "`q42l' FAIL (`q42m'): `bad' check(s) - the void caution is missing, the bug caution prints, an ame contrast row of e(pwsgs) is not blank, or an att row lost its randomization-inference p"
      global pf = $pf + 1
    }
    else dis as result "`q42l' PASS (`q42m'): the withheld pre_ame contrast row is not counted as a bug; the void caution is the only explanation"
  }
}

* ================= Q43: column names and the printed header and footer with subgroups,
* iteffects and a level whose text carries a "p" (92.5 -> 92p5), with and without ritstat.
* chk3tab holds the main, subgroup and pairwise tables to se_ana, t_ana (t_ri under ritstat),
* p_ri, lb92p5_ri, ub92p5_ri and the hidden twins e(ri_analytic_*) to the plain names;
* e(iteffects) keeps the plain names too; ri3out reads the live run and its replay ====
foreach q43m in plain ritstat {
  mkri3 8 4 3
  qui log using ri3_q43.txt, text replace name(p3)
  cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) iteffects level(92.5) randinf(shuffle) reps(30) rseed(43) `=cond("`q43m'" == "ritstat", "ritstat", "")'
  local rc = _rc
  qui log close p3
  xrc "Q43a `q43m'" 0 `rc'
  if `rc' == 0 {
    cap confirm matrix e(pwsgs)
    if _rc != 0 | "`e(ri_stat)'" != cond("`q43m'" == "ritstat", "t", "b") {
      dis as error "Q43b FAIL (VACUOUS) `q43m': no pairwise table, or e(ri_stat) = [`e(ri_stat)']"
      global pf = $pf + 1
    }
    chk3tab , label("Q43c `q43m'") `=cond("`q43m'" == "ritstat", "ts", "")'
    local cn : colnames e(iteffects)
    local cn9
    forval cc = 1/9 {
      local cn9 `cn9' `: word `cc' of `cn''
    }
    if "`cn9'" != "i onset caltime relyr estimate se p lb92p5 ub92p5" {
      dis as error "Q43d FAIL `q43m': e(iteffects) column names [`cn']"
      global pf = $pf + 1
    }
    ri3out , log(ri3_q43.txt) label("Q43e `q43m'")
    qui log using ri3_q43.txt, text replace name(p3)
    cap noi wooldid
    local rcr = _rc
    qui log close p3
    xrc "Q43f `q43m'" 0 `rcr'
    ri3out , log(ri3_q43.txt) label("Q43g `q43m'")
  }
}
cap erase ri3_q43.txt
foreach f in ri3_q2.txt ri3_q6.txt ri3_q8.txt {
  cap erase `f'
}

if $pf == 0 dis as result "RANDINF3_ALL_PASS"
else dis as error "RANDINF3_FAILS=$pf"

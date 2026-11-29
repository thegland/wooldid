* Targeted suite for the randomization-inference tie rule (wooldid_tietol): a draw within
* 1e-12*|s| of the value s it is ranked against counts as equal to it, at every rank site.
* T1-T3 call the Mata kernels on hand-built draws: wooldid_ritail (m0, m1, ma and the p of
* every convention), wooldid_rimemb (membership under an enumeration) and wooldid_riqf (a
* statistic just inside and one outside the tolerance below W_obs). The width is written here
* as the literal 1e-12, never read from the ado, so a change to the constant moves the counts.
* D1-D2 run data: on a plain randinf() run the comparator is the analytic estimate and the
* replications are fast fits, so a sampled redraw of the observed assignment lands a few ulps
* off it; with the rule the p-values equal those of the same run with fastnose, whose
* comparator is a fast fit too.
* An enumeration has no data leg: its observed row is filled from the
* comparator and its shares are plain whatever membership says, so on a design where no other
* assignment reproduces the observed statistic riexact gives the same p-values with and
* without fastnose under any tie rule; T2 covers membership.
* Run from test/:  "<stata>" -e do test_rities.do   -> expect RITIES_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
do "../wooldidinstall/wooldid.ado"
global pf 0

cap program drop tfail
program define tfail
  dis as error `0'
  global pf = $pf + 1
end

* ================= T1: wooldid_ritail on hand-built draws ==========
* s = 0.75, whose ulp is u = 2^(-53) on both sides. 1e-12*s is 6755.4 u, so no double sits on
* the boundary: the draws at the tolerance are s +/- 6755 u (the last doubles inside it) and
* s +/- 6756 u (the first outside); s + 1e-12*s rounds to s + 6755 u, so the kernels' s + tol
* and |d - s| <= tol agree on both. Further draws at s*(1 +/- 0.5e-12) (inside) and
* s*(1 +/- 2e-12) (outside), s itself, and separated ones. Sampled (exact = 0, memb = 0)
mata:
void t1_run(real rowvector v, real scalar s, real scalar absp, string scalar pfx)
{
  real rowvector o
  o = wooldid_ritail(v', s, 0, 0, .025, invnormal(.975), absp)
  st_numscalar(pfx + "p", o[3])
  st_numscalar(pfx + "plo", o[14])
  st_numscalar(pfx + "phi", o[15])
  st_numscalar(pfx + "n", o[1])
}
s = 0.75
u = 2^(-53)
k = floor(1e-12*s/u)
// the boundary pair sits on either side of the width 1e-12*s (precondition, in this file's own arithmetic)
st_numscalar("t1_pre", (k == 6755) & ((s + k*u) - s <= 1e-12*s) & ((s + (k + 1)*u) - s > 1e-12*s) & (s - (s - k*u) <= 1e-12*s) & (s - (s - (k + 1)*u) > 1e-12*s))
t1v = (-1, s*(1 - 2e-12), s - (k + 1)*u, s - k*u, s*(1 - 0.5e-12), s, s*(1 + 0.5e-12), s + k*u, s + (k + 1)*u, s*(1 + 2e-12), 2, 3, 4)
t1_run(t1v, s, 0, "t1a_")
t1_run(t1v, s, 3, "t1l_")
t1_run(t1v, s, 4, "t1r_")
// negative s: the same draws mirrored around -s, where the tolerance is |s|-relative
t1_run(-t1v, -s, 0, "t1b_")
// the absolute convention: |draw| inside, at and outside the tolerance below |s|
t1x = (-s*(1 - 0.5e-12), -(s - k*u), -(s - (k + 1)*u), s*(1 - 2e-12), 0.01, 0.02, 0.05, 2)
t1_run(t1x, s, 1, "t1c_")
end
if t1_pre != 1 tfail "T1 FAIL: precondition (the draws s +/- 6755 u and s +/- 6756 u do not straddle 1e-12*s)"
* t1v: m0 = #(v <= s + tol) = 8 (through s + 6755 u); m1 = #(v >= s - tol) = 10 (from s - 6755 u); n = 13
if t1a_n != 13 | reldif(t1a_plo, 9/14) > 1e-15 | reldif(t1a_phi, 11/14) > 1e-15 | reldif(t1a_p, 1) > 1e-15 {
  tfail "T1a FAIL: equal-tailed n=`=t1a_n' P_lo=`=t1a_plo' (want 9/14) P_hi=`=t1a_phi' (want 11/14) p=`=t1a_p' (want 1)"
}
if reldif(t1l_p, 9/14) > 1e-15 tfail "T1l FAIL: riside(left) p=`=t1l_p' (want 9/14)"
if reldif(t1r_p, 11/14) > 1e-15 tfail "T1r FAIL: riside(right) p=`=t1r_p' (want 11/14)"
* mirrored, s = -0.75: m0 = 10, m1 = 8
if t1b_n != 13 | reldif(t1b_plo, 11/14) > 1e-15 | reldif(t1b_phi, 9/14) > 1e-15 | reldif(t1b_p, 1) > 1e-15 {
  tfail "T1b FAIL: negative s P_lo=`=t1b_plo' (want 11/14) P_hi=`=t1b_phi' (want 9/14) p=`=t1b_p' (want 1)"
}
* t1x: ma = #(|v| >= |s| - tol) = 3 (|s|(1 - 0.5e-12), |s| - 6755 u and 2); add-one p = 4/9
if t1c_n != 8 | reldif(t1c_p, 4/9) > 1e-15 tfail "T1c FAIL: riabs p=`=t1c_p' (want 4/9)"
if $pf == 0 dis as result "T1 PASS: ritail counts a draw within 1e-12*|s| as a tie in both tails and under |s| (m0 8, m1 10, mirrored 10 and 8, ma 3)"

local pf0 = $pf
* ================= T2: wooldid_rimemb and the exact share ==========
* an enumeration of M = 6 whose observed row (row 4) sits off the comparator c = 0.75 by
* 0.5e-12*c, or by 6755 u (the last double inside the tolerance): a member under the rule, so
* the share is plain (no add-one) and the observed row is counted once; 6756 u or 2e-12*c off,
* it is not a member
mata:
c = 0.75
u = 2^(-53)
t2A = (-1 \ 0.1 \ 0.2 \ c*(1 + 0.5e-12) \ 0.9 \ 1.2)
t2B = t2A
t2B[4] = c + 6755*u
st_numscalar("t2_memb", wooldid_rimemb(t2A, c, 6, 4))
st_numscalar("t2_at", wooldid_rimemb(t2B, c, 6, 4))
t2B[4] = c + 6756*u
st_numscalar("t2_out", wooldid_rimemb(t2B, c, 6, 4))
t2B[4] = c*(1 + 2e-12)
st_numscalar("t2_far", wooldid_rimemb(t2B, c, 6, 4))
st_numscalar("t2_wide", wooldid_rimemb((t2A, t2A), c, 6, 4))
o = wooldid_ritail(t2A, c, 0, wooldid_rimemb(t2A, c, 6, 4), .025, invnormal(.975), 0)
st_numscalar("t2_plo", o[14])
st_numscalar("t2_phi", o[15])
end
if t2_memb != 1 tfail "T2a FAIL: an observed row 0.5e-12*c off the comparator is not a member"
if t2_at != 1 tfail "T2b FAIL: an observed row 6755 u off the comparator (inside 1e-12*c) is not a member"
if t2_out != 0 | t2_far != 0 tfail "T2c FAIL: an observed row 6756 u (`=t2_out') or 2e-12*c (`=t2_far') off the comparator is a member"
if t2_wide != 0 tfail "T2d FAIL: a comparator narrower than the accumulator is a member"
if reldif(t2_plo, 4/6) > 1e-15 | reldif(t2_phi, 3/6) > 1e-15 tfail "T2e FAIL: exact shares P_lo=`=t2_plo' (want 4/6) P_hi=`=t2_phi' (want 3/6)"
if $pf == `pf0' dis as result "T2 PASS: membership and the plain share follow the tie rule"

* ================= T3: the quadratic-form kernel ==========
* 20 rows: 18 fixed draws, then the comparator scaled by (1 - 0.25e-12) (its W lands about
* 0.5e-12 below the observed one, inside the tolerance) and by (1 - 1.5e-12) (W about 3e-12
* below, outside it). Sampled (M = .)
mata:
r = (1::18)
t3A = (sin(1.7*r) :* 1.3, cos(2.3*r) :* 0.9)
t3c = (0.7, -0.4)
t3A = t3A \ t3c*(1 - 0.25e-12) \ t3c*(1 - 1.5e-12)
st_matrix("T3A", t3A)
st_matrixcolstripe("T3A", (J(2, 1, ""), ("a" \ "b")))
st_matrix("T3C", t3c)
st_matrixcolstripe("T3C", (J(2, 1, ""), ("a" \ "b")))
st_matrix("T3I", I(2))
// predicted counts for the 18 fixed rows, which sit far from the observed statistics
real scalar t3_clear(real colvector W, real scalar Wo)
{
  real colvector d
  d = abs(W[1..18] :- Wo) :/ abs(Wo)
  return(min(d) > 1e-6)
}
end
* T3: riqf, identity constraint
mata: wooldid_riqf("T3A", "T3C", "1 2", "T3I", ., 0, "t3p", "t3n", "t3w", "T3W")
mata: W = st_matrix("T3W"); Wo = strtoreal(st_local("t3w")); st_numscalar("t3_clear", t3_clear(W, Wo)); st_numscalar("t3_near", (W[19] < Wo) & (W[19] >= Wo - 1e-12*abs(Wo))); st_numscalar("t3_farok", W[20] < Wo - 1e-12*abs(Wo)); st_numscalar("t3_pwant", (1 + sum(W[1..18] :>= Wo) + 1)/(20 + 1)); st_numscalar("t3_pgot", strtoreal(st_local("t3p")))
if t3_clear != 1 | t3_near != 1 | t3_farok != 1 tfail "T3 FAIL: precondition (clear=`=t3_clear' near-below-within=`=t3_near' far-outside=`=t3_farok')"
else if reldif(t3_pgot, t3_pwant) > 1e-15 tfail "T3 FAIL: riqf p=`=t3_pgot' (want `=t3_pwant': the near row counts, the far row does not)"
else dis as result "T3 PASS: riqf counts a W_r within 1e-12*W_obs below it and not one 3e-12 below"
* ================= D: data. snapshot every randomization inference p of a run, by name ==========
mata:
void ts_snap(string scalar key)
{
  pointer() scalar pv, pn
  real rowvector v
  string rowvector nm
  real matrix M
  string matrix rs, cs
  string colvector sl
  real scalar k, i, j
  v = J(1, 0, .)
  nm = J(1, 0, "")
  for (k = 1; k <= 3; k++) {
    sl = ("e(ri_p)", "e(ri_p_lo)", "e(ri_p_hi)")[k]
    M = st_matrix(sl)
    cs = st_matrixcolstripe(sl)
    v = v, M[1, .]
    nm = nm, (("p", "lo", "hi")[k] :+ "|" :+ cs[., 1]' :+ ":" :+ cs[., 2]')
  }
  M = st_matrix("e(pwsgs)")
  if (rows(M)) {
    rs = st_matrixrowstripe("e(pwsgs)")
    v = v, M[., 4]'
    nm = nm, ("pw|" :+ rs[., 1]' :+ ":" :+ rs[., 2]')
  }
  sl = st_dir("e()", "numscalar", "joint_*")
  for (k = 1; k <= rows(sl); k++) {
    v = v, st_numscalar("e(" + sl[k] + ")")
    nm = nm, ("sc|" + sl[k])
  }
  if ((pv = findexternal("tsV_" + key)) == NULL) pv = crexternal("tsV_" + key)
  if ((pn = findexternal("tsN_" + key)) == NULL) pn = crexternal("tsN_" + key)
  *pv = v
  *pn = nm
}
// equal-by-name, bitwise; excl: names expected to differ (listed, not compared). Sets
// locals ts_nd (differences outside excl), ts_nc (compared), ts_diff (the names)
void ts_cmp(string scalar ka, string scalar kb, string scalar excl)
{
  real rowvector va, vb
  string rowvector na, nb, ex
  real rowvector j
  real scalar k, nd, nc
  string scalar s
  va = *findexternal("tsV_" + ka); na = *findexternal("tsN_" + ka)
  vb = *findexternal("tsV_" + kb); nb = *findexternal("tsN_" + kb)
  ex = tokens(excl)
  nd = 0; nc = 0; s = ""
  if (cols(na) != cols(nb)) nd = 1000
  for (k = 1; k <= cols(na); k++) {
    if (anyof(ex, na[k])) continue
    j = selectindex(nb :== na[k])
    if (cols(j) != 1) {
      nd++
      s = s + " " + na[k] + "(absent)"
      continue
    }
    nc++
    if (va[k] != vb[j] & !(va[k] >= . & vb[j] >= .)) {
      nd++
      s = s + " " + na[k]
    }
  }
  st_local("ts_nd", strofreal(nd))
  st_local("ts_nc", strofreal(nc))
  st_local("ts_diff", s)
}
real scalar ts_get(string scalar key, string scalar name)
{
  real rowvector j
  j = selectindex(*findexternal("tsN_" + key) :== name)
  if (cols(j) != 1) return(.)
  return((*findexternal("tsV_" + key))[j])
}
end

* the small-M panel: 8 clusters of 25 units in 2 strata of 4, one treated cluster per stratum,
* so 16 assignments; reps(80) rseed(3) redraws the observed assignment 6 times
cap program drop mk_smallm
program define mk_smallm
  clear
  set seed 101
  qui set obs 200
  gen unit = _n
  gen cl = ceil(unit/25)
  gen sg = cond(cl <= 4, 1, 2)
  gen ttre = cond(cl == 1 | cl == 5, 5, .)
  gen double ue = rnormal()
  gen double w = 0.5 + runiform()
  qui expand 8
  bysort unit: gen t = _n
  gen double y = ue + 0.1*t + cond(t >= ttre & ttre < ., 1, 0) + rnormal()
end
* 6 clusters of 20 units in 2 strata of 3, one treated cluster per stratum: 9 assignments;
* reps(60) rseed(11) redraws the observed assignment 5 times
cap program drop mk_smallp
program define mk_smallp
  clear
  set seed 202
  qui set obs 120
  gen unit = _n
  gen cl = ceil(unit/20)
  gen sg = cond(cl <= 3, 1, 2)
  gen ttre = cond(cl == 2 | cl == 6, 4, .)
  gen double ue = rnormal()
  qui expand 7
  bysort unit: gen t = _n
  gen double y = ue + 0.2*t + cond(t >= ttre & ttre < ., 0.5 + 0.1*(t - ttre), 0) + rnormal()
end

* ---- D1: small-M, sampled. On the plain run every redraw is within 1e-12 of the analytic
* comparator on every column (pretreatment_att, the comparator that is small against the
* coefficients it averages, has all 6 redraws 28.8 ulps, about 0.0064e-12 relative, above it),
* so every p-value equals the fastnose run's. Pinned besides: pretreatment_att P_lo 38/81, P_hi
* 50/81 and p 76/81 (a band narrower than its redraws gives P_lo 32/81 and p 64/81) and
* main_att P_lo 81/81, P_hi 7/81
local pf0 = $pf
local d1 att cluster(cl) subgroups(sg) esprelength(2) espostlength(2) ristrata(sg) randinf(shuffle) reps(80) rseed(3)
mk_smallm
cap noi qui wooldid y unit t ttre [aw=w], `d1' fastnose
if _rc tfail "D1 FAIL: fastnose run rc=" _rc
else mata: ts_snap("d1f")
mk_smallm
cap noi qui wooldid y unit t ttre [aw=w], `d1'
if _rc tfail "D1 FAIL: plain run rc=" _rc
else {
  mata: ts_snap("d1a")
  mata: ts_cmp("d1f", "d1a", "")
  if `ts_nd' != 0 | `ts_nc' < 50 tfail "D1a FAIL: `ts_nd' p-value(s) differ from the fastnose run (`ts_nc' compared):`ts_diff'"
  mata: st_numscalar("d1_lo", ts_get("d1a", "lo|:pretreatment_att")); st_numscalar("d1_hi", ts_get("d1a", "hi|:pretreatment_att")); st_numscalar("d1_p", ts_get("d1a", "p|:pretreatment_att"))
  if reldif(d1_lo, 38/81) > 1e-15 | reldif(d1_hi, 50/81) > 1e-15 | reldif(d1_p, 76/81) > 1e-15 {
    tfail "D1b FAIL: pretreatment_att P_lo=`=d1_lo'*81 (want 38) P_hi=`=d1_hi'*81 (want 50) p=`=d1_p'*81 (want 76)"
  }
  mata: st_numscalar("d1_mlo", ts_get("d1a", "lo|:main_att")); st_numscalar("d1_mhi", ts_get("d1a", "hi|:main_att"))
  if reldif(d1_mlo, 81/81) > 1e-15 | reldif(d1_mhi, 7/81) > 1e-15 tfail "D1c FAIL: main_att P_lo=`=d1_mlo'*81 (want 81) P_hi=`=d1_mhi'*81 (want 7)"
  if $pf == `pf0' dis as result "D1 PASS: small-M plain run equals the fastnose run on all `ts_nc' p-values"
}

* ---- D2: the 9-assignment panel, sampled, with the contrasts and the subgroup equality tests
* (every redraw within 7.4 ulps, about 0.0016e-12 relative, of its comparator on every ranked
* quantity)
local d2 att cluster(cl) subgroups(sg) esprelength(2) espostlength(2) ristrata(sg) randinf(shuffle) reps(60) rseed(11)
mk_smallp
cap noi qui wooldid y unit t ttre, `d2' fastnose
if _rc tfail "D2 FAIL: fastnose run rc=" _rc
else mata: ts_snap("d2f")
mk_smallp
cap noi qui wooldid y unit t ttre, `d2'
if _rc tfail "D2 FAIL: plain run rc=" _rc
else {
  mata: ts_snap("d2a")
  mata: ts_cmp("d2f", "d2a", "")
  if `ts_nd' != 0 | `ts_nc' < 50 tfail "D2 FAIL: `ts_nd' p-value(s) differ from the fastnose run (`ts_nc' compared):`ts_diff'"
  else dis as result "D2 PASS: 9-assignment plain run equals the fastnose run on all `ts_nc' p-values"
}

if $pf == 0 dis as result "RITIES_ALL_PASS"
else dis as error "RITIES_FAILS=$pf"

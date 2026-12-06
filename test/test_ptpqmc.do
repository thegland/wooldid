* pretrendtest()'s NIS pre-test above four pre-treatment coefficients, where the size and mdt_indiv
* come from quasi-Monte Carlo (wooldid_ptpqmc) instead of the exact quadrature:
* Q1  diagonal covariance (independent coefficients), k = 5, 6, 8, 12, 16, 20, against the closed
*     forms: size 1 - (2*Phi(c) - 1)^k, rate at trend g 1 - prod_j [Phi(c - g*m_j/sd_j) -
*     Phi(-c - g*m_j/sd_j)], its root found here by bisection. The quasi-Monte Carlo integrand is
*     constant for a diagonal covariance, so they agree to rounding: size within 1e-10, the closed-form
*     rate at the reported mdt_indiv within 1e-7 of the level, 0 where the size reaches the level
* Q2  one-factor covariance diag(D) + v*v' (a component common to every coefficient, as the reference
*     period's is), k = 5, 8, 12, 20: the rate as a one-dimensional integral over the common factor
*     (trapezoid rule, step .002 on [-12, 12]); size within 1e-4, rate at mdt_indiv within 1e-4
* Q3  Q2 with the reference at -3, so the trend vector has both signs (k = 6)
* Q4  a singular covariance (rank 1; k = 5, and k = 3 on the quadrature path) is not computed: no
*     e(roth_nissize_att), mdt_indiv and bias_indiv missing, the size line reads "not computed"
* Q5  real runs at five coefficients (analytic, poisson, bootstrap()): size and rate at mdt_indiv within
*     1e-4 of the exact quadrature (mvnormalcvqp) on the posted e(b_es_att)/e(V_es_att)
* Q6  determinism: two user seeds give the same results, bit for bit; the run leaves c(rngstate) as
*     it found it and the diagnostics pass leaves c(rngstate) and c(sortrngstate); a level's row does
*     not move with the other levels or families requested (att's p80 row from pretrendtest(50 80 90)
*     on att att_it equals the one from pretrendtest(80) on att alone)
* Q7  four coefficients and fewer are unchanged: the size, mdt_indiv and unconditional bias_indiv
*     (e(roth_ubias_att)) of three runs
*     against values pinned from the program before the quasi-Monte Carlo path existed, to reldif
*     1e-12 (so this leg cannot fail on that program)
* Q1 to Q6 require computed values, so they fail on a program that leaves them missing above four.
* Planted legs (Q1 to Q4) post e(b_es_att)/e(V_es_att) and call the diagnostics pass directly, as
* test_ptpdisp.do T8 does, with hbar 1, so the unconditional bias_indiv (e(roth_ubias_att)) =
* mdt_indiv*(1 - reference), and, with no covariance of the pre-treatment coefficients with the pooled
* estimate, bias_indiv in e(roth_power_att) is missing (0 at a zero trend).
* Run from test/: "<stata>" -e do test_ptpqmc.do -> PTPQMC_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 8642
set sortseed 8642
local DATA "data"
local SDATA "suite/data"
do "../wooldidinstall/wooldid.ado"
local fails 0
local c = invnormal(1 - (100 - 95)/200)

* qq_post <S> <names>: post e(b_es_att) (zeros) and e(V_es_att) = S under the given column names
cap program drop qq_post
program define qq_post, eclass
  args S names
  tempname B V
  local k = rowsof(`S')
  matrix `B' = J(1, `k', 0)
  matrix colnames `B' = `names'
  matrix `V' = `S'
  matrix rownames `V' = `names'
  matrix colnames `V' = `names'
  ereturn post
  ereturn matrix b_es_att = `B'
  ereturn matrix V_es_att = `V'
end

* the oracles, for b ~ N(g*m, diag(D) + v*v') and the pre-test rejecting when any |b_j| > c*sd_j:
* qq_rate is the rejection rate (closed form when v = 0, else the one-dimensional integral over the
* common factor), qq_mdt the g >= 0 at which it reaches t (0 when it does at g = 0), by bisection
cap mata: mata drop qq_rate()
cap mata: mata drop qq_mdt()
cap mata: mata drop qq_chk()
cap mata: mata drop qq_quad()
mata:
real scalar qq_rate(real colvector D, real colvector v, real colvector m, real scalar c, real scalar g)
{
  real colvector sd, z, w
  real matrix F
  sd = sqrt(D + v:^2)
  if (max(abs(v)) == 0) return(1 - exp(sum(ln(normal(c :- g*m:/sd) - normal(-c :- g*m:/sd)))))
  z = (-6000::6000)/500
  w = normalden(z)/500
  F = normal(((c*sd - g*m) :- v*z') :/ sqrt(D)) - normal(((-c*sd - g*m) :- v*z') :/ sqrt(D))
  return(1 - sum(w' :* exp(colsum(ln(F)))))
}
real scalar qq_mdt(real colvector D, real colvector v, real colvector m, real scalar c, real scalar t)
{
  real scalar lo, hi, mid, i
  if (qq_rate(D, v, m, c, 0) >= t) return(0)
  lo = 0
  hi = 1
  while (qq_rate(D, v, m, c, hi) < t) hi = 2*hi
  for (i = 1; i <= 200; i++) {
    mid = (lo + hi)/2
    if (qq_rate(D, v, m, c, mid) < t) lo = mid
    else hi = mid
    if (hi - lo <= 1e-15*hi) break
  }
  return((lo + hi)/2)
}
// the posted size and e(roth_power_att) against the oracle: returns the number of failures and
// prints one line. ref is the reference period, tolS and tolR the size and rate tolerances
real scalar qq_chk(string scalar tag, real colvector D, real colvector v, real colvector m,
                   real scalar c, real scalar ref, real scalar tolS, real scalar tolR)
{
  real matrix R, U, x
  real scalar ws, os, j, t, bad, om, rr
  string scalar s
  bad = 0
  R = st_matrix("e(roth_power_att)")
  U = st_matrix("e(roth_ubias_att)")
  // an unposted size (st_numscalar() returns no value) is missing here
  x = st_numscalar("e(roth_nissize_att)")
  ws = (rows(x) ? x : .)
  os = qq_rate(D, v, m, c, 0)
  s = sprintf("%s k=%g: size %11.8f oracle %11.8f", tag, rows(D), ws, os)
  if (ws >= . | abs(ws - os) > tolS) bad++
  for (j = 1; j <= rows(R); j++) {
    t = R[j, 1]/100
    if (os >= t) {
      s = s + sprintf(" | p%g mdt_indiv %g (want 0)", R[j, 1], R[j, 3])
      if (R[j, 3] != 0 | R[j, 5] != 0) bad++
      continue
    }
    rr = qq_rate(D, v, m, c, R[j, 3])
    om = qq_mdt(D, v, m, c, t)
    s = s + sprintf(" | p%g mdt_indiv %10.7g oracle %10.7g, oracle rate there - level %9.2e", R[j, 1], R[j, 3], om, rr - t)
    if (R[j, 3] >= . | R[j, 3] <= 0 | abs(rr - t) > tolR) bad++
    // the unconditional bias is in e(roth_ubias_att); a planted leg posts no covariance of the
    // pre-treatment coefficients with the pooled estimate, so the bias given the pre-test passes
    // is not computed
    if (U[j, 2] >= . | reldif(U[j, 2], R[j, 3]*(1 - ref)) > 1e-12) bad++
    if (R[j, 5] < .) bad++
  }
  printf("%s\n", s)
  if (bad) printf("{err}%s FAIL: %g check(s)\n", tag, bad)
  return(bad)
}
// the exact quadrature (mvnormalcvqp) on e(b_es_<f>)/e(V_es_<f>): returns (size, rate at the
// mdt_indiv of each row of e(roth_power_<f>))
real rowvector qq_quad(string scalar f, real scalar ref)
{
  string colvector nm
  real colvector pre
  real rowvector sd, m, out
  real matrix S, R
  real scalar c, j
  nm = st_matrixcolstripe("e(b_es_" + f + ")")[., 2]
  pre = selectindex(substr(nm, 1, 3) :== "pre")
  m = (-strtoreal(substr(nm[pre], 4, .)) :- ref)'
  S = st_matrix("e(V_es_" + f + ")")[pre, pre]
  S = (S + S')/2
  sd = sqrt(diagonal(S))'
  c = invnormal(.975)
  R = st_matrix("e(roth_power_" + f + ")")
  out = 1 - mvnormalcvqp(-c*sd, c*sd, J(1, cols(sd), 0), vech(S)', 1000)
  for (j = 1; j <= rows(R); j++) {
    if (R[j, 3] >= .) out = out, .
    else out = out, 1 - mvnormalcvqp(-c*sd, c*sd, R[j, 3]*m, vech(S)', 1000)
  }
  return(out)
}
end

* ---- Q1 and Q2: planted covariances, the reference at -1 (m = -k, ..., -1). D_j = .1 + .9*frac(j*sqrt(2))
foreach kind in diag onef {
  local klist = cond("`kind'" == "diag", "5 6 8 12 16 20", "5 8 12 20")
  foreach k of local klist {
    local nm
    forval j = `=`k'+1'(-1)2 {
      local nm `nm' pre`j'
    }
    mata: D = 0.1 :+ 0.9*((1::`k')*sqrt(2) - floor((1::`k')*sqrt(2))); v = J(`k', 1, ("`kind'" == "onef")*.6); m = -(`k'::1)
    mata: st_matrix("QS", diag(D) + v*v')
    qq_post QS "`nm'"
    cap noi wooldid_ptp , levels(6 50 80 90) esrel(-1) dfr(.) hba(1) hbi(1) level(95)
    if _rc != 0 {
      dis as error "Q `kind' k=`k' FAIL: rc=" _rc
      local ++fails
      continue
    }
    local tolS = cond("`kind'" == "diag", 1e-10, 1e-4)
    local tolR = cond("`kind'" == "diag", 1e-7, 1e-4)
    mata: st_local("qb", strofreal(qq_chk("Q `kind'", D, v, m, `c', -1, `tolS', `tolR')))
    local fails = `fails' + `qb'
  }
}

* ---- Q3: one-factor, the reference at -3: coefficients at -7, -6, -5, -4, -2, -1, m = -4, ..., -1, 1, 2
mata: D = 0.1 :+ 0.9*((1::6)*sqrt(2) - floor((1::6)*sqrt(2))); v = J(6, 1, .6); m = (-4, -3, -2, -1, 1, 2)'
mata: st_matrix("QS", diag(D) + v*v')
qq_post QS "pre7 pre6 pre5 pre4 pre2 pre1"
cap noi wooldid_ptp , levels(50 80 90) esrel(-3) dfr(.) hba(1) hbi(1) level(95)
if _rc != 0 {
  dis as error "Q3 FAIL: rc=" _rc
  local ++fails
}
else {
  mata: st_local("qb", strofreal(qq_chk("Q3 both-sign trend", D, v, m, `c', -3, 1e-4, 1e-4)))
  local fails = `fails' + `qb'
}

* ---- Q4: a rank-1 covariance, k = 5 (quasi-Monte Carlo path) and k = 3 (quadrature path)
foreach k in 5 3 {
  local nm
  forval j = `=`k'+1'(-1)2 {
    local nm `nm' pre`j'
  }
  mata: v = (1::`k')/10; st_matrix("QS", v*v')
  qq_post QS "`nm'"
  qui log using ptpq_q4.txt, text replace name(ptpq)
  cap noi wooldid_ptp , levels(80) esrel(-1) dfr(.) hba(1) hbi(1) level(95)
  local rc4 = _rc
  qui log close ptpq
  tempname Q4
  cap matrix `Q4' = e(roth_power_att)
  local q4m = _rc
  local q4ok = `rc4' == 0 & `q4m' == 0 & "`e(roth_nissize_att)'" == ""
  if `q4ok' local q4ok = missing(`Q4'[1, 3]) & missing(`Q4'[1, 5]) & !missing(`Q4'[1, 2])
  * the whole line: the size line reads "not computed" and nothing after it
  local q4ok = `q4ok' & strpos(fileread("ptpq_q4.txt"), "given no pre-trend: not computed" + char(10)) > 0
  dis "Q4 k=`k' rank 1: rc=`rc4' size posted=" ("`e(roth_nissize_att)'" != "") " ok=`q4ok'"
  if !`q4ok' {
    dis as error "Q4 FAIL: a rank-1 pre-period covariance at k=`k' is not reported as not computed"
    local ++fails
  }
  cap erase ptpq_q4.txt
}

* ---- Q5: real runs at five coefficients against the exact quadrature on the posted e()
use "`DATA'/dta_binary", clear
local q5a "y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(50 80 90)"
local q5b "ycount i t ttre, att esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80) poisson"
local q5c "y i t ttre, att cluster(i) esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80) bootstrap(standard) reps(50) rseed(11)"
foreach q in a b c {
  cap qui wooldid `q5`q''
  if _rc != 0 {
    dis as error "Q5`q' FAIL: rc=" _rc
    local ++fails
    continue
  }
  tempname Q5
  matrix `Q5' = e(roth_power_att)
  mata: st_matrix("QQ", qq_quad("att", -1))
  local q5bad = e(roth_npre_att) != 5 | missing(e(roth_nissize_att)) | abs(e(roth_nissize_att) - QQ[1, 1]) > 1e-4
  local s = "Q5`q' (`e(boot_method)'): size " + string(e(roth_nissize_att), "%10.7f") + " quadrature " + string(QQ[1, 1], "%10.7f")
  forval j = 1/`=rowsof(`Q5')' {
    local q5bad = `q5bad' | missing(QQ[1, 1 + `j']) | abs(QQ[1, 1 + `j'] - `Q5'[`j', 1]/100) > 1e-4
    local s = "`s' | p`=`Q5'[`j', 1]' quadrature rate at mdt_indiv " + string(QQ[1, 1 + `j'], "%10.7f")
  }
  dis "`s'"
  if `q5bad' {
    dis as error "Q5`q' FAIL: size or rate at mdt_indiv off the quadrature by more than 1e-4"
    local ++fails
  }
}

* ---- Q6: determinism, the random-number states, and independence from the other requests
use "`SDATA'/dta_s_admin", clear
set seed 1
local r0 = c(rngstate)
qui wooldid y cohid year ttre, att att_it cluster(state) esfixedbaseperiod esprelength(6) espostlength(3) pretrendtest(50 80 90)
local r1 = c(rngstate)
tempname A1 A2 B1 A1r B1r q6n1 q6n2
matrix `A1' = e(roth_power_att)
matrix `A2' = e(roth_power_att_it)
local n1 = e(roth_nissize_att)
scalar `q6n1' = e(roth_nissize_att)
local k6 = e(roth_npre_att)
set seed 2
qui wooldid y cohid year ttre, att cluster(state) esfixedbaseperiod esprelength(6) espostlength(3) pretrendtest(80)
matrix `B1' = e(roth_power_att)
local n2 = e(roth_nissize_att)
scalar `q6n2' = e(roth_nissize_att)
matrix `A1r' = `A1'[2, 1..5]
matrix `B1r' = `B1'[1, 1..5]
set seed 3
local r2 = c(rngstate)
local s2 = c(sortrngstate)
qui wooldid_ptp , levels(80) esrel(-1) dfr(`e(df_r)') hba(1) hbi(1) level(95)
local r3 = c(rngstate)
local s3 = c(sortrngstate)
tempname C1
matrix `C1' = e(roth_power_att)
local q6 = `k6' == 6 & !missing(`n1') & !missing(`A1'[2, 3]) & !missing(`A2'[2, 3]) & scalar(`q6n1') == scalar(`q6n2') & mreldif(`A1r', `B1r') == 0
local q6 = `q6' & `C1'[1, 3] == `B1'[1, 3] & "`r0'" == "`r1'" & "`r2'" == "`r3'" & "`s2'" == "`s3'"
dis "Q6 k=`k6': size " %10.7f `n1' " (seed 1) vs " %10.7f `n2' " (seed 2); p80 row mreldif " mreldif(`A1r', `B1r') "; att_it mdt_indiv(80) " %10.7g `A2'[2, 3] "; rngstate kept by the run " ("`r0'" == "`r1'") ", by the pass " ("`r2'" == "`r3'") "; sortrngstate kept by the pass " ("`s2'" == "`s3'")
if !`q6' {
  dis as error "Q6 FAIL: results not computed, not reproducible, dependent on the other requests, or a random-number state moved"
  local ++fails
}

* ---- Q7: four coefficients and fewer, against values (%21x) pinned at one processor from the program
* before the change: size, then mdt_indiv and bias_indiv at levels 6 50 80 90. Held to reldif 1e-12, not
* bit for bit, because the processor count moves the last bits (measured: 6.9e-15 between one processor
* and the default); the regression battery holds a four-coefficient-or-fewer configuration bit for bit
use "`DATA'/dta_binary", clear
local q7_1 "esprelength(3) espostlength(2)"
local q7_2 "cluster(i) esprelength(4) espostlength(2)"
local q7_3 "esprelength(4) espostlength(2)"
local p7_1 "+1.0ac8ec5fb6ad4X-003 +0.0000000000000X-3ff +1.d243f15cf5de9X-005 +1.5c5f5829c6816X-004 +1.96de4ba04baadX-004 +0.0000000000000X-3ff +1.92af0aa1bd11cX-003 +1.2cddfaafb712bX-002 +1.5f62e438fb87fX-002"
local p7_2 "+1.2a722bd45d9dcX-003 +0.0000000000000X-3ff +1.95a03ed281518X-005 +1.3491bc598aac3X-004 +1.69c78d8b92519X-004 +0.0000000000000X-3ff +1.5e5036416faf3X-003 +1.0a7ddcd8f7c35X-002 +1.387228c9fe5dcX-002"
local p7_3 "+1.3c52f1c150678X-003 +0.0000000000000X-3ff +1.90a687c1673dfX-005 +1.340c5bef2ec2bX-004 +1.6a439e3e78b8fX-004 +0.0000000000000X-3ff +1.5a042f6cd929fX-003 +1.0a0aac7d1cbf7X-002 +1.38dd4e7bc559fX-002"
forval q = 1/3 {
  cap qui wooldid y i t ttre, att att_it esfixedbaseperiod `q7_`q'' pretrendtest(6 50 80 90)
  if _rc != 0 {
    dis as error "Q7.`q' FAIL: rc=" _rc
    local ++fails
    continue
  }
  tempname Q7
  matrix `Q7' = e(roth_power_att)
  local got = e(roth_nissize_att)
  forval j = 1/4 {
    local got `got' `=`Q7'[`j', 3]'
  }
  tempname Q7U
  matrix `Q7U' = e(roth_ubias_att)
  forval j = 1/4 {
    local got `got' `=`Q7U'[`j', 2]'
  }
  local q7d 0
  forval j = 1/9 {
    local g : word `j' of `got'
    local w : word `j' of `p7_`q''
    local q7d = max(`q7d', cond(missing(`g'), 1, reldif(`g', real("`w'"))))
  }
  if `q7d' > 1e-12 {
    dis as error "Q7.`q' FAIL: `q7_`q'': largest reldif from the pinned values " %9.2e `q7d'
    local ++fails
  }
  else dis "Q7.`q' `q7_`q'': size, mdt_indiv and bias_indiv within reldif " %9.2e `q7d' " of the pinned values"
}

if `fails' == 0 dis as result "PTPQMC_ALL_PASS"
else dis as error "PTPQMC_FAILS=`fails'"

* test_esband.do - simultaneous (sup-t / uniform)
* confidence bands over an event study's horizons, behind simultaneousbands.
* Run from test/: stata-mp -e do test_esband.do  -> expect ESBAND_ALL_PASS
* B1 nothing is posted without the option (it is defaulted off, and no shipped figure or
*    table changes); B2 the analytic band is b +/- crit*se on the family's own covariance,
*    with crit the sup-t quantile of the multivariate t with df_r; B3 it is reproducible
*    and leaves the caller's
*    random-number stream where it found it; B4 the bootstrap engine builds the band from
*    the replications; B5 randinf() refuses the combination; B6 a run that cannot build one
*    says so instead of staying silent; B7 subgroups get their own bands; B8 the plot layer
*    draws without error and puts the band on each subgroup figure; B11 with few clusters (df_r = 6) the critical value follows the
*    multivariate t with df_r and not the normal law; B12 the critical value is the
*    simulated quantile itself, with no floor at the pointwise t quantile; B13 the dashed
*    band on the figure pinches to 0 at the reference period, as the shading does; B14 an ame
*    family whose covariance is withheld under cell containment is named in the partial-band
*    caution; B15 an ame family absent for any other reason is not named;
*    B16 rseed() seeds the analytic band (same value same band, another value another band,
*    e(esband_seed) only then, the band without rseed() unchanged, rseed() alone refused);
*    B17 the band columns lb<L>_sb ub<L>_sb of the main and subgroup tables (nine columns, each
*    filled cell the stored endpoint, the rest missing; e(pwsgs) and e(iteffects) unchanged; the
*    saved plot data without them; replay prints the same tables; seven columns when no band).
clear all
set more off
set graphics off
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0

cap prog drop mkb
prog def mkb
  clear
  set obs 24
  gen unit = _n
  gen sg = mod(unit, 2)
  gen ttre = cond(unit <= 9, 5, cond(unit <= 17, 7, .))
  expand 10
  bysort unit: gen t = _n
  set seed 71
  gen y = 1.4*(t >= ttre & ttre < .) + 0.4*(t >= ttre & ttre < .)*sg + 0.1*unit + 0.05*t + rnormal()
end

local SPEC att cluster(unit) esprelength(2) espostlength(2)

* ------------------------------------------------------------------ B1: off by default
mkb
qui wooldid y unit t ttre, `SPEC'
local b1n 0
foreach m in esband_att esband_att_it {
  cap confirm matrix e(`m')
  if _rc == 0 local ++b1n
}
local b1e = "`e(esband_engine)'"
di "B1 matrices=`b1n' engine=[`b1e']"
if `b1n' != 0 | "`b1e'" != "" {
  di as error "B1 FAIL: a band was posted without simultaneousbands (matrices=`b1n', engine=[`b1e'])"
  local ++fails
}

* ------------------------------------------------- B2: the analytic band and its geometry
mkb
qui wooldid y unit t ttre, `SPEC' simultaneousbands
local b2e = "`e(esband_engine)'"
local b2f = "`e(esband_families)'"
local b2l = e(esband_level)
local b2d = e(esband_ndraw)
cap confirm matrix e(esband_att)
local b2has = _rc == 0
if !`b2has' {
  di as error "B2 FAIL: no e(esband_att) on an analytic run that asked for one"
  local ++fails
}
else {
  matrix B2 = e(esband_att)
  local b2rn : rownames B2
  local b2cn : colnames B2
  local b2c = e(esband_crit_att)
  mata:
    B = st_matrix("B2")
    V = st_matrix("e(V_es_att)")
    b = st_matrix("e(b_es_att)")
    vs = st_matrixcolstripe("e(V_es_att)")
    bs = st_matrixcolstripe("B2")
    cc = st_numscalar("e(esband_crit_att)")
    bad = 0
    asym = 0
    for (j = 1; j <= cols(B); j++) {
      a = 0
      for (r = 1; r <= rows(vs); r++) if (vs[r, 2] == bs[j, 2]) a = r
      if (a == 0) {
        bad = bad + 1
        continue
      }
      se = sqrt(V[a, a])
      if (reldif(B[1, j], b[a] - cc*se) > 1e-12) bad = bad + 1
      if (reldif(B[2, j], b[a] + cc*se) > 1e-12) bad = bad + 1
      if (reldif((B[1, j] + B[2, j])/2, b[a]) > 1e-10) asym = asym + 1
    }
    st_numscalar("b2bad", bad)
    st_numscalar("b2asym", asym)
  end
  * independent sup-t: 200k draws from the family correlation, each draw's max|z| divided by
  * sqrt(chi2(df_r)/df_r) - the multivariate t with the df of the pointwise intervals - and its
  * level() quantile taken as it is, as the engine does. The band below is ~3 sd of a
  * 10,000-draw critical value (MC sd 0.0215 on this fixture, df_r = 23, 200 seeds); the
  * engine draws 100,000, with about a third of that sd. On
  * that measurement the kernel at 200k draws gives 2.6541, the hand 2.6513, and the fixed-seed
  * engine 2.6099 (2 sd low); the normal-law value is 2.4694, outside the band, so this check
  * also fails an engine that draws from the normal law
  local b2df = e(df_r)
  mata: V = st_matrix("e(V_es_att)"); sd = sqrt(diagonal(V)); R = (V :/ (sd*sd')); R = (R + R')/2; rseed(20260912); df = st_numscalar("e(df_r)"); Z = rnormal(200000, rows(R), 0, 1) * cholesky(R)'; ms = sort(rowmax(abs(Z)) :/ sqrt(rchi2(200000, 1, df) :/ df), 1); st_numscalar("b2hand", ms[ceil((1 - (100 - st_numscalar("e(esband_level)"))/100)*rows(ms))])
  di "B2 hand sup-t crit=" %8.5f b2hand " Bonferroni bound=" %8.5f invttail(`b2df', (100 - `b2l')/(200*colsof(B2))) " df_r=`b2df'"
  di "B2 engine=`b2e' families=[`b2f'] level=`b2l' draws=`b2d' crit=" %8.5f `b2c' " t=" %8.5f invttail(`b2df', (100 - `b2l')/200) " rows=[`b2rn'] cols=[`b2cn']"
  if "`b2e'" != "analytic-simulated" | "`b2f'" == "" | `b2l' != 95 | `b2d' != 100000 | !(`b2df' > 0 & `b2df' < .) ///
     | "`b2rn'" != "lb ub relyr" | b2bad != 0 | b2asym != 0 | `b2c' > invttail(`b2df', (100 - `b2l')/(200*colsof(B2))) | abs(`b2c' - b2hand) > 0.065 {
    di as error "B2 FAIL: engine=`b2e' rows=[`b2rn'] mismatched=" b2bad " asymmetric=" b2asym " crit=`b2c' hand=" b2hand
    local ++fails
  }
}

* -------------------------------------- B3: reproducible, and the RNG stream is restored
mkb
set seed 999
qui wooldid y unit t ttre, `SPEC'
local b3ctl = runiform()
mkb
set seed 999
qui wooldid y unit t ttre, `SPEC' simultaneousbands
local b3after = runiform()
matrix B3A = e(esband_att)
mkb
qui wooldid y unit t ttre, `SPEC' simultaneousbands
matrix B3B = e(esband_att)
di "B3 stream ctl=" %12.10f `b3ctl' " after band=" %12.10f `b3after' "  band reldif=" mreldif(B3A, B3B)
if `b3ctl' != `b3after' {
  di as error "B3 FAIL: the band's simulation moved the caller's random-number stream"
  local ++fails
}
if mreldif(B3A, B3B) != 0 {
  di as error "B3 FAIL: two identical runs produced different bands (fixed internal seed expected)"
  local ++fails
}

* ------------------------------------------------------------ B4: the bootstrap engine
mkb
qui wooldid y unit t ttre, `SPEC' bootstrap(standard) reps(60) rseed(4) simultaneousbands
local b4e = "`e(esband_engine)'"
local b4n = e(esband_n_att)
local b4c = e(esband_crit_att)
local b4done = e(boot_completed)
* read by B16: rseed() beside bootstrap() seeds the replications, not a simulated band
local b4seed "`e(esband_seed)'"
cap confirm matrix e(esband_att)
local b4has = _rc == 0
local b4bad 0
if `b4has' {
  mata:
    B = st_matrix("e(esband_att)")
    bo = st_matrix("e(b_es_att)")
    vs = st_matrixcolstripe("e(V_es_att)")
    bs = st_matrixcolstripe("e(esband_att)")
    bb = 0
    for (j = 1; j <= cols(B); j++) {
      a = 0
      for (r = 1; r <= rows(vs); r++) if (vs[r, 2] == bs[j, 2]) a = r
      if (a == 0) {
        bb = bb + 1
        continue
      }
      if (reldif((B[1, j] + B[2, j])/2, bo[a]) > 1e-10) bb = bb + 1
      if (B[2, j] <= B[1, j]) bb = bb + 1
    }
    st_numscalar("b4m", bb)
  end
  local b4bad = b4m
  * the critical value itself: max_h |b_rh - b_h| / sd_h over the listwise-complete draws,
  * at the band level on the averaging order-statistic rule (smoke-tested: exact)
  mata: BD = st_matrix("e(bootdist)"); nm = st_matrixcolstripe("e(bootdist)")[., 2]; idx = selectindex(strpos(nm, "ES_att_") :== 1); A = select(BD[., idx], rowmissing(BD[., idx]) :== 0); bn = st_matrixcolstripe("e(b)")[., 2]; b0 = J(1, rows(idx), .); for (j = 1; j <= rows(idx); j++) b0[j] = st_matrix("e(b)")[1, selectindex(bn :== nm[idx[j]])]; sd = sqrt(diagonal(variance(A)))'; v = sort(rowmax(abs(A :- b0) :/ sd), 1); n = rows(v); x = n*(st_numscalar("e(esband_level)")/100); st_numscalar("b4hand", (x == floor(x) & x >= 1 ? (v[x] + v[min((x+1, n))])/2 : v[max((min((ceil(x), n)), 1))])); st_numscalar("b4n_hand", n)
  di "B4 hand crit=" %21x b4hand " engine=" %21x `b4c' " n_hand=" b4n_hand
  if reldif(b4hand, `b4c') > 1e-12 | b4n_hand != `b4n' local ++b4bad
}
di "B4 engine=`b4e' n=`b4n'/`b4done' crit=" %8.5f `b4c' " problems=`b4bad'"
if !`b4has' | "`b4e'" != "bootstrap" | `b4n' > `b4done' | `b4n' < 2 | `b4c' <= 0 | `b4bad' != 0 {
  di as error "B4 FAIL: has=`b4has' engine=`b4e' n=`b4n' completed=`b4done' crit=`b4c' problems=`b4bad'"
  local ++fails
}

* ------------------------------------------------------- B5: randinf() refuses the option
mkb
cap noi wooldid y unit t ttre, `SPEC' randinf(shuffle) reps(20) rseed(5) simultaneousbands
local b5rc = _rc
di "B5 rc=`b5rc'"
if `b5rc' != 198 {
  di as error "B5 FAIL: simultaneousbands under randinf() must be refused with r(198), got rc=`b5rc'"
  local ++fails
}

* --------------------------------------------- B6: a request that cannot be met says so
mkb
qui log using esband_b6.txt, text replace name(eb)
cap noi wooldid y unit t ttre, `SPEC' fastnose simultaneousbands
local b6rc = _rc
qui log close eb
local b6lg = fileread("esband_b6.txt")
local b6lg = subinstr(`"`b6lg'"', char(13), "", .)
local b6lg = subinstr(`"`b6lg'"', char(10) + "> ", "", .)
* messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
local b6lg = subinstr(`"`b6lg'"', char(10) + "    ", " ", .)
cap confirm matrix e(esband_att)
local b6has = _rc == 0
local b6c = strpos(`"`b6lg'"', "Caution: no simultaneous bands could be built, for want of sufficient event study data with valid VCV information." + char(10)) > 0
cap erase esband_b6.txt
di "B6 rc=`b6rc' matrix=`b6has' caution=`b6c'"
if `b6rc' != 0 | `b6has' != 0 | `b6c' != 1 {
  di as error "B6 FAIL: fastnose rc=`b6rc' matrix posted=`b6has' caution printed=`b6c'"
  local ++fails
}

* ----------------------------------------------------------- B7: per-subgroup bands
mkb
qui wooldid y unit t ttre, `SPEC' subgroups(sg) simultaneousbands
local b7f = "`e(esband_families)'"
local b7n 0
foreach s in 0 1 {
  cap confirm matrix e(esband_att_s`s')
  if _rc == 0 local ++b7n
}
di "B7 families=[`b7f'] subgroup matrices=`b7n'"
if `b7n' != 2 | strpos("`b7f'", "att_s0") == 0 | strpos("`b7f'", "att_s1") == 0 {
  di as error "B7 FAIL: subgroup bands=`b7n' families=[`b7f']"
  local ++fails
}

* ------------------------------------------------------ B8: the plot layer runs cleanly
* and draws: rc 0 alone passes a subgroup figure with no band, because wooldid_esbandv returns an
* empty layer with no error when the subgroup's stored band (key att_s<case>) matches no plot row
* (see the comment on its row match). The saved figures' own command lines show the layer
mkb
local b8f : dir . files "esband_b8_*"
foreach f of local b8f {
  cap erase "`f'"
}
cap noi wooldid y unit t ttre, `SPEC' subgroups(sg) simultaneousbands makeplots saveplots(esband_b8, replace)
local b8rc = _rc
local b8lay 0
foreach s in 0 1 {
  cap graph describe esband_b8_ES_att_sg`s'.gph
  if _rc == 0 & strpos(`"`r(command)'"', "rline __wdsblo __wdsbhi") > 0 local ++b8lay
}
di "B8 makeplots rc=`b8rc' subgroup figures with a band layer=`b8lay' of 2"
if `b8rc' != 0 | `b8lay' != 2 {
  di as error "B8 FAIL: the simultaneous-band plot layer errored or left a subgroup figure without its band (rc=`b8rc', figures with the layer=`b8lay' of 2)"
  local ++fails
}
local b8f : dir . files "esband_b8_*"
foreach f of local b8f {
  cap erase "`f'"
}

* ------------------------------------------------- B10: per-family seed
* the analytic band's critical value must not depend on which OTHER families this run
* happens to band. A seed set once before the family loop would make each family consume
* successive draws, so adding an estimand or subgroups() would move an unrelated
* family's band in its low-order digits. Measured with such a seed on this fixture:
* crit_att_it is 2.474072413106145 with att banded first and 2.492870068598342 when
* att_it draws first.
mkb
qui wooldid y unit t ttre, att att_it cluster(unit) esprelength(2) espostlength(2) simultaneousbands
local b10x = e(esband_crit_att_it)
mkb
qui wooldid y unit t ttre, att_it cluster(unit) esprelength(2) espostlength(2) simultaneousbands
local b10y = e(esband_crit_att_it)
* and still reproducible run to run
mkb
qui wooldid y unit t ttre, att att_it cluster(unit) esprelength(2) espostlength(2) simultaneousbands
local b10x2 = e(esband_crit_att_it)
if `b10x' >= . | `b10y' >= . | `b10x' != `b10y' | `b10x' != `b10x2' {
  di as error "B10 FAIL: crit_att_it must not depend on whether att drew before it - with att=`b10x', first=`b10y', repeat=`b10x2'"
  local ++fails
}
else di as result "B10 PASS: the band's critical value is keyed to the family, not to the draw order (crit_att_it=`b10x' either way, and reproducible)"

* ---- B11: few clusters. The pointwise intervals are t(df_r)
* intervals, and the analytic band is drawn from the multivariate t with the same df_r. 7
* clusters, df_r = 6, horizon correlation .237. A 10k-draw critical value has MC sd
* 0.036 on this fixture (200 seeds; the engine draws 100,000), so 0.11 is a wide band around an independent
* 200k-draw multivariate-t value (2.8986; the fixed-seed engine gives 2.8812). The normal law
* gives 2.2320 here (a 10k-draw normal-law engine gave 2.2146), far outside that band.
cap prog drop mkb7
prog def mkb7
  clear
  set obs 7
  gen unit = _n
  gen ttre = cond(unit <= 3, 5, cond(unit <= 5, 7, .))
  expand 10
  bysort unit: gen t = _n
  set seed 71
  gen y = 1.4*(t >= ttre & ttre < .) + 0.1*unit + 0.05*t + rnormal()
end
mkb7
qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) simultaneousbands
local b11df = e(df_r)
local b11c = e(esband_crit_att)
local b11l = e(esband_level)
scalar b11hand = .
scalar b11norm = .
cap confirm matrix e(V_es_att)
if _rc == 0 & `b11df' > 0 & `b11df' < . {
  mata: V = st_matrix("e(V_es_att)"); sd = sqrt(diagonal(V)); R = (V :/ (sd*sd')); R = (R + R')/2; rseed(20260912); df = st_numscalar("e(df_r)"); Z = rnormal(200000, rows(R), 0, 1) * cholesky(R)'; mz = rowmax(abs(Z)); q = ceil((1 - (100 - st_numscalar("e(esband_level)"))/100)*200000); mt = sort(mz :/ sqrt(rchi2(200000, 1, df) :/ df), 1); mn = sort(mz, 1); st_numscalar("b11hand", mt[q]); st_numscalar("b11norm", mn[q])
}
di "B11 df_r=`b11df' crit=" %8.5f `b11c' " hand multivariate t=" %8.5f b11hand " normal law=" %8.5f b11norm " pointwise t quantile=" %8.5f invttail(`b11df', (100 - `b11l')/200)
if !(`b11df' > 0 & `b11df' < 15) | `b11c' >= . | b11hand >= . | abs(`b11c' - b11hand) > 0.11 | abs(`b11c' - b11norm) <= 0.11 {
  di as error "B11 FAIL: df_r=`b11df' crit=`b11c' hand multivariate t=" b11hand " normal law=" b11norm
  local ++fails
}
else di as result "B11 PASS: with df_r=`b11df' the analytic band's critical value follows the multivariate t with df_r, not the normal law"

* ---- B12: the analytic critical value is the simulated level()
* quantile itself. It is not floored at the pointwise t quantile, so where simulation noise
* leaves it below that quantile the band is narrower than the pointwise interval, and the run
* shows it. The kernel is called directly on a rank-one family - two horizons with
* correlation 1 - where the sup over the horizons is a single |t_6|, so the 10k-draw quantile
* sits below invttail(6, .025) = 2.4469 for about half of all seeds; seed 7 gives 2.4241. The
* hand value replays the kernel's own draws on the same seed (the symmetric root of the
* correlation matrix, as the kernel uses), so the two must agree, and a
* floor would have returned 2.4469 instead.
cap mata: mata drop b12hq()
mata:
real scalar b12hq(real matrix V0, real scalar lev, real scalar nd, real scalar df)
{
  real matrix V, U, L, Z
  real rowvector lam
  real colvector sd, M
  real scalar m, j, r, tol
  m = rows(V0)
  V = V0
  sd = sqrt(diagonal(V))
  for (j = 1; j <= m; j++) for (r = 1; r <= m; r++) V[j, r] = V[j, r]/(sd[j]*sd[r])
  V = (V + V')/2
  U = .
  lam = .
  symeigensystem(V, U, lam)
  tol = max(lam)*1e-12
  for (j = 1; j <= m; j++) if (lam[j] < tol | lam[j] >= .) lam[j] = 0
  L = U * diag(sqrt(lam)) * U'
  Z = L * rnormal(m, nd, 0, 1)
  M = J(nd, 1, .)
  for (r = 1; r <= nd; r++) M[r] = max(abs(Z[., r]))
  if (df > 0 & df < .) M = M :/ sqrt(rchi2(nd, 1, df) :/ df)
  M = sort(M, 1)
  return(wooldid_bootqs(M, lev/100))
}
end
matrix B12V = (1, 1 \ 1, 1)
matrix colnames B12V = pre1 post0
matrix rownames B12V = pre1 post0
matrix B12B = (0.5, 1)
matrix colnames B12B = pre1 post0
local b12tq = invttail(6, .025)
local b12c
local b12m
set seed 7
cap mata: st_local("b12m", strofreal(wooldid_esbanda("B12V", "B12B", 95, 10000, "B12O", "b12c", 6)))
local b12rc = _rc
set seed 7
mata: st_numscalar("b12hand", b12hq(st_matrix("B12V"), 95, 10000, 6))
scalar b12crit = .
if "`b12c'" != "" scalar b12crit = `b12c'
di "B12 rc=`b12rc' horizons=`b12m' engine crit=" %21x b12crit " hand=" %21x b12hand " (" %8.5f b12hand ") pointwise t quantile=" %8.5f `b12tq'
if `b12rc' != 0 | "`b12m'" != "2" | b12hand >= `b12tq' | b12crit >= . | reldif(b12crit, b12hand) > 1e-12 {
  di as error "B12 FAIL: rc=`b12rc' horizons=`b12m' engine crit=" b12crit " simulated quantile=" b12hand " pointwise t quantile=`b12tq' - the critical value must be the simulated quantile, with no floor"
  local ++fails
}
else di as result "B12 PASS: the critical value is the simulated quantile (" %8.5f b12crit "), below the pointwise t quantile and not floored at it"

* ---- B13: the pointwise shading draws
* the reference period as a zero-width point, and the dashed band must pinch to it there too.
* The stored band holds the estimated horizons only, so a plot layer that leaves the reference
* row missing lets twoway's line join the two neighbouring horizons straight across it: on an
* esfixedbaseperiod figure the dashed pair would cross the reference at full width while the
* shading closes to 0. The figure is read back from its saveplots() .gph, whose serset holds
* every plotted point (the band pair comes back as its last two variables, renamed). A row
* whose relyr is a band column must carry that column's endpoints; any other row is a
* reference row and must be 0/0. B13a the fixed base period (reference -1, between pre2 and
* post0); B13b the pooled reference (the * point at the left end)
cap prog drop b13chk
prog def b13chk, rclass
  args stem
  local bad 0
  local nref 0
  local nhit 0
  local ncol 0
  cap confirm matrix e(esband_att)
  if _rc == 0 {
    tempname B
    matrix `B' = e(esband_att)
    local ncol = colsof(`B')
    cap graph drop _all
    serset clear
    cap graph use "`stem'_ES_att.gph", name(b13g, replace)
    if _rc == 0 {
      serset set 0
      serset use, clear
      qui ds
      local sv `r(varlist)'
      if wordcount("`sv'") == 6 {
        local lo : word 5 of `sv'
        local hi : word 6 of `sv'
        forval r = 1/`=_N' {
          local m 0
          forval c = 1/`ncol' {
            if relyr[`r'] == `B'[3, `c'] {
              local m 1
              local ++nhit
              if reldif(`lo'[`r'], `B'[1, `c']) > 1e-6 | reldif(`hi'[`r'], `B'[2, `c']) > 1e-6 local ++bad
            }
          }
          if !`m' {
            local ++nref
            if `lo'[`r'] != 0 | `hi'[`r'] != 0 local ++bad
          }
        }
      }
      else local bad = `bad' + 100
    }
    else local bad = `bad' + 1000
    cap graph drop _all
  }
  return scalar bad = `bad'
  return scalar nref = `nref'
  return scalar nhit = `nhit'
  return scalar ncol = `ncol'
end
foreach b13v in a b {
  local b13opt = cond("`b13v'" == "a", "esfixedbaseperiod", "")
  local b13f : dir . files "esband_b13`b13v'_*"
  foreach f of local b13f {
    cap erase "`f'"
  }
  mkb
  cap noi wooldid y unit t ttre, `SPEC' `b13opt' simultaneousbands makeplots saveplots(esband_b13`b13v', replace)
  local b13rc = _rc
  b13chk esband_b13`b13v'
  di "B13`b13v' [`b13opt'] rc=`b13rc' band columns=" r(ncol) " matched rows=" r(nhit) " reference rows=" r(nref) " bad=" r(bad)
  if `b13rc' != 0 | r(ncol) == 0 | r(nhit) != r(ncol) | r(nref) != 1 | r(bad) != 0 {
    di as error "B13`b13v' FAIL: the dashed band does not pinch to 0 at the reference period [`b13opt'] (rc=`b13rc' columns=" r(ncol) " matched=" r(nhit) " reference rows=" r(nref) " bad=" r(bad) ")"
    local ++fails
  }
  else di as result "B13`b13v' PASS: the dashed band carries the stored endpoints and pinches to 0 at the reference [`b13opt']"
  local b13f : dir . files "esband_b13`b13v'_*"
  foreach f of local b13f {
    cap erase "`f'"
  }
}

* ---- B14: an ame family whose e(V_es_*) is withheld under cell containment (contreat(), the
* treated i-t cells inside the cluster i, safety(off)) gets no band and is named in the
* partial-band caution, which lists the families without a band separated by single spaces and
* ends with a full stop; the att families are banded as before. B14a the pooled families, B14b
* with att_it and subgroups (the ame_it and per-subgroup families)
cap prog drop mkc
prog def mkc
  clear
  set seed 2010
  qui set obs 30
  gen i = _n
  gen ttre = cond(mod(_n,2)==0, 6, .)
  qui expand 6
  bysort i: gen unit = _n
  gen unitid = (i-1)*6 + unit
  gen dose = exp(0.8*runiform() + 0.2*mod(i,5))
  qui expand 12
  bysort i unitid: gen t = _n
  gen y = 0.1*i + 0.05*t + rnormal()
  gen sg = mod(i, 4) < 2
  sort i unitid t
end
cap prog drop b14lg
prog def b14lg, rclass
  args f
  local lg = fileread("`f'")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  * messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
  local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
  return scalar cont = strpos(`"`lg'"', "Caution: 165 treated i-t cell(s) lie completely within a single cluster") > 0
  local p = strpos(`"`lg'"', "Caution: a simultaneous band was drawn for some event-study families and not others.")
  local line
  if `p' > 0 {
    local line = substr(`"`lg'"', `p', .)
    local q = strpos(`"`line'"', char(10))
    if `q' > 0 local line = substr(`"`line'"', 1, `q' - 1)
  }
  return local line `"`line'"'
end
local B14C contreat(dose) contreatcontrols(basic) esf espre(2) espost(2) cluster(i) safety(off) simultaneousbands
local B14H Caution: a simultaneous band was drawn for some event-study families and not others. No band for:
foreach b14v in a b {
  local b14o = cond("`b14v'" == "a", "att", "att att_it subgroups(sg)")
  local b14ff = cond("`b14v'" == "a", "att", "att att_it att_s0 att_it_s0 att_s1 att_it_s1")
  local b14nb = cond("`b14v'" == "a", "ame", "ame ame_it ame_s0 ame_it_s0 ame_s1 ame_it_s1")
  local b14want `"`B14H' `b14nb'."'
  mkc
  qui log using esband_b14`b14v'.txt, text replace name(eb)
  cap noi wooldid y i t ttre, `b14o' `B14C'
  local b14rc = _rc
  qui log close eb
  b14lg esband_b14`b14v'.txt
  local b14line `"`r(line)'"'
  local b14cont = r(cont)
  cap erase esband_b14`b14v'.txt
  local b14nv 0
  foreach f of local b14nb {
    cap confirm matrix e(V_es_`f')
    if _rc == 0 local ++b14nv
    cap confirm matrix e(esband_`f')
    if _rc == 0 local ++b14nv
  }
  di `"B14`b14v' rc=`b14rc' containment caution=`b14cont' families=[`e(esband_families)'] posted ame V/band=`b14nv' caution=[`b14line']"'
  if `b14rc' != 0 | `b14cont' != 1 | "`e(esband_families)'" != "`b14ff'" | `b14nv' != 0 | `"`b14line'"' != `"`b14want'"' {
    di as error `"B14`b14v' FAIL: want families [`b14ff'] and the caution [`b14want']"'
    local ++fails
  }
  else di as result "B14`b14v' PASS: the ame families withheld under containment are named, the att families banded as before"
}

* ---- B15: an ame family absent for another reason is not named. The design drops every
* treated dose-slope term (dose varies only across the single-row cells of i = unit). B15a
* default safety: the dose-slope void screen withholds e(b_es_ame) and e(V_es_ame); B15b
* safety(off) skips that screen, so e(b_es_ame) posts and e(V_es_ame) does not, its covariance
* having no usable variance. Neither run fires the containment screen, so no partial-band
* caution prints and att is banded
cap prog drop mkv15
prog def mkv15
  clear
  set seed 4242
  qui set obs 60
  gen unit = _n
  gen cl = ceil(unit/6)
  gen ttre = cond(cl <= 2, 4, cond(cl <= 5, 6, .))
  gen double ue = rnormal()
  qui expand 7
  bysort unit: gen t = _n
  gen double dose = 1 + runiform()
  gen double y = ue + 0.2*t + cond(t >= ttre & ttre < ., 0.8*dose, 0) + rnormal()
end
foreach b15v in a b {
  local b15o = cond("`b15v'" == "a", "", "safety(off)")
  local b15wb = cond("`b15v'" == "a", 0, 1)
  mkv15
  qui log using esband_b15`b15v'.txt, text replace name(eb)
  cap noi wooldid y unit t ttre, att cluster(cl) esprelength(2) espostlength(1) contreat(dose) contreatcontrols(basic) lattice(all 3) simultaneousbands `b15o'
  local b15rc = _rc
  qui log close eb
  b14lg esband_b15`b15v'.txt
  local b15line `"`r(line)'"'
  local b15lg = fileread("esband_b15`b15v'.txt")
  local b15lg = subinstr(`"`b15lg'"', char(13), "", .)
  local b15lg = subinstr(`"`b15lg'"', char(10) + "> ", "", .)
  * messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
  local b15lg = subinstr(`"`b15lg'"', char(10) + "    ", " ", .)
  local b15void = strpos(`"`b15lg'"', "Caution: every treated cohort-period dose-slope term for the continuous treatment variable dose was dropped.") > 0
  local b15cont = strpos(`"`b15lg'"', "lie completely within a single cluster") > 0
  cap erase esband_b15`b15v'.txt
  cap confirm matrix e(b_es_ame)
  local b15b = _rc == 0
  cap confirm matrix e(V_es_ame)
  local b15v2 = _rc == 0
  di `"B15`b15v' rc=`b15rc' void caution=`b15void' containment caution=`b15cont' b_es_ame=`b15b' V_es_ame=`b15v2' families=[`e(esband_families)'] caution=[`b15line']"'
  if `b15rc' != 0 | `b15void' != (1 - `b15wb') | `b15cont' != 0 | `b15b' != `b15wb' | `b15v2' != 0 | "`e(esband_families)'" != "att" | `"`b15line'"' != "" {
    di as error "B15`b15v' FAIL: an ame family absent for a reason other than containment must not be named in the partial-band caution"
    local ++fails
  }
  else di as result "B15`b15v' PASS: the ame family absent for another reason is not named"
}

* ---- B16: rseed() seeds the analytic band. Typed beside simultaneousbands with neither
* bootstrap() nor randinf(), it is the base of each family's seed in place of the fixed internal
* 20260907, and e(esband_seed) holds it. (a) without rseed() the critical values are pinned
* bitwise to the fixed-seed values measured on this fixture and command (hex below; a
* machine-measured pin, of which (d) is the portable form), and no e(esband_seed) is
* posted; (b) the same rseed() twice gives the same bands and critical values
* to the bit, with e(esband_seed) the typed value, and leaves the caller's random-number stream
* where it found it; (c) a different rseed() gives different ones; (d) rseed(20260907), the
* internal base, gives the band of (a) to the bit; (e) under bootstrap() (B4's run) rseed()
* seeds the replications and no e(esband_seed) is posted; (f) rseed() with none of bootstrap(),
* randinf(), simultaneousbands is still refused with the bootstrap stray-option message
local b16cmd att att_it cluster(unit) esprelength(2) espostlength(2) simultaneousbands
local b16bad 0
mkb
qui wooldid y unit t ttre, `b16cmd'
matrix B16A0 = e(esband_att)
matrix B16I0 = e(esband_att_it)
scalar b16ca0 = e(esband_crit_att)
scalar b16ci0 = e(esband_crit_att_it)
local b16s0 "`e(esband_seed)'"
di "B16a no rseed(): crit_att=" %21x b16ca0 " crit_att_it=" %21x b16ci0 " esband_seed=[`b16s0']"
if b16ca0 != 1.5445bb1152b64X+001 | b16ci0 != 1.548096c8e22ccX+001 | "`b16s0'" != "" {
  di as error "B16a FAIL: without rseed() the band moved from the program's fixed-seed band, or e(esband_seed) was posted"
  local ++b16bad
}
mkb
set seed 999
local b16ctl = runiform()
mkb
set seed 999
qui wooldid y unit t ttre, `b16cmd' rseed(5)
local b16after = runiform()
matrix B16A1 = e(esband_att)
matrix B16I1 = e(esband_att_it)
scalar b16ca1 = e(esband_crit_att)
scalar b16ci1 = e(esband_crit_att_it)
local b16s1 "`e(esband_seed)'"
mkb
qui wooldid y unit t ttre, `b16cmd' rseed(5)
local b16s1b "`e(esband_seed)'"
di "B16b rseed(5) twice: crit_att " %21x b16ca1 " / " %21x e(esband_crit_att) " band reldif att=" mreldif(B16A1, e(esband_att)) " att_it=" mreldif(B16I1, e(esband_att_it)) " esband_seed=[`b16s1'] [`b16s1b'] stream ctl=" %12.10f `b16ctl' " after=" %12.10f `b16after'
if mreldif(B16A1, e(esband_att)) != 0 | mreldif(B16I1, e(esband_att_it)) != 0 | b16ca1 != e(esband_crit_att) | b16ci1 != e(esband_crit_att_it) | "`b16s1'" != "5" | "`b16s1b'" != "5" | `b16ctl' != `b16after' {
  di as error "B16b FAIL: the same rseed() must give the same bands and critical values, post e(esband_seed) = 5 and restore the caller's stream"
  local ++b16bad
}
mkb
qui wooldid y unit t ttre, `b16cmd' rseed(6)
local b16s2 "`e(esband_seed)'"
di "B16c rseed(6): crit_att=" %21x e(esband_crit_att) " crit_att_it=" %21x e(esband_crit_att_it) " band reldif to rseed(5) att=" mreldif(B16A1, e(esband_att)) " att_it=" mreldif(B16I1, e(esband_att_it)) " esband_seed=[`b16s2']"
if e(esband_crit_att) == b16ca1 | e(esband_crit_att_it) == b16ci1 | mreldif(B16A1, e(esband_att)) == 0 | mreldif(B16I1, e(esband_att_it)) == 0 | b16ca1 == b16ca0 | b16ci1 == b16ci0 | "`b16s2'" != "6" {
  di as error "B16c FAIL: a different rseed() (or none) must give different bands and critical values, with e(esband_seed) = 6"
  local ++b16bad
}
mkb
qui wooldid y unit t ttre, `b16cmd' rseed(20260907)
local b16s3 "`e(esband_seed)'"
di "B16d rseed(20260907): band reldif to no rseed() att=" mreldif(B16A0, e(esband_att)) " att_it=" mreldif(B16I0, e(esband_att_it)) " esband_seed=[`b16s3']"
if mreldif(B16A0, e(esband_att)) != 0 | mreldif(B16I0, e(esband_att_it)) != 0 | e(esband_crit_att) != b16ca0 | e(esband_crit_att_it) != b16ci0 | "`b16s3'" != "20260907" {
  di as error "B16d FAIL: rseed(20260907) must give the fixed-seed band to the bit"
  local ++b16bad
}
di "B16e bootstrap() rseed(4) simultaneousbands: esband_seed=[`b4seed'] (want empty)"
if "`b4seed'" != "" {
  di as error "B16e FAIL: e(esband_seed) posted under bootstrap()"
  local ++b16bad
}
mkb
qui log using esband_b16.txt, text replace name(eb16)
cap noi wooldid y unit t ttre, `SPEC' rseed(5)
local b16rc = _rc
qui log close eb16
local b16lg = fileread("esband_b16.txt")
cap erase esband_b16.txt
local b16m = strpos(`"`b16lg'"', "Error: bootstrap options were specified without bootstrap().") > 0
local b16na = strpos(`"`b16lg'"', "not allowed") > 0
di "B16f rseed() alone: rc=`b16rc' stray message=`b16m' parser message=`b16na'"
if `b16rc' != 198 | `b16m' != 1 | `b16na' != 0 {
  di as error "B16f FAIL: rseed() with none of bootstrap(), randinf(), simultaneousbands must be refused r(198) with the stray-option message"
  local ++b16bad
}
if `b16bad' != 0 local ++fails
else di as result "B16 PASS: rseed() seeds the analytic band reproducibly, e(esband_seed) only then, the band without it unchanged, rseed() alone refused"

* ---- B17: the band columns of the results tables. When a band is built, e(wdidmainresults) and
* each e(wdidsgresults_<sg>) have nine columns, estimate se t p lb<L> ub<L> lb<L>_sb ub<L>_sb
* relyr, named from the level. On an event-study row of a family with a band the two new cells are
* exact copies (as doubles) of that family's band endpoints at the row's relative period, from
* e(esband_<family>) in the main table and e(esband_<family>_s<sg>) in a subgroup table; every
* other cell of the two columns is missing; columns 1 to 6 and relyr are the seven-column table of
* the same command without simultaneousbands. e(pwsgs) and e(iteffects) are unchanged in shape
* and value. B17a analytic; B17b the bootstrap engine; B17c subgroups(), with makeplots and
* saveplots(): the saved event-study data have no _sb variable and carry the table's pointwise
* interval; B17d att and att_it with iteffects; B17e att att_it subgroups() iteffects level(90),
* logged, and its replay prints the same tables as the live run; B17f a run on which no band is
* built (fastnose) keeps seven columns in every table
cap mata: mata drop b17tab()
cap mata: mata drop b17dat()
cap mata: mata drop b17blk()
mata:
// problems in table e(tn): the exact column list want, columns 1 to 6 and relyr equal to the
// companion matrix cn, band cells filled from e(esband_<family><sfx>) and nothing else; leaves the
// number of filled rows in b17fill
real scalar b17tab(string scalar tn, string scalar cn, string scalar sfx, string scalar want, string scalar fams)
{
  real matrix T, C, B
  string matrix rs
  string rowvector fl
  string scalar f
  real scalar bad, r, c, k, hit, fill, expct
  st_numscalar("b17fill", 0)
  T = st_matrix("e(" + tn + ")")
  rs = st_matrixrowstripe("e(" + tn + ")")
  if (rows(T) == 0 | cols(T) != 9) return(1000)
  if (invtokens(st_matrixcolstripe("e(" + tn + ")")[., 2]') != want) return(1000)
  bad = 0
  fill = 0
  expct = 0
  C = st_matrix(cn)
  if (rows(C) != rows(T) | cols(C) != 7) bad = bad + 100
  else if (T[., (1, 2, 3, 4, 5, 6, 9)] != C | st_matrixrowstripe(cn) != rs) bad = bad + 100
  fl = tokens(fams)
  for (k = 1; k <= cols(fl); k++) {
    if (sfx == "" ? !regexm(fl[k], "_s[0-9]+$") : regexm(fl[k], "^[a-z_]+" + sfx + "$") & !regexm(substr(fl[k], 1, strlen(fl[k]) - strlen(sfx)), "_s[0-9]+$")) expct = expct + cols(st_matrix("e(esband_" + fl[k] + ")"))
  }
  for (r = 1; r <= rows(T); r++) {
    f = (substr(rs[r, 1], 1, 3) == "ES_" ? substr(rs[r, 1], 4, .) + sfx : "")
    if (f != "" & anyof(fl, f)) {
      B = st_matrix("e(esband_" + f + ")")
      hit = 0
      for (c = 1; c <= cols(B); c++) {
        if (B[3, c] == T[r, 9]) {
          hit = hit + 1
          if (T[r, 7] != B[1, c] | T[r, 8] != B[2, c]) bad = bad + 1
        }
      }
      if (hit != 1 | rows(B) != 3) bad = bad + 1
      else fill = fill + 1
    }
    else if (T[r, 7] < . | T[r, 8] < .) bad = bad + 1
  }
  if (fill != expct) bad = bad + 10
  st_numscalar("b17fill", fill)
  return(bad)
}
// problems in the event-study data in memory (a saveplots() .dta) against table e(tn): each row
// that is not the reference matches one table row on row equation and relyr, and its lbn/ubn are
// that row's pointwise columns of the same names, exactly, and differ from its band columns
// (lbn_sb/ubn_sb); every event-study row of the table is matched; one reference row
real scalar b17dat(string scalar tn, string scalar lbn, string scalar ubn)
{
  real matrix T, D
  string matrix rs
  string colvector cs, nm
  real colvector jl, ju, jr, jsl, jsu
  real scalar bad, i, r, hit, m, nref
  T = st_matrix("e(" + tn + ")")
  rs = st_matrixrowstripe("e(" + tn + ")")
  cs = st_matrixcolstripe("e(" + tn + ")")[., 2]
  jl = selectindex(cs :== lbn)
  ju = selectindex(cs :== ubn)
  jr = selectindex(cs :== "relyr")
  jsl = selectindex(cs :== lbn + "_sb")
  jsu = selectindex(cs :== ubn + "_sb")
  if (rows(jl) != 1 | rows(ju) != 1 | rows(jr) != 1 | rows(jsl) != 1 | rows(jsu) != 1) return(1000)
  D = st_data(., ("relyr", lbn, ubn))
  nm = st_sdata(., "rownamesvar")
  bad = 0
  m = 0
  nref = 0
  for (i = 1; i <= rows(D); i++) {
    hit = 0
    for (r = 1; r <= rows(T); r++) {
      if (rs[r, 1] == nm[i] & T[r, jr] == D[i, 1]) {
        hit = hit + 1
        if (D[i, 2] != T[r, jl] | D[i, 3] != T[r, ju]) bad = bad + 1
        if (D[i, 2] == T[r, jsl] | D[i, 3] == T[r, jsu]) bad = bad + 1
      }
    }
    if (hit == 1) m = m + 1
    else if (hit == 0 & nm[i] == "reference") nref = nref + 1
    else bad = bad + 1
  }
  if (m != sum(T[., jr] :< .) | m == 0 | nref != 1) bad = bad + 10
  return(bad)
}
// the printed tables in a text log: from the first table header (the iteffects block or the
// estimation header) to the end, without a closing log message
string scalar b17blk(string scalar fn)
{
  string colvector L
  real scalar i, b, e
  L = cat(fn)
  b = 0
  for (i = 1; i <= rows(L); i++) {
    if (substr(L[i], 1, 25) == "Cohort-by-Relative-Period" | substr(L[i], 1, 30) == "Wooldid Estimation for Outcome") {
      b = i
      break
    }
  }
  if (b == 0) return("")
  e = rows(L)
  for (i = b; i <= rows(L); i++) {
    if (strpos(L[i], "closed on:") | strpos(L[i], "log type:")) {
      e = i - 1
      break
    }
  }
  while (e >= b & strtrim(L[e]) == "") e = e - 1
  if (e < b) return("")
  return(invtokens(L[|b \ e|]', char(10)))
}
end
* one logged wooldid call (no arguments: the replay); a program, so no command echo enters the log
cap prog drop b17log
prog def b17log
  gettoken f 0 : 0
  qui log using `f', text replace name(eb17)
  cap noi wooldid `0'
  local rc = _rc
  qui log close eb17
  c_local b17lrc `rc'
end
local B17P cluster(unit) esprelength(2) espostlength(2)
local b17o_a att `B17P'
local b17o_b att `B17P' bootstrap(standard) reps(60) rseed(4)
local b17o_c att `B17P' subgroups(sg)
local b17o_d att att_it `B17P' iteffects
local b17o_e att att_it `B17P' subgroups(sg) iteffects level(90)
local b17l_a 95
local b17l_b 95
local b17l_c 95
local b17l_d 95
local b17l_e 90
local b17f_a att
local b17f_b att
local b17f_c att att_s0 att_s1
local b17f_d att att_it
local b17f_e att att_it att_s0 att_it_s0 att_s1 att_it_s1
local b17s_c 0 1
local b17s_e 0 1
* filled band rows per table: four horizons per family
local b17n_a 4
local b17n_b 4
local b17n_c 4
local b17n_d 8
local b17n_e 8
foreach b17v in a b c d e {
  local b17bad 0
  local L `b17l_`b17v''
  local b17want estimate se t p lb`L' ub`L' lb`L'_sb ub`L'_sb relyr
  * the companion run, without simultaneousbands
  mkb
  qui wooldid y unit t ttre, `b17o_`b17v''
  matrix B17C_main = e(wdidmainresults)
  foreach s of local b17s_`b17v' {
    matrix B17C_`s' = e(wdidsgresults_`s')
  }
  cap matrix drop B17C_pw
  cap matrix drop B17C_it
  cap matrix B17C_pw = e(pwsgs)
  cap matrix B17C_it = e(iteffects)
  local b17cpw
  local b17cit
  cap local b17cpw : colfullnames B17C_pw
  cap local b17cit : colfullnames B17C_it
  * the band run
  mkb
  local b17x
  if "`b17v'" == "c" {
    local b17pf : dir . files "esband_b17_*"
    foreach f of local b17pf {
      cap erase "`f'"
    }
    local b17x makeplots saveplots(esband_b17, replace)
  }
  if "`b17v'" == "e" {
    b17log esband_b17e.txt y unit t ttre, `b17o_`b17v'' simultaneousbands
    local b17rc = `b17lrc'
  }
  else {
    cap noi wooldid y unit t ttre, `b17o_`b17v'' simultaneousbands `b17x'
    local b17rc = _rc
  }
  if `b17rc' != 0 | "`e(esband_families)'" != "`b17f_`b17v''" local b17bad = `b17bad' + 1000
  * the main table, then each subgroup table against its own band
  mata: st_numscalar("b17p", b17tab("wdidmainresults", "B17C_main", "", "`b17want'", st_global("e(esband_families)")))
  local b17msg main problems=`=b17p' filled=`=b17fill'/`b17n_`b17v''
  if b17p != 0 | b17fill != `b17n_`b17v'' local ++b17bad
  local b17nsg 0
  foreach s of local b17s_`b17v' {
    cap confirm matrix e(wdidsgresults_`s')
    if _rc == 0 local ++b17nsg
    mata: st_numscalar("b17p", b17tab("wdidsgresults_`s'", "B17C_`s'", "_s`s'", "`b17want'", st_global("e(esband_families)")))
    local b17msg `b17msg'; sg`s' problems=`=b17p' filled=`=b17fill'/`b17n_`b17v''
    if b17p != 0 | b17fill != `b17n_`b17v'' local ++b17bad
  }
  if `b17nsg' != wordcount("`b17s_`b17v''") local ++b17bad
  * a mix-up of families or of main and subgroup bands cannot pass: the bands differ
  if strpos(" `b17f_`b17v'' ", " att_it ") > 0 {
    if mreldif(e(esband_att), e(esband_att_it)) == 0 local ++b17bad
  }
  if "`b17s_`b17v''" != "" {
    if mreldif(e(esband_att), e(esband_att_s0)) == 0 | mreldif(e(esband_att_s0), e(esband_att_s1)) == 0 local ++b17bad
  }
  * e(pwsgs) and e(iteffects): no band columns, same shape and values as without the option
  local b17pw
  local b17it
  cap local b17pw : colfullnames e(pwsgs)
  cap local b17it : colfullnames e(iteffects)
  if "`b17s_`b17v''" != "" {
    if "`b17pw'" != "estimate se t p lb`L' ub`L'" | "`b17pw'" != "`b17cpw'" | rowsof(e(pwsgs)) != rowsof(B17C_pw) | mreldif(e(pwsgs), B17C_pw) != 0 local ++b17bad
    local b17msg `b17msg'; pwsgs=[`b17pw']
  }
  if strpos("`b17o_`b17v''", "iteffects") > 0 {
    if "`b17it'" != "i onset caltime relyr estimate se p lb`L' ub`L' inwindow nobs w_att w_att_it w_att_i w_att_itime" | "`b17it'" != "`b17cit'" | rowsof(e(iteffects)) != rowsof(B17C_it) | mreldif(e(iteffects), B17C_it) != 0 local ++b17bad
    local b17msg `b17msg'; iteffects=[`b17it']
  }
  * B17c: the saved event-study data
  if "`b17v'" == "c" {
    local b17dmsg
    foreach d in ES:wdidmainresults ES_sg_0:wdidsgresults_0 ES_sg_1:wdidsgresults_1 {
      gettoken df dt : d, parse(":")
      local dt = substr("`dt'", 2, .)
      cap use "esband_b17_`df'.dta", clear
      if _rc != 0 {
        local b17dmsg `b17dmsg' `df':missing
        local ++b17bad
        continue
      }
      qui ds
      local b17dv `r(varlist)'
      cap ds *_sb
      local b17dsb = _rc == 0
      mata: st_numscalar("b17p", b17dat("`dt'", "lb95", "ub95"))
      local b17dmsg `b17dmsg' `df':[`b17dv'] problems=`=b17p'
      if "`b17dv'" != "estimate lb95 ub95 relyr rownamesvar postperiod" | `b17dsb' != 0 | b17p != 0 local ++b17bad
    }
    local b17msg `b17msg'; saved data`b17dmsg'
    local b17pf : dir . files "esband_b17_*"
    foreach f of local b17pf {
      cap erase "`f'"
    }
  }
  * B17e: the replay prints the same tables as the live run: the header first, the iteffects
  * block below it and before the main results
  if "`b17v'" == "e" {
    b17log esband_b17r.txt
    local b17rrc = `b17lrc'
    mata: st_numscalar("b17same", b17blk("esband_b17e.txt") == b17blk("esband_b17r.txt"))
    mata: st_numscalar("b17len", strlen(b17blk("esband_b17e.txt")))
    mata: st_numscalar("b17has", strpos(b17blk("esband_b17r.txt"), "lb90_sb") > 0 & strpos(b17blk("esband_b17r.txt"), "Main Results (Full Estimation Sample):") > 0 & strpos(b17blk("esband_b17r.txt"), "Results for Subgroup sg == 1:") > 0 & strpos(b17blk("esband_b17r.txt"), "Wooldid Estimation for Outcome") == 1 & strpos(b17blk("esband_b17r.txt"), char(10) + "Cohort-by-Relative-Period Effects:") > 0 & strpos(b17blk("esband_b17r.txt"), char(10) + "Cohort-by-Relative-Period Effects:") < strpos(b17blk("esband_b17r.txt"), "Main Results (Full Estimation Sample):"))
    local b17msg `b17msg'; replay rc=`b17rrc' same=`=b17same' length=`=b17len' tables present=`=b17has'
    if `b17rrc' != 0 | b17same != 1 | b17has != 1 local ++b17bad
    cap erase esband_b17e.txt
    cap erase esband_b17r.txt
  }
  di "B17`b17v' rc=`b17rc' families=[`e(esband_families)'] columns=[`: colfullnames e(wdidmainresults)'] `b17msg'"
  if `b17bad' != 0 {
    di as error "B17`b17v' FAIL: the band columns of the results tables are wrong (`b17bad' problem(s))"
    local ++fails
  }
  else di as result "B17`b17v' PASS: nine columns, every band cell the stored endpoint, the other cells missing, the rest of the table as without the option"
}
* B17f: no band is built, so every table keeps its seven columns
mkb
qui wooldid y unit t ttre, `B17P' att subgroups(sg) fastnose simultaneousbands
local b17fm : colfullnames e(wdidmainresults)
local b17f0 : colfullnames e(wdidsgresults_0)
local b17f1 : colfullnames e(wdidsgresults_1)
cap confirm matrix e(esband_att)
local b17fh = _rc == 0
di "B17f families=[`e(esband_families)'] band matrix=`b17fh' main=[`b17fm'] sg0=[`b17f0'] sg1=[`b17f1']"
local b17fw estimate se t p lb95 ub95 relyr
if "`e(esband_families)'" != "" | `b17fh' != 0 | "`b17fm'" != "`b17fw'" | "`b17f0'" != "`b17fw'" | "`b17f1'" != "`b17fw'" {
  di as error "B17f FAIL: a run on which no band is built must keep seven columns in every table"
  local ++fails
}
else di as result "B17f PASS: no band built, seven columns in the main and subgroup tables"

if `fails' == 0 di as result "ESBAND_ALL_PASS"
else di as error "ESBAND_FAILS=`fails'"
exit, clear

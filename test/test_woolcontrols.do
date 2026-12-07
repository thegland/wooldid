* test_woolcontrols.do - woolcontrols(varlist [, noabsorb]), Wooldridge's covariate terms: for
* each control x, i-by-x slopes on every level of i, t-by-x slopes on every period and, on every
* non-reference cohort-period cell, a slope on x less its weighted mean within the cell. The
* default absorbs all three term sets, except that under makecfxplots or a subgroups() variable
* that splits cells the cell slopes stay regressors (the fallback); noabsorb absorbs nothing and
* enters every term after controls().
* Run from test/: "<stata>" -e do test_woolcontrols.do -> expect WOOLCONTROLS_ALL_PASS
*
* The oracles are built here with regress and reghdfe on explicit columns, or are the true
* effects of noise-free outcomes; no wooldid code.
*   wc_imp   the imputation estimator: OLS of y on the untreated rows, the treated rows'
*            untreated outcomes predicted, each treated cell's effect the (weighted) mean of y
*            less the prediction. With cohort effects and cohort-by-x and period-by-x slopes it is
*            the woolcontrols() model exactly (every nuisance column is, inside a treated cell, a
*            combination of 1 and x, which the cell's own dummy and slope fit), with unit effects
*            only for a unit-level x.
*   wc_hand  the full-sample regression: a dummy and a slope on x per treated cell, i-by-x and
*            t-by-x slopes, all regressors; each cell's effect is its dummy plus its slope times the
*            cell's weighted mean of x on e(sample).
*   wc_hse   the same regression with the cell slopes on x de-meaned within the cell and the
*            i-by-x slopes listed before the t-by-x slopes, under a given variance; att is the
*            row-weighted mean of the cell dummies, its standard error by lincom.
*   wc_sgh   the same regression, unweighted; each treated row's effect is its cell's dummy plus
*            the cell's slope times the row's de-meaned x, averaged over the rows of a subgroup.
*   wc_kh    the numbers of i-by-x and t-by-x slopes the untreated rows cannot fit: reghdfe with
*            the t-by-x and i-by-x slopes (absorbing i, t and any fe()) omits o1 of the i-by-x
*            slopes and q1 of the t-by-x slopes on the untreated rows alone and o2 and q2 on all
*            rows with no cell term; o2 and q2 hold the one slope forced out because the i slopes
*            and the t slopes both sum to x, on whichever side reghdfe drops it, and every slope
*            the fixed effects span, and wc_kh's counts are o1 - o2 and q1 - q2. Inside a
*            treated cell the cell's dummy and slope fit every i, t, i-by-x and t-by-x column,
*            so those slopes rest on the untreated rows alone; an fe() finer than i is not fit
*            that way, and is used here only where it spans the slopes on all rows.
*
* W1  constant x, i the onset cohort, a balanced panel: under the default and noabsorb the
*     iteffects cells, att, att_it, att_itime and the att horizons equal wc_imp (1e-10)
* W2  the same with a time-varying x
* W3  pweights that vary within a unit, on an unbalanced panel: the same, weighted, and the
*     w_att-weighted mean of the iteffects rows is main:att (1e-12)
* W4  the de-meaning on the final sample: fe(id) with units of one row inside multi-row cells
*     (reghdfe drops them as singletons); in each mode the iteffects cells, att and att_it equal
*     wc_hand on e(sample) (1e-10), and so do the default's att, att_it and horizons without
*     iteffects
* W5  i finer than the onset cohort with fe(id), where the singleton prune leaves a cell one row:
*     both modes keep the cell - the same N and iteffects rows - and equal wc_hand (1e-10)
* W6  the modes agree: e(b) (1e-9) and the standard errors (1e-8) of the default equal
*     noabsorb's, and e(df_r) is the same, under cluster(id) and under robust with fe(id) (which
*     spans the i slopes of a time-constant x). With i finer than the onset cohort under
*     cluster(region), the default's att (1e-9), standard error (1e-8) and e(df_r) equal wc_hse's
*     and noabsorb's att equals it; noabsorb's covariance is degenerate on this design, so its
*     standard error is printed and not compared
* W7  poisson with two controls (the absorbed terms are split): the default and noabsorb agree on
*     e(b) (1e-8) and the standard errors (1e-6, ppmlhdfe's convergence)
* W8  the cell collapse: in each mode the default collapses (e(wdid_fcol) 1, e(wdid_fcskip)
*     empty) and equals nofastcollapse on e(b), e(V), the results table and the iteffects table
*     (1e-8): pweights and cluster(id) on an unbalanced panel; subgroups() nested in i;
*     subgroups() splitting cells under safety(off), where the default falls back; poisson
* W9  location and scale: woolcontrols(x), (x+100) and (10x-3) give the same results table in
*     each mode, with fe(id) and an event-study window (1e-8)
* W10 the inertness caution: with i the unit and a unit-level x no cell holds within-cell
*     variation; each mode names the control once and its att equals the imputation estimator
*     with unit effects and period-by-x slopes (1e-10). With i the onset cohort it stays silent
* W11 a design on which the absorbed slopes take a treated cell's dummy: the default stops r(322)
*     with the noabsorb hint, noabsorb runs without the hint, and noabsorb under bootstrap() and
*     randinf() completes every replication (a replication that lost the suboption would refit
*     the default layout and stop). The units treated at 2 have one untreated row each, so their
*     i-by-x slopes are not identified from the data; on the noise-free outcome, where every
*     unit has the same slope, noabsorb's att equals the true effect (1e-10)
* W12 refusals and spelling: fullabsorb, alone or with noabsorb, is an unknown suboption;
*     factor-variable and time-series operators; an unknown or shortened suboption; the names
*     interactivecontrols(), coarsecohortcontrols() and ccc_absorb(); the contreat() variable as a
*     control, named in full or abbreviated, under the default and noabsorb (r(198), the exact
*     text); woolc() is the abbreviation
* W13 W1's att from jwdid's group estimator and from hdidregress twfe, where available (1e-8)
* W14 the column order under noabsorb: the trending-covariate fixture with a fixed reference,
*     where each treated unit's only untreated row is its reference row, noise-free: noabsorb's
*     att equals the true effect (1e-10; listing the i-by-x slopes before the t-by-x slopes
*     drops a period slope and misses it), and the default stops r(322) with the hint
* W15 a control constant within every period, whose t-by-x slopes are spanned by the period
*     effects: in each mode att (1e-10), its standard error (1e-10 relative) and e(df_r) equal
*     wc_hse's, under robust and under cluster(unit)
* W16 the fallback reached by the default: subgroups() splitting cells under safety(off) - the
*     main and subgroup att rows of the default and noabsorb equal wc_sgh (1e-9) - and
*     makecfxplots with a continuous treatment - its plotted estimates and standard errors equal
*     noabsorb's (1e-8). In both, the default's verbose regression line carries the cell slopes
*     as regressors and not the t-by-x slopes; under subgroups() noabsorb's carries both
* W17 the order under noabsorb: in the verbose regression line every woolcontrols() term follows
*     the treated-cell dummies, the contreat() terms and controls(), in the order cell slopes,
*     t-by-x slopes, i-by-x slopes; and both slope sets enter whatever the data, for W15's
*     control (constant within every period) and for a unit-level control with i the unit
* W18 the caution on the cohort slopes noabsorb could not estimate: it names the control once,
*     with k equal to wc_kh's count and no period count (wc_kh's is 0), on the trending-covariate
*     fixture of W14 with a fixed reference (with and without noise; k is also the number of
*     treated units, each with one untreated row) and on W11's design (k is also the number of
*     treated units whose untreated rows hold one value of x). It stays silent, and wc_kh's
*     counts are 0, with i the onset cohort and a constant or a time-varying x, with i the unit
*     and a constant x, on the trending fixture under the pooled reference, with i finer than
*     the onset cohort, on W15's design, under poisson, and under fe(id) with a unit-level x
* W19 an inert control (region-level, with i the cohort by region) beside a live one: under
*     noabsorb and under the fallback (makecfxplots with cfxlattice()) the verbose regression
*     line's cell-slope term holds the live control's slope alone, the generic dropped-interaction
*     caution stays silent and the inertness caution names the inert control once; noabsorb's att
*     equals wc_imp with both controls' slopes (1e-10), and the fallback's e(b) equals noabsorb's
*     under the same options (1e-9)
* W20 a repeated control: woolcontrols(x x) and woolcontrols(xtv xt) (xt abbreviates xtv) give
*     e(b), e(V) and e(df_r) identical to woolcontrols(x) and woolcontrols(xtv), and the same
*     number of caution lines, by default, under noabsorb (both also with fe(id)) and under the
*     fallback
* W21 the same caution on the period slopes noabsorb could not estimate, with wc_kh's counts,
*     each also a count read off the data: the period wording on a control that the untreated
*     rows of two periods hold at one value, alone and as the first of two controls (the second
*     silent), and the wording for both counts on a control also constant on one treated
*     cohort's untreated rows; silent on an age-type control under fe(id) (the period and unit
*     effects span one period slope) and on W19's inert control
* Every needle is read from a named text log closed before it is searched. Runs compared to 1e-10
* or 1e-9 carry regtol(12): the absorbed slopes are solved iteratively, to reghdfe's tolerance.
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
do "../wooldidinstall/wooldid.ado"
global WCF 0

cap program drop wcres
program define wcres
  * wcres <tag> <ok> <detail>: one PASS or FAIL line per check
  args tag ok detail
  if `ok' == 1 di as result "`tag' PASS: `detail'"
  else {
    di as error "`tag' FAIL: `detail'"
    global WCF = $WCF + 1
  }
end

cap program drop wclog
program define wclog, rclass
  * wclog <logfile> <needle>: the number of lines of the closed log that hold the needle
  args lf needle
  tempname fh
  local found 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`needle'"') != 0 local found = `found' + 1
    file read `fh' line
  }
  file close `fh'
  return scalar found = `found'
end

cap program drop wcverb
program define wcverb, rclass
  * wcverb <logfile>: of the closed log's lines that begin "reghdfe " (verbose prints each
  * regression it runs), r(n) counts them, r(cs) those whose regressors (the text before " if ")
  * hold a cell-slope term (a cell factor at level 1 interacted with c.(x'), "#1.__...#c.("), and
  * r(ts) those whose regressors hold t-by-x slopes ("i.t#c.(")
  args lf
  tempname fh
  local n 0
  local cs 0
  local ts 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 8) == "reghdfe " {
      local ++n
      local p = strpos(`"`macval(line)'"', " if ")
      local pre = substr(`"`macval(line)'"', 1, `p')
      if regexm(`"`pre'"', "#1\.__[0-9A-F]+#c\.\(") local ++cs
      if strpos(`"`pre'"', "i.t#c.(") local ++ts
    }
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
  return scalar cs = `cs'
  return scalar ts = `ts'
end

cap program drop wc_main
program define wc_main
  * wc_main N T seed [o1 o2]: N units over periods 1..T; onset o1 (40% of the units) and o2
  * (25%), the rest never treated; x is unit-level, xtv varies over time; the effect grows with
  * exposure and varies with x. coh is the onset cohort (99 never), i2 cohort by region, isg
  * cohort by sg; d marks the treated rows
  args N T seed o1 o2
  if "`o1'" == "" local o1 3
  if "`o2'" == "" local o2 5
  clear
  set seed `seed'
  set sortseed `seed'
  qui set obs `N'
  qui gen long id = _n
  qui gen byte g = cond(id <= 0.4*`N', `o1', cond(id <= 0.65*`N', `o2', 0))
  qui gen double mu = cond(g == `o1', 1, cond(g == `o2', 0.5, 0))
  qui gen double x = mu + rnormal()
  qui gen double zeta = cond(g == `o1', 1, cond(g == `o2', -0.5, 0))
  qui gen double c = 0.4*(g == `o1') - 0.3*(g == `o2') + rnormal()
  qui gen int region = 1 + mod(id, 10)
  qui gen byte sg = 1 + (runiform() < .45)
  qui gen double wu = .5 + runiform()
  qui gen double dose = .5 + 2*runiform()
  qui expand `T'
  bysort id: gen int t = _n
  qui gen double xtv = x + 0.3*t*(g == `o1') + rnormal()
  qui gen byte d = g > 0 & t >= g
  qui gen double tau = 1 + 0.2*(t - g) + 0.3*(g == `o2')
  qui gen double e = rnormal()
  qui gen double y = c + 0.1*t + 0.3*sin(t) + zeta*x + 0.2*t*x + d*(tau + 0.5*(x - mu)) + e
  qui gen double ytv = c + 0.1*t + 0.3*sin(t) + zeta*xtv + 0.2*t*xtv + d*(tau + 0.5*(xtv - mu)) + e
  qui gen double ycount = rpoisson(exp(0.2*c + 0.05*t + 0.3*zeta*x + 0.05*t*x + d*(0.3 + 0.05*(t - g) + 0.2*(x - mu))))
  qui gen double pwv = wu*(.5 + runiform())
  qui gen double ttre = cond(g > 0, g, .)
  qui gen long coh = cond(g > 0, g, 99)
  qui gen long i2 = coh*100 + region
  qui gen long isg = coh*10 + sg
  drop mu zeta tau e
  sort id t
end

cap program drop wc_imp
program define wc_imp
  * wc_imp <y> <ivar> "<rhs>" <out> [wvar]: the imputation estimator (see the header). Leaves
  * matrix <out>, one row per treated (i, t) cell: i, t, effect, W (the cell's weight sum), onset
  args yv iv rhs out wv
  tempvar y0 te ww
  if "`wv'" == "" qui gen double `ww' = 1
  else qui gen double `ww' = `wv'
  qui reg `yv' `rhs' [aw=`ww'] if d == 0
  qui predict double `y0' if d == 1, xb
  qui gen double `te' = (`yv' - `y0')*`ww' if d == 1
  preserve
  qui keep if d == 1
  qui collapse (sum) te_=`te' W_=`ww' (first) g_=ttre, by(`iv' t)
  qui gen double eff_ = te_/W_
  mkmat `iv' t eff_ W_ g_, matrix(`out')
  restore
end

cap program drop wc_hand
program define wc_hand
  * wc_hand <y> <ivar> <x> <out> "<absorb>": the full-sample regression (see the header),
  * unweighted, absorb(<absorb>). Leaves matrix <out>: i, t, effect, W (rows in e(sample)), onset
  args yv iv xv out ab
  tempvar cell xz es
  qui egen long `cell' = group(`iv' t) if d == 1
  qui replace `cell' = 0 if `cell' == .
  qui gen double `xz' = `xv'*d
  qui reghdfe `yv' ib0.`cell' ib0.`cell'#c.`xz' i.`iv'#c.`xv' i.t#c.`xv', absorb(`ab') tol(1e-14)
  qui gen byte `es' = e(sample)
  qui sum `cell', meanonly
  local K = r(max)
  tempname R
  matrix `R' = J(1, 5, .)
  local n 0
  forval k = 1/`K' {
    qui count if `cell' == `k' & `es'
    if r(N) == 0 continue
    scalar wc_W = r(N)
    qui sum `xv' if `cell' == `k' & `es', meanonly
    scalar wc_xb = r(mean)
    qui sum `iv' if `cell' == `k', meanonly
    scalar wc_i = r(min)
    qui sum t if `cell' == `k', meanonly
    scalar wc_t = r(min)
    qui sum ttre if `cell' == `k', meanonly
    scalar wc_g = r(min)
    scalar wc_e = _b[`k'.`cell'] + _b[`k'.`cell'#c.`xz']*wc_xb
    local ++n
    if `n' == 1 matrix `R' = (wc_i, wc_t, wc_e, wc_W, wc_g)
    else matrix `R' = `R' \ (wc_i, wc_t, wc_e, wc_W, wc_g)
  }
  matrix `out' = `R'
end

cap program drop wc_hse
program define wc_hse, rclass
  * wc_hse <y> <ivar> <x> "<absorb>" "<vce>": the regression of the header, unweighted, on the
  * rows d marks as treated; r(att), r(se), r(df)
  args yv iv xv ab vv
  cap drop wcH_cell wcH_xm wcH_xp
  qui egen long wcH_cell = group(`iv' t) if d == 1
  qui replace wcH_cell = 0 if wcH_cell == .
  qui bysort wcH_cell: egen double wcH_xm = mean(`xv')
  qui gen double wcH_xp = cond(d == 1, `xv' - wcH_xm, 0)
  qui reghdfe `yv' ib0.wcH_cell ib0.wcH_cell#c.wcH_xp i.`iv'#c.`xv' i.t#c.`xv', absorb(`ab') `vv' tol(1e-14)
  local df = e(df_r)
  qui count if d == 1 & e(sample)
  local tot = r(N)
  qui levelsof wcH_cell if wcH_cell > 0 & e(sample), local(cl)
  local L 0
  foreach c of local cl {
    qui count if wcH_cell == `c' & e(sample)
    local L `L' + (`r(N)'/`tot')*`c'.wcH_cell
  }
  qui lincom `L'
  return scalar att = r(estimate)
  return scalar se = r(se)
  return scalar df = `df'
  drop wcH_cell wcH_xm wcH_xp
end

cap program drop wc_sgh
program define wc_sgh, rclass
  * wc_sgh <y> <ivar> <x> <sg>: the regression of the header, unweighted, absorb(<ivar> t);
  * r(att) the mean effect over the treated rows, r(s1) and r(s2) over those with <sg> 1 and 2
  args yv iv xv sv
  cap drop wcS_cell wcS_xm wcS_xp wcS_eff
  qui egen long wcS_cell = group(`iv' t) if d == 1
  qui replace wcS_cell = 0 if wcS_cell == .
  qui bysort wcS_cell: egen double wcS_xm = mean(`xv')
  qui gen double wcS_xp = cond(d == 1, `xv' - wcS_xm, 0)
  qui reghdfe `yv' ib0.wcS_cell ib0.wcS_cell#c.wcS_xp i.`iv'#c.`xv' i.t#c.`xv', absorb(`iv' t) tol(1e-14)
  qui gen double wcS_eff = .
  qui levelsof wcS_cell if wcS_cell > 0, local(cl)
  foreach c of local cl {
    qui replace wcS_eff = _b[`c'.wcS_cell] + _b[`c'.wcS_cell#c.wcS_xp]*wcS_xp if wcS_cell == `c'
  }
  qui sum wcS_eff if d == 1, meanonly
  return scalar att = r(mean)
  forval s = 1/2 {
    qui sum wcS_eff if d == 1 & `sv' == `s', meanonly
    return scalar s`s' = r(mean)
  }
  drop wcS_cell wcS_xm wcS_xp wcS_eff
  sort id t
end

cap program drop wc_kh
program define wc_kh, rclass
  * wc_kh <y> <ivar> <x> <untreated flag> [fe ["<controls>"]]: r(k) = o1 - o2 and r(p) = q1 - q2
  * (see the header) for the control x, of the controls listed (x alone by default): every
  * control's t-by-x slopes are listed before every control's i-by-x slopes
  args yv iv xv uf fev xl
  if `"`xl'"' == "" local xl `xv'
  qui reghdfe `yv' i.t#c.(`xl') i.`iv'#c.(`xl') if `uf', absorb(`iv' t `fev') keepsingletons tol(1e-14)
  local o1 0
  local q1 0
  foreach c in `: colnames e(b)' {
    if regexm("`c'", "^[0-9]+[bno]*\.`iv'#co\.`xv'$") local ++o1
    if regexm("`c'", "^[0-9]+[bno]*\.t#co\.`xv'$") local ++q1
  }
  qui reghdfe `yv' i.t#c.(`xl') i.`iv'#c.(`xl'), absorb(`iv' t `fev') keepsingletons tol(1e-14)
  local o2 0
  local q2 0
  foreach c in `: colnames e(b)' {
    if regexm("`c'", "^[0-9]+[bno]*\.`iv'#co\.`xv'$") local ++o2
    if regexm("`c'", "^[0-9]+[bno]*\.t#co\.`xv'$") local ++q2
  }
  return scalar k = `o1' - `o2'
  return scalar p = `q1' - `q2'
end

cap program drop wc_cl
program define wc_cl
  * wc_cl <tag> <k wanted> <p wanted> <extra> <control> : <wooldid arguments>: runs wooldid with
  * a text log. PASS when rc is 0, <extra> (a check computed by the caller) is 1 and, with k and
  * p wanted 0, no slope caution prints, else exactly one, naming <control>, in the wording for
  * k > 0 and p > 0, k > 0 alone or p > 0 alone, with those counts; every line that begins
  * "Caution: woolcontrols() could not estimate" must be one of the three wordings
  gettoken tag 0 : 0
  gettoken kw 0 : 0
  gettoken pw 0 : 0
  gettoken ex 0 : 0
  gettoken xn 0 : 0
  gettoken colon 0 : 0, parse(":")
  cap erase wc_w18.txt
  qui log using wc_w18.txt, text replace name(wcw18)
  cap noi wooldid `0'
  local rc = _rc
  qui log close wcw18
  tempname fh
  local n 0
  local na 0
  local k 0
  local p 0
  local nm
  file open `fh' using "wc_w18.txt", read text
  file read `fh' line
  while r(eof) == 0 {
    if regexm(`"`macval(line)'"', "^Caution: woolcontrols\(\) could not estimate the cohort slope on ([^ ]+) for ([0-9]+) cohort\(s\) or the period slope for ([0-9]+) period\(s\); effects for those cohorts and periods depend on which slopes Stata omitted\.$") {
      local ++n
      local nm = regexs(1)
      local k = real(regexs(2))
      local p = real(regexs(3))
    }
    if regexm(`"`macval(line)'"', "^Caution: woolcontrols\(\) could not estimate the cohort slope on ([^ ]+) for ([0-9]+) cohort\(s\); effects for those cohorts depend on which slopes Stata omitted\.$") {
      local ++n
      local nm = regexs(1)
      local k = real(regexs(2))
    }
    if regexm(`"`macval(line)'"', "^Caution: woolcontrols\(\) could not estimate the period slope on ([^ ]+) for ([0-9]+) period\(s\); effects for those periods depend on which slopes Stata omitted\.$") {
      local ++n
      local nm = regexs(1)
      local p = real(regexs(2))
    }
    if substr(`"`macval(line)'"', 1, 43) == "Caution: woolcontrols() could not estimate " local ++na
    file read `fh' line
  }
  file close `fh'
  cap erase wc_w18.txt
  if `kw' == 0 & `pw' == 0 local ok = `rc' == 0 & `ex' == 1 & `na' == 0
  else local ok = `rc' == 0 & `ex' == 1 & `n' == 1 & `na' == 1 & `k' == `kw' & `p' == `pw' & "`nm'" == "`xn'"
  local want = cond(`kw' == 0 & `pw' == 0, "none", "one naming `xn' with k `kw' and p `pw'")
  wcres "`tag'" `ok' "rc `rc', cautions `na' (`n' in a known wording), k `k' p `p' on [`nm'] (want rc 0, `want'), the caller's check `ex' (want 1)"
end

cap program drop wcord
program define wcord, rclass
  * wcord <logfile> <control> <ivar>: in the regressors (the text before " if ") of the closed
  * log's first line that begins "reghdfe ": r(pc) the position of the controls() term
  * " <control> ", r(pd) the last position of "dose" (0 when absent), r(ps) the position of the
  * first cell-slope term, r(pt) of the first "i.t#c.(" and r(pi) of the first "i.<ivar>#c.("
  args lf cv iv
  tempname fh
  local pre
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 8) == "reghdfe " & `"`pre'"' == "" {
      local p = strpos(`"`macval(line)'"', " if ")
      local pre = substr(`"`macval(line)'"', 1, `p')
    }
    file read `fh' line
  }
  file close `fh'
  local ps 0
  if regexm(`"`pre'"', "(i\.__[0-9A-F]+#i\.__[0-9A-F]+#1\.__[0-9A-F]+#c\.\()") {
    local m = regexs(1)
    local ps = strpos(`"`pre'"', "`m'")
  }
  return scalar pc = strpos(`"`pre'"', " `cv' ")
  return scalar pd = strrpos(`"`pre'"', "dose")
  return scalar ps = `ps'
  return scalar pt = strpos(`"`pre'"', "i.t#c.(")
  return scalar pi = strpos(`"`pre'"', "i.`iv'#c.(")
end

mata:
// e(iteffects) against the oracle matrix O (i, t, effect, W, onset): the largest |estimate - effect|,
// missing when the row counts differ or a cell is unmatched or matched twice
real scalar wc_cells(string scalar O)
{
    real matrix G, C
    string colvector cs
    real scalar r, k, ci, ct, ce, d, hit
    G = st_matrix("e(iteffects)")
    C = st_matrix(O)
    if (rows(G) == 0 | rows(C) == 0 | rows(G) != rows(C)) return(.)
    cs = st_matrixcolstripe("e(iteffects)")[., 2]
    ci = selectindex(cs :== "i")
    ct = selectindex(cs :== "caltime")
    ce = selectindex(cs :== "estimate")
    d = 0
    for (k = 1; k <= rows(C); k++) {
        hit = 0
        for (r = 1; r <= rows(G); r++) {
            if (G[r, ci] == C[k, 1] & G[r, ct] == C[k, 2]) {
                hit++
                d = max((d, abs(G[r, ce] - C[k, 3])))
            }
        }
        if (hit != 1) return(.)
    }
    return(d)
}
// the oracle's att, att_it and att_itime (those the run reports) and att horizons 0..H-1 against
// e(wdidmainresults) and e(b_es_att): the largest absolute difference, missing when main:att or a
// horizon is absent
real scalar wc_aggs(string scalar O, real scalar H)
{
    real matrix C, M, B
    string matrix rs, bs
    real scalar d, r, att, attit, attitime, h, j, v, found
    real colvector sel, il, jj
    C = st_matrix(O)
    M = st_matrix("e(wdidmainresults)")
    if (rows(M) == 0 | rows(C) == 0) return(.)
    rs = st_matrixrowstripe("e(wdidmainresults)")
    att = sum(C[., 3] :* C[., 4]) / sum(C[., 4])
    attit = mean(C[., 3])
    il = uniqrows(C[., 1])
    attitime = 0
    for (j = 1; j <= rows(il); j++) attitime = attitime + mean(select(C[., 3], C[., 1] :== il[j])) / rows(il)
    d = 0
    found = 0
    for (r = 1; r <= rows(M); r++) {
        if (rs[r, 1] != "main") continue
        if (rs[r, 2] == "att") {
            d = max((d, abs(M[r, 1] - att)))
            found = 1
        }
        if (rs[r, 2] == "att_it") d = max((d, abs(M[r, 1] - attit)))
        if (rs[r, 2] == "att_itime") d = max((d, abs(M[r, 1] - attitime)))
    }
    if (found == 0) return(.)
    if (H > 0) {
        B = st_matrix("e(b_es_att)")
        if (cols(B) == 0) return(.)
        bs = st_matrixcolstripe("e(b_es_att)")
        for (h = 0; h < H; h++) {
            sel = (C[., 2] - C[., 5]) :== h
            if (sum(sel) == 0) return(.)
            v = sum(select(C[., 3] :* C[., 4], sel)) / sum(select(C[., 4], sel))
            jj = selectindex(bs[., 2] :== "post" + strofreal(h))
            if (rows(jj) != 1) return(.)
            d = max((d, abs(B[1, jj[1]] - v)))
        }
    }
    return(d)
}
// the w_att-weighted mean of the iteffects estimates less main:att
real scalar wc_watt()
{
    real matrix G, M
    string colvector cs
    real scalar ce, cw
    real colvector r
    G = st_matrix("e(iteffects)")
    M = st_matrix("e(wdidmainresults)")
    if (rows(G) == 0 | rows(M) == 0) return(.)
    cs = st_matrixcolstripe("e(iteffects)")[., 2]
    ce = selectindex(cs :== "estimate")
    cw = selectindex(cs :== "w_att")
    r = selectindex((st_matrixrowstripe("e(wdidmainresults)")[., 1] :== "main") :& (st_matrixrowstripe("e(wdidmainresults)")[., 2] :== "att"))
    if (rows(r) != 1) return(.)
    return(abs(sum(G[., ce] :* G[., cw]) / sum(G[., cw]) - M[r[1], 1]))
}
// the largest relative difference of the square roots of two covariance diagonals
real scalar wc_sediff(string scalar A, string scalar B)
{
    real colvector a, b
    a = sqrt(diagonal(st_matrix(A)))
    b = sqrt(diagonal(st_matrix(B)))
    if (rows(a) == 0 | rows(a) != rows(b) | hasmissing(a) | hasmissing(b)) return(.)
    return(max(abs(a :/ b :- 1)))
}
end

* ============================== W1, W2: the imputation oracle ==============================
foreach leg in "W1 y x" "W2 ytv xtv" {
  local tag : word 1 of `leg'
  local yv : word 2 of `leg'
  local xv : word 3 of `leg'
  wc_main 600 6 101
  wc_imp `yv' coh "i.coh i.t i.coh#c.`xv' i.t#c.`xv'" WCO
  foreach m in "" ", noabsorb" {
    local mn = cond("`m'" == "", "default", "noabsorb")
    cap qui wooldid `yv' coh t ttre, att att_it att_itime espostlength(4) iteffects regtol(12) woolcontrols(`xv'`m')
    local rc = _rc
    local dc .
    local da .
    if `rc' == 0 {
      mata: st_local("dc", strofreal(wc_cells("WCO"), "%9.2e"))
      mata: st_local("da", strofreal(wc_aggs("WCO", 4), "%9.2e"))
    }
    wcres "`tag' `mn'" `=`rc' == 0 & `dc' < 1e-10 & `da' < 1e-10' "rc `rc', iteffects cells vs imputation `dc', att/att_it/att_itime/horizons `da' (want < 1e-10)"
  }
}

* ============================== W3: weights that vary within a unit, gaps ==============================
wc_main 600 6 202
set seed 2023
qui drop if runiform() < .1
wc_imp y coh "i.coh i.t i.coh#c.x i.t#c.x" WCO pwv
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  cap qui wooldid y coh t ttre [pw=pwv], att att_it att_itime espostlength(4) iteffects regtol(12) woolcontrols(x`m')
  local rc = _rc
  local dc .
  local da .
  local dw .
  if `rc' == 0 {
    mata: st_local("dc", strofreal(wc_cells("WCO"), "%9.2e"))
    mata: st_local("da", strofreal(wc_aggs("WCO", 4), "%9.2e"))
    mata: st_local("dw", strofreal(wc_watt(), "%9.2e"))
  }
  wcres "W3 `mn'" `=`rc' == 0 & `dc' < 1e-10 & `da' < 1e-10 & `dw' < 1e-12' "rc `rc', cells `dc', aggregates `da' (want < 1e-10), w_att mean of the rows less att `dw' (want < 1e-12)"
}

* ============================== W4: de-meaning on the final sample ==============================
wc_main 300 6 303
qui gen byte keep1 = 1
qui replace keep1 = (t == 4) if inrange(id, 1, 12)
qui replace keep1 = (t == 6) if inrange(id, 121, 126)
qui keep if keep1
wc_hand y coh x WCO "id t"
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  cap qui wooldid y coh t ttre, att att_it espostlength(4) iteffects fe(id) regtol(12) woolcontrols(x`m')
  local rc = _rc
  local dc .
  local da .
  local nn .
  if `rc' == 0 local nn = e(N)
  if `rc' == 0 {
    mata: st_local("dc", strofreal(wc_cells("WCO"), "%9.2e"))
    mata: st_local("da", strofreal(wc_aggs("WCO", 4), "%9.2e"))
  }
  wcres "W4 `mn'" `=`rc' == 0 & `dc' < 1e-10 & `da' < 1e-10' "rc `rc', N `nn', iteffects cells vs the regression on e(sample) `dc', aggregates `da' (want < 1e-10)"
}
* the default without iteffects: its absorbed cell slopes are refit on the final sample all the same
cap qui wooldid y coh t ttre, att att_it espostlength(4) fe(id) regtol(12) woolcontrols(x)
local rc = _rc
local da .
local nn .
if `rc' == 0 {
  local nn = e(N)
  mata: st_local("da", strofreal(wc_aggs("WCO", 4), "%9.2e"))
}
wcres "W4 default without iteffects" `=`rc' == 0 & `da' < 1e-10' "rc `rc', N `nn', aggregates vs the regression on e(sample) `da' (want < 1e-10)"

* ============================== W5: a cell pruned to one row ==============================
wc_main 300 6 808
qui replace region = 99 if inlist(id, 1, 2)
qui replace i2 = coh*100 + region
qui drop if id == 1 & t != 4
wc_hand y i2 x WCO "id t"
local w5n
local w5r
local w5a
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  cap qui wooldid y i2 t ttre, att att_it espostlength(3) iteffects fe(id) regtol(12) woolcontrols(x`m')
  local rc = _rc
  local dc .
  local da .
  local nn .
  local nr .
  if `rc' == 0 {
    local nn = e(N)
    local nr = rowsof(e(iteffects))
    mata: st_local("dc", strofreal(wc_cells("WCO"), "%9.2e"))
    mata: st_local("da", strofreal(wc_aggs("WCO", 3), "%9.2e"))
  }
  local w5n `w5n' `nn'
  local w5r `w5r' `nr'
  wcres "W5 `mn'" `=`rc' == 0 & `dc' < 1e-10 & `da' < 1e-10 & `nr' == rowsof(WCO)' "rc `rc', N `nn', iteffects rows `nr' (oracle cells `=rowsof(WCO)'), cells `dc', aggregates `da' (want < 1e-10)"
}
tokenize `w5n'
wcres "W5 same N" `=`1' == `2' & `1' < .' "N default/noabsorb = `w5n'"

* ============================== W6: the modes agree ==============================
foreach leg in "cl coh cluster(id)" "fe coh robust_fe(id)" "fine i2 cluster(region)" {
  local lab : word 1 of `leg'
  local iv : word 2 of `leg'
  local vv : word 3 of `leg'
  local vv : subinstr local vv "robust_" ""
  wc_main 600 6 101
  local k 0
  foreach m in "" ", noabsorb" {
    local ++k
    cap matrix drop WB`k' WV`k' WM`k'
    cap qui wooldid y `iv' t ttre, att att_it espostlength(4) regtol(12) `vv' woolcontrols(x`m')
    local rc`k' = _rc
    local df`k' = cond(_rc == 0, e(df_r), .)
    if _rc == 0 {
      matrix WB`k' = e(b)
      matrix WV`k' = e(V)
      matrix WM`k' = e(wdidmainresults)
    }
  }
  if "`lab'" != "fine" {
    local db .
    local ds .
    if `rc1' == 0 & `rc2' == 0 {
      local db = string(mreldif(WB1, WB2), "%9.2e")
      mata: st_local("ds", strofreal(wc_sediff("WV1", "WV2"), "%9.2e"))
    }
    wcres "W6 `lab' default" `=`rc1' == 0 & `rc2' == 0 & `db' < 1e-9 & `ds' < 1e-8 & `df1' == `df2'' "rc `rc1'/`rc2', vs noabsorb: b `db' (want < 1e-9), se `ds' (want < 1e-8), df_r `df1' vs `df2'"
  }
  else {
    wc_hse y i2 x "i2 t" "cluster(region)"
    local ha = r(att)
    local hs = r(se)
    local hd = r(df)
    local a1 .
    local s1 .
    local a2 .
    local s2 .
    if `rc1' == 0 {
      local a1 = WM1[rownumb(WM1, "main:att"), 1]
      local s1 = WM1[rownumb(WM1, "main:att"), 2]
    }
    if `rc2' == 0 {
      local a2 = WM2[rownumb(WM2, "main:att"), 1]
      local s2 = WM2[rownumb(WM2, "main:att"), 2]
    }
    wcres "W6 fine default" `=`rc1' == 0 & abs(`a1' - `ha') < 1e-9 & abs(`s1'/`hs' - 1) < 1e-8 & `df1' == `hd'' "rc `rc1', vs the hand regression: att `=string(`a1' - `ha', "%9.2e")' (want < 1e-9), se `=string(`s1'/`hs' - 1, "%9.2e")' relative (want < 1e-8; hand se `=string(`hs', "%16.12f")'), df_r `df1' vs `hd'"
    wcres "W6 fine noabsorb att" `=`rc2' == 0 & abs(`a2' - `ha') < 1e-9' "rc `rc2', att vs the hand regression `=string(`a2' - `ha', "%9.2e")' (want < 1e-9); its se `s2' is not compared"
  }
}

* ============================== W7: poisson, two controls ==============================
wc_main 600 6 101
local k 0
foreach m in "" ", noabsorb" {
  local ++k
  cap matrix drop WB`k' WV`k'
  cap qui wooldid ycount coh t ttre, att att_it espostlength(4) poisson cluster(id) woolcontrols(x xtv`m')
  local rc`k' = _rc
  if _rc == 0 {
    matrix WB`k' = e(b)
    matrix WV`k' = e(V)
  }
}
local db .
local ds .
if `rc1' == 0 & `rc2' == 0 {
  local db = string(mreldif(WB1, WB2), "%9.2e")
  mata: st_local("ds", strofreal(wc_sediff("WV1", "WV2"), "%9.2e"))
}
wcres "W7 default" `=`rc1' == 0 & `rc2' == 0 & `db' < 1e-8 & `ds' < 1e-6' "rc `rc1'/`rc2', vs noabsorb: b `db' (want < 1e-8), se `ds' (want < 1e-6)"

* ============================== W8: the cell collapse ==============================
foreach leg in "pw" "sgnest" "sgsplit" "pois" {
  foreach m in "" ", noabsorb" {
    local mn = cond("`m'" == "", "default", "noabsorb")
    wc_main 600 6 404
    if "`leg'" == "pw" {
      set seed 4041
      qui drop if runiform() < .1
      local cmd y coh t ttre [pw=pwv], att att_it espostlength(3) iteffects cluster(id) woolcontrols(x`m')
    }
    if "`leg'" == "sgnest" local cmd y isg t ttre, att espostlength(2) subgroups(sg) woolcontrols(x`m')
    if "`leg'" == "sgsplit" local cmd y coh t ttre, att espostlength(2) subgroups(sg) safety(off) woolcontrols(x`m')
    if "`leg'" == "pois" local cmd ycount coh t ttre, att att_it espostlength(3) iteffects poisson woolcontrols(x`m')
    local hasite = strpos("`cmd'", "iteffects") > 0
    tempfile w8d
    qui save `w8d'
    cap matrix drop CB CV CM CI
    cap qui wooldid `cmd'
    local rc = _rc
    local fc = e(wdid_fcol)
    local fs "`e(wdid_fcskip)'"
    if `rc' == 0 {
      matrix CB = e(b)
      matrix CV = e(V)
      matrix CM = e(wdidmainresults)
      if `hasite' matrix CI = e(iteffects)
    }
    use `w8d', clear
    cap qui wooldid `cmd' nofastcollapse
    local rcu = _rc
    local dd .
    if `rc' == 0 & `rcu' == 0 {
      local dd = max(mreldif(CB, e(b)), mreldif(CV, e(V)), mreldif(CM, e(wdidmainresults)))
      if `hasite' local dd = max(`dd', mreldif(CI, e(iteffects)))
      local dd = string(`dd', "%9.2e")
    }
    wcres "W8 `leg' `mn'" `=`rc' == 0 & `rcu' == 0 & "`fc'" == "1" & "`fs'" == "" & `dd' < 1e-8' "rc `rc'/`rcu', e(wdid_fcol) `fc' (want 1), e(wdid_fcskip) [`fs'] (want empty), worst mreldif vs nofastcollapse `dd' (want < 1e-8)"
  }
}

* ============================== W9: location and scale ==============================
wc_main 300 8 925 4 6
qui gen double xs = x + 100
qui gen double x10 = 10*x - 3
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  local k 0
  foreach v in x xs x10 {
    local ++k
    cap matrix drop LM`k'
    cap qui wooldid y coh t ttre, att att_it fe(id) cluster(id) esprelength(2) espostlength(2) regtol(12) woolcontrols(`v'`m')
    local rl`k' = _rc
    if _rc == 0 matrix LM`k' = e(wdidmainresults)
  }
  local d2 .
  local d3 .
  if `rl1' == 0 & `rl2' == 0 & `rl3' == 0 {
    local d2 = string(mreldif(LM2, LM1), "%9.2e")
    local d3 = string(mreldif(LM3, LM1), "%9.2e")
  }
  wcres "W9 `mn'" `=`rl1' == 0 & `rl2' == 0 & `rl3' == 0 & `d2' < 1e-8 & `d3' < 1e-8' "rc `rl1'/`rl2'/`rl3', x+100 vs x `d2', 10x-3 vs x `d3' (want < 1e-8)"
}

* ============================== W10: the inertness caution ==============================
local w10n "Caution: the woolcontrols() control x does not vary within any treated cohort-period cell, so it adds no cell slope terms."
* the imputation estimator with unit effects and period-by-x slopes (x is constant within a unit,
* so its i-by-x slopes are spanned by the unit effects)
wc_main 200 6 101
qui reg y i.id i.t i.t#c.x if d == 0
qui predict double y0 if d == 1, xb
qui gen double te = y - y0 if d == 1
qui sum te if d == 1
local w10i = r(mean)
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  wc_main 200 6 101
  cap erase wc_w10.txt
  qui log using wc_w10.txt, text replace name(wcw10)
  cap noi wooldid y id t ttre, att woolcontrols(x`m')
  local rc = _rc
  qui log close wcw10
  wclog wc_w10.txt "`w10n'"
  local hc = r(found)
  cap erase wc_w10.txt
  local a .
  if `rc' == 0 local a = e(wdidmainresults)[1,1]
  wcres "W10 unit-level i `mn'" `=`rc' == 0 & `hc' == 1 & abs(`a' - `w10i') < 1e-10' "rc `rc', caution naming x printed `hc' time(s) (want rc 0, once), att vs imputation `=string(`a' - `w10i', "%9.2e")' (want < 1e-10)"
}
wc_main 200 6 101
cap erase wc_w10.txt
qui log using wc_w10.txt, text replace name(wcw10)
cap noi wooldid y coh t ttre, att woolcontrols(x)
local rc = _rc
qui log close wcw10
wclog wc_w10.txt "does not vary within any treated cohort-period cell"
local hc = r(found)
cap erase wc_w10.txt
wcres "W10 onset-cohort i default" `=`rc' == 0 & `hc' == 0' "rc `rc', inertness caution printed `hc' time(s) (want rc 0, none)"

* ============================== W11: the absorbed slopes take a cell dummy ==============================
cap program drop wc_fine
program define wc_fine
  * wc_fine [nz]: the outcome carries nz times the noise term (default 1)
  args nz
  if "`nz'" == "" local nz 1
  clear
  set seed 7
  set sortseed 7
  qui set obs 40
  qui gen long id = _n
  qui gen g = cond(id <= 5, 2, cond(id <= 15, 4, 0))
  qui expand 6
  bysort id: gen t = _n
  qui gen byte d = (g > 0 & t >= g)
  qui gen double x = rnormal() + 0.2*t
  qui replace x = 1.5 if id == 6 & t < 4
  qui gen double e = rnormal()
  qui gen double y = 0.5*id/40 + 0.1*t + 0.7*x + d*(1 + 0.3*x) + `nz'*e
  qui gen ttre = cond(g > 0, g, .)
end
* i is the unit; the units treated at 2 have one untreated row each (see the header)
local w11n "Error: a treated cohort-period dummy coefficient was dropped for multicollinearity; with woolcontrols(), the noabsorb suboption may avoid this."
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  wc_fine
  cap erase wc_w11.txt
  qui log using wc_w11.txt, text replace name(wcw11)
  cap noi wooldid y id t ttre, att woolcontrols(x`m')
  local rc = _rc
  qui log close wcw11
  wclog wc_w11.txt "`w11n'"
  local hc = r(found)
  cap erase wc_w11.txt
  local a .
  if `rc' == 0 local a = e(wdidmainresults)[1,1]
  if "`mn'" == "noabsorb" wcres "W11 `mn'" `=`rc' == 0 & `a' < . & `hc' == 0' "rc `rc', att `a', the hint printed `hc' time(s) (want rc 0, an estimate, no hint)"
  else wcres "W11 `mn'" `=`rc' == 322 & `hc' == 1' "rc `rc', the noabsorb hint printed `hc' time(s) (want rc 322, once)"
}
* the noise-free outcome: the true att is the mean of 1 + 0.3x over the treated rows
wc_fine 0
qui sum x if d == 1
local w11t = 1 + 0.3*r(mean)
cap qui wooldid y id t ttre, att woolcontrols(x, noabsorb)
local rc = _rc
local a .
if `rc' == 0 local a = e(wdidmainresults)[1,1]
wcres "W11 noabsorb noise-free" `=`rc' == 0 & abs(`a' - `w11t') < 1e-10' "rc `rc', att `=string(`a', "%16.12f")' vs the true `=string(`w11t', "%16.12f")' (want within 1e-10)"
wc_fine
cap qui wooldid y id t ttre, att cluster(id) woolcontrols(x, noabsorb) bootstrap(standard) reps(10) rseed(11)
local rc = _rc
local bc = cond(`rc' == 0, e(boot_completed), .)
local bf = cond(`rc' == 0, e(boot_failed), .)
wcres "W11 noabsorb bootstrap" `=`rc' == 0 & `bc' == 10' "rc `rc', replications completed `bc', failed `bf' (want rc 0, 10 completed)"
wc_fine
cap qui wooldid y id t ttre, att cluster(id) woolcontrols(x, noabsorb) randinf(shuffle) reps(10) rseed(11)
local rc = _rc
local rcm = cond(`rc' == 0, e(ri_completed), .)
local rf = cond(`rc' == 0, e(ri_failed), .)
wcres "W11 noabsorb randinf" `=`rc' == 0 & `rcm' == 10' "rc `rc', rerandomizations completed `rcm', failed `rf' (want rc 0, 10 completed)"

* ============================== W12: refusals and spelling ==============================
* each entry: tag | the command's options | the return code wanted | the needle
local w12_1 "fullabsorb|att woolcontrols(x, fullabsorb)|198|option fullabsorb not allowed"
local w12_2 "both|att woolcontrols(x, noabsorb fullabsorb)|198|option fullabsorb not allowed"
local w12_3 "factor|att woolcontrols(i.region)|101|factor-variable and time-series operators not allowed"
local w12_4 "lag|att woolcontrols(L.x)|101|factor-variable and time-series operators not allowed"
local w12_5 "unknown|att woolcontrols(x, foo)|198|option foo not allowed"
local w12_6 "short|att woolcontrols(x, noabs)|198|option noabs not allowed"
local w12_7 "oldic|att interactivecontrols(x)|198|option interactivecontrols() not allowed"
local w12_8 "oldccc|att coarsecohortcontrols(c.x)|198|option coarsecohortcontrols() not allowed"
local w12_9 "oldabs|att ccc_absorb(x)|198|option ccc_absorb() not allowed"
local w12_10 "dose|att contreat(dose) contreatcontrols(basic) woolcontrols(dose x)|198|Error: the continuous treatment variable dose cannot also be specified in woolcontrols()."
local w12_11 "dose abbreviated|att contreat(dose) contreatcontrols(basic) woolcontrols(x dos, noabsorb)|198|Error: the continuous treatment variable dose cannot also be specified in woolcontrols()."
forval k = 1/11 {
  tokenize `"`w12_`k''"', parse("|")
  local tag `1'
  local opts `3'
  local want `5'
  local needle `7'
  wc_main 300 6 505
  cap erase wc_w12.txt
  qui log using wc_w12.txt, text replace name(wcw12)
  cap noi wooldid y coh t ttre, `opts'
  local rc = _rc
  qui log close wcw12
  wclog wc_w12.txt "`needle'"
  local hc = r(found)
  cap erase wc_w12.txt
  wcres "W12 `tag'" `=`rc' == `want' & `hc' >= 1' "rc `rc' (want `want'), message found `hc' (want >= 1)"
}
* woolc() is the abbreviation
wc_main 300 6 505
cap qui wooldid y coh t ttre, att att_it woolcontrols(x, noabsorb)
local rc1 = _rc
cap matrix drop AB1
if `rc1' == 0 matrix AB1 = e(b)
wc_main 300 6 505
cap qui wooldid y coh t ttre, att att_it woolc(x, noabsorb)
local rc2 = _rc
local db .
if `rc1' == 0 & `rc2' == 0 local db = mreldif(AB1, e(b))
wcres "W12 woolc()" `=`rc1' == 0 & `rc2' == 0 & `db' == 0' "rc `rc1'/`rc2', mreldif vs the full spelling `db' (want 0)"

* ============================== W13: jwdid and hdidregress, where available ==============================
* W1's panel with the constant x: jwdid's group estimator (not-yet-treated controls) and Stata's
* hdidregress twfe with the control give woolcontrols(x)'s att. Each runs only where the command
* exists; a missing one prints a SKIP line and counts as neither a pass nor a failure
wc_main 600 6 101
cap qui wooldid y coh t ttre, att regtol(12) woolcontrols(x)
local rcw = _rc
local aw .
if `rcw' == 0 local aw = e(wdidmainresults)[1,1]
cap which jwdid
if _rc di as text "W13 jwdid SKIP: jwdid is not installed"
else {
  cap qui jwdid y x, ivar(id) tvar(t) gvar(g) group
  local rcj = _rc
  local aj .
  if `rcj' == 0 {
    cap qui estat simple
    if _rc == 0 local aj = r(b)[1,1]
  }
  wcres "W13 jwdid" `=`rcw' == 0 & `rcj' == 0 & abs(`aw' - `aj') < 1e-8' "rc `rcw'/`rcj', att wooldid `aw', jwdid `aj' (want within 1e-8)"
}
cap which hdidregress
if _rc di as text "W13 hdidregress SKIP: hdidregress is not available"
else {
  cap qui hdidregress twfe (y x) (d), group(id) time(t)
  local rch = _rc
  local ah .
  if `rch' == 0 {
    cap qui estat aggregation
    if _rc == 0 local ah = r(b)[1,1]
  }
  wcres "W13 hdidregress" `=`rcw' == 0 & `rch' == 0 & abs(`aw' - `ah') < 1e-8' "rc `rcw'/`rch', att wooldid `aw', hdidregress twfe `ah' (want within 1e-8)"
}

* ============================== W14: the column order under noabsorb ==============================
cap program drop wc_trend
program define wc_trend
  * wc_trend nz: 120 units, onsets 5/8/never (40 each), 10 periods, a covariate trending with t and
  * a common slope 0.3t on it; the effect tau = 1 + 0.2(x - xb) on the treated rows; nz times the
  * noise term
  args nz
  clear
  set seed 777
  set sortseed 777
  qui set obs 120
  qui gen i = _n
  qui gen ttre = cond(i<=40, 5, cond(i<=80, 8, .))
  qui gen double ai = rnormal()
  qui gen double xb = rnormal()
  qui expand 10
  bysort i: gen t = _n
  qui gen double x = xb + 0.3*t + 0.5*rnormal()
  qui gen byte post = t >= ttre & ttre < .
  qui gen double e = rnormal(0,0.5)
  qui gen double tau = post*(1.0 + 0.2*(x - xb))
  qui gen double y = 1 + ai + 0.2*t + 0.3*t*x + tau + `nz'*e
end
wc_trend 0
qui sum tau if post
local w14t = r(mean)
wcres "W14 fixture" `=abs(`w14t' - 1.476714597973) < 1e-12' "the true att on the noise-free outcome `=string(`w14t', "%16.12f")' (want 1.476714597973)"
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  wc_trend 0
  cap erase wc_w14.txt
  qui log using wc_w14.txt, text replace name(wcw14)
  cap noi wooldid y i t ttre, att esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(2) woolcontrols(x`m')
  local rc = _rc
  qui log close wcw14
  wclog wc_w14.txt "`w11n'"
  local hc = r(found)
  cap erase wc_w14.txt
  local a .
  if `rc' == 0 local a = e(wdidmainresults)[1,1]
  if "`mn'" == "noabsorb" wcres "W14 `mn'" `=`rc' == 0 & abs(`a' - `w14t') < 1e-10 & `hc' == 0' "rc `rc', att `=string(`a', "%16.12f")' vs the true `=string(`w14t', "%16.12f")' (want within 1e-10), hint `hc' (want none)"
  else wcres "W14 `mn'" `=`rc' == 322 & `hc' == 1' "rc `rc', the noabsorb hint printed `hc' time(s) (want rc 322, once)"
}

* ============================== W15: a control constant within every period ==============================
clear
qui set obs 12
qui gen unit = _n
qui gen g = ceil(unit/2)
qui gen ttre = cond(unit <= 4, 4, .)
qui expand 8
bysort unit: gen t = _n
set seed 311
qui gen xtv = 0.3*unit + 0.1*t + rnormal()
bysort t (unit): gen xt = 0.2*t + rnormal() if _n == 1
bysort t (unit): replace xt = xt[1]
qui gen y = 1.5*(t >= ttre & ttre < .) + 0.3*unit + 0.2*t + 0.4*xtv + rnormal()
qui gen byte d = t >= ttre & ttre < .
sort unit t
tempfile w15d
qui save `w15d'
foreach v in "robust" "cluster(unit)" {
  use `w15d', clear
  local hv = cond("`v'" == "robust", "vce(robust)", "vce(cluster unit)")
  wc_hse y g xt "g t" "`hv'"
  local ha = r(att)
  local hs = r(se)
  local hd = r(df)
  local vv = cond("`v'" == "robust", "", "`v'")
  foreach m in "" ", noabsorb" {
    local mn = cond("`m'" == "", "default", "noabsorb")
    use `w15d', clear
    cap qui wooldid y g t ttre, att `vv' woolcontrols(xt`m')
    local rc = _rc
    local a .
    local s .
    local df .
    if `rc' == 0 {
      local a = e(wdidmainresults)[1,1]
      local s = e(wdidmainresults)[1,2]
      local df = e(df_r)
    }
    wcres "W15 `v' `mn'" `=`rc' == 0 & abs(`a' - `ha') < 1e-10 & abs(`s'/`hs' - 1) < 1e-10 & `df' == `hd'' "rc `rc', vs the hand regression: att `=string(`a' - `ha', "%9.2e")' (want < 1e-10), se `=string(`s', "%16.12f")' vs `=string(`hs', "%16.12f")' (want within 1e-10 relative), df_r `df' vs `hd'"
  }
}

* ============================== W16: the fallback ==============================
* (a) subgroups() splitting cells under safety(off): sg is drawn per unit, so it splits every
* treated cell of the onset cohort
wc_main 300 6 505
wc_sgh y coh x sg
local h0 = r(att)
local h1 = r(s1)
local h2 = r(s2)
foreach m in "" ", noabsorb" {
  local mn = cond("`m'" == "", "default", "noabsorb")
  wc_main 300 6 505
  cap erase wc_w16.txt
  qui log using wc_w16.txt, text replace name(wcw16)
  cap noi wooldid y coh t ttre, att subgroups(sg) safety(off) regtol(12) verbose woolcontrols(x`m')
  local rc = _rc
  qui log close wcw16
  wcverb wc_w16.txt
  local vn = r(n)
  local vc = r(cs)
  local vt = r(ts)
  cap erase wc_w16.txt
  local d .
  if `rc' == 0 {
    tempname S
    matrix `S' = e(wdidmainresults)
    local d = abs(`S'[rownumb(`S', "main:att"), 1] - `h0')
    forval s = 1/2 {
      matrix `S' = e(wdidsgresults_`s')
      local d = max(`d', abs(`S'[rownumb(`S', "main:att"), 1] - `h`s''))
    }
    local d = string(`d', "%9.2e")
  }
  local vok = cond("`mn'" == "default", `vn' >= 1 & `vc' == `vn' & `vt' == 0, `vn' >= 1 & `vc' == `vn' & `vt' == `vn')
  wcres "W16 split `mn'" `=`rc' == 0 & `d' < 1e-9 & `vok'' "rc `rc', main and subgroup att vs the hand regression `d' (want < 1e-9; hand sg1 `=string(`h1', "%16.12f")'), verbose regressions `vn', with the cell slopes `vc', with the t-by-x slopes `vt'"
}
* (b) makecfxplots with a continuous treatment: the plotted data against noabsorb's
local k 0
foreach m in "" ", noabsorb" {
  local ++k
  local mn = cond("`m'" == "", "default", "noabsorb")
  wc_main 300 6 505
  cap erase wc_w16.txt
  qui log using wc_w16.txt, text replace name(wcw16)
  cap noi wooldid y coh t ttre, att contreat(dose) contreatcontrols(basic) lattice(all 3) makecfxplots saveplots(wc_cfx`k', replace) regtol(12) verbose woolcontrols(x`m')
  local rck`k' = _rc
  qui log close wcw16
  wcverb wc_w16.txt
  local vn`k' = r(n)
  local vc`k' = r(cs)
  local vt`k' = r(ts)
  cap erase wc_w16.txt
}
local dd .
local nr 0
cap confirm file wc_cfx1_cfx.dta
local f1 = _rc
cap confirm file wc_cfx2_cfx.dta
local f2 = _rc
if `rck1' == 0 & `rck2' == 0 & `f1' == 0 & `f2' == 0 {
  qui use wc_cfx1_cfx.dta, clear
  mkmat b se, matrix(CF1)
  qui use wc_cfx2_cfx.dta, clear
  mkmat b se, matrix(CF2)
  local nr = rowsof(CF1)
  if rowsof(CF1) == rowsof(CF2) local dd = string(mreldif(CF1, CF2), "%9.2e")
}
wcres "W16 makecfxplots default" `=`rck1' == 0 & `rck2' == 0 & `dd' < 1e-8 & `nr' > 0 & `vn1' >= 1 & `vc1' == `vn1' & `vt1' == 0' "rc `rck1'/`rck2', plotted b and se vs noabsorb `dd' over `nr' rows (want < 1e-8), verbose regressions `vn1', with the cell slopes `vc1', with the t-by-x slopes `vt1'"
local fl : dir "." files "wc_cfx*"
foreach f of local fl {
  cap erase "`f'"
}

* ============================== W17: the order under noabsorb ==============================
foreach ct in "" "contreat(dose) contreatcontrols(basic)" {
  local lab = cond("`ct'" == "", "controls()", "contreat() and controls()")
  wc_main 300 6 505
  cap erase wc_w17.txt
  qui log using wc_w17.txt, text replace name(wcw17)
  cap noi wooldid y coh t ttre, att `ct' controls(xtv) verbose woolcontrols(x, noabsorb)
  local rc = _rc
  qui log close wcw17
  wcord wc_w17.txt xtv coh
  local pc = r(pc)
  local pd = r(pd)
  local ps = r(ps)
  local pt = r(pt)
  local pi = r(pi)
  cap erase wc_w17.txt
  local ok = `rc' == 0 & `pc' > 0 & `pc' < `ps' & `ps' < `pt' & `pt' < `pi'
  if "`ct'" != "" local ok = `ok' & `pd' > 0 & `pd' < `pc'
  wcres "W17 `lab'" `ok' "rc `rc', positions in the regressors: dose (last) `pd', controls() `pc', cell slopes `ps', t-by-x `pt', i-by-x `pi' (want rc 0 and `=cond("`ct'" != "", "dose < ", "")'controls() < cell slopes < t-by-x < i-by-x)"
}

* both slope sets enter under noabsorb, where the engine drops whatever is collinear
foreach leg in "w15 g xt" "unit id x" {
  tokenize `leg'
  if "`1'" == "w15" use `w15d', clear
  else wc_main 200 6 101
  cap erase wc_w17.txt
  qui log using wc_w17.txt, text replace name(wcw17)
  cap noi wooldid y `2' t ttre, att verbose woolcontrols(`3', noabsorb)
  local rc = _rc
  qui log close wcw17
  wcord wc_w17.txt `3' `2'
  local pt = r(pt)
  local pi = r(pi)
  cap erase wc_w17.txt
  wcres "W17 both sets, i `2', control `3'" `=`rc' == 0 & `pt' > 0 & `pi' > `pt'' "rc `rc', positions in the regressors: t-by-x `pt', i-by-x `pi' (want rc 0, both present, t-by-x first)"
}

* ============================== W18: the cohort-slope caution ==============================
local W18FB esfixedbaseperiod esrelativeto(-1) esprelength(3) espostlength(2)
* fires: the trending fixture with a fixed reference, each treated unit's only untreated row its
* reference row
foreach nz in 1 0 {
  wc_trend `nz'
  qui gen byte uf = ttre == . | t == ttre - 1
  wc_kh y i x uf
  local hk = r(k)
  local hp = r(p)
  qui count if ttre < . & t == 1
  local nt = r(N)
  wc_cl "W18 trending fixture, fixed reference, noise `nz' (hand `hk' and `hp', treated units `nt')" `hk' `hp' `=`hk' == `nt' & `nt' > 0' x : y i t ttre, att `W18FB' woolcontrols(x, noabsorb)
}
* fires: W11's design, units whose untreated rows hold one value of x
wc_fine
qui gen byte uf = d == 0
wc_kh y id x uf
local hk = r(k)
local hp = r(p)
* official egen (no gtools): the same values as gegen here; egen sorts internally, so the sort
* RNG state is put back and the wooldid call below starts from the state gegen left
local srs `c(sortrngstate)'
qui egen double lo = min(x) if uf, by(id)
qui egen double hi = max(x) if uf, by(id)
qui egen byte tg = tag(id) if g > 0 & uf & lo == hi
set sortrngstate `srs'
qui count if tg == 1
local nt = r(N)
drop lo hi tg
wc_cl "W18 W11 design (hand `hk' and `hp', treated units with one untreated value of x `nt')" `hk' `hp' `=`hk' == `nt' & `nt' > 0' x : y id t ttre, att woolcontrols(x, noabsorb)
* silent
foreach leg in "y coh x" "ytv coh xtv" "y id x" "y i2 x" "ytv i2 xtv" {
  tokenize `leg'
  wc_main 600 6 101
  qui gen byte uf = d == 0
  wc_kh `1' `2' `3' uf
  local hk = r(k)
  local hp = r(p)
  wc_cl "W18 silent: i `2', control `3' (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' `3' : `1' `2' t ttre, att woolcontrols(`3', noabsorb)
}
wc_trend 1
qui gen byte uf = ttre == . | t < ttre
wc_kh y i x uf
local hk = r(k)
local hp = r(p)
wc_cl "W18 silent: trending fixture, pooled reference (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' x : y i t ttre, att woolcontrols(x, noabsorb)
foreach v in "robust" "cluster(unit)" {
  use `w15d', clear
  qui gen byte uf = d == 0
  wc_kh y g xt uf
  local hk = r(k)
  local hp = r(p)
  local vv = cond("`v'" == "robust", "", "`v'")
  wc_cl "W18 silent: W15's design, `v' (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' xt : y g t ttre, att `vv' woolcontrols(xt, noabsorb)
}
wc_main 600 6 101
qui gen byte uf = d == 0
wc_kh ycount coh x uf "" "x xtv"
local hk1 = r(k)
local hp1 = r(p)
wc_kh ycount coh xtv uf "" "x xtv"
local hk2 = r(k)
local hp2 = r(p)
wc_cl "W18 silent: poisson, x and xtv (hand `hk1' and `hk2', `hp1' and `hp2')" 0 0 `=`hk1' == 0 & `hk2' == 0 & `hp1' == 0 & `hp2' == 0' x : ycount coh t ttre, att poisson cluster(id) woolcontrols(x xtv, noabsorb)
foreach iv in coh i2 {
  wc_main 600 6 101
  qui gen byte uf = d == 0
  wc_kh y `iv' x uf id
  local hk = r(k)
  local hp = r(p)
  wc_cl "W18 silent: i `iv', fe(id), unit-level x (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' x : y `iv' t ttre, att fe(id) woolcontrols(x, noabsorb)
}

* ============================== W19: an inert control adds no cell slopes ==============================
cap program drop wcnc
program define wcnc, rclass
  * wcnc <logfile>: r(n) the number of names inside the cell-slope term "#1.__...#c.( )" of the
  * closed log's first line that begins "reghdfe " (0 when that line has no such term)
  args lf
  tempname fh
  local pre
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 8) == "reghdfe " & `"`pre'"' == "" {
      local p = strpos(`"`macval(line)'"', " if ")
      local pre = substr(`"`macval(line)'"', 1, `p')
    }
    file read `fh' line
  }
  file close `fh'
  local n 0
  if regexm(`"`pre'"', "#1\.__[0-9A-F]+#c\.\(([^)]*)\)") local n = wordcount(regexs(1))
  return scalar n = `n'
end
* xr is region-level, so with i the cohort by region it is constant within every cell: its cell
* slopes would be all-zero columns. The generic dropped-interaction caution stays silent, the
* inertness caution names xr once, the cell-slope term holds x's slope alone, and the att equals
* the imputation estimator with xr's i-by-x and t-by-x slopes
local w19n "Caution: the woolcontrols() control xr does not vary within any treated cohort-period cell, so it adds no cell slope terms."
local w19g "Caution: a treatment period coefficient interacted with something"
wc_main 600 6 101
qui gen double xr = 0.1*region + 0.05*region^2
wc_imp y i2 "i.i2 i.t i.t#c.x i.i2#c.x i.t#c.xr i.i2#c.xr" W19O
mata: st_local("w19i", strofreal(sum(st_matrix("W19O")[., 3] :* st_matrix("W19O")[., 4]) / sum(st_matrix("W19O")[., 4]), "%21.15g"))
tempfile w19d
qui save `w19d'
local w19m1 "noabsorb"
local w19s1 ", noabsorb"
local w19x1
local w19m2 "fallback"
local w19s2
local w19x2 contreat(dose) contreatcontrols(basic) makecfxplots cfxlattice(sg) saveplots(wc_w19f, replace)
local w19m3 "noabsorb, the fallback's options"
local w19s3 ", noabsorb"
local w19x3 contreat(dose) contreatcontrols(basic) makecfxplots cfxlattice(sg) saveplots(wc_w19n, replace)
forval k = 1/3 {
  use `w19d', clear
  cap erase wc_w19.txt
  qui log using wc_w19.txt, text replace name(wcw19)
  cap noi wooldid y i2 t ttre, att regtol(12) verbose `w19x`k'' woolcontrols(x xr`w19s`k'')
  local rc = _rc
  qui log close wcw19
  wclog wc_w19.txt "`w19n'"
  local hn = r(found)
  wclog wc_w19.txt "`w19g'"
  local hg = r(found)
  wcnc wc_w19.txt
  local nc = r(n)
  cap erase wc_w19.txt
  local a .
  cap matrix drop W19B`k'
  if `rc' == 0 local a = e(wdidmainresults)[1,1]
  if `rc' == 0 matrix W19B`k' = e(b)
  if `k' == 1 wcres "W19 inert control, `w19m`k''" `=`rc' == 0 & `hn' == 1 & `hg' == 0 & `nc' == 1 & abs(`a' - `w19i') < 1e-10' "rc `rc', inertness caution `hn' (want 1), generic caution `hg' (want 0), names in the cell-slope term `nc' (want 1), att vs imputation `=string(`a' - `w19i', "%9.2e")' (want < 1e-10)"
  else wcres "W19 inert control, `w19m`k''" `=`rc' == 0 & `hn' == 1 & `hg' == 0 & `nc' == 1' "rc `rc', inertness caution `hn' (want 1), generic caution `hg' (want 0), names in the cell-slope term `nc' (want 1)"
}
* the fallback and noabsorb, same options: the estimates agree (an identified design)
local db .
cap local db = mreldif(W19B2, W19B3)
wcres "W19 fallback vs noabsorb" `=`db' < 1e-9' "e(b) mreldif `db' (want < 1e-9)"
local fl : dir "." files "wc_w19*"
foreach f of local fl {
  cap erase "`f'"
}

* ============================== W20: a repeated control ==============================
* woolcontrols(x x) is woolcontrols(x), and so is a repetition through an abbreviation (xt is
* xtv): in each layout e(b), e(V) and e(df_r) are the same to the last bit, and the run prints
* the same number of lines beginning "Caution"
cap program drop wcnl
program define wcnl, rclass
  * wcnl <logfile>: r(n) the number of lines of the closed log that begin "Caution"
  args lf
  tempname fh
  local n 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 7) == "Caution" local ++n
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
end
local w20m1 "default"
local w20m2 "noabsorb"
local w20m3 "default, fe(id)"
local w20m4 "noabsorb, fe(id)"
local w20m5 "the fallback"
forval k = 1/5 {
  local yv = cond(inlist(`k', 3, 4), "ytv", "y")
  local c1 = cond(inlist(`k', 3, 4), "xtv", "x")
  local c2 = cond(inlist(`k', 3, 4), "xtv xt", "x x")
  local m = cond(inlist(`k', 2, 4), ", noabsorb", "")
  local ex
  if inlist(`k', 3, 4) local ex fe(id)
  if `k' == 5 local ex contreat(dose) contreatcontrols(basic) makecfxplots lattice(all 3) saveplots(wc_w20, replace)
  forval j = 1/2 {
    wc_main 600 6 101
    cap erase wc_w20.txt
    qui log using wc_w20.txt, text replace name(wcw20)
    cap noi wooldid `yv' coh t ttre, att `=cond(`k' < 5, "iteffects", "")' regtol(12) `ex' woolcontrols(`c`j''`m')
    local rc`j' = _rc
    qui log close wcw20
    wcnl wc_w20.txt
    local nl`j' = r(n)
    cap erase wc_w20.txt
    local df`j' .
    cap matrix drop W20B`j' W20V`j'
    if `rc`j'' == 0 {
      matrix W20B`j' = e(b)
      matrix W20V`j' = e(V)
      local df`j' = e(df_r)
    }
  }
  local db .
  local dv .
  if `rc1' == 0 & `rc2' == 0 {
    local db = mreldif(W20B1, W20B2)
    local dv = mreldif(W20V1, W20V2)
  }
  wcres "W20 woolcontrols(`c2'`m') vs (`c1'`m'), `w20m`k''" `=`rc1' == 0 & `rc2' == 0 & `db' == 0 & `dv' == 0 & `df1' == `df2' & `nl1' == `nl2'' "rc `rc1'/`rc2', e(b) `db', e(V) `dv' (want 0), e(df_r) `df1'/`df2', Caution lines `nl1'/`nl2'"
}
local fl : dir "." files "wc_w20*"
foreach f of local fl {
  cap erase "`f'"
}

* ============================== W21: the period slopes noabsorb could not estimate ==============================
* each design: the hand counts of wc_kh, checked against a count read off the data (the periods
* in which the untreated rows hold one value of the control, the treated cohorts whose untreated
* rows hold one value of it), and the run's caution in the wording for its counts
cap program drop wc_one
program define wc_one, rclass
  * wc_one <x> <by> <untreated flag> [restriction]: r(n) the number of levels of <by> in which the
  * untreated rows (and the restriction) hold one value of <x>
  args xv bv uf rs
  if `"`rs'"' == "" local rs 1
  tempvar lo hi tg
  * official egen, sort RNG state put back (as at W18)
  local srs `c(sortrngstate)'
  qui egen double `lo' = min(`xv') if `uf' & (`rs'), by(`bv')
  qui egen double `hi' = max(`xv') if `uf' & (`rs'), by(`bv')
  qui egen byte `tg' = tag(`bv') if `uf' & (`rs') & `lo' == `hi'
  set sortrngstate `srs'
  qui count if `tg' == 1
  return scalar n = r(N)
end
* fires, periods only: xq is x in the treated cohorts and a period-level value in the
* never-treated, so in periods 5 and 6, where only the never-treated are untreated, the untreated
* rows hold one value of it
wc_main 600 6 101
qui gen double xq = cond(g > 0, x, 0.2*t)
qui gen byte uf = d == 0
wc_kh y coh xq uf
local hk = r(k)
local hp = r(p)
wc_one xq t uf
local np = r(n)
wc_cl "W21 period slopes, xq (hand `hk' and `hp', periods with one untreated value `np')" `hk' `hp' `=`hk' == 0 & `hp' == `np' & `np' > 0' xq : y coh t ttre, att woolcontrols(xq, noabsorb)
* fires, periods only, on the first of two controls: xk, the cohort mean of x, is constant within
* each cohort (its cohort slopes are spanned and its cell slopes inert) and takes one value on
* the untreated rows of periods 5 and 6; x beside it is silent
wc_main 600 6 101
qui bysort g: egen double xk = mean(x)
sort id t
qui gen byte uf = d == 0
wc_kh y coh xk uf "" "xk x"
local hk1 = r(k)
local hp1 = r(p)
wc_kh y coh x uf "" "xk x"
local hk2 = r(k)
local hp2 = r(p)
wc_one xk t uf
local np = r(n)
wc_cl "W21 period slopes, xk beside x (hand `hk1' and `hp1' on xk, `hk2' and `hp2' on x, periods with one untreated value of xk `np')" `hk1' `hp1' `=`hk1' == 0 & `hp1' == `np' & `np' > 0 & `hk2' == 0 & `hp2' == 0' xk : y coh t ttre, att woolcontrols(xk x, noabsorb)
* fires, both: xkp is also constant on the untreated rows of the cohort treated at 3
wc_main 600 6 101
qui gen double xkp = cond(g == 0, 0.2*t, cond(g == 3 & t < 3, 0.5, xtv))
qui gen byte uf = d == 0
wc_kh y coh xkp uf
local hk = r(k)
local hp = r(p)
wc_one xkp t uf
local np = r(n)
wc_one xkp coh uf "g > 0"
local nk = r(n)
wc_cl "W21 cohort and period slopes, xkp (hand `hk' and `hp', cohorts `nk' and periods `np' with one untreated value)" `hk' `hp' `=`hk' == `nk' & `nk' > 0 & `hp' == `np' & `np' > 0' xkp : y coh t ttre, att woolcontrols(xkp, noabsorb)
* silent: an age-type control (t less a unit's birth year) under fe(id), which the period and
* unit effects span, so one period slope is omitted however the data fall
wc_main 600 6 101
set seed 99
qui bysort id (t): gen double by0 = floor(20*runiform()) if _n == 1
qui bysort id (t): replace by0 = by0[1]
qui gen double age = t - by0
qui gen byte uf = d == 0
wc_kh y coh age uf id
local hk = r(k)
local hp = r(p)
wc_cl "W21 silent: an age-type control under fe(id) (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' age : y coh t ttre, att fe(id) woolcontrols(age, noabsorb)
* silent: W19's inert region-level control, whose cohort slopes the cohort-by-region effects span
wc_main 600 6 101
qui gen double xr = 0.1*region + 0.05*region^2
qui gen byte uf = d == 0
wc_kh y i2 xr uf "" "x xr"
local hk = r(k)
local hp = r(p)
wc_cl "W21 silent: W19's inert control beside x (hand `hk' and `hp')" 0 0 `=`hk' == 0 & `hp' == 0' xr : y i2 t ttre, att woolcontrols(x xr, noabsorb)

if $WCF == 0 di as result "WOOLCONTROLS_ALL_PASS"
else di as error "WOOLCONTROLS_FAILS=$WCF"
exit, clear

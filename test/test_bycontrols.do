* test_bycontrols.do - certification of the byX dose controls, as absorb() takes them and as
* explicit regressors: against their centred-dose twins, against each other, against the same
* controls typed by hand, and on reghdfe's count of the absorbed parameters.
* A byX control (byTreated, byTtre, byCohort, byTime) interacts the dose polynomial (r r2 r3) with
* the levels of a factor X (the ever-treated indicator, the onset, i or t; with a lattice, X by the
* lattice bins), beside the intercepts of the same levels, and goes into absorb() unless
* ccnoabsorb is given. reghdfe solves each absorbed term on its own and alternates between the
* terms. Slopes on the raw powers beside intercepts held by another term converge slowly when the
* dose sits far from zero relative to its spread inside a level: the solve can stop short of the
* least-squares fit, leave redundant dose columns in the regression and move the ame rows by up to
* thousands of standard errors. As explicit regressors (ccnoabsorb) the raw powers meet the
* engine's collinearity screen instead, which works on what is left of a column once the
* intercepts are partialled out relative to the column's size. So absorb() takes the slopes on
* the dose rewritten inside each level of X (orthogonal to the level's constant, the same column
* space with it), and so does the explicit spelling under the linear model without a lattice;
* with a lattice, and under poisson, the explicit spelling keeps the raw powers. Legs B1 to B7
* hold the fit, legs B8 to B10 the count, leg B11 a level in which the dose is constant up to
* rounding, legs B12 to B17 the model against controls typed by hand, leg B18 the explicit
* spelling at a dose far from zero.
* The model is invariant to a shift of the dose: the polynomial with all its lower terms and the
* intercepts of every level it is interacted with span the same columns, and lattice(all 3) bins
* by quantile, which a shift does not move. So each of B1 to B7 fits a design three times: the dose
* centred on its mean (the twin), the dose shifted, and the centred dose under ccnoabsorb, which
* passes the same controls as explicit regressors. The shifted fit must agree with the twin:
*   every e(b) row (the att and ame rows, pooled and event-study) within 1e-6 of the twin's
*   standard error; on the legs marked se (B3 to B6) every standard error within 1e-5
*   (relative) of the twin's; e(N) and e(N_clust) equal; the residual degrees of freedom behind
*   e(rmse) (N less the absorbed and the explicit parameters), recovered as
*   round(e(rss)/e(rmse)^2), equal; e(ll) within 1e-9 (relative).
* The explicit fit must agree with the twin on every e(b) row (1e-6 of the twin's standard error),
* every standard error (1e-5 relative) and the residual degrees of freedom: a change to the
* absorbed terms that alters the model without breaking the shift invariance (a factor or the
* lattice dropped from one term) fails here.
* Every fit must succeed. In B1 to B7 the twin must return a positive standard error on every row,
* and the row count must be the expected 12.
* The raw-dose cubic is not held to standard errors or e(F): with a lattice its variance matrix
* can be degenerate, which the program reports with a caution, and e(F) moves with the
* parametrization there.
*   B1  cubic, lattice(all 3), byTime, dose as drawn (mean 2, sd about .8)
*   B2  cubic, lattice(all 3), byTreated, dose as drawn
*   B3  degree 1, lattice(all 3), byTreated, dose + 100
*   B4  poisson, degree 1, lattice(all 3), byTime, dose + 100 (ppmlhdfe takes the term in absorb())
*   B5  degree 1, lattice(all 3), byCohort, dose + 100
*   B6  degree 1, lattice(all 3), byTtre, dose + 100, i = onset cohort by id parity (so byTtre
*       and byCohort group the rows differently)
*   B7  cubic, no lattice, byTime, dose + 5 (not marked se: a raw-dose cubic, as in B1 and B2)
* reghdfe counts the absorbed parameters term by term. The count enters e(rmse) and e(r2adj)
* through the residual degrees of freedom, and the clustered standard errors through the
* small-sample factor. An intercept that reghdfe cannot see is redundant is charged, and an
* intercept whose factor is nested in a cluster variable is also counted among the nested
* parameters, so an absorbed spelling that fits the right model can still post the wrong rmse,
* adjusted R2 and standard errors when i or t is nested in a cluster variable. Under ccnoabsorb
* the controls are regressors, whose rank reghdfe counts. Legs B8 to B10 fit a design with
* i = unit twice, absorbed and under ccnoabsorb, on a dose centred within each unit (so that the
* absorbed solve is exact and only the count can differ). The two fits must agree on e(N),
* e(N_clust) and the residual degrees of freedom; on e(rmse) and e(r2adj) within 1e-9 (relative);
* on which rows carry a standard error; on every e(b) row that carries one, within 1e-6 of the
* explicit fit's standard error; and, except in B10, on every standard error within 1e-7
* (relative).
*   B8  byCohort, i = unit, cluster(id): X is i, nested in the cluster variable
*   B9  byTreated, i = unit, cluster(id): X is not nested, i is
*   B10 byTime, i = unit, cluster(id t): X is t, a cluster variable. Standard errors are not
*       compared: under a two-way cluster reghdfe repairs a variance matrix that is not positive
*       semi-definite over every regressor it holds, so the standard errors move when the
*       controls become regressors (about 10 percent here) although the fit and the count agree
* With i = unit every treated cell holds one row, so the dose-slope terms are dropped (the program
* says so with a caution) and the ame row carries no standard error in either fit. e(b) is the
* pooled att and ame: no event study, which the program refuses for byCohort with i = unit
* (r(459)). e(r2_withinadj) is not compared: under ccnoabsorb the controls leave the absorbed
* set, which moves the within R2 by construction. The dose varies inside every level of X here.
* Where it is constant inside a level, the explicit spelling drops that level's slope as
* collinear, while reghdfe charges an absorbed slope whose column is a nonzero constant, so the
* two counts can differ there by construction.
* A level in which the dose is constant carries no dose slope, and one in which it is constant
* up to rounding must be read the same way: variation at the scale of rounding carries no
* information, and a slope fitted to it moves the estimates. Leg B11 fits a cubic byCohort design
* twice, with the never-treated dose exactly 1.7 and with 1.7 perturbed in its last digits (a
* relative 1e-13). The two fits must agree on every e(b) row within 1e-6 of the first fit's
* standard error, on every standard error within 1e-5 (relative), on e(N), e(N_clust) and the
* residual degrees of freedom, and on e(rmse) within 1e-9 (relative).
*   B11 cubic, no lattice, byCohort, never-treated dose constant against constant up to rounding
* Both spellings of a byX control are written by the program, and without a lattice under the
* linear model from the same rewritten columns. Legs B12 to B17 hold them to a model no part of
* that code writes: the
* byX slopes typed into controls() on a copy of the dose (dc, with its square and cube), beside
* contreatcontrols(basic) and under ccnoabsorb, so that every dose control is an explicit
* regressor on the raw powers. The copy keeps the dose itself out of controls(). X is typed as the
* program builds it: the ever-treated indicator, the onset with the never-treated rows at the
* first period, i, t; the lattice is a variable given to lattice() in both fits (terciles of the
* dose). The pooled slope basic adds is in the span of any byX set, so the two fits are one model.
* The dose is centred on its mean, where the raw powers are well conditioned. The byX fit must
* agree with the typed fit on every e(b) row within 1e-6 of the typed fit's standard error and on
* e(N) and e(N_clust); the ccnoabsorb legs also on every standard error within 1e-5 (relative),
* on the residual degrees of freedom and on e(rmse) within 1e-9 (relative). The absorbed legs
* (B16, B17) compare a count of absorbed parameters with a rank of regressors, which legs B8 to
* B10 hold where the two can be held equal, so there the standard errors are held to 1e-5 only.
*   B12 cubic, byTreated, ccnoabsorb
*   B13 quadratic, byCohort byTime, ccnoabsorb
*   B14 cubic, lattice, byTime, ccnoabsorb
*   B15 quadratic, byTtre byCohort, ccnoabsorb, i = onset cohort by id parity
*   B16 cubic, byTreated, absorbed
*   B17 cubic, lattice, byTime, absorbed
* Under ccnoabsorb no spelling of the controls makes the fit exact at every dose: the pooled set
* and the treated-cell terms keep the raw powers, which margins reads, and far enough from zero
* the engine's collinearity screen omits the higher of them (the dose-term screen refuses that
* fit, r(322); under safety(off) it is a caution, see test_dosedrop.do).
* The estimates then sit off the centred twin's by a fraction of a standard error. What the
* rewritten byX columns prevent is worse: on the raw powers the screen, pressed by the byX
* columns too, can omit a twin of a column that margins reads and so leave that column in the
* model, which moves the ame rows by hundreds to thousands of standard errors. Leg B18 fits a
* cubic byCohort byTime design under ccnoabsorb with the dose centred and with the dose + 25,
* wants the second refused at the default safety setting, and under safety(off) holds every
* e(b) row of it within 2 of the first's standard errors, with e(N) and e(N_clust) equal.
*   B18 cubic, no lattice, byCohort byTime, ccnoabsorb, dose + 25 against the centred dose
* B19 to B21 use separate panels to test real within-group variation on a small scale,
* control order under poisson and the arithmetic of the weighted transformation.
* B1 to B18 use 400 units in three onset groups (4, 6, never) over 8 periods. B1 to
* B7 and B11: i the onset cohort (B6: cg), fe(id), cluster(id). B8 to B10: the first 150 units.
* Run from test/:  "<stata>" -e do test_bycontrols.do   -> expect BYCONTROLS_ALL_PASS
clear all
set more off
set graphics off
set linesize 255

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global BC_FAILS 0
global BC_NLEG 0
cap prog drop bcfail
prog def bcfail
  di as error `"`0'"'
  global BC_FAILS = ${BC_FAILS} + 1
end

* ---------------------------------------------------------------- data
clear
set seed 2057
qui set obs 400
gen long id = _n
gen double u = runiform()
gen coh = cond(u < .375, 4, cond(u < .75, 6, .))
gen double dbase = 1 + 2*runiform()
gen double ai = rnormal()
qui expand 8
bysort id: gen int t = _n
gen cohort = cond(missing(coh), 99, coh)
gen cg = cohort*10 + mod(id, 2)
gen byte post = t >= coh & coh < .
gen double d0 = dbase + .6*rnormal()
gen double y = ai + .15*t + .3*d0 - .04*d0^2*(cohort == 99) + .02*t*d0 + post*(.8 + .5*d0 - .05*d0^2) + rnormal()
gen double yp = rpoisson(exp(.1*ai + .05*t + post*(.3 + .1*(d0 - 2))))
drop u dbase ai post
sort id t
tempfile bcdata
qui save `bcdata'
global BC_DATA `"`bcdata'"'
* B8 to B10: the first 150 units, and the dose centred within each unit
qui keep if id <= 150
qui by id: egen double dw = mean(d0)
qui replace dw = d0 - dw
tempfile bcdata2
qui save `bcdata2'
global BC_DATA2 `"`bcdata2'"'

* ---------------------------------------------------------------- one leg
* bcpair LEG, y() shift() opts() [se poisson ivar()]: the centred twin (k = 0), the dose shifted by
* shift() (k = 1), the centred twin under ccnoabsorb (k = 2)
cap prog drop bcpair
prog def bcpair
  syntax name(name=leg), y(name) shift(real) opts(string asis) [se poisson ivar(name)]
  if "`ivar'" == "" local ivar cohort
  global BC_NLEG = ${BC_NLEG} + 1
  local ztol 1e-6
  local stol 1e-5
  local ltol 1e-9
  local ncol 12
  tempname b0 V0 b1 V1 b2 V2 ll0 ll1 ll2
  forval k = 0/2 {
    use `"$BC_DATA"', clear
    qui sum d0, meanonly
    if `k' != 1 qui gen double d = d0 - r(mean)
    else qui gen double d = d0 + `shift'
    local nab = cond(`k' == 2, "ccnoabsorb", "")
    timer clear 1
    timer on 1
    cap qui wooldid `y' `ivar' t coh, contreat(d) `opts' `poisson' cluster(id) fe(id) esprelength(2) espostlength(2) `nab'
    local rc`k' = _rc
    timer off 1
    qui timer list 1
    local sec`k' : di %6.1f r(t1)
    local N`k' .
    local G`k' .
    local df`k' .
    scalar `ll`k'' = .
    if `rc`k'' == 0 {
      matrix `b`k'' = e(b)
      cap matrix `V`k'' = e(V)
      if _rc != 0 matrix `V`k'' = J(colsof(`b`k''), colsof(`b`k''), .)
      local N`k' = e(N)
      local G`k' = e(N_clust)
      local df`k' = round(e(rss)/e(rmse)^2)
      scalar `ll`k'' = e(ll)
    }
  }
  local miss
  local zatt 0
  local zame 0
  local srel 0
  local nz 0
  local nse 0
  local nseraw 0
  local lrel .
  local zx 0
  local sx 0
  if `rc0' != 0 | `rc1' != 0 | `rc2' != 0 local miss `miss' rc
  else {
    local cn0 : colfullnames `b0'
    local cn1 : colfullnames `b1'
    local cn2 : colfullnames `b2'
    if colsof(`b0') != `ncol' | `"`cn0'"' != `"`cn1'"' | `"`cn0'"' != `"`cn2'"' local miss `miss' columns
    else {
      forval j = 1/`ncol' {
        local s0 = sqrt(`V0'[`j', `j'])
        local s1 = sqrt(`V1'[`j', `j'])
        local s2 = sqrt(`V2'[`j', `j'])
        local nm : word `j' of `cn0'
        if !(`s0' > 0 & `s0' < .) {
          local miss `miss' twinse:`nm'
          continue
        }
        local z = abs(`b1'[1, `j'] - `b0'[1, `j'])/`s0'
        local z2 = abs(`b2'[1, `j'] - `b0'[1, `j'])/`s0'
        if !(`z' < .) | !(`z2' < .) {
          local miss `miss' point:`nm'
          continue
        }
        local ++nz
        if strpos("`nm'", "ame") local zame = max(`zame', `z')
        else local zatt = max(`zatt', `z')
        local zx = max(`zx', `z2')
        if `s2' > 0 & `s2' < . local sx = max(`sx', abs(`s2'/`s0' - 1))
        else local miss `miss' xse:`nm'
        if `s1' > 0 & `s1' < . local ++nseraw
        if "`se'" != "" {
          if !(`s1' > 0 & `s1' < .) local miss `miss' se:`nm'
          else {
            local ++nse
            local srel = max(`srel', abs(`s1'/`s0' - 1))
          }
        }
      }
      if `nz' != `ncol' local miss `miss' rows`nz'
      if `zatt' > `ztol' local miss `miss' att
      if `zame' > `ztol' local miss `miss' ame
      if "`se'" != "" & `srel' > `stol' local miss `miss' serel
      if "`se'" != "" & `nse' != `ncol' local miss `miss' serows`nse'
      if `zx' > `ztol' local miss `miss' xpoint
      if `sx' > `stol' local miss `miss' xserel
    }
    if `N0' != `N1' | `N0' != `N2' | `N0' >= . local miss `miss' N
    if `G0' != `G1' | `G0' != `G2' | `G0' >= . local miss `miss' N_clust
    if `df0' != `df1' | `df0' >= . local miss `miss' resdf
    if `df0' != `df2' local miss `miss' xresdf
    local lrel = abs(`ll1' - `ll0')/abs(`ll0')
    if !(`lrel' <= `ltol') local miss `miss' ll
  }
  local sreltxt = cond("`se'" != "", string(`srel', "%9.2e"), "-")
  di "`leg' rc=`rc0'/`rc1'/`rc2' rows=`nz' att_z=" %9.2e `zatt' " ame_z=" %9.2e `zame' " se_rel=`sreltxt' raw_rows_with_se=`nseraw' N=`N0'/`N1'/`N2' N_clust=`G0'/`G1'/`G2' resdf=`df0'/`df1'/`df2'"
  di "`leg' ll_rel=" %9.2e `lrel' " explicit_z=" %9.2e `zx' " explicit_se_rel=" %9.2e `sx' " sec=`sec0'/`sec1'/`sec2' misses=[`miss']"
  if "`miss'" != "" bcfail "`leg' FAIL: the shifted-dose or the explicit fit differs from its centred twin (`miss')"
end

* ---------------------------------------------------------------- one count leg
* bcdf LEG, opts() [skipse]: the absorbed fit (k = 0) and the same fit under ccnoabsorb (k = 2) on the
* 150-unit panel with i = unit; skipse: the standard errors themselves are not compared
cap prog drop bcdf
prog def bcdf
  syntax name(name=leg), opts(string asis) [skipse]
  global BC_NLEG = ${BC_NLEG} + 1
  local ztol 1e-6
  local stol 1e-7
  local ftol 1e-9
  tempname b0 V0 b2 V2 rmse0 rmse2 r2a0 r2a2
  foreach k in 0 2 {
    use `"$BC_DATA2"', clear
    local nab = cond(`k' == 2, "ccnoabsorb", "")
    timer clear 1
    timer on 1
    cap qui wooldid y id t coh, contreat(dw) `opts' `nab'
    local rc`k' = _rc
    timer off 1
    qui timer list 1
    local sec`k' : di %6.1f r(t1)
    local N`k' .
    local G`k' .
    local df`k' .
    scalar `rmse`k'' = .
    scalar `r2a`k'' = .
    if `rc`k'' == 0 {
      matrix `b`k'' = e(b)
      cap matrix `V`k'' = e(V)
      if _rc != 0 matrix `V`k'' = J(colsof(`b`k''), colsof(`b`k''), .)
      local N`k' = e(N)
      local G`k' = e(N_clust)
      local df`k' = round(e(rss)/e(rmse)^2)
      scalar `rmse`k'' = e(rmse)
      scalar `r2a`k'' = e(r2adj)
    }
  }
  local miss
  local nr 0
  local ns0 0
  local ns2 0
  local zx 0
  local sx 0
  local attse .
  local frel .
  local arel .
  if `rc0' != 0 | `rc2' != 0 local miss `miss' rc
  else {
    local cn0 : colfullnames `b0'
    local cn2 : colfullnames `b2'
    if `"`cn0'"' != `"`cn2'"' local miss `miss' columns
    else {
      local nr = colsof(`b0')
      forval j = 1/`nr' {
        local s0 = sqrt(`V0'[`j', `j'])
        local s2 = sqrt(`V2'[`j', `j'])
        local nm : word `j' of `cn0'
        local h0 = `s0' > 0 & `s0' < .
        local h2 = `s2' > 0 & `s2' < .
        local ns0 = `ns0' + `h0'
        local ns2 = `ns2' + `h2'
        if `h0' != `h2' local miss `miss' sepresent:`nm'
        if !`h0' | !`h2' continue
        local z = abs(`b0'[1, `j'] - `b2'[1, `j'])/`s2'
        if !(`z' < .) local miss `miss' point:`nm'
        else local zx = max(`zx', `z')
        local sr = abs(`s0'/`s2' - 1)
        if "`nm'" == "main_att" local attse = `sr'
        if "`skipse'" == "" local sx = max(`sx', `sr')
      }
      if strpos(" `cn0' ", " main_att ") == 0 local miss `miss' attrow
      else if `attse' >= . local miss `miss' attse
      if `zx' > `ztol' local miss `miss' point
      if `sx' > `stol' local miss `miss' se
    }
    if `N0' != `N2' | `N0' >= . local miss `miss' N
    if `G0' != `G2' | `G0' >= . local miss `miss' N_clust
    if `df0' != `df2' | `df0' >= . local miss `miss' resdf
    local frel = abs(`rmse0'/`rmse2' - 1)
    if !(`frel' <= `ftol') local miss `miss' rmse
    local arel = abs(`r2a0' - `r2a2')/abs(`r2a2')
    if !(`arel' <= `ftol') local miss `miss' r2adj
  }
  local sxtxt = cond("`skipse'" == "", string(`sx', "%9.2e"), "-")
  di "`leg' rc=`rc0'/`rc2' rows=`nr' rows_with_se=`ns0'/`ns2' N=`N0'/`N2' N_clust=`G0'/`G2' resdf=`df0'/`df2' rmse_rel=" %9.2e `frel' " r2adj_rel=" %9.2e `arel'
  di "`leg' z=" %9.2e `zx' " se_rel=`sxtxt' att_se_rel=" %9.2e `attse' " sec=`sec0'/`sec2' misses=[`miss']"
  if "`miss'" != "" bcfail "`leg' FAIL: the absorbed fit differs from the same fit under ccnoabsorb (`miss')"
end

* ---------------------------------------------------------------- the flat-level leg
* bcflat LEG, opts(): the never-treated dose exactly constant (k = 0) and constant up to rounding
* (k = 1)
cap prog drop bcflat
prog def bcflat
  syntax name(name=leg), opts(string asis)
  global BC_NLEG = ${BC_NLEG} + 1
  local ztol 1e-6
  local stol 1e-5
  local ftol 1e-9
  tempname b0 V0 b1 V1 rmse0 rmse1
  forval k = 0/1 {
    use `"$BC_DATA"', clear
    set seed 4421
    qui gen double d = cond(cohort == 99, 1.7*(1 + `k'*1e-13*(runiform() - .5)), d0)
    qui count if d != 1.7 & cohort == 99
    local nd`k' = r(N)
    timer clear 1
    timer on 1
    cap qui wooldid y cohort t coh, contreat(d) `opts' cluster(id) fe(id)
    local rc`k' = _rc
    timer off 1
    qui timer list 1
    local sec`k' : di %6.1f r(t1)
    local N`k' .
    local G`k' .
    local df`k' .
    scalar `rmse`k'' = .
    if `rc`k'' == 0 {
      matrix `b`k'' = e(b)
      cap matrix `V`k'' = e(V)
      if _rc != 0 matrix `V`k'' = J(colsof(`b`k''), colsof(`b`k''), .)
      local N`k' = e(N)
      local G`k' = e(N_clust)
      local df`k' = round(e(rss)/e(rmse)^2)
      scalar `rmse`k'' = e(rmse)
    }
  }
  local miss
  local nr 0
  local zx 0
  local sx 0
  local frel .
  if `nd0' != 0 | `nd1' == 0 local miss `miss' design
  if `rc0' != 0 | `rc1' != 0 local miss `miss' rc
  else {
    local cn0 : colfullnames `b0'
    local cn1 : colfullnames `b1'
    if `"`cn0'"' != `"`cn1'"' local miss `miss' columns
    else {
      local nr = colsof(`b0')
      forval j = 1/`nr' {
        local s0 = sqrt(`V0'[`j', `j'])
        local s1 = sqrt(`V1'[`j', `j'])
        local nm : word `j' of `cn0'
        if !(`s0' > 0 & `s0' < .) | !(`s1' > 0 & `s1' < .) {
          local miss `miss' se:`nm'
          continue
        }
        local z = abs(`b1'[1, `j'] - `b0'[1, `j'])/`s0'
        if !(`z' < .) local miss `miss' point:`nm'
        else local zx = max(`zx', `z')
        local sx = max(`sx', abs(`s1'/`s0' - 1))
      }
      if `zx' > `ztol' local miss `miss' point
      if `sx' > `stol' local miss `miss' serel
    }
    if `N0' != `N1' | `N0' >= . local miss `miss' N
    if `G0' != `G1' | `G0' >= . local miss `miss' N_clust
    if `df0' != `df1' | `df0' >= . local miss `miss' resdf
    local frel = abs(`rmse1'/`rmse0' - 1)
    if !(`frel' <= `ftol') local miss `miss' rmse
  }
  di "`leg' rc=`rc0'/`rc1' rows=`nr' perturbed_rows=`nd1' z=" %9.2e `zx' " se_rel=" %9.2e `sx' " N=`N0'/`N1' N_clust=`G0'/`G1' resdf=`df0'/`df1' rmse_rel=" %9.2e `frel' " sec=`sec0'/`sec1' misses=[`miss']"
  if "`miss'" != "" bcfail "`leg' FAIL: the fit with the never-treated dose constant up to rounding differs from the fit with it constant (`miss')"
end

* ---------------------------------------------------------------- one typed-controls leg
* bcorc LEG, a() o() [ivar() absorbed]: the byX fit (k = 0, options a()) against the same controls
* typed into controls() beside contreatcontrols(basic) under ccnoabsorb (k = 1, options o())
cap prog drop bcorc
prog def bcorc
  syntax name(name=leg), a(string asis) o(string asis) [ivar(name) absorbed]
  if "`ivar'" == "" local ivar cohort
  global BC_NLEG = ${BC_NLEG} + 1
  local ztol 1e-6
  local stol 1e-5
  local ftol 1e-9
  tempname b0 V0 b1 V1 rmse0 rmse1
  forval k = 0/1 {
    use `"$BC_DATA"', clear
    qui sum d0, meanonly
    qui gen double d = d0 - r(mean)
    qui gen double dc = d
    qui gen double dc2 = d^2
    qui gen double dc3 = d^3
    qui gen byte ever = coh < .
    qui gen int mtt = cond(coh < ., coh, 1)
    _pctile d, nq(3)
    qui gen byte latv = 1 + (d > r(r1)) + (d > r(r2))
    local opt = cond(`k' == 0, `"`a'"', `"`o'"')
    timer clear 1
    timer on 1
    cap qui wooldid y `ivar' t coh, contreat(d) `opt' cluster(id) fe(id) esprelength(2) espostlength(2)
    local rc`k' = _rc
    timer off 1
    qui timer list 1
    local sec`k' : di %6.1f r(t1)
    local N`k' .
    local G`k' .
    local df`k' .
    scalar `rmse`k'' = .
    if `rc`k'' == 0 {
      matrix `b`k'' = e(b)
      cap matrix `V`k'' = e(V)
      if _rc != 0 matrix `V`k'' = J(colsof(`b`k''), colsof(`b`k''), .)
      local N`k' = e(N)
      local G`k' = e(N_clust)
      local df`k' = round(e(rss)/e(rmse)^2)
      scalar `rmse`k'' = e(rmse)
    }
  }
  local miss
  local nr 0
  local zx 0
  local sx 0
  local frel .
  if `rc0' != 0 | `rc1' != 0 local miss `miss' rc
  else {
    local cn0 : colfullnames `b0'
    local cn1 : colfullnames `b1'
    if `"`cn0'"' != `"`cn1'"' | colsof(`b0') != 12 local miss `miss' columns
    else {
      local nr = colsof(`b0')
      forval j = 1/`nr' {
        local s0 = sqrt(`V0'[`j', `j'])
        local s1 = sqrt(`V1'[`j', `j'])
        local nm : word `j' of `cn0'
        if !(`s0' > 0 & `s0' < .) | !(`s1' > 0 & `s1' < .) {
          local miss `miss' se:`nm'
          continue
        }
        local z = abs(`b0'[1, `j'] - `b1'[1, `j'])/`s1'
        if !(`z' < .) local miss `miss' point:`nm'
        else local zx = max(`zx', `z')
        local sx = max(`sx', abs(`s0'/`s1' - 1))
      }
      if `zx' > `ztol' local miss `miss' point
      if `sx' > `stol' local miss `miss' serel
    }
    if `N0' != `N1' | `N0' >= . local miss `miss' N
    if `G0' != `G1' | `G0' >= . local miss `miss' N_clust
    local frel = abs(`rmse0'/`rmse1' - 1)
    if "`absorbed'" == "" {
      if `df0' != `df1' | `df0' >= . local miss `miss' resdf
      if !(`frel' <= `ftol') local miss `miss' rmse
    }
  }
  di "`leg' rc=`rc0'/`rc1' rows=`nr' z=" %9.2e `zx' " se_rel=" %9.2e `sx' " N=`N0'/`N1' N_clust=`G0'/`G1' resdf=`df0'/`df1' rmse_rel=" %9.2e `frel' " sec=`sec0'/`sec1' misses=[`miss']"
  if "`miss'" != "" bcfail "`leg' FAIL: the byX fit differs from the same controls typed into controls() (`miss')"
end

* ---------------------------------------------------------------- the far-dose explicit leg
* bcfar LEG, shift() opts(): under ccnoabsorb, the centred dose (k = 0) and the dose shifted by
* shift() (k = 1). The shifted fit must be refused (r(322), the dose-term screen) at the default
* safety setting; its estimates are taken under safety(off)
cap prog drop bcfar
prog def bcfar
  syntax name(name=leg), shift(real) opts(string asis)
  global BC_NLEG = ${BC_NLEG} + 1
  local ztol 2
  tempname b0 V0 b1
  forval k = 0/1 {
    use `"$BC_DATA"', clear
    qui sum d0, meanonly
    if `k' == 0 qui gen double d = d0 - r(mean)
    else qui gen double d = d0 + `shift'
    if `k' == 1 {
      * the default fit, with its output kept: the refusal must be the dose-term screen's
      tempname lg
      tempfile lf
      qui log using `"`lf'"', text replace name(`lg')
      cap noi wooldid y cohort t coh, contreat(d) `opts' cluster(id) fe(id) esprelength(2) espostlength(2) ccnoabsorb
      local rcd = _rc
      qui log close `lg'
      mata: st_local("saw", strofreal(strpos(stritrim(invtokens(stritrim(subinstr(subinstr(cat(st_local("lf")), char(13), ""), char(9), " "))', " ")), "Error: estimated AMEs are probably wrong") > 0))
    }
    cap qui wooldid y cohort t coh, contreat(d) `opts' cluster(id) fe(id) esprelength(2) espostlength(2) ccnoabsorb `=cond(`k' == 1, "safety(off)", "")'
    local rc`k' = _rc
    local N`k' .
    local G`k' .
    if `rc`k'' == 0 {
      matrix `b`k'' = e(b)
      if `k' == 0 matrix `V0' = e(V)
      local N`k' = e(N)
      local G`k' = e(N_clust)
    }
  }
  local miss
  local nr 0
  local zx 0
  if `rcd' != 322 | "`saw'" != "1" local miss `miss' refusal
  if `rc0' != 0 | `rc1' != 0 local miss `miss' rc
  else {
    local cn0 : colfullnames `b0'
    local cn1 : colfullnames `b1'
    if `"`cn0'"' != `"`cn1'"' | colsof(`b0') != 12 local miss `miss' columns
    else {
      local nr = colsof(`b0')
      forval j = 1/`nr' {
        local s0 = sqrt(`V0'[`j', `j'])
        local nm : word `j' of `cn0'
        if !(`s0' > 0 & `s0' < .) {
          local miss `miss' twinse:`nm'
          continue
        }
        local z = abs(`b1'[1, `j'] - `b0'[1, `j'])/`s0'
        if !(`z' < .) local miss `miss' point:`nm'
        else local zx = max(`zx', `z')
      }
      if `zx' > `ztol' local miss `miss' point
    }
    if `N0' != `N1' | `N0' >= . local miss `miss' N
    if `G0' != `G1' | `G0' >= . local miss `miss' N_clust
  }
  di "`leg' rc=`rc0'/`rc1' default=`rcd' rows=`nr' z=" %9.2e `zx' " N=`N0'/`N1' N_clust=`G0'/`G1' misses=[`miss']"
  if "`miss'" != "" bcfail "`leg' FAIL: the explicit fit at the shifted dose is far from its centred twin, or is not refused at the default safety setting (`miss')"
end

* ---------------------------------------------------------------- legs
bcpair B1, y(y) shift(0) opts(contreatcontrols(byTime) contreatpoly(3) lattice(all 3))
bcpair B2, y(y) shift(0) opts(contreatcontrols(byTreated) contreatpoly(3) lattice(all 3))
bcpair B3, y(y) shift(100) opts(contreatcontrols(byTreated) lattice(all 3)) se
bcpair B4, y(yp) shift(100) opts(contreatcontrols(byTime) lattice(all 3)) se poisson
bcpair B5, y(y) shift(100) opts(contreatcontrols(byCohort) lattice(all 3)) se
bcpair B6, y(y) shift(100) opts(contreatcontrols(byTtre) lattice(all 3)) se ivar(cg)
bcpair B7, y(y) shift(5) opts(contreatcontrols(byTime) contreatpoly(3))
bcdf B8, opts(contreatcontrols(byCohort) cluster(id))
bcdf B9, opts(contreatcontrols(byTreated) cluster(id))
bcdf B10, opts(contreatcontrols(byTime) cluster(id t)) skipse
bcflat B11, opts(contreatcontrols(byCohort) contreatpoly(3))
bcorc B12, a(contreatcontrols(byTreated) contreatpoly(3) ccnoabsorb) o(contreatcontrols(basic) contreatpoly(3) ccnoabsorb controls(i.ever#c.(dc dc2 dc3)))
bcorc B13, a(contreatcontrols(byCohort byTime) contreatpoly(2) ccnoabsorb) o(contreatcontrols(basic) contreatpoly(2) ccnoabsorb controls(i.cohort#c.(dc dc2) i.t#c.(dc dc2)))
bcorc B14, a(contreatcontrols(byTime) contreatpoly(3) lattice(latv) ccnoabsorb) o(contreatcontrols(basic) contreatpoly(3) lattice(latv) ccnoabsorb controls(i.t#i.latv#c.(dc dc2 dc3) i.t##i.latv))
bcorc B15, ivar(cg) a(contreatcontrols(byTtre byCohort) contreatpoly(2) ccnoabsorb) o(contreatcontrols(basic) contreatpoly(2) ccnoabsorb controls(i.mtt#c.(dc dc2) i.cg#c.(dc dc2)))
bcorc B16, absorbed a(contreatcontrols(byTreated) contreatpoly(3)) o(contreatcontrols(basic) contreatpoly(3) ccnoabsorb controls(i.ever#c.(dc dc2 dc3)))
bcorc B17, absorbed a(contreatcontrols(byTime) contreatpoly(3) lattice(latv)) o(contreatcontrols(basic) contreatpoly(3) lattice(latv) ccnoabsorb controls(i.t#i.latv#c.(dc dc2 dc3) i.t##i.latv))

bcfar B18, shift(25) opts(contreatcontrols(byCohort byTime) contreatpoly(3))

* B19. Changing units in just the never-treated group leaves byCohort's fitted space
* unchanged. Compare both paths with a direct fit on x, including the quadratic
* and cubic terms. Each treated cell has the same total weight.
clear
set seed 627201
qui set obs 300
gen int id = _n
gen byte co = cond(id<=100, 4, cond(id<=200, 5, 99))
gen int onset = cond(co==99, ., co)
qui expand 6
bysort id: gen byte t = _n
gen byte post = t>=onset
gen double x = rnormal() + cond(co==99, t-3.5, 0)
gen double y = 5 + .2*x + .2*t + post*(.5 + .4*x) + .1*rnormal()
gen double d = cond(co==99, 3e-6*x, x)
gen byte cell = cond(post, co*10+t, 0)
gen double w = 1 + mod(id,5)
gen double x0 = 1
local slopes
local att 0
local ame 0
foreach c in 44 45 46 55 56 {
  local att "`att' + _b[`c'.cell]/5"
}
forvalues p = 1/3 {
  gen double x`p' = x^`p'
  local slopes `slopes' i.co#c.x`p'
  foreach c in 44 45 46 55 56 {
    gen double sx`c'_`p' = (cell==`c')*x`p'
    local slopes `slopes' sx`c'_`p'
    qui sum x`p' if cell==`c' [aw=w], meanonly
    local att "`att' + _b[sx`c'_`p']*`=r(mean)'/5"
    qui sum x`=`p'-1' if cell==`c' [aw=w], meanonly
    local ame "`ame' + _b[sx`c'_`p']*`p'*`=r(mean)'/5"
  }
  qui regress y i.co i.t i.cell `slopes' [aw=w], vce(cluster id)
  local rss = e(rss)
  foreach stat in att ame {
    qui lincom ``stat''
    local b`stat' = r(estimate)
    local se`stat' = r(se)
  }
  foreach mode in "" ccnoabsorb {
    qui wooldid y co t onset [aw=w], contreat(d) contreatcontrols(byCohort) contreatpoly(`p') cluster(id) `mode'
    foreach stat in att ame {
      if !(abs(_b[main_`stat'] - `b`stat'') < 1e-6*`se`stat'') bcfail "B19 `p' `mode' `stat' differs from direct fit"
      if !(abs(_se[main_`stat']/`se`stat'' - 1) < 1e-5) bcfail "B19 `p' `mode' `stat' SE differs"
    }
    if !(abs(e(rss)/`rss' - 1) < 1e-9) bcfail "B19 `p' `mode' RSS differs"
    di "B19 `p' `mode' att=" _b[main_att] " ame=" _b[main_ame] " rss=" e(rss)
  }
}
global BC_NLEG = ${BC_NLEG} + 1

* B20. Under poisson only the second control passes through wooldid_ccabs.
* A direct Poisson fit retains x's small values for the shared time slopes
* and uses ordinary units only for the separate cohort slopes.
clear
set seed 28216
qui set obs 240
gen int id = _n
gen byte g = cond(id<=60, 4, cond(id<=120, 6, cond(id<=180, 98, 99)))
gen int onset = cond(g>90, ., g)
qui expand 8
bysort id: gen byte t = _n
gen double x0 = rnormal() + cond(g==99, (t-4.5)*.9, 0)
gen double x = cond(g==99, 2e-6*x0, x0)
gen double z = rnormal()
gen double y = exp(.1*t + .25*(t>=onset) + .1*z + .28*x0 + .07*rnormal())
foreach v in x z {
  forvalues j = 2/8 {
    gen double p`v'`j' = `v'*(t==`j')
  }
}
foreach c in 44 45 46 47 48 66 67 68 {
  gen byte cell`c' = g*10+t==`c'
  foreach v in x z {
    qui sum `v' if cell`c', meanonly
    gen double dm`v'`c' = cell`c'*(`v'-r(mean))
  }
}
qui poisson y i.g i.t i.g#c.x0 i.g#c.z px* pz* cell* dmx* dmz*, vce(cluster id)
local ll = e(ll)
qui lincom (cell44+cell45+cell46+cell47+cell48+cell66+cell67+cell68)/8
local b = r(estimate)
local se = r(se)
drop px* pz* cell* dmx* dmz*
foreach order in "x z" "z x" {
  qui wooldid y g t onset, woolcontrols(`order') poisson cluster(id)
  if !(abs(_b[main_att] - `b') < 1e-5*`se') bcfail "B20 `order' ATT differs from direct Poisson"
  if !(abs(_se[main_att]/`se' - 1) < 1e-5) bcfail "B20 `order' SE differs"
  if !(abs(e(ll)/`ll' - 1) < 1e-9) bcfail "B20 `order' log likelihood differs"
  di "B20 `order' att=" _b[main_att] " se=" _se[main_att]
}
global BC_NLEG = ${BC_NLEG} + 1

* B21. The first three bins have the same weighted series. Squaring the
* second would underflow. The third has a large offset and the fourth is
* flat to rounding. Rows outside the sample must have no bearing on the fit.
clear
qui set obs 16
gen byte g = 1
gen byte bin = ceil(_n/4)
gen double w = 1 + mod(_n-1,4)
gen double x = w
qui replace x = w*1e-180 if bin==2
qui replace x = 1e10 + w if bin==3
qui replace x = 1e10 + 1e-4*w if bin==4
gen byte keep = 1
qui expand 2, gen(extra)
qui replace keep = 0 if extra
qui replace x = -1e12 if extra
wooldid_ccabs, by(g bin) ct(x) wt(w) ifs(keep==1) out(z1 z2 z3)
* The weighted mean of 1,2,3,4 is 3. The next two central moments are 1 and -.6.
local mu1 0
local mu2 1
local mu3 -.6
foreach p in 1 2 3 {
  cap assert abs(z`p' - ((w-3)^`p' - (`mu`p''))) < 1e-10 if keep & bin<=3
  if _rc bcfail "B21 power `p' changed with scale or offset"
  cap assert z`p'==1 if keep & bin==4
  if _rc bcfail "B21 rounding-scale group gained a slope"
  cap assert missing(z`p') if !keep
  if _rc bcfail "B21 unexpectedly populated excluded rows"
}
global BC_NLEG = ${BC_NLEG} + 1

if ${BC_NLEG} != 21 bcfail "legs run: ${BC_NLEG}, want 21"
if $BC_FAILS == 0 di as result "BYCONTROLS_ALL_PASS"
else di as error "BYCONTROLS_FAILS=$BC_FAILS"

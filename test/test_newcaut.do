* test_newcaut.do - a refusal on the designs that trigger it and on a healthy design that
* must run, and two cautions about dropped interacted terms.
*   N1-N7 lattice within-piece refusal: under lattice(), a treated cohort-period-by-lattice-bin
*         piece with a single nonzero dose has no slope of its own, and the run stops with
*         r(322) and the count. Designs p3b (the bin-3 piece is single-valued) and q1 (the
*         base-bin piece is), each with the count; a healthy lattice stays silent; safety(off)
*         does not lift the refusal; verbose prints the dropped-term lines, then the refusal.
*         The boundary: p3b2 (every bin-3 piece holds exactly two dose values) runs with no
*         refusal; p3b1 (one piece single-valued, at t = 5) refuses with count 1, at default
*         safety and under safety(off).
*   N17-N19 the same refusal for a treated cell whose dose varies while each of its pieces holds
*         one value (every dose slope of the cell drops): supplied lattice, safety(off),
*         lattice(all 2), byTreated; with the cell excluded the run carries the pinned att and ame.
*   N20-N21 the same refusal under contreatcontrols(untreatedZero), where a single-valued piece
*         drops its piece dummy and keeps its slope: one piece, under safety(off), a cell whose
*         rows all hold one dose; a lattice whose pieces vary carries the pinned att and ame.
*   N22   the untreatedZero refusal of a dropped slope term in a treated cell with a nonzero
*         dose prints its error with the number of such terms (contreatpoly(3)), and safety(off)
*         lifts it; under a lattice a dropped treated piece dummy stops the run first, with the
*         dropped cohort-period dummy error; an all-zero woolcontrols() cell-slope column is not
*         a dropped term and stops nothing.
*   N14   the dropped-interacted-term caution without a lattice (a woolcontrols() cell slope
*         collinear with another control's in one cell): its "Re-estimate with option verbose"
*         line prints when verbose is off and not under verbose.
*   N14c-N14d under verbose, the dropped-term lines of N14's design: the "For reference" line
*         ends with a full stop, and the sentence naming the problem values of i and relative-t
*         is one paragraph (one line at linesize 255).
*   N15   the woolcontrols() inertness caution prints on the observed run of a randinf() in
*         fast mode (fastnose), and under a fastnose typed without randinf() too.
*   N16   the att of N15's design, without and with randinf(), on the noise-free outcome of
*         dta_binary's DGP equals the true att (1e-10).
* Needles are searched in a named text log after it is closed, so the echoed commands never
* hold them. Run from test/: "<stata>" -e do test_newcaut.do -> expect NEWCAUT_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

cap program drop nclog
program define nclog, rclass
  * nclog <logfile> <needle>: 1 if the needle appears on one line of the closed log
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

cap program drop mkct2
program define mkct2
  args mode
  clear
  set seed 4243
  set obs 300
  gen unit = _n
  gen i = ceil(unit/60)
  gen ttre = cond(i<=3, 4, .)
  gen double d = 3*runiform()
  if inlist("`mode'", "p3b", "p3b2", "p3b1") replace d = 2.5 if i==1 & d>=2
  if "`mode'" == "q1" replace d = 0.5 if i==1 & d<1
  * p3b2: one bin-3 unit of cohort 1 at 2.7, so every bin-3 piece holds two dose values
  if "`mode'" == "p3b2" {
    qui sum unit if i==1 & d==2.5
    replace d = 2.7 if unit==r(min)
  }
  expand 6
  bysort unit: gen t = _n
  * p3b1: the bin-3 doses of cohort 1 vary by row except at t = 5, so one piece is single-valued
  if "`mode'" == "p3b1" replace d = 2.5 + 0.4*runiform() if i==1 & d==2.5 & t!=5
  gen tr = (t>=ttre & ttre<.)
  gen lat = 1 + (d>=1) + (d>=2)
  gen double eff = cond(lat==1, d, cond(lat==2, 3*d, 5*d))
  gen double y = 0.5*d + t + tr*(1 + eff) + 0.01*rnormal()
end

* the refusal's text, split so no echoed line of this file can carry it whole
local ct2a "treated cohort-period-by-lattice-bin"
local ct2b "piece(s) have no within-piece variation in d"

* ---- N1-N4, N6-N7: the refusal on designs p3b and q1, a healthy lattice, under safety(off),
* and the boundary designs
foreach leg in "N1 p3b 3" "N2 q1 3" "N3 healthy 0" "N3b healthy 0 safety(off)" "N4 p3b 3 safety(off)" "N4b q1 3 safety(off)" "N6 p3b2 0" "N7 p3b1 1" "N7b p3b1 1 safety(off)" {
  local tag : word 1 of `leg'
  local mode : word 2 of `leg'
  local want : word 3 of `leg'
  local extra : word 4 of `leg'
  mkct2 `mode'
  qui log using newcaut_ct2.txt, text replace name(nc)
  cap noi wooldid y i t ttre, att contreat(d) contreatcontrols(basic) lattice(lat) `extra'
  local rc = _rc
  qui log close nc
  nclog newcaut_ct2.txt "`ct2a' `ct2b'"
  local any = r(found)
  nclog newcaut_ct2.txt "Error: `want' `ct2a' `ct2b'."
  local hit = r(found)
  cap erase newcaut_ct2.txt
  if `want' > 0 local ok = `rc' == 322 & `hit' == 1 & `any' == 1
  else local ok = `rc' == 0 & `any' == 0
  if `ok' di as result "`tag' PASS: within-piece refusal [`mode' `extra'] rc=`rc' lines=`any' (want count `want')"
  else {
    di as error "`tag' FAIL: within-piece refusal [`mode' `extra'] rc=`rc' lines=`any' with count `want'=`hit'"
    local ++fails
  }
}

* ---- N5: verbose prints the dropped-term lines under a lattice, with neither the "this is
* likely innocuous" lattice wording nor the borrowed-slope line, and then the refusal once
mkct2 p3b
qui log using newcaut_v.txt, text replace name(nc)
cap noi wooldid y i t ttre, att contreat(d) contreatcontrols(basic) lattice(lat) verbose
local rc = _rc
qui log close nc
local o1 "If using a lattice,"
local o2 "this is likely innocuous"
nclog newcaut_v.txt "`o1' `o2'"
local old = r(found)
local v1 "Under a lattice a dropped piece takes the slope"
local v2 "of another bin in its cell"
nclog newcaut_v.txt "`v1' `v2'"
local new = r(found)
nclog newcaut_v.txt "This could imply your results are not identified"
local idl = r(found)
nclog newcaut_v.txt "Error: 3 `ct2a' `ct2b'."
local c2 = r(found)
cap erase newcaut_v.txt
if `rc' == 322 & `old' == 0 & `new' == 0 & `idl' >= 1 & `c2' == 1 di as result "N5 PASS: verbose prints the dropped-term lines (`idl'x) without the borrowed-slope line, not the old one, and the refusal once"
else {
  di as error "N5 FAIL: rc=`rc' old line=`old' borrowed-slope line=`new' (want 0) identification line=`idl' refusal=`c2'"
  local ++fails
}

* ---- the dta_cont fixture N17-N22 run on. Its outcome is y = 2*intensity + 3*i - 2*t +
* treated*intensity + noise, so a leg that rewrites the dose d of some rows moves y by the
* same dose effect (2 + treated per unit of dose) and keeps the fixture's dose response
use "`DATA'/dta_cont", clear
sort i t, stable
qui gen byte post = ttre < . & t >= ttre
tempfile cont
qui save `cont'

cap program drop ncrun
program define ncrun, rclass
  * ncrun <logfile> <command>: runs the command with its output alone in a named text log
  gettoken lf 0 : 0
  qui log using `lf', text replace name(ncr)
  cap noi `0'
  local rc = _rc
  qui log close ncr
  return scalar rc = `rc'
end
cap program drop ncfull
program define ncfull, rclass
  * ncfull <logfile> <needle>: how often the needle appears in the closed log, with the lines
  * Stata wraps at the line size ("> " continuations) joined first
  args lf needle
  tempname s
  scalar `s' = fileread("`lf'")
  scalar `s' = subinstr(`s', char(10) + "> ", "", .)
  * and wooldid's messages are SMCL paragraphs that wrap between words with a 4-column
  * continuation: rejoin those too (the untreatedZero error is longer than a 255-column line)
  scalar `s' = subinstr(`s', char(10) + "    ", " ", .)
  return scalar found = (strlen(`s') - strlen(subinstr(`s', `"`needle'"', "", .))) / strlen(`"`needle'"')
end
cap program drop ncpin
program define ncpin, rclass
  * ncpin <att> <ame>: 1 when the stored main:att and main:ame equal the pinned values (1e-10)
  args pa pm
  tempname W
  matrix `W' = e(wdidmainresults)
  local a = `W'[rownumb(`W', "main:att"), 1]
  local m = `W'[rownumb(`W', "main:ame"), 1]
  return scalar ok = reldif(`a', `pa') <= 1e-10 & reldif(`m', `pm') <= 1e-10
  return local got "att `a' ame `m'"
end

* ---- N17-N19: a treated cell whose dose varies while each of its lattice pieces holds one
* value. In cell (i 1, t 7) the dose is 9 on the rows at or below the cell's median and 11 above
* it; the supplied lattice latv splits at 10, and lattice(all 2) at the sample median, so that
* cell has two single-valued pieces and no other treated piece has one. Every dose slope of the
* cell drops, which would put its rows into the ame at slope zero: the run is refused with the
* count at default safety (N17), under safety(off) (N17b), with lattice(all 2) (N18) and under
* byTreated (N18b). With that cell excluded the supplied lattice runs, with the pinned att and
* ame (N19)
use `cont', clear
qui sum intensity if i == 1 & t == 7, detail
qui gen double d = cond(i == 1 & t == 7, cond(intensity <= r(p50), 9, 11), intensity)
qui gen double yd = y + (2 + post)*(d - intensity)
qui gen byte latv = 1 + (d > 10)
foreach leg in "N17 2 basic latv" "N17b 2 basic latv safety(off)" "N18 2 basic all_2" "N18b 2 byTreated latv" {
  local tag : word 1 of `leg'
  local want : word 2 of `leg'
  local cct : word 3 of `leg'
  local lat : word 4 of `leg'
  local lat : subinstr local lat "_" " "
  local extra : word 5 of `leg'
  ncrun newcaut_a.txt wooldid yd i t ttre, contreat(d) contreatcontrols(`cct') lattice(`lat') `extra'
  local rc = r(rc)
  nclog newcaut_a.txt "`ct2a' `ct2b'"
  local any = r(found)
  nclog newcaut_a.txt "Error: `want' `ct2a' `ct2b'."
  local hit = r(found)
  cap erase newcaut_a.txt
  if `rc' == 322 & `hit' == 1 & `any' == 1 di as result "`tag' PASS: a varying cell of single-valued pieces is refused [`cct' lattice(`lat') `extra'] rc=`rc' count `want'"
  else {
    di as error "`tag' FAIL: [`cct' lattice(`lat') `extra'] rc=`rc' refusal lines=`any' with count `want'=`hit' (want rc 322, once)"
    local ++fails
  }
}
ncrun newcaut_a.txt wooldid yd i t ttre if !(i == 1 & t == 7), contreat(d) contreatcontrols(basic) lattice(latv)
local rc = r(rc)
nclog newcaut_a.txt "`ct2a' `ct2b'"
local any = r(found)
cap erase newcaut_a.txt
local pin 0
if `rc' == 0 {
  ncpin 10.007280282522984 .99557256572941422
  local pin = r(ok)
  local got "`r(got)'"
}
if `rc' == 0 & `any' == 0 & `pin' == 1 di as result "N19 PASS: with the cell excluded the lattice runs, no refusal, att and ame as pinned"
else {
  di as error "N19 FAIL: rc=`rc' refusal lines=`any' pinned=`pin' (`got')"
  local ++fails
}

* ---- N20-N21: under contreatcontrols(untreatedZero), with a dose of zero outside the treated
* post-onset rows and a lattice that splits those rows at 10 (one bin elsewhere). A treated
* piece with a single nonzero dose drops its piece dummy and keeps its slope, which then carries
* the piece's level: the run is refused with the count at default safety (N20: the 5 bin-2 rows
* of cell (i 1, t 7) at 11) and under safety(off) (N20b), and so is a cell whose rows all hold
* one dose, here 11 (N20c, two pieces). The same lattice on the unmodified dose, whose pieces
* all vary, runs with the pinned att and ame (N21)
use `cont', clear
qui gen double dz = cond(post, intensity, 0)
qui gen byte latp = cond(post, 1 + (intensity > 10), 1)
foreach leg in "N20 1 piece" "N20b 1 piece safety(off)" "N20c 2 cell" {
  local tag : word 1 of `leg'
  local want : word 2 of `leg'
  local what : word 3 of `leg'
  local extra : word 4 of `leg'
  cap drop d yd
  if "`what'" == "piece" qui gen double d = cond(i == 1 & t == 7 & latp == 2, 11, dz)
  else qui gen double d = cond(i == 1 & t == 7, 11, dz)
  qui gen double yd = y + 3*(d - dz)
  ncrun newcaut_b.txt wooldid yd i t ttre, contreat(d) contreatcontrols(untreatedZero) lattice(latp) `extra'
  local rc = r(rc)
  nclog newcaut_b.txt "`ct2a' `ct2b'"
  local any = r(found)
  nclog newcaut_b.txt "Error: `want' `ct2a' `ct2b'."
  local hit = r(found)
  cap erase newcaut_b.txt
  if `rc' == 322 & `hit' == 1 & `any' == 1 di as result "`tag' PASS: untreatedZero, a single-valued `what' is refused [`extra'] rc=`rc' count `want'"
  else {
    di as error "`tag' FAIL: untreatedZero `what' [`extra'] rc=`rc' refusal lines=`any' with count `want'=`hit' (want rc 322, once)"
    local ++fails
  }
}
cap drop d
qui gen double d = dz
ncrun newcaut_b.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) lattice(latp)
local rc = r(rc)
nclog newcaut_b.txt "`ct2a' `ct2b'"
local any = r(found)
cap erase newcaut_b.txt
local pin 0
if `rc' == 0 {
  ncpin 10.085984193484062 2.9948422157616386
  local pin = r(ok)
  local got "`r(got)'"
}
if `rc' == 0 & `any' == 0 & `pin' == 1 di as result "N21 PASS: untreatedZero with varying pieces runs, no refusal, att and ame as pinned"
else {
  di as error "N21 FAIL: rc=`rc' refusal lines=`any' pinned=`pin' (`got')"
  local ++fails
}

* ---- N22: the untreatedZero refusal of a dropped dose-slope or woolcontrols() slope term in a
* treated cell with a nonzero dose prints its error with the number of such terms, then stops
* r(322). On the dose of N21: contreatpoly(3) on the raw dose drops 19 of its cells' linear and
* quadratic slopes (N22a). Under the lattice of N21's unmodified rows split at 10 everywhere
* (N22b) the treated piece dummies drop as well, and a dropped treated piece dummy stops the run
* first, with the dropped cohort-period dummy error, so the slope error never prints. A
* woolcontrols() control constant in cell (i 1, t 7), with its slopes as regressors, gives that
* cell an all-zero slope column, which is not a dropped term: the run carries on with no error
* and no dropped-term caution (N22c). safety(off) lifts the stop and prints no such line; the
* run carries the pinned att and ame (N22d). Under verbose the error leaves out its pointer to
* verbose (N22e)
local uz1 "Error: under contreatcontrols(untreatedZero),"
local uz2 "dose-slope or woolcontrols() slope term(s) of treated cohort-period cells with nonzero d"
local uz3 "were dropped for multicollinearity. Re-estimate with option verbose for details on what"
local uz4 "was dropped, or specify safety(off) to proceed anyway."
qui gen byte latd = 1 + (intensity > 10)
set seed 99
qui gen double wc = rnormal()
qui replace wc = 0.5 if i == 1 & t == 7
foreach leg in "N22a 19 contreatpoly(3)" {
  local tag : word 1 of `leg'
  local want : word 2 of `leg'
  local opts : word 3 of `leg'
  local opts : subinstr local opts "_" " ", all
  ncrun newcaut_d.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) `opts'
  local rc = r(rc)
  ncfull newcaut_d.txt "`uz1'"
  local any = r(found)
  ncfull newcaut_d.txt "`uz1' `want' `uz2' `uz3' `uz4'"
  local hit = r(found)
  cap erase newcaut_d.txt
  if `rc' == 322 & `hit' == 1 & `any' == 1 di as result "`tag' PASS: the untreatedZero stop prints its error once with count `want' [`opts'] rc=`rc'"
  else {
    di as error "`tag' FAIL: [`opts'] rc=`rc' error lines=`any' with count `want'=`hit' (want rc 322, once)"
    local ++fails
  }
}
* N22b: the dropped treated piece dummy stops the run r(322) with the dropped cohort-period dummy
* error (once, naming the first such cell), before the slope error
local n22d1 "Error: a treated cohort-period dummy coefficient was dropped for multicollinearity."
local n22d2 "The problem seems to be with the treatment dummy for i == 1, relative-t == 0"
ncrun newcaut_d.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) contreatpoly(3) lattice(latd)
local rc = r(rc)
ncfull newcaut_d.txt "`uz1'"
local any = r(found)
ncfull newcaut_d.txt "`n22d1'"
local hit = r(found)
ncfull newcaut_d.txt "`n22d2'"
local hit2 = r(found)
cap erase newcaut_d.txt
if `rc' == 322 & `hit' == 1 & `hit2' == 1 & `any' == 0 di as result "N22b PASS: under a lattice the dropped piece dummy stops the run with the dropped-dummy error, no slope error rc=`rc'"
else {
  di as error "N22b FAIL: [contreatpoly(3) lattice(latd)] rc=`rc' dropped-dummy error=`hit' cell line=`hit2' slope error=`any' (want rc 322, 1, 1, 0)"
  local ++fails
}
* N22c: an all-zero woolcontrols() cell-slope column is not a dropped term
local n22cc "Caution: a treatment period coefficient interacted with something"
ncrun newcaut_d.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) woolcontrols(wc, noabsorb)
local rc = r(rc)
ncfull newcaut_d.txt "`uz1'"
local any = r(found)
ncfull newcaut_d.txt "`n22cc'"
local hc = r(found)
cap erase newcaut_d.txt
local attok 0
if `rc' == 0 {
  tempname W
  matrix `W' = e(wdidmainresults)
  local attok = `W'[rownumb(`W', "main:att"), 1] < . & `W'[rownumb(`W', "main:ame"), 1] < .
}
if `rc' == 0 & `any' == 0 & `hc' == 0 & `attok' == 1 di as result "N22c PASS: an all-zero woolcontrols() cell-slope column stops nothing and draws no caution rc=`rc'"
else {
  di as error "N22c FAIL: [woolcontrols(wc, noabsorb)] rc=`rc' slope error=`any' dropped-term caution=`hc' att and ame carried=`attok' (want rc 0, 0, 0, 1)"
  local ++fails
}
* N22e: under verbose the dropped terms are listed above the error, so its pointer to verbose is
* left out
ncrun newcaut_d.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) contreatpoly(3) verbose
local rc = r(rc)
ncfull newcaut_d.txt "`uz1'"
local any = r(found)
ncfull newcaut_d.txt "`uz1' 19 `uz2' were dropped for multicollinearity. Specify safety(off) to proceed anyway."
local hit = r(found)
ncfull newcaut_d.txt "Re-estimate with option verbose for details on what was dropped, or specify safety(off)"
local ptr = r(found)
cap erase newcaut_d.txt
if `rc' == 322 & `any' == 1 & `hit' == 1 & `ptr' == 0 di as result "N22e PASS: under verbose the untreatedZero error leaves out the pointer to verbose rc=`rc'"
else {
  di as error "N22e FAIL: rc=`rc' error lines=`any' verbose form=`hit' pointer=`ptr' (want 322, 1, 1, 0)"
  local ++fails
}
ncrun newcaut_d.txt wooldid y i t ttre, contreat(d) contreatcontrols(untreatedZero) contreatpoly(3) safety(off)
local rc = r(rc)
ncfull newcaut_d.txt "`uz1'"
local any = r(found)
cap erase newcaut_d.txt
local pin 0
if `rc' == 0 {
  ncpin 10.085984193484126 3.0002642431559856
  local pin = r(ok)
  local got "`r(got)'"
}
if `rc' == 0 & `any' == 0 & `pin' == 1 di as result "N22d PASS: safety(off) lifts the untreatedZero stop, no error line, att and ame as pinned"
else {
  di as error "N22d FAIL: rc=`rc' error lines=`any' pinned=`pin' (`got')"
  local ++fails
}

* ---- the dta_binary fixture N14-N16 run on
use "`DATA'/dta_binary", clear
tempfile bin
save `bin'

* ---- N14: the dropped-interacted-term caution (no lattice) tells the user to re-estimate with
* verbose only when verbose is off. With i the onset cohort, two woolcontrols() controls x1 and x2
* vary within every treated cell, and in one of them (the cohort treated in 2005, in 2006) x2 is
* twice x1, so that cell's slope on x2 is collinear with its slope on x1 and is dropped. The runs
* carry noabsorb, where the cell slopes are regressors with names in e(b)
local n14c "Caution: a treatment period coefficient interacted with something"
local n14v "Re-estimate with option verbose for details on what was dropped."
foreach leg in "N14a" "N14b verbose" {
  local tag : word 1 of `leg'
  local vb : word 2 of `leg'
  use `bin', clear
  qui gen long coh = cond(ttre < ., ttre, 1)
  qui gen double x1 = mod(i, 7)/3 + mod(i, 3)
  qui gen double x2 = mod(i, 5)/2 + mod(i, 4)/3
  qui replace x2 = 2*x1 if ttre == 2005 & t == 2006
  cap erase newcaut_n14.txt
  qui log using newcaut_n14.txt, text replace name(n14)
  cap noi wooldid y coh t ttre, att woolcontrols(x1 x2, noabsorb) `vb'
  local rc = _rc
  qui log close n14
  nclog newcaut_n14.txt "`n14c'"
  local hc = r(found)
  nclog newcaut_n14.txt "`n14v'"
  local hv = r(found)
  cap erase newcaut_n14.txt
  local want = cond("`vb'" == "", 1, 0)
  if `rc' == 0 & `hc' == 1 & `hv' == `want' di as result "`tag' PASS: rc 0, caution `hc', verbose pointer `hv' (want `want')"
  else {
    di as error "`tag' FAIL: rc `rc', caution `hc', verbose pointer `hv' (want `want')"
    local ++fails
  }
}

* ---- N14c-N14d: under verbose, N14's design prints the dropped term's cell. The "For reference"
* line names the internal _i, _t and targetflag variables (tempvar names, not pinned) and ends
* with a full stop (N14c). The sentence naming the cell's values of i and relative-t (2005, 1)
* is one paragraph, so at linesize 255 it is whole on one line (N14d)
cap program drop ncstop
program define ncstop, rclass
  * ncstop <logfile> <needle>: how many lines of the closed log hold the needle, and how many of
  * those end with a full stop
  args lf needle
  tempname fh
  local found 0
  local stop 0
  file open `fh' using "`lf'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`needle'"') != 0 {
      local found = `found' + 1
      if substr(strrtrim(`"`macval(line)'"'), -1, 1) == "." local stop = `stop' + 1
    }
    file read `fh' line
  }
  file close `fh'
  return scalar found = `found'
  return scalar stop = `stop'
end
local n14r "For reference, _i is"
local n14t "and targetflag is"
local n14g1 "Given we are looking at something with an _i _t (other items here) structure,"
local n14g2 "the problem values of coh and relative-t are 2005, 1."
use `bin', clear
qui gen long coh = cond(ttre < ., ttre, 1)
qui gen double x1 = mod(i, 7)/3 + mod(i, 3)
qui gen double x2 = mod(i, 5)/2 + mod(i, 4)/3
qui replace x2 = 2*x1 if ttre == 2005 & t == 2006
cap erase newcaut_n14.txt
qui log using newcaut_n14.txt, text replace name(n14)
cap noi wooldid y coh t ttre, att woolcontrols(x1 x2, noabsorb) verbose
local rc = _rc
qui log close n14
nclog newcaut_n14.txt "`n14r' "
local hr = r(found)
ncstop newcaut_n14.txt "`n14t' "
local ht = r(found)
local hs = r(stop)
nclog newcaut_n14.txt "Given we are looking at"
local hg = r(found)
nclog newcaut_n14.txt "`n14g1' `n14g2'"
local hw = r(found)
cap erase newcaut_n14.txt
if `rc' == 0 & `hr' == 1 & `hs' == 1 & `ht' == 1 di as result "N14c PASS: rc 0, the For reference line once, ending with a full stop"
else {
  di as error "N14c FAIL: rc `rc', For reference lines `hr', targetflag lines `ht', of them ending with a full stop `hs' (want rc 0, 1, 1, 1)"
  local ++fails
}
if `rc' == 0 & `hg' == 1 & `hw' == 1 di as result "N14d PASS: rc 0, the problem-values sentence whole on one line, once"
else {
  di as error "N14d FAIL: rc `rc', lines with the sentence's start `hg', lines with the whole sentence `hw' (want rc 0, 1, 1)"
  local ++fails
}

* ---- N15: the woolcontrols() inertness caution under randinf() in fast mode. With i the unit
* and xc constant within each cohort (so it does not vary within any treated cell)
* randinf() with fastnose runs in fast mode, and its observed run prints the caution once, with
* the att rows carrying their randomization inference p (N15a). A fastnose typed without
* randinf() runs the scan as well: the caution prints once and the att carries its estimate
* (fast mode computes no standard error or p) (N15b). The runs carry noabsorb: on this unit-level
* i the default's absorbed slopes take a treated cell's dummy and stop the run r(322)
local n15c "Caution: the woolcontrols() control xc does not vary within any treated cohort-period cell, so it adds no cell slope terms."
foreach leg in "N15a randinf(shuffle)_reps(20)_rseed(1)_fastnose 1" "N15b fastnose 1" {
  local tag : word 1 of `leg'
  local opts : word 2 of `leg'
  local opts : subinstr local opts "_" " ", all
  local want : word 3 of `leg'
  use `bin', clear
  qui gen double xc = cond(ttre < ., ttre - 2000, 0)
  cap erase newcaut_n15.txt
  qui log using newcaut_n15.txt, text replace name(n15)
  cap noi wooldid y i t ttre, att cluster(i) woolcontrols(xc, noabsorb) `opts'
  local rc = _rc
  qui log close n15
  nclog newcaut_n15.txt "`n15c'"
  local hc = r(found)
  cap erase newcaut_n15.txt
  local attok 0
  if `rc' == 0 {
    tempname W
    matrix `W' = e(wdidmainresults)
    local r = rownumb(`W', "main:att")
    if strpos("`opts'", "randinf") local attok = `W'[`r', 1] < . & `W'[`r', 4] < .
    else local attok = `W'[`r', 1] < .
  }
  if `rc' == 0 & `hc' == `want' & `attok' == 1 di as result "`tag' PASS: rc 0, woolcontrols() caution `hc' (want `want'), main:att carried"
  else {
    di as error "`tag' FAIL: rc `rc', woolcontrols() caution `hc' (want `want'), main:att carried `attok'"
    local ++fails
  }
}

* ---- N16: the numbers of N15's design, without and with randinf(). From 2008 on the untreated
* rows are the never-treated ones alone, where xc is 0, so the noisy att rests on how the
* period-by-xc slopes of those periods are normalized. The noise-free outcome, dta_binary's DGP
* (test/mkdata.do) without its noise term, has no xc term: the att of each run must be its true
* att, the mean of eff over the treated rows
foreach leg in "N16a" "N16b cluster(i)_randinf(shuffle)_reps(20)_rseed(1)_fastnose" {
  local tag : word 1 of `leg'
  local opts : word 2 of `leg'
  local opts : subinstr local opts "_" " ", all
  use `bin', clear
  qui gen double xc = cond(ttre < ., ttre - 2000, 0)
  qui gen double ynf = 2 + ife + 0.05*(t - 2000) + eff*(t >= ttre & ttre < .)
  qui sum eff if t >= ttre & ttre < .
  local tr = r(mean)
  cap qui wooldid ynf i t ttre, att woolcontrols(xc, noabsorb) `opts'
  local rc = _rc
  local a .
  if `rc' == 0 {
    tempname W
    matrix `W' = e(wdidmainresults)
    local a = `W'[rownumb(`W', "main:att"), 1]
  }
  if `rc' == 0 & abs(`a' - `tr') < 1e-10 di as result "`tag' PASS: rc 0, att " %16.12f `a' " vs the true " %16.12f `tr'
  else {
    di as error "`tag' FAIL: rc `rc', att `a' vs the true `tr' (want within 1e-10)"
    local ++fails
  }
}

if `fails' == 0 di as result "NEWCAUT_ALL_PASS"
else di as error "NEWCAUT_FAILS=`fails'"
exit, clear

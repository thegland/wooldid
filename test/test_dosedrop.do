* test_dosedrop.do - certification of the dose-term screen under contreat().
* The treated block is cell##[lattice##]dose polynomial. When the dose is far from zero relative
* to its spread within the treated cells, the regression's collinearity sweep can omit dose terms
* of treated cells that the cells identify, or keep the block's pooled dose terms, which duplicate
* the contreatcontrols() terms; the ame rows are then wrong and the att rows can be. The screen
* counts, per treated cell and power, the lattice bins holding more than contreatpoly() distinct
* dose values against the cell's live dose terms. A failing observed fit is refused, r(322).
* When working safety is off (typed, or under contreatwithin) the same text is a caution.
* A failing replication is discarded under either setting.
*   E legs  refused: no lattice; lattice (the lattice phrase); under contreatelasticity (no
*           centering sentence); under verbose (the older caution lists the dropped terms); under
*           bootstrap() and randinf(); the pooled terms kept, linear and poisson; without verbose
*           the older caution on a dropped interacted term is not printed for the cells the
*           screen names, and is printed for a cell it does not name
*   C legs  safety(off): the caution once, including when all bootstrap fits fail
*   S legs  nothing from the screen: a dose near zero, with and without a lattice; the centered
*           twin; contreatpoly(1); untreatedZero (its own refusal, and nothing under safety(off));
*           a lattice refusal; a dose slope typed into fe() (the older caution prints there); a
*           quietly failed replication; and a lattice variable named in full and by an abbreviation
*   U legs  the count on a posted coefficient stripe: nothing short; a cell short of one term;
*           an omitted term whose bin holds one dose value; pooled terms kept; the lattice
*           variable named by an abbreviation; a bin with many rows on one dose value; the count
*           per power at contreatpoly(2) and its threshold from both sides; r(), the sort order
*           and the tie-breaking random state as they were; and the two forms of the text from
*           the message program
*   T legs  the screen marks a wrong fit: under safety(off) the far dose moves the ame against
*           the same dose shifted to zero, and the centered twin does not
*   B legs  a clean observed fit with four failed bootstrap draws, including the failure
*           monitor, the retained estimates and a shifted twin with all draws estimable
*   R and J legs  exact randomization inference and BCa delete-one-cluster fits
* Run from test/:  "<stata>" -e do test_dosedrop.do   -> expect DOSEDROP_ALL_PASS
clear all
set more off
set graphics off
set linesize 255

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global DD_FAILS 0
global DD_N 0
cap prog drop ddfail
prog def ddfail
  di as error `"`0'"'
  global DD_FAILS = ${DD_FAILS} + 1
end

* ---------------------------------------------------------------- data
clear
set seed 2057
qui set obs 400
gen long id = _n
gen double u = runiform()
gen coh = cond(u < .375, 4, cond(u < .75, 6, .))
gen double dbase = 1 + 2*runiform()
gen double w = .5 + runiform()
gen double ai = rnormal()
qui expand 8
bysort id: gen int t = _n
gen cohort = cond(missing(coh), 99, coh)
gen byte post = t >= coh & coh < .
gen double d0 = dbase + .6*rnormal()
gen double y = ai + .15*t + .3*d0 - .04*d0^2*(cohort == 99) + .02*t*d0 + post*(.8 + .5*d0 - .05*d0^2) + rnormal()
gen double yp = rpoisson(exp(.1*ai + .05*t + .1*d0 + post*.3))
gen double d100 = d0 + 100
gen double d20 = d0 + 20
qui summarize d100
gen double d100c = d100 - r(mean)
* the dose of every treated cell before onset set to zero: with a lattice, a refusal
gen double dzp = cond(coh < . & t < coh, 0, d20)
* the far dose with one treated cell on two dose values: that cell's higher powers drop, and the
* screen does not name it
gen double d100b = d100
qui replace d100b = 100 + mod(id, 2) if cohort == 4 & t == 5
* a ready-made lattice variable on the dose near zero
gen byte latbin0 = 1 + (d0 > 1.6) + (d0 > 2.4)
drop u ai post dbase w
sort id t
tempfile dddata
qui save `dddata'
global DD_DATA `"`dddata'"'
global DD_B cluster(id) fe(id) esprelength(2) espostlength(2)
global DD_NEW "estimated AMEs are probably wrong"
global DD_TXT "estimated AMEs are probably wrong, as may be the ATTs. Issue: failed continuous treatment multicollinearity checks, usually generated when the continuous treatment variable has a large mean relative to its variance"
global DD_CEN "Centering the continuous treatment variable might fix this."
global DD_OLD "a treatment period coefficient interacted with something"

* ddrun : command      runs the command on the data and keeps its output, blanks squeezed and
*                      lines joined, in the Mata global ddtxt; the return code in $DD_RC
cap prog drop ddrun
prog def ddrun
  gettoken colon 0 : 0
  use `"$DD_DATA"', clear
  tempname ddlog
  tempfile ddlogf
  qui log using `"`ddlogf'"', text replace name(`ddlog')
  cap noi `0'
  global DD_RC = _rc
  qui log close `ddlog'
  mata: ddtxt = stritrim(subinstr(subinstr(subinstr(cat(st_local("ddlogf")), char(13), ""), char(9), " "), "> ", ""))
  mata: ddtxt = stritrim(invtokens(ddtxt', " "))
end

* ddsee LEG WANTRC TIMES "text"   the last ddrun returned WANTRC and printed text TIMES times
cap prog drop ddsee
prog def ddsee
  args leg want times text
  global DD_N = ${DD_N} + 1
  mata: st_local("n", strofreal((strlen(ddtxt) - strlen(subinstr(ddtxt, st_local("text"), "")))/strlen(st_local("text"))))
  di "`leg' rc=${DD_RC} want=`want' printed=`n' want=`times'"
  if ${DD_RC} != `want' | `n' != `times' ddfail `"`leg' FAIL: rc ${DD_RC} (want `want'), printed `n' time(s) (want `times'): `text'"'
end

* ---------------------------------------------------------------- E: refused
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) $DD_B
ddsee E1 322 1 "Error: $DD_TXT (within i-t cells). $DD_CEN"
ddsee E2 322 0 "Caution: $DD_NEW"
ddsee E3 322 0 "$DD_OLD"

ddrun : wooldid y cohort t coh, contreat(d20) contreatcontrols(byTime) contreatpoly(3) lattice(all 3) $DD_B
ddsee E4 322 1 "Error: $DD_TXT (within i-t by lattice bin cells). $DD_CEN"

ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) contreatelasticity $DD_B
ddsee E5 322 1 "Error: $DD_TXT (within i-t cells)."
ddsee E6 322 0 "Centering the continuous treatment variable"

* under verbose the older caution keeps its listing of the dropped terms
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) verbose $DD_B
ddsee E7 322 1 "Error: $DD_TXT (within i-t cells). $DD_CEN"
ddsee E8 322 1 "$DD_OLD"

ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) bootstrap(standard) reps(3) rseed(11) $DD_B
ddsee E9 322 1 "Error: $DD_NEW"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) randinf(shuffle) reps(3) rseed(11) $DD_B
ddsee E10 322 1 "Error: $DD_NEW"

* the pooled terms kept (how many moves with the processor count; the U legs pin the counts)
ddrun : wooldid y cohort t coh, contreat(d20) contreatcontrols(basic byTime) contreatpoly(2) lattice(all 3) ccnoabsorb $DD_B
ddsee E11 322 1 "Error: $DD_TXT (within i-t by lattice bin cells). $DD_CEN"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(basic byTime) contreatpoly(2) lattice(all 3) ccnoabsorb $DD_B
ddsee E12 322 1 "Error: $DD_NEW"
ddrun : wooldid yp cohort t coh, poisson contreat(d20) contreatcontrols(byTime) contreatpoly(2) lattice(all 3) $DD_B
ddsee E13 322 1 "Error: $DD_NEW"

* a cell the screen does not name keeps the older caution
ddrun : wooldid y cohort t coh, contreat(d100b) contreatcontrols(byTime) contreatpoly(3) $DD_B
ddsee E14 322 1 "Error: $DD_NEW"
ddsee E15 322 1 "$DD_OLD"

* ---------------------------------------------------------------- C: a caution under safety(off)
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) safety(off) $DD_B
ddsee C1 0 1 "Caution: $DD_TXT (within i-t cells). $DD_CEN"
ddsee C2 0 0 "Error: $DD_NEW"
tempname bfar
matrix `bfar' = e(b)
ddrun : wooldid y cohort t coh, contreat(d20) contreatcontrols(byTime) contreatpoly(3) lattice(all 3) safety(off) $DD_B
ddsee C3 0 1 "Caution: $DD_TXT (within i-t by lattice bin cells). $DD_CEN"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) safety(off) bootstrap(standard) reps(3) rseed(11) $DD_B
ddsee C4 459 1 "$DD_NEW"
ddsee C4a 459 1 "none of the 3 bootstrap replicates estimated successfully"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) contreatelasticity safety(off) $DD_B
ddsee C5 0 1 "Caution: $DD_TXT (within i-t cells)."
ddsee C6 0 0 "Centering the continuous treatment variable"

* ---------------------------------------------------------------- S: nothing from the screen
ddrun : wooldid y cohort t coh, contreat(d0) contreatcontrols(byTime) contreatpoly(3) $DD_B
ddsee S1 0 0 "$DD_NEW"
tempname bzero Vzero
matrix `bzero' = e(b)
matrix `Vzero' = e(V)
ddrun : wooldid y cohort t coh, contreat(d0) contreatcontrols(byTime) contreatpoly(3) lattice(all 3) $DD_B
ddsee S2 0 0 "$DD_NEW"
ddrun : wooldid y cohort t coh, contreat(d100c) contreatcontrols(byTime) contreatpoly(3) $DD_B
ddsee S3 0 0 "$DD_NEW"
tempname bcen
matrix `bcen' = e(b)
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) $DD_B
ddsee S4 0 0 "$DD_NEW"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(untreatedZero) contreatpoly(3) $DD_B
ddsee S5 322 0 "$DD_NEW"
ddsee S5a 322 1 "Error: a treated cohort-period dummy coefficient was dropped"
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(untreatedZero) contreatpoly(3) safety(off) $DD_B
ddsee S5b 0 0 "$DD_NEW"
ddrun : wooldid y cohort t coh, contreat(dzp) contreatcontrols(byTime) contreatpoly(3) lattice(all 3) $DD_B
ddsee S6 322 0 "$DD_NEW"
* a dose slope typed into fe() takes every treated dose term out by construction: not read,
* and the older caution stands
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(basic) cluster(id) fe(id i.cohort#i.t#c.d100) esprelength(2) espostlength(2)
ddsee S7 0 0 "$DD_NEW"
ddsee S8 0 1 "$DD_OLD"
* A failing replication returns 322 without a per-draw message.
global WOOLDID_REPMODE 1
ddrun : wooldid y cohort t coh, contreat(d100) contreatcontrols(byTime) contreatpoly(3) $DD_B
global WOOLDID_REPMODE
ddsee S9 322 0 "$DD_NEW"
* a lattice variable, named in full and by an abbreviation: the same clean fit, nothing printed
ddrun : wooldid y cohort t coh, contreat(d0) contreatcontrols(byTime) contreatpoly(2) lattice(latbin0) $DD_B
ddsee S10 0 0 "$DD_NEW"
ddrun : wooldid y cohort t coh, contreat(d0) contreatcontrols(byTime) contreatpoly(2) lattice(latb) $DD_B
ddsee S11 0 0 "$DD_NEW"
* the worker completes the name: under verbose the regression command it echoes carries the
* full name, never the abbreviation followed by an interaction
ddrun : wooldid y cohort t coh, contreat(d0) contreatcontrols(byTime) contreatpoly(2) lattice(latb) verbose $DD_B
ddsee S12 0 0 "i.latb#"

* ---------------------------------------------------------------- U: the count on a posted stripe
* two treated cells, (4,5) and (4,6), in lattice bins 1 and 2; cell (4,6) has one row in bin 2.
* wooldid_dosedrop reads the names of e(b) and, when a cell term is omitted, the data
clear
qui set obs 60
gen byte ci = cond(_n <= 40, 4, 9)
gen byte ct = cond(_n <= 20, 5, cond(_n <= 40, 6, 5 + mod(_n, 2)))
gen byte tf = ci == 4
gen byte lat = 1 + mod(_n, 2)
replace lat = 1 if ci == 4 & ct == 6 & _n > 22
gen double d = 3 + _n/7
gen byte es = 1
gen double w = 1
gen long ix = _n
* dduni LEG N M P "stripe" [LATV [CP]]
*    posts a coefficient vector with these names, runs the screen with a lattice (named LATV,
*    default lat) at contreatpoly(CP) (default 1), and wants N terms short in M cells and P
*    pooled terms kept; r(), the sort order and the tie-breaking random state must come back
*    as they were
cap prog drop dduni
prog def dduni
  args leg n m p stripe lv cp
  if "`lv'" == "" local lv lat
  if "`cp'" == "" local cp 1
  global DD_N = ${DD_N} + 1
  tempname b
  matrix `b' = J(1, `: word count `stripe'', 1)
  matrix colnames `b' = `stripe'
  ereturn post `b'
  local wdddn 0
  local wdddm 0
  local wdddp 0
  local s0 `c(sortrngstate)'
  qui sum d
  wooldid_dosedrop , ct(d) iv(ci) tv(ct) tf(tf) es(es) wt(w) ifs(1) cp(`cp') latv(`lv')
  local rn = r(N)
  local s1 `c(sortrngstate)'
  qui count if ix != _n
  local moved = r(N)
  di "`leg' short=`wdddn' cells=`wdddm' (`wdddk') pooled=`wdddp' (`wdddq') r(N)=`rn' moved=`moved' state=" ("`s0'" == "`s1'")
  if "`wdddn' `wdddm' `wdddp'" != "`n' `m' `p'" ddfail "`leg' FAIL: `wdddn' short in `wdddm' cells, `wdddp' pooled; want `n' `m' `p'"
  if "`rn'" != "`=_N'" | `moved' != 0 | "`s0'" != "`s1'" ddfail "`leg' FAIL: state changed (r(N) `rn', rows moved `moved', random state same `=("`s0'" == "`s1'")')"
end
local cell5 4.ci#5.ct#1.tf#c.d 4.ci#5.ct#1.tf#1b.lat#co.d 4.ci#5.ct#1.tf#2.lat#c.d
local live6 4.ci#6.ct#1.tf#c.d 4.ci#6.ct#1.tf#1b.lat#co.d
* every cell term live, the pooled terms omitted
dduni U1 0 0 0 "o.d 1b.lat#co.d 2o.lat#co.d `cell5' `live6' 4.ci#6.ct#1.tf#2.lat#c.d"
* cell (4,5) loses its bin-2 term: two bins with rows, one live term
dduni U2 1 1 0 "o.d 1b.lat#co.d 2o.lat#co.d 4.ci#5.ct#1.tf#c.d 4.ci#5.ct#1.tf#1b.lat#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d `live6' 4.ci#6.ct#1.tf#2.lat#c.d"
* cell (4,6) loses its bin-2 term, whose bin holds one dose value there: nothing is short
dduni U3 0 0 0 "o.d 1b.lat#co.d 2o.lat#co.d `cell5' `live6' 4o.ci#6o.ct#1o.tf#2o.lat#co.d"
* the pooled terms kept, alone and with a term short
dduni U4 0 0 2 "d 1b.lat#co.d 2.lat#c.d `cell5' `live6' 4.ci#6.ct#1.tf#2.lat#c.d"
dduni U5 1 1 1 "o.d 1b.lat#co.d 2.lat#c.d 4.ci#5.ct#1.tf#c.d 4.ci#5.ct#1.tf#1b.lat#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d `live6' 4.ci#6.ct#1.tf#2.lat#c.d"
* the lattice variable named by an abbreviation, as lattice() can hand it over
dduni U8 1 1 1 "o.d 1b.lat#co.d 2.lat#c.d 4.ci#5.ct#1.tf#c.d 4.ci#5.ct#1.tf#1b.lat#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d `live6' 4.ci#6.ct#1.tf#2.lat#c.d" la
* distinct dose values, not rows: bin 2 of cell (4,5) on one dose value loses its term rightly
preserve
qui replace d = 5 if ci == 4 & ct == 5 & lat == 2
dduni U9 0 0 0 "o.d 1b.lat#co.d 2o.lat#co.d 4.ci#5.ct#1.tf#c.d 4.ci#5.ct#1.tf#1b.lat#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d `live6' 4.ci#6.ct#1.tf#2.lat#c.d"
restore
* contreatpoly(2): the count is per power, and a bin counts with more than two dose values
local sq5 4.ci#5.ct#1.tf#c.d#c.d 4.ci#5.ct#1.tf#1b.lat#co.d#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d#co.d
local sq6 4.ci#6.ct#1.tf#c.d#c.d 4.ci#6.ct#1.tf#1b.lat#co.d#co.d 4.ci#6.ct#1.tf#2.lat#c.d#c.d
local pool2 o.d 1b.lat#co.d 2o.lat#co.d co.d#co.d 1b.lat#co.d#co.d 2o.lat#co.d#co.d
dduni U10 1 1 0 "`pool2' `cell5' `sq5' `live6' 4.ci#6.ct#1.tf#2.lat#c.d `sq6'" lat 2
preserve
qui replace d = 5 + (mod(_n, 4) > 1) if ci == 4 & ct == 5 & lat == 2
dduni U11 0 0 0 "`pool2' `cell5' `sq5' `live6' 4.ci#6.ct#1.tf#2.lat#c.d `sq6'" lat 2
* per power: on the same data (one bin of cell (4,5) counts), no live linear term and two live
* squared terms leave the cell one short; a count over all powers, or of the top power, gives 0
dduni U12 1 1 0 "`pool2' 4o.ci#5o.ct#1o.tf#co.d 4.ci#5.ct#1.tf#1b.lat#co.d 4o.ci#5o.ct#1o.tf#2o.lat#co.d 4.ci#5.ct#1.tf#c.d#c.d 4.ci#5.ct#1.tf#1b.lat#co.d#co.d 4.ci#5.ct#1.tf#2.lat#c.d#c.d `live6' 4.ci#6.ct#1.tf#2.lat#c.d `sq6'" lat 2
restore
* the threshold: a bin with exactly contreatpoly() + 1 dose values counts
preserve
qui replace d = 5 + mod(_n, 3) if ci == 4 & ct == 5 & lat == 2
dduni U13 1 1 0 "`pool2' `cell5' `sq5' `live6' 4.ci#6.ct#1.tf#2.lat#c.d `sq6'" lat 2
restore
* the two forms of the text, from the message program
global DD_N = ${DD_N} + 2
tempname ddlog
tempfile ddlogf
qui log using `"`ddlogf'"', text replace name(`ddlog')
cap noi wooldid_dosedropsay , sw(off) lat(all 2)
local u6rc = _rc
cap noi wooldid_dosedropsay , el(contreatelasticity)
local u7rc = _rc
qui log close `ddlog'
mata: ddtxt = stritrim(invtokens(stritrim(subinstr(subinstr(cat(st_local("ddlogf")), char(13), ""), char(9), " "))', " "))
mata: st_local("u6", strofreal(strpos(ddtxt, "Caution: " + st_global("DD_TXT") + " (within i-t by lattice bin cells). " + st_global("DD_CEN")) > 0))
mata: st_local("u7", strofreal(strpos(ddtxt, "Error: " + st_global("DD_TXT") + " (within i-t cells).") > 0 & strpos(ddtxt, "(within i-t cells). Centering") == 0))
di "U6 caution with the lattice phrase: rc=`u6rc' found=`u6'"
di "U7 error without the centering sentence: rc=`u7rc' found=`u7'"
if `u6' != 1 | `u6rc' != 0 ddfail "U6 FAIL: the caution form (rc `u6rc', found `u6')"
if `u7' != 1 | `u7rc' != 322 ddfail "U7 FAIL: the error form (rc `u7rc', found `u7')"

* ---------------------------------------------------------------- T: the screen marks a wrong fit
* the ame (main_ame of e(b)) of the far dose under safety(off) against the same dose shifted to
* zero, in standard errors of the latter; and of the centered twin
global DD_N = ${DD_N} + 2
local ja = colnumb(`bzero', "main_ame")
local se = sqrt(`Vzero'[`ja', `ja'])
local zfar = abs(`bfar'[1, `ja'] - `bzero'[1, `ja'])/`se'
local zcen = abs(`bcen'[1, `ja'] - `bzero'[1, `ja'])/`se'
di "T1 ame, far dose against the dose near zero: " %9.3g `zfar' " standard errors"
di "T2 ame, centered twin against the dose near zero: " %9.3g `zcen' " standard errors"
if !(`zfar' > .1 & `zfar' < .) ddfail "T1 FAIL: the far dose's ame is within .1 standard errors (`zfar')"
if !(`zcen' < 1e-6) ddfail "T2 FAIL: the centered twin's ame moved (`zcen' standard errors)"

* The treated cell has one observation far from the others. Draws 1, 2, 4 and 6 omit it
* and lose the quadratic term on d despite having many distinct doses. On x = d - 10,
* the same model retains the term in all eight draws. The default failure monitor stops at
* draw 2. With safety(off) it lets the remaining draws run, retaining only 3, 5, 7 and 8.
clear
set seed 8812
qui set obs 100
gen int id = _n
gen int co = cond(id <= 50, 2, 99)
gen int onset = cond(co == 99, ., co)
qui expand 2
bysort id: gen t = _n
gen byte post = (t >= onset)
gen double x = cond(post, .01*rnormal(), rnormal())
qui replace x = -5 if id == 1 & post
gen double y = 1 + .2*x + .2*t + post*(.5 + .4*x + 20*x^2) + .0001*rnormal()
gen double d = x + 10
qui save `dddata', replace
local opts contreatcontrols(byTime) contreatpoly(2) cluster(id) bootstrap(standard) reps(8) rseed(19)
ddrun : wooldid y co t onset, contreat(d) `opts'
ddsee B1 459 1 "Error: 20% of bootstrap replicates have failed to estimate"
ddrun : wooldid y co t onset, contreat(d) `opts' safety(off)
ddsee B2 0 1 "4/8 replicates failed to estimate"
ddsee B3 0 0 "$DD_NEW"
tempname kept twin
local bok 0
if ${DD_RC} == 0 {
  matrix `kept' = e(bootdist)
  local bok = e(boot_failed) == 4 & e(boot_completed) == 4 & e(boot_N_V) == 4 & rowsof(`kept') == 4
}
ddrun : wooldid y co t onset, contreat(x) `opts'
ddsee B4 0 0 "$DD_NEW"
global DD_N = ${DD_N} + 1
if `bok' & ${DD_RC} == 0 & e(boot_failed) == 0 & e(boot_completed) == 8 {
  matrix `twin' = e(bootdist)
  matrix `twin' = `twin'[3,1...] \ `twin'[5,1...] \ `twin'[7..8,1...]
  local err = mreldif(`kept', `twin')
  di "B5 retained bootstrap estimates relative difference = `err'"
  if !(`err' < 1e-7) ddfail "B5 FAIL: retained draws differ from the same draws on the centered dose"
}
else ddfail "B5 FAIL: expected 4 of 8 draws retained on d and 8 of 8 on x"

* Group the units into four clusters, two per cohort. Give the comparison cohort the same
* pattern, one outlying dose in period 2. On d, the two assignments that put both outliers
* in the same cohort lose a quadratic term. So does deleting either outlier's cluster.
* All six assignments and all four deletions are estimable on x.
gen byte block = ceil(id/25)
qui replace x = .01*x if co == 99 & t == 2
qui replace x = -5 if id == 51 & t == 2
qui replace y = y + .2*(x + 10 - d) if co == 99 & t == 2
qui replace d = x + 10
local opts contreatcontrols(byTime) contreatpoly(2) cluster(block) safety(off)
foreach dose in d x {
  global DD_N = ${DD_N} + 2
  local lost = cond("`dose'" == "d", 2, 0)
  cap qui wooldid y co t onset, contreat(`dose') `opts' randinf(shuffle) riexact
  local rc = _rc
  di "R_`dose' rc=`rc' failed=" e(ri_failed) " completed=" e(ri_completed)
  if `rc' != 0 | e(ri_failed) != `lost' | e(ri_completed) != 6 - `lost' ddfail "R_`dose' FAIL: expected `lost' of 6 assignments to fail"
  cap qui wooldid y co t onset, contreat(`dose') `opts' bootstrap(standard) reps(8) bootcitype(bca) rseed(19)
  local rc = _rc
  di "J_`dose' rc=`rc' completed=" e(boot_jk_completed)
  if `rc' != 0 | e(boot_jk_completed) != 4 - `lost' ddfail "J_`dose' FAIL: expected `lost' of 4 jackknife fits to fail"
}

if ${DD_N} != 60 ddfail "checks run: ${DD_N}, want 60"
if $DD_FAILS == 0 di as result "DOSEDROP_ALL_PASS"
else di as error "DOSEDROP_FAILS=$DD_FAILS"

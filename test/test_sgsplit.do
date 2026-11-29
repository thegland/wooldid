* Targeted suite for the subgroup-split gate: a unit split across subgroups over time is
* refused under default safety with the same sentence randinf()'s split-unit refusal prints
* (G1), and proceeds under safety(off) with a caution on the analytic path (G2) - while under
* randinf() the same split is refused at BOTH safety settings (G5), as is a unit labelled on
* some rows and missing on others, never-treated units included (G6). G7 is the within-cell
* case: a subgroup that varies inside an i-t cell rather than over time, and G8 its randinf() twin,
* refused at both safety settings. Also pins the numeric-only
* cluster() syntax. Run from test/: "<stata>" -e do test_sgsplit.do -> SGSPLIT_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 24680
set sortseed 24680
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

* panel with one unit whose subgroup changes over time
cap program drop mksplit
program define mksplit
  clear
  set seed 24680
  set sortseed 24680
  qui set obs 30
  qui gen i = _n
  qui gen ttre = cond(_n <= 10, 5, .)
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = 2*(t >= ttre & ttre < .) + 0.1*i + rnormal()
  qui gen sg = mod(i, 2)
  qui replace sg = 1 - sg if i == 3 & t >= 6
end

* ---- G1: split unit + default safety -> r(459) with the split-unit sentence and its
* safety(off) escape, not the within-cell text. The needle is the full error, escape
* included ----
mksplit
qui log using sgsp_g1.txt, text replace name(sgsp1)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
local rc1 = _rc
qui log close sgsp1
local w1 = strpos(fileread("sgsp_g1.txt"), "Error: some cohorts of the i variable take on multiple subgroup variable levels. To ignore this error, specify safety(off).") > 0
local x1 = strpos(fileread("sgsp_g1.txt"), "Error: the subgroup variable varies within i.") > 0
dis "G1: split default rc=`rc1' split text=`w1' within-cell text=`x1'"
if `rc1' != 459 | `w1' != 1 | `x1' != 0 {
  dis as error "G1 FAIL: a split unit must be refused r(459) with the split-unit error, not the within-cell one"
  local ++fails
}
cap erase sgsp_g1.txt

* ---- G2: split unit + safety(off) -> runs with the split-unit caution ----
mksplit
qui log using sgsp_g2.txt, text replace name(sgsp)
cap noi wooldid y i t ttre, att att_i cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
local rc2 = _rc
qui log close sgsp
if `rc2' != 0 {
  dis as error "G2 FAIL: rc=" `rc2'
  local ++fails
}
else if strpos(fileread("sgsp_g2.txt"), "Caution: the subgroup variable sg splits some units of i across multiple subgroups over time. This probably will produce invalid results.") == 0 {
  dis as error "G2 FAIL: split-unit caution missing under safety(off)"
  local ++fails
}
else if strpos(fileread("sgsp_g2.txt"), "share weighting") != 0 {
  dis as error "G2 FAIL: the split-unit caution names share weighting"
  local ++fails
}

* ---- G3: unit-constant subgroups unaffected, both safety settings ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 0 {
  dis as error "G3 FAIL: clean sg run rc=" _rc
  local ++fails
}
tempname b3
matrix `b3' = e(b)
use "`DATA'/dta_binary", clear
qui log using sgsp_g3.txt, text replace name(sgsp)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) safety(off)
qui log close sgsp
if _rc != 0 | mreldif(`b3', e(b)) != 0 {
  dis as error "G3 FAIL: safety(off) clean sg run rc=" _rc " mreldif=" mreldif(`b3', e(b))
  local ++fails
}
if strpos(fileread("sgsp_g3.txt"), "splits some units") != 0 {
  dis as error "G3 FAIL: split caution fired on unit-constant subgroups"
  local ++fails
}

* ---- G4: string cluster variables are refused at parse (numeric-only syntax) ----
use "`DATA'/dta_binary", clear
qui gen str8 sclus = "c" + string(i)
cap wooldid y i t ttre, att cluster(sclus)
if _rc != 109 {
  dis as error "G4 FAIL: rc=" _rc " (expected 109 from varlist numeric)"
  local ++fails
}
cap wooldid y i t ttre, att cluster(i)
if _rc != 0 {
  dis as error "G4 FAIL: numeric cluster run rc=" _rc
  local ++fails
}

* ---- G5: under randinf() the split-unit refusal is UNLIFTABLE by safety(off) ----
* The worker's own screen (G2) keeps its escape; the randinf() screen does not, because
* each replication assigns one onset per cluster and a unit in two subgroups has no defined
* subgroup in a replication that treats it. The refusal is raised in wooldid_rictl during
* validation, before any replication runs, so this leg is cheap. Both safety settings must
* give 459.
mksplit
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20)
if _rc != 459 {
  dis as error "G5 FAIL: randinf() + split sg under default safety rc=" _rc " (expected 459)"
  local ++fails
}
mksplit
qui log using sgsp_g5.txt, text replace name(sgsp5)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20) safety(off)
local rc5 = _rc
qui log close sgsp5
if `rc5' != 459 {
  dis as error "G5 FAIL: safety(off) lifted the randinf() split-sg refusal, rc=" `rc5' " (expected 459)"
  local ++fails
}
else if strpos(fileread("sgsp_g5.txt"), "multiple subgroup variable levels") == 0 {
  dis as error "G5 FAIL: the randinf() split-sg refusal did not name itself under safety(off)"
  local ++fails
}
cap erase sgsp_g5.txt

* ---- G6: under randinf() a unit labelled on some rows and missing on others is refused over
* the whole design sample, never-treated units included, and safety(off) does not lift it. The
* observed run's own screen reads treated units only, so a never-treated unit's partial label
* is legal there; a replication that treated the unit would enter it into its subgroup by its
* labelled share of sample weight. Refused in wooldid_rictl before any replication runs.
cap program drop mkpartial
program define mkpartial
  clear
  set seed 24680
  set sortseed 24680
  qui set obs 30
  qui gen i = _n
  qui gen ttre = cond(_n <= 10, 5, .)
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = 2*(t >= ttre & ttre < .) + 0.1*i + rnormal()
  qui gen sg = mod(i, 2)
  qui replace sg = . if i == 25 & t >= 6
end
mkpartial
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg)
if _rc != 0 {
  dis as error "G6 FAIL: a never-treated unit's partial label refused without randinf(), rc=" _rc " (expected 0)"
  local ++fails
}
mkpartial
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20)
if _rc != 459 {
  dis as error "G6 FAIL: randinf() + partially labelled never-treated unit rc=" _rc " (expected 459)"
  local ++fails
}
mkpartial
qui log using sgsp_g6.txt, text replace name(sgsp6)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20) safety(off)
local rc6 = _rc
qui log close sgsp6
if `rc6' != 459 {
  dis as error "G6 FAIL: safety(off) lifted the randinf() partial-label refusal, rc=" `rc6' " (expected 459)"
  local ++fails
}
else if strpos(fileread("sgsp_g6.txt"), "Error: the subgroup variable sg is missing for some in-sample row(s) of units of i that carry a subgroup value on their other rows.") == 0 {
  dis as error "G6 FAIL: the randinf() partial-label refusal did not name itself"
  local ++fails
}
cap erase sgsp_g6.txt
* the same unit labelled on every row runs
mkpartial
qui replace sg = mod(i, 2)
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) randinf(shuffle) reps(20)
if _rc != 0 {
  dis as error "G6 FAIL: randinf() with the unit fully labelled rc=" _rc " (expected 0)"
  local ++fails
}

* ---- G7: a subgroup that varies WITHIN an i-t cell (i = grp, four subunits per grp,
* sg = sub > 2), the case wooldid_sgdom's within-cell guard exists for; G1-G6 are all time
* splits or partial labels. default safety: r(459) with the varies-within-i error.
* safety(off): the within-cell screen is skipped, the split-unit screen catches the unit, and
* the run completes with both subgroups' results and the split-unit caution ----
cap program drop mkwc
program define mkwc
  clear
  set seed 24680
  set sortseed 24680
  qui set obs 20
  qui gen grp = _n
  qui gen ttre = cond(_n <= 8, 5, .)
  qui expand 4
  qui bysort grp: gen sub = _n
  qui gen sg = sub > 2
  qui expand 10
  qui bysort grp sub: gen t = _n
  qui gen y = (1 + 2*sg)*(t >= ttre & ttre < .) + 0.1*grp + 0.05*sub + 0.01*t + 0.05*rnormal()
end
mkwc
qui log using sgsp_g7.txt, text replace name(sgsp)
cap noi wooldid y grp t ttre, att att_it cluster(grp) esprelength(1) espostlength(1) subgroups(sg)
local rc7a = _rc
qui log close sgsp
local e7a = strpos(fileread("sgsp_g7.txt"), "Error: the subgroup variable varies within i. To ignore this error, specify safety(off).") > 0
mkwc
qui log using sgsp_g7b.txt, text replace name(sgsp)
cap noi wooldid y grp t ttre, att att_it cluster(grp) esprelength(1) espostlength(1) subgroups(sg) safety(off)
local rc7b = _rc
qui log close sgsp
local c7b = strpos(fileread("sgsp_g7b.txt"), "Caution: the subgroup variable sg splits some units of grp across multiple subgroups over time. This probably will produce invalid results.") > 0
cap erase sgsp_g7b.txt
local m7b 0
if `rc7b' == 0 {
  cap confirm matrix e(wdidsgresults_0)
  local m7b0 = _rc == 0
  cap confirm matrix e(wdidsgresults_1)
  local m7b = `m7b0' & _rc == 0
}
dis "G7: within-cell default rc=`rc7a' error=`e7a' | safety(off) rc=`rc7b' sg results=`m7b' caution=`c7b'"
if `rc7a' != 459 | `e7a' != 1 | `rc7b' != 0 | `m7b' != 1 | `c7b' != 1 {
  dis as error "G7 FAIL: a within-cell subgroup must be refused r(459) at default safety and run under safety(off) with the split-unit caution"
  local ++fails
}

* ---- G8: under randinf() the within-cell refusal in wooldid_rictl carries no safety(off)
* escape: a subgroup that varies within an i-t cell also splits a unit of i, which the
* unliftable split-unit refusal (G5) stops anyway. Both safety settings refuse r(459) with the
* within-cell message, which says the case is not allowed with randinf(). The needle for an
* escape is its first words, never "safety(off)", which the echoed command line carries ----
mkwc
qui log using sgsp_g8a.txt, text replace name(sgsp8)
cap noi wooldid y grp t ttre, att cluster(grp) esprelength(1) espostlength(1) subgroups(sg) randinf(shuffle) reps(20) rseed(11)
local rc8a = _rc
qui log close sgsp8
mkwc
qui log using sgsp_g8b.txt, text replace name(sgsp8)
cap noi wooldid y grp t ttre, att cluster(grp) esprelength(1) espostlength(1) subgroups(sg) randinf(shuffle) reps(20) rseed(11) safety(off)
local rc8b = _rc
qui log close sgsp8
local w8a = strpos(fileread("sgsp_g8a.txt"), "Error: the subgroup variable varies within i-t cells. This is not allowed with randinf().") > 0
local w8b = strpos(fileread("sgsp_g8b.txt"), "Error: the subgroup variable varies within i-t cells. This is not allowed with randinf().") > 0
local x8a = strpos(fileread("sgsp_g8a.txt"), "To ignore this error") > 0
local x8b = strpos(fileread("sgsp_g8b.txt"), "To ignore this error") > 0
local u8 = strpos(fileread("sgsp_g8a.txt") + fileread("sgsp_g8b.txt"), "unlikely to be valid") > 0
dis "G8: randinf() within-cell default rc=`rc8a' text=`w8a' escape=`x8a' | safety(off) rc=`rc8b' text=`w8b' escape=`x8b' | hedged text=`u8'"
if `rc8a' != 459 | `rc8b' != 459 | `w8a' != 1 | `w8b' != 1 | `x8a' != 0 | `x8b' != 0 | `u8' != 0 {
  dis as error "G8 FAIL: under randinf() a within-cell subgroup must be refused r(459) with the within-cell text and no safety(off) escape, at both safety settings"
  local ++fails
}
cap erase sgsp_g8a.txt
cap erase sgsp_g8b.txt

if `fails' == 0 dis "SGSPLIT_ALL_PASS"
else dis as error "SGSPLIT_FAILS=`fails'"
exit, clear

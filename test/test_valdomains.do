* Targeted suite for the option-domain screens:
* screens appended at the end of wooldid_validate close silent-accept paths
* (orphan contreatwithin; contreatpoly(0/neg) running as order 1; unrecognized safety()
* tokens behaving as on; esrelativeto(>-1)+esf silently clamped to -1 in the worker;
* contreatelasticity without contreat() relabelling the results heading).
* Run from test/: "<stata>" -e do test_valdomains.do -> VALDOMAINS_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 13579
set sortseed 13579
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0
* the legs that reach estimation on dta_cont (D2, D4c) run with no cluster(), under the default
* robust variance: there i is the unit, the cohort and the cluster, so cluster(i) contains every
* treated cell and an analytic contreat() run is refused under default safety. The legs that refuse at parse keep
* cluster(i). D2, the legitimate twin of D1's orphan-contreatwithin screen, stays at default
* safety: contreatwithin relaxes the working safety value on its own, so a user safety(off)
* would blur what the leg shows

* ---- D1: contreatwithin without contreat -> r(198), not rc 0 with the
* binary-design estimability checks silently disabled ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) contreatwithin
if _rc != 198 {
  dis as error "D1 FAIL: orphan contreatwithin rc=" _rc " (expected 198)"
  local ++fails
}

* ---- D2: contreatwithin with contreat still runs ----
use "`DATA'/dta_cont", clear
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatwithin esprelength(2) espostlength(2)
if _rc != 0 {
  dis as error "D2 FAIL: legitimate contreatwithin rc=" _rc
  local ++fails
}

* ---- D4: contreatpoly must be >= 1; valid higher order still runs ----
use "`DATA'/dta_cont", clear
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatpoly(0) cluster(i) esprelength(2) espostlength(2)
if _rc != 198 {
  dis as error "D4 FAIL: contreatpoly(0) rc=" _rc " (expected 198)"
  local ++fails
}
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatpoly(-1) cluster(i) esprelength(2) espostlength(2)
if _rc != 198 {
  dis as error "D4b FAIL: contreatpoly(-1) rc=" _rc " (expected 198)"
  local ++fails
}
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatpoly(2) esprelength(2) espostlength(2)
if _rc != 0 {
  dis as error "D4c FAIL: contreatpoly(2) rc=" _rc
  local ++fails
}

* ---- D5: safety() token domain {on, off}; typos and case variants error ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) safety(of)
if _rc != 198 {
  dis as error "D5 FAIL: safety(of) rc=" _rc " (expected 198)"
  local ++fails
}
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) safety(OFF)
if _rc != 198 {
  dis as error "D5b FAIL: safety(OFF) rc=" _rc " (expected 198; tokens are exact-case)"
  local ++fails
}
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) safety(on)
if _rc != 0 {
  dis as error "D5c FAIL: explicit safety(on) rc=" _rc
  local ++fails
}
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) safety(off)
if _rc != 0 {
  dis as error "D5d FAIL: safety(off) rc=" _rc
  local ++fails
}

* ---- D5e: the screen reads the RAW user value (safetyinput): contreat+contreatwithin
* internally rewrites the working safety copy to off, which would mask a bogus token ----
use "`DATA'/dta_cont", clear
qui log using vald_d5e.txt, text replace name(vald)
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatwithin safety(bogus) cluster(i) esprelength(2) espostlength(2)
local rc5e = _rc
qui log close vald
if `rc5e' != 198 {
  dis as error "D5e FAIL: contreatwithin+safety(bogus) rc=" `rc5e' " (expected 198)"
  local ++fails
}
else if strpos(fileread("vald_d5e.txt"), "safety() must be") == 0 {
  dis as error "D5e FAIL: expected safety() domain error text missing"
  local ++fails
}

* ---- D6: esrelativeto() >= 0 under esfixedbaseperiod -> r(198), not a silent
* clamp to -1 in the worker; a negative value runs, and without esf the inert-esrelativeto
* caution prints ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2) esrelativeto(0)
if _rc != 198 {
  dis as error "D6 FAIL: esf+esrelativeto(0) rc=" _rc " (expected 198)"
  local ++fails
}
cap wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2) esrelativeto(2)
if _rc != 198 {
  dis as error "D6b FAIL: esf+esrelativeto(2) rc=" _rc " (expected 198)"
  local ++fails
}
cap wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2) esrelativeto(-2)
if _rc != 0 {
  dis as error "D6c FAIL: esf+esrelativeto(-2) rc=" _rc
  local ++fails
}
use "`DATA'/dta_binary", clear
qui log using vald_d6d.txt, text replace name(vald)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) esrelativeto(2)
local rc6d = _rc
qui log close vald
if `rc6d' != 0 {
  dis as error "D6d FAIL: esrelativeto(2) without esf rc=" `rc6d' " (expected 0 + caution, unchanged)"
  local ++fails
}
else if strpos(fileread("vald_d6d.txt"), "no effect without esfixedbaseperiod") == 0 {
  dis as error "D6d FAIL: pre-existing inert-esrelativeto caution missing"
  local ++fails
}

* ---- D7: plain valid run untouched (screens are appended-only; valid inputs cannot
* reach them) ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
if _rc != 0 | e(b)[1,1] >= . {
  dis as error "D7 FAIL: plain valid run rc=" _rc
  local ++fails
}

* ---- D8: a change to the ESTIMAND WINDOW is disclosed whatever safety() says.
* subgroups() with a pre-treatment window and espostlength(0) raises espostlength to 1, so the
* run reports a post-treatment horizon the user did not ask for. Under safety(off) the fact of
* the change and the one line saying how to override it both print. ----
use "`DATA'/dta_binary", clear
qui log using vald_d8.txt, text replace name(vd8)
cap noi wooldid y i t ttre, att cluster(i) subgroups(sg) esprelength(2) espostlength(0) safety(off)
qui log close vd8
local d8fact 0
local d8advice 0
tempname fh8
file open `fh8' using vald_d8.txt, read text
file read `fh8' line
while r(eof) == 0 {
  if strpos(`"`line'"', "espostlength set to 1 due to use of subgroups") > 0 local d8fact 1
  if strpos(`"`line'"', "Specify espostlength(-999) to override this issue.") > 0 local d8advice 1
  file read `fh8' line
}
file close `fh8'
if `d8fact' != 1 | `d8advice' != 1 {
  dis as error "D8 FAIL: under safety(off) the espostlength raise (fact=`d8fact') and its override line (override=`d8advice') must both print"
  local ++fails
}
else dis as result "D8 PASS: safety(off) prints the estimand-window change and its override line"

* ---- D9: the i-positivity screen runs on the
* rows estimation can use. an i of 0 confined to rows the markout drops (here: a missing
* outcome) is not refused, and the run equals the one that drops the same rows with if(); the
* same code on a kept row is still refused r(411). a screen that read only the if()
* domain would refuse the first run ----
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
local d9tr = r(max)
cap noi wooldid y i t ttre if i != `d9tr', att cluster(i) esprelength(1) espostlength(1)
local rc9r = _rc
local n9r = e(N)
local a9r = e(b)[1,1]
qui gen double ymo = y
qui replace ymo = . if i == `d9tr'
qui gen double izero = i
qui replace izero = 0 if i == `d9tr'
foreach d9v in izero {
  cap noi wooldid ymo `d9v' t ttre, att cluster(`d9v') esprelength(1) espostlength(1)
  local rc9`d9v' = _rc
  local n9`d9v' = cond(_rc == 0, e(N), .)
  local a9`d9v' = cond(_rc == 0, e(b)[1,1], .)
  cap noi wooldid y `d9v' t ttre, att cluster(`d9v') esprelength(1) espostlength(1)
  local rk9`d9v' = _rc
}
dis "D9: reference rc=`rc9r' N=`n9r' att=`a9r' | i=0 on dropped rows rc=`rc9izero' N=`n9izero' att=`a9izero', on kept rows rc=`rk9izero'"
if `rc9r' != 0 | `rc9izero' != 0 | `n9izero' != `n9r' | reldif(`a9izero', `a9r') > 1e-10 | `rk9izero' != 411 {
  dis as error "D9 FAIL: the i-positivity screen must read the estimation domain (markout folded in)"
  local ++fails
}
else dis as result "D9 PASS: an invalid i on markout-dropped rows runs; on a kept row it is refused"

* ---- D10: the integer gate. a non-integer i, t or ttre on the rows estimation can use is
* refused r(411) with the gate's text at either safety() setting, whether the onset falls
* inside or outside the estimation window; a non-integer code confined to rows the markout
* drops is not refused, and the run equals the one that drops the same rows with if();
* negative and zero integer t and ttre pass ----
cap program drop d10run
program define d10run, rclass
  args lbl cmd
  qui log using vald_d10.txt, text replace name(vd10)
  cap noi `cmd'
  local rc = _rc
  qui log close vd10
  local txt = strpos(fileread("vald_d10.txt"), "Error: one or more of your i, t and ttre variables take on non-integer values.") > 0
  cap erase vald_d10.txt
  dis "D10 `lbl': rc=`rc' gate text=`txt'"
  return scalar rc = `rc'
  return scalar txt = `txt'
end
local d10f 0
use "`DATA'/dta_binary", clear
qui sum i if ttre < .
local d10tr = r(max)
qui sum t
local d10tmax = r(max)
* (a) a fractional i on one treated unit, at default safety and under safety(off)
qui gen double ifr = cond(i == `d10tr', 1.5, i)
foreach d10s in on off {
  d10run "a `d10s'" "wooldid y ifr t ttre, att cluster(ifr) esprelength(1) espostlength(1) safety(`d10s')"
  if r(rc) != 411 | r(txt) != 1 local ++d10f
}
qui drop ifr
* (b) a fractional t, and separately a fractional ttre
qui gen double tfr = t + 0.5
d10run "b t" "wooldid y i tfr ttre, att cluster(i) esprelength(1) espostlength(1)"
if r(rc) != 411 | r(txt) != 1 local ++d10f
qui gen double ttrefr = ttre + 0.5
d10run "b ttre" "wooldid y i t ttrefr, att cluster(i) esprelength(1) espostlength(1)"
if r(rc) != 411 | r(txt) != 1 local ++d10f
qui drop tfr ttrefr
* (c) one fractional onset beyond the last period, without and with timetrends
qui gen double ttreo = cond(i == `d10tr', `d10tmax' + 10.5, ttre)
d10run "c" "wooldid y i t ttreo, att cluster(i) esprelength(1) espostlength(1)"
if r(rc) != 411 | r(txt) != 1 local ++d10f
d10run "c tt" "wooldid y i t ttreo, att cluster(i) esprelength(1) espostlength(1) timetrends"
if r(rc) != 411 | r(txt) != 1 local ++d10f
qui drop ttreo
* (d) a fractional t, and separately a fractional i, only on rows with a missing outcome
cap noi wooldid y i t ttre if i != `d10tr', att cluster(i) esprelength(1) espostlength(1)
local rc10r = _rc
local n10r = e(N)
tempname b10r
matrix `b10r' = e(b)
qui gen double ymo = cond(i == `d10tr', ., y)
qui gen double tmo = cond(i == `d10tr', t + 0.5, t)
qui gen double imo = cond(i == `d10tr', i + 0.5, i)
cap noi wooldid ymo i tmo ttre, att cluster(i) esprelength(1) espostlength(1)
local rc10t = _rc
local n10t = cond(_rc == 0, e(N), .)
local m10t = cond(_rc == 0, mreldif(`b10r', e(b)), .)
cap noi wooldid ymo imo t ttre, att cluster(imo) esprelength(1) espostlength(1)
local rc10i = _rc
local n10i = cond(_rc == 0, e(N), .)
local m10i = cond(_rc == 0, mreldif(`b10r', e(b)), .)
dis "D10 d: reference rc=`rc10r' N=`n10r' | fractional t on dropped rows rc=`rc10t' N=`n10t' mreldif=`m10t' | fractional i on dropped rows rc=`rc10i' N=`n10i' mreldif=`m10i'"
if `rc10r' != 0 | `rc10t' != 0 | `rc10i' != 0 | `n10t' != `n10r' | `n10i' != `n10r' | `m10t' > 1e-10 | `m10i' > 1e-10 local ++d10f
qui drop ymo tmo imo
* (e) t and ttre shifted to negative integers (ttre stays missing on never-treated units)
cap noi wooldid y i t ttre, att cluster(i) esprelength(1) espostlength(1)
local rc10o = _rc
tempname b10o
matrix `b10o' = e(b)
qui gen double tneg = t - 3000
qui gen double ttreneg = ttre - 3000
cap noi wooldid y i tneg ttreneg, att cluster(i) esprelength(1) espostlength(1)
local rc10e = _rc
local m10e = cond(_rc == 0, mreldif(`b10o', e(b)), .)
dis "D10 e: original rc=`rc10o' | shifted by -3000 rc=`rc10e' mreldif=`m10e'"
if `rc10o' != 0 | `rc10e' != 0 | `m10e' > 1e-10 local ++d10f
qui drop tneg ttreneg
* (f) randinf() reassigns onsets drawn from the if() rows with a cluster value, which include
* rows the markout drops: a fractional onset on a unit whose outcome is missing is refused
* under randinf(), runs without it, and runs under randinf() when if() excludes the unit; the
* integer twin runs under randinf()
qui gen double ymo = cond(i == `d10tr', ., y)
qui gen double ttrefo = cond(i == `d10tr', ttre + 0.5, ttre)
d10run "f ri" "wooldid ymo i t ttrefo, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(7)"
if r(rc) != 411 | r(txt) != 1 local ++d10f
cap noi wooldid ymo i t ttre, att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(7)
local rc10fi = _rc
cap noi wooldid ymo i t ttrefo, att cluster(i) esprelength(1) espostlength(1)
local rc10fn = _rc
cap noi wooldid y i t ttrefo if i != `d10tr', att cluster(i) esprelength(1) espostlength(1) randinf(shuffle) reps(20) rseed(7)
local rc10fx = _rc
dis "D10 f: integer twin under randinf rc=`rc10fi' | without randinf rc=`rc10fn' | unit excluded by if() rc=`rc10fx'"
if `rc10fi' != 0 | `rc10fn' != 0 | `rc10fx' != 0 local ++d10f
qui drop ymo ttrefo
if `d10f' != 0 {
  dis as error "D10 FAIL: integer gate (`d10f' failing check(s))"
  local ++fails
}
else dis as result "D10 PASS: non-integer i, t or ttre on estimation rows is refused at any safety(), and a non-integer onset on the randinf() design rows under randinf(); on dropped rows it runs"

* ---- D11: contreatelasticity without contreat() -> r(198) with its error, linear and under
* poisson, rather than rc 0 with the results heading relabelled; with contreat() it runs,
* prints the semi-elasticity heading and carries the pinned att and ame ----
local d11f 0
use "`DATA'/dta_binary", clear
foreach d11p in "" "poisson" {
  local d11y = cond("`d11p'" == "", "y", "ycount")
  qui log using vald_d11.txt, text replace name(vd11)
  cap noi wooldid `d11y' i t ttre, att cluster(i) contreatelasticity `d11p'
  local rc11 = _rc
  qui log close vd11
  local txt = strpos(fileread("vald_d11.txt"), "Error: contreatelasticity has no effect without contreat().") > 0
  cap erase vald_d11.txt
  dis "D11 `d11p': rc=`rc11' error text=`txt'"
  if `rc11' != 198 | `txt' != 1 local ++d11f
}
use "`DATA'/dta_cont", clear
qui log using vald_d11.txt, text replace name(vd11)
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) contreatelasticity esprelength(1) espostlength(1)
local rc11 = _rc
qui log close vd11
local txt = strpos(fileread("vald_d11.txt"), "Marginal Treatment Effects Presented as Semi-elasticities (dyex)") > 0
cap erase vald_d11.txt
local pin 0
if `rc11' == 0 {
  tempname W11
  matrix `W11' = e(wdidmainresults)
  local a11 = `W11'[rownumb(`W11', "main:att"), 1]
  local m11 = `W11'[rownumb(`W11', "main:ame"), 1]
  local pin = reldif(`a11', 10.00779503487724) <= 1e-10 & reldif(`m11', 10.011662047545453) <= 1e-10
}
dis "D11 with contreat(): rc=`rc11' heading=`txt' pinned=`pin' (att `a11' ame `m11')"
if `rc11' != 0 | `txt' != 1 | `pin' != 1 local ++d11f
if `d11f' != 0 {
  dis as error "D11 FAIL: contreatelasticity screen (`d11f' failing check(s))"
  local ++fails
}
else dis as result "D11 PASS: contreatelasticity without contreat() is refused r(198) with its error; with contreat() it runs as pinned"

if `fails' == 0 dis as result "VALDOMAINS_ALL_PASS"
else dis as error "VALDOMAINS_FAILS=`fails'"

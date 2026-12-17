* test_fenotation.do - certification of what fe() accepts.
* fe() takes groupings (a variable alone, an interaction of factors) and slopes written
* i.g#c.z. It is a factor varlist, so Stata writes every operator out before wooldid sees the
* list, and a continuous variable left standing alone loses its c.: i.g##c.z arrives as
* i.g z i.g#c.z and c.z as z, which absorb() reads as a grouping (one fixed effect per distinct
* value: every row a singleton and r(2001) when z is continuous, a different model with no
* message when its values repeat). wooldid reads the option as typed and refuses, r(198), a
* term that enters a continuous variable on its own.
*   R legs  i.g##c.z and its spellings (c.z##i.g; two slopes; a factor pair ## a slope; a z
*           with repeating values, which used to run; the time variable as the slope; under
*           poisson; in quotes; in capitals; with an if condition and weights; with
*           bootstrap()), whitespace following operators, and the message
*   S legs  a continuous variable alone (c.z; with repeating values, which used to run; in
*           capitals; c.(z x); among accepted terms) and an interaction of continuous
*           variables only, and the message
*   T legs  a product of continuous variables inside an absorbed interaction. The
*           absorption engine would treat x and z as separate slopes in i.g#c.x#c.z.
*   A legs  what is accepted, each with return code 0: a variable alone; two; the slopes with
*           # (i.g i.g#c.z); factor ## factor; ## inside controls(); the slope term without its
*           factor; a variable alone beside a slope on another variable; under poisson; the
*           list i.g z i.g#c.z typed out by hand; ## between the factors of a slope term
*           (i.g##i.h#c.z, which gives slopes only); (i.g i.h)#c.z; c.z#i.g; a variable alone
*           that is also a control; quoted and parenthesized lists; whitespace;
*           separate slopes; two factors with one slope; a product in controls()
*   M legs  the model: fe(id i.g i.g#c.z) fits what controls(i.g#c.z) fe(id i.g) fits (every e(b)
*           row within 1e-6 of a standard error, standard errors within 1e-5, relative)
*   P legs  replications are handed the list the observed run passed and do not stop on it:
*           bootstrap and randinf with the # form, return code 0 and every replication available
* Run from test/:  "<stata>" -e do test_fenotation.do   -> expect FENOTATION_ALL_PASS
clear all
set more off
set graphics off
set linesize 255

local REPO ".."
do "`REPO'/wooldidinstall/wooldid.ado"

global FN_FAILS 0
global FN_N 0
cap prog drop fnfail
prog def fnfail
  di as error `"`0'"'
  global FN_FAILS = ${FN_FAILS} + 1
end

* ---------------------------------------------------------------- data
clear
set seed 60311
qui set obs 300
gen long id = _n
gen double u = runiform()
gen coh = cond(u < .35, 4, cond(u < .7, 6, .))
gen byte g = 1 + mod(id, 3)
gen byte h = 1 + mod(id, 2)
gen double ai = rnormal()
qui expand 8
bysort id: gen int t = _n
gen cohort = cond(missing(coh), 99, coh)
gen byte post = t >= coh & coh < .
gen double z = rnormal()
gen double x = rnormal()
gen double w = .5 + runiform()
gen int zi = round(3*rnormal())
gen double y = ai + .15*t + .3*z*g - .2*x + .1*zi + post*.8 + rnormal()
gen double yp = rpoisson(exp(.1*ai + .05*t + .05*z + post*.3))
drop u ai post
sort id t
tempfile fndata
qui save `fndata'
global FN_DATA `"`fndata'"'

* fnrc LEG WANT : command   the return code of the command must be WANT
cap prog drop fnrc
prog def fnrc
  gettoken leg 0 : 0
  gettoken want 0 : 0
  gettoken colon 0 : 0
  global FN_N = ${FN_N} + 1
  use `"$FN_DATA"', clear
  cap qui `0'
  local rc = _rc
  di "`leg' rc=`rc' want=`want'"
  if `rc' != `want' fnfail "`leg' FAIL: return code `rc', want `want': `0'"
end

* fnmsg LEG "text" : command   the command must print text (blanks squeezed, lines joined)
cap prog drop fnmsg
prog def fnmsg
  gettoken leg 0 : 0
  gettoken want 0 : 0
  gettoken colon 0 : 0
  global FN_N = ${FN_N} + 1
  use `"$FN_DATA"', clear
  tempname fnlog
  tempfile fnlogf
  qui log using `"`fnlogf'"', text replace name(`fnlog')
  cap noi `0'
  local rc = _rc
  qui log close `fnlog'
  local fntxt = subinstr(subinstr(fileread(`"`fnlogf'"'), char(10), " ", .), char(13), "", .)
  local fntxt = stritrim(`"`fntxt'"')
  local fnhit = strpos(`"`fntxt'"', `"`want'"') != 0
  di "`leg' rc=`rc' message found=`fnhit'"
  if !`fnhit' | `rc' != 198 fnfail "`leg' FAIL: rc `rc', message found `fnhit'"
end

* ---------------------------------------------------------------- R: i.g##c.z
fnrc R1 198 : wooldid y cohort t coh, cluster(id) fe(id i.g##c.z)
fnrc R2 198 : wooldid y cohort t coh, cluster(id) fe(id c.z##i.g)
fnrc R3 198 : wooldid y cohort t coh, cluster(id) fe(id i.g##c.(z x))
fnrc R4 198 : wooldid y cohort t coh, cluster(id) fe(id i.g#i.h##c.z)
fnrc R5 198 : wooldid y cohort t coh, cluster(id) fe(id i.g##c.zi)
fnrc R6 198 : wooldid y cohort t coh, cluster(id) fe(i.id##c.t)
fnrc R7 198 : wooldid yp cohort t coh, poisson cluster(id) fe(id i.g##c.z)
fnrc R8 198 : wooldid y cohort t coh, cluster(id) fe(id "i.g##c.z")
fnrc R9 198 : wooldid y cohort t coh, cluster(id) fe(id I.g##C.z)
fnrc R10 198 : wooldid y cohort t coh if t > 1 [aw=w], cluster(id) fe(id i.g##c.z)
fnrc R11 198 : wooldid y cohort t coh, cluster(id) fe(id i.g##c.z) bootstrap(standard) reps(5) rseed(4411)
fnmsg R12 "notation not accepted for categorical-continuous interactions in fe(); please specify such interactions only using 'i.x#c.x2' type notation." : wooldid y cohort t coh, cluster(id) fe(id i.g##c.z)
fnrc R13 198 : wooldid y cohort t coh, cluster(id) fe(id c.zi## i.g)
fnrc R14 198 : wooldid y cohort t coh, cluster(id) fe(id i.g##c. zi)
fnrc R15 198 : wooldid y cohort t coh, cluster(id) fe(id "c.zi##" i.g)
fnrc R16 198 : wooldid y cohort t coh, cluster(id) fe(id (c.zi)## i.g)
fnrc R17 198 : wooldid y cohort t coh, cluster(id) fe(id c.zi# # i.g)
fnrc R18 198 : wooldid y cohort t coh, cluster(id) fe(id (g)c.zi## i.h)

* ---------------------------------------------------------------- S: a continuous variable on its own
fnrc S1 198 : wooldid y cohort t coh, cluster(id) fe(id c.z)
fnrc S2 198 : wooldid y cohort t coh, cluster(id) fe(id c.zi)
fnrc S3 198 : wooldid y cohort t coh, cluster(id) fe(id C.zi)
fnrc S4 198 : wooldid y cohort t coh, cluster(id) fe(id c.(zi x))
fnrc S5 198 : wooldid y cohort t coh, cluster(id) fe(id g c.zi i.g#c.z)
fnrc S6 198 : wooldid y cohort t coh, cluster(id) fe(id c.z#c.x)
fnmsg S7 "not accepted in fe() unless interacted with a categorical variable using 'i.x#c.x2' type notation" : wooldid y cohort t coh, cluster(id) fe(id c.zi)
fnrc S8 198 : wooldid y cohort t coh, cluster(id) fe(id c. zi)

* ---------------------------------------------------------------- T: multiple continuous factors
fnmsg T1 "an interaction in fe() may include only one continuous variable" : wooldid y cohort t coh, cluster(id) fe(id i.g#c.x#c.z)
fnrc T2 198 : wooldid y cohort t coh, cluster(id) fe(id c.x# c.z# i.g)
fnrc T3 198 : wooldid y cohort t coh, cluster(id) fe(id i.g#c.x#c.x)
fnrc T4 198 : wooldid yp cohort t coh, poisson cluster(id) fe(id i.g#c.x#c.z)
fnrc T5 198 : wooldid y cohort t coh, cluster(id) fe(id (i.g i.h)#c.x#c.z)
fnrc T6 198 : wooldid y cohort t coh, cluster(id) fe(id (g)i.h#c.x#c.z)

* ---------------------------------------------------------------- A: accepted
fnrc A1 0 : wooldid y cohort t coh, cluster(id) fe(id)
fnrc A2 0 : wooldid y cohort t coh, cluster(id) fe(id g)
fnrc A3 0 : wooldid y cohort t coh, cluster(id) fe(id i.g i.g#c.z)
fnrc A4 0 : wooldid y cohort t coh, cluster(id) fe(id i.g##i.h)
fnrc A5 0 : wooldid y cohort t coh, cluster(id) fe(id) controls(i.g##c.z)
fnrc A6 0 : wooldid y cohort t coh, cluster(id) fe(id i.g#c.z)
fnrc A7 0 : wooldid y cohort t coh, cluster(id) fe(id zi i.g#c.z)
fnrc A8 0 : wooldid yp cohort t coh, poisson cluster(id) fe(id i.g i.g#c.z)
fnrc A9 0 : wooldid y cohort t coh, cluster(id) fe(id i.g zi i.g#c.zi)
fnrc A10 0 : wooldid y cohort t coh, cluster(id) fe(id i.g##i.h#c.z)
fnrc A11 0 : wooldid y cohort t coh, cluster(id) fe(id (i.g i.h)#c.z)
fnrc A12 0 : wooldid y cohort t coh, cluster(id) fe(id c.z#i.g)
fnrc A13 0 : wooldid y cohort t coh, cluster(id) fe(id zi) controls(c.zi#c.x)
fnrc A14 0 : wooldid y cohort t coh, cluster(id) fe(id i.g# c.z)
fnrc A15 0 : wooldid y cohort t coh, cluster(id) fe("id i.g#c.z")
fnrc A16 0 : wooldid y cohort t coh, cluster(id) fe((id i.g#c.z))
fnrc A17 0 : wooldid y cohort t coh, cluster(id) fe(id i.g# c.(x z))
fnrc A18 0 : wooldid y cohort t coh, cluster(id) fe(id i.g#c. z)
fnrc A19 0 : wooldid y cohort t coh, cluster(id) fe(id i.g#i.h#c.z)
fnrc A20 0 : wooldid y cohort t coh, cluster(id) fe(id) controls(i.g#c.x#c.z)
fnrc A21 0 : wooldid y cohort t coh, cluster(id) fe(id ((i.g i.h)#c.z))
fnrc A22 0 : wooldid y cohort t coh, cluster(id) fe(id i.g#c.z- x)
fnrc A23 0 : wooldid y cohort t coh, cluster(id) fe(id (g)i.h)
fnrc A24 0 : wooldid y cohort t coh, cluster(id) fe(id i.g#c.(x z)h)
fnrc A25 0 : wooldid y cohort t coh, cluster(id) fe(id ib(1)i.g#c.z)

* ---------------------------------------------------------------- M: the model
global FN_N = ${FN_N} + 1
tempname b0 V0 b1 V1
use `"$FN_DATA"', clear
cap qui wooldid y cohort t coh, cluster(id) fe(id i.g i.g#c.z) esprelength(2) espostlength(2)
local rc0 = _rc
if `rc0' == 0 {
  matrix `b0' = e(b)
  matrix `V0' = e(V)
}
use `"$FN_DATA"', clear
cap qui wooldid y cohort t coh, cluster(id) fe(id i.g) controls(i.g#c.z) esprelength(2) espostlength(2)
local rc1 = _rc
if `rc1' == 0 {
  matrix `b1' = e(b)
  matrix `V1' = e(V)
}
local zx .
local sx .
local nr 0
if `rc0' == 0 & `rc1' == 0 {
  local zx 0
  local sx 0
  local nr = colsof(`b0')
  if `nr' != colsof(`b1') local zx .
  else {
    forval j = 1/`nr' {
      local s0 = sqrt(`V0'[`j', `j'])
      local s1 = sqrt(`V1'[`j', `j'])
      if !(`s1' > 0 & `s1' < .) | !(`s0' > 0 & `s0' < .) {
        local zx .
        continue
      }
      local zx = max(`zx', abs(`b0'[1, `j'] - `b1'[1, `j'])/`s1')
      local sx = max(`sx', abs(`s0'/`s1' - 1))
    }
  }
}
di "M1 rc=`rc0'/`rc1' rows=`nr' z=" %9.2e `zx' " se_rel=" %9.2e `sx'
if !(`zx' <= 1e-6) | !(`sx' <= 1e-5) | `nr' == 0 fnfail "M1 FAIL: fe(id i.g i.g#c.z) differs from controls(i.g#c.z) fe(id i.g)"

* ---------------------------------------------------------------- P: replications
global FN_N = ${FN_N} + 1
use `"$FN_DATA"', clear
cap qui wooldid y cohort t coh, cluster(id) fe(id i.g i.g#c.z) bootstrap(standard) reps(10) rseed(4411)
local rc = _rc
local nav .
if `rc' == 0 {
  tempname fnbd
  cap matrix `fnbd' = e(bootdist)
  if _rc == 0 {
    local nav 0
    forval r = 1/`=rowsof(`fnbd')' {
      if `fnbd'[`r', 1] < . local ++nav
    }
  }
}
di "P1 rc=`rc' replications with an estimate=`nav'"
if `rc' != 0 | `nav' != 10 fnfail "P1 FAIL: bootstrap with fe(id i.g i.g#c.z): rc `rc', `nav' of 10 replications"
fnrc P2 0 : wooldid y cohort t coh, cluster(id) fe(id i.g i.g#c.z) randinf(shuffle) reps(10) rseed(4411)

if ${FN_N} != 60 fnfail "checks run: ${FN_N}, want 60"
if $FN_FAILS == 0 di as result "FENOTATION_ALL_PASS"
else di as error "FENOTATION_FAILS=$FN_FAILS"

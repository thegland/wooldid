* Targeted suite for event-study figures in which some horizons have an interval and others an
* estimate without one (an ES_ame structural zero: exactly 0 with no standard error, which
* randinf() reports without randomization inference and an analytic run without an interval).
* Such a figure is drawn as wooldid_cfxplots draws a cfx figure of that kind: the line and the
* band with cmissing(n), so the band stops at each horizon without both bounds instead of
* running across it, and a capped spike (rcap, the figure's first layer) at each horizon whose
* interval has no neighbouring interval; the reference point is drawn as before. A simultaneous
* band (the dashed pair) breaks at the same horizons, and at a horizon with a capped spike its
* stored band is a dashed capped spike (the second layer). Every other figure keeps its plain
* command, and the saved plot data do not change.
* Run from test/: "<stata>" -e do test_esgap.do -> ESGAP_ALL_PASS
clear all
set more off
set graphics off
set linesize 255
qui do "../wooldidinstall/wooldid.ado"
local fails 0

* twelve groups of four persons (cluster i or pid), cohorts 5 (i 1-3) and 7 (i 4-6), never
* treated i 7-12, two subgroups by group. z 1: every treated person at a zero dose before onset,
* so the pre-treatment ES_ame horizons are structural zeros
cap program drop mkesg
program define mkesg
  args z
  clear
  set seed 4242
  set sortseed 4242
  qui set obs 48
  qui gen pid = _n
  qui gen i = ceil(pid/4)
  qui gen double ttre = cond(i <= 3, 5, cond(i <= 6, 7, .))
  qui gen sg = 1 + mod(i, 2)
  qui expand 10
  qui bysort pid: gen t = _n
  qui gen intensity = 1 + runiform()
  qui gen y = (1 + intensity)*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
  sort pid t
  if "`z'" == "1" qui replace intensity = 0 if t < ttre & ttre < .
end

* erase every file of a stem
cap program drop rmesg
program define rmesg
  args stem
  local fs : dir . files "`stem'_*"
  foreach f of local fs {
    erase "`f'"
  }
end

* the ES_ame rows of a results matrix as a pattern in relyr order, one letter per row: E an
* estimate with both bounds, e an estimate without both bounds. r(pat)
cap program drop espat
program define espat, rclass
  args mat fam
  tempname W
  matrix `W' = `mat'
  local rn : roweq `W'
  local pat
  forval r = 1/`=rowsof(`W')' {
    if "`: word `r' of `rn''" != "`fam'" continue
    if `W'[`r', 1] >= . local pat `pat'o
    else if `W'[`r', 5] < . & `W'[`r', 6] < . local pat `pat'E
    else local pat `pat'e
  }
  return local pat "`pat'"
end

* a saved event-study figure drawn broken: the line and the band carry cmissing(n) (and the
* dashed pair, with sb 1); with iso non-empty its first layer is the capped spike, whose serset
* (the figure's first) holds exactly the relyr values in iso, and the figure's last serset holds
* the nr plotted rows (the family's and the reference); with iso empty there is no capped spike.
* With sbiso 1 the dashed capped spike of the simultaneous band follows the capped spike, as
* the second layer. r(bad)
cap program drop esbrk
program define esbrk, rclass
  args gph iso nr sb sbiso
  local bad 0
  qui graph describe "`gph'"
  local gc `"`r(command)'"'
  if !strpos(`"`gc'"', "(connected estimate relyr, color(navy) cmissing(n))") | !strpos(`"`gc'"', "(rarea lb ub relyr,color(navy%50) cmissing(n))") local ++bad
  if "`sb'" == "1" & !strpos(`"`gc'"', "(rline __wdsblo __wdsbhi relyr, lpattern(dash) lcolor(navy) cmissing(n))") local ++bad
  local wcap "twoway (rcap lb ub relyr if __wdesiso, color(navy%50)) (connected"
  if "`sbiso'" == "1" local wcap "twoway (rcap lb ub relyr if __wdesiso, color(navy%50)) (rcap __wdsblo __wdsbhi relyr if __wdesiso, lpattern(dash) lcolor(navy)) (connected"
  if "`iso'" != "" & strpos(`"`gc'"', "`wcap'") != 1 local ++bad
  if "`iso'" == "" & strpos(`"`gc'"', "rcap") local ++bad
  if `bad' dis as error `"  `gph': command `macval(gc)'"'
  local lv
  local nb 0
  preserve
  cap noi {
    serset clear
    graph use "`gph'", nodraw
    serset use, clear
    local nb = _N
    if "`iso'" != "" {
      serset set 0
      serset use, clear
      qui levelsof relyr, local(lv)
    }
  }
  if _rc != 0 local ++bad
  restore
  cap graph drop _all
  serset clear
  local lv `lv'
  if "`lv'" != "`iso'" | `nb' != `nr' {
    dis as error "  `gph': capped spikes at `lv' (want `iso'), `nb' rows drawn (want `nr')"
    local ++bad
  }
  return scalar bad = `bad'
end

* a saved event-study figure with the plain command: the line and the band (and, with sb 1, the
* dashed pair) as before, no cmissing() and no capped spike. r(bad)
cap program drop espln
program define espln, rclass
  args gph sb
  qui graph describe "`gph'"
  local gc `"`r(command)'"'
  local want "twoway (connected estimate relyr, color(navy)) (rarea lb ub relyr,color(navy%50)) "
  if "`sb'" == "1" local want "`want'(rline __wdsblo __wdsbhi relyr, lpattern(dash) lcolor(navy)) if"
  else local want "`want' if"
  local bad = (strpos(`"`gc'"', "`want'") != 1 | strpos(`"`gc'"', "cmissing") | strpos(`"`gc'"', "rcap"))
  if `bad' dis as error `"  `gph': command `macval(gc)'"'
  return scalar bad = `bad'
end

* the saved plot data hold no working variable of the figures
cap program drop esdta
program define esdta, rclass
  args dta
  preserve
  qui use "`dta'", clear
  local bad 0
  foreach v in __wdesiso __wdsblo __wdsbhi {
    cap confirm variable `v'
    if _rc == 0 local ++bad
  }
  restore
  return scalar bad = `bad'
end

* ---- G1-G5: the ES_ame figure of a run whose pre-treatment ES_ame horizons are structural zeros
* (pattern asserted) is drawn broken, and its ES_att figure (an interval at every horizon) keeps
* the plain command. G1 randinf(); G2 randinf() with fastnose; G3 randinf() under
* esfixedbaseperiod esrelativeto(-2) espostlength(1), where post0 is the one horizon with an
* interval, between pre1 (no interval) and the end of the axis: it gets a capped spike; G4 an
* analytic run, cluster(pid); G5 the same with simultaneousbands, whose ES_ame band covers the
* post-treatment horizons only: the dashed pair breaks too, and the ES_att figure keeps its plain
* command with the band ----
local B y i t ttre, contreat(intensity) contreatcontrols(basic) esprelength(2) makeplots
local RI randinf(shuffle) reps(30) rseed(5)
foreach lg in G1 G2 G3 G4 G5 {
  if "`lg'" == "G1" local o cluster(i) `RI' espostlength(2)
  if "`lg'" == "G2" local o cluster(i) `RI' espostlength(2) fastnose
  if "`lg'" == "G3" local o cluster(i) `RI' esrelativeto(-2) esfixedbaseperiod espostlength(1)
  if "`lg'" == "G4" local o cluster(pid) espostlength(2)
  if "`lg'" == "G5" local o cluster(pid) espostlength(2) simultaneousbands
  local bpat = cond("`lg'" == "G3", "eeE", "eeEE")
  local iso = cond("`lg'" == "G3", "0", "")
  local nr = strlen("`bpat'") + 1
  local sb = ("`lg'" == "G5")
  mkesg 1
  graph drop _all
  rmesg esg
  cap noi wooldid `B' `o' saveplots(esg)
  local rc = _rc
  local bad 0
  if `rc' != 0 local ++bad
  else {
    espat e(wdidmainresults) ES_ame
    if "`r(pat)'" != "`bpat'" {
      dis as error "`lg' precondition not met: ES_ame pattern `r(pat)' (want `bpat')"
      local ++bad
    }
    espat e(wdidmainresults) ES_att
    if !regexm("`r(pat)'", "^E+$") {
      dis as error "`lg' precondition not met: ES_att pattern `r(pat)'"
      local ++bad
    }
    if `sb' {
      cap confirm matrix e(esband_ame)
      if _rc != 0 {
        dis as error "`lg' precondition not met: no simultaneous band for ES_ame"
        local ++bad
      }
    }
    esbrk "esg_ES_ame.gph" "`iso'" `nr' `sb'
    local bad = `bad' + r(bad)
    espln "esg_ES_att.gph" `sb'
    local bad = `bad' + r(bad)
    esdta "esg_ES.dta"
    local bad = `bad' + r(bad)
  }
  if `bad' dis as error "`lg' FAIL: rc=`rc' bad=`bad'"
  else dis as result "`lg' PASS"
  local fails = `fails' + (`bad' > 0)
}
rmesg esg

* removes the interval of one row of a posted results table (eclass, so the change is in e())
cap program drop esgcut
program define esgcut, eclass
  args mat row
  tempname M
  matrix `M' = e(`mat')
  local r = rownumb(`M', "`row'")
  matrix `M'[`r', 5] = .
  matrix `M'[`r', 6] = .
  ereturn matrix `mat' = `M'
end

* ---- G6: a subgroup figure. An analytic run by subgroup with an interval at every horizon; the
* interval of subgroup 1's ES_att pre1 is then removed from the posted table and the figures
* are drawn again from e() by wooldid_esplots: subgroup 1's ES_att figure is drawn broken, with
* a capped spike at post0 (pre1 on its left has no interval; pre2 forms a band with the
* reference), and every other figure keeps the plain command it had on the run itself ----
mkesg 0
graph drop _all
rmesg esg6
local bad 0
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) esprelength(2) makeplots cluster(pid) subgroups(sg) saveplots(esg6)
local rc = _rc
if `rc' != 0 local ++bad
else {
  espat e(wdidsgresults_1) ES_att
  if "`r(pat)'" != "EEE" {
    dis as error "G6 precondition not met: subgroup 1 ES_att pattern `r(pat)'"
    local ++bad
  }
  local plain
  foreach f in ES_att ES_ame ES_att_sg1 ES_ame_sg1 ES_att_sg2 ES_ame_sg2 {
    espln "esg6_`f'.gph" 0
    if r(bad) local plain `plain' `f'
  }
  if "`plain'" != "" {
    dis as error "G6 precondition not met: run figures not plain: `plain'"
    local ++bad
  }
  rmesg esg6
  esgcut wdidsgresults_1 ES_att:pre1
  espat e(wdidsgresults_1) ES_att
  if "`r(pat)'" != "EeE" local ++bad
  cap noi wooldid_esplots , saveplots(esg6)
  if _rc != 0 local ++bad
  else {
    esbrk "esg6_ES_att_sg1.gph" "0" 4 0
    local bad = `bad' + r(bad)
    foreach f in ES_att ES_ame ES_ame_sg1 ES_att_sg2 ES_ame_sg2 {
      espln "esg6_`f'.gph" 0
      local bad = `bad' + r(bad)
    }
    esdta "esg6_ES_sg_1.dta"
    local bad = `bad' + r(bad)
  }
}
rmesg esg6
if `bad' dis as error "G6 FAIL: rc=`rc' bad=`bad'"
else dis as result "G6 PASS"
local fails = `fails' + (`bad' > 0)
graph drop _all

* ---- G7: a broken figure with a simultaneous band. An analytic run, cluster(pid),
* simultaneousbands, every treated person at a zero dose one period after onset: ES_ame post1 is
* a structural zero (pattern asserted), and post2, between it and the end of the axis, has an
* interval and a stored band (asserted). post2 gets the capped spike of its interval and, after
* it, a dashed capped spike whose serset holds post2 alone with the stored band's endpoints; the
* ES_att figure keeps the plain command with the band ----
mkesg 0
qui replace intensity = 0 if t == ttre + 1 & ttre < .
graph drop _all
rmesg esg7
local bad 0
cap noi wooldid `B' cluster(pid) espostlength(3) simultaneousbands saveplots(esg7)
local rc = _rc
if `rc' != 0 local ++bad
else {
  espat e(wdidmainresults) ES_ame
  if "`r(pat)'" != "EEEeE" {
    dis as error "G7 precondition not met: ES_ame pattern `r(pat)' (want EEEeE)"
    local ++bad
  }
  local blo .
  local bhi .
  cap confirm matrix e(esband_ame)
  if _rc == 0 {
    tempname SB
    matrix `SB' = e(esband_ame)
    forval c = 1/`=colsof(`SB')' {
      if `SB'[3, `c'] == 2 {
        local blo = `SB'[1, `c']
        local bhi = `SB'[2, `c']
      }
    }
  }
  if `blo' >= . | `bhi' >= . {
    dis as error "G7 precondition not met: no stored ES_ame band at relyr 2"
    local ++bad
  }
  esbrk "esg7_ES_ame.gph" "2" 6 1 1
  local bad = `bad' + r(bad)
  * the two capped spikes share the figure's first serset (one row, relyr 2); the serset renames
  * the band variables, so they are the two besides lb, ub and relyr, in that order: the stored
  * endpoints
  local got 0
  preserve
  cap noi {
    serset clear
    graph use "esg7_ES_ame.gph", nodraw
    serset set 0
    serset use, clear
    qui ds lb ub relyr, not
    local sbv `r(varlist)'
    if _N == 1 & wordcount("`sbv'") == 2 {
      local v1 : word 1 of `sbv'
      local v2 : word 2 of `sbv'
      if relyr[1] == 2 & reldif(`v1'[1], `blo') < 1e-12 & reldif(`v2'[1], `bhi') < 1e-12 local got 1
    }
  }
  restore
  cap graph drop _all
  serset clear
  if !`got' {
    dis as error "  esg7_ES_ame.gph: no dashed capped spike at relyr 2 holding the stored band"
    local ++bad
  }
  espln "esg7_ES_att.gph" 1
  local bad = `bad' + r(bad)
  esdta "esg7_ES.dta"
  local bad = `bad' + r(bad)
}
rmesg esg7
if `bad' dis as error "G7 FAIL: rc=`rc' bad=`bad'"
else dis as result "G7 PASS"
local fails = `fails' + (`bad' > 0)
graph drop _all

if `fails' == 0 dis as result "ESGAP_ALL_PASS"
else {
  dis as error "ESGAP: `fails' failure(s)"
  exit 9
}

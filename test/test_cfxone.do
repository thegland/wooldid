* Targeted suite for continuous-treatment plots that realize a single lattice level or whose dose
* effect is omitted at some or all levels.
* margins over() drops the over() stripe when a plot's subpopulation realizes one lattice level:
* the ATT row comes back as 1.<target flag> and the dose row as <contreat> (o.<contreat> when the
* dose effect is omitted). wooldid reads the realized level from the data and keys both rows
* lattice_<level>. Most fixtures put the treated units at lattice level 2, so a row keyed by the
* target flag's 1 would be visible as lattice_1.
* The figures: a plot that realizes one lattice level gets no figure (neither the ATT nor the
* dose figure), on every path; its matrices are still posted and its rows still go to the
* plot-data file. A dose plot with fewer than two estimated levels (none, or one beside omitted
* ones) gets no dose figure. A dose effect of exactly 0 with no standard error (margins without
* standard errors does not mark an omitted level) is posted as missing, on the observed run and
* in every replication. A dose plot mixing at least two estimated levels with omitted ones is
* drawn from its matrix: an omitted level whose ATT level is estimated is a structural zero and
* is drawn as a point at 0 with no interval, as the event-study figure draws one (the posted
* matrix keeps it missing); its band breaks at each omitted level (cmissing(n)), and an
* estimated level whose interval has no neighbouring interval gets a capped spike. Under bootstrap(), cfx plot cells resting on fewer draws than
* the completed replications are reported in one caution, as under randinf(). Any figure with
* an interval at some level and an estimate without one at another is drawn the same broken
* way, and so is an ATT figure with an omitted level; a plot that gets no figure leaves no graph
* of its name in memory. Under randinf(), a dose (ame) results row that is a structural zero
* (exactly 0, no standard error) keeps its 0 and gets no randomization inference, and a
* subgroup contrast or across-subgroup equality test involving one gets none either; on the
* analytic and bootstrap paths such a contrast, or one with a withheld pre-treatment dose row,
* keeps only its estimate and the equality test is left out (under bootstrap(), recorded in
* e(boot_sgjt_absent) with the reason structuralzero).
* Run from test/: "<stata>" -e do test_cfxone.do -> CFXONE_ALL_PASS
clear all
set more off
set graphics off
set linesize 255
qui do "../wooldidinstall/wooldid.ado"
local fails 0

* one row per i-t cell with i the unit: every dose-slope term is dropped and the dose effect
* is omitted; the three treated units sit at lattice level 2
cap program drop mkone
program define mkone
  clear
  set seed 2511
  set sortseed 2511
  qui set obs 10
  qui gen i = _n
  qui gen double ttre = cond(_n <= 2, 5, cond(_n == 3, 7, .))
  qui expand 10
  qui bysort i: gen t = _n
  qui gen y = 1.5*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
  set seed 77
  qui gen intensity = 1 + runiform()
  qui gen clat = cond(ttre < ., 2, 1)
end

* four persons per i-t cell, so the dose slopes are identified; treated at lattice level 2
cap program drop mkonegrp
program define mkonegrp
  clear
  set seed 4242
  set sortseed 4242
  qui set obs 48
  qui gen pid = _n
  qui gen i = ceil(pid/4)
  qui gen double ttre = cond(i <= 3, 5, cond(i <= 6, 7, .))
  qui expand 10
  qui bysort pid: gen t = _n
  qui gen intensity = 1 + runiform()
  qui gen clat = cond(ttre < ., 2, 1 + mod(pid, 3))
  qui gen y = (1 + intensity)*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
  sort pid t
end

* four persons per i-t cell, 24 groups (cohorts 5: i 1-6, 7: i 7-12, never: i 13-24), the
* lattice by person over three levels, two subgroups by group
cap program drop mkmulti
program define mkmulti
  clear
  set seed 8675
  set sortseed 8675
  qui set obs 96
  qui gen pid = _n
  qui gen i = ceil(pid/4)
  qui gen double ttre = cond(i <= 6, 5, cond(i <= 12, 7, .))
  qui gen sg = 1 + mod(i, 2)
  qui expand 10
  qui bysort pid: gen t = _n
  qui gen intensity = 1 + runiform()
  qui gen clat = 1 + mod(pid, 3)
  qui gen y = (1 + intensity)*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
  sort pid t
end

* runs one leg and checks: rc 0; e(cfxame_cfxpost) has the ATT twin's row names (lattice_2)
* and is all missing (void) or holds an estimate (live); no figure in memory or on disk for
* the one-level plot (neither ATT nor dose); the ATT cell equals the main att (the plot covers
* the whole post-treatment sample); the plot-data file carries both rows; live output from the
* header on equals replay
cap program drop oneleg
program define oneleg, rclass
  args lg void cmd
  local bad 0
  graph drop _all
  local fs : dir . files "`lg'_*"
  foreach f of local fs {
    erase "`f'"
  }
  cap log close ol
  qui log using "`lg'_live.txt", text replace name(ol)
  cap noi wooldid `cmd' saveplots(`lg')
  local rc = _rc
  qui log close ol
  if `rc' != 0 {
    dis as error "`lg' FAIL: rc=`rc' (expected 0)"
    return scalar bad = 1
    exit
  }
  qui log using "`lg'_replay.txt", text replace name(ol)
  cap noi wooldid
  qui log close ol
  tempname A M W
  matrix `A' = e(cfxatt_cfxpost)
  matrix `M' = e(cfxame_cfxpost)
  matrix `W' = e(wdidmainresults)
  if "`: rownames `A''" != "lattice_2" | "`: rownames `M''" != "lattice_2" {
    dis as error "`lg' FAIL: row names att '`: rownames `A''' ame '`: rownames `M''' (expected lattice_2 on both)"
    local ++bad
  }
  local nmiss 0
  forval j = 1/`=colsof(`M')' {
    if `M'[1, `j'] >= . local ++nmiss
  }
  if `void' & `nmiss' != colsof(`M') {
    dis as error "`lg' FAIL: the omitted dose cell is not all missing"
    local ++bad
  }
  if !`void' & `M'[1, 1] >= . {
    dis as error "`lg' FAIL: the estimated dose cell is missing"
    local ++bad
  }
  if reldif(`A'[1, 1], `W'[rownumb(`W', "att"), 1]) > 1e-8 {
    dis as error "`lg' FAIL: the one-level ATT cell " `A'[1, 1] " differs from the main att " `W'[rownumb(`W', "att"), 1]
    local ++bad
  }
  qui graph dir, memory
  local gl `r(list)'
  local hasame : list posof "cfxame_cfxpost" in gl
  local hasatt : list posof "cfxatt_cfxpost" in gl
  cap confirm file "`lg'_cfxame_cfxpost.gph"
  local ameg = (_rc == 0)
  cap confirm file "`lg'_cfxatt_cfxpost.gph"
  local attg = (_rc == 0)
  if `hasame' | `ameg' | `hasatt' | `attg' {
    dis as error "`lg' FAIL: a figure was drawn or saved for a one-level plot (ame: memory `hasame' file `ameg'; att: memory `hasatt' file `attg')"
    local ++bad
  }
  cap confirm file "`lg'_cfx.dta"
  if _rc != 0 {
    dis as error "`lg' FAIL: no plot-data file"
    local ++bad
  }
  else {
    preserve
    qui use "`lg'_cfx.dta", clear
    qui count if lattice == 2 & inlist(matname, "cfxame_cfxpost", "cfxatt_cfxpost")
    if r(N) != 2 {
      dis as error "`lg' FAIL: the plot-data file does not carry the plot's two rows"
      local ++bad
    }
    restore
  }
  * live from the header on vs replay
  foreach k in live replay {
    tempname fh
    local txt`k'
    local on 0
    file open `fh' using "`lg'_`k'.txt", read text
    file read `fh' line
    while r(eof) == 0 {
      if strpos(`"`macval(line)'"', "Wooldid Estimation for Outcome") local on 1
      if `on' local txt`k' `"`macval(txt`k')'|`macval(line)'"'
      file read `fh' line
    }
    file close `fh'
  }
  if `"`macval(txtlive)'"' != `"`macval(txtreplay)'"' | `"`macval(txtlive)'"' == "" {
    dis as error "`lg' FAIL: live output and replay differ"
    local ++bad
  }
  if `bad' == 0 dis as result "`lg' PASS"
  local fs : dir . files "`lg'_*"
  foreach f of local fs {
    erase "`f'"
  }
  return scalar bad = `bad'
end

* checks a saved dose figure was drawn from its matrix (a twoway of the posted b over lattice):
* the omitted level, whose ATT level is estimated (a structural zero), is plotted as a point at
* exactly 0 with no interval, as the event-study figure draws a structural zero; no other level
* is plotted at 0, and some other level carries an estimate. returns r(bad)
cap program drop figmx
program define figmx, rclass
  args gph lev
  local bad 0
  preserve
  cap noi {
    serset clear
    graph use "`gph'", nodraw
    serset use, clear
  }
  if _rc != 0 local bad 1
  else {
    cap confirm variable b lattice
    if _rc != 0 local bad 1
    else {
      qui count if b == 0 & lattice != `lev'
      if r(N) > 0 local bad 1
      qui count if lattice == `lev' & b == 0
      if r(N) != 1 local bad 1
      cap confirm variable ll ul
      if _rc == 0 {
        qui count if lattice == `lev' & (ll < . | ul < .)
        if r(N) > 0 local bad 1
      }
      qui count if b < . & lattice != `lev'
      if r(N) == 0 local bad 1
    }
  }
  restore
  graph drop _all
  serset clear
  return scalar bad = `bad'
end

local v y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) makecfxplots
* ---- O1: the one-level omitted-dose shape, analytic; O2 the same through lattice(); O3 poisson ----
mkone
oneleg O1 1 "`v' cfxlattice(clat)"
local fails = `fails' + r(bad)
mkone
oneleg O2 1 "`v' lattice(clat)"
local fails = `fails' + r(bad)
mkone
qui gen ypos = exp(0.3*y)
oneleg O3 1 "ypos i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) makecfxplots cfxlattice(clat) poisson"
local fails = `fails' + r(bad)
* ---- O4: cfxplotnose and O4f fastnose (no omitted marker: the unmarked 0 is posted missing) ----
mkone
oneleg O4 1 "`v' cfxlattice(clat) cfxplotnose"
local fails = `fails' + r(bad)
mkone
oneleg O4f 1 "`v' cfxlattice(clat) fastnose"
local fails = `fails' + r(bad)
* ---- O5/O6: the engines ----
mkone
oneleg O5 1 "`v' cfxlattice(clat) bootstrap(standard) reps(20) rseed(7)"
local fails = `fails' + r(bad)
mkone
oneleg O6 1 "`v' cfxlattice(clat) randinf(shuffle) reps(20) rseed(7)"
local fails = `fails' + r(bad)
* ---- O7: one level with the dose effect estimated: keyed lattice_2, estimate posted, no figure ----
mkonegrp
oneleg O7 0 "y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat)"
local fails = `fails' + r(bad)
mkonegrp
oneleg O7B 0 "y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) bootstrap(standard) reps(10) rseed(7)"
local fails = `fails' + r(bad)

* ---- O8/O9: the full-data margins path (nofastcollapse: margins on e(sample)), and user weights ----
mkone
oneleg O8 1 "`v' cfxlattice(clat) nofastcollapse"
local fails = `fails' + r(bad)
mkonegrp
qui gen double wt = 0.5 + mod(pid, 4)/4
oneleg O9 0 "y i t ttre [aw=wt], contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) nofastcollapse"
local fails = `fails' + r(bad)

* ---- O10: one plot void, another live in the same run, both at one level: the pre-treatment
* dose slopes are omitted (dose constant within the i-t cell before onset), the post-treatment
* ones estimated. e(cfxame_cfxpre) is all missing under lattice_2; e(cfxame_cfxpost) keeps its
* estimate; no figure for either plot ----
mkonegrp
qui bysort i t: replace intensity = intensity[1] if t < ttre & ttre < .
sort pid t
graph drop _all
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o10)
local rc = _rc
local bad 0
if `rc' != 0 local ++bad
else {
  tempname P Q
  matrix `P' = e(cfxame_cfxpre)
  matrix `Q' = e(cfxame_cfxpost)
  if "`: rownames `P''" != "lattice_2" | "`: rownames `Q''" != "lattice_2" | "`: rownames e(cfxatt_cfxpre)'" != "lattice_2" local ++bad
  forval j = 1/6 {
    if `P'[1, `j'] < . local ++bad
  }
  if `Q'[1, 1] >= . | `Q'[1, 2] >= . local ++bad
  qui graph dir, memory
  local gl `r(list)'
  foreach g in cfxame_cfxpre cfxame_cfxpost cfxatt_cfxpre cfxatt_cfxpost {
    if `: list posof "`g'" in gl' local ++bad
    cap confirm file "o10_`g'.gph"
    if _rc == 0 local ++bad
  }
}
if `bad' dis as error "O10 FAIL: rc=`rc' bad=`bad'"
else dis as result "O10 PASS"
local fails = `fails' + (`bad' > 0)
local fs : dir . files "o10_*"
foreach f of local fs {
  cap erase "`f'"
}

* ---- O11: makecfxplotsbysg, subgroup 1's treated units at one lattice level (3), subgroup 2
* at three: the sg1 matrices are keyed lattice_3 with estimates and get no figure; sg2 keeps
* lattice_1-3 and its figures ----
mkonegrp
qui gen sg = 1 + mod(i, 2)
qui replace clat = cond(sg == 1, 3, 1 + mod(pid, 3)) if ttre < .
graph drop _all
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) subgroups(sg) makecfxplotsbysg
local rc = _rc
local bad 0
if `rc' != 0 local ++bad
else {
  foreach m in cfxame_cfxpost_sg1 cfxatt_cfxpost_sg1 {
    tempname S
    matrix `S' = e(`m')
    if "`: rownames `S''" != "lattice_3" | `S'[1, 1] >= . | `S'[1, 2] >= . local ++bad
  }
  if "`: rownames e(cfxatt_cfxpost_sg2)'" != "lattice_1 lattice_2 lattice_3" local ++bad
  qui graph dir, memory
  local gl `r(list)'
  if `: list posof "cfxame_cfxpost_sg1" in gl' | `: list posof "cfxatt_cfxpost_sg1" in gl' local ++bad
  if !`: list posof "cfxame_cfxpost_sg2" in gl' | !`: list posof "cfxatt_cfxpost_sg2" in gl' local ++bad
}
if `bad' dis as error "O11 FAIL: rc=`rc' bad=`bad'"
else dis as result "O11 PASS"
local fails = `fails' + (`bad' > 0)

* ---- O12: a multi-level plot whose dose effect is omitted at every level (zero dose at relative
* time -2 for every treated person): e(cfxame_relyrn2) is three rows, all missing; no dose
* figure; its ATT figure and the other plots' figures stand. With and without standard errors
* (cfxplotnose: the three unmarked zeros are posted missing), and under bootstrap() ----
foreach o in "" "cfxplotnose" "bootstrap(standard) reps(10) rseed(3)" {
  mkmulti
  qui replace intensity = 0 if t - ttre == -2
  graph drop _all
  local fs : dir . files "o12_*"
  foreach f of local fs {
    cap erase "`f'"
  }
  cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(post -2) saveplots(o12) `o'
  local rc = _rc
  local bad 0
  if `rc' != 0 local ++bad
  else {
    tempname Z
    matrix `Z' = e(cfxame_relyrn2)
    if "`: rownames `Z''" != "`: rownames e(cfxatt_relyrn2)'" | rowsof(`Z') != 3 local ++bad
    forval r = 1/3 {
      forval j = 1/`=colsof(`Z')' {
        if `Z'[`r', `j'] < . local ++bad
      }
    }
    qui graph dir, memory
    local gl `r(list)'
    if `: list posof "cfxame_relyrn2" in gl' local ++bad
    cap confirm file "o12_cfxame_relyrn2.gph"
    if _rc == 0 local ++bad
    foreach g in cfxatt_relyrn2 cfxame_cfxpost cfxatt_cfxpost {
      if !`: list posof "`g'" in gl' local ++bad
      cap confirm file "o12_`g'.gph"
      if _rc != 0 local ++bad
    }
  }
  if `bad' dis as error "O12 [`o'] FAIL: rc=`rc' bad=`bad'"
  else dis as result "O12 [`o'] PASS"
  local fails = `fails' + (`bad' > 0)
}
local fs : dir . files "o12_*"
foreach f of local fs {
  cap erase "`f'"
}

* ---- O13: a multi-level plot mixing an omitted level with estimated ones: subgroup 1's treated
* sit alone at level 1 with a zero dose before treatment (a zero-dose cell is kept by the
* dose-variation check), subgroup 2's at levels 2 and 3. e(cfxame_cfxpre) has lattice_1 all
* missing and lattices 2-3 estimated; its figure is drawn from the matrix with level 1, whose
* ATT level is estimated, plotted at 0 with no interval (a structural zero, as the event-study
* figure draws one), analytic with and without standard errors, and under randinf() with and
* without cfxplotnose (without it the observed run marks the level omitted on any build; with
* it the level comes back as an unmarked 0, posted missing) ----
foreach o in "" "cfxplotnose" "fastnose" "randinf(shuffle) reps(10) rseed(3)" "randinf(shuffle) reps(10) rseed(3) cfxplotnose" {
  mkmulti
  qui replace clat = cond(sg == 1, 1, 2 + mod(pid, 2)) if ttre < .
  qui replace intensity = 0 if t < ttre & ttre < . & sg == 1
  graph drop _all
  local fs : dir . files "o13_*"
  foreach f of local fs {
    cap erase "`f'"
  }
  * randomization inference needs the cluster to be the cohort variable i
  local cl = cond(strpos("`o'", "randinf"), "i", "pid")
  cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(`cl') makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o13) `o'
  local rc = _rc
  local bad 0
  if `rc' != 0 local ++bad
  else {
    tempname X
    matrix `X' = e(cfxame_cfxpre)
    if "`: rownames `X''" != "lattice_1 lattice_2 lattice_3" local ++bad
    forval j = 1/`=colsof(`X')' {
      if `X'[1, `j'] < . local ++bad
    }
    if `X'[2, 1] >= . | `X'[3, 1] >= . local ++bad
    qui graph dir, memory
    local gl `r(list)'
    foreach g in cfxame_cfxpre cfxatt_cfxpre cfxame_cfxpost cfxatt_cfxpost {
      if !`: list posof "`g'" in gl' local ++bad
      cap confirm file "o13_`g'.gph"
      if _rc != 0 local ++bad
    }
    if `bad' == 0 {
      figmx "o13_cfxame_cfxpre.gph" 1
      local bad = `bad' + r(bad)
    }
  }
  if `bad' dis as error "O13 [`o'] FAIL: rc=`rc' bad=`bad'"
  else dis as result "O13 [`o'] PASS"
  local fails = `fails' + (`bad' > 0)
}
local fs : dir . files "o13_*"
foreach f of local fs {
  cap erase "`f'"
}

* ---- O14: an engine run with makecfxplots equals the same run without it in its main results,
* on a design where some replications hold one lattice level (the lattice is by group: groups
* 1, 7 and 13 at level 1, the rest at level 2; 1 and 7 are the treated groups at level 1). The
* leg also asserts that some replication did realize one level, so a change of seed or fixture
* cannot make it pass without reaching the case: under randinf(), the lattice_1 ATT cell has
* fewer draws than the completed rerandomizations; under bootstrap(), some resample (bootsave())
* draws neither group 1 nor group 7 ----
foreach eng in "randinf(shuffle) reps(30) rseed(5)" "bootstrap(standard) reps(30) rseed(5)" {
  local bad 0
  local reach 0
  forval k = 0/1 {
    mkmulti
    qui replace clat = cond(inlist(i, 1, 7, 13), 1, 2)
    local pl
    if `k' local pl makecfxplots cfxlattice(clat) cfxplottypes(post)
    if `k' & strpos("`eng'", "bootstrap") local pl `pl' bootsave(o14bs, replace)
    cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) `eng' `pl'
    if _rc != 0 local ++bad
    else {
      tempname R`k'
      matrix `R`k'' = e(wdidmainresults)
      local c`k' = cond(e(ri_completed) < ., e(ri_completed), e(boot_completed))
      if `k' & strpos("`eng'", "randinf") {
        cap mata: st_local("n1", strofreal(colnonmissing(st_matrix("e(ridist_cfxatt_cfxpost)")[., 1])))
        if _rc == 0 & "`n1'" != "" local reach = (`n1' < e(ri_completed))
      }
      if `k' & strpos("`eng'", "bootstrap") {
        preserve
        cap noi {
          qui use o14bs, clear
          qui count if _rep > 0 & w_1 == 0 & w_7 == 0
          local reach = (r(N) > 0)
        }
        restore
        cap erase o14bs.dta
      }
    }
  }
  if `bad' == 0 {
    if mreldif(`R0', `R1') != 0 local ++bad
    if `c0' != `c1' local ++bad
    if !`reach' local ++bad
  }
  if `bad' dis as error "O14 [`eng'] FAIL: bad=`bad' (a replication realized one level: `reach')"
  else dis as result "O14 [`eng'] PASS"
  local fails = `fails' + (`bad' > 0)
}

* ---- O15: a replication whose dose effect is omitted at a level contributes no draw for that
* cell. The lattice is by group; half the level-1 groups carry a zero dose throughout (a zero-dose
* cell is kept by the dose-variation check), so a rerandomization that treats only those at level
* 1 has no level-1 dose slope, and its margins (run without standard errors) return an unmarked 0
* there. e(ridist_cfxame_cfxpost) holds no exact 0 and its lattice_1 column has fewer draws than
* the completed replications ----
mkmulti
qui replace clat = 1 + mod(i - 1, 3)
qui replace intensity = 0 if inlist(i, 4, 10, 16, 22)
qui replace y = (1 + intensity)*(t >= ttre & ttre < .) + 0.1*i + 0.05*t + rnormal()
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(post) randinf(shuffle) reps(60) rseed(5)
local rc = _rc
local bad 0
if `rc' != 0 local ++bad
else {
  tempname D
  cap matrix `D' = e(ridist_cfxame_cfxpost)
  if _rc != 0 local ++bad
  else {
    mata: st_local("nz", strofreal(sum(st_matrix("`D'") :== 0)))
    mata: st_local("n1", strofreal(colsum(st_matrix("`D'")[., 1] :< .)))
    if `nz' > 0 | `n1' >= e(ri_completed) local ++bad
  }
}
if `bad' dis as error "O15 FAIL: rc=`rc' bad=`bad' zeros=`nz' lattice_1 draws=`n1'"
else dis as result "O15 PASS"
local fails = `fails' + (`bad' > 0)

* ---- O16: on an analytic run the mixed dose figure is drawn and saved by the shell after the
* tables print; an existing file of it under saveplots() without replace is refused before any
* table prints, r(602), as an existing file of a marginsplot figure is, and e() stays the
* previous run's. Treated groups 1, 2, 7 and 8 sit at lattice level 1 with zero dose before
* treatment, the other treated persons at levels 2 and 3, so the pre-treatment dose plot mixes
* an omitted level 1 with estimated levels 2 and 3, pooled and within each subgroup. O16a plants
* the pooled figure's file; O16b the subgroup-1 figure's (the by-subgroup call line) ----
foreach lg in O16a O16b {
  mkmulti
  qui replace clat = cond(inlist(i, 1, 2, 7, 8), 1, 2 + mod(pid, 2)) if ttre < .
  qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 1, 2, 7, 8)
  local o
  local stale o16_cfxame_cfxpre.gph
  local chk cfxame_cfxpre
  if "`lg'" == "O16b" {
    local o subgroups(sg) makecfxplotsbysg
    local stale o16_cfxame_cfxpre_sg1.gph
    local chk cfxame_cfxpre_sg1
  }
  local cmd y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) `o'
  local fs : dir . files "o16_*"
  foreach f of local fs {
    cap erase "`f'"
  }
  graph drop _all
  * precondition: the plot is mixed (level 1 missing, levels 2 and 3 estimated)
  local bad 0
  cap noi wooldid `cmd'
  if _rc != 0 local ++bad
  else {
    tempname X
    matrix `X' = e(`chk')
    if "`: rownames `X''" != "lattice_1 lattice_2 lattice_3" local ++bad
    else if `X'[1, 1] < . | `X'[2, 1] >= . | `X'[3, 1] >= . local ++bad
  }
  local cmd0 `"`e(cmdline)'"'
  graph drop _all
  qui twoway function y = x, name(o16stale, replace)
  qui graph save "`stale'"
  graph drop _all
  cap log close o16
  qui log using o16_live.txt, text replace name(o16)
  cap noi wooldid `cmd' saveplots(o16)
  local rc = _rc
  qui log close o16
  if `rc' != 602 local ++bad
  if strpos(fileread("o16_live.txt"), "Wooldid Estimation for Outcome") local ++bad
  if `"`e(cmdline)'"' != `"`cmd0'"' local ++bad
  cap confirm file o16_cfx.dta
  if _rc == 0 local ++bad
  if `bad' dis as error "`lg' FAIL: rc=`rc' (want 602) bad=`bad'"
  else dis as result "`lg' PASS"
  local fails = `fails' + (`bad' > 0)
  local fs : dir . files "o16_*"
  foreach f of local fs {
    cap erase "`f'"
  }
}

* posted matrix e(<m>): r(nr) rows, r(ne) rows with an estimate, r(rn) the row names (r(nr) 0
* when the matrix is not posted)
cap program drop matest
program define matest, rclass
  args m
  tempname X
  cap matrix `X' = e(`m')
  if _rc != 0 {
    return scalar nr = 0
    return scalar ne = 0
    exit
  }
  local ne 0
  forval r = 1/`=rowsof(`X')' {
    if `X'[`r', 1] < . local ++ne
  }
  return scalar nr = rowsof(`X')
  return scalar ne = `ne'
  return local rn "`: rownames `X''"
end

* erases the files <stem>_*
cap program drop rmstem
program define rmstem
  args stem
  local fs : dir . files "`stem'_*"
  foreach f of local fs {
    cap erase "`f'"
  }
end

* ---- O17: a multi-level dose plot with exactly one estimated level gets no dose figure, on
* every path. Treated groups 1, 2, 7 and 8 carry a zero dose before treatment, so their
* pre-treatment dose effect is omitted. Two levels: they sit at level 1, the other treated
* groups at level 2. Three levels: groups 1 and 7 at level 1, 2 and 8 at level 2, the rest at
* level 3. e(cfxame_cfxpre) keeps every row with one estimated (asserted, so a fixture drift
* cannot pass the leg without reaching the case); its ATT figure and the post-treatment figures
* stand; the plot-data file carries every row ----
cap program drop mko17
program define mko17
  args nl
  mkmulti
  if `nl' == 2 qui replace clat = cond(inlist(i, 1, 2, 7, 8), 1, 2) if ttre < .
  else qui replace clat = cond(inlist(i, 1, 7), 1, cond(inlist(i, 2, 8), 2, 3)) if ttre < .
  qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 1, 2, 7, 8)
end
foreach o in "" "cfxplotnose" "bootstrap(standard) reps(10) rseed(3)" "randinf(shuffle) reps(10) rseed(3)" {
  foreach nl in 2 3 {
    mko17 `nl'
    graph drop _all
    rmstem o17
    local cl = cond(strpos("`o'", "randinf"), "i", "pid")
    cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(`cl') makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o17) `o'
    local rc = _rc
    local bad 0
    if `rc' != 0 local ++bad
    else {
      local want lattice_1 lattice_2
      if `nl' == 3 local want `want' lattice_3
      matest cfxame_cfxpre
      if r(nr) != `nl' | r(ne) != 1 | "`r(rn)'" != "`want'" {
        dis as error "O17 precondition not met: `r(nr)' rows, `r(ne)' estimated, names `r(rn)'"
        local ++bad
      }
      if "`: rownames e(cfxatt_cfxpre)'" != "`want'" local ++bad
      qui graph dir, memory
      local gl `r(list)'
      if `: list posof "cfxame_cfxpre" in gl' local ++bad
      cap confirm file "o17_cfxame_cfxpre.gph"
      if _rc == 0 local ++bad
      foreach g in cfxatt_cfxpre cfxame_cfxpost cfxatt_cfxpost {
        if !`: list posof "`g'" in gl' local ++bad
        cap confirm file "o17_`g'.gph"
        if _rc != 0 local ++bad
      }
      cap confirm file "o17_cfx.dta"
      if _rc != 0 local ++bad
      else {
        preserve
        qui use "o17_cfx.dta", clear
        qui count if matname == "cfxame_cfxpre"
        if r(N) != `nl' local ++bad
        restore
      }
    }
    if `bad' dis as error "O17 [`o'] `nl' levels FAIL: rc=`rc' bad=`bad'"
    else dis as result "O17 [`o'] `nl' levels PASS"
    local fails = `fails' + (`bad' > 0)
  }
}
rmstem o17

* ---- O17g: by subgroup. Subgroup 1's treated groups 2 and 8 sit at level 1 with a zero dose
* before treatment and its other treated groups at level 2, so its pre-treatment dose plot has
* one estimated level of two; subgroup 2's treated persons sit at levels 1 and 2 with doses (a
* healthy plot), and so does the pooled plot. No subgroup-1 dose figure; the subgroup-2 and
* pooled dose figures and the subgroup-1 ATT figure stand ----
mkmulti
qui replace clat = cond(inlist(i, 2, 8), 1, cond(sg == 1, 2, 1 + mod(pid, 2))) if ttre < .
qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 2, 8)
graph drop _all
rmstem o17g
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) subgroups(sg) makecfxplotsbysg saveplots(o17g)
local rc = _rc
local bad 0
if `rc' != 0 local ++bad
else {
  matest cfxame_cfxpre_sg1
  if r(nr) != 2 | r(ne) != 1 {
    dis as error "O17g precondition not met: sg1 `r(nr)' rows, `r(ne)' estimated"
    local ++bad
  }
  foreach m in cfxame_cfxpre_sg2 cfxame_cfxpre {
    matest `m'
    if r(nr) != 2 | r(ne) != 2 {
      dis as error "O17g precondition not met: `m' `r(nr)' rows, `r(ne)' estimated"
      local ++bad
    }
  }
  qui graph dir, memory
  local gl `r(list)'
  if `: list posof "cfxame_cfxpre_sg1" in gl' local ++bad
  cap confirm file "o17g_cfxame_cfxpre_sg1.gph"
  if _rc == 0 local ++bad
  foreach g in cfxame_cfxpre_sg2 cfxame_cfxpre cfxatt_cfxpre_sg1 cfxatt_cfxpre_sg2 {
    if !`: list posof "`g'" in gl' local ++bad
    cap confirm file "o17g_`g'.gph"
    if _rc != 0 local ++bad
  }
}
if `bad' dis as error "O17g FAIL: rc=`rc' bad=`bad'"
else dis as result "O17g PASS"
local fails = `fails' + (`bad' > 0)
rmstem o17g

* ---- O17s: an existing file of a dose figure that is no longer drawn does not stop the run.
* Under saveplots() without replace, o17s_cfxame_cfxpre.gph for O17's two-level plot is left in
* place and untouched; the run's other figures and its plot-data file are written. Analytic
* (the worker's check) and bootstrap (the check before the replications) ----
foreach o in "" "bootstrap(standard) reps(10) rseed(3)" {
  mko17 2
  rmstem o17s
  graph drop _all
  qui twoway function y = x, name(o17stale, replace)
  qui graph save "o17s_cfxame_cfxpre.gph"
  graph drop _all
  qui checksum "o17s_cfxame_cfxpre.gph"
  local ck0 = r(checksum)
  cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o17s) `o'
  local rc = _rc
  local bad 0
  if `rc' != 0 local ++bad
  else {
    matest cfxame_cfxpre
    if r(nr) != 2 | r(ne) != 1 local ++bad
    cap checksum "o17s_cfxame_cfxpre.gph"
    if _rc != 0 local ++bad
    else if r(checksum) != `ck0' local ++bad
    foreach f in o17s_cfxatt_cfxpre.gph o17s_cfxame_cfxpost.gph o17s_cfx.dta {
      cap confirm file "`f'"
      if _rc != 0 local ++bad
    }
  }
  if `bad' dis as error "O17s [`o'] FAIL: rc=`rc' bad=`bad'"
  else dis as result "O17s [`o'] PASS"
  local fails = `fails' + (`bad' > 0)
}
rmstem o17s

* ---- O18: a mixed dose plot with estimated levels on both sides of an omitted one. Treated
* groups 1, 2, 7 and 8 carry a zero dose before treatment. Three levels: they sit at level 2,
* the other treated persons at levels 1 and 3, so both estimated levels are isolated. Four
* levels: they sit at level 3, the others at levels 1, 2 and 4 (a band over 1-2, level 4
* isolated). The omitted level is a structural zero (its ATT level is estimated) and is plotted
* at 0 with no interval. The figure's command breaks the band at the omitted level
* (cmissing(n)) and carries a capped-spike layer whose serset (the figure's first) holds exactly
* the isolated levels; under cfxplotnose, with no band, it is the connected line alone, unbroken
* through the 0. figmx reads the figure's current serset (b exactly 0 with no interval at the
* omitted level, no other plotted 0). On the
* bootstrap run the healthy post-treatment dose figure, drawn by the same program, keeps its
* command shape: no cmissing(), no rcap ----
cap program drop mko18
program define mko18
  args nl
  mkmulti
  if `nl' == 3 qui replace clat = cond(inlist(i, 1, 2, 7, 8), 2, 1 + 2*mod(pid, 2)) if ttre < .
  else qui replace clat = cond(inlist(i, 1, 2, 7, 8), 3, cond(mod(pid, 3) == 0, 1, cond(mod(pid, 3) == 1, 2, 4))) if ttre < .
  qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 1, 2, 7, 8)
end
foreach o in "" "cfxplotnose" "bootstrap(standard) reps(10) rseed(3)" {
  foreach nl in 3 4 {
    mko18 `nl'
    local om = `nl' - 1
    local iso = cond(`nl' == 3, "1 3", "4")
    graph drop _all
    rmstem o18
    cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o18) `o'
    local rc = _rc
    local bad 0
    if `rc' != 0 local ++bad
    else {
      tempname X
      matrix `X' = e(cfxame_cfxpre)
      matest cfxame_cfxpre
      if r(nr) != `nl' | r(ne) != `nl' - 1 {
        dis as error "O18 precondition not met: `r(nr)' rows, `r(ne)' estimated"
        local ++bad
      }
      else if `X'[`om', 1] < . {
        dis as error "O18 precondition not met: row `om' holds an estimate"
        local ++bad
      }
      else if "`o'" != "cfxplotnose" {
        forval r = 1/`nl' {
          if `r' != `om' & (`X'[`r', 5] >= . | `X'[`r', 6] >= .) {
            dis as error "O18 precondition not met: no interval at row `r'"
            local ++bad
          }
        }
      }
      qui graph describe "o18_cfxame_cfxpre.gph"
      local gc `"`r(command)'"'
      if "`o'" == "cfxplotnose" {
        if !strpos(`"`gc'"', "(connected b lattice, color(navy))") | strpos(`"`gc'"', "rcap") | strpos(`"`gc'"', "rarea") local ++bad
      }
      else {
        if !strpos(`"`gc'"', "(rarea ll ul lattice, color(navy%50) cmissing(n))") | !strpos(`"`gc'"', "(connected b lattice, color(navy) cmissing(n))") | !strpos(`"`gc'"', "(rcap ll ul lattice if ") local ++bad
        local lv
        preserve
        cap noi {
          serset clear
          graph use "o18_cfxame_cfxpre.gph", nodraw
          serset set 0
          serset use, clear
          qui levelsof lattice, local(lv)
        }
        if _rc != 0 local ++bad
        restore
        graph drop _all
        serset clear
        local lv `lv'
        if "`lv'" != "`iso'" {
          dis as error "O18 capped spikes at `lv' (want `iso')"
          local ++bad
        }
      }
      if strpos("`o'", "bootstrap") {
        qui graph describe "o18_cfxame_cfxpost.gph"
        local hc `"`r(command)'"'
        if strpos(`"`hc'"', "twoway (rarea ll ul lattice, color(navy%50)) (connected b lattice, color(navy)), ") != 1 | strpos(`"`hc'"', "cmissing") | strpos(`"`hc'"', "rcap") {
          dis as error "O18 healthy figure command changed: `hc'"
          local ++bad
        }
      }
      figmx "o18_cfxame_cfxpre.gph" `om'
      local bad = `bad' + r(bad)
    }
    if `bad' dis as error "O18 [`o'] `nl' levels FAIL: rc=`rc' bad=`bad'"
    else dis as result "O18 [`o'] `nl' levels PASS"
    local fails = `fails' + (`bad' > 0)
  }
}
rmstem o18

* the bootstrap cfx-cell caution in a log file: r(n) lines carrying its text, r(nx) of them in
* the exact form, r(cn) and r(cm) the N and M of the first exact one (missing when none)
cap program drop cautcnt
program define cautcnt, rclass
  args f
  local n 0
  local nx 0
  local cn .
  local cm .
  tempname fh
  file open `fh' using "`f'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', "plot cell(s) are based on fewer than the number of completed replicates") local ++n
    if regexm(`"`macval(line)'"', "^Caution: ([0-9]+) continuous-treatment plot cell\(s\) are based on fewer than the number of completed replicates \(as few as ([0-9]+)\)\.$") {
      local ++nx
      if `nx' == 1 {
        local cn = regexs(1)
        local cm = regexs(2)
      }
    }
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
  return scalar nx = `nx'
  return scalar cn = `cn'
  return scalar cm = `cm'
end

* one O19 bootstrap run on O14's design with bootsave(): the caution printed once, its N and M
* equal to the count from the resamples' cluster weights, M below the completed replications
cap program drop o19run
program define o19run, rclass
  args lg extra
  mkmulti
  qui replace clat = cond(inlist(i, 1, 7, 13), 1, 2)
  cap log close o19
  qui log using "`lg'_live.txt", text replace name(o19)
  cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(30) rseed(5) makecfxplots cfxlattice(clat) cfxplottypes(post) bootsave(`lg'bs, replace) `extra'
  local rc = _rc
  qui log close o19
  if `rc' != 0 {
    dis as error "`lg': rc=`rc'"
    cap erase "`lg'bs.dta"
    cap erase "`lg'_live.txt"
    return scalar bad = 1
    return scalar cn = .
    return scalar cm = .
    exit
  }
  local bad 0
  local done = e(boot_completed)
  cautcnt "`lg'_live.txt"
  local n = r(n)
  local nx = r(nx)
  local cn = r(cn)
  local cm = r(cm)
  preserve
  qui use "`lg'bs", clear
  qui count if _rep > 0 & main_att < .
  local dn = r(N)
  qui count if _rep > 0 & main_att < . & w_1 + w_7 > 0
  local n1 = r(N)
  qui count if _rep > 0 & main_att < . & w_2 + w_3 + w_4 + w_5 + w_6 + w_8 + w_9 + w_10 + w_11 + w_12 > 0
  local n2 = r(N)
  restore
  * two cells (ATT and dose) per lattice level
  local on = 2*(`n1' < `dn') + 2*(`n2' < `dn')
  local om = min(cond(`n1' < `dn', `n1', .), cond(`n2' < `dn', `n2', .))
  dis as text "`lg': caution lines `n' (exact form `nx'), N `cn' M `cm'; from the resamples N `on' M `om'; completed `done' (bootsave `dn')"
  if `dn' != `done' local ++bad
  if `n' != 1 | `nx' != 1 local ++bad
  if `on' == 0 local ++bad
  if `cn' != `on' | `cm' != `om' | !(`cm' < `done') local ++bad
  cap erase "`lg'bs.dta"
  cap erase "`lg'_live.txt"
  return scalar bad = `bad'
  return scalar cn = `cn'
  return scalar cm = `cm'
end

* ---- O19: under bootstrap(), cfx plot cells resting on fewer draws than the completed
* replications are reported in one caution, as under randinf(). O14's design (groups 1, 7 and
* 13 at level 1, the rest at level 2; 1 and 7 the treated groups at level 1): a resample that
* draws neither group 1 nor group 7 realizes no level 1 in the post-treatment plot, so both
* lattice_1 cells (ATT and dose) miss that draw. N and M are checked against the count from
* bootsave()'s cluster weights: per completed replication, level 1 is realized when w_1 + w_7 > 0
* and level 2 when a treated level-2 group is drawn. O19a adds a healthy run (every group holds
* every level, so every cell has every draw) that prints no such caution. O19c reruns O19a's
* run under bootcitype(bca), whose three rewired families still give one caution with the same
* N and M, and adds an iteffects run (binary treatment: iteffects is not available with
* contreat()) whose cells miss draws (a resample without group 1) and prints no such caution ----
o19run o19a ""
local bad = r(bad)
local acn = r(cn)
local acm = r(cm)
mkmulti
cap log close o19
qui log using "o19b_live.txt", text replace name(o19)
cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(10) rseed(5) makecfxplots cfxlattice(clat) cfxplottypes(post)
local rc = _rc
qui log close o19
cautcnt "o19b_live.txt"
dis as text "O19a healthy run: rc=`rc', caution lines `r(n)'"
if `rc' != 0 | r(n) != 0 local ++bad
cap erase "o19b_live.txt"
if `bad' dis as error "O19a FAIL: bad=`bad'"
else dis as result "O19a PASS"
local fails = `fails' + (`bad' > 0)

o19run o19c "bootcitype(bca)"
local bad = r(bad)
if r(cn) != `acn' | r(cm) != `acm' local ++bad
mkmulti
qui replace clat = cond(inlist(i, 1, 7, 13), 1, 2)
cap log close o19
qui log using "o19d_live.txt", text replace name(o19)
cap noi wooldid y i t ttre, cluster(i) esprelength(2) espostlength(2) bootstrap(standard) reps(30) rseed(5) iteffects bootsave(o19dbs, replace)
local rc = _rc
qui log close o19
cautcnt "o19d_live.txt"
local nd = r(n)
local reach 0
if `rc' == 0 {
  preserve
  qui use o19dbs, clear
  qui count if _rep > 0 & main_att < . & w_1 == 0
  local reach = (r(N) > 0)
  restore
}
dis as text "O19c iteffects run: rc=`rc', caution lines `nd', a resample without group 1: `reach'"
if `rc' != 0 | `nd' != 0 | !`reach' local ++bad
cap erase "o19dbs.dta"
cap erase "o19d_live.txt"
if `bad' dis as error "O19c FAIL: bad=`bad'"
else dis as result "O19c PASS"
local fails = `fails' + (`bad' > 0)

* ---- O20: under randinf(), a results row whose estimate is a structural zero (exactly 0 with
* no analytic standard error) keeps its 0 and gets no randomization p, interval or
* rerandomized t, as under bootstrap(). Twelve groups of four persons, every treated person at
* a zero dose before onset, so only the pre-treatment dose slopes are dropped: pretreatment:ame
* and ES_ame pre2/pre1 are 0 with no se (asserted). Their kernel columns are not live, their
* e(ri_p), e(p) and e(ri_ci) are blank, and their draw count is the completed replications
* (the replications still estimate them: which replications complete does not move). Every
* other row keeps its p. Plain, riside(left), riabs, a typed fastnose (no se anywhere, so
* the rule is the exact 0) and fastnose by subgroup (the subgroup tables' pre-treatment ame
* rows too). Sub-checks in the plain leg: under ritstat the zero rows are blank
* (as on any build: no se, no t-ratio), and the same data without the zero dose has a p on
* every row ----
cap program drop mkr1
program define mkr1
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
  if `z' qui replace intensity = 0 if t < ttre & ttre < .
end
* the results tables of a randinf() run (main, then each subgroup's, in the order of e(b)): the
* rows whose estimate is exactly 0 with no se must be the ones named in zr (tab:eq:name, tab
* main or sg<value>); their p and interval are blank (and their statistic under ritstat, ts 1),
* their kernel column is not live and (outside ritstat) counts e(ri_completed) draws, their
* e(ri_p), e(p) and e(ri_ci) are blank; with oth 1 every other row has a p. r(bad)
cap program drop o20chk
program define o20chk, rclass
  args zr ts oth
  local bad 0
  tempname W K P Q C
  matrix `K' = e(ri_kernel)
  matrix `P' = e(ri_p)
  matrix `Q' = e(p)
  matrix `C' = e(ri_ci)
  local tabs main
  foreach s in `e(wdid_sglist)' {
    cap confirm matrix e(wdidsgresults_`s')
    if _rc == 0 local tabs `tabs' sg`s'
  }
  local k 0
  local zf
  local pl
  foreach tb of local tabs {
    if "`tb'" == "main" matrix `W' = e(wdidmainresults)
    else matrix `W' = e(wdidsgresults_`=substr("`tb'", 3, .)')
    local rn : rowfullnames `W'
    local r 0
    foreach n of local rn {
      local ++r
      local ++k
      if `W'[`r', 1] == 0 & `W'[`r', 2] >= . {
        local zf `zf' `tb':`n'
        if `W'[`r', 4] < . | `W'[`r', 5] < . | `W'[`r', 6] < . local ++bad
        if `ts' & `W'[`r', 3] < . local ++bad
        if `K'[13, `k'] != 0 | `P'[1, `k'] < . | `Q'[1, `k'] < . | `C'[1, `k'] < . | `C'[2, `k'] < . local ++bad
        if !`ts' & `K'[1, `k'] != e(ri_completed) local ++bad
      }
      else {
        if `oth' & `W'[`r', 4] >= . local ++bad
        local pl `pl' `tb':`n'=`=strofreal(`W'[`r', 4], "%9.6f")'
      }
    }
  }
  if `k' != colsof(`K') local ++bad
  if "`zf'" != "`zr'" {
    dis as error "O20 precondition not met: exact zeros without se at `zf' (want `zr')"
    local ++bad
  }
  dis as text "  completed `=e(ri_completed)' failed `=e(ri_failed)'; other rows' p: `pl'"
  return scalar bad = `bad'
end
local r1 y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) randinf(shuffle) reps(30) rseed(5)
local zr main:pretreatment:ame main:ES_ame:pre2 main:ES_ame:pre1
foreach o in "" "riside(left)" "riabs" "fastnose" "fastnose subgroups(sg)" {
  local bad 0
  mkr1 1
  cap noi wooldid `r1' `o'
  if _rc != 0 local ++bad
  else {
    * by subgroup without standard errors, margins does not mark the subgroups' pre-treatment
    * ame omitted, so their tables keep the row, as a structural zero too
    o20chk "`zr'`=cond(strpos("`o'", "subgroups"), " sg1:pretreatment:ame sg2:pretreatment:ame", "")'" 0 1
    local bad = `bad' + r(bad)
  }
  if "`o'" == "" {
    mkr1 1
    cap noi wooldid `r1' ritstat
    if _rc != 0 local ++bad
    else {
      o20chk "`zr'" 1 0
      local bad = `bad' + r(bad)
    }
    mkr1 0
    cap noi wooldid `r1'
    if _rc != 0 local ++bad
    else {
      o20chk "" 0 1
      local bad = `bad' + r(bad)
    }
  }
  if `bad' dis as error "O20 [`o'] FAIL: bad=`bad'"
  else dis as result "O20 [`o'] PASS"
  local fails = `fails' + (`bad' > 0)
}

* pattern of a posted cfx matrix, one letter per row: E an estimate with both bounds, e an
* estimate without both bounds, o no estimate. r(pat)
cap program drop o21pat
program define o21pat, rclass
  args m
  tempname X
  local pat
  cap matrix `X' = e(`m')
  if _rc == 0 {
    forval r = 1/`=rowsof(`X')' {
      if `X'[`r', 1] >= . local pat `pat'o
      else if colsof(`X') >= 6 & `X'[`r', 5] < . & `X'[`r', 6] < . local pat `pat'E
      else local pat `pat'e
    }
  }
  return local pat "`pat'"
end
* a saved figure drawn broken: its command carries the band and the line with cmissing(n) and
* a capped-spike layer whose serset (the figure's first) holds exactly the levels in iso; the
* current serset holds b at every one of the nr levels. r(bad)
cap program drop o21brk
program define o21brk, rclass
  args gph iso nr
  local bad 0
  qui graph describe "`gph'"
  local gc `"`r(command)'"'
  if !strpos(`"`gc'"', "(rarea ll ul lattice, color(navy%50) cmissing(n))") | !strpos(`"`gc'"', "(connected b lattice, color(navy) cmissing(n))") | !strpos(`"`gc'"', "(rcap ll ul lattice if ") {
    dis as error `"  `gph': command `macval(gc)'"'
    local ++bad
  }
  local lv
  local nb 0
  preserve
  cap noi {
    serset clear
    graph use "`gph'", nodraw
    serset use, clear
    qui count if b < .
    local nb = r(N)
    serset set 0
    serset use, clear
    qui levelsof lattice, local(lv)
  }
  if _rc != 0 local ++bad
  restore
  graph drop _all
  serset clear
  local lv `lv'
  if "`lv'" != "`iso'" | `nb' != `nr' {
    dis as error "  `gph': capped spikes at `lv' (want `iso'), `nb' estimates drawn (want `nr')"
    local ++bad
  }
  return scalar bad = `bad'
end
* a saved figure with the plain command (band and line, no cmissing(), no capped spike). r(bad)
cap program drop o21pln
program define o21pln, rclass
  args gph
  qui graph describe "`gph'"
  local gc `"`r(command)'"'
  local bad = (strpos(`"`gc'"', "twoway (rarea ll ul lattice, color(navy%50)) (connected b lattice, color(navy)), ") != 1 | strpos(`"`gc'"', "cmissing") | strpos(`"`gc'"', "rcap"))
  if `bad' dis as error `"  `gph': command `macval(gc)'"'
  return scalar bad = `bad'
end
* estimate without an interval: level 3 omitted before onset (groups 1 2 7 8 at zero dose then),
* level 2 held by treated group 3 alone, levels 1 and 4 by the other treated persons
cap program drop mkni
program define mkni
  mkmulti
  qui replace clat = cond(inlist(i, 1, 2, 7, 8), 3, cond(i == 3, 2, cond(mod(pid, 2) == 0, 1, 4))) if ttre < .
  qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 1, 2, 7, 8)
end

* ---- O21: a figure with every level estimated and an interval at some levels but not at
* others (a bootstrap cell with fewer than two draws) is drawn as a mixed dose figure is: band and
* line with cmissing(n), and a capped spike at each level whose interval has no neighbouring
* interval. n6 (bootstrap, three resamples): the pre-treatment ATT plot has no interval at level 2.
* The pattern is asserted. A figure of the same run with an interval at every level keeps the
* plain command. Under randinf() with sampled draws an interval needs k = floor(.025(n + 1)) >= 1,
* i.e. at least 39 completed draws at level 95: h04 (by subgroup) and b05 (O18's three-level
* design), at reps(10), carry no interval at any level of their dose and ATT plots (pattern all
* estimates without an interval), and those figures are the plain line with no band or spike ----
local v5 y i t ttre, contreat(intensity) contreatcontrols(basic) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cluster(i)
foreach lg in h04 b05 n6 {
  if "`lg'" == "h04" {
    mkmulti
    local o cfxplottypes(pre post) subgroups(sg) makecfxplotsbysg randinf(shuffle) reps(10) rseed(3)
    local brk cfxame_cfxpost_sg2
    local pln cfxame_cfxpost_sg1
  }
  if "`lg'" == "b05" {
    mko18 3
    local o cfxplottypes(pre post) randinf(shuffle) reps(10) rseed(3)
    local brk cfxame_cfxpost
    local pln cfxatt_cfxpost
  }
  if "`lg'" == "n6" {
    mkni
    local o cfxplottypes(pre) bootstrap(standard) reps(3) rseed(6)
    local brk cfxatt_cfxpre
    local bpat EeEE
    local iso 1
    local pln
  }
  graph drop _all
  rmstem o21
  cap noi wooldid `v5' `o' saveplots(o21)
  local rc = _rc
  local bad 0
  if `rc' != 0 local ++bad
  else if "`lg'" == "n6" {
    o21pat `brk'
    if "`r(pat)'" != "`bpat'" {
      dis as error "O21 precondition not met: `brk' pattern `r(pat)' (want `bpat')"
      local ++bad
    }
    else {
      o21brk "o21_`brk'.gph" "`iso'" `=strlen("`bpat'")'
      local bad = `bad' + r(bad)
    }
  }
  else {
    foreach m in `brk' `pln' {
      o21pat `m'
      if !regexm("`r(pat)'", "^e+$") {
        dis as error "O21 [`lg'] `m' pattern `r(pat)' (want an estimate without an interval at every level: k = 0 at reps(10))"
        local ++bad
      }
      cap qui graph describe "o21_`m'.gph"
      if _rc != 0 {
        dis as error "O21 [`lg'] no saved figure o21_`m'.gph"
        local ++bad
      }
      else {
        local gc `"`r(command)'"'
        if !strpos(`"`gc'"', "(connected b lattice, color(navy))") | strpos(`"`gc'"', "rarea") | strpos(`"`gc'"', "rcap") {
          dis as error `"O21 [`lg'] o21_`m'.gph is not the plain line: `macval(gc)'"'
          local ++bad
        }
      }
    }
  }
  if `bad' dis as error "O21 [`lg'] FAIL: rc=`rc' bad=`bad'"
  else dis as result "O21 [`lg'] PASS"
  local fails = `fails' + (`bad' > 0)
}
rmstem o21

* plants a graph under each name given and under o22keep, after dropping every graph
cap program drop o22plant
program define o22plant
  graph drop _all
  foreach g in `0' o22keep {
    qui twoway function y = x, name(`g', replace)
  }
end
* r(bad): a name in gone still in memory; a name in kept missing, or still the planted graph;
* o22keep missing
cap program drop o22chk
program define o22chk, rclass
  args gone kept
  local bad 0
  qui graph dir, memory
  local gl `r(list)'
  foreach g of local gone {
    if `: list posof "`g'" in gl' {
      dis as error "  `g' is still in memory"
      local ++bad
    }
  }
  foreach g of local kept {
    if !`: list posof "`g'" in gl' {
      dis as error "  `g' is not in memory"
      local ++bad
    }
    else {
      qui graph describe `g'
      if strpos(`"`r(command)'"', "function y = x") {
        dis as error "  `g' is the planted graph"
        local ++bad
      }
    }
  }
  if !`: list posof "o22keep" in gl' local ++bad
  return scalar bad = `bad'
end

* ---- O22: a plot that gets no figure leaves no graph of its name in memory: a graph planted
* under that name before the run (as an earlier run's figure would be) is gone after it, and a
* graph of another name (o22keep) stays. One lattice level, both figures (O1's design: analytic,
* bootstrap, randinf); a dose plot with one estimated level of two (O17's design: analytic with
* saveplots(), so the shell's mixed and plot-data calls both run, and bootstrap): its ATT figure
* and the post-treatment figures, planted too, are this run's; by subgroup (O17g's design: the
* subgroup-1 dose figure; O11's: both subgroup-1 figures), analytic and bootstrap. Sub-check
* in the analytic one-estimated leg: on O13's mixed design all four planted names hold this
* run's figures (marginsplot's three and the mixed one drawn from its matrix) ----
local pall cfxame_cfxpre cfxatt_cfxpre cfxame_cfxpost cfxatt_cfxpost
foreach lg in a b c d e f g {
  local bad 0
  local pre
  if inlist("`lg'", "a", "b", "c") {
    mkone
    local o = cond("`lg'" == "b", "bootstrap(standard) reps(10) rseed(7)", cond("`lg'" == "c", "randinf(shuffle) reps(10) rseed(7)", ""))
    o22plant cfxame_cfxpost cfxatt_cfxpost
    cap noi wooldid `v' cfxlattice(clat) `o'
    if _rc != 0 local ++bad
    else {
      if rowsof(e(cfxame_cfxpost)) != 1 | rowsof(e(cfxatt_cfxpost)) != 1 local pre "one level"
      o22chk "cfxame_cfxpost cfxatt_cfxpost" ""
      local bad = `bad' + r(bad)
    }
  }
  if inlist("`lg'", "d", "e") {
    mko17 2
    local o = cond("`lg'" == "e", "bootstrap(standard) reps(10) rseed(3)", "")
    o22plant `pall'
    rmstem o22
    cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o22) `o'
    if _rc != 0 local ++bad
    else {
      matest cfxame_cfxpre
      if r(nr) != 2 | r(ne) != 1 local pre "one estimated of two"
      o22chk "cfxame_cfxpre" "cfxatt_cfxpre cfxame_cfxpost cfxatt_cfxpost"
      local bad = `bad' + r(bad)
    }
    rmstem o22
    if "`lg'" == "d" {
      mkmulti
      qui replace clat = cond(sg == 1, 1, 2 + mod(pid, 2)) if ttre < .
      qui replace intensity = 0 if t < ttre & ttre < . & sg == 1
      o22plant `pall'
      cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) saveplots(o22)
      if _rc != 0 local ++bad
      else {
        matest cfxame_cfxpre
        if r(nr) != 3 | r(ne) != 2 local pre "`pre' mixed"
        o22chk "" "`pall'"
        local bad = `bad' + r(bad)
      }
      rmstem o22
    }
  }
  if inlist("`lg'", "f", "g") {
    mkmulti
    qui replace clat = cond(inlist(i, 2, 8), 1, cond(sg == 1, 2, 1 + mod(pid, 2))) if ttre < .
    qui replace intensity = 0 if t < ttre & ttre < . & inlist(i, 2, 8)
    local o = cond("`lg'" == "g", "bootstrap(standard) reps(10) rseed(3)", "")
    o22plant cfxame_cfxpre_sg1 cfxame_cfxpre_sg2
    cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) esprelength(2) espostlength(2) cfxplottypes(pre post) subgroups(sg) makecfxplotsbysg `o'
    if _rc != 0 local ++bad
    else {
      matest cfxame_cfxpre_sg1
      if r(nr) != 2 | r(ne) != 1 local pre "sg1 one estimated of two"
      o22chk "cfxame_cfxpre_sg1" "cfxame_cfxpre_sg2"
      local bad = `bad' + r(bad)
    }
    if "`lg'" == "f" {
      mkonegrp
      qui gen sg = 1 + mod(i, 2)
      qui replace clat = cond(sg == 1, 3, 1 + mod(pid, 3)) if ttre < .
      o22plant cfxame_cfxpost_sg1 cfxatt_cfxpost_sg1 cfxame_cfxpost_sg2
      cap noi wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(pid) makecfxplots cfxlattice(clat) subgroups(sg) makecfxplotsbysg
      if _rc != 0 local ++bad
      else {
        if rowsof(e(cfxame_cfxpost_sg1)) != 1 local pre "`pre' sg1 one level"
        o22chk "cfxame_cfxpost_sg1 cfxatt_cfxpost_sg1" "cfxame_cfxpost_sg2"
        local bad = `bad' + r(bad)
      }
    }
  }
  if "`pre'" != "" {
    dis as error "O22`lg' precondition not met: `pre'"
    local ++bad
  }
  if `bad' dis as error "O22`lg' FAIL: bad=`bad'"
  else dis as result "O22`lg' PASS"
  local fails = `fails' + (`bad' > 0)
}
graph drop _all

* ---- O20g: the randinf() structural-zero rule covers dose (ame) rows only. On an integer design
* whose att estimates come out exactly 0 (the never-treated pairs carry zero-sum patterns) and
* with no standard errors (fastnose), main:att is a genuine estimate of 0 and keeps its
* randomization p and interval (reps(80): a sampled interval needs 39 completed draws) ----
cap program drop mkdy0
program define mkdy0
  clear
  qui set obs 16
  qui gen i = _n
  qui gen double ttre = cond(i <= 4, 5, .)
  qui expand 8
  qui bysort i: gen t = _n
  qui gen m = floor((i - 5)/2) + 1 if i > 4
  qui gen sgn = cond(mod(i, 2) == 1, 1, -1)
  qui gen double e = 0
  qui replace e = (t == 1) - (t == 2) if m == 1
  qui replace e = (t == 3) - (t == 4) if m == 2
  qui replace e = (t == 5) - (t == 6) if m == 3
  qui replace e = (t == 7) - (t == 8) if m == 4
  qui replace e = (t <= 2) - (t == 3 | t == 4) + 2*(t == 5) - 2*(t == 8) if m == 5
  qui replace e = (t == 5 | t == 6) - (t == 7 | t == 8) + (t == 1) - (t == 3) if m == 6
  qui replace e = sgn*e if i > 4
  qui gen double y = 3*i + 2*t + e
  drop m sgn e
  sort i t
end
mkdy0
cap noi wooldid y i t ttre, esprelength(2) cluster(i) randinf(shuffle) reps(80) rseed(5) fastnose
local rc = _rc
local bad 0
if `rc' != 0 local ++bad
else {
  tempname W
  matrix `W' = e(wdidmainresults)
  local ra = rownumb(`W', "main:att")
  * precondition: an estimate of exactly 0 with no standard error
  if `ra' >= . local ++bad
  else {
    if `W'[`ra', 1] != 0 | `W'[`ra', 2] < . local ++bad
    if `W'[`ra', 4] >= . | `W'[`ra', 5] >= . | `W'[`ra', 6] >= . local ++bad
  }
}
if `bad' dis as error "O20g FAIL: rc=`rc' bad=`bad'"
else dis as result "O20g PASS"
local fails = `fails' + (`bad' > 0)

* mkr2 kind: O20's design (mkr1 0) with a structural-zero dose row in subgroup 1 only. pre:
* subgroup 1's treated persons at a zero dose before onset (its pre-treatment ame); post: at a
* zero dose from onset on (its ame); pre3: pre with three subgroups by group (1 + mod(i, 3))
cap program drop mkr2
program define mkr2
  args kind
  mkr1 0
  if "`kind'" == "pre3" qui replace sg = 1 + mod(i, 3)
  if "`kind'" == "post" qui replace intensity = 0 if t >= ttre & ttre < . & sg == 1
  else qui replace intensity = 0 if t < ttre & ttre < . & sg == 1
end
* the subgroup contrasts and equality tests of a run with a structural-zero dose level. eq: the
* e(pwsgs) row equation of the affected item (ame or pre_ame); blank: the contrast rows of that
* item that pair subgroup 1 (row names, e.g. 2vs1.sg); cols: the columns they must have blank
* (4/6 or 2/6), every other column of theirs nonmissing where the observed run had it; every
* other contrast row keeps its p (column 4). Precondition: subgroup 1's level row is 0 with no
* standard error, or absent (withheld, pre-treatment). test: the equality test of the item (it
* must be absent or missing), every other posted equality test nonmissing. r(bad)
cap program drop o23chk
program define o23chk, rclass
  args eq blank c0 c1 test
  local bad 0
  tempname P S
  matrix `P' = e(pwsgs)
  local lv = cond(substr("`eq'", 1, 4) == "pre_", "pretreatment:ame", "main:ame")
  matrix `S' = e(wdidsgresults_1)
  local r1 = rownumb(`S', "`lv'")
  if `r1' < . {
    if `S'[`r1', 1] != 0 | `S'[`r1', 2] < . {
      dis as error "  precondition not met: subgroup 1's `lv' row is not a structural zero"
      local ++bad
    }
  }
  else if "`e(wdid_sgnopre)'" != "1" {
    dis as error "  precondition not met: subgroup 1's `lv' row is neither present nor withheld"
    local ++bad
  }
  local rn : rowfullnames `P'
  local r 0
  local nb 0
  foreach n of local rn {
    local ++r
    gettoken req rnm : n, parse(":")
    local rnm = subinstr("`rnm'", ":", "", 1)
    if "`req'" == "`eq'" & `: list posof "`rnm'" in blank' {
      local ++nb
      if `P'[`r', 1] >= . local ++bad
      forval c = `c0'/`c1' {
        if `P'[`r', `c'] < . {
          dis as error "  `n' column `c' is not blank"
          local ++bad
        }
      }
    }
    else if `P'[`r', 4] >= . {
      dis as error "  `n' has no p"
      local ++bad
    }
  }
  if `nb' != wordcount("`blank'") {
    dis as error "  found `nb' of the contrast rows `blank'"
    local ++bad
  }
  if e(`test') < . {
    dis as error "  `test' is still reported: " e(`test')
    local ++bad
  }
  foreach it in att pre_att ame pre_ame {
    if "joint_`it'_allsgssame" == "`test'" continue
    if e(joint_`it'_allsgssame) >= . {
      dis as error "  joint_`it'_allsgssame is not reported"
      local ++bad
    }
  }
  return scalar bad = `bad'
end
* a line of a log file: r(n) lines containing the text
cap program drop logcnt
program define logcnt, rclass
  args f txt
  local n 0
  tempname fh
  file open `fh' using "`f'", read text
  file read `fh' line
  while r(eof) == 0 {
    if strpos(`"`macval(line)'"', `"`txt'"') local ++n
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
end
* sgleftchk <file>: r(bad) is 0 when the closed text log holds the subgroup refusal
* "Error: subgroup sg == 1 has no treated post-treatment cells left after the estimability
* checks." exactly once, as a whole line, followed by nothing but the next echoed command
cap program drop sgleftchk
program define sgleftchk, rclass
  args f
  local msg "Error: subgroup sg == 1 has no treated post-treatment cells left after the estimability checks."
  local n 0
  local after 0
  local bad 0
  tempname fh
  file open `fh' using "`f'", read text
  file read `fh' line
  while r(eof) == 0 {
    local t = strtrim(`"`macval(line)'"')
    if `after' & `"`macval(t)'"' != "" {
      if substr(`"`macval(t)'"', 1, 2) != ". " local ++bad
      local after 0
    }
    if `"`macval(t)'"' == "`msg'" {
      local ++n
      local after 1
    }
    file read `fh' line
  }
  file close `fh'
  return scalar bad = `bad' + (`n' != 1)
end

* ---- O23: under randinf(), a subgroup contrast or across-subgroup equality test that involves a
* structural-zero dose level (exactly 0, no standard error, reported with no randomization
* inference) gets none either: the contrast keeps its estimate and has no randomization p or
* interval, the equality test is left out, nothing prints, and every other contrast and test
* keeps its inference. fastnose, so the zero row stays in subgroup 1's table: a pre-treatment
* zero (two subgroups), a post-treatment zero, a pre-treatment zero with three subgroups (the
* contrasts 2vs1 and 3vs1 blank, 3vs2 kept). The post-treatment design no longer reaches a
* structural-zero row: the estimability checks drop subgroup 1's all-zero post-onset cells,
* which leaves that subgroup with no treated post-treatment cell, and the run is refused
* r(459) with the subgroup refusal and nothing after it (sgleftchk) ----
local r2 y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) subgroups(sg) randinf(shuffle) reps(30) rseed(5) fastnose
foreach k in pre post pre3 {
  mkr2 `k'
  cap log close o23
  qui log using "o23_live.txt", text replace name(o23)
  cap noi wooldid `r2'
  local rc = _rc
  qui log close o23
  local bad 0
  if "`k'" == "post" {
    if `rc' != 459 local ++bad
    sgleftchk "o23_live.txt"
    local bad = `bad' + r(bad)
  }
  else if `rc' != 0 local ++bad
  else {
    if "`k'" == "pre" o23chk pre_ame "2vs1.sg" 4 6 joint_pre_ame_allsgssame
    if "`k'" == "post" o23chk ame "2vs1.sg" 4 6 joint_ame_allsgssame
    if "`k'" == "pre3" o23chk pre_ame "2vs1bn.sg 3vs1.sg" 4 6 joint_pre_ame_allsgssame
    local bad = `bad' + r(bad)
    logcnt "o23_live.txt" "could not be reported"
    if r(n) > 0 local ++bad
  }
  cap erase "o23_live.txt"
  if `bad' dis as error "O23 [`k'] FAIL: rc=`rc' bad=`bad'"
  else dis as result "O23 [`k'] PASS"
  local fails = `fails' + (`bad' > 0)
}

* ---- O24: the same rule on the analytic and bootstrap paths, where a contrast with a
* structural-zero dose level, or with a pre-treatment row its subgroup table withheld, was
* reported with the other subgroup's own standard error and p. Its columns 2-6 are blank (the
* estimate stays), the equality test of the item is posted missing and not printed, and nothing
* prints. a analytic, pre-treatment zero with standard errors (margins marks it omitted, so
* subgroup 1's row is withheld); b analytic, post-treatment zero (the row stays, 0 with no
* standard error); c bootstrap(), post-treatment zero: every family's contrast row blank, the
* test without its draws in e(boot_sgW), and recorded as withheld (e(boot_sgjt_absent)) for the
* reason structuralzero alone (e(boot_sgjt_reason)); d bootstrap() without cluster(),
* pre-treatment row withheld: the test is left out without the "could not be reported" caution,
* and recorded the same way. (Under randinf() with subgroups() the cluster is i, so every
* dose standard error is already blank, se_ana included.) b and c, the post-treatment design,
* no longer reach a structural-zero row: as in O23 [post], subgroup 1 is left with no treated
* post-treatment cell and the run is refused r(459) with the subgroup refusal alone ----
local r3 y i t ttre, contreat(intensity) contreatcontrols(basic) esprelength(2) subgroups(sg)
foreach k in a b c d {
  if "`k'" == "a" {
    mkr2 pre
    local o
  }
  if "`k'" == "b" {
    mkr2 post
    local o
  }
  if "`k'" == "c" {
    mkr2 post
    local o cluster(i) bootstrap(standard) reps(30) rseed(5)
  }
  if "`k'" == "d" {
    mkr2 pre
    local o bootstrap(standard) reps(30) rseed(5)
  }
  cap log close o24
  qui log using "o24_live.txt", text replace name(o24)
  cap noi wooldid `r3' `o'
  local rc = _rc
  qui log close o24
  local bad 0
  if inlist("`k'", "b", "c") {
    if `rc' != 459 local ++bad
    sgleftchk "o24_live.txt"
    local bad = `bad' + r(bad)
  }
  else if `rc' != 0 local ++bad
  else {
    local eq = cond(inlist("`k'", "b", "c"), "ame", "pre_ame")
    o23chk `eq' "2vs1.sg" 2 6 joint_`eq'_allsgssame
    local bad = `bad' + r(bad)
    logcnt "o24_live.txt" "could not be reported"
    if r(n) > 0 local ++bad
    logcnt "o24_live.txt" "degenerate covariance"
    if r(n) > 0 local ++bad
    if inlist("`k'", "a", "d") & "`e(wdid_sgnopre)'" != "1" {
      dis as error "  precondition not met: subgroup 1's pre-treatment row is not withheld"
      local ++bad
    }
    if inlist("`k'", "c", "d") {
      tempname F
      matrix `F' = e(pwsgs)
      local pr = rownumb(`F', "`eq':2vs1.sg")
      foreach f in wald pctl bc {
        matrix `F' = e(boot_`f'_pwsgs)
        forval c = 2/6 {
          if `F'[`pr', `c'] < . local ++bad
        }
      }
      cap confirm matrix e(boot_sgW)
      if _rc == 0 {
        matrix `F' = e(boot_sgW)
        if colnumb(`F', "joint_`eq'_allsgssame") < . local ++bad
      }
      if "`e(boot_sgjt_absent)'" != "1" | "`e(boot_sgjt_reason)'" != "structuralzero" {
        dis as error "  boot_sgjt_absent [`e(boot_sgjt_absent)'] boot_sgjt_reason [`e(boot_sgjt_reason)']"
        local ++bad
      }
    }
  }
  cap erase "o24_live.txt"
  if `bad' dis as error "O24`k' FAIL: rc=`rc' bad=`bad'"
  else dis as result "O24`k' PASS"
  local fails = `fails' + (`bad' > 0)
}

* posts a small b/V and one cfx plot matrix e(nm) with the macros wooldid_cfxplots reads: rows
* lattice_1..n given as b;ll;ul triples separated by |, a missing b an omitted level; ncol 6
* (b se t pvalue ll ul) or 1 (b only, as under cfxplotnose)
cap program drop o25post
program define o25post, eclass
  args nm rows ncol
  tempname b V M
  matrix `b' = (1)
  matrix colnames `b' = x
  matrix `V' = (1)
  matrix colnames `V' = x
  matrix rownames `V' = x
  ereturn post `b' `V'
  ereturn local wdid_replayv "3"
  ereturn local wdid_cfxmats `nm'
  ereturn local wdid_cfxttl1 "O25 `nm'"
  ereturn local wdid_cfxytx1 "Effect"
  local n 0
  local rn
  while `"`rows'"' != "" {
    gettoken r rows : rows, parse("|")
    if "`r'" == "|" continue
    local ++n
    local rn `rn' lattice_`n'
    tokenize "`r'", parse(";")
    local rb`n' `1'
    local rl`n' `3'
    local ru`n' `5'
  }
  matrix `M' = J(`n', `ncol', .)
  forval k = 1/`n' {
    matrix `M'[`k', 1] = `rb`k''
    if `ncol' >= 6 {
      matrix `M'[`k', 2] = cond(`rl`k'' < ., 0.1, .)
      matrix `M'[`k', 5] = `rl`k''
      matrix `M'[`k', 6] = `ru`k''
    }
  }
  matrix rownames `M' = `rn'
  if `ncol' >= 6 matrix colnames `M' = b se t pvalue ll ul
  else matrix colnames `M' = b
  ereturn matrix `nm' = `M'
end

* ---- O25: an ATT figure with an omitted level (no estimate) is drawn broken, as a dose figure
* with omitted levels is: band and line with cmissing(n), and a capped spike at each level whose
* interval has no neighbouring interval; without bounds anywhere, the line with cmissing(n).
* wooldid_cfxplots is called on a posted synthetic e() (no run reaches an omitted ATT level).
* a: levels 1 3 4 estimated with intervals, 2 omitted: a capped spike at 1, the band over 3-4;
* b: level 3 omitted: a capped spike at 4; c: no bounds, level 2 omitted. Sub-checks: the same
* matrices with every level estimated keep the plain command ----
local bad 0
foreach k in a b c {
  if "`k'" == "a" local rows "1;.8;1.2|.;.;.|2;1.8;2.2|3;2.7;3.3"
  if "`k'" == "b" local rows "1;.8;1.2|2;1.8;2.2|.;.;.|3;2.7;3.3"
  if "`k'" == "c" local rows "1;.;.|.;.;.|2;.;.|3;.;."
  o25post cfxatt_cfxpost "`rows'" `=cond("`k'" == "c", 1, 6)'
  graph drop _all
  rmstem o25
  cap noi wooldid_cfxplots , saveplots(o25)
  if _rc != 0 local ++bad
  else if "`k'" == "c" {
    qui graph describe "o25_cfxatt_cfxpost.gph"
    local gc `"`r(command)'"'
    if strpos(`"`gc'"', "twoway (connected b lattice, color(navy) cmissing(n)),") != 1 | strpos(`"`gc'"', "rarea") | strpos(`"`gc'"', "rcap") {
      dis as error `"  O25c: command `macval(gc)'"'
      local ++bad
    }
  }
  else {
    o21brk "o25_cfxatt_cfxpost.gph" `=cond("`k'" == "a", 1, 4)' 3
    local bad = `bad' + r(bad)
  }
  * the same plot with every level estimated: the plain command
  local rows = cond("`k'" == "c", "1;.;.|1.5;.;.|2;.;.|3;.;.", "1;.8;1.2|1.5;1.2;1.8|2;1.8;2.2|3;2.7;3.3")
  o25post cfxatt_cfxpost "`rows'" `=cond("`k'" == "c", 1, 6)'
  graph drop _all
  rmstem o25
  cap noi wooldid_cfxplots , saveplots(o25)
  if _rc != 0 local ++bad
  else if "`k'" == "c" {
    qui graph describe "o25_cfxatt_cfxpost.gph"
    local gc `"`r(command)'"'
    if strpos(`"`gc'"', "twoway (connected b lattice, color(navy)),") != 1 | strpos(`"`gc'"', "cmissing") | strpos(`"`gc'"', "rarea") | strpos(`"`gc'"', "rcap") {
      dis as error `"  O25c plain: command `macval(gc)'"'
      local ++bad
    }
  }
  else {
    o21pln "o25_cfxatt_cfxpost.gph"
    local bad = `bad' + r(bad)
  }
}
rmstem o25
graph drop _all
if `bad' dis as error "O25 FAIL: bad=`bad'"
else dis as result "O25 PASS"
local fails = `fails' + (`bad' > 0)

if `fails' == 0 dis as result "CFXONE_ALL_PASS"
else {
  dis as error "CFXONE: `fails' failure(s)"
  exit 9
}

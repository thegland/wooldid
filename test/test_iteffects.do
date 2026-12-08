* Targeted suite for iteffects: the cohort-by-relative-period building-block table.
* Run from test/:  "<stata>" -e do test_iteffects.do   -> expect ITEFFECTS_ALL_PASS
* Core invariant: the weighted mean of the estimate column under each estimand's weight
* column reproduces that aggregate estimate (the cells ARE the building blocks).
clear all
set more off
set maxvar 20000
set graphics off
set seed 12345
set sortseed 12345
local DATA "data"
do "../wooldidinstall/wooldid.ado"

local fails 0

* ---- I1: basic binary run - shape, names, aggregation identity, sane SEs ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) iteffects
if _rc != 0 {
  dis as error "I1 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G
  matrix `G' = e(iteffects)
  if colsof(`G') != 15 {
    dis as error "I1 FAIL: colsof=" colsof(`G')
    local ++fails
  }
  local cn : colnames `G'
  if "`cn'" != "i onset caltime relyr estimate se p lb95 ub95 inwindow nobs w_att w_att_it w_att_i w_att_itime" {
    dis as error "I1 FAIL: colnames=[`cn']"
    local ++fails
  }
  local num 0
  local den 0
  local badse 0
  forval r = 1/`=rowsof(`G')' {
    if `G'[`r',4] >= 0 {
      local num = `num' + `G'[`r',12]*`G'[`r',5]
      local den = `den' + `G'[`r',12]
    }
    if `G'[`r',6] != . & `G'[`r',6] <= 0 local ++badse
  }
  if reldif(`num'/`den', _b[main_att]) > 1e-10 {
    dis as error "I1 FAIL: att aggregation identity reldif=" reldif(`num'/`den', _b[main_att])
    local ++fails
  }
  if `badse' != 0 {
    dis as error "I1 FAIL: `badse' nonpositive SEs"
    local ++fails
  }
}

* ---- I2: aw weights - att vs att_it differ, both identities hold, horizon cross-check ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre [aw=w], att att_it cluster(i) esprelength(2) espostlength(2) iteffects
if _rc != 0 {
  dis as error "I2 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G BE
  matrix `G' = e(iteffects)
  matrix `BE' = e(b_es_att)
  local num 0
  local den 0
  local numit 0
  local denit 0
  local h1 0
  local hw 0
  forval r = 1/`=rowsof(`G')' {
    if `G'[`r',4] >= 0 {
      local num = `num' + `G'[`r',12]*`G'[`r',5]
      local den = `den' + `G'[`r',12]
      local numit = `numit' + `G'[`r',13]*`G'[`r',5]
      local denit = `denit' + `G'[`r',13]
    }
    if `G'[`r',4] == 1 & `G'[`r',10] == 1 {
      local h1 = `h1' + `G'[`r',12]*`G'[`r',5]
      local hw = `hw' + `G'[`r',12]
    }
  }
  if reldif(`num'/`den', _b[main_att]) > 1e-10 | reldif(`numit'/`denit', _b[main_att_it]) > 1e-10 {
    dis as error "I2 FAIL: identities att=" reldif(`num'/`den', _b[main_att]) " att_it=" reldif(`numit'/`denit', _b[main_att_it])
    local ++fails
  }
  if reldif(_b[main_att], _b[main_att_it]) <= 1e-12 {
    dis as error "I2 FAIL: att and att_it coincide under aw (test has no power)"
    local ++fails
  }
  local c1 = colnumb(`BE', "post1")
  if reldif(`h1'/`hw', `BE'[1,`c1']) > 1e-10 {
    dis as error "I2 FAIL: post1 horizon cross-check reldif=" reldif(`h1'/`hw', `BE'[1,`c1'])
    local ++fails
  }
}

* ---- I3: esfixedbaseperiod - relyr mapping, caltime identity, window flag ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esfixedbaseperiod esrelativeto(-2) esprelength(3) espostlength(2) iteffects
if _rc != 0 {
  dis as error "I3 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G BE
  matrix `G' = e(iteffects)
  matrix `BE' = e(b_es_att)
  local h0 0
  local hw0 0
  local calbad 0
  local inw 0
  local outw 0
  forval r = 1/`=rowsof(`G')' {
    if `G'[`r',4] == 0 & `G'[`r',10] == 1 {
      local h0 = `h0' + `G'[`r',12]*`G'[`r',5]
      local hw0 = `hw0' + `G'[`r',12]
    }
    if `G'[`r',3] != `G'[`r',2] + `G'[`r',4] local ++calbad
    if `G'[`r',10] == 1 local ++inw
    else local ++outw
  }
  local c0 = colnumb(`BE', "post0")
  if reldif(`h0'/`hw0', `BE'[1,`c0']) > 1e-10 {
    dis as error "I3 FAIL: post0 horizon cross-check reldif=" reldif(`h0'/`hw0', `BE'[1,`c0'])
    local ++fails
  }
  if `calbad' != 0 {
    dis as error "I3 FAIL: caltime != onset + relyr on `calbad' rows"
    local ++fails
  }
  if `inw' == 0 | `outw' == 0 {
    dis as error "I3 FAIL: inwindow split degenerate (inw=`inw' outw=`outw')"
    local ++fails
  }
}

* ---- I4: contreat() is refused at parse ----
use "`DATA'/dta_cont", clear
cap wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) iteffects
if _rc != 198 {
  dis as error "I4 FAIL: rc=" _rc " (expected 198)"
  local ++fails
}

* ---- I4b: impvalues is refused at parse, by its own message ----
use "`DATA'/dta_binary", clear
qui log using gt_i4b.txt, text replace name(gt4b)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects impvalues
local i4brc = _rc
qui log close gt4b
if `i4brc' != 198 | strpos(fileread("gt_i4b.txt"), "Error: iteffects is not compatible with impvalues.") == 0 {
  dis as error "I4b FAIL: rc=`i4brc' (expected 198 and the iteffects/impvalues refusal)"
  local ++fails
}
cap erase gt_i4b.txt

* ---- I5: fastnose synergy - full SEs in the table while e(V) is absent ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) fastnose iteffects
if _rc != 0 {
  dis as error "I5 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G
  matrix `G' = e(iteffects)
  local misse 0
  forval r = 1/`=rowsof(`G')' {
    if `G'[`r',6] == . local ++misse
  }
  cap confirm matrix e(V)
  if `misse' != 0 | _rc == 0 {
    dis as error "I5 FAIL: missing SEs=`misse', e(V) present rc=" _rc
    local ++fails
  }
}

* ---- I6: timetrends - degenerate variances report as missing, never zero ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) timetrends iteffects
if _rc != 0 {
  dis as error "I6 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G
  matrix `G' = e(iteffects)
  local zse 0
  forval r = 1/`=rowsof(`G')' {
    if `G'[`r',6] == 0 local ++zse
  }
  if `zse' != 0 {
    dis as error "I6 FAIL: `zse' exact-zero SEs shipped"
    local ++fails
  }
}

* gt16scan <log>: reads a log of one wooldid call (live or replay). r(nblock) counts the
* "Cohort-by-Relative-Period Effects" headings, r(lblock) is the line of the first one, r(lhead)
* the line of the first "Wooldid Estimation for Outcome:" header, r(hd1) to r(hd3) the first
* three non-blank lines after that header, r(nnote) counts the randinf() note line, r(after)
* and r(after2) are the first and second non-blank lines after the printed rows of the first
* iteffects table, r(lmain) is the line of the first main results title (a line starting
* "Main " that holds "Results (Full Estimation Sample):") and r(lss) the line of the first
* "Summary Stats on Outcome Variable" title. Needs linesize 255 so each table row is one log line
cap program drop gt16scan
program define gt16scan, rclass
  args fn
  local nblock 0
  local lblock 0
  local lhead 0
  local nhd 0
  local hd1
  local hd2
  local hd3
  local nnote 0
  local inrows 0
  local after
  local after2
  local lmain 0
  local lss 0
  local lno 0
  tempname fh
  file open `fh' using `fn', read text
  file read `fh' ln
  while r(eof) == 0 {
    local ++lno
    local lt = strtrim(`"`macval(ln)'"')
    if `lhead' > 0 & `nhd' < 3 & `"`lt'"' != "" {
      local ++nhd
      local hd`nhd' `"`lt'"'
    }
    if strpos(`"`macval(ln)'"', "Cohort-by-Relative-Period Effects") > 0 {
      local ++nblock
      if `lblock' == 0 local lblock `lno'
    }
    if strpos(`"`macval(ln)'"', "Wooldid Estimation for Outcome:") == 1 & `lhead' == 0 local lhead `lno'
    if strpos(`"`macval(ln)'"', "Note: iteffects table cells not subjected to randomization inference.") > 0 local ++nnote
    if strpos(`"`macval(ln)'"', "Main ") == 1 & strpos(`"`macval(ln)'"', "Results (Full Estimation Sample):") > 0 & `lmain' == 0 local lmain `lno'
    if strpos(`"`macval(ln)'"', "Summary Stats on Outcome Variable") == 1 & `lss' == 0 local lss `lno'
    if `nblock' >= 1 & `inrows' < 3 {
      if regexm(`"`macval(ln)'"', "^ +(pre|post)[0-9]+ [|]") local inrows 1
      * a cohort's heading (i<value>) and the rule above it are part of the table
      else if `inrows' == 1 & regexm(`"`macval(ln)'"', "^(i[0-9]+ +[|]|-+[+]-*$)") {
      }
      else if `inrows' == 1 & `"`lt'"' != "" {
        local after `"`lt'"'
        local inrows 2
      }
      else if `inrows' == 2 & `"`lt'"' != "" {
        local after2 `"`lt'"'
        local inrows 3
      }
    }
    file read `fh' ln
  }
  file close `fh'
  return scalar nblock = `nblock'
  return scalar lblock = `lblock'
  return scalar lhead = `lhead'
  return scalar nnote = `nnote'
  return scalar lmain = `lmain'
  return scalar lss = `lss'
  return local after `"`after'"'
  return local after2 `"`after2'"'
  return local hd1 `"`hd1'"'
  return local hd2 `"`hd2'"'
  return local hd3 `"`hd3'"'
end

* ---- I7: poisson - runs, with no note under the iteffects table: the block follows the
* estimation header's N and pseudo-R2 lines, and the first non-blank line after its rows is the
* main results title. dta_simple1 keeps the table under the 200-row print cap; ycount is a
* strictly positive count built from y ----
set linesize 255
use "`DATA'/dta_simple1", clear
qui su y
qui gen long ycount = round(y - r(min)) + 1
qui log using gt_t7.txt, text replace name(gt)
cap noi wooldid ycount i t ttre, att cluster(i) poisson iteffects
local rc7 = _rc
qui log close gt
gt16scan gt_t7.txt
local af7 `"`r(after)'"'
local h72 `"`r(hd2)'"'
local h73 `"`r(hd3)'"'
cap erase gt_t7.txt
dis `"I7: rc=`rc7' second and third lines after the header=[`h72'] [`h73'] first line after the table=[`af7']"'
if `rc7' != 0 | strpos(`"`h72'"', "pseudo-R2 ") != 1 | `"`h73'"' != "Cohort-by-Relative-Period Effects:" | `"`af7'"' != "Main Poisson Regression Results (Full Estimation Sample): Effects in Log Points" {
  dis as error "I7 FAIL: rc=" `rc7' " or the iteffects block is not between the pseudo-R2 line and the main results title"
  local ++fails
}

* ---- I8: subgroups - one full-sample table ----
use "`DATA'/dta_binary", clear
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) iteffects
cap confirm matrix e(iteffects)
if _rc != 0 {
  dis as error "I8 FAIL: no table under subgroups"
  local ++fails
}

* ---- I9: 9-digit administrative ids round-trip exactly ----
use "`DATA'/dta_binary", clear
qui gen double bigi = 100000000 + i*7919
cap noi wooldid y bigi t ttre, att cluster(bigi) esprelength(2) espostlength(2) iteffects
if _rc != 0 {
  dis as error "I9 FAIL: rc=" _rc
  local ++fails
}
else {
  tempname G
  matrix `G' = e(iteffects)
  qui levelsof bigi if ttre != ., clean local(bl)
  local bad 0
  forval r = 1/`=rowsof(`G')' {
    local v = `G'[`r',1]
    if strpos(" `bl' ", " `=string(`v', "%12.0f")' ") == 0 local ++bad
  }
  if `bad' != 0 {
    dis as error "I9 FAIL: `bad' id values do not round-trip"
    local ++fails
  }
}

* ---- I10: replay reprints the table; I11: off-state leaves e() clean ----
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects
qui log using gt_t10.txt, text replace name(gt)
cap noi wooldid
qui log close gt
if _rc != 0 | strpos(fileread("gt_t10.txt"), "Cohort-by-Relative-Period Effects") == 0 {
  dis as error "I10 FAIL: replay rc=" _rc " or table not reprinted"
  local ++fails
}
use "`DATA'/dta_binary", clear
qui wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2)
cap confirm matrix e(iteffects)
if _rc == 0 {
  dis as error "I11 FAIL: e(iteffects) posted without the option"
  local ++fails
}

* ---- I12: the containment count e(it_ncontained) under the default robust variance (no
* cluster()). every treated cell of dta_path_onepercell is one observation, so robust counts all
* of them ----
set linesize 255
use "`DATA'/dta_path_onepercell", clear
cap noi wooldid y i t ttre, att esprelength(1) espostlength(1) iteffects
local rc12a = _rc
local nc12a = e(it_ncontained)
local nr12a = cond(`rc12a' == 0, rowsof(e(iteffects)), .)
dis "I12: robust rc=`rc12a' ncontained=`nc12a' rows=`nr12a'"
if `rc12a' != 0 | `nc12a' >= . | `nc12a' < 1 {
  dis as error "I12 FAIL: robust must count the one-observation cells"
  local ++fails
}

* ---- I12c: poisson on the ppmlhdfe path estimates a robust variance unasked, so its one-row
* cells have robust's blind spot and must be counted as robust counts them, with no line
* printed. a strictly positive count outcome keeps every one-row cell out of separation.
* I12d: with cluster() the cluster branch still counts (the arm sits below it) ----
use "`DATA'/dta_path_onepercell", clear
qui su y
qui gen long gtyc = round(y - r(min)) + 1
tempfile gt12pois
qui save `gt12pois'
qui log using gt_g12c.txt, text replace name(gt12c)
cap noi wooldid gtyc i t ttre, att poisson esprelength(1) espostlength(1) iteffects
local rc12c = _rc
qui log close gt12c
local nc12c = e(it_ncontained)
local vce12c "`e(vce)'"
local cau12c = strpos(fileread("gt_g12c.txt"), "e(iteffects) cell(s) lie wholly inside") > 0
cap erase gt_g12c.txt
use `gt12pois', clear
qui log using gt_g12d.txt, text replace name(gt12d)
cap noi wooldid gtyc i t ttre, att poisson cluster(i) esprelength(1) espostlength(1) iteffects
local rc12d = _rc
qui log close gt12d
local nc12d = e(it_ncontained)
local cau12d = strpos(fileread("gt_g12d.txt"), "e(iteffects) cell(s) lie wholly inside") > 0
cap erase gt_g12d.txt
dis "I12c: poisson rc=`rc12c' ncontained=`nc12c' (robust count `nc12a') caution=`cau12c' vce=`vce12c' | I12d cluster(i) rc=`rc12d' ncontained=`nc12d' caution=`cau12d'"
if `rc12c' != 0 | `nc12c' != `nc12a' | `cau12c' != 0 | "`vce12c'" != "robust" {
  dis as error "I12c FAIL: poisson on ppmlhdfe must count the one-observation cells as robust does, with no containment line"
  local ++fails
}
if `rc12d' != 0 | `nc12d' >= . | `nc12d' < 1 | `cau12d' != 0 {
  dis as error "I12d FAIL: poisson with cluster(i) must keep the cluster count, with no containment line"
  local ++fails
}

* ---- I13: the printed
* iteffects table takes the per-column formats of the main, subgroup and pairwise tables
* (wooldid_mlfmt), so p prints to three decimals and relyr as an integer, not format(%9.0g)
* on every column (a p printed as .8122894 or 5.64e-34, and a bootstrap 0 as 0). gt13scan reads
* every printed row of the table back from the log. linesize 255 keeps each row on one line ----
cap program drop gt13scan
program define gt13scan, rclass
  args fn
  local seen 0
  local rows 0
  local badp 0
  local badr 0
  local firstbad
  tempname fh
  file open `fh' using `fn', read text
  file read `fh' ln
  while r(eof) == 0 {
    if strpos(`"`macval(ln)'"', "Cohort-by-Relative-Period Effects") > 0 local seen 1
    * the event-study rows of the tables below carry the same row names: stop at their titles
    if strpos(`"`macval(ln)'"', "Results (Full Estimation Sample):") > 0 | strpos(`"`macval(ln)'"', "Summary Stats on Outcome Variable") == 1 local seen 0
    if `seen' & regexm(`"`macval(ln)'"', "^ +(pre|post)[0-9]+ [|]") {
      local ++rows
      local rest = substr(`"`macval(ln)'"', strpos(`"`macval(ln)'"', "|") + 1, .)
      local pt : word 7 of `rest'
      local rt : word 4 of `rest'
      if !regexm("`pt'", "^[0-9][.][0-9][0-9][0-9]$") & "`pt'" != "." {
        local ++badp
        if "`firstbad'" == "" local firstbad `pt'
      }
      if !regexm("`rt'", "^-?[0-9]+$") local ++badr
    }
    file read `fh' ln
  }
  file close `fh'
  return scalar rows = `rows'
  return scalar badp = `badp'
  return scalar badr = `badr'
  return local firstbad `firstbad'
end
set linesize 255
use "`DATA'/dta_simple1", clear
qui log using gt_g13.txt, text replace name(gt13)
cap noi wooldid y i t ttre, att att_it esprelength(2) espostlength(2) iteffects
local rc13a = _rc
qui log close gt13
local nr13a = cond(`rc13a' == 0, rowsof(e(iteffects)), .)
gt13scan gt_g13.txt
local rows13a = r(rows)
local badp13a = r(badp)
local badr13a = r(badr)
local fb13a `r(firstbad)'
cap erase gt_g13.txt
dis "I13a: rc=`rc13a' e() rows=`nr13a' printed rows=`rows13a' bad p=`badp13a' (first `fb13a') bad relyr=`badr13a'"
if `rc13a' != 0 | `nr13a' >= . | `rows13a' != `nr13a' | `badp13a' != 0 | `badr13a' != 0 {
  dis as error "I13a FAIL: the iteffects table must print p to three decimals and relyr as an integer"
  local ++fails
}
use "`DATA'/dta_simple1", clear
qui log using gt_g13.txt, text replace name(gt13)
cap noi wooldid y i t ttre, att att_it cluster(i) esprelength(2) espostlength(2) iteffects bootstrap(standard) reps(12) rseed(5)
local rc13b = _rc
qui log close gt13
local nr13b = cond(`rc13b' == 0, rowsof(e(iteffects)), .)
gt13scan gt_g13.txt
local rows13b = r(rows)
local badp13b = r(badp)
local fb13b `r(firstbad)'
cap erase gt_g13.txt
dis "I13b: rc=`rc13b' e() rows=`nr13b' printed rows=`rows13b' bad p=`badp13b' (first `fb13b')"
if `rc13b' != 0 | `nr13b' >= . | `rows13b' != `nr13b' | `badp13b' != 0 {
  dis as error "I13b FAIL: under bootstrap() the iteffects p prints to three decimals"
  local ++fails
}

* g5find <file> <needle>: r(found) is 1 when the needle occurs in the file once line breaks,
* spaces and the "> " continuation marks are removed from both, so a message the log wrapped
* still matches. Read only from logs closed before the call
cap program drop g5find
program define g5find, rclass
  args lf needle
  local h = fileread("`lf'")
  local h = subinstr(`"`macval(h)'"', char(13), "", .)
  local h = subinstr(`"`macval(h)'"', char(10), "", .)
  local h = subinstr(`"`macval(h)'"', ">", "", .)
  local h = subinstr(`"`macval(h)'"', " ", "", .)
  local n = subinstr(`"`needle'"', " ", "", .)
  return scalar found = strpos(`"`macval(h)'"', `"`n'"') > 0
end

* ---- I14: a iteffects run with contained cells posts e(it_ncontained) and prints no
* containment line, analytic and under bootstrap(), whose observed run is not fastnose.
* cluster(i) holds every cohort-by-period cell of dta_binary inside one cluster, so every cell
* counts ----
set linesize 255
foreach g14m in an bs {
  local g14b
  if "`g14m'" == "bs" local g14b bootstrap(standard) reps(12) rseed(5)
  use "`DATA'/dta_binary", clear
  qui log using gt_g14.txt, text replace name(gt14)
  cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects `g14b'
  local rc14`g14m' = _rc
  qui log close gt14
  local nc14`g14m' = e(it_ncontained)
  g5find gt_g14.txt "e(iteffects) cell(s) lie wholly inside"
  local op14`g14m' = r(found)
  cap erase gt_g14.txt
}
dis "I14: analytic rc=`rc14an' ncontained=`nc14an' line=`op14an' | bootstrap rc=`rc14bs' ncontained=`nc14bs' line=`op14bs'"
if `rc14an' != 0 | `rc14bs' != 0 | `nc14an' >= . | `nc14an' < 1 | `nc14bs' != `nc14an' | `op14an' != 0 | `op14bs' != 0 {
  dis as error "I14 FAIL: e(it_ncontained) must count the contained cells, analytic and under bootstrap(), with no containment line"
  local ++fails
}

* ---- I15: degenerate cell variances. clustering at the cohort variable i puts every cell
* inside one cluster, and the cluster-robust covariance is rank-deficient in several cell
* directions, so e(it_ndegen) counts them, and nothing prints about them on an analytic run ----
set linesize 255
set seed 2026
clear
qui set obs 40
qui gen long st = _n
qui gen ttre = cond(st <= 10, 8, cond(st <= 20, 11, cond(st <= 30, 14, .)))
qui expand 20
bysort st: gen t = _n
qui gen double y = rnormal() + 0.1*t + 0.3*st/40 + cond(ttre < . & t >= ttre, 1 + 0.1*(t - ttre), 0)
qui gen coh = cond(ttre < ., ttre, 1)
tempfile g15d
qui save `g15d'
foreach g15m in an {
  use `g15d', clear
  qui log using gt_g15.txt, text replace name(gt15)
  cap noi wooldid y coh t ttre, att cluster(coh) esprelength(2) espostlength(2) iteffects
  local rc15`g15m' = _rc
  qui log close gt15
  local nd15`g15m' = e(it_ndegen)
  local gn15`g15m' = cond(`rc15`g15m'' == 0, rowsof(e(iteffects)), .)
  g5find gt_g15.txt "e(iteffects) cell(s) have"
  local any15`g15m' = r(found)
  cap erase gt_g15.txt
}
dis "I15: analytic rc=`rc15an' ndegen=`nd15an' line=`any15an'"
if `rc15an' != 0 | `nd15an' >= . | `nd15an' < 1 | `any15an' != 0 {
  dis as error "I15 FAIL: the analytic run must count degenerate cells in e(it_ndegen) and print nothing about them"
  local ++fails
}

* ---- I16: the iteffects block prints once, directly below the header block, on a plain run,
* a bootstrap() run, a randinf() run and the replay of each: the non-blank lines after the
* "Wooldid Estimation for Outcome:" line are the N line, the R2 line and the block's title
* "Cohort-by-Relative-Period Effects:"; after the table comes the main results title. On the
* randinf() run and its replay the note "Note: iteffects table cells not subjected to
* randomization inference." is the first non-blank line after the table and prints once, and
* the main results title is the next; on the other runs the note does not print and the main
* results title is the first non-blank line after the table. A summarystats run (ss) and its
* replay print the block before the summary statistics: block title, then the "Summary Stats on
* Outcome Variable" title, then the main results title. dta_simple1 keeps the table under the
* 200-row print cap ----
set linesize 255
foreach g16m in pl bs ri ss {
  local g16o
  if "`g16m'" == "bs" local g16o bootstrap(standard) reps(12) rseed(5)
  if "`g16m'" == "ri" local g16o randinf(shuffle) reps(40) rseed(4)
  if "`g16m'" == "ss" local g16o summarystats
  use "`DATA'/dta_simple1", clear
  foreach g16w in live replay {
    qui log using gt_g16.txt, text replace name(gt16)
    if "`g16w'" == "live" cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) iteffects `g16o'
    else cap noi wooldid
    local rc16 = _rc
    qui log close gt16
    gt16scan gt_g16.txt
    local nb16 = r(nblock)
    local lb16 = r(lblock)
    local lh16 = r(lhead)
    local nn16 = r(nnote)
    local lm16 = r(lmain)
    local ls16 = r(lss)
    local af16 `"`r(after)'"'
    local af216 `"`r(after2)'"'
    local hd116 `"`r(hd1)'"'
    local hd216 `"`r(hd2)'"'
    local hd316 `"`r(hd3)'"'
    cap erase gt_g16.txt
    dis `"I16 `g16m' `g16w': rc=`rc16' blocks=`nb16' header line=`lh16' block line=`lb16' summary stats line=`ls16' main title line=`lm16' notes=`nn16'"'
    dis `"I16 `g16m' `g16w': lines after the header=[`hd116'] [`hd216'] [`hd316'] first two lines after the table=[`af16'] [`af216']"'
    if `rc16' != 0 | `nb16' != 1 | `lh16' == 0 | strpos(`"`hd116'"', "N ") != 1 | strpos(`"`hd216'"', "R2 = ") != 1 | `"`hd316'"' != "Cohort-by-Relative-Period Effects:" | `lb16' <= `lh16' | `lm16' <= `lb16' {
      dis as error "I16 FAIL: `g16m' `g16w': the iteffects block must print once, directly after the header's N and R2 lines and before the main results title"
      local ++fails
    }
    if "`g16m'" == "ri" & (`nn16' != 1 | `"`af16'"' != "Note: iteffects table cells not subjected to randomization inference." | strpos(`"`af216'"', "Main Results (Full Estimation Sample):") != 1) {
      dis as error "I16 FAIL: `g16m' `g16w': the randinf() note must be the first line under the iteffects table, print once, and be followed by the main results title"
      local ++fails
    }
    if "`g16m'" != "ri" & `nn16' != 0 {
      dis as error "I16 FAIL: `g16m' `g16w': the randinf() note printed without randinf()"
      local ++fails
    }
    if inlist("`g16m'", "pl", "bs") & strpos(`"`af16'"', "Main Results (Full Estimation Sample):") != 1 {
      dis as error "I16 FAIL: `g16m' `g16w': the main results title must be the first line under the iteffects table"
      local ++fails
    }
    if "`g16m'" == "ss" & (`ls16' <= `lb16' | `lm16' <= `ls16') {
      dis as error "I16 FAIL: `g16m' `g16w': the iteffects block must print before the summary statistics, and they before the main results title"
      local ++fails
    }
    if "`g16m'" != "ss" & `ls16' != 0 {
      dis as error "I16 FAIL: `g16m' `g16w': summary statistics printed without summarystats"
      local ++fails
    }
  }
}

* gt17scan <log>: reads a log of one wooldid call (live or replay) for the event-study
* composition titles, matched only at the start of a line. r(lss) is the line of the first
* "Summary Stats on Outcome Variable" title and r(lmain) that of the first main results title (as
* in gt16scan); r(ncomp) counts the lines starting "Event-Study Composition by Horizon", r(lfirst)
* and r(llast) are the first and last of them, r(nlate) counts those below the main results title,
* and r(seq) lists them in print order: "full" for the full estimation sample's title, the value
* for each subgroup's, "?" for any other form. Needs linesize 255 so each title is one log line
cap program drop gt17scan
program define gt17scan, rclass
  args fn
  local lss 0
  local lmain 0
  local ncomp 0
  local lfirst 0
  local llast 0
  local nlate 0
  local seq
  local lno 0
  tempname fh
  file open `fh' using `fn', read text
  file read `fh' ln
  while r(eof) == 0 {
    local ++lno
    if strpos(`"`macval(ln)'"', "Main ") == 1 & strpos(`"`macval(ln)'"', "Results (Full Estimation Sample):") > 0 & `lmain' == 0 local lmain `lno'
    if strpos(`"`macval(ln)'"', "Summary Stats on Outcome Variable") == 1 & `lss' == 0 local lss `lno'
    if strpos(`"`macval(ln)'"', "Event-Study Composition by Horizon") == 1 {
      local ++ncomp
      if `lfirst' == 0 local lfirst `lno'
      local llast `lno'
      if `lmain' > 0 local ++nlate
      * regexs() on a line of its own: a macro on the regexm() line expands before regexm() runs
      if strpos(`"`macval(ln)'"', "Event-Study Composition by Horizon (Full Estimation Sample):") == 1 local seq `seq' full
      else if regexm(`"`macval(ln)'"', "^Event-Study Composition by Horizon, Subgroup [^ ]+ == ([^ ]+):") {
        local seq `seq' `=regexs(1)'
      }
      else local seq `seq' ?
    }
    file read `fh' ln
  }
  file close `fh'
  return scalar lss = `lss'
  return scalar lmain = `lmain'
  return scalar ncomp = `ncomp'
  return scalar lfirst = `lfirst'
  return scalar llast = `llast'
  return scalar nlate = `nlate'
  return local seq `seq'
end

* ---- I17: the event-study composition tables belong to the descriptive block. With
* summarystats (ss) on an event study with subgroups(), the full estimation sample's composition
* title comes after the summary statistics title, each subgroup's follows it in sglist order, and
* the main results title comes after them all, with no composition title below it; the replay is
* held to the same checks. Without summarystats (no) no composition title prints, live or on the
* replay, though e(escomp) and the subgroups' composition matrices are posted ----
set linesize 255
foreach g17m in ss no {
  local g17o
  if "`g17m'" == "ss" local g17o summarystats
  use "`DATA'/dta_binary", clear
  foreach g17w in live replay {
    qui log using gt_g17.txt, text replace name(gt17)
    if "`g17w'" == "live" cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) subgroups(sg) iteffects `g17o'
    else cap noi wooldid
    local rc17 = _rc
    qui log close gt17
    gt17scan gt_g17.txt
    local ls17 = r(lss)
    local lm17 = r(lmain)
    local nc17 = r(ncomp)
    local lf17 = r(lfirst)
    local ll17 = r(llast)
    local nl17 = r(nlate)
    local sq17 `r(seq)'
    cap erase gt_g17.txt
    local sgl17 `e(wdid_sglist)'
    local sg17 : word 1 of `sgl17'
    cap confirm matrix e(escomp)
    local hc17 = (_rc == 0)
    cap confirm matrix e(escomp_s`sg17')
    local hs17 = (_rc == 0)
    dis `"I17 `g17m' `g17w': rc=`rc17' summary stats line=`ls17' composition titles=`nc17' (lines `lf17' to `ll17', `nl17' below the main title) main title line=`lm17' order=[`sq17'] sglist=[`sgl17'] e(escomp)=`hc17' e(escomp_s`sg17')=`hs17'"'
    if "`g17m'" == "ss" & (`rc17' != 0 | wordcount("`sgl17'") < 2 | "`sq17'" != "full `sgl17'" | `ls17' == 0 | `lf17' <= `ls17' | `lm17' <= `ll17' | `nl17' != 0) {
      dis as error "I17 FAIL: `g17m' `g17w': the composition tables must print after the summary statistics and before the main results title, the full sample's first and then each subgroup's in sglist order"
      local ++fails
    }
    if "`g17m'" == "no" & (`rc17' != 0 | `nc17' != 0 | `ls17' != 0 | `lm17' == 0 | `hc17' != 1 | `hs17' != 1) {
      dis as error "I17 FAIL: `g17m' `g17w': without summarystats no composition table may print, though its matrices are posted"
      local ++fails
    }
  }
}

if `fails' == 0 dis "ITEFFECTS_ALL_PASS"
else dis as error "ITEFFECTS_FAILS=`fails'"
exit, clear

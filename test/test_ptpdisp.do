* Targeted suite for the pretrendtest() display:
* - the block's last text line names the family it reports (att_it); a request with neither att nor att_it
*   (att_i, att_itime) is refused with one line and posts nothing, ahead of the esfixedbaseperiod and
*   randinf() refusals, and att_i beside att adds no family
* - below-size power levels report mdt_indiv/bias_indiv = 0 (boundary answer)
* - after the power table: the likelihood ratios and Bayes factors with their two definition lines,
*   and the expected event study after passing the individual-coefficient pre-test
* - escomp coverage scalars displayed under summarystats
* - T9 to T14: the exact text of the block (one family, several families, one pre-treatment
*   coefficient, five, poisson; one blank line before the likelihood-ratio lead-in and before
*   the expected-path lead-in, two between family blocks), its lines 2 to 4 rebuilt from e(roth_*) under the
*   documented formats, no line of the former display, and the e(roth_power_<family>) columns; at five
*   coefficients the pre-test size and mdt_indiv against the exact quadrature
* Run from test/: "<stata>" -e do test_ptpdisp.do -> PTPDISP_ALL_PASS
clear all
set more off
set maxvar 20000
set graphics off
set linesize 255
set seed 8642
set sortseed 8642
local DATA "data"
do "../wooldidinstall/wooldid.ado"
local fails 0

* ptpd_seq <file> <line> [<line> ...]: r(n) is the number of places in a closed text log where the
* given lines occur as consecutive whole lines (trailing blanks ignored on both sides; "" is a blank
* line). Whole-line equality, so "... post-treatment ATT:" does not match "... post-treatment ATT_it:"
cap program drop ptpd_seq
program define ptpd_seq, rclass
  gettoken lf 0 : 0
  local k 0
  while strtrim(`"`0'"') != "" {
    gettoken w 0 : 0
    local ++k
    local w`k' = rtrim(`"`w'"')
  }
  tempname fh
  local n 0
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    local ++n
    local L`n' = rtrim(`"`macval(line)'"')
    file read `fh' line
  }
  file close `fh'
  local hits 0
  local last = `n' - `k' + 1
  forval s = 1/`last' {
    local ok 1
    forval j = 1/`k' {
      local q = `s' + `j' - 1
      if `"`macval(L`q')'"' != `"`macval(w`j')'"' {
        local ok 0
        continue, break
      }
    }
    local hits = `hits' + `ok'
  }
  return scalar n = `hits'
end

* ptpd_exp <family> <number of families>: r(l1) to r(l5), the block's text lines rebuilt from e()
* under the documented formats - joint test F(keff, df_r) with W/keff at %32.2f (chi2(keff) with W
* when there is no residual df; fixed notation, so a large statistic keeps its two decimals), p at
* %8.3f; slope, se and CI bounds at %9.0g with the level() text; the pre-test size at %6.4f, or
* "not computed" when e(roth_nissize_<family>) is not posted. r(l2) is empty with one
* pre-treatment coefficient
cap program drop ptpd_exp
program define ptpd_exp, rclass
  args fam nfam
  * the family as the rest of the output names it
  local lab `fam'
  if `nfam' > 1 return local l1 "Pre-trend Testing Suite, `lab':"
  else return local l1 "Pre-trend Testing Suite:"
  local k = e(roth_npre_`fam')
  local keff = e(roth_keff_`fam')
  local dfr = e(df_r)
  local jp = strtrim(string(e(roth_prep_`fam'), "%8.3f"))
  local jf = strtrim(string(e(roth_W_`fam')/`keff', "%32.2f"))
  local jc = strtrim(string(e(roth_W_`fam'), "%32.2f"))
  if `k' > 1 & `dfr' < . return local l2 "Joint test of pre-treatment relative period coefficients: F(`keff', `dfr') = `jf', p = `jp'"
  else if `k' > 1 return local l2 "Joint test of pre-treatment relative period coefficients: chi2(`keff') = `jc', p = `jp'"
  local sl = strtrim(string(e(roth_slope_`fam'), "%9.0g"))
  local se = strtrim(string(e(roth_slope_se_`fam'), "%9.0g"))
  local lo = strtrim(string(e(roth_slope_ll_`fam'), "%9.0g"))
  local hi = strtrim(string(e(roth_slope_ul_`fam'), "%9.0g"))
  local lv = strofreal(e(level))
  return local l3 "Pre-trend slope fit on pre-treatment coefficients: `sl' (`se'); `lv'% CI `lo' to `hi'"
  * above 4 pre-treatment coefficients a computed size comes from the quasi-Monte Carlo routine
  * and its line says (simulated)
  local sim
  if "`e(roth_nissize_`fam')'" != "" {
    local ns = strtrim(string(e(roth_nissize_`fam'), "%6.4f"))
    if `k' > 4 local sim " (simulated)"
  }
  else local ns not computed
  return local l4 "Probability`sim' that a pre-treatment coefficient is statistically significant given no pre-trend: `ns'"
  return local l5 "Minimum detectable trends by power level and implied biases in post-treatment `lab', given the pre-test is passed:"
end

* ptpd_famchk <file> <family> <number of families>: r(n) is the number of times the family's text
* lines, rebuilt from the e() in memory by ptpd_exp, occur in the log as a run of whole lines
* between a blank line and the blank line before the table
cap program drop ptpd_famchk
program define ptpd_famchk, rclass
  args lf fam nfam
  ptpd_exp `fam' `nfam'
  forval j = 1/5 {
    local l`j' `"`r(l`j')'"'
  }
  if `"`l2'"' == "" ptpd_seq `lf' "" "`l1'" "`l3'" "`l4'" "`l5'" ""
  else ptpd_seq `lf' "" "`l1'" "`l2'" "`l3'" "`l4'" "`l5'" ""
  return scalar n = r(n)
end

* ptpd_block <file>: r(block) is the pretrendtest() output of a closed text log - the lines from the
* first "Pre-trend Testing Suite" line up to the next echoed command or the end of the
* file, trailing blanks and trailing blank lines dropped, joined by char(10); r(nlines) counts them
cap program drop ptpd_block
program define ptpd_block, rclass
  args lf
  tempname fh
  local blk
  local nl 0
  local nkeep 0
  local on 0
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    local line = rtrim(`"`macval(line)'"')
    if strpos(`"`macval(line)'"', "Pre-trend Testing Suite") == 1 & `on' == 0 local on 1
    else if `on' == 1 & substr(`"`macval(line)'"', 1, 2) == ". " local on 2
    if `on' == 1 {
      local ++nl
      local blk = `"`macval(blk)'`macval(line)'"' + char(10)
      if `"`macval(line)'"' != "" {
        local nkeep `nl'
        local keep `"`macval(blk)'"'
      }
    }
    file read `fh' line
  }
  file close `fh'
  return local block `"`macval(keep)'"'
  return scalar nlines = `nkeep'
end

* ptpd_cols <family>: r(ok) is 1 when e(roth_power_<family>) has exactly the columns
* power mdt_joint mdt_indiv bias_joint bias_indiv
cap program drop ptpd_cols
program define ptpd_cols, rclass
  args fam
  local cn
  cap local cn : colnames e(roth_power_`fam')
  return scalar ok = "`cn'" == "power mdt_joint mdt_indiv bias_joint bias_indiv"
  return local cn "`cn'"
end

* ptpd_row <file> <word> [<word> ...]: r(n) is the number of lines of a closed text log whose
* blank-separated words are exactly the given ones
cap program drop ptpd_row
program define ptpd_row, rclass
  gettoken lf 0 : 0
  local want = strtrim(stritrim(`"`0'"'))
  tempname fh
  local n 0
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    if strtrim(stritrim(`"`macval(line)'"')) == `"`want'"' local ++n
    file read `fh' line
  }
  file close `fh'
  return scalar n = `n'
end

* ptpd_quad <family> <reference> <trend>: from e(b_es_<family>)/e(V_es_<family>), by mvnormalcvqp
* (the exact quadrature of the four-coefficient case), r(size) is the probability that some
* pre-treatment coefficient exceeds the normal 5% critical value times its standard error when the
* coefficients have mean zero, and r(rate) the same when their means are trend*(relative period -
* reference)
cap program drop ptpd_quad
program define ptpd_quad, rclass
  args fam ref g
  tempname B V
  matrix `B' = e(b_es_`fam')
  matrix `V' = e(V_es_`fam')
  mata: ptpd_q("`B'", "`V'", `ref', `g')
  return scalar size = __ptpd_q1
  return scalar rate = __ptpd_q2
  scalar drop __ptpd_q1 __ptpd_q2
end
cap mata: mata drop ptpd_q()
mata:
void ptpd_q(string scalar bn, string scalar vn, real scalar ref, real scalar g)
{
  string colvector nm
  real colvector pre
  real rowvector sd, m
  real matrix S
  real scalar c
  nm = st_matrixcolstripe(bn)[., 2]
  pre = selectindex(substr(nm, 1, 3) :== "pre")
  m = (-strtoreal(substr(nm[pre], 4, .)) :- ref)'
  S = st_matrix(vn)[pre, pre]
  S = (S + S')/2
  sd = sqrt(diagonal(S))'
  c = invnormal(.975)
  st_numscalar("__ptpd_q1", 1 - mvnormalcvqp(-c*sd, c*sd, J(1, cols(sd), 0), vech(S)', 1000))
  st_numscalar("__ptpd_q2", 1 - mvnormalcvqp(-c*sd, c*sd, g*m, vech(S)', 1000))
}
end

* the former display's lines (texts and column names), for T14; defined before any log opens
local ngone `" "Pre-Trend Power Diagnostics" "GLS linear pre-trend fit" "slope = " "joint pre-trend test:" "weighted mean post-treatment relative period (hbar)" "minimum detectable linear trend, and the bias" "pooled estimand if it continued into the post-treatment period" "stands in for the requested" "mdt_nis and the NIS-test size are omitted" "Both pre-tests are at the 5% level" "on the linear-index (xb) scale, and so are these diagnostics" "mdt_wald" "mdt_nis" "bias_wald" "bias_nis" "more than 4 pre-treatment coefficients" "'

* ---- T1: att_it-only request - one block: line 1 without a family name, last text line names att_it ----
use "`DATA'/dta_binary", clear
qui log using ptpd_t1.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att_it cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
local rc1 = _rc
qui log close ptpd
if `rc1' != 0 {
  dis as error "T1 FAIL: rc=" `rc1'
  local ++fails
}
else {
  ptpd_famchk ptpd_t1.txt att_it 1
  if r(n) != 1 {
    dis as error "T1 FAIL: the one-family att_it block (line 1 unlabelled, last text line naming att_it) printed " r(n) " times (want 1)"
    local ++fails
  }
}

* ptpd_ref <file> <estimands>: clears e(), then runs T2's request with the given estimands under a
* text log of its own, opened and closed inside the program so that no command is echoed into it.
* r(rc) is the return code, r(posted) is 1 when the run left e(cmd) set, r(n) counts the lines that
* are the refusal and r(other) the other non-blank lines
cap program drop ptpd_ref
program define ptpd_ref, rclass
  gettoken lf 0 : 0
  ereturn clear
  qui log using `"`lf'"', text replace name(ptpdr)
  cap noi wooldid y i t ttre, `0' cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
  local rc = _rc
  qui log close ptpdr
  return scalar posted = `"`e(cmd)'"' != ""
  local msg "Error: pretrendtest() requires att or att_it."
  local n 0
  local other 0
  tempname fh
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    local t = strtrim(`"`macval(line)'"')
    if `"`macval(t)'"' == "`msg'" local ++n
    else if `"`macval(t)'"' != "" local ++other
    file read `fh' line
  }
  file close `fh'
  return scalar rc = `rc'
  return scalar n = `n'
  return scalar other = `other'
end

* ---- T2: a request with neither att nor att_it has no family to diagnose, so pretrendtest() is
* refused before anything runs: att_i, att_itime, and the two together each give rc 198 and the one
* line "Error: pretrendtest() requires att or att_it.", with nothing else printed (no clustering
* caution, no results, no block) and nothing posted in e(). att_i beside att (T2d) runs, and
* diagnoses the att family alone: one block, no e(roth_power_<family>) for att_it, ame or ame_it ----
use "`DATA'/dta_binary", clear
foreach leg in "ptpd_t2 att_i" "ptpd_t2b att_itime" "ptpd_t2c att_i att_itime" {
  gettoken lf req : leg
  ptpd_ref `lf'.txt `req'
  if r(rc) != 198 | r(posted) | r(n) != 1 | r(other) {
    dis as error "T2 FAIL: [`req'] rc=" r(rc) " e() posted=" r(posted) " refusal lines=" r(n) " other lines=" r(other) " (want 198 0 1 0)"
    local ++fails
  }
  if "`lf'" != "ptpd_t2" cap erase `lf'.txt
}
use "`DATA'/dta_binary", clear
qui log using ptpd_t2d.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att att_i cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
local rc2 = _rc
qui log close ptpd
local t2m 0
foreach fam in att_it ame ame_it {
  cap confirm matrix e(roth_power_`fam')
  if _rc == 0 local ++t2m
}
cap confirm matrix e(roth_power_att)
local t2a = _rc == 0
local lg2 = fileread("ptpd_t2d.txt")
local hd2 "Pre-trend Testing Suite"
local t2b = (strlen(`"`lg2'"') - strlen(subinstr(`"`lg2'"', "`hd2'", "", .)))/strlen("`hd2'")
ptpd_famchk ptpd_t2d.txt att 1
local t2f = r(n)
if `rc2' != 0 | !`t2a' | `t2m' | `t2b' != 1 | `t2f' != 1 {
  dis as error "T2d FAIL: att att_i request: rc=`rc2' e(roth_power_att) posted=`t2a' other families posted=`t2m' blocks=`t2b' att block=`t2f' (want 0 1 0 1 1)"
  local ++fails
}
cap erase ptpd_t2d.txt

* ---- T2e to T2h: the order of the refusals. The att-or-att_it refusal comes before the
* esfixedbaseperiod refusal and the randinf() refusal, so an att_i request without esfixedbaseperiod
* (T2e) or with randinf() (T2f) gets the one line of T2, while the same requests with att keep their
* own refusal (T2g, T2h). Each leg: rc 198, the expected line once, no other line, nothing posted ----
* ptpd_ord <file> "<line>" <options>: as ptpd_ref, but runs wooldid y i t ttre with the given
* options alone; r(n) counts the lines that are <line>, and r(first) is the first non-blank line
cap program drop ptpd_ord
program define ptpd_ord, rclass
  gettoken lf 0 : 0
  gettoken msg 0 : 0
  ereturn clear
  qui log using `"`lf'"', text replace name(ptpdr)
  cap noi wooldid y i t ttre, `0'
  local rc = _rc
  qui log close ptpdr
  return scalar posted = `"`e(cmd)'"' != ""
  local n 0
  local other 0
  local first
  tempname fh
  file open `fh' using `"`lf'"', read text
  file read `fh' line
  while r(eof) == 0 {
    local t = strtrim(`"`macval(line)'"')
    if `"`macval(t)'"' == `"`msg'"' local ++n
    else if `"`macval(t)'"' != "" local ++other
    if `"`macval(first)'"' == "" local first `"`macval(t)'"'
    file read `fh' line
  }
  file close `fh'
  return scalar rc = `rc'
  return scalar n = `n'
  return scalar other = `other'
  return local first `"`macval(first)'"'
end
local oatt "Error: pretrendtest() requires att or att_it."
local oesf "Error: pretrendtest() requires esfixedbaseperiod."
local ori "Error: randinf() is not compatible with pretrendtest()."
foreach leg in "T2e oatt att_i" "T2f oatt att_i esfixedbaseperiod randinf(shuffle) reps(20)" "T2g oesf att" "T2h ori att esfixedbaseperiod randinf(shuffle) reps(20)" {
  gettoken tag rest : leg
  gettoken m req : rest
  use "`DATA'/dta_binary", clear
  ptpd_ord ptpd_ord.txt "``m''" `req' cluster(i) esprelength(3) espostlength(3) pretrendtest(80)
  if r(rc) != 198 | r(posted) | r(n) != 1 | r(other) {
    dis as error "`tag' FAIL: [`req'] rc=" r(rc) " e() posted=" r(posted) " expected lines=" r(n) " other lines=" r(other) " (want 198 0 1 0); first line: `r(first)'"
    local ++fails
  }
}
cap erase ptpd_ord.txt

* ---- T3: live vs replay - the whole pretrendtest() block, line for line (an att_it request; a
* request without att or att_it is refused, T2) ----
use "`DATA'/dta_binary", clear
qui log using ptpd_t3a.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att_it cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(80)
qui log close ptpd
qui log using ptpd_t3b.txt, text replace name(ptpd)
cap noi wooldid
qui log close ptpd
ptpd_block ptpd_t3a.txt
local t3live `"`r(block)'"'
local t3n = r(nlines)
ptpd_block ptpd_t3b.txt
local t3rep `"`r(block)'"'
local t3nr = r(nlines)
if `t3n' < 8 | `"`t3live'"' != `"`t3rep'"' {
  dis as error "T3 FAIL: live block (`t3n' lines) and replay block (`t3nr' lines) differ or are missing"
  local ++fails
}

* ---- T4: below-size level reports mdt_indiv = bias_indiv = 0 ----
use "`DATA'/dta_binary", clear
cap wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(3) espostlength(3) pretrendtest(6 80)
if _rc != 0 {
  dis as error "T4 FAIL: rc=" _rc
  local ++fails
}
else {
  local nsize = e(roth_nissize_att)
  tempname RP
  matrix `RP' = e(roth_power_att)
  if `nsize' <= 0.06 {
    dis as text "T4 NOTE: NIS size `nsize' <= 0.06 on this fixture; boundary cell not exercised (skipping)"
  }
  else {
    if `RP'[1,3] != 0 | `RP'[1,5] != 0 {
      dis as error "T4 FAIL: p6 mdt_indiv=" `RP'[1,3] " bias_indiv=" `RP'[1,5] " (expected exact 0; NIS size=" `nsize' ")"
      local ++fails
    }
    if `RP'[2,3] == 0 | missing(`RP'[2,3]) {
      dis as error "T4 FAIL: p80 mdt_indiv=" `RP'[2,3] " (expected positive)"
      local ++fails
    }
  }
}

* ---- T5: escomp coverage scalars displayed under summarystats ----
use "`DATA'/dta_binary", clear
qui log using ptpd_t5.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att cluster(i) esprelength(2) espostlength(2) summarystats
qui log close ptpd
if strpos(fileread("ptpd_t5.txt"), "Reference-normalization pool: N =") == 0 | strpos(fileread("ptpd_t5.txt"), "Entire treated estimation sample: N =") == 0 {
  dis as error "T5 FAIL: coverage-scalar display lines missing under summarystats"
  local ++fails
}

* ---- T8: an unusable pre-period block skips that family with one caution. No shipped design
* reaches wooldid_ptp with such a block (a run with no identified variance posts no
* e(V_es_*)), so the block is planted: after a clean att + att_it fit, one pre-period entry
* of e(V_es_att) is set to zero on the diagonal (T8a) or missing off it (T8b), and the
* diagnostics pass is called directly. att is skipped, att_it is computed ----
cap program drop ptpd_plant
program define ptpd_plant, eclass
  args r c v
  tempname PV
  matrix `PV' = e(V_es_att)
  matrix `PV'[`r', `c'] = `v'
  ereturn matrix V_es_att = `PV'
end
local t8skip "Caution: pretrendtest() skipped for att - pre-treatment variance-covariance block contains missing or problematic values."
foreach leg in "T8a 1 1 0" "T8b 1 2 ." {
  gettoken tag rest : leg
  use "`DATA'/dta_binary", clear
  qui wooldid y i t ttre, att att_it cluster(i) esfixedbaseperiod esprelength(3) espostlength(3)
  ptpd_plant `rest'
  qui log using ptpd_t8.txt, text replace name(ptpd)
  cap noi wooldid_ptp , levels(80) esrel(-1) dfr(`e(df_r)') hba(1) hbi(1) level(95)
  local rc8 = _rc
  qui log close ptpd
  local lg8 = fileread("ptpd_t8.txt")
  local n8 = (strlen(`"`lg8'"') - strlen(subinstr(`"`lg8'"', "`t8skip'", "", .)))/strlen("`t8skip'")
  cap confirm matrix e(roth_power_att)
  local att8 = _rc == 0
  cap confirm matrix e(roth_power_att_it)
  local attit8 = _rc == 0
  if `rc8' != 0 | `n8' != 1 | `att8' | !`attit8' | strpos(`"`lg8'"', "skipped for att_it") != 0 {
    dis as error "`tag' FAIL: rc=`rc8' skip-caution count=`n8' (want 1) roth_power_att=`att8' (want 0) roth_power_att_it=`attit8' (want 1)"
    local ++fails
  }
  cap erase ptpd_t8.txt
}

* ================================================================ T9 to T14: the block's text
* Each of T9 to T13 logs a live run and its bare replay (set linesize 255 above, so lines 2 to 5 are not
* wrapped), then requires (a) the exact block text, by whole consecutive lines, twice - live and
* replay; (b) lines 1 to 5 of each family rebuilt from the e(roth_*) results under the
* documented formats (ptpd_exp), twice; (c) the e(roth_power_<family>) columns. Each log is read
* after it is closed, and no expected string is in a command run while a log is open, so an echoed
* command cannot match.
* T14 then checks that no line of the former display prints in any log of this file
local n1hd "Pre-trend Testing Suite:"
local nlab "Pre-trend Testing Suite, "
local njt "Joint test of pre-treatment relative period coefficients:"

* ---- T9: one family - line 1 without a family name; joint test, slope, pre-test size, table ----
use "`DATA'/dta_binary", clear
qui log using ptpd_n1.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att esfixedbaseperiod esprelength(3) espostlength(2) pretrendtest(80)
local rcl = _rc
cap noi wooldid
local rcr = _rc
qui log close ptpd
ptpd_seq ptpd_n1.txt "" ///
  "Pre-trend Testing Suite:" ///
  "Joint test of pre-treatment relative period coefficients: F(3, 319) = 0.52, p = 0.669" ///
  "Pre-trend slope fit on pre-treatment coefficients: -.0196909 (.0307502); 95% CI -.0801896 to .0408079" ///
  "Probability that a pre-treatment coefficient is statistically significant given no pre-trend: 0.1303" ///
  "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:" ///
  "" ///
  "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" ///
  "-------------+-----------------------------------------------------------" ///
  "         p80 |         80       .1022      .08505       .3861       .3449" ///
  "" ///
  "Likelihood ratios and Bayes factors at those trends:" ///
  "" ///
  "             |     lr_joint      lr_indiv      bf_joint      bf_indiv" ///
  "-------------+-------------------------------------------------------" ///
  "         p80 |      .000478       .003712         .2105           .23" ///
  "Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend." ///
  "Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject." ///
  "" ///
  "Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:" ///
  "" ///
  "             |     relyr   estimate  trend_p80  after_p80" ///
  "-------------+-------------------------------------------" ///
  "        pre4 |        -4      .0538     -.2552     -.1292" ///
  "        pre3 |        -3      .1826     -.1701    -.07999" ///
  "        pre2 |        -2      .1215    -.08505   -.005806" ///
  "        pre1 |        -1          0          0          0" ///
  "       post0 |         0      .9719     .08505      .1684" ///
  "       post1 |         1      .8944      .1701      .2491" ///
  ""
local n1txt = r(n)
ptpd_famchk ptpd_n1.txt att 1
local n1exp = r(n)
ptpd_cols att
local n1col = r(ok)
local n1lab = strpos(fileread("ptpd_n1.txt"), "`nlab'")
if `rcl' != 0 | `rcr' != 0 | `n1txt' != 2 | `n1exp' != 2 | !`n1col' | `n1lab' {
  dis as error "T9 FAIL: rc=`rcl'/`rcr' exact block=`n1txt' (want 2) e()-rebuilt lines=`n1exp' (want 2) columns ok=`n1col' family label printed=`n1lab' (want 0)"
  local ++fails
}

* ---- T10: two families at level(92.5) and two power levels - line 1 and the last text line of each
* block carry the family name; two blank lines between the blocks; the slope CI is labelled 92.5% ----
use "`DATA'/dta_binary", clear
qui log using ptpd_n2.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att att_it esfixedbaseperiod esprelength(3) espostlength(2) pretrendtest(80 90) level(92.5)
local rcl = _rc
cap noi wooldid
local rcr = _rc
qui log close ptpd
ptpd_seq ptpd_n2.txt "" ///
  "Pre-trend Testing Suite, att:" ///
  "Joint test of pre-treatment relative period coefficients: F(3, 319) = 0.52, p = 0.669" ///
  "Pre-trend slope fit on pre-treatment coefficients: -.0196909 (.0307502); 92.5% CI -.0746199 to .0352382" ///
  "Probability that a pre-treatment coefficient is statistically significant given no pre-trend: 0.1303" ///
  "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:" ///
  "" ///
  "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" ///
  "-------------+-----------------------------------------------------------" ///
  "         p80 |         80       .1022      .08505       .3861       .3449" ///
  "         p90 |         90       .1165      .09933       .4444       .4054" ///
  "" ///
  "Likelihood ratios and Bayes factors at those trends:" ///
  "" ///
  "             |     lr_joint      lr_indiv      bf_joint      bf_indiv" ///
  "-------------+-------------------------------------------------------" ///
  "         p80 |      .000478       .003712         .2105           .23" ///
  "         p90 |    .00006782       .000685         .1053          .115" ///
  "Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend." ///
  "Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject." ///
  "" ///
  "Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:" ///
  "" ///
  "             |     relyr   estimate  trend_p80  after_p80  trend_p90  after_p90" ///
  "-------------+-----------------------------------------------------------------" ///
  "        pre4 |        -4      .0538     -.2552     -.1292      -.298     -.1381" ///
  "        pre3 |        -3      .1826     -.1701    -.07999     -.1987    -.08791" ///
  "        pre2 |        -2      .1215    -.08505   -.005806    -.09933   -.001564" ///
  "        pre1 |        -1          0          0          0          0          0" ///
  "       post0 |         0      .9719     .08505      .1684     .09933      .2024" ///
  "       post1 |         1      .8944      .1701      .2491      .1987      .2965" ///
  "" ///
  "" ///
  "Pre-trend Testing Suite, att_it:" ///
  "Joint test of pre-treatment relative period coefficients: F(3, 319) = 0.52, p = 0.669" ///
  "Pre-trend slope fit on pre-treatment coefficients: -.0196909 (.0307502); 92.5% CI -.0746199 to .0352382" ///
  "Probability that a pre-treatment coefficient is statistically significant given no pre-trend: 0.1303" ///
  "Minimum detectable trends by power level and implied biases in post-treatment att_it, given the pre-test is passed:" ///
  "" ///
  "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" ///
  "-------------+-----------------------------------------------------------" ///
  "         p80 |         80       .1022      .08505       .3861       .3449" ///
  "         p90 |         90       .1165      .09933       .4444       .4054" ///
  "" ///
  "Likelihood ratios and Bayes factors at those trends:" ///
  "" ///
  "             |     lr_joint      lr_indiv      bf_joint      bf_indiv" ///
  "-------------+-------------------------------------------------------" ///
  "         p80 |      .000478       .003712         .2105           .23" ///
  "         p90 |    .00006782       .000685         .1053          .115" ///
  "Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend." ///
  "Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject." ///
  "" ///
  "Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:" ///
  "" ///
  "             |     relyr   estimate  trend_p80  after_p80  trend_p90  after_p90" ///
  "-------------+-----------------------------------------------------------------" ///
  "        pre4 |        -4      .0538     -.2552     -.1292      -.298     -.1381" ///
  "        pre3 |        -3      .1826     -.1701    -.07999     -.1987    -.08791" ///
  "        pre2 |        -2      .1215    -.08505   -.005806    -.09933   -.001564" ///
  "        pre1 |        -1          0          0          0          0          0" ///
  "       post0 |         0      .9719     .08505      .1684     .09933      .2024" ///
  "       post1 |         1      .8944      .1701      .2491      .1987      .2965" ///
  ""
local n2txt = r(n)
ptpd_famchk ptpd_n2.txt att 2
local n2a = r(n)
ptpd_famchk ptpd_n2.txt att_it 2
local n2b = r(n)
ptpd_cols att
local n2ca = r(ok)
ptpd_cols att_it
local n2cb = r(ok)
ptpd_seq ptpd_n2.txt "`n1hd'"
local n2bare = r(n)
if `rcl' != 0 | `rcr' != 0 | `n2txt' != 2 | `n2a' != 2 | `n2b' != 2 | !`n2ca' | !`n2cb' | `n2bare' {
  dis as error "T10 FAIL: rc=`rcl'/`rcr' exact blocks=`n2txt' (want 2) e()-rebuilt att=`n2a' att_it=`n2b' (want 2) columns ok att=`n2ca' att_it=`n2cb' unlabelled line 1=`n2bare' (want 0)"
  local ++fails
}

* ---- T11: one pre-treatment coefficient - no joint-test line ----
use "`DATA'/dta_binary", clear
qui log using ptpd_n3.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att esfixedbaseperiod esprelength(1) espostlength(2) pretrendtest(80)
local rcl = _rc
cap noi wooldid
local rcr = _rc
qui log close ptpd
ptpd_seq ptpd_n3.txt "" ///
  "Pre-trend Testing Suite:" ///
  "Pre-trend slope fit on pre-treatment coefficients: -.1215095 (.1541268); 95% CI -.4247429 to .1817239" ///
  "Probability that a pre-treatment coefficient is statistically significant given no pre-trend: 0.0500" ///
  "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:" ///
  "" ///
  "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" ///
  "-------------+-----------------------------------------------------------" ///
  "         p80 |         80       .4331       .4318       1.621       1.617" ///
  "" ///
  "Likelihood ratios and Bayes factors at those trends:" ///
  "" ///
  "             |     lr_joint      lr_indiv      bf_joint      bf_indiv" ///
  "-------------+-------------------------------------------------------" ///
  "         p80 |      .002105        .00217         .2105         .2105" ///
  "Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend." ///
  "Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject." ///
  "" ///
  "Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:" ///
  "" ///
  "             |     relyr   estimate  trend_p80  after_p80" ///
  "-------------+-------------------------------------------" ///
  "        pre2 |        -2      .1215     -.4318     -.2161" ///
  "        pre1 |        -1          0          0          0" ///
  "       post0 |         0      .9719      .4318       .546" ///
  "       post1 |         1      .8944      .8636      1.035" ///
  ""
local n3txt = r(n)
ptpd_famchk ptpd_n3.txt att 1
local n3exp = r(n)
ptpd_cols att
local n3col = r(ok)
local n3k = e(roth_npre_att)
local n3jt = strpos(fileread("ptpd_n3.txt"), "`njt'")
if `rcl' != 0 | `rcr' != 0 | `n3k' != 1 | `n3txt' != 2 | `n3exp' != 2 | !`n3col' | `n3jt' {
  dis as error "T11 FAIL: rc=`rcl'/`rcr' npre=`n3k' (want 1) exact block=`n3txt' (want 2) e()-rebuilt lines=`n3exp' (want 2) columns ok=`n3col' joint-test line printed=`n3jt' (want 0)"
  local ++fails
}

* ---- T12: five pre-treatment coefficients - the pre-test size line carries a value, and the size and
* mdt_indiv agree with the exact quadrature that serves four coefficients (mvnormalcvqp on the posted
* e(b_es_*)/e(V_es_*), normal 5% critical value): the size within 1e-4, and the rejection rate at the
* reported mdt_indiv within 1e-4 of the 80% level; the unconditional bias_indiv in e(roth_ubias_<family>)
* = mdt_indiv*(hbar - reference). The other lines are matched as text, the size line and the table row
* against e() ----
use "`DATA'/dta_binary", clear
qui log using ptpd_n4.txt, text replace name(ptpd)
cap noi wooldid y i t ttre, att att_it esfixedbaseperiod esprelength(5) espostlength(2) pretrendtest(80)
local rcl = _rc
cap noi wooldid
local rcr = _rc
qui log close ptpd
local n4bad 0
local n4txt 0
foreach lab in att att_it {
  ptpd_seq ptpd_n4.txt "" "Pre-trend Testing Suite, `lab':" "Joint test of pre-treatment relative period coefficients: F(5, 319) = 0.32, p = 0.904" ///
    "Pre-trend slope fit on pre-treatment coefficients: -.0096561 (.0224786); 95% CI -.053881 to .0345689"
  local n4txt = `n4txt' + r(n)
  ptpd_seq ptpd_n4.txt "Minimum detectable trends by power level and implied biases in post-treatment `lab', given the pre-test is passed:" "" ///
    "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" "-------------+-----------------------------------------------------------"
  local n4txt = `n4txt' + r(n)
}
foreach fam in att att_it {
  ptpd_famchk ptpd_n4.txt `fam' 2
  if r(n) != 2 local n4bad 1
  ptpd_cols `fam'
  if !r(ok) local n4bad 1
  if "`e(roth_nissize_`fam')'" == "" | e(roth_npre_`fam') != 5 local n4bad 1
  tempname N4M
  matrix `N4M' = e(roth_power_`fam')
  * the table row, word for word, against e() at the display format: att and att_it coincide on this
  * unweighted fixture, so the row prints four times (each family, live and on replay)
  ptpd_row ptpd_n4.txt p80 | 80 `=strtrim(string(`N4M'[1, 2], "%10.4g"))' `=strtrim(string(`N4M'[1, 3], "%10.4g"))' `=strtrim(string(`N4M'[1, 4], "%10.4g"))' `=strtrim(string(`N4M'[1, 5], "%10.4g"))'
  if r(n) != 4 local n4bad 1
  * the other columns keep their values
  if strtrim(string(`N4M'[1, 2], "%12.4g")) != ".08121" | strtrim(string(`N4M'[1, 4], "%12.4g")) != ".2987" local n4bad 1
  tempname N4U
  matrix `N4U' = e(roth_ubias_`fam')
  if missing(`N4M'[1, 3]) | missing(`N4M'[1, 5]) | reldif(`N4U'[1, 2], `N4M'[1, 3]*(e(roth_hbar_`fam') + 1)) > 1e-12 | reldif(`N4U'[1, 1], `N4M'[1, 2]*(e(roth_hbar_`fam') + 1)) > 1e-12 local n4bad 1
  ptpd_quad `fam' -1 `=`N4M'[1, 3]'
  dis "T12 `fam': size " %10.7f e(roth_nissize_`fam') " vs quadrature " %10.7f r(size) "; quadrature rate at mdt_indiv " %10.7f r(rate)
  if missing(r(size)) | missing(r(rate)) | abs(e(roth_nissize_`fam') - r(size)) > 1e-4 | abs(r(rate) - .8) > 1e-4 local n4bad 1
}
* the simulated size is marked: the literal "Probability (simulated) that" occurs once per family,
* live and on replay (four times), and the unmarked form never
local n4sim = (length(fileread("ptpd_n4.txt")) - length(subinstr(fileread("ptpd_n4.txt"), "Probability (simulated) that", "", .)))/length("Probability (simulated) that")
if `n4sim' != 4 | strpos(fileread("ptpd_n4.txt"), "Probability that a pre-treatment") local n4bad 1
if `rcl' != 0 | `rcr' != 0 | `n4txt' != 8 | `n4bad' {
  dis as error "T12 FAIL: rc=`rcl'/`rcr' unchanged lines matched=`n4txt' (want 8); e()-rebuilt lines, columns, table rows, posted size, bias identity or agreement with the quadrature failed=`n4bad'"
  local ++fails
}

* ---- T13: poisson - no residual df, so the joint test is chi2(k) ----
use "`DATA'/dta_binary", clear
qui log using ptpd_n5.txt, text replace name(ptpd)
cap noi wooldid ycount i t ttre, att esfixedbaseperiod esprelength(3) espostlength(2) pretrendtest(80) poisson
local rcl = _rc
cap noi wooldid
local rcr = _rc
qui log close ptpd
ptpd_seq ptpd_n5.txt "" ///
  "Pre-trend Testing Suite:" ///
  "Joint test of pre-treatment relative period coefficients: chi2(3) = 1.82, p = 0.610" ///
  "Pre-trend slope fit on pre-treatment coefficients: -.0090415 (.0079913); 95% CI -.0247042 to .0066212" ///
  "Probability that a pre-treatment coefficient is statistically significant given no pre-trend: 0.1335" ///
  "Minimum detectable trends by power level and implied biases in post-treatment att, given the pre-test is passed:" ///
  "" ///
  "             |      power   mdt_joint   mdt_indiv  bias_joint  bias_indiv" ///
  "-------------+-----------------------------------------------------------" ///
  "         p80 |         80      .02639        .022       .0991      .08798" ///
  "" ///
  "Likelihood ratios and Bayes factors at those trends:" ///
  "" ///
  "             |     lr_joint      lr_indiv      bf_joint      bf_indiv" ///
  "-------------+-------------------------------------------------------" ///
  "         p80 |     .0001023       .001004         .2105         .2308" ///
  "Likelihood ratio: likelihood of the pre-treatment coefficients under the trend, relative to no trend." ///
  "Bayes factor: P(pass | trend) / P(pass | no trend), where pass means the pre-test does not reject." ///
  "" ///
  "Expected event study after passing the individual-coefficient pre-test, at each mdt_indiv trend:" ///
  "" ///
  "             |     relyr   estimate  trend_p80  after_p80" ///
  "-------------+-------------------------------------------" ///
  "        pre4 |        -4     .02727      -.066    -.03345" ///
  "        pre3 |        -3     .04326      -.044    -.02091" ///
  "        pre2 |        -2     .03128      -.022   -.002725" ///
  "        pre1 |        -1          0          0          0" ///
  "       post0 |         0      .2292       .022     .04242" ///
  "       post1 |         1      .1569       .044     .06313" ///
  ""
local n5txt = r(n)
ptpd_famchk ptpd_n5.txt att 1
local n5exp = r(n)
ptpd_cols att
local n5col = r(ok)
if `rcl' != 0 | `rcr' != 0 | `n5txt' != 2 | `n5exp' != 2 | !`n5col' {
  dis as error "T13 FAIL: rc=`rcl'/`rcr' exact block=`n5txt' (want 2) e()-rebuilt lines=`n5exp' (want 2) columns ok=`n5col'"
  local ++fails
}

* ---- T14: no line of the former display prints, in any log of this file (live and replay; att,
* att_it, the att_i refusal, poisson, one and five pre-treatment coefficients) ----
foreach ff in ptpd_t1 ptpd_t2 ptpd_t3a ptpd_t3b ptpd_n1 ptpd_n2 ptpd_n3 ptpd_n4 ptpd_n5 {
  local lg = fileread("`ff'.txt")
  foreach g of local ngone {
    if strpos(`"`macval(lg)'"', `"`g'"') != 0 {
      dis as error "T14 FAIL: `ff'.txt prints a line of the former display: `g'"
      local ++fails
    }
  }
}
foreach ff in ptpd_t1 ptpd_t2 ptpd_t3a ptpd_t3b ptpd_n1 ptpd_n2 ptpd_n3 ptpd_n4 ptpd_n5 {
  cap erase `ff'.txt
}

if `fails' == 0 dis as result "PTPDISP_ALL_PASS"
else dis as error "PTPDISP_FAILS=`fails'"

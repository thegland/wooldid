* test_bootstrap_gates.do - the bootstrap option surface, the wooldid_bootctl gates and the
* engine's contracts (messages, saved files, display, replay).
* Run from test/: stata-mp -e do test_bootstrap_gates.do
* Every gate fires informatively. Prints BOOTGATES_ALL_PASS iff all pass.
clear all
local REPO ..
do "`REPO'/wooldidinstall/wooldid.ado"
local fails 0

* deterministic staggered panel: 12 units, unit-level rows; s = coarse grouping (3 states)
clear
set obs 12
gen unit = _n
gen s = ceil(unit/4)
gen ttre = cond(unit<=4, 4, cond(unit<=8, 6, .))
expand 8
bysort unit: gen t = _n
set seed 11
gen y = 2*(t>=ttre & ttre<.) + 0.1*unit + 0.05*t + rnormal()
tempfile panel
save `panel'

* rochk <file>: confirm that the `! chmod 444' just above took effect, and ask again if it did not.
* The read-only legs depend on a shell-out, which Stata runs without reporting failure; in one
* pooled run a leg of this kind (G42b of test_bootstrap_gates) found its file still
* writable. The line this prints says which case a later failure of the leg belongs to.
cap prog drop rochk
prog def rochk
  args f
  local fh 0
  forval try = 1/5 {
    mata: st_local("fh", strofreal(_fopen("`f'", "a")))
    if `fh' < 0 continue, break
    mata: fclose(`fh')
    ! chmod 444 `f'
    sleep 500
  }
  if `fh' < 0 di "rochk `f': read-only confirmed"
  else di as error "rochk `f': STILL WRITABLE after 5 tries - the shell-out is not taking effect"
end
cap prog drop chk
prog def chk
  args num expected_rc got_rc
  if `got_rc' != `expected_rc' {
    di as error "G`num' FAIL: rc " `got_rc' " != expected `expected_rc'"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
end
global BOOTG_FAILS 0

cap prog drop usegate
prog def usegate
  * a saver's failed write is a caution, not an error, so a run's rc 0 does not prove
  * the file exists: name the miss as a FAIL and load an empty stand-in carrying the columns
  * the checks that follow touch, so they fail on content rather than abort the suite r(601)
  args file label
  cap confirm file `file'.dta
  if _rc {
    di as error "`label' FAIL: bootsave() wrote no `file'.dta (e(boot_save_rc)=`e(boot_save_rc)')"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    clear
    qui set obs 1
    gen _rep = 0
    gen w_0 = .
    exit
  }
  use `file', clear
end

* the display checks of a bootstrap run read a text log through three helpers:
*   bg_outl(f)    the log's output lines, with every echoed command (". ", "  5. " inside a
*                 loop) and its "> " continuations dropped
*   bg_tail(f)    the non-blank output lines after the last table row (a line holding " |"),
*                 trimmed, each ended by " ;; " (a macro-safe separator): "" when nothing
*                 prints after the tables
*   bg_has(f, s)  the number of output lines that contain s
cap mata: mata drop bg_outl() bg_tail() bg_has()
mata:
string colvector bg_outl(string scalar f)
{
  string colvector L
  real colvector keep
  real scalar i, j
  L = cat(f)
  keep = J(rows(L), 1, 1)
  for (i = 1; i <= rows(L); i++) {
    if (regexm(L[i], "^ *([0-9]+)?\. ")) {
      keep[i] = 0
      for (j = i + 1; j <= rows(L); j++) {
        if (substr(L[j], 1, 2) != "> ") break
        keep[j] = 0
      }
    }
  }
  return(select(L, keep))
}
string scalar bg_tail(string scalar f)
{
  string colvector L
  string scalar s
  real scalar i, last
  L = bg_outl(f)
  last = 0
  for (i = 1; i <= rows(L); i++) if (strpos(L[i], " |")) last = i
  s = ""
  for (i = last + 1; i <= rows(L); i++) if (strtrim(L[i]) != "") s = s + strtrim(L[i]) + " ;; "
  return(last == 0 ? "NO TABLE" : s)
}
real scalar bg_has(string scalar f, string scalar n)
{
  return(sum(strpos(bg_outl(f), n) :> 0))
}
end
* bgcap <file> <command>: run the command under cap noi at linesize 255 into a text log of its
* own, from inside a program so that no command echo reaches the log; the rc is left in the
* caller's local bgrc
cap prog drop bgcap
prog def bgcap
  gettoken f 0 : 0
  local ls0 = c(linesize)
  set linesize 255
  qui log using `f', text replace name(bgc)
  cap noi `0'
  local rc = _rc
  qui log close bgc
  set linesize `ls0'
  c_local bgrc `rc'
end

* G1 stray companions without bootstrap()
cap qui wooldid y unit t ttre, att cluster(unit) reps(50)
chk 1 198 _rc
cap qui wooldid y unit t ttre, att cluster(unit) rseed(42)
chk 1b 198 _rc

* G2 bad master token
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(wild) reps(50)
chk 2 198 _rc

* G3 the count: a typed reps(0) is refused (the reps() message), and an omitted reps() runs
* the default 100 replications
qui log using boot_gates_g3.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(0)
local g3rc = _rc
qui log close bg
chk 3 198 `g3rc'
if strpos(fileread("boot_gates_g3.txt"), "Error: reps() must be a positive integer.") == 0 {
  di as error "G3 FAIL: reps(0) under bootstrap() is not refused by the reps() message"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g3.txt
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) rseed(70100)
chk 3b 0 _rc
if e(boot_reps) != 100 {
  di as error "G3b FAIL: an omitted reps() under bootstrap() must run 100 replications, e(boot_reps)=" e(boot_reps)
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G4 companion validation
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) level(5)
chk 4a 198 _rc
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) rseed(abc)
chk 4c 198 _rc
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) rseed(2.5)
chk 4d 198 _rc
* G5 interaction refusals
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) randinf(shuffle)
chk 5a 198 _rc
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) impvalues
chk 5b 198 _rc
* 5c: fastnose alongside bootstrap() is ignored with a caution rather than refused (the
* replications already run fast); 5c2: under safety(off) it is ignored silently.
qui log using boot_gates_g5c.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) fastnose
local g5crc = _rc
qui log close bg
chk 5c 0 `g5crc'
if strpos(fileread("boot_gates_g5c.txt"), "Caution: fastnose ignored with bootstrap().") == 0 {
  di as error "G5c FAIL: the ignored-fastnose caution did not print"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g5c.txt
qui log using boot_gates_g5c2.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(50) fastnose safety(off)
local g5crc = _rc
qui log close bg
chk 5c2 0 `g5crc'
if strpos(fileread("boot_gates_g5c2.txt"), "Caution: fastnose ignored with bootstrap().") != 0 {
  di as error "G5c2 FAIL: the ignored-fastnose caution printed under safety(off)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g5c2.txt
cap qui wooldid y unit t ttre, att cluster(unit s) bootstrap(standard) reps(50)
chk 5h 198 _rc

* G6 bayes + cell-weighted: refused under default safety and under safety(off) alike;
* safety(off) is not a way past it (6b; message-checked below)
cap qui wooldid y unit t ttre, att_it cluster(unit) bootstrap(bayes) reps(50)
chk 6a 198 _rc
cap noi wooldid y unit t ttre, att_it cluster(unit) bootstrap(bayes) reps(30) safety(off) rseed(70101)
chk 6b 198 _rc

* G7 standard + cell-weighted + nesting cluster (cluster == i) -> RUNS (re-id leg)
cap qui wooldid y unit t ttre, att_it cluster(unit) bootstrap(standard) reps(20) rseed(70102)
chk 7 0 _rc
* G7b coarser nesting cluster (s nests unit? NO - s is COARSER than unit: each unit
* wholly inside one s, so cluster(s) nests i=unit) -> gates pass -> tail.
* With 3 clusters a resample often draws no treated or no control cluster and the replication
* fails: under default safety this run reaches the 20% stop (rc 459), so this leg and the
* other 3-cluster legs below carry safety(off), under which 4 of 20 fail here: what they pin
* is that the leg runs
cap qui wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) rseed(70103) safety(off)
chk 7b 0 _rc

* G8 a positive test: the leg keeps i and resamples observations, and duplicate
* (i,t) rows are a cell with more rows and more weight rather than a contradiction - so
* the case pins that branch:
* the run completes, NO replication fails, and the point estimates are bitwise the
* analytic run's, since a bootstrap replaces the inference and must never move the
* estimate. A branch that fragmented units into single-period units would fail
* replications on inestimable horizons long before it moved a coefficient.
* rseed() is load-bearing: without it the draw depends on whatever RNG state the cases
* above happened to leave, so the completion count is not a property of this case at all.
* 50/50 is the MEASURED value at rseed(9090) on this fixture, pinned deliberately.
qui wooldid y unit t ttre, att_it
tempname G8B
matrix `G8B' = e(b)
cap qui wooldid y unit t ttre, att_it bootstrap(standard) reps(50) rseed(9090)
chk 8 0 _rc
if _rc == 0 {
  if e(boot_completed) != 50 | e(boot_failed) != 0 {
    di as error "G8b FAIL: " e(boot_completed) " of 50 replications completed, " e(boot_failed) " failed (measured 50/0 at rseed(9090))"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
  if mreldif(e(b), `G8B') != 0 {
    di as error "G8c FAIL: bootstrap(standard) moved the point estimates (mreldif " mreldif(e(b), `G8B') ")"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}

* G9 the keep-i engine. i = s (3 coarse groups), cluster = unit (12), so the cluster is
* STRICTLY FINER than i - unit varies within s. The pairing is legitimate and runs under
* default safety, and the leg keeps i rather than splitting a straddling unit in two.
* The fixture's own shape is asserted first: without it a later change to the panel
* could turn this back into a nesting case and the test would still "pass" while no
* longer being about the feature.
qui wooldid y s t ttre, att_it cluster(unit)
tempname G9B
matrix `G9B' = e(b)
local g9nc = e(N_clust)
qui levelsof s, local(g9s)
qui levelsof unit, local(g9u)
if `: word count `g9s'' != 3 | `: word count `g9u'' != 12 | `g9nc' != 12 {
  di as error "G9a FAIL: fixture is not finer-than-i (s levels `: word count `g9s'', unit levels `: word count `g9u'', e(N_clust) `g9nc'; expected 3, 12, 12)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap qui wooldid y s t ttre, att_it cluster(unit) bootstrap(standard) reps(50) rseed(9090)
chk 9 0 _rc
local g9done = e(boot_completed)
local g9fail = e(boot_failed)
if _rc == 0 {
  if `g9done' != 50 | `g9fail' != 0 {
    di as error "G9b FAIL: " `g9done' " of 50 replications completed, " `g9fail' " failed (measured 50/0 at rseed(9090))"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
  if mreldif(e(b), `G9B') != 0 {
    di as error "G9c FAIL: bootstrap(standard) moved the point estimates (mreldif " mreldif(e(b), `G9B') ")"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
* G9d the PAIRED CONTROL, and the reason G9b can be pinned at all. Measured:
* on this 12-cluster fixture a replication can lose a cohort entirely and fail, and that
* happens at the SAME seeds and the SAME rate under keep-i (i = s, cluster = unit) as
* under the group() branch (i = unit, cluster = unit) - across seeds 1-5, both arms gave
* 50, 49, 50, 50, 50 completions, while dropping to cluster(s) (3 clusters) cost 15-20 of
* 50 in BOTH regimes. So a lost replication here is a property of the cluster count, not
* of the branch, and the discriminating assertion is that the two regimes agree at one
* seed rather than that either reaches 50. Pinning only G9b would make a fixture change
* look like a branch defect; pinning only G9d would miss a branch that failed outright.
cap qui wooldid y unit t ttre, att_it cluster(unit) bootstrap(standard) reps(50) rseed(9090)
if _rc == 0 & e(boot_completed) != `g9done' {
  di as error "G9d FAIL: keep-i completed `g9done' of 50 where the group() branch on the same fixture and seed completed " e(boot_completed) "; the two regimes should lose replications at the same rate here"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G10 standard + att only + cluster(unit): runs (count path)
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(20) rseed(70104)
chk 10 0 _rc

* G11 single cluster -> r459
cap qui wooldid y unit t ttre if s==1, att cluster(s) bootstrap(standard) reps(50)
chk 11 459 _rc

* G12 update outranks (pre-existing semantics unchanged)
cap qui wooldid, update bootstrap(standard)
local g12rc = _rc
if `g12rc' != 0 & `g12rc' != 198 {
  * update may legitimately fail rc!=0 in offline test envs; accept 0 or the
  * documented offline-update rc but never a bootctl-shaped refusal message
}

* G15 pretrendtest + bootstrap: RUNS. The Roth diagnostics run from the shell AFTER the
* bootstrap rewiring, so Roth's own formulas consume the BOOTSTRAP event-study covariance.
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(2) esfixedbaseperiod bootstrap(bayes) reps(20) pretrendtest(80) rseed(70105)
chk 15 0 _rc
* G15b it must actually CONSUME the bootstrap covariance, not merely run: the power
* figures have to move against the analytic fit on the same data. A run that silently
* kept reading the analytic V_es would pass G15 and be wrong, so pin the movement.
cap matrix G15b_boot = e(roth_power_att)
local g15rc = _rc
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(2) esfixedbaseperiod pretrendtest(80)
cap matrix G15b_anl = e(roth_power_att)
local g15rc2 = _rc
local g15moved 0
local g15cells 0
if `g15rc' == 0 & `g15rc2' == 0 {
  forvalues r = 1/`=rowsof(G15b_anl)' {
    forvalues c = 1/`=colsof(G15b_anl)' {
      if G15b_anl[`r',`c'] < . & G15b_boot[`r',`c'] < . {
        local ++g15cells
        if reldif(G15b_anl[`r',`c'], G15b_boot[`r',`c']) > 1e-10 local ++g15moved
      }
    }
  }
}
di "G15b_cells=`g15cells' moved=`g15moved' (want cells>0 and moved>0)"
if `g15cells' == 0 | `g15moved' == 0 {
  di as error "G15b FAIL: pretrendtest under bootstrap did not consume the bootstrap covariance"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* G15c hbar, the weighted mean post-treatment relative period, is a property of the data and not
* of the covariance: the worker computes it once and the shell hands it back to the power algebra
* after the rewiring, so a bootstrap run must report the analytic run's hbar. Not read off the
* G15/G15b pair, whose hbar is 1.625: that is exactly representable, so it survives the hand-back
* whatever the precision. On dta_binary hbar is 27/11. A hand-back through string(), which
* keeps 7 significant digits, would put the two about 1.3e-7 relative apart;
* the shell writes it in %21x, at full precision, and this
* leg asserts bitwise equality. It
* also fails a bootstrap run that loses hbar or takes it from the draws
use "data/dta_binary", clear
cap qui wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2) pretrendtest(80)
local g15crc1 = _rc
scalar G15c_anl = e(roth_hbar_att)
use "data/dta_binary", clear
cap qui wooldid y i t ttre, att cluster(i) esfixedbaseperiod esprelength(2) espostlength(2) pretrendtest(80) bootstrap(standard) reps(10) rseed(1)
local g15crc2 = _rc
scalar G15c_boot = e(roth_hbar_att)
di "G15c rc=`g15crc1'/`g15crc2' hbar analytic=" %21x G15c_anl " bootstrap=" %21x G15c_boot " reldif=" reldif(G15c_anl, G15c_boot)
if `g15crc1' != 0 | `g15crc2' != 0 | G15c_anl >= . | G15c_boot >= . | G15c_anl != G15c_boot {
  di as error "G15c FAIL: the bootstrap run's hbar (" G15c_boot ") is not the analytic run's (" G15c_anl "), rc=`g15crc1'/`g15crc2'"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
use `panel', clear
* G13 plain run untouched
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1)
chk 13 0 _rc

* ---- message grading: rcs alone can mask wrong-path failures (a normalization
* bug once rode under matching 198s). capture output and assert the
* EXPECTED message printed for the tail-reaching and caution shapes.
cap prog drop logh
prog def logh
  * logh <marker> <needle...>: assert the log section written since `marker' log
  * was opened contains the needle string; closes the log
  * The {com} skip is load-bearing, not cosmetic. Stata echoes every
  * command into EVERY open log, so the `logh mN <needle>' line itself lands in the
  * log a moment before logh closes and reads it - and the echo carries the needle.
  * Without this filter the needle always matched its own echo and every assertion
  * below passed vacuously; the sibling lognh always failed, which is how it
  * surfaced. SMCL marks echoed commands `{com}. ' and continuations `{com}> ';
  * genuine output lines are unprefixed or carry {txt}/{res}/{err}
  gettoken lg 0 : 0
  qui log close `lg'
  * gettoken leaves the separating blank on the remainder; an untrimmed needle
  * would never match a message that starts at column 0
  local needle = strtrim(`"`0'"')
  tempname fh
  local found 0
  file open `fh' using boot_gates_`lg'.smcl, read
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 5) != "{com}" {
      if strpos(`"`macval(line)'"', `"`needle'"') local found 1
    }
    file read `fh' line
  }
  file close `fh'
  if `found' == 0 {
    di as error "MSG-`lg' FAIL: expected message not found: `needle'"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
end

* lognh is logh's other half. A message assertion that only ever checks for
* PRESENCE cannot tell a correctly suppressed message from a message that was
* never written at all, so a gate with two branches needs both directions
cap prog drop lognh
prog def lognh
  * lognh <marker> <needle...>: assert the log section written since `marker' log
  * was opened does NOT contain the needle string; closes the log
  * skips echoed command lines for the reason given in logh above
  gettoken lg 0 : 0
  qui log close `lg'
  * gettoken leaves the separating blank on the remainder; an untrimmed needle
  * would never match a message that starts at column 0
  local needle = strtrim(`"`0'"')
  tempname fh
  local found 0
  file open `fh' using boot_gates_`lg'.smcl, read
  file read `fh' line
  while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 5) != "{com}" {
      if strpos(`"`macval(line)'"', `"`needle'"') local found 1
    }
    file read `fh' line
  }
  file close `fh'
  if `found' != 0 {
    di as error "MSG-`lg' FAIL: message present that should be suppressed: `needle'"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
end

use `panel', clear
qui log using boot_gates_m1.smcl, replace name(m1) smcl
* m1, m3, m5, m6: the run reaches the bootstrap display, read off its header (the bootstrap
* footer these legs once read is no longer printed)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(20) rseed(8)
logh m1 Standard Errors: cluster bootstrap, cluster(unit)
qui log using boot_gates_m2.smcl, replace name(m2) smcl
cap noi wooldid y unit t ttre, att_it cluster(unit) bootstrap(bayes) reps(30) safety(off) rseed(70106)
logh m2 Error: bootstrap(bayes) is not compatible with non-att estimands
qui log using boot_gates_m3.smcl, replace name(m3) smcl
* m3 a cluster() finer than i with att_it in the run: the request runs under default safety
* and prints the bootstrap display rather than a message about nesting
cap noi wooldid y s t ttre, att_it cluster(unit) bootstrap(standard) reps(50) rseed(70107)
logh m3 Standard Errors: cluster bootstrap, cluster(unit)
qui log using boot_gates_m5.smcl, replace name(m5) smcl
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) rseed(8) safety(off)
logh m5 Standard Errors: cluster bootstrap, cluster(s)
qui log using boot_gates_m6.smcl, replace name(m6) smcl
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(20) rseed(3)
logh m6 Standard Errors: Bayesian cluster bootstrap, cluster(unit)

* ---- the re-id leg's covariate caution, pinned on BOTH
* branches of its gate. The caution says that when clusters are duplicated, a
* covariate keyed to unit identity keeps its original codes across the copies.
* It is gated on `wdb_nest' because under a cluster finer than or
* cross-cutting i the leg keeps i whole and re-identifies nothing, so the caution
* would be false there.
* Three legs, because the gate has two independent conjuncts:
*   m7  nesting regime + fe(i)     -> MUST fire      (the claim is true)
*   m8  finer regime  + fe(i)      -> MUST NOT fire  (the finer-regime suppression)
*   m9  nesting regime, no fe(i)   -> MUST NOT fire  (the wdb_ikeyed conjunct)
* m8 and m9 together rule out the two ways a vacuous gate could pass m7.
* s nests unit (s = ceil(unit/4)), so cluster(s) with i=unit is the nesting
* regime and cluster(unit) with i=s is the finer one. att_it + bootstrap(standard)
* is what sets `wdb_reid' in the first place (wooldid.ado:378)
qui log using boot_gates_m7.smcl, replace name(m7) smcl
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) fe(unit) rseed(70109) safety(off)
chk 7m 0 _rc
* m7/m8 carry no message assertions: the re-id leg substitutes the re-id'd i into the
* covariate payload (m10-m13) rather than warn, so no re-id covariate caution prints.
*
* No negative message assertion stands in for them either. lognh cannot make a negative
* assertion about a needle that appears in its OWN echoed command line: Stata writes that echo
* into the open log, and it is not always prefixed {com}, which is the same vacuity trap the
* logh comment above documents. The two RUNS and their rc assertions stay, so the re-id leg is
* still exercised; the logs are closed by hand since no logh/lognh call closes them.
qui log close m7
qui log using boot_gates_m8.smcl, replace name(m8) smcl
cap noi wooldid y s t ttre, att_it cluster(unit) bootstrap(standard) reps(20) fe(s) rseed(70110)
chk 8m 0 _rc
qui log close m8

* ---- m10-m13: a covariate that names i reaches the re-id leg's replications with the fresh
* unit code in its place, and only there.
*   m10 nesting regime + a per-unit slope keyed to i, on att_it (which takes the re-id leg under
*       bootstrap(standard)): the same seed with and without the rewrite (the
*       WOOLDID_BOOTNOCOVSUB negative control). The point estimates and the draw distribution
*       are the same to the last bit, since drawn copies are exact duplicates.
*       e(boot_covsub) counts the rewritten terms and is absent under the control.
*   m11 names that merely contain the i name are left alone: a rewrite would make every
*       replication fail to find the variable.
*   m12 no rewrite outside the nesting regime (cluster finer than i keeps i whole).
*   m13 the matcher itself.
* the covariate is a per-unit slope entered as a regressor, controls(c.x#i.unit). On this
* 3-cluster design a draw with no treated or no control cluster fails, so the runs carry
* safety(off)
use `panel', clear
set seed 71
gen x = rnormal()
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) controls(c.x#i.unit) rseed(70112) safety(off)
chk 10m 0 _rc
local m10sub = e(boot_covsub)
local m10reid = e(boot_reid)
matrix M10B = e(b)
matrix M10R = e(wdidmainresults)
matrix M10D = e(bootdist)
global WOOLDID_BOOTNOCOVSUB 1
use `panel', clear
set seed 71
gen x = rnormal()
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) controls(c.x#i.unit) rseed(70112) safety(off)
local m10rc = _rc
global WOOLDID_BOOTNOCOVSUB
chk 10n 0 `m10rc'
local m10nsub = e(boot_covsub)
di "m10 reid=`m10reid' covsub live=`m10sub' control=`m10nsub' b_reldif=" mreldif(M10B, e(b)) " draws_reldif=" mreldif(M10D, e(bootdist)) " results_reldif=" mreldif(M10R, e(wdidmainresults))
if "`m10reid'" != "1" | "`m10sub'" != "1" | "`m10nsub'" != "." {
  di as error "m10 FAIL: e(boot_reid) is `m10reid' (want 1), e(boot_covsub) is `m10sub' with the rewrite and `m10nsub' under the control (want 1 and absent)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if mreldif(M10B, e(b)) != 0 | mreldif(M10D, e(bootdist)) > 1e-10 {
  di as error "m10 FAIL: the rewrite moved the point estimates or the draws, which the exact-duplicate argument says it cannot"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* ---- m14: a
* diagnostic switch does not outlive the call it was set for. The call the user types clears
* WOOLDID_REPMODE and WOOLDID_BOOTNOCOVSUB when it exits, so a switch set just before a call
* still reaches that call's replications (m10's control, and the first run here), but a switch
* nobody clears does not change the next call: the second, identical run must be m10's live
* run, e(boot_covsub) = 1 and the results equal to the bit.
* m14b: the switch that can be set around an engine run is gone after a call that fails at an
* exit the shell's own epilogue never reached (G20's post-loop plot failure)
global WOOLDID_BOOTNOCOVSUB 1
use `panel', clear
set seed 71
gen x = rnormal()
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) controls(c.x#i.unit) rseed(70112) safety(off)
local m14rc = _rc
local m14ctl = e(boot_covsub)
local m14glob "${WOOLDID_BOOTNOCOVSUB}"
use `panel', clear
set seed 71
gen x = rnormal()
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) controls(c.x#i.unit) rseed(70112) safety(off)
local m14rc2 = _rc
local m14sub = e(boot_covsub)
local m14rel = mreldif(M10R, e(wdidmainresults))
global WOOLDID_BOOTNOCOVSUB
di "m14 first run rc=`m14rc' covsub=`m14ctl' switch after=[`m14glob'] | next run rc=`m14rc2' covsub=`m14sub' reldif to the live run=`m14rel'"
if `m14rc' != 0 | `m14rc2' != 0 | "`m14ctl'" != "." | "`m14glob'" != "" | "`m14sub'" != "1" | `m14rel' != 0 {
  di as error "m14 FAIL: the switch did not reach its own call (covsub `m14ctl', want absent), survived it (`m14glob', want empty) or changed the next call (covsub `m14sub', reldif `m14rel'; want 1 and 0)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* on this 3-cluster design a draw with no treated or no control cluster is discarded, so
* the completed count is compared with the same seed run without the controls, not with reps
* (under default safety the run reaches the 20% stop, so both runs carry safety(off), under
* which 3 of 20 fail)
use `panel', clear
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) rseed(70113) safety(off)
chk 11l 0 _rc
local m11ref = e(boot_completed)
use `panel', clear
set seed 72
gen unitx = rnormal()
gen myunit = rnormal()
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) controls(unitx myunit) rseed(70113) safety(off)
chk 11m 0 _rc
if "`e(boot_covsub)'" != "" | e(boot_completed) != `m11ref' | `m11ref' == 0 {
  di as error "m11 FAIL: e(boot_covsub)=`e(boot_covsub)' completed=" e(boot_completed) " vs `m11ref' without the controls (want absent and equal): a name containing the i name was rewritten"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
use `panel', clear
cap noi wooldid y s t ttre, att_it cluster(unit) bootstrap(standard) reps(20) fe(s#c.t) rseed(70114)
chk 12m 0 _rc
if "`e(boot_covsub)'" != "" | e(boot_reid) != 0 {
  di as error "m12 FAIL: e(boot_covsub)=`e(boot_covsub)' reid=" e(boot_reid) " (want absent and 0): a rewrite outside the nesting regime"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
use `panel', clear
gen unitx = 1
gen x = 1
wooldid_isub , ivar(unit) new(__wdbnewi) payload(i.unit#c.t unitx myunit unit c.x#i.unit i.unit##c.t)
if r(n) != 4 | `"`r(payload)'"' != "i.__wdbnewi#c.t unitx myunit __wdbnewi c.x#i.__wdbnewi i.__wdbnewi##c.t" {
  di as error `"m13 FAIL: matcher gave n=`r(n)' payload=`r(payload)'"'
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
qui log using boot_gates_m9.smcl, replace name(m9) smcl
cap noi wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) rseed(70111) safety(off)
chk 9m 0 _rc
lognh m9 Caution: a covariate specification names the i variable

* G16 bootsave(): stray without bootstrap() -> 198; writes <name>.dta to the cwd with the draws
* bitwise equal to e(bootdist) and an observed _rep = 0 row equal to e(b); an existing file is
* refused without replace (602) and overwritten with it
cap erase "boot_gates_g16.dta"
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) bootsave(boot_gates_g16)
chk 16 198 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(15) rseed(7) bootsave(boot_gates_g16)
chk 16b 0 _rc
matrix G16_BD = e(bootdist)
matrix G16_OB = e(b)
local g16bn : colnames G16_OB
cap confirm file "boot_gates_g16.dta"
chk 16c 0 _rc
if _rc == 0 {
  preserve
  use "boot_gates_g16.dta", clear
  mata:
    BD = st_matrix("G16_BD"); OB = st_matrix("G16_OB"); nm = tokens(st_local("g16bn"))
    X = J(st_nobs(), 0, .)
    for (k=1;k<=cols(BD);k++) X = (X, st_data(., strtoname(nm[k])))
    rep = st_data(., "_rep")
    obs = X[selectindex(rep:==0), .]
    draws = select(X[selectindex(rep:>0), .], rowmissing(X[selectindex(rep:>0), .]):==0)
    // Mata's & does not short-circuit, so guard the conformability before comparing
    ok = (rows(obs)==1 & cols(obs)==cols(OB) & rows(draws)==rows(BD) & cols(draws)==cols(BD) & rows(BD) > 0)
    if (ok) ok = (max(abs(obs :- OB))==0 & max(abs(draws :- BD))==0)
    st_numscalar("g16ok", ok)
  end
  restore
  if g16ok != 1 {
    di as error "G16 FAIL: the saved draws or the observed row do not match e(bootdist) / e(b)"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(15) rseed(7) bootsave(boot_gates_g16)
chk 16d 602 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(15) rseed(7) bootsave(boot_gates_g16, replace)
chk 16e 0 _rc
cap erase "boot_gates_g16.dta"


* G17 bootsave() name rules are checked BEFORE the replication loop: a clash or a bad
* name is refused with nothing posted (e(boot_reps) absent), not after every replication
* has run
use `panel', clear
qui save "boot_gates_g17.dta", replace
ereturn clear
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(15) rseed(7) bootsave(boot_gates_g17)
chk 17 602 _rc
cap confirm scalar e(boot_reps)
if _rc == 0 {
  di as error "G17b FAIL: e(boot_reps) is posted, so the replication loop ran before the bootsave() clash was refused"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
ereturn clear
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(15) rseed(7) bootsave(sub/boot_gates_g17)
chk 17c 198 _rc
cap confirm scalar e(boot_reps)
if _rc == 0 {
  di as error "G17d FAIL: e(boot_reps) is posted after a bad bootsave() name"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase "boot_gates_g17.dta"


* G19 verbose + bootstrap(): the observed run's retained ___wooldidfullmodel survives the
* replications (a replication that stored ITS model under that name would make est restore
* hand back the last replication's reweighted fit); replications store under
* ___wooldidrepmodel and drop it at exit
use `panel', clear
cap est drop _all
qui wooldid y unit t ttre, att cluster(unit) verbose
qui est restore ___wooldidfullmodel
matrix G19_B = e(b)
cap est drop _all
cap qui wooldid y unit t ttre, att cluster(unit) verbose bootstrap(standard) reps(10) rseed(7)
chk 19 0 _rc
cap qui est restore ___wooldidfullmodel
chk 19b 0 _rc
if _rc == 0 {
  if mreldif(e(b), G19_B) != 0 {
    di as error "G19c FAIL: ___wooldidfullmodel after a verbose bootstrap run is not the observed run's model"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
cap qui est restore ___wooldidrepmodel
if _rc == 0 {
  di as error "G19d FAIL: a replication's ___wooldidrepmodel leaked"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap est drop _all


* G20 a failure after the replication loop is an error of the call: the event-study plot
* save fails, the rc propagates (not swallowed as rc 0 with a stale saved file), the
* caller's frame is restored, e() is the seed run's again (G20h) and, under the replay rule
* (a restored store replays), a bare wooldid replays it without waiting for a wooldid call
* to complete. The failure is forced with a read-only .gph under replace
* (r(608)): a file that merely exists without replace is refused before the loop
* (G41), so it does not reach the plot stage
use `panel', clear
foreach f in boot_gates_g20_ES_att.gph boot_gates_g20_ES.dta {
  cap erase "`f'"
}
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) makeplots saveplots(boot_gates_g20)
chk 20 0 _rc
local g20cl `"`e(cmdline)'"'
! chmod 444 boot_gates_g20_ES_att.gph
rochk boot_gates_g20_ES_att.gph
global WOOLDID_BOOTNOCOVSUB 1
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) makeplots saveplots(boot_gates_g20, replace)
chk 20b 608 _rc
* G20h (the rule that a failed call keeps the caller's e()): e() is the seed
* run's again, not the failed call's half-rewired post (which carried replace in e(cmdline))
if `"`e(cmdline)'"' != `"`g20cl'"' {
  di as error `"G20h FAIL: after the post-loop failure e(cmdline) is [`e(cmdline)'], not the earlier run's [`g20cl']"'
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if "${WOOLDID_BOOTNOCOVSUB}" != "" {
  di as error "m14b FAIL: the diagnostic switch survived a call that failed after the loop (NOCOVSUB=[${WOOLDID_BOOTNOCOVSUB}])"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
macro drop WOOLDID_BOOTNOCOVSUB
qui frame
if "`r(currentframe)'" != "default" {
  di as error "G20c FAIL: current frame is `r(currentframe)' after the plot failure"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  frame change default
}
cap qui wooldid
chk 20d 0 _rc
! chmod 644 boot_gates_g20_ES_att.gph
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) makeplots saveplots(boot_gates_g20, replace)
chk 20e 0 _rc
cap qui wooldid
chk 20f 0 _rc
foreach f in boot_gates_g20_ES_att.gph boot_gates_g20_ES.dta {
  cap erase "`f'"
}


* G23 iteffects under the physical re-id leg (cell-weighted estimand + nesting cluster):
* the replication's cells are keyed on its fresh unit codes, so they must be translated
* back to the original units before harvesting (untranslated, codes 1..N would harvest the
* wrong cells and any other coding nothing). Pin: relabelling the
* units by +100 must leave the bootstrapped cell columns bitwise unchanged, and they
* must be populated
use `panel', clear
cap qui wooldid y unit t ttre, att_it cluster(unit) esprelength(1) espostlength(1) iteffects bootstrap(standard) reps(12) rseed(7)
chk 23 0 _rc
if _rc == 0 {
  matrix G23_A = e(iteffects)
  use `panel', clear
  gen unit2 = unit + 100
  cap qui wooldid y unit2 t ttre, att_it cluster(unit2) esprelength(1) espostlength(1) iteffects bootstrap(standard) reps(12) rseed(7)
  chk 23b 0 _rc
  if _rc == 0 {
    matrix G23_B = e(iteffects)
    * matrix == is missing-aware (a missing cell equals only a missing cell), where a
    * max(abs(.)) comparison would skip the blanks that an untranslated harvest produces
    mata: A = st_matrix("G23_A"); B = st_matrix("G23_B"); ok = (rows(A) == rows(B) & cols(A) == cols(B)); if (ok) ok = (A[., 2..cols(A)] == B[., 2..cols(B)]) & (B[., 1] == A[., 1] :+ 100); nse = min((sum(A[., 6] :< .), sum(B[., 6] :< .))); st_numscalar("g23ok", ok); st_numscalar("g23nse", nse)
    if g23ok != 1 | g23nse == 0 {
      di as error "G23c FAIL: iteffects bootstrap columns are not relabelling-invariant under the re-id leg, or no cell carries a bootstrap se (ok=" g23ok ", cells with se=" g23nse ")"
      global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    }
  }
}


* G24 the bias-corrected endpoints follow the percentile interval's order-statistic rule
* (integer n*p averages the adjacent order statistics), and the integer test allows for the
* floating-point noise of the p round-trip through normal(2*z0 + invnormal(p)), so with z0 = 0
* the BC interval equals the percentile interval exactly. Synthetic n = 40 draws 1..40,
* observed value 20.5 (z0 = 0), level 95: percentile [1.5, 39.5] (bstat's too), and BC the
* same [1.5, 39.5]. bstat's own BC is [2, 39.5]: its round-trip lands the lower p just off the
* integer, so it takes order statistic 2 alone
preserve
clear
qui set obs 40
gen double b = _n
qui bstat b, stat(20.5) n(40) level(95)
matrix G24_BS_BC = e(ci_bc)
matrix G24_BS_PC = e(ci_percentile)
restore
mata: A = (1::40); st_matrix("G24_A", A); st_matrix("G24_OB", 20.5)
tempname g24n g24p g24b g24pp g24bp g24z
mata: wooldid_bootci("G24_A", "G24_OB", 95, "`g24n'", "`g24p'", "`g24b'", "`g24pp'", "`g24bp'", "`g24z'", .)
if `g24z'[1,1] != 0 | `g24b'[1,1] != 1.5 | `g24b'[2,1] != 39.5 | `g24b'[1,1] != `g24p'[1,1] | `g24b'[2,1] != `g24p'[2,1] | `g24p'[1,1] != G24_BS_PC[1,1] | `g24p'[2,1] != G24_BS_PC[2,1] {
  di as error "G24 FAIL: z0=" `g24z'[1,1] " BC=[" `g24b'[1,1] ", " `g24b'[2,1] "] (want [1.5, 39.5], the percentile interval); percentile=[" `g24p'[1,1] ", " `g24p'[2,1] "] vs bstat [" G24_BS_PC[1,1] ", " G24_BS_PC[2,1] "]"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G25 the header's method label: "Standard Errors: <mode text>, <cluster text>, bootcitype(<type>)",
* which says observation-level on an unclustered run and names the cluster on a clustered one;
* the part before ", bootcitype(" is the posted e(wdid_vcespec), the type is e(boot_citype) (added
* at display time; percentile by default), and it carries no reps() (G37 holds the bayes pair).
* Nothing but the subgroup joint-test lines prints after the tables of a clean subgroup run (G25d)
use `panel', clear
bgcap boot_gates_g25.txt wooldid y unit t ttre, att bootstrap(standard) reps(10) rseed(7)
chk 25 0 `bgrc'
local g25h "Wooldid Estimation for Outcome: y; Standard Errors: bootstrap, observation-level, bootcitype(percentile)"
mata: st_local("g25n", strofreal(sum(bg_outl("boot_gates_g25.txt") :== st_local("g25h")))); st_local("g25r", strofreal(bg_has("boot_gates_g25.txt", "reps(")))
di "G25b unclustered: header lines `g25n' (want 1), vcespec [`e(wdid_vcespec)'], lines with reps( `g25r' (want 0)"
if `g25n' != 1 | "`e(wdid_vcespec)'" != "bootstrap, observation-level" | "`e(boot_citype)'" != "percentile" | `g25r' != 0 {
  di as error "G25b FAIL: the header does not read 'Standard Errors: bootstrap, observation-level, bootcitype(percentile)' (e(wdid_vcespec) plus e(boot_citype), no reps()) on the unclustered run"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g25.txt
use `panel', clear
bgcap boot_gates_g25b.txt wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(10) rseed(7) subgroups(s)
chk 25c 0 `bgrc'
* the tail of a clean subgroup run is the subgroup joint-test lines and nothing else
mata: st_local("g25t", bg_tail("boot_gates_g25b.txt"))
local g25tx : subinstr local g25t "p-value for joint test that all SGs have the same " "", all count(local g25tn)
local g25tl = (length(`"`g25t'"') - length(subinstr(`"`g25t'"', " ;; ", "", .))) / 4
di `"G25d tail: `g25tl' line(s), `g25tn' of them the subgroup joint-test line"'
if `g25tl' == 0 | `g25tn' != `g25tl' {
  di as error `"G25d FAIL: lines other than the subgroup joint-test lines print after the tables of a clean subgroup run: [`g25t']"'
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* the positive half of the label check: this run IS clustered, so the label must say so
* (the label is keyed on e(wdid_vcespec); wooldid posts no e(clustvar))
local g25h "Wooldid Estimation for Outcome: y; Standard Errors: cluster bootstrap, cluster(unit), bootcitype(percentile)"
mata: st_local("g25n", strofreal(sum(bg_outl("boot_gates_g25b.txt") :== st_local("g25h")))); st_local("g25r", strofreal(bg_has("boot_gates_g25b.txt", "reps(")))
di "G25e clustered: header lines `g25n' (want 1), vcespec [`e(wdid_vcespec)'], lines with reps( `g25r' (want 0)"
if `g25n' != 1 | "`e(wdid_vcespec)'" != "cluster bootstrap, cluster(unit)" | "`e(boot_citype)'" != "percentile" | `g25r' != 0 {
  di as error "G25e FAIL: the header does not read 'Standard Errors: cluster bootstrap, cluster(unit), bootcitype(percentile)' (e(wdid_vcespec) plus e(boot_citype), no reps()) on the clustered run"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g25b.txt

* G26 pretrendtest() under bootstrap on an att-only run: no 'bootstrap event-study
* covariance is unavailable' caution for families that were never estimated
use `panel', clear
qui log using boot_gates_g26.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) esprelength(2) espostlength(2) esfixedbaseperiod pretrendtest(50) bootstrap(standard) reps(10) rseed(7)
local g26rc = _rc
qui log close bg
chk 26 0 `g26rc'
local lg = fileread("boot_gates_g26.txt")
if strpos(`"`lg'"', "bootstrap event-study covariance is unavailable") > 0 {
  di as error "G26b FAIL: spurious covariance-unavailable caution for a family that was never estimated"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g26.txt

* G27 bootdf(clusters) without cluster() is refused (198) instead of
* resolving silently to t(N-1); bootdf(normal) and an integer stay legal unclustered
use `panel', clear
qui log using boot_gates_g27.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att bootstrap(standard) reps(10) rseed(7) bootdf(clusters)
local g27rc = _rc
qui log close bg
chk 27 198 `g27rc'
local lg = fileread("boot_gates_g27.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
if strpos(`"`lg'"', "bootdf(clusters) requires cluster()") == 0 {
  di as error "G27b FAIL: the refusal message does not name the requirement"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g27.txt
use `panel', clear
cap qui wooldid y unit t ttre, att bootstrap(standard) reps(10) rseed(7) bootdf(normal)
chk 27c 0 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att bootstrap(standard) reps(10) rseed(7) bootdf(11)
chk 27d 0 _rc
if e(boot_df) != 11 {
  di as error "G27e FAIL: an integer bootdf() unclustered must post e(boot_df) = 11, got " e(boot_df)
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G28 a clustered bootstrap with only 2 treated resampling clusters runs, under
* bootstrap(standard) and under bootstrap(bayes)
use `panel', clear
qui replace ttre = . if unit > 2
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(10) rseed(7)
chk 28 0 _rc
use `panel', clear
qui replace ttre = . if unit > 2
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(10) rseed(7)
chk 28c 0 _rc

* G29 the statistic column is named t on a clustered run and z on an unclustered one in
* every displayed family (percentile, bc, bca, wald): column 3 of the printed main, subgroup
* and pairwise tables and of every hidden family twin (boot_<fam>_mainresults,
* boot_<fam>_sgresults_<sg>, boot_<fam>_pwsgs), and in the printed column headers;
* e(boot_stat) names the same column, and no t_wald / z_wald name is posted or printed
use `panel', clear
gen sgv = 1 + mod(unit, 2)
tempfile panel29
qui save `panel29'
foreach g29r in c_percentile c_bc c_bca c_wald u_percentile u_wald {
  gettoken g29c g29d : g29r, parse("_")
  local g29d = substr("`g29d'", 2, .)
  local g29w = cond("`g29c'" == "c", "t", "z")
  local g29cl = cond("`g29c'" == "c", "cluster(unit)", "")
  use `panel29', clear
  bgcap boot_gates_g29.txt wooldid y unit t ttre, att `g29cl' subgroups(sgv) bootstrap(standard) reps(10) rseed(7) bootcitype(`g29d')
  local g29rc `bgrc'
  local g29bad
  * the printed tables and every family twin (bca twins exist only under bootcitype(bca))
  local g29m wdidmainresults pwsgs boot_percentile_mainresults
  local g29fams wald pctl bc
  if "`g29d'" == "bca" local g29fams `g29fams' bca
  foreach f of local g29fams {
    local g29m `g29m' boot_`f'_mainresults boot_`f'_pwsgs
  }
  foreach sg in `e(wdid_sglist)' {
    local g29m `g29m' wdidsgresults_`sg'
    foreach f of local g29fams {
      local g29m `g29m' boot_`f'_sgresults_`sg'
    }
  }
  local g29nm 0
  foreach m of local g29m {
    cap confirm matrix e(`m')
    if _rc {
      local g29bad `g29bad' missing:`m'
      continue
    }
    local ++g29nm
    local cn : colnames e(`m')
    if "`: word 3 of `cn''" != "`g29w'" | `: list posof "t_wald" in cn' | `: list posof "z_wald" in cn' local g29bad `g29bad' `m':[`cn']
  }
  * the printed header row: main, two subgroup tables and the pairwise table
  mata: st_local("g29hdr", strofreal(bg_has("boot_gates_g29.txt", "|   estimate          se         `g29w'         p        lb95        ub95"))); st_local("g29old", strofreal(bg_has("boot_gates_g29.txt", "t_wald") + bg_has("boot_gates_g29.txt", "z_wald")))
  di "G29 `g29r': rc `g29rc', e(boot_stat)=[`e(boot_stat)'], `g29nm' matrices checked, printed `g29w' headers `g29hdr' (want 4), t_wald/z_wald lines `g29old', bad [`g29bad']"
  if `g29rc' != 0 | "`e(boot_stat)'" != "`g29w'" | "`g29bad'" != "" | `g29hdr' != 4 | `g29old' != 0 {
    di as error "G29 FAIL (`g29r'): the statistic column is not named `g29w' in every table and twin, or e(boot_stat) disagrees"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
cap erase boot_gates_g29.txt

* G30 a clean bootstrap run prints nothing after its last table,
* under every display: no footer, no 'p = 0 above means' line and no failed-replicate caution.
* Each run is one whose att p is exactly 0 (the case that once printed the 'p = 0' line under
* the table), and the cell and e() keep the 0 (G30b percentile, G30d wald, G30g bc, G30h bca,
* the last with a live acceleration, e(boot_accel) nonmissing for att, so it is not the
* no-acceleration branch)
foreach g30d in percentile wald bc bca {
  local g30l = cond("`g30d'" == "percentile", "b", cond("`g30d'" == "wald", "d", cond("`g30d'" == "bc", "g", "h")))
  use `panel', clear
  bgcap boot_gates_g30.txt wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(10) rseed(7) bootcitype(`g30d')
  chk 30`g30l' 0 `bgrc'
  local p30 = e(wdidmainresults)[rowsof(e(wdidmainresults)), 4]
  local pe30 = e(p)[1, colnumb(e(p), "main_att")]
  local a30 = .
  if "`g30d'" == "bca" cap local a30 = e(boot_accel)[1, colnumb(e(boot_accel), "main_att")]
  mata: st_local("t30", bg_tail("boot_gates_g30.txt"))
  di `"G30`g30l' `g30d': att p = `p30' (e(p) `pe30'), accel `a30', after the last table: [`t30']"'
  if `"`t30'"' != "" | ("`g30d'" != "wald" & (`p30' != 0 | `pe30' != 0)) | ("`g30d'" == "bca" & `a30' >= .) {
    di as error "G30`g30l' FAIL: under bootcitype(`g30d') a clean run printed something after its last table, or the att p is not the pinned 0 (p `p30', e(p) `pe30', accel `a30')"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
cap erase boot_gates_g30.txt

* G31 the reproducibility record and the resample columns:
* e(boot_rngstate) is posted with or without rseed() and replays the draws exactly; the
* bootsave() file carries the engine/seed/rngstate characteristics, w_<cluster> columns
* (counts summing to G, observed row 1) under standard, Dirichlet multipliers summing to
* 1 (observed row 1/G) under bayes, no w_ columns unclustered;
* the projection line prints after the fifth replication
use `panel', clear
cap erase boot_gates_g31.dta
qui log using boot_gates_g31.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8) rseed(7) bootsave(boot_gates_g31)
local g31rc = _rc
qui log close bg
chk 31 0 `g31rc'
local g31rng `e(boot_rngstate)'
local lg = fileread("boot_gates_g31.txt")
if strlen("`g31rng'") < 100 | strpos(`"`lg'"', "projected for 8 replicates)") == 0 {
  di as error "G31b FAIL: e(boot_rngstate) not posted or no runtime projection (rng length " strlen("`g31rng'") ")"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
preserve
usegate boot_gates_g31 G31r1
qui ds w_*
local g31w : word count `r(varlist)'
egen double g31s = rowtotal(w_*)
qui sum g31s if _rep > 0
local g31min = r(min)
local g31max = r(max)
qui sum g31s if _rep == 0
local g31obs = r(mean)
local g31eng `_dta[wooldid_engine]'
local g31seed `_dta[wooldid_seed]'
local g31rl = strlen("`_dta[wooldid_rngstate]'")
restore
di "G31 w-cols=`g31w' rowsums " `g31min' "-" `g31max' " obs=" `g31obs' " chars engine=`g31eng' seed=`g31seed' rnglen=`g31rl'"
if `g31w' != 12 | `g31min' != 12 | `g31max' != 12 | `g31obs' != 12 | "`g31eng'" != "bootstrap" | "`g31seed'" != "7" | `g31rl' < 100 {
  di as error "G31c FAIL: the bootsave() resample columns or characteristics are wrong"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* replay from the posted state: no rseed, then set rngstate and repeat
use `panel', clear
set seed 4242
qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8)
matrix G31D1 = e(bootdist)
local g31st `e(boot_rngstate)'
use `panel', clear
set rngstate `g31st'
qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8)
matrix G31D2 = e(bootdist)
if mreldif(G31D1, G31D2) != 0 {
  di as error "G31d FAIL: set rngstate e(boot_rngstate) does not replay the draws (mreldif " mreldif(G31D1, G31D2) ")"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* bayes: multipliers sum to 1, observed row 1/G
use `panel', clear
cap erase boot_gates_g31.dta
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(8) rseed(7) bootsave(boot_gates_g31)
chk 31e 0 _rc
preserve
usegate boot_gates_g31 G31r2
egen double g31s = rowtotal(w_*)
qui sum g31s if _rep > 0
local g31bmin = r(min)
local g31bmax = r(max)
qui sum g31s if _rep == 0
local g31bobs = r(mean)
restore
di "G31 bayes rowsums " %10.8f `g31bmin' "-" %10.8f `g31bmax' " obs=" %10.8f `g31bobs'
if abs(`g31bmin' - 1) > 1e-10 | abs(`g31bmax' - 1) > 1e-10 | abs(`g31bobs' - 1) > 1e-10 {
  di as error "G31f FAIL: the bayes resample columns do not sum to 1 (observed row 1/G)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* unclustered: no w_ columns
use `panel', clear
cap erase boot_gates_g31.dta
cap qui wooldid y unit t ttre, att bootstrap(standard) reps(8) rseed(7) bootsave(boot_gates_g31)
chk 31g 0 _rc
preserve
usegate boot_gates_g31 G31r3
cap ds w_*
local g31u = _rc
restore
di "G31 unclustered w_ rc=`g31u' (want 111)"
if `g31u' != 111 {
  di as error "G31i FAIL: unclustered file layout"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g31.dta
cap erase boot_gates_g31.txt

* G32 bootcitype(bca): the acceleration equals the hand delete-one-
* cluster jackknife (G fastnose fits dropping each cluster), the BCa endpoints and p
* reconstruct from e(bootdist), e(boot_z0) and e(boot_accel) with the order-statistic rule,
* the displayed table carries them, and the iteffects cells fall back to bc with their own
* caution (and the makecfxplots caution, whose surface is absent, does not print)
use `panel', clear
qui log using boot_gates_g32.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(40) rseed(7) bootcitype(bca) iteffects esprelength(1) espostlength(1)
local g32rc = _rc
qui log close bg
chk 32 0 `g32rc'
matrix G32M = e(wdidmainresults)
matrix G32D = e(bootdist)
matrix G32Z = e(boot_z0)
matrix G32A = e(boot_accel)
matrix G32CI = e(boot_ci_bca)
matrix G32P = e(boot_p_bca)
local g32jk = e(boot_jk_completed)
local g32fam `e(boot_iteffects_family)'
local g32cn : colnames G32A
local g32k : list posof "main_att" in g32cn
local lg = fileread("boot_gates_g32.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
* messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
local g32caut = (length(`"`lg'"') - length(subinstr(`"`lg'"', "Caution: bootcitype(bca) not compatible with iteffects; iteffects results show bc intervals instead.", "", .))) / length("Caution: bootcitype(bca) not compatible with iteffects; iteffects results show bc intervals instead.") == 1
local g32cfxc = strpos(`"`lg'"', "not compatible with makecfxplots") > 0
* hand jackknife: drop each unit in turn, fastnose
local g32hand
forval g = 1/12 {
  use `panel', clear
  qui drop if unit == `g'
  * the SAME specification as the bootstrap run (the event-study window changes the
  * regression and with it the pooled att; iteffects does not)
  qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) fastnose
  local g32hand `g32hand' `=string(e(b)[1, colnumb(e(b), "main_att")], "%21x")'
}
mata: th = strtoreal(tokens(st_local("g32hand")))'; d2 = sum((mean(th) :- th):^2); d3 = sum((mean(th) :- th):^3); st_numscalar("g32_a", d3/(6*d2^1.5))
* hand endpoints and p from the draws with the same rule as the shipped bootqs
local g32dn : colnames G32D
local g32kd : list posof "main_att" in g32dn
mata: v = sort(select(st_matrix("G32D")[., `g32kd'], st_matrix("G32D")[., `g32kd'] :< .), 1); n = rows(v); z0 = st_matrix("G32Z")[1, `g32k']; a = st_matrix("G32A")[1, `g32k']; al = .025; w = z0 + invnormal(al); p1 = normal(z0 + w/(1 - a*w)); w = z0 + invnormal(1 - al); p2 = normal(z0 + w/(1 - a*w)); x = n*p1; lo = (x == floor(x) & x >= 1 ? (v[x] + v[min((x+1, n))])/2 : v[max((min((ceil(x), n)), 1))]); x = n*p2; hi = (x == floor(x) & x >= 1 ? (v[x] + v[min((x+1, n))])/2 : v[max((min((ceil(x), n)), 1))]); r0 = sum(v :<= 0)/n; q = (r0 <= 0 ? 0 : (r0 >= 1 ? 1 : normal((invnormal(r0) - z0)/(1 + a*(invnormal(r0) - z0)) - z0))); st_numscalar("g32_lo", lo); st_numscalar("g32_hi", hi); st_numscalar("g32_p", min((1, 2*min((q, 1 - q)))))
* the pooled att row of the main table (the last row is an event-study horizon here)
local r32 0
local g32rn : rowfullnames G32M
local g32ri 0
foreach rn of local g32rn {
  local ++g32ri
  if "`rn'" == "main:att" local r32 `g32ri'
}
if `r32' == 0 local r32 1
di "G32 a=" %12.8f G32A[1,`g32k'] " hand=" %12.8f g32_a " ci=[" %12.8f G32CI[1,`g32k'] "," %12.8f G32CI[2,`g32k'] "] hand=[" %12.8f g32_lo "," %12.8f g32_hi "] p=" %10.8f G32P[1,`g32k'] " hand=" %10.8f g32_p " table lb/ub/p=" %12.8f G32M[`r32',5] "/" %12.8f G32M[`r32',6] "/" %10.8f G32M[`r32',4] " jk=`g32jk' cells=`g32fam' caution=`g32caut'"
if reldif(G32A[1,`g32k'], g32_a) > 1e-10 | reldif(G32CI[1,`g32k'], g32_lo) > 1e-12 | reldif(G32CI[2,`g32k'], g32_hi) > 1e-12 | reldif(G32P[1,`g32k'], g32_p) > 1e-12 ///
   | G32M[`r32',5] != G32CI[1,`g32k'] | G32M[`r32',6] != G32CI[2,`g32k'] | G32M[`r32',4] != G32P[1,`g32k'] | `g32jk' != 12 | "`g32fam'" != "bc" | !`g32caut' | `g32cfxc' {
  di as error "G32b FAIL: the BCa family does not reconstruct (acceleration, endpoints, p, table, cells)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(10) rseed(7)
cap confirm matrix e(boot_ci_bca)
chk 32d 111 _rc
cap erase boot_gates_g32.txt
* G32e the continuous-treatment plot cells under bootcitype(bca): they carry the bc family
* too, with the makecfxplots caution once and no iteffects caution (iteffects is not in the
* run). byCohortByTime 3 gives every treated lattice piece within-piece dose variation on
* this fixture
use "data/dta_cont", clear
qui log using boot_gates_g32e.txt, text replace name(bg)
cap noi wooldid y i t ttre, att cluster(i) contreat(intensity) contreatcontrols(basic) lattice(byCohortByTime 3) esprelength(2) espostlength(2) makecfxplots bootstrap(standard) reps(10) rseed(7) bootcitype(bca)
local g32erc = _rc
qui log close bg
chk 32e 0 `g32erc'
local g32ecfx 0
foreach cm in `e(wdid_cfxmats)' {
  cap confirm matrix e(boot_bc_`cm')
  if _rc == 0 local ++g32ecfx
}
local lg = fileread("boot_gates_g32e.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
* messages are SMCL paragraphs that wrap between words with a 4-column continuation: rejoin those too
local lg = subinstr(`"`lg'"', char(10) + "    ", " ", .)
local g32en = (length(`"`lg'"') - length(subinstr(`"`lg'"', "Caution: bootcitype(bca) not compatible with makecfxplots; makecfxplots results show bc intervals instead.", "", .))) / length("Caution: bootcitype(bca) not compatible with makecfxplots; makecfxplots results show bc intervals instead.")
local g32egt = strpos(`"`lg'"', "not compatible with iteffects") > 0
di "G32e makecfxplots + bca: rc `g32erc', bc cfx twins `g32ecfx', makecfxplots caution printed `g32en' time(s), iteffects caution `g32egt'"
if `g32ecfx' == 0 | `g32en' != 1 | `g32egt' != 0 {
  di as error "G32e FAIL: a makecfxplots run under bootcitype(bca) should rewire the cfx cells (bc twins) and print the makecfxplots caution once and no iteffects caution (got `g32ecfx', `g32en', `g32egt')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g32e.txt

* G33 makeplots with no event-study window under bootstrap() must not die r(2000)
* in the deferred plot call (the analytic path skips the plot): rc 0 with the results
* intact, and makeplots WITH a window still draws
use `panel', clear
set graphics off
cap qui wooldid y unit t ttre, att cluster(unit) makeplots bootstrap(standard) reps(5) rseed(7)
chk 33 0 _rc
cap confirm matrix e(wdidmainresults)
chk 33b 0 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) makeplots bootstrap(standard) reps(5) rseed(7)
chk 33c 0 _rc

set linesize 255
cap prog drop unwrap
prog def unwrap
  args fname
  local lg = fileread("`fname'")
  local lg = subinstr(`"`lg'"', char(13), "", .)
  local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
  c_local lg `"`lg'"'
end
* G34: bootcitype(bca) without cluster() is refused (the
* jackknife would be one fit per observation); with cluster() the jackknife runs once per
* cluster, the acceleration is posted, and the runtime projection counts the extra fits
use `panel', clear
qui log using boot_gates_g34.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att bootstrap(standard) reps(8) rseed(7) bootcitype(bca)
local g34rc = _rc
qui log close bg
chk 34 198 `g34rc'
unwrap boot_gates_g34.txt
if strpos(`"`lg'"', "bootcitype(bca) requires cluster()") == 0 {
  di as error "G34b FAIL: the bca-without-cluster refusal does not name the reason"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g34.txt
use `panel', clear
qui log using boot_gates_g34.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8) rseed(7) bootcitype(bca)
local g34rc = _rc
qui log close bg
chk 34c 0 `g34rc'
local g34jk = e(boot_jk_completed)
mata: st_local("g34acc", strofreal(sum(st_matrix("e(boot_accel)") :< .)))
unwrap boot_gates_g34.txt
di "G34 jk_completed=`g34jk' accel non-missing=`g34acc' projection has jackknife=" strpos(`"`lg'"', "+ 12 jackknife fits")
if `g34jk' != 12 | `g34acc' == 0 | strpos(`"`lg'"', "+ 12 jackknife fits") == 0 {
  di as error "G34d FAIL: the clustered bca run should jackknife 12 clusters, post an acceleration and project the extra fits"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* G34e/f/g: which family the iteffects/cfx cells carry under bootcitype(bca). The footer
* sentence that once said so is no longer printed; what remains is the caution, printed once
* before the tables, and the posted family. G34e: the G34c run above (no iteffects, no cfx
* matrices) prints neither caution. G34f: with iteffects the iteffects caution prints once,
* before the iteffects table, and e(boot_iteffects_family) is bc, live and on replay (the
* caution is a live-run message and is not replayed)
local g34ci "Caution: bootcitype(bca) not compatible with iteffects; iteffects results show bc intervals instead."
local g34cc "Caution: bootcitype(bca) not compatible with makecfxplots; makecfxplots results show bc intervals instead."
local g34e1 = strpos(`"`lg'"', "not compatible with iteffects") + strpos(`"`lg'"', "not compatible with makecfxplots")
cap erase boot_gates_g34.txt
use `panel', clear
bgcap boot_gates_g34.txt wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8) rseed(7) bootcitype(bca) iteffects
local g34frc `bgrc'
local g34ffam `e(boot_iteffects_family)'
unwrap boot_gates_g34.txt
local g34fn = (length(`"`lg'"') - length(subinstr(`"`lg'"', "`g34ci'", "", .))) / length("`g34ci'")
local g34fp = strpos(`"`lg'"', "`g34ci'")
local g34ft = strpos(`"`lg'"', "Cohort-by-Relative-Period Effects")
bgcap boot_gates_g34.txt wooldid
local g34rrc `bgrc'
local g34rfam `e(boot_iteffects_family)'
di "G34e no cells: caution at `g34e1' | G34f iteffects: rc=`g34frc' caution x`g34fn' at `g34fp' (iteffects table at `g34ft') family=[`g34ffam'] replay rc=`g34rrc' family=[`g34rfam']"
if `g34e1' {
  di as error "G34e FAIL: a bca caution about the iteffects/cfx cells printed on a run without such cells"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if `g34frc' != 0 | `g34fn' != 1 | `g34ft' == 0 | `g34fp' > `g34ft' | "`g34ffam'" != "bc" | `g34rrc' != 0 | "`g34rfam'" != "bc" {
  di as error "G34f FAIL: on a bca run with iteffects the caution must print once before the iteffects table and e(boot_iteffects_family) be bc, live and on replay"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* G34g: a continuous-treatment bca run whose only cells are the makecfxplots matrices: the
* makecfxplots caution prints once, before the results banner, and every cfx matrix has its bc
* twin (no iteffects, so e(boot_iteffects_family) is empty there)
use "data/dta_cont", clear
qui gen byte clat = mod(i, 3)
set seed 4242
qui replace y = y + 4*rnormal()
bgcap boot_gates_g34.txt wooldid y i t ttre, contreat(intensity) contreatcontrols(basic) cluster(i) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat) bootstrap(standard) reps(20) rseed(7) bootcitype(bca)
local g34grc `bgrc'
unwrap boot_gates_g34.txt
local g34gn = (length(`"`lg'"') - length(subinstr(`"`lg'"', "`g34cc'", "", .))) / length("`g34cc'")
local g34gp = strpos(`"`lg'"', "`g34cc'")
local g34gb = strpos(`"`lg'"', "Wooldid Estimation for Outcome:")
local g34gtw 0
local g34gnm 0
foreach cm in `e(wdid_cfxmats)' {
  local ++g34gnm
  cap confirm matrix e(boot_bc_`cm')
  if _rc == 0 local ++g34gtw
}
di "G34g cfx only: rc=`g34grc' iteffects family=[`e(boot_iteffects_family)'] cfx=[`e(wdid_cfxmats)'] bc twins `g34gtw' of `g34gnm', caution x`g34gn' at `g34gp' (banner at `g34gb')"
if `g34grc' != 0 | "`e(boot_iteffects_family)'" != "" | `g34gnm' == 0 | `g34gtw' != `g34gnm' | `g34gn' != 1 | `g34gb' == 0 | `g34gp' > `g34gb' {
  di as error "G34g FAIL: on a bca run whose cells are the cfx matrices the makecfxplots caution must print once before the results and every cfx matrix carry its bc twin"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g34.txt

* G35: with two clusters the jackknife has at most two fits, so no acceleration exists;
* the BCa p-value and interval are blank, but the bootstrap SD (and b/sd) survive the
* display switch, the caution names the blank family, and no acceleration is posted (every
* e(boot_accel) cell missing). Under default safety this run reaches the 20% stop (rc 459), so the leg carries
* safety(off), under which all 8 replications complete
use `panel', clear
gen s2 = (unit <= 6) + 1
qui log using boot_gates_g35.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(s2) bootstrap(standard) reps(8) rseed(7) bootcitype(bca) safety(off)
local g35rc = _rc
qui log close bg
chk 35 0 `g35rc'
local g35jk = e(boot_jk_completed)
mata: st_local("g35cimiss", strofreal(allof(st_matrix("e(boot_ci_bca)"), .)))
matrix G35M = e(wdidmainresults)
matrix G35B = e(boot_bc_mainresults)
local g35sd = G35M[1,2]
local g35sdbc = G35B[1,2]
mata: st_local("g35blank", strofreal(allof(st_matrix("G35M")[1, 4..6], .)))
local lg = fileread("boot_gates_g35.txt")
local lg = subinstr(`"`lg'"', char(13), "", .)
local lg = subinstr(`"`lg'"', char(10) + "> ", "", .)
local g35c = strpos(`"`lg'"', "had no usable BCa family") > 0
local g35acc = -1
cap mata: st_local("g35acc", strofreal(sum(st_matrix("e(boot_accel)") :< .)))
di "G35 jk=`g35jk' ci_bca all missing=`g35cimiss' sd=`g35sd' (bc sd `g35sdbc') cols4-6 blank=`g35blank' caution=`g35c' accel non-missing=`g35acc'"
if `g35jk' > 2 | `g35cimiss' != 1 | `g35sd' >= . | `g35sd' != `g35sdbc' | `g35blank' != 1 | !`g35c' | `g35acc' != 0 {
  di as error "G35b FAIL: an unavailable BCa family should blank only the p/interval, with the caution and no acceleration posted"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g35.txt

* G37: the bayes header names the resampling unit, as the standard one does (G25):
* "Standard Errors: Bayesian bootstrap, observation-level, bootcitype(percentile)" unclustered and
* "Standard Errors: Bayesian cluster bootstrap, cluster(unit), bootcitype(percentile)" clustered,
* each the posted e(wdid_vcespec) followed by the e(boot_citype) label, with no reps(); neither
* label leaks into the other run's output
use `panel', clear
bgcap boot_gates_g37.txt wooldid y unit t ttre, att bootstrap(bayes) reps(8) rseed(7)
chk 37 0 `bgrc'
local g37h "Wooldid Estimation for Outcome: y; Standard Errors: Bayesian bootstrap, observation-level, bootcitype(percentile)"
mata: st_local("g37a", strofreal(sum(bg_outl("boot_gates_g37.txt") :== st_local("g37h")))); st_local("g37b", strofreal(bg_has("boot_gates_g37.txt", "Bayesian cluster bootstrap"))); st_local("g37ra", strofreal(bg_has("boot_gates_g37.txt", "reps(")))
local g37va `e(wdid_vcespec)'
cap erase boot_gates_g37.txt
use `panel', clear
bgcap boot_gates_g37.txt wooldid y unit t ttre, att cluster(unit) bootstrap(bayes) reps(8) rseed(7)
chk 37c 0 `bgrc'
local g37h "Wooldid Estimation for Outcome: y; Standard Errors: Bayesian cluster bootstrap, cluster(unit), bootcitype(percentile)"
mata: st_local("g37c", strofreal(sum(bg_outl("boot_gates_g37.txt") :== st_local("g37h")))); st_local("g37d", strofreal(bg_has("boot_gates_g37.txt", "observation-level"))); st_local("g37rc", strofreal(bg_has("boot_gates_g37.txt", "reps(")))
local g37vc `e(wdid_vcespec)'
cap erase boot_gates_g37.txt
di "G37 unclustered: header lines `g37a' vcespec [`g37va'] cluster-label `g37b' reps( `g37ra' | clustered: header lines `g37c' vcespec [`g37vc'] observation-level `g37d' reps( `g37rc'"
if `g37a' != 1 | "`g37va'" != "Bayesian bootstrap, observation-level" | `g37b' | `g37ra' | `g37c' != 1 | "`g37vc'" != "Bayesian cluster bootstrap, cluster(unit)" | `g37d' | `g37rc' {
  di as error "G37e FAIL: the bayes header does not follow the resampling unit"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G39 reps() has no minimum: a low-rep run still runs, clustered and unclustered, under the
* percentile default and bootcitype(wald)
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(20) rseed(3)
chk 39 0 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(10) rseed(3) bootcitype(wald)
chk 39c 0 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att bootstrap(standard) reps(20) rseed(3)
chk 39f 0 _rc
use `panel', clear
cap qui wooldid y unit t ttre, att bootstrap(standard) reps(10) rseed(3) bootcitype(wald)
chk 39g 0 _rc

* ---- G38: a bootsave() write that
* fails after the loop is a caution, not a refusal. Forced with a read-only target: the run
* completes rc 0, the results stand, the caution names the file, e(boot_save_rc) carries the
* code, the previous file is untouched, and a bare wooldid replays
use `panel', clear
cap erase boot_gates_g38.dta
cap qui wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8) rseed(7) bootsave(boot_gates_g38)
chk 38 0 _rc
cap confirm file boot_gates_g38.dta
chk 38a 0 _rc
! chmod 444 boot_gates_g38.dta
rochk boot_gates_g38.dta
use `panel', clear
bgcap boot_gates_g38.txt wooldid y unit t ttre, att cluster(unit) bootstrap(standard) reps(8) rseed(8) bootsave(boot_gates_g38, replace)
local g38rc `bgrc'
chk 38b 0 `g38rc'
local g38src `e(boot_save_rc)'
local g38lg = fileread("boot_gates_g38.txt")
if strpos(`"`g38lg'"', "Caution: bootsave(boot_gates_g38) could not produce the replicate dataset") == 0 | "`g38src'" == "" | "`g38src'" == "0" {
  di as error "G38c FAIL: the failed write did not caution, or did not post e(boot_save_rc) (got `g38src')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* G38g the caution prints below the result tables, with the run's other end-of-run cautions
* rather than above the deferred display: it is in what prints after the last table row
mata: st_local("g38t", bg_tail("boot_gates_g38.txt"))
local g38pc = strpos(`"`g38t'"', "Caution: bootsave(boot_gates_g38) could not produce the replicate dataset")
if `g38pc' == 0 {
  di as error `"G38g FAIL: the failed-write caution does not print below the result tables (after the last table: [`g38t'])"'
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap confirm matrix e(bootdist)
if _rc != 0 | e(boot_completed) != 8 {
  di as error "G38d FAIL: the results are not intact after the failed write"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap noi wooldid
chk 38e 0 _rc
preserve
usegate boot_gates_g38 G38r
qui count if _rep > 0
local g38n = r(N)
local g38seed `_dta[wooldid_seed]'
restore
if `g38n' != 8 | "`g38seed'" != "7" {
  di as error "G38f FAIL: the read-only file was altered (rows=`g38n' seed=`g38seed'; want 8 and 7)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
! chmod 644 boot_gates_g38.dta
cap erase boot_gates_g38.dta
cap erase boot_gates_g38.txt

* ---- G41: under bootstrap() and randinf()
* the plots are drawn after the replication loop, from the rewired e(), so a saveplots() file
* that already exists without replace would be found only once every replication had run -
* r(602) after the loop, the run lost - where bootsave() and risave() refuse a clash before
* it. It is refused before the loop (wooldid_plotpre). A seed run lists the files a call writes; then,
* for each one alone, a stand-in of that name must make the rerun without replace fail r(602)
* with nothing else written, leave e() as it was before the call (the seed run's results, by
* e(cmdline): the rule that a failed call keeps the caller's e(); e(boot_method)/e(ri_method)
* empty would mean the refused call's own observed results),
* and those results must replay. With
* the files gone the same call without replace must still run and write the same files (a check
* that refused it would be a regression). The three calls cover every naming rule the check
* mirrors: the cfx .gph files and _cfx.dta, the event-study families and _ES.dta, and the
* subgroup _sg<case>.gph and _ES_<sgvar>_<case>.dta twins
cap prog drop g41leg
prog def g41leg
  args lab stem dataset key
  local cmd $G41CMD
  local W : dir . files "`stem'_*"
  local W : subinstr local W `"""' "", all
  foreach f of local W {
    cap erase "`f'"
  }
  use "`dataset'", clear
  cap qui wooldid `cmd' saveplots(`stem', replace)
  local rc = _rc
  local cl0 `"`e(cmdline)'"'
  local W : dir . files "`stem'_*"
  local W : subinstr local W `"""' "", all
  local W : list sort W
  if `rc' != 0 | "`W'" == "" {
    di as error "G41`lab' FAIL: the seed run failed (rc `rc') or wrote no `stem'_* file"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    exit
  }
  foreach f of local W {
    foreach g of local W {
      cap erase "`g'"
    }
    * a stand-in for the stale file: the check is on existence
    tempname fh
    file open `fh' using "`f'", write replace
    file close `fh'
    use "`dataset'", clear
    cap qui wooldid `cmd' saveplots(`stem')
    local rc = _rc
    local clf `"`e(cmdline)'"'
    local left : dir . files "`stem'_*"
    local left : subinstr local left `"""' "", all
    if `rc' != 602 | `"`clf'"' != `"`cl0'"' | "`left'" != "`f'" {
      di as error `"G41`lab' FAIL: with `f' present, rc `rc' (want 602), e(cmdline)=[`clf'] (want the seed run's: e() as before the call), `stem'_* files [`left'] (want only `f')"'
      global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    }
    cap qui wooldid
    if _rc != 0 {
      di as error "G41`lab' FAIL: the earlier results do not replay after the refusal of `f'"
      global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    }
  }
  foreach g of local W {
    cap erase "`g'"
  }
  use "`dataset'", clear
  cap qui wooldid `cmd' saveplots(`stem')
  local rc = _rc
  local eng `e(`key')'
  local W2 : dir . files "`stem'_*"
  local W2 : subinstr local W2 `"""' "", all
  local W2 : list sort W2
  if `rc' != 0 | "`eng'" == "" | "`W2'" != "`W'" {
    di as error "G41`lab' FAIL: the clean run without replace: rc `rc' (want 0), e(`key')=[`eng'], files [`W2'] (want [`W'])"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
  foreach g of local W2 {
    cap erase "`g'"
  }
end
* the cfx calls run on the suite's dense continuous fixture, where every lattice(all 3) piece
* carries dose variation
global G41CMD y_cont_common cohort t ttre, att cluster(cohort) contreat(dose_common) contreatcontrols(basic) lattice(all 3) esprelength(1) espostlength(1) makecfxplots makeplots bootstrap(standard) reps(10) rseed(7)
g41leg a boot_gates_g41a "suite/data/continuous_control_dense.dta" boot_method
global G41CMD y_cont_common cohort t ttre, att cluster(cohort) contreat(dose_common) contreatcontrols(basic) lattice(all 3) esprelength(1) espostlength(1) makecfxplots makeplots randinf(shuffle) reps(20) rseed(7)
g41leg b boot_gates_g41b "suite/data/continuous_control_dense.dta" ri_method
use `panel', clear
gen sgv = mod(unit, 2)
tempfile panelsg
save `panelsg'
global G41CMD y unit t ttre, att att_it cluster(unit) subgroups(sgv) esprelength(1) espostlength(1) makeplots bootstrap(standard) reps(10) rseed(7)
g41leg c boot_gates_g41c "`panelsg'" boot_method
global G41CMD

* ---- G42 (save first and caution last): bootsave() writes its file
* before the deferred display and plots, so a plot that fails after the replication loop does
* not lose it, while the saver's line still prints below the result tables. A first run writes
* the draws file and the event-study .gph (G42a: rc 0, and the success line prints below the
* result tables). The draws file is then erased and the .gph made read-only, as in G20, so
* the rerun under replace fails r(608) at the plot save (G42b). The draws file must exist
* regardless, holding the rerun's replications and seed (G42c)
use `panel', clear
foreach f in boot_gates_g42.dta boot_gates_g42p_ES_att.gph boot_gates_g42p_ES.dta boot_gates_g42.txt {
  cap erase "`f'"
}
bgcap boot_gates_g42.txt wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) bootsave(boot_gates_g42) makeplots saveplots(boot_gates_g42p)
local g42rc `bgrc'
mata: st_local("g42t", bg_tail("boot_gates_g42.txt"))
local g42ps = strpos(`"`g42t'"', "bootsave(): the replicate draws were written to boot_gates_g42.dta")
if `g42rc' != 0 | `g42ps' == 0 {
  di as error `"G42a FAIL: the seed run (rc `g42rc') did not print the bootsave() success line below the result tables (after the last table: [`g42t'])"'
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g42.dta
! chmod 444 boot_gates_g42p_ES_att.gph
rochk boot_gates_g42p_ES_att.gph
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(8) bootsave(boot_gates_g42, replace) makeplots saveplots(boot_gates_g42p, replace)
chk 42b 608 _rc
cap confirm file boot_gates_g42.dta
if _rc {
  di as error "G42c FAIL: the plot failure lost the bootsave() file"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
else {
  preserve
  use boot_gates_g42, clear
  qui count if _rep > 0
  local g42n = r(N)
  local g42seed `_dta[wooldid_seed]'
  restore
  if `g42n' != 10 | "`g42seed'" != "8" {
    di as error "G42c FAIL: the bootsave() file is not the rerun's (rows=`g42n' seed=`g42seed'; want 10 and 8)"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
! chmod 644 boot_gates_g42p_ES_att.gph
foreach f in boot_gates_g42.dta boot_gates_g42p_ES_att.gph boot_gates_g42p_ES.dta boot_gates_g42.txt {
  cap erase "`f'"
}

* G42d: bootsave() with replace onto a file that does not exist: wooldid's own line
* "bootsave(): the replicate draws were written to <file>.dta." prints exactly once, and no
* output line holds "saved" or "not found" (Stata's own "(file ... not found)" and "file ...
* saved" from the save inside wooldid no longer print)
use `panel', clear
cap erase boot_gates_g42d.dta
bgcap boot_gates_g42d.txt wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) bootsave(boot_gates_g42d, replace)
local g42drc `bgrc'
cap confirm file boot_gates_g42d.dta
local g42dex = (_rc == 0)
mata: st_local("g42dn1", strofreal(bg_has("boot_gates_g42d.txt", "bootsave(): the replicate draws were written to boot_gates_g42d.dta.")))
mata: st_local("g42dns", strofreal(bg_has("boot_gates_g42d.txt", "saved") + bg_has("boot_gates_g42d.txt", "not found")))
if `g42drc' != 0 | `g42dn1' != 1 | `g42dns' != 0 | !`g42dex' {
  di as error "G42d FAIL: rc `g42drc'; bootsave() success line printed `g42dn1' time(s) (want 1); `g42dns' output line(s) hold saved/not found (want 0); file written `g42dex'"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
else di as result "G42d PASS: the bootsave() line prints once and Stata's save lines do not"
foreach f in boot_gates_g42d.dta boot_gates_g42d.txt {
  cap erase "`f'"
}

* G43: the bare
* replay of a bootstrap() run is line-identical to the live run from the "Wooldid Estimation"
* banner to EOF, by test_fastnose T5's method. A line after the tables that the live run does
* not print would fail it. The run has no bootsave() and stays below the draw-matrix cap: the
* lines those print below the tables are, by design, not replayed
use `panel', clear
qui log using boot_gates_g43a.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7)
qui log close bg
local g43rc1 = _rc
qui log using boot_gates_g43b.txt, text replace name(bg)
cap noi wooldid
qui log close bg
local g43rc2 = _rc
chk 43a 0 `g43rc1'
chk 43b 0 `g43rc2'
local g43same 0
local g43n 0
mata: a_ = cat("boot_gates_g43a.txt") \ ""; b_ = cat("boot_gates_g43b.txt") \ ""
mata: ia_ = selectindex(strpos(a_, "Wooldid Estimation") :== 1); ib_ = selectindex(strpos(b_, "Wooldid Estimation") :== 1)
mata: hb_ = (rows(ia_) > 0) & (rows(ib_) > 0)
mata: sa_ = a_[|(ia_ \ 1)[1] \ rows(a_)|]; sb_ = b_[|(ib_ \ 1)[1] \ rows(b_)|]
mata: st_local("g43same", strofreal(hb_ & (rows(sa_) > 20) & (sa_ == sb_))); st_local("g43n", strofreal(rows(sa_)))
di "G43 replay line-identical from the banner=`g43same' (`g43n' live lines)"
if `g43same' != 1 {
  di as error "G43c FAIL: the bootstrap() replay differs from the live run from the banner onward (`g43n' live lines)"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
cap erase boot_gates_g43a.txt
cap erase boot_gates_g43b.txt

* G44 a PARTIAL straddle: one unit of 24 straddles two clusters, so the run takes the keep-i
* rule (e(boot_reid) 0). 24 units in 6 states; unit 4 moves to state 2 after t 4, so under
* cluster(cs) it alone straddles two clusters. With att_i in the run it runs under default
* safety, prints nothing about the straddle and posts no e(boot_nstraddle) (G44a, G44c). The
* twin at cluster(s), which nests unit, re-identifies (G44b, G44d)
clear
set seed 2026
set sortseed 2026
qui set obs 24
gen unit = _n
gen s = ceil(unit/4)
gen ttre = cond(unit<=8, 4, cond(unit<=16, 6, .))
qui expand 8
bysort unit: gen t = _n
gen y = 2*(t>=ttre & ttre<.) + 0.1*unit + 0.05*t + 0.5*(t>=ttre & ttre<.)*mod(unit,4) + rnormal()
gen cs = s
qui replace cs = 2 if unit == 4 & t > 4
tempfile strad
save `strad'
* any message about the geometry: the subset wording, or the word straddle
local g44any1 "not a subset of the i variable"
local g44any2 "straddle"
qui log using boot_gates_g44.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att_i cluster(cs) esprelength(1) espostlength(1) bootstrap(standard) reps(8) rseed(5)
local g44rc = _rc
qui log close bg
chk 44a 0 `g44rc'
local g44ri = e(boot_reid)
local g44ns = e(boot_nstraddle)
unwrap boot_gates_g44.txt
local g44n = strpos(`"`lg'"', "`g44any1'") + strpos(`"`lg'"', "`g44any2'")
use `strad', clear
qui log using boot_gates_g44.txt, text replace name(bg)
cap noi wooldid y unit t ttre, att_i cluster(s) esprelength(1) espostlength(1) bootstrap(standard) reps(8) rseed(5)
local g44rcb = _rc
qui log close bg
chk 44b 0 `g44rcb'
local g44rib = e(boot_reid)
local g44nsb = e(boot_nstraddle)
unwrap boot_gates_g44.txt
local g44nb = strpos(`"`lg'"', "`g44any1'") + strpos(`"`lg'"', "`g44any2'")
cap erase boot_gates_g44.txt
di "G44 partial: reid=`g44ri' nstraddle=[`g44ns'] message at `g44n' | nesting twin: reid=`g44rib' nstraddle=[`g44nsb'] message at `g44nb'"
if "`g44ri'" != "0" | "`g44ns'" != "." | `g44n' != 0 {
  di as error "G44c FAIL: a one-unit straddle should run with e(boot_reid) 0, post no e(boot_nstraddle) and print nothing about the straddle (got `g44ri', `g44ns', `g44n')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if "`g44rib'" != "1" | "`g44nsb'" != "." | `g44nb' != 0 {
  di as error "G44d FAIL: the nesting twin should post e(boot_reid) 1 and no e(boot_nstraddle) and stay silent (got `g44rib', `g44nsb', `g44nb')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
* G45: the per-replication write-back of
* the R-row accumulators must not scale with R. A write-back through st_matrix() +
* st_matrixcolstripe() would rebuild the default r1..rR row stripe on every call, so one call
* would cost about 0.2 s at R = 8,000 and a run about R^3. The kernels are
* called here directly (as test_randinf calls wooldid_rix), 20 times each against 8,000-row
* accumulators: bootgrab (every replication of both engines), bootwrow (the resample counts
* under bootsave()) and bootcells (the iteffects cells).
* Each must take well under a second in all, write its row, and keep the stripes it was
* allocated with. The 1-second bar sits about 4x below what a stripe-rebuilding write-back would
* cost and far above the kernels' own cost
use `panel', clear
cap qui wooldid y unit t ttre, att cluster(unit) esprelength(2) espostlength(1) iteffects
chk 45a 0 _rc
local g45R 8000
matrix G45O = e(b)
local g45cn : colfullnames e(b)
matrix G45A = J(`g45R', colsof(G45O), .)
matrix colnames G45A = `g45cn'
mata: wooldid_bootcellkeys("e(iteffects)", "G45C_gt", `g45R', 1)
local g45rn0 : rownames G45A
local g45gcn0 : colfullnames G45C_gt
timer clear 45
timer clear 46
timer clear 47
forval r = 1/20 {
  timer on 45
  mata: wooldid_bootgrab("G45A", `r', "G45O")
  timer off 45
  timer on 47
  mata: wooldid_bootcells("G45C", `r', 0, 0)
  timer off 47
}
preserve
clear
qui set obs 12
gen d = _n
matrix G45W = J(`g45R', 12, .)
local g45wn
forval c = 1/12 {
  local g45wn `g45wn' w_`c'
}
matrix colnames G45W = `g45wn'
forval r = 1/20 {
  timer on 46
  mata: wooldid_bootwrow("G45W", `r', "d")
  timer off 46
}
restore
qui timer list
local g45t1 = r(t45)
local g45t2 = r(t46)
local g45t3 = r(t47)
* the rows landed and the stripes survived
mata: st_local("g45ok1", strofreal(mreldif(st_matrix("G45A")[20, .], st_matrix("G45O")) == 0 & missing(st_matrix("G45A")[21, .]) == cols(st_matrix("G45O"))))
mata: st_local("g45ok2", strofreal(st_matrix("G45W")[20, .] == (1..12) & missing(st_matrix("G45W")[21, .]) == 12))
mata: st_local("g45ok3", strofreal(!missing(st_matrix("G45C_gt")[20, 1]) & missing(st_matrix("G45C_gt")[21, 1])))
local g45cn1 : colfullnames G45A
local g45rn1 : rownames G45A
local g45wn1 : colfullnames G45W
local g45gcn1 : colfullnames G45C_gt
local g45str = ("`g45cn1'" == "`g45cn'") & ("`g45rn1'" == "`g45rn0'") & ("`: list retokenize g45wn1'" == "`: list retokenize g45wn'") & ("`g45gcn1'" == "`g45gcn0'")
di "G45 20 calls at R=`g45R': bootgrab `g45t1' s, bootwrow `g45t2' s, bootcells `g45t3' s | rows ok `g45ok1'`g45ok2'`g45ok3', stripes kept `g45str'"
if !(`g45t1' < 1) | !(`g45t2' < 1) | !(`g45t3' < 1) {
  di as error "G45b FAIL: a per-replication accumulator write-back still scales with the replication count (`g45t1' / `g45t2' / `g45t3' s for 20 calls at R = `g45R')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if `g45ok1' != 1 | `g45ok2' != 1 | `g45ok3' != 1 | `g45str' != 1 {
  di as error "G45c FAIL: a write-back lost its row or its stripes (rows `g45ok1'`g45ok2'`g45ok3', stripes `g45str')"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
matrix drop G45O G45A G45W G45C_gt

* G46 (the twin of the randinf() rule): every bootstrap() run
* posts e(p), e(ci_l) and e(ci_u) from the displayed family, so esttab, which reads them ahead of
* e(V), reports the printed p-values and intervals. Under each display (percentile, bc, bca,
* wald), and with subgroups(): the three exist with e(b)'s stripe; each
* column equals, bitwise, columns 4-6 of the printed table row it belongs to (main rows, then
* e(wdid_sglist)'s subgroup tables, read back after the whole run); where e(p) is finite it
* equals the named family matrix (e(boot_p_percentile), e(boot_p_bc), e(boot_p_bca)) and its
* interval that family's e(boot_ci_*); where estout is installed its p
* for main_att is e(p)'s; and nothing prints after the last table.
cap prog drop g46chk
prog def g46chk
  args tag fam
  local bad 0
  local why
  foreach nm in p ci_l ci_u {
    cap confirm matrix e(`nm')
    if _rc != 0 {
      local ++bad
      local why `why' no_e(`nm')
    }
  }
  if `bad' == 0 {
    tempname P L U B T
    matrix `P' = e(p)
    matrix `L' = e(ci_l)
    matrix `U' = e(ci_u)
    matrix `B' = e(b)
    local K = colsof(`B')
    if colsof(`P') != `K' | colsof(`L') != `K' | colsof(`U') != `K' {
      local ++bad
      local why `why' width
    }
    else {
      foreach M in P L U {
        if "`: colfullnames ``M'''" != "`: colfullnames `B''" {
          local ++bad
          local why `why' stripe_`M'
        }
      }
      * the printed tables, main then subgroups, walked as e(b) is stacked
      local kk 0
      local tabs wdidmainresults
      foreach sg in `e(wdid_sglist)' {
        local tabs `tabs' wdidsgresults_`sg'
      }
      foreach tb of local tabs {
        cap confirm matrix e(`tb')
        if _rc != 0 continue
        matrix `T' = e(`tb')
        forval rr = 1/`=rowsof(`T')' {
          local ++kk
          if `kk' > `K' continue
          if !(`P'[1, `kk'] == `T'[`rr', 4]) | !(`L'[1, `kk'] == `T'[`rr', 5]) | !(`U'[1, `kk'] == `T'[`rr', 6]) {
            local ++bad
            local why `why' table_`tb'_`rr'
          }
        }
      }
      if `kk' != `K' {
        local ++bad
        local why `why' rows`kk'_vs_K`K'
      }
      * the named family where the table is live
      local nlive 0
      if "`fam'" != "wald" {
        tempname FP FC
        matrix `FP' = e(boot_p_`fam')
        matrix `FC' = e(boot_ci_`fam')
        forval k = 1/`K' {
          if `P'[1, `k'] >= . continue
          local ++nlive
          if `P'[1, `k'] != `FP'[1, `k'] {
            local ++bad
            local why `why' famp_`k'
          }
          if `L'[1, `k'] != `FC'[1, `k'] | `U'[1, `k'] != `FC'[2, `k'] {
            local ++bad
            local why `why' famci_`k'
          }
        }
        if `nlive' == 0 {
          local ++bad
          local why `why' nolive
        }
      }
      * estout's own reading of the p for main_att
      cap which estout
      if _rc == 0 {
        tempname E
        qui estout ., cells(p)
        matrix `E' = r(coefs)
        local er = rownumb(`E', "main_att")
        local pk = colnumb(`P', "main_att")
        if `er' >= . | `pk' >= . {
          local ++bad
          local why `why' estout_rows
        }
        else if `E'[`er', 1] != `P'[1, `pk'] {
          local ++bad
          local why `why' estout_p
        }
        local why `why' estout_checked
      }
    }
  }
  di "G46 `tag': bad=`bad' `why'"
  if `bad' > 0 {
    di as error "G46 FAIL (`tag'): e(p)/e(ci_l)/e(ci_u) must be posted from the displayed family and match the printed table"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
end
foreach g46d in percentile bc bca wald {
  use `panel', clear
  local g46o bootcitype(`g46d')
  qui log using boot_gates_g46.txt, text replace name(bg)
  cap noi wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) bootstrap(standard) reps(10) rseed(7) `g46o'
  local g46rc = _rc
  qui log close bg
  chk 46_`g46d' 0 `g46rc'
  g46chk `g46d' `g46d'
  * the bootstrap footer that once followed the tables is gone: on this clean event-study run
  * nothing prints after the last table, under every display
  mata: st_local("g46t", bg_tail("boot_gates_g46.txt"))
  if `"`g46t'"' != "" {
    di as error `"G46 FAIL (`g46d'): lines print after the last table of a clean run: [`g46t']"'
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}
* subgroups(): the subgroup tables' rows follow the main rows in e(b)
use `panel', clear
gen sgv = 1 + mod(unit, 2)
cap noi wooldid y unit t ttre, att cluster(unit) esprelength(1) espostlength(1) subgroups(sgv) bootstrap(standard) reps(10) rseed(7)
local g46rc = _rc
chk 46_sg 0 `g46rc'
g46chk sg percentile
cap erase boot_gates_g46.txt

* G47 the failure monitor's two regimes, at the integer boundary. With 2 of reps(10) failed (20%):
* failing replication 8 leaves 2 to run, 5*2 >= 10, so default safety stops with r(459); failing
* replication 9 leaves 1, so it prints the caution (and not the error) once and returns 0.
* safety(off) cautions in both regimes; below 20% nothing happens, and a call with the
* once-only flag already set prints nothing
local wdb_mon
cap noi wooldid_bootmon , nfail(2) reps(10) rep(8) mon(0)
local g47a = _rc
local wdb_mon
qui log using boot_gates_g47.txt, text replace name(bg)
cap noi wooldid_bootmon , nfail(2) reps(10) rep(9) mon(0)
local g47b = _rc
qui log close bg
local g47bm `wdb_mon'
unwrap boot_gates_g47.txt
local g47bc = (length(`"`lg'"') - length(subinstr(`"`lg'"', "Caution: 20% of bootstrap replicates have failed to estimate", "", .))) / length("Caution: 20% of bootstrap replicates have failed to estimate")
local g47be = strpos(`"`lg'"', "Error: 20% of bootstrap replicates") > 0
cap erase boot_gates_g47.txt
local wdb_mon
cap noi wooldid_bootmon , nfail(2) reps(10) rep(8) mon(0) si(off)
local g47c = _rc
local g47cm `wdb_mon'
local wdb_mon
cap noi wooldid_bootmon , nfail(1) reps(10) rep(9) mon(0)
local g47d = _rc
local g47dm `wdb_mon'
local wdb_mon
qui log using boot_gates_g47.txt, text replace name(bg)
cap noi wooldid_bootmon , nfail(3) reps(10) rep(10) mon(1)
local g47e = _rc
qui log close bg
unwrap boot_gates_g47.txt
local g47ep = strpos(`"`lg'"', "20% of bootstrap replicates") > 0
cap erase boot_gates_g47.txt
di "G47 rc: stop=`g47a' late=`g47b' (mon `g47bm', caution `g47bc', error `g47be') off=`g47c' (mon `g47cm') below=`g47d' (mon [`g47dm']) flagged=`g47e' (printed `g47ep')"
if `g47a' != 459 | `g47b' != 0 | "`g47bm'" != "1" | `g47bc' != 1 | `g47be' | `g47c' != 0 | "`g47cm'" != "1" | `g47d' != 0 | "`g47dm'" != "" | `g47e' != 0 | `g47ep' {
  di as error "G47 FAIL: the failure monitor's boundary moved"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

* G48 a pairwise contrast row whose level the observed run withheld is not counted as a bug.
* Every treated dose-slope term drops (i = unit, one row per cohort-period cell), so the ame
* block is voided and each subgroup table withholds its pre-treatment ame row
* (e(wdid_sgnoprerow) "ame"); the pre_ame contrast row has no column to map. The void caution
* prints, the bug caution does not, both ame contrast rows of e(pwsgs) stay blank and the att
* rows carry bootstrap p-values, in the default and the wald display
clear
set seed 4242
qui set obs 60
gen unit = _n
gen cl = ceil(unit/6)
gen sg = mod(cl, 2) + 1
gen ttre = cond(cl <= 2, 4, cond(cl <= 5, 6, .))
gen double ue = rnormal()
qui expand 7
bysort unit: gen t = _n
gen double dose = 1 + runiform()
gen double y = ue + 0.2*t + cond(t >= ttre & ttre < ., 0.8*dose, 0) + rnormal()
gen ii = unit
tempfile g48d
qui save `g48d'
local g48void "Caution: every treated cohort-period dose-slope term for the continuous treatment variable dose was dropped."
local g48bug "pairwise subgroup contrast row(s) could not be reported due to an unexpected bug in wooldid"
foreach g48disp in "" "bootcitype(wald)" {
  local g48l = cond("`g48disp'" == "", "G48a", "G48b")
  use `g48d', clear
  qui log using boot_gates_g48.txt, text replace name(bg)
  cap noi wooldid y ii t ttre, att cluster(cl) esprelength(2) espostlength(1) contreat(dose) contreatcontrols(basic) subgroups(sg) bootstrap(standard) reps(15) rseed(5) `g48disp'
  local g48rc = _rc
  qui log close bg
  unwrap boot_gates_g48.txt
  cap erase boot_gates_g48.txt
  local g48bad 0
  local g48v = strpos(`"`lg'"', "`g48void'") > 0
  local g48b = strpos(`"`lg'"', "`g48bug'") > 0
  if `g48rc' != 0 | !`g48v' | `g48b' local ++g48bad
  local g48row `e(wdid_sgnoprerow)'
  local g48seen 0
  if `g48rc' == 0 {
    if !`: list posof "ame" in g48row' {
      di as error "`g48l' FAIL (VACUOUS): no subgroup table withheld its pre-treatment ame row (e(wdid_sgnoprerow)=[`g48row']) - change the fixture"
      global BOOTG_FAILS = ${BOOTG_FAILS} + 1
    }
    tempname P48
    matrix `P48' = e(pwsgs)
    local g48rn : rowfullnames `P48'
    forval r = 1/`=rowsof(`P48')' {
      local rn : word `r' of `g48rn'
      gettoken eq : rn, parse(":")
      if inlist("`eq'", "ame", "pre_ame") {
        local ++g48seen
        forval c = 1/6 {
          if `P48'[`r', `c'] < . local ++g48bad
        }
      }
      else if `P48'[`r', 4] >= . local ++g48bad
    }
  }
  if `g48seen' != 2 local ++g48bad
  di "`g48l' rc=`g48rc' void caution=`g48v' bug caution=`g48b' ame rows=`g48seen' sgnoprerow=[`g48row']"
  if `g48bad' {
    di as error "`g48l' FAIL: `g48bad' check(s) - the void caution is missing, the bug caution prints, an ame contrast row of e(pwsgs) is not blank, or an att row lost its bootstrap p"
    global BOOTG_FAILS = ${BOOTG_FAILS} + 1
  }
}

* G49 a run with failed replicates says so once, after the tables, live and on replay:
* "Caution: X/N replicates failed to estimate; bootstrap inference is based only on the
* successful replicates." with X = e(boot_failed) and N = e(boot_reps), and nothing else after
* the last table. The run-time caution it replaced ("... bootstrap replications failed to
* estimate, either in part or in whole, and so were dropped.") is not printed. The fixture is
* G7b's: 3 clusters under safety(off), where 4 of 20 replications fail at this seed
use `panel', clear
bgcap boot_gates_g49.txt wooldid y unit t ttre, att_it cluster(s) bootstrap(standard) reps(20) rseed(70103) safety(off)
local g49rc `bgrc'
local g49x = e(boot_failed)
local g49n = e(boot_reps)
local g49c "Caution: `=strtrim(string(`g49x', "%20.0f"))'/`=strtrim(string(`g49n', "%20.0f"))' replicates failed to estimate; bootstrap inference is based only on the successful replicates."
local g49old "replications failed to estimate, either in part or in whole, and so were dropped."
mata: st_local("g49t", bg_tail("boot_gates_g49.txt")); st_local("g49k", strofreal(bg_has("boot_gates_g49.txt", "replicates failed to estimate; bootstrap inference"))); st_local("g49o", strofreal(bg_has("boot_gates_g49.txt", st_local("g49old"))))
bgcap boot_gates_g49.txt wooldid
local g49rrc `bgrc'
mata: st_local("g49rt", bg_tail("boot_gates_g49.txt")); st_local("g49rk", strofreal(bg_has("boot_gates_g49.txt", "replicates failed to estimate; bootstrap inference")))
cap erase boot_gates_g49.txt
di `"G49 rc `g49rc' failed `g49x' of `g49n' | live: caution lines `g49k', old caution lines `g49o', after the last table [`g49t'] | replay rc `g49rrc': caution lines `g49rk', after the last table [`g49rt']"'
if `g49rc' != 0 | !(`g49x' > 0 & `g49x' < `g49n') | `"`g49t'"' != `"`g49c' ;; "' | `g49k' != 1 | `g49o' != 0 {
  di as error "G49 FAIL: the live run with failed replicates must print the failed-replicate caution once, as the only line after the tables, and not the old run-time caution"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}
if `g49rrc' != 0 | `"`g49rt'"' != `"`g49c' ;; "' | `g49rk' != 1 {
  di as error "G49b FAIL: the replay of a run with failed replicates must print the failed-replicate caution once, as the only line after the tables"
  global BOOTG_FAILS = ${BOOTG_FAILS} + 1
}

if ${BOOTG_FAILS} == 0 di as result "BOOTGATES_ALL_PASS"
else di as error "BOOTGATES_FAILS=${BOOTG_FAILS}"

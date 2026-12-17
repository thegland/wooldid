* Certification of the if() condition saved once per call: a condition typed on the wooldid line
* must give exactly what the same rows saved beforehand in a flag variable give, on every path.
* Each pair runs the typed spelling (A) and the saved-flag spelling (B) from the same random-number
* state and compares the return code, e(sample) row by row, every e() scalar, macro (e(cmdline)
* aside) and matrix with its stripes, bit for bit, the printed output line for line (timing
* projections aside), c(rngstate) and c(sortrngstate) after the run, and that neither run leaves
* a variable, a WOOLDID_* global or the Mata copy wooldid_ifvh behind. A pair meant to succeed in
* which both spellings fail with the same return code is reported NOT RUN and fails the script.
* Conditions: mod(_n,2)==0, x[_n-1] < 0, L.y < 3, e(sample) after a regression that keeps rows wooldid
* drops (five clusters, one without an outcome), runiform() < .7, a double within float rounding
* of 1, and string literals with blanks, commas, parentheses and a double quote, one of them
* written first. Paths: the plain fit, bootstrap(standard) with att (weights reweighted) and with
* att_i (physical copies), bootstrap(bayes), bootcitype(bca), randinf(shuffle) sampled and
* riexact, with and without cluster() and rseed(), with weights and cfxlattice() so the
* validator's row screens see the condition, and on shuffled rows. Also: option wildcards and a
* single-name option given as a wildcard, each against the saved flag and against the option
* typed out (the saved variable must be invisible to every parse of the user's text); a variable
* of the caller's carrying the name the shell reserves (r(110), Stata's message, the variable
* kept); e(cmdline) is the typed text; no e() macro or printed line names a temporary variable;
* saved files match; a flag with values 2 and missing; an expression that cannot be evaluated and
* a string expression; replay; failures midway, with the saved variable out of the data and
* after it is back; the first call of the session, which loads the ado, against a later one; _rc
* after an uncaptured successful call and replay; and
* at the end, with the ado run explicitly, the two halves of the hide-and-restore directly.
* Run from test/:  "<stata>" -e do test_ifmembership.do   -> expect IFMEMBERSHIP_ALL_PASS
clear all
set more off
set graphics off
set linesize 255
local here = c(pwd)
adopath ++ "`here'/../wooldidinstall"
which wooldid
* which copy runs: the path above and the file's own text (the subprograms of an autoloaded ado
* are not listed by program list). The ado is not run here, so the first wooldid call below loads it
findfile wooldid.ado
local ifm_adofn `"`r(fn)'"'
local ifm_mk = strpos(fileread(`"`ifm_adofn'"'), "prog def wooldid_ifhide") > 0
dis `"IFM build: `ifm_adofn'; wooldid_ifhide defined in the file = `ifm_mk'"'
global ifm_n 0
global ifm_f 0
global ifm_nr 0
global ifm_seed 4242
global ifm_eclr
local ifm_expect 109

mata:
mata set matastrict off
// every e() scalar, macro and matrix (hidden ones included), with the matrices' stripes;
// st_dir() returns the names as e(name)
transmorphic ifm_take()
{
	A = asarray_create()
	n = st_dir("e()", "numscalar", "*", 1)
	for (k = 1; k <= rows(n); k++) asarray(A, "s " + n[k], st_numscalar(n[k]))
	n = st_dir("e()", "macro", "*", 1)
	for (k = 1; k <= rows(n); k++) asarray(A, "m " + n[k], st_global(n[k]))
	n = st_dir("e()", "matrix", "*", 1)
	for (k = 1; k <= rows(n); k++) {
		asarray(A, "M " + n[k], st_matrix(n[k]))
		asarray(A, "R " + n[k], st_matrixrowstripe(n[k]))
		asarray(A, "C " + n[k], st_matrixcolstripe(n[k]))
	}
	return(A)
}
// number of e() entries that differ between two snapshots; e(cmdline) is skipped (it carries the
// condition as typed, which is the point of the two spellings)
real scalar ifm_ecmp(transmorphic A, transmorphic B, string scalar label)
{
	nd = 0
	ka = asarray_keys(A)
	kb = asarray_keys(B)
	for (k = 1; k <= rows(ka); k++) {
		if (ka[k] == "m e(cmdline)") continue
		if (!asarray_contains(B, ka[k])) {
			printf("{err}  %s: e() entry %s only in the first run\n", label, ka[k])
			nd++
			continue
		}
		if (asarray(A, ka[k]) != asarray(B, ka[k])) {
			printf("{err}  %s: e() entry %s differs\n", label, ka[k])
			nd++
		}
	}
	for (k = 1; k <= rows(kb); k++) {
		if (kb[k] == "m e(cmdline)") continue
		if (!asarray_contains(A, kb[k])) {
			printf("{err}  %s: e() entry %s only in the second run\n", label, kb[k])
			nd++
		}
	}
	return(nd)
}
// e() macros (e(cmdline) included) that contain a temporary-variable name
real scalar ifm_tvmac(transmorphic A)
{
	nd = 0
	ka = asarray_keys(A)
	for (k = 1; k <= rows(ka); k++) {
		if (substr(ka[k], 1, 2) != "m ") continue
		if (regexm(asarray(A, ka[k]), "__[0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z]")) {
			printf("{err}  e() macro %s names a temporary variable: %s\n", ka[k], asarray(A, ka[k]))
			nd++
		}
	}
	return(nd)
}
// two printed outputs, line for line, without the bootstrap's timing projection
real scalar ifm_logeq(string scalar fa, string scalar fb)
{
	a = cat(fa)
	b = cat(fb)
	if (rows(a)) a = select(a, !strpos(a, "projected"))
	if (rows(b)) b = select(b, !strpos(b, "projected"))
	if (rows(a) != rows(b)) return(0)
	if (rows(a) == 0) return(1)
	return(a == b)
}
// rows where two e(sample) markers differ (all rows when their lengths differ)
real scalar ifm_esd(real colvector a, real colvector b)
{
	if (rows(a) != rows(b)) return(max((rows(a), rows(b))))
	return(sum(a :!= b))
}
// printed lines that contain a temporary-variable name
real scalar ifm_tvlog(string scalar fa)
{
	a = cat(fa)
	if (rows(a) == 0) return(0)
	return(sum(regexm(a, "__[0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z][0-9A-Z]")))
}
end

* e() cleared before a run (ifm_eclr): with e(sample) in memory the outermost wrapper's held copy
* of the caller's results is a variable of its own, which an option wildcard also matches, in
* 1.4.3 as here, so the wildcard checks below run with no earlier results in memory
cap program drop ifm_eclear
program define ifm_eclear, eclass
  ereturn clear
end

* ifm_run slot tag <wooldid arguments>: one run, its printed output in ifm_<tag>_<slot>.txt, its
* rc, its e(sample) in ifm_es_<slot> and in the Mata vector ifmES_<slot>, its e() in the Mata
* snapshot ifmS_<slot>, the random-number states after it, whether the variable list came back
* unchanged, which WOOLDID_* globals are left and whether the Mata copy wooldid_ifvh is left.
* the seed is set first to ${ifm_seed} unless that global is empty (the random-condition pairs
* set it themselves, before the flag's own draws)
cap program drop ifm_run
program define ifm_run
  gettoken slot 0 : 0
  gettoken tag 0 : 0
  cap drop ifm_es_`slot'
  if "${ifm_seed}" != "" set seed ${ifm_seed}
  set sortseed 4711
  if "${ifm_eclr}" != "" ifm_eclear
  qui ds
  local vl0 `r(varlist)'
  qui log using "ifm_`tag'_`slot'.txt", text replace name(ifml)
  cap noi wooldid `0'
  local rc = _rc
  qui log close ifml
  global ifm_rng_`slot' `"`c(rngstate)'"'
  global ifm_srng_`slot' `"`c(sortrngstate)'"'
  * verbose keeps the full model stored as ___wooldidfullmodel, as documented; its e(sample)
  * variable (_est____wooldidfullmodel) would change the variable list and join a later _*
  * wildcard, so the stored model goes before the list is read
  cap estimates drop ___wooldidfullmodel
  qui ds
  local vl1 `r(varlist)'
  local wg : all globals "WOOLDID_*"
  mata: st_local("mo", strofreal(findexternal("wooldid_ifvh") != NULL))
  global ifm_rc_`slot' `rc'
  global ifm_log_`slot' ifm_`tag'_`slot'.txt
  global ifm_vl_`slot' = (`"`vl0'"' == `"`vl1'"')
  global ifm_wg_`slot' `wg'
  global ifm_mo_`slot' `mo'
  if `rc' == 0 {
    qui gen byte ifm_es_`slot' = e(sample)
    mata: ifmES_`slot' = st_data(., "ifm_es_`slot'")
    mata: ifmS_`slot' = ifm_take()
    local b1 .
    local se1 .
    cap local b1 = el(e(b), 1, 1)
    cap local se1 = sqrt(el(e(V), 1, 1))
    dis as text "IFMV `tag' `slot': rc 0, N " e(N) ", N_dropped " e(N_dropped) ", b[1] " %21.0g `b1' ", se[1] " %21.0g `se1'
  }
  else dis as text "IFMV `tag' `slot': rc `rc'"
end

* ifm_cmp a b "label" [rc]: one check - the two runs agree in every output, end in the same
* random-number states, and both left the session clean. rc is the return code both must give
* (default 0). when it is 0 and both fail with the same code, the check is NOT RUN: it is not
* counted, and the script fails at the end
cap program drop ifm_cmp
program define ifm_cmp
  args a b label exprc
  if "`exprc'" == "" local exprc 0
  if "`exprc'" == "0" & "${ifm_rc_`a'}" == "${ifm_rc_`b'}" & "${ifm_rc_`a'}" != "0" {
    dis as error "`label' NOT RUN: both spellings failed with rc ${ifm_rc_`a'}"
    global ifm_nr = $ifm_nr + 1
    exit
  }
  global ifm_n = $ifm_n + 1
  local bad
  if "${ifm_rc_`a'}" != "${ifm_rc_`b'}" local bad `bad' [rc ${ifm_rc_`a'} vs ${ifm_rc_`b'}]
  else if "${ifm_rc_`a'}" != "`exprc'" local bad `bad' [rc ${ifm_rc_`a'} in both, `exprc' expected]
  else if "${ifm_rc_`a'}" == "0" {
    mata: st_local("esd", strofreal(ifm_esd(ifmES_`a', ifmES_`b')))
    if `esd' > 0 local bad `bad' [e(sample) differs on `esd' rows]
    mata: st_local("nd", strofreal(ifm_ecmp(ifmS_`a', ifmS_`b', "`label'")))
    if `nd' > 0 local bad `bad' [`nd' e() entries differ]
  }
  mata: st_local("leq", strofreal(ifm_logeq("${ifm_log_`a'}", "${ifm_log_`b'}")))
  if `leq' == 0 local bad `bad' [printed output differs]
  mata: st_local("rq", strofreal(st_global("ifm_rng_`a'") == st_global("ifm_rng_`b'")))
  if `rq' == 0 local bad `bad' [c(rngstate) differs after the runs]
  mata: st_local("sq", strofreal(st_global("ifm_srng_`a'") == st_global("ifm_srng_`b'")))
  if `sq' == 0 local bad `bad' [c(sortrngstate) differs after the runs]
  foreach s in `a' `b' {
    if "${ifm_vl_`s'}" != "1" local bad `bad' [variable list changed by run `s']
    if "${ifm_mo_`s'}" != "0" local bad `bad' [Mata copy wooldid_ifvh left by run `s']
    if "${ifm_rc_`s'}" == "0" & `"${ifm_wg_`s'}"' != "" local bad `bad' [globals left by run `s': ${ifm_wg_`s'}]
    if "${ifm_rc_`s'}" != "0" & `"${ifm_wg_`s'}"' != "" & `"${ifm_wg_`s'}"' != "WOOLDID_LASTRC" local bad `bad' [globals left by failed run `s': ${ifm_wg_`s'}]
  }
  if `"`bad'"' != "" {
    dis as error "`label' FAIL: `bad'"
    global ifm_f = $ifm_f + 1
  }
  else dis as result "`label' PASS (rc ${ifm_rc_`a'})"
end

* ifm_ok "label" <0/1>: one check
cap program drop ifm_ok
program define ifm_ok
  args label ok
  global ifm_n = $ifm_n + 1
  if "`ok'" != "1" {
    dis as error "`label' FAIL"
    global ifm_f = $ifm_f + 1
  }
  else dis as result "`label' PASS"
end

* ifm_fcmp a.dta b.dta: 1 when both files exist and cf finds them equal in both directions (cf
* alone ignores variables only in the using file)
cap program drop ifm_fcmp
program define ifm_fcmp
  args fa fb
  local same 0
  preserve
  cap use `"`fa'"', clear
  if _rc == 0 {
    cap cf _all using `"`fb'"'
    if _rc == 0 {
      cap use `"`fb'"', clear
      if _rc == 0 {
        cap cf _all using `"`fa'"'
        if _rc == 0 local same 1
      }
    }
  }
  restore
  c_local ifm_same `same'
end

* ifm_wc tag "label" "<typed>" "<flag>" "<options with the wildcard>" "<options typed out>": two
* checks - the wildcard with the typed condition against the same with the saved flag, and
* against the option typed out (the saved variable must not join the wildcard's expansion)
cap program drop ifm_wc
program define ifm_wc
  args tag label cA cB oW oT
  ifm_run A `tag' `cA', `oW'
  ifm_run B `tag' `cB', `oW'
  ifm_run C `tag' `cA', `oT'
  ifm_cmp A B "`label', typed condition vs saved flag"
  ifm_cmp A C "`label', wildcard vs the option typed out"
  cap estimates drop ___wooldidfullmodel
end

* the name the shell reserves for the saved condition when this do-file calls wooldid through
* ifm_run: the outermost wrapper's two temporary names come first, then the shell's tempvar
* (ifm_run makes none, and this do-file keeps no temporary name alive)
cap program drop ifm_rsv2
program define ifm_rsv2
  tempvar c
  c_local ifm_rsvname `c'
end
cap program drop ifm_rsv
program define ifm_rsv
  tempname a b
  ifm_rsv2
  c_local ifm_rsvname `ifm_rsvname'
end

* ifm_rok slot "label" name [rc "message"]: a run that met a variable of the caller's carrying the
* reserved name: the return code (default 110) with the message (default Stata's, naming the
* variable), the variable as it was (label, format, values all 1), nothing else left behind
cap program drop ifm_rok
program define ifm_rok
  args s label nm erc emsg
  if "`erc'" == "" local erc 110
  if `"`emsg'"' == "" local emsg "variable `nm' already defined"
  local lg = fileread("${ifm_log_`s'}")
  local ok = ("${ifm_rc_`s'}" == "`erc'" & strpos(`"`lg'"', `"`emsg'"') > 0 & "${ifm_vl_`s'}" == "1" & "${ifm_mo_`s'}" == "0" & inlist(`"${ifm_wg_`s'}"', "", "WOOLDID_LASTRC"))
  cap confirm variable `nm', exact
  if _rc local ok 0
  else {
    local lb : variable label `nm'
    local fm : format `nm'
    qui count if `nm' != 1
    if `"`lb'"' != "a variable of the caller's" | "`fm'" != "%5.2f" | r(N) != 0 local ok 0
  }
  ifm_ok "`label'" `ok'
end

* the note's design: 4 cohorts g of 40 rows, 2 periods, onset 2 for g < 4; 80 units u of two rows,
* 20 clusters cl of four units nested in g
cap program drop mkDA
program define mkDA
  clear
  qui set obs 160
  qui gen byte g = 1 + floor((_n-1)/40)
  qui gen byte t = 1 + mod(floor((_n-1)/20),2)
  qui gen byte onset = 2 if g<4
  qui gen double y = (t>=onset)*g + cos(_n) + 0.05*_n
  qui gen int u = (g-1)*20 + mod(_n-1,20) + 1
  qui gen int cl = ceil(u/4)
  qui gen double x = sin(1.7*_n)
  qui gen double w = 1 + mod(_n,3)
end
* five clusters, two treated; the fifth has rows for an earlier regression but no outcome
cap program drop mkDB
program define mkDB
  clear
  qui set obs 80
  qui gen byte g = 1 + floor((_n-1)/16)
  qui gen byte t = 1 + mod(floor((_n-1)/8),2)
  qui gen byte onset = 2 if g<=2
  qui gen double y0 = (t>=onset)*g + cos(_n) + 0.05*_n
  qui gen double y = y0 if g<5
end
* a continuous treatment (the cfxlattice() suite's fixture)
cap program drop mkDC
program define mkDC
  use "data/dta_cont", clear
  qui gen byte clat = mod(i, 3)
  qui gen long rid = _n
  qui gen double wt = 1 + mod(_n, 4)
end
local Y y g t onset
* randinf() on the note's design takes i = cl, the cluster (g is not an onset grouping)
local YR y cl t onset
local R5 reps(5) rseed(42)

* ---------------------------------------------------------------------------------------------
* F: the first wooldid call of this session, which loads the ado (it has not been run above), a
* random condition and a bootstrap with no rseed(), so the draws continue the session's stream
global ifm_seed
mkDA
set seed 11
ifm_run F first `Y' if runiform() < .7, att bootstrap(standard) reps(5)
set seed 11
qui gen byte f0 = runiform() < .7
ifm_run B first `Y' if f0, att bootstrap(standard) reps(5)
ifm_cmp F B "F1 first call of the session (loads the ado): runiform() < .7, bootstrap without rseed(), typed vs saved"
global ifm_seed 4242
ifm_rsv
dis "IFM the shell's reserved name in this do-file: `ifm_rsvname'"

* ---------------------------------------------------------------------------------------------
* C1: mod(_n,2)==0
mkDA
qui gen byte f = mod(_n,2)==0
ifm_run A c1a `Y' if mod(_n,2)==0, att
local cl1 `"`e(cmdline)'"'
mata: st_local("tv", strofreal(ifm_tvmac(ifmS_A) + ifm_tvlog("${ifm_log_A}")))
ifm_run B c1a `Y' if f, att
ifm_cmp A B "C1a mod(_n,2)==0, plain fit"
ifm_ok "C1a2 e(cmdline) is the command as typed" `=(`"`cl1'"' == "wooldid y g t onset if mod(_n,2)==0, att")'
ifm_ok "C1a3 no e() macro or printed line names a temporary variable" `=(`tv' == 0)'
ifm_run A c1b `Y' if mod(_n,2)==0, att bootstrap(standard) `R5'
ifm_run B c1b `Y' if f, att bootstrap(standard) `R5'
ifm_cmp A B "C1b mod(_n,2)==0, att bootstrap(standard), no cluster (reweighted rows)"
ifm_run A c1c `Y' if mod(_n,2)==0, att_i bootstrap(standard) `R5'
mata: st_local("tv", strofreal(ifm_tvmac(ifmS_A) + ifm_tvlog("${ifm_log_A}")))
ifm_run B c1c `Y' if f, att_i bootstrap(standard) `R5'
ifm_cmp A B "C1c mod(_n,2)==0, att_i bootstrap(standard), no cluster (physical copies)"
ifm_ok "C1c2 no e() macro or printed line names a temporary variable (bootstrap)" `=(`tv' == 0)'
* replay of the typed run's twin, then of a typed engine run
ifm_run A c1c `Y' if mod(_n,2)==0, att_i bootstrap(standard) `R5'
matrix ifm_rb0 = e(b)
qui log using "ifm_replay.txt", text replace name(ifml)
cap noi wooldid
local rc = _rc
qui log close ifml
matrix ifm_rb1 = e(b)
ifm_ok "C1c3 replay after a typed bootstrap run: rc 0, e(b) unchanged, the bootstrap table printed" `=(`rc' == 0 & mreldif(ifm_rb0, ifm_rb1) == 0 & strpos(fileread("ifm_replay.txt"), "bootstrap") > 0)'
matrix drop ifm_rb0 ifm_rb1
ifm_run A c1d `Y' if mod(_n,2)==0, att bootstrap(bayes) `R5' cluster(cl)
ifm_run B c1d `Y' if f, att bootstrap(bayes) `R5' cluster(cl)
ifm_cmp A B "C1d mod(_n,2)==0, att bootstrap(bayes) cluster(cl)"
ifm_run A c1e `Y' if mod(_n,2)==0, att_i bootstrap(standard) `R5' cluster(cl)
ifm_run B c1e `Y' if f, att_i bootstrap(standard) `R5' cluster(cl)
ifm_cmp A B "C1e mod(_n,2)==0, att_i bootstrap(standard) cluster(cl) (physical copies, new unit codes)"
ifm_run A c1f `Y' if mod(_n,2)==0, att bootstrap(standard) bootcitype(bca) `R5' cluster(cl)
ifm_run B c1f `Y' if f, att bootstrap(standard) bootcitype(bca) `R5' cluster(cl)
ifm_cmp A B "C1f mod(_n,2)==0, att bootstrap(standard) bootcitype(bca) cluster(cl) (jackknife fits)"
ifm_run A c1g `YR' if mod(_n,2)==0, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B c1g `YR' if f, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "C1g mod(_n,2)==0, att randinf(shuffle) sampled, cluster(cl)"
qui log using "ifm_replay2.txt", text replace name(ifml)
cap noi wooldid
local rc = _rc
qui log close ifml
ifm_ok "C1g2 replay after a randinf() run: rc 0, the randomization-inference footer printed" `=(`rc' == 0 & strpos(fileread("ifm_replay2.txt"), "andomization") > 0)'

* C1 on shuffled rows: the condition picks different rows, the same in both spellings
mkDA
set seed 3
qui gen double ifm_key = runiform()
sort ifm_key
drop ifm_key
qui gen byte f = mod(_n,2)==0
ifm_run A c1s1 `Y' if mod(_n,2)==0, att_i bootstrap(standard) `R5'
ifm_run B c1s1 `Y' if f, att_i bootstrap(standard) `R5'
ifm_cmp A B "C1s1 mod(_n,2)==0 on shuffled rows, att_i bootstrap(standard)"
ifm_run A c1s2 `Y' [pw=w] if mod(_n,2)==0, att bootstrap(bayes) `R5' cluster(cl)
ifm_run B c1s2 `Y' [pw=w] if f, att bootstrap(bayes) `R5' cluster(cl)
ifm_cmp A B "C1s2 mod(_n,2)==0 on shuffled rows, [pw=w] att bootstrap(bayes) cluster(cl)"

* ---------------------------------------------------------------------------------------------
* C2: x[_n-1] < 0, a lagged-row condition
mkDA
qui gen byte f = x[_n-1] < 0
ifm_run A c2a `Y' if x[_n-1] < 0, att
ifm_run B c2a `Y' if f, att
ifm_cmp A B "C2a x[_n-1] < 0, plain fit"
ifm_run A c2c `Y' if x[_n-1] < 0, att_i bootstrap(standard) `R5'
ifm_run B c2c `Y' if f, att_i bootstrap(standard) `R5'
ifm_cmp A B "C2c x[_n-1] < 0, att_i bootstrap(standard) (physical copies)"
ifm_run A c2e `Y' [aw=w] if x[_n-1] < 0, att att_i bootstrap(standard) `R5' cluster(cl)
ifm_run B c2e `Y' [aw=w] if f, att att_i bootstrap(standard) `R5' cluster(cl)
ifm_cmp A B "C2e x[_n-1] < 0, [aw=w] att att_i bootstrap(standard) cluster(cl)"
* C2t: a time-series operator on the panel the caller declared (i by t; 18 units of dta_binary,
* six per onset block); the physical copies carry new unit codes, so L.y read there is another
* series
use "data/dta_binary", clear
qui keep if inrange(i, 1, 6) | inrange(i, 27, 32) | inrange(i, 51, 56)
qui gen int c2 = ceil(i/2)
qui xtset i t
qui gen byte f = L.y < 3
ifm_run A c2t1 y i t ttre if L.y < 3, att_i bootstrap(standard) `R5'
ifm_run B c2t1 y i t ttre if f, att_i bootstrap(standard) `R5'
ifm_cmp A B "C2t1 L.y < 3 on the declared panel, att_i bootstrap(standard) (physical copies)"
ifm_run A c2t2 y i t ttre if L.y < 3, att att_i bootstrap(standard) `R5' cluster(c2)
ifm_run B c2t2 y i t ttre if f, att att_i bootstrap(standard) `R5' cluster(c2)
ifm_cmp A B "C2t2 L.y < 3 on the declared panel, att att_i bootstrap(standard) cluster(c2)"

* ---------------------------------------------------------------------------------------------
* C3: e(sample) of an earlier regression
* C3a: the note's bootstrap case (the regression keeps the even rows)
mkDA
qui regress y t if mod(_n,2)==0
ifm_run A c3a `Y' if e(sample), att
qui regress y t if mod(_n,2)==0
qui gen byte f = e(sample)
ifm_run B c3a `Y' if f, att
ifm_cmp A B "C3a e(sample), plain fit"
qui regress y t if mod(_n,2)==0
ifm_run A c3b `Y' if e(sample), att bootstrap(standard) `R5'
ifm_run B c3b `Y' if f, att bootstrap(standard) `R5'
ifm_cmp A B "C3b e(sample), att bootstrap(standard)"
qui regress y t if mod(_n,2)==0
ifm_run A c3c `Y' if e(sample), att_i bootstrap(standard) `R5'
ifm_run B c3c `Y' if f, att_i bootstrap(standard) `R5'
ifm_cmp A B "C3c e(sample), att_i bootstrap(standard) (physical copies)"
qui regress y t if mod(_n,2)==0
ifm_run A c3g `YR' if e(sample), att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B c3g `YR' if f, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "C3g e(sample), att randinf(shuffle) sampled, cluster(cl)"
* C3b: the note's randomization case: five clusters, the fifth has no outcome for wooldid, so
* the design has 10 assignments of two treated clusters among five
mkDB
qui regress y0 t if mod(_n,4)!=0
qui gen byte f = e(sample)
ifm_run A c3d `Y' if e(sample), att
qui regress y0 t if mod(_n,4)!=0
ifm_run B c3d `Y' if f, att
ifm_cmp A B "C3d e(sample) five clusters, plain fit"
qui regress y0 t if mod(_n,4)!=0
ifm_run A c3e `Y' if e(sample), att randinf(shuffle) cluster(g) riexact
local np = e(ri_npossible)
ifm_run B c3e `Y' if f, att randinf(shuffle) cluster(g) riexact
ifm_cmp A B "C3e e(sample) five clusters, att randinf(shuffle) riexact cluster(g)"
ifm_ok "C3e2 the typed e(sample) design has the 10 assignments of the five-cluster design" `=(`np' == 10)'
ifm_run A c3f `Y' if mod(_n,2)==0, att randinf(shuffle) cluster(g) riexact
qui gen byte f2 = mod(_n,2)==0
ifm_run B c3f `Y' if f2, att randinf(shuffle) cluster(g) riexact
ifm_cmp A B "C3f mod(_n,2)==0 five clusters, att randinf(shuffle) riexact cluster(g)"

* ---------------------------------------------------------------------------------------------
* C4: runiform() < .7, the seed set before each spelling (before the flag's own draws)
global ifm_seed
mkDA
foreach p in a b c d f g n {
  if "`p'" == "a" local o att
  if "`p'" == "b" local o att bootstrap(standard) `R5'
  if "`p'" == "c" local o att_i bootstrap(standard) `R5'
  if "`p'" == "d" local o att bootstrap(bayes) `R5' cluster(cl)
  if "`p'" == "f" local o att bootstrap(standard) bootcitype(bca) `R5' cluster(cl)
  if "`p'" == "g" local o att randinf(shuffle) reps(10) rseed(42) cluster(cl)
  if "`p'" == "n" local o att bootstrap(standard) reps(5) cluster(cl)
  local v `Y'
  if "`p'" == "g" local v `YR'
  set seed 101
  ifm_run A c4`p' `v' if runiform() < .7, `o'
  set seed 101
  cap drop f
  qui gen byte f = runiform() < .7
  ifm_run B c4`p' `v' if f, `o'
  ifm_cmp A B "C4`p' runiform() < .7, `o'"
}
* randomization inference with no rseed(): the assignment draws continue the session's stream
set seed 101
ifm_run A c4h `YR' if runiform() < .7, att randinf(shuffle) reps(10) cluster(cl)
set seed 101
cap drop f
qui gen byte f = runiform() < .7
ifm_run B c4h `YR' if f, att randinf(shuffle) reps(10) cluster(cl)
ifm_cmp A B "C4h runiform() < .7, att randinf(shuffle) with no rseed()"
* the weight screen: negative weights only on rows the condition excludes
set seed 101
cap drop f
qui gen byte f = runiform() < .7
qui gen double wn = cond(f == 0 & mod(_n,3) == 0, -1, w)
drop f
set seed 101
ifm_run A c4w `Y' [aw=wn] if runiform() < .7, att bootstrap(standard) `R5' cluster(cl)
set seed 101
qui gen byte f = runiform() < .7
ifm_run B c4w `Y' [aw=wn] if f, att bootstrap(standard) `R5' cluster(cl)
ifm_cmp A B "C4w runiform() < .7, negative weights on excluded rows only, [aw] att bootstrap(standard) cluster(cl)"

* C4 on the continuous treatment, with weights, cfxlattice() values that fail its screen on
* excluded rows only, plot data and the engines' saved files
mkDC
set seed 202
qui gen byte f = runiform() < .7
qui replace clat = 0.5 if f == 0 & ttre < . & mod(_n,5) == 0
qui replace wt = -2 if f == 0 & mod(_n,7) == 0
drop f
local CT contreat(intensity) contreatcontrols(basic) esprelength(2) espostlength(2) makecfxplots cfxlattice(clat)
* no file from an earlier run may stand in for one this run did not write
foreach x in ifm_pl_cfx.dta ifm_plA_cfx.dta ifm_ri.dta ifm_riA.dta ifm_bs.dta ifm_bsA.dta {
  cap erase `x'
}
set seed 202
ifm_run A c4k y i t ttre [aw=wt] if runiform() < .7, `CT' cluster(rid) saveplots(ifm_pl, replace)
cap copy ifm_pl_cfx.dta ifm_plA_cfx.dta, replace
local cpA = (_rc == 0)
mata: st_local("tv", strofreal(ifm_tvmac(ifmS_A) + ifm_tvlog("${ifm_log_A}")))
set seed 202
qui gen byte f = runiform() < .7
cap erase ifm_pl_cfx.dta
ifm_run B c4k y i t ttre [aw=wt] if f, `CT' cluster(rid) saveplots(ifm_pl, replace)
ifm_cmp A B "C4k runiform() < .7, contreat(), [aw] with screened weights and cfxlattice() values on excluded rows, plot data"
ifm_fcmp ifm_plA_cfx.dta ifm_pl_cfx.dta
ifm_ok "C4k2 the plot-data file of the typed run equals the saved-flag run's; no e() macro or printed line names a temporary variable" `=(`ifm_same' & `cpA' & `tv' == 0)'
drop f
set seed 202
ifm_run A c4l y i t ttre if runiform() < .7, att `CT' cluster(i) randinf(shuffle) reps(10) rseed(5) risave(ifm_ri, replace)
cap copy ifm_ri.dta ifm_riA.dta, replace
local cpA = (_rc == 0)
set seed 202
qui gen byte f = runiform() < .7
cap erase ifm_ri.dta
ifm_run B c4l y i t ttre if f, att `CT' cluster(i) randinf(shuffle) reps(10) rseed(5) risave(ifm_ri, replace)
ifm_cmp A B "C4l runiform() < .7, contreat() cfxlattice() randinf(shuffle) risave()"
ifm_fcmp ifm_riA.dta ifm_ri.dta
ifm_ok "C4l2 the risave() file of the typed run equals the saved-flag run's" `=(`ifm_same' & `cpA')'
drop f
local CT2 contreat(intensity) contreatcontrols(basic) esprelength(2) espostlength(2) safety(off)
set seed 202
ifm_run A c4m y i t ttre if runiform() < .7, att `CT2' cluster(i) bootstrap(standard) `R5' bootsave(ifm_bs, replace)
cap copy ifm_bs.dta ifm_bsA.dta, replace
local cpA = (_rc == 0)
set seed 202
qui gen byte f = runiform() < .7
cap erase ifm_bs.dta
ifm_run B c4m y i t ttre if f, att `CT2' cluster(i) bootstrap(standard) `R5' bootsave(ifm_bs, replace)
ifm_cmp A B "C4m runiform() < .7, contreat() bootstrap(standard) bootsave()"
ifm_fcmp ifm_bsA.dta ifm_bs.dta
ifm_ok "C4m2 the bootsave() file of the typed run equals the saved-flag run's" `=(`ifm_same' & `cpA')'
* the validator's missing-cfxlattice() caution counts the rows the condition keeps: cfxlattice()
* missing on treated rows on both sides of a random condition; plain, then with randomization
* draws that continue the session's stream
mkDC
qui replace clat = . if ttre < . & mod(_n, 6) == 0
set seed 303
ifm_run A c4k3 y i t ttre if runiform() < .7, `CT' cluster(rid)
set seed 303
qui gen byte f = runiform() < .7
ifm_run B c4k3 y i t ttre if f, `CT' cluster(rid)
ifm_cmp A B "C4k3 runiform() < .7, contreat() with cfxlattice() missing on rows on both sides of the condition (the caution's count)"
drop f
set seed 303
ifm_run A c4l3 y i t ttre if runiform() < .7, att `CT' cluster(i) randinf(shuffle) reps(10)
set seed 303
qui gen byte f = runiform() < .7
ifm_run B c4l3 y i t ttre if f, att `CT' cluster(i) randinf(shuffle) reps(10)
ifm_cmp A B "C4l3 runiform() < .7, contreat() with cfxlattice() missing on rows on both sides, randinf(shuffle) with no rseed()"
global ifm_seed 4242

* ---------------------------------------------------------------------------------------------
* N: a double within float rounding of 1. The fit keeps such a row (its sample variable has the
* default storage type), so every other reader must keep it too, as the saved flag does. Rows
* with mod(_n,4)==2 hold 1 + 1e-10, rows with mod(_n,4)==0 hold 1; one near-1 row has no outcome
mkDA
qui gen double d1 = cond(mod(_n,4) == 0, 1, cond(mod(_n,4) == 2, 1 + 1e-10, 0))
qui replace y = . in 2
qui gen byte fd = (float(d1) == 1)
ifm_run A n1 `Y' if d1, att
ifm_run B n1 `Y' if fd, att
ifm_cmp A B "N1 near-1 double, plain fit (e(N_dropped) counts the near-1 row with no outcome)"
ifm_run A n2 `Y' if d1, att bootstrap(standard) `R5' cluster(cl)
ifm_run B n2 `Y' if fd, att bootstrap(standard) `R5' cluster(cl)
ifm_cmp A B "N2 near-1 double, att bootstrap(standard) cluster(cl)"
ifm_run A n3 `YR' if d1, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B n3 `YR' if fd, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "N3 near-1 double, att randinf(shuffle) cluster(cl)"
qui gen double wn = cond(_n == 6, -1, w)
ifm_run A n4 `Y' [aw=wn] if d1, att
ifm_run B n4 `Y' [aw=wn] if fd, att
ifm_cmp A B "N4 near-1 double, a negative weight on a near-1 row: the weight screen sees the row the fit keeps (r(411) in both)" 411
* under set type double the sample variable is double, the near-1 rows are dropped everywhere,
* and the twin is the condition's values saved in a variable of the default type
set type double
qui gen fx = d1
ifm_run A n5 `Y' if d1, att bootstrap(standard) `R5' cluster(cl)
ifm_run B n5 `Y' if fx, att bootstrap(standard) `R5' cluster(cl)
ifm_cmp A B "N5 near-1 double under set type double, att bootstrap(standard) cluster(cl)"
* both spellings above pass through the saved variable, so this one is absolute: the typed run
* keeps exactly the rows where the condition is 1 in double precision and the outcome is there
qui count if ifm_es_A != (d1 == 1 & !missing(y))
local nd = r(N)
qui count if ifm_es_A
ifm_ok "N5b near-1 double under set type double: the typed run keeps exactly the rows where the condition is 1 in double (`r(N)' rows)" `=(${ifm_rc_A} == 0 & `nd' == 0 & r(N) > 0)'
ifm_run A n6 `YR' if d1, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B n6 `YR' if fx, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "N6 near-1 double under set type double, att randinf(shuffle) cluster(cl)"
set type float
* the parse-time screens on near-1 rows that the fit keeps. N7: two clusters crossing the
* cohorts, the second made only of near-1 rows, so the bootstrap's two-cluster screen must count
* it. N8: cluster 20 (never treated) made only of near-1 rows with no outcome and onset 2.5, so
* the randomization screen for integer onsets on the design rows must see it (r(411) in both).
* N9: the same cluster with onset .a, so the screen for extended missing onsets must see it
* (r(459) in both)
mkDA
qui gen byte c2 = 1 + mod(u,2)
qui gen double d1 = cond(c2 == 1, 1, 1 + 1e-10)
qui gen byte fd = float(d1) == 1
ifm_run A n7 `Y' if d1, att bootstrap(standard) `R5' cluster(c2)
ifm_run B n7 `Y' if fd, att bootstrap(standard) `R5' cluster(c2)
ifm_cmp A B "N7 near-1 double, the second of two clusters only near-1 rows, att bootstrap(standard) cluster(c2)"
mkDA
qui gen double ons = onset
qui gen double d1 = cond(cl == 20, 1 + 1e-10, 1)
qui replace ons = 2.5 if cl == 20
qui replace y = . if cl == 20
qui gen byte fd = float(d1) == 1
ifm_run A n8 y cl t ons if d1, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B n8 y cl t ons if fd, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "N8 near-1 double, a cluster of near-1 rows with no outcome and onset 2.5, randinf(): r(411) in both" 411
mkDA
qui gen double ons = cond(cl == 20, .a, onset)
qui gen double d1 = cond(cl == 20, 1 + 1e-10, 1)
qui gen byte fd = float(d1) == 1
ifm_run A n9 y cl t ons if d1, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B n9 y cl t ons if fd, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "N9 near-1 double, a cluster of near-1 rows with onset .a, randinf(): r(459) in both" 459

* ---------------------------------------------------------------------------------------------
* V: a flag with values 2 and missing (the exact-one rule's caution and e(N_dropped))
mkDA
qui gen f2 = cond(mod(_n,5) == 0, 2, cond(mod(_n,5) == 1, ., 1))
qui count if f2 == 2
local n2 = r(N)
ifm_run A v1 `Y' if f2, att
qui count if f2 == 1 & ifm_es_A == 0
local want = `n2' + r(N)
local caut "Caution: the if() expression is nonzero but not exactly 1 on `n2' observation(s). wooldid keeps only the rows where it equals exactly 1."
local lg = fileread("${ifm_log_A}")
local lg = subinstr(`"`lg'"', char(10), " ", .)
local lg = itrim(`"`lg'"')
ifm_ok "V1 flag in {1, 2, .}: rc 0, the exact-one caution names `n2' rows, e(N_dropped) = `want'" `=(${ifm_rc_A} == 0 & strpos(`"`lg'"', "`caut'") > 0 & e(N_dropped) == `want')'

* E: an expression that cannot be evaluated, and a string expression (refused as before)
mkDA
qui gen str1 s = "a"
ifm_run A e1 `Y' if nosuchvar > 0, att
local lg = fileread("${ifm_log_A}")
ifm_ok "E1 a missing variable in the condition: r(111), nosuchvar not found" `=(${ifm_rc_A} == 111 & strpos(`"`lg'"', "nosuchvar not found") > 0)'
ifm_run A e2 `Y' if s, att
local lg = fileread("${ifm_log_A}")
ifm_ok "E2 a string condition: r(109), type mismatch" `=(${ifm_rc_A} == 109 & strpos(`"`lg'"', "type mismatch") > 0)'
ifm_run A e3 `Y' if s == "a" & mod(_n,2) == 0, att
qui gen byte f = s == "a" & mod(_n,2) == 0
ifm_run B e3 `Y' if f, att
ifm_cmp A B "E3 a string comparison with a quoted literal in the condition, plain fit"

* ---------------------------------------------------------------------------------------------
* S: string literals with blanks, commas, parentheses or a double quote, and a condition that
* begins with a literal. 1.4.3 refused the first kinds (r(109), r(132)) and fitted every row for
* the last; the saved condition makes each equal its saved-flag twin
mkDA
qui gen str10 s = cond(mod(_n,3)==0, "a", cond(mod(_n,3)==1, "a b", "c d, e"))
qui replace s = "(=" if mod(_n,7) == 0
qui replace s = `"q"t"' if mod(_n,11) == 0
qui gen byte fs1 = s == "a b" | s == "a"
ifm_run A s1 `Y' if s == "a b" | s == "a", att
ifm_run B s1 `Y' if fs1, att
ifm_cmp A B "S1 literal with a blank, plain fit"
qui gen byte fs2 = "a" == s
ifm_run A s2 `Y' if "a" == s, att
ifm_run B s2 `Y' if fs2, att
ifm_cmp A B "S2 condition beginning with a literal, plain fit"
qui gen byte fs3 = inlist(s, "a", "c d, e")
ifm_run A s3 `Y' if inlist(s, "a", "c d, e"), att_i bootstrap(standard) `R5'
ifm_run B s3 `Y' if fs3, att_i bootstrap(standard) `R5'
ifm_cmp A B "S3 inlist() with a literal holding a comma, att_i bootstrap(standard) (physical copies)"
qui gen byte fs4 = strpos(s, ",") > 0 | s == "(="
ifm_run A s4 `Y' if strpos(s, ",") > 0 | s == "(=", att bootstrap(bayes) `R5' cluster(cl)
ifm_run B s4 `Y' if fs4, att bootstrap(bayes) `R5' cluster(cl)
ifm_cmp A B "S4 literals holding a comma and a parenthesis, att bootstrap(bayes) cluster(cl)"
qui gen byte fs5 = "a" == s | s == "c d, e"
ifm_run A s5 `YR' if "a" == s | s == "c d, e", att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_run B s5 `YR' if fs5, att randinf(shuffle) reps(10) rseed(42) cluster(cl)
ifm_cmp A B "S5 condition beginning with a literal, att randinf(shuffle) cluster(cl)"
qui gen byte fs6 = s == `"q"t"' | s == "a"
ifm_run A s6 `Y' if s == `"q"t"' | s == "a", att
ifm_run B s6 `Y' if fs6, att
ifm_cmp A B "S6 a compound-quoted literal holding a double quote, plain fit"

* ---------------------------------------------------------------------------------------------
* W: option wildcards with an if(). The condition is context-free (1.4.3 gives the same), each
* dataset has exactly one variable of its own that the wildcard matches, and the wildcard also
* matches the name the shell reserves for the saved condition; earlier results are cleared before
* each run (see ifm_eclear). Each case: the saved flag and the option typed out must agree
global ifm_eclr 1
local ifm_lc = substr("`ifm_rsvname'", -1, 1)
mkDA
qui gen int _cl = cl
qui gen double xa`ifm_lc' = cos(3*_n)
qui gen byte fz = x < 0.9
ifm_wc w1 "W1 cluster(_*)" "`Y' if x < 0.9" "`Y' if fz" "att cluster(_*)" "att cluster(_cl)"
ifm_wc w2 "W2 controls(*`ifm_lc'), verbose" "`Y' if x < 0.9" "`Y' if fz" "att controls(*`ifm_lc') verbose" "att controls(xa`ifm_lc') verbose"
ifm_wc w3 "W3 cluster(_*) with randinf()" "y _cl t onset if x < 0.9" "y _cl t onset if fz" "att cluster(_*) randinf(shuffle) reps(10) rseed(42)" "att cluster(_cl) randinf(shuffle) reps(10) rseed(42)"
ifm_wc w4 "W4 cluster(_*) with att_i bootstrap(standard) (nested calls on physical copies)" "`Y' if x < 0.9" "`Y' if fz" "att_i cluster(_*) bootstrap(standard) `R5'" "att_i cluster(_cl) bootstrap(standard) `R5'"
ifm_wc w5 "W5 controls(*`ifm_lc') with att_it bootstrap(standard), verbose" "`Y' if x < 0.9" "`Y' if fz" "att_it controls(*`ifm_lc') bootstrap(standard) `R5' cluster(cl) verbose" "att_it controls(xa`ifm_lc') bootstrap(standard) `R5' cluster(cl) verbose"
ifm_wc w6 "W6 controls(*`ifm_lc') with randinf(), verbose" "`YR' if x < 0.9" "`YR' if fz" "att controls(*`ifm_lc') randinf(shuffle) reps(10) rseed(42) cluster(cl) verbose" "att controls(xa`ifm_lc') randinf(shuffle) reps(10) rseed(42) cluster(cl) verbose"
mkDA
qui gen double _c1 = cos(3*_n)
qui gen double _c2 = sin(5*_n)
qui gen byte fz = x < 0.9
ifm_wc w7 "W7 controls(_*), verbose" "`Y' if x < 0.9" "`Y' if fz" "att controls(_*) verbose" "att controls(_c1 _c2) verbose"
mkDA
qui gen byte _fe = mod(u, 5)
qui gen byte fz = x < 0.9
ifm_wc w8 "W8 fe(_*), verbose" "`Y' if x < 0.9" "`Y' if fz" "att fe(_*) verbose" "att fe(_fe) verbose"
mkDA
qui gen double _wc = cos(7*_n)
qui gen byte fz = x < 0.9
ifm_wc w9 "W9 woolcontrols(_*)" "`Y' if x < 0.9" "`Y' if fz" "att woolcontrols(_*)" "att woolcontrols(_wc)"
mkDA
qui gen byte _sg = mod(g, 2)
qui gen byte fz = x < 0.9
ifm_wc w10 "W10 subgroups(_*), a single-name option" "`Y' if x < 0.9" "`Y' if fz" "att subgroups(_*)" "att subgroups(_sg)"
mkDC
rename intensity _dose
qui gen byte fz = mod(_n,3) != 0
ifm_wc w11 "W11 contreat(_*), a single-name option" "y i t ttre if mod(_n,3) != 0" "y i t ttre if fz" "att contreat(_*) contreatcontrols(basic) cluster(rid)" "att contreat(_dose) contreatcontrols(basic) cluster(rid)"
global ifm_eclr

* ---------------------------------------------------------------------------------------------
* R: a variable of the caller's that carries the name the shell reserves. The call stops with
* Stata's own r(110) before any temporary variable exists, with or without an if(), as 1.4.3
* stopped (its first temporary variable met the name), and the variable is kept: a call that ran
* on would end with Stata dropping it under the reserved name
foreach r in 1 2 3 4 {
  mkDA
  qui gen byte `ifm_rsvname' = 1
  label variable `ifm_rsvname' "a variable of the caller's"
  format `ifm_rsvname' %5.2f
  qui gen byte fz = mod(_n,2) == 0
  if `r' == 1 ifm_run A r`r' `Y' if mod(_n,2)==0, att_i bootstrap(standard) `R5'
  if `r' == 2 ifm_run A r`r' `Y', att
  if `r' == 3 ifm_run A r`r' `Y' if fz, att
  if `r' == 4 ifm_run A r`r' `Y', att_i bootstrap(standard) `R5'
  local rl1 typed condition, att_i bootstrap(standard)
  local rl2 no condition, plain fit
  local rl3 saved flag, plain fit
  local rl4 no condition, att_i bootstrap(standard)
  ifm_rok A "R`r' the caller's variable `ifm_rsvname' carries the reserved name, `rl`r'': r(110), Stata's message, the variable kept" `ifm_rsvname'
}
* the paths that end before the check: an option the syntax line refuses (its own r(198), as in
* 1.4.3), and a replay, which shows the results and keeps the variable
mkDA
qui gen byte `ifm_rsvname' = 1
label variable `ifm_rsvname' "a variable of the caller's"
format `ifm_rsvname' %5.2f
ifm_run A r5 `Y' if mod(_n,2)==0, att junkopt
ifm_rok A "R5 the caller's variable `ifm_rsvname', an option the syntax line refuses: its r(198), the variable kept" `ifm_rsvname' 198 "option junkopt not allowed"
drop `ifm_rsvname'
qui wooldid `Y', att
qui gen byte `ifm_rsvname' = 1
label variable `ifm_rsvname' "a variable of the caller's"
format `ifm_rsvname' %5.2f
ifm_run A r6
ifm_rok A "R6 the caller's variable `ifm_rsvname', a replay: rc 0, the table shown, the variable kept" `ifm_rsvname' 0 "att |"

* ---------------------------------------------------------------------------------------------
* X: failures midway, after the condition was saved: in wooldid_validate (poisson refuses a
* negative outcome), late in the worker (a plot file that cannot be written), and in the
* bootstrap block after the worker (the same plot files); then failures while the saved variable
* is out of the data (an invalid woolcontrols() or saveplots() name, a pretrendtest() refusal) and
* after it is back (an invalid lattice() or randinf())
mkDC
qui gen double yneg = y - 1000
qui gen byte f = mod(_n,2) == 0
ifm_run A x1 yneg i t ttre if mod(_n,2) == 0, att poisson cluster(i)
ifm_run B x1 yneg i t ttre if f, att poisson cluster(i)
ifm_cmp A B "X1 failure in the validator after the condition was saved (same rc and message, nothing left behind)" 411
local PL att cluster(i) esprelength(2) espostlength(2) makeplots
local pxl : dir . files "ifm_px*"
foreach x of local pxl {
  ! chmod 644 `x'
  cap erase `x'
}
cap qui wooldid y i t ttre if f, `PL' saveplots(ifm_px, replace)
local pxl : dir . files "ifm_px*"
foreach x of local pxl {
  ! chmod 444 `x'
}
ifm_run A x2 y i t ttre if mod(_n,2) == 0, `PL' saveplots(ifm_px, replace)
ifm_run B x2 y i t ttre if f, `PL' saveplots(ifm_px, replace)
ifm_cmp A B "X2 failure late in the worker (read-only plot files)" 608
ifm_run A x3 y i t ttre if mod(_n,2) == 0, `PL' bootstrap(standard) `R5' saveplots(ifm_px, replace)
ifm_run B x3 y i t ttre if f, `PL' bootstrap(standard) `R5' saveplots(ifm_px, replace)
ifm_cmp A B "X3 failure in the bootstrap block after the worker (read-only plot files)" 608
foreach x of local pxl {
  ! chmod 644 `x'
  cap erase `x'
}
mkDA
qui gen byte f = mod(_n,2) == 0
ifm_run A x4 `Y' if mod(_n,2)==0, att woolcontrols(nosuchvar)
ifm_run B x4 `Y' if f, att woolcontrols(nosuchvar)
ifm_cmp A B "X4 woolcontrols() naming no variable, refused while the saved variable is out of the data" 111
ifm_run A x5 `Y' if mod(_n,2)==0, att saveplots(1bad)
ifm_run B x5 `Y' if f, att saveplots(1bad)
ifm_cmp A B "X5 saveplots() that is not a name, refused while the saved variable is out of the data" 198
ifm_run A x6 `Y' if mod(_n,2)==0, att pretrendtest(80) timetrends esfixedbaseperiod esprelength(1)
ifm_run B x6 `Y' if f, att pretrendtest(80) timetrends esfixedbaseperiod esprelength(1)
ifm_cmp A B "X6 pretrendtest() with timetrends, refused while the saved variable is out of the data" 198
ifm_run A x7 `Y' if mod(_n,2)==0, att lattice(all 1)
ifm_run B x7 `Y' if f, att lattice(all 1)
ifm_cmp A B "X7 an invalid lattice(), refused after the saved variable is back" 198
ifm_run A x8 `YR' if mod(_n,2)==0, att randinf(junk) cluster(cl)
ifm_run B x8 `YR' if f, att randinf(junk) cluster(cl)
ifm_cmp A B "X8 an invalid randinf(), refused after the saved variable is back" 198

* L: a later call, the same as the session's first call above
global ifm_seed
mkDA
set seed 11
ifm_run L later `Y' if runiform() < .7, att bootstrap(standard) reps(5)
ifm_cmp F L "L1 the first call of the session and a later identical call agree"
global ifm_seed 4242

* Z: _rc after a successful call that is not captured is 0, as in 1.4.3 (every pair above runs
* under capture, which sets _rc itself). _rc is first set to 111 by a failing capture; the call
* runs inside a program, so a failure ends that program and leaves the result unset
cap program drop ifm_rcz
program define ifm_rcz
  cap confirm variable ifm_nosuchvar
  qui wooldid `0'
  local r = _rc
  c_local ifm_rcz `r'
end
mkDA
qui gen byte f = mod(_n,2) == 0
local z1 1
local zl
foreach k in 1 2 3 4 {
  local ifm_rcz
  if `k' == 1 cap ifm_rcz `Y', att
  if `k' == 2 cap ifm_rcz `Y' if f, att
  if `k' == 3 cap ifm_rcz `Y' if mod(_n,2)==0, att bootstrap(standard) `R5'
  if `k' == 4 cap ifm_rcz `YR' if mod(_n,2)==0, att randinf(shuffle) reps(5) rseed(42) cluster(cl)
  local zl `zl' [`ifm_rcz']
  if "`ifm_rcz'" != "0" local z1 0
}
ifm_ok "Z1 _rc is 0 after an uncaptured successful call: no condition, saved flag, typed with bootstrap, typed with randinf `zl'" `z1'
local ifm_rcz
cap ifm_rcz
ifm_ok "Z2 _rc is 0 after an uncaptured replay [`ifm_rcz']" `=("`ifm_rcz'" == "0")'

* ---------------------------------------------------------------------------------------------
* U: the two halves of the hide-and-restore, called directly. A subprogram of an autoloaded ado
* cannot be called from outside it, so the ado is now run explicitly; it leaves Mata in strict
* mode, in which its own Mata code does not compile again, so its Mata functions are dropped and
* strict mode is turned off first. A variable of each storage type, made under each set type,
* holding 1 + 1e-10, .a, .z, ., 0.1, 16777217, 1/3 and 1e300, is hidden and made again under the
* other set type: same type, same format, every value bit for bit, the Mata copy gone, and the
* name handed back for the checks
discard
cap mata: mata drop wooldid_*()
cap mata: mata drop wdx_*()
mata: mata set matastrict off
cap qui do "../wooldidinstall/wooldid.ado"
local rcdo = _rc
cap program drop ifm_hs
program define ifm_hs
  local wdvift
  local wdvifr
  cap noi wooldid_ifhide
  local rc1 = _rc
  cap confirm variable ifm_v, exact
  local gone = (_rc != 0)
  mata: st_local("mex", strofreal(findexternal("wooldid_ifvh") != NULL))
  local stp = cond(c(type) == "float", "double", "float")
  local st0 = c(type)
  set type `stp'
  cap noi wooldid_ifshow `wdvift'
  local rc2 = _rc
  set type `st0'
  mata: st_local("mex2", strofreal(findexternal("wooldid_ifvh") != NULL))
  local t1
  local f1
  local bad = .
  cap confirm variable ifm_v, exact
  if _rc == 0 {
    local t1 : type ifm_v
    local f1 : format ifm_v
    local bad 0
    forval j = 1/`=_N' {
      if strofreal(ifm_v[`j'], "%21x") != strofreal(ifm_k[`j'], "%21x") | string(ifm_v[`j']) != string(ifm_k[`j']) local ++bad
    }
  }
  local t0 : type ifm_k
  local f0 : format ifm_k
  * each requires that the variable really was hidden and made again (rc 0, gone in between)
  local ran = (`rc1' == 0 & `rc2' == 0 & `gone')
  c_local hs_type = (`ran' & "`wdvift'" == "`t0'" & "`t1'" == "`t0'")
  c_local hs_val = (`ran' & `bad' == 0)
  c_local hs_fmt = (`ran' & "`f1'" == "`f0'")
  c_local hs_aux = (`ran' & `mex' == 1 & `mex2' == 0 & "`wdvifr'" == "ifm_v")
  dis "IFMU `t0' made under set type `st0', made again under `stp': rc `rc1'/`rc2' marker [`wdvift'] type [`t1'] format [`f1'] rows differing `bad' Mata `mex'->`mex2' name [`wdvifr']"
end
local u1 1
local u2 1
local u3 1
local u4 1
foreach st in float double {
  foreach ty in float double default {
    clear
    qui set obs 12
    qui gen double src = cond(_n==1, 1+1e-10, cond(_n==2, .a, cond(_n==3, .z, cond(_n==4, ., cond(_n==5, 0.1, cond(_n==6, -3.25, cond(_n==7, 1, cond(_n==8, 0, cond(_n==9, 1e300, 1-1e-12)))))))))
    qui replace src = 16777217 in 11
    qui replace src = 1/3 in 12
    set type `st'
    if "`ty'" == "default" {
      qui gen ifm_v = src
      qui gen ifm_k = src
    }
    else {
      qui gen `ty' ifm_v = src
      qui gen `ty' ifm_k = src
    }
    global WOOLDID_IFV ifm_v
    ifm_hs
    global WOOLDID_IFV
    set type float
    local u1 = `u1' & `hs_type'
    local u2 = `u2' & `hs_val'
    local u3 = `u3' & `hs_fmt'
    local u4 = `u4' & `hs_aux'
  }
}
cap mata: mata drop wooldid_ifvh
ifm_ok "U1 the ado runs explicitly, and the restored variable has the storage type it was hidden with (float, double, default) under either set type" `=(`rcdo' == 0 & `u1')'
ifm_ok "U2 every value comes back bit for bit, missing values .a .z . included" `=(`rcdo' == 0 & `u2')'
ifm_ok "U3 the restored variable keeps its display format" `=(`rcdo' == 0 & `u3')'
ifm_ok "U4 the Mata copy exists while the variable is hidden and is gone after, and the name is handed back for the checks" `=(`rcdo' == 0 & `u4')'
* no marker (no hide in this call): nothing is made and a copy left by an interrupted call stays
* where it is; and the hide does nothing with no global or with no such variable
clear
qui set obs 5
qui gen ifm_v = 1
mata: wooldid_ifvh = J(5, 1, 7)
global WOOLDID_IFV ifm_zz
local wdvift
local wdvifr none
cap noi wooldid_ifshow `wdvift'
local rcs = _rc
cap confirm variable ifm_zz
local nomk = (_rc != 0 & `rcs' == 0 & "`wdvifr'" == "none")
mata: st_local("stale", strofreal(findexternal("wooldid_ifvh") != NULL))
cap noi wooldid_ifhide
local rch1 = _rc
local mk1 `"`wdvift'"'
global WOOLDID_IFV
cap noi wooldid_ifhide
local rch2 = _rc
local mk2 `"`wdvift'"'
cap confirm variable ifm_v, exact
local still = (_rc == 0)
cap mata: mata drop wooldid_ifvh
ifm_ok "U5 without its marker the restore makes nothing and leaves a stale copy alone; the hide does nothing with no such variable or no global" `=(`rcdo' == 0 & `nomk' & `stale' & `rch1' == 0 & `rch2' == 0 & `"`mk1'`mk2'"' == "" & `still')'

* ---------------------------------------------------------------------------------------------
foreach f in ifm_plA_cfx.dta ifm_pl_cfx.dta ifm_riA.dta ifm_ri.dta ifm_bsA.dta ifm_bs.dta ifm_replay.txt ifm_replay2.txt {
  cap erase `f'
}
local fl : dir . files "ifm_*.txt"
foreach f of local fl {
  cap erase `f'
}
local fl : dir . files "ifm_pl*"
foreach f of local fl {
  cap erase `f'
}
cap estimates drop ___wooldidfullmodel
dis "IFM checks run: $ifm_n, not run: $ifm_nr, failed: $ifm_f"
if $ifm_f == 0 & $ifm_nr == 0 & $ifm_n == `ifm_expect' dis as result "IFMEMBERSHIP_ALL_PASS"
else dis as error "IFMEMBERSHIP_FAILS=$ifm_f (of $ifm_n checks run, $ifm_nr not run, `ifm_expect' expected)"
